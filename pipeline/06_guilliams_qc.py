#!/usr/bin/env python3
"""Preprocess the Guilliams 2022 Liver Cell Atlas (GEO GSE192742), one species per run.

Same steps as 01_xiong_qc / 02_ramachandran_qc (QC cutoffs -> Scrublet -> CellTypist), but done one sample at
a time so it fits in 8 GB of RAM (written for the RemoteLab iMac). Counts come straight from GEO; the
livercellatlas.org metadata (human steatosis per donor, official cell labels) is not used.

Samples kept (healthy vs fatty liver; whole CD45+ / CD45- fractions only, so cell mix is comparable to
Ramachandran):
  mouse: standard diet (SD, healthy) vs Western diet (WD, fatty), 24 and 36 weeks, CD45+ and CD45- cells.
         Skipped: sorted DC / myeloid / mono+mac subsets, nuclei, 12-week SD (no WD partner), Visium.
  human: CD45+ / CD45- cells per donor (one CD45+ run for H02, which was sequenced four times at different
         antibody dilutions). Skipped: DC / mono+mac / CD14+CD16+ sorts, nuclei, Visium.
         condition = "unlabeled": which donors had >10% steatosis is in the paper's Table S6, not on GEO.

GEO ships two formats. .h5 = Cell Ranger output. .txt.gz = dense genes x cells table written from R: gene
names were mangled ("-" -> ".", duplicates get ".1") and 198 antibody (CITE-seq) rows follow the genes.
Rows are matched by position to an .h5 gene list of the same species, and every name is checked.

Usage (from the job folder):
  python input/pipeline/06_guilliams_qc.py --species human --work work --out output [--dev]
"""
import argparse
import hashlib
import json
import os
import platform
import re
import sys
import time
import urllib.request

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from anndata.experimental import concat_on_disk

from config import MIN_CELLS
from lcm import QC_COLS, add_qc_metrics, apply_qc, celltypist_labels, ram

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/samples/{prefix}nnn/{gsm}/suppl/{fname}"

# Cutoffs reuse the closest existing dataset: mouse like Xiong, human like Ramachandran (config.QC).
CUT = {"mouse": {"min_genes": 500, "max_genes": 6000, "max_pct_mt": 10},
       "human": {"min_genes": 300, "max_genes": 6000, "max_pct_mt": 30}}
MODEL = {"mouse": "Healthy_Mouse_Liver.pkl", "human": "Healthy_Human_Liver.pkl"}

# (gsm, file code, ext, diet, weeks, animal, fraction, digestion)
MOUSE = [
    ("GSM5764290", "CS018", "h5", "SD", 24, "002", "CD45-", "ex vivo"),
    ("GSM5764291", "CS019", "h5", "SD", 24, "002", "CD45+", "ex vivo"),
    ("GSM5764292", "CS020", "h5", "WD", 24, "002", "CD45-", "ex vivo"),
    ("GSM5764293", "CS021", "h5", "WD", 24, "002", "CD45+", "ex vivo"),
    ("GSM5764298", "CS118", "txt.gz", "SD", 36, "001", "CD45-", "in vivo"),
    ("GSM5764299", "CS119", "txt.gz", "SD", 36, "001", "CD45+", "in vivo"),
    ("GSM5764300", "CS120", "txt.gz", "WD", 36, "001", "CD45-", "in vivo"),
    ("GSM5764301", "CS121", "txt.gz", "WD", 36, "001", "CD45+", "in vivo"),
    ("GSM5764302", "CS122", "txt.gz", "SD", 24, "003", "CD45-", "in vivo"),
    ("GSM5764303", "CS123", "txt.gz", "SD", 24, "003", "CD45+", "in vivo"),
    ("GSM5764304", "CS124", "txt.gz", "WD", 24, "003", "CD45-", "in vivo"),
    ("GSM5764305", "CS125", "txt.gz", "WD", 24, "003", "CD45+", "in vivo"),
    ("GSM5764306", "CS132", "h5", "SD", 36, "002", "CD45-", "in vivo"),
    ("GSM5764307", "CS133", "h5", "SD", 36, "002", "CD45+", "in vivo"),
    ("GSM5764308", "CS134", "h5", "WD", 36, "002", "CD45-", "in vivo"),
    ("GSM5764309", "CS135", "h5", "WD", 36, "002", "CD45+", "in vivo"),  # GEO title says "236weeks": typo for 36
]
# (gsm, file code, ext, donor, fraction)
HUMAN = [
    ("GSM5764349", "CS31", "h5", "H02", "CD45-"),
    ("GSM5764338", "CISE06", "txt.gz", "H02", "CD45+"),
    ("GSM5764358", "CS37", "h5", "H04", "CD45+"),
    ("GSM5764361", "CS38", "h5", "H04", "CD45+"),
    ("GSM5764363", "CS41", "h5", "H06", "CD45+"),
    ("GSM5764366", "CS42", "h5", "H06", "CD45+"),
    ("GSM5764368", "CS43", "txt.gz", "H06", "CD45+"),
    ("GSM5764370", "CS44", "txt.gz", "H06", "CD45+"),
    ("GSM5764373", "CS46", "h5", "H07", "CD45+"),
    ("GSM5764375", "CS71", "h5", "H10", "CD45+"),
    ("GSM5764377", "CS73", "txt.gz", "H11", "CD45+"),
    ("GSM5764380", "CS81", "txt.gz", "H13", "CD45+"),
    ("GSM5764383", "CS83", "h5", "H14", "CD45+"),
    ("GSM5764384", "CS85", "h5", "H16", "CD45+"),
    ("GSM5764385", "CS87", "txt.gz", "H16", "CD45+"),
    ("GSM5764386", "CS101", "txt.gz", "H18", "CD45+"),
    ("GSM5764387", "CS108", "h5", "H21", "CD45+"),
    ("GSM5764389", "CS110", "h5", "H22", "CD45+"),
    ("GSM5764390", "CS111", "h5", "H22", "CD45-"),
    ("GSM5764391", "CS112", "h5", "H23", "CD45+"),
    ("GSM5764392", "CS126", "h5", "H25", "CD45+"),
    ("GSM5764393", "CS127", "h5", "H25", "CD45-"),
]
KEEP_OBS = ["dataset", "species", "sample", "gsm", "donor", "condition", "diet", "weeks", "fraction", "digestion",
            *QC_COLS, "doublet_score", "celltypist_label", "celltype_native", "celltypist_conf"]


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def sample_table(species):
    rows = []
    if species == "mouse":
        for gsm, code, ext, diet, weeks, animal, frac, dig in MOUSE:
            rows.append(dict(gsm=gsm, code=code, ext=ext, donor=f"mouse_{diet}{weeks}w_{animal}", fraction=frac,
                             digestion=dig, diet=diet, weeks=weeks,
                             condition="healthy" if diet == "SD" else "disease"))
    else:
        for gsm, code, ext, donor, frac in HUMAN:
            rows.append(dict(gsm=gsm, code=code, ext=ext, donor=f"human_{donor}", fraction=frac,
                             digestion="ex vivo", diet="", weeks=-1, condition="unlabeled"))
    for r in rows:
        r["fname"] = f"{r['gsm']}_filtered_feature_bc_matrix_{r['code']}.{r['ext']}"
        r["url"] = GEO.format(prefix=r["gsm"][:-3], gsm=r["gsm"], fname=r["fname"])
    return rows


def download(url, path, tries=4):
    """Fetch to path (skip if already complete); check the byte count against Content-Length."""
    for attempt in range(1, tries + 1):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60) as r:
                want = int(r.headers["Content-Length"])
            if os.path.exists(path) and os.path.getsize(path) == want:
                return want
            tmp = path + ".part"
            with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as f:
                while chunk := r.read(1 << 20):
                    f.write(chunk)
            got = os.path.getsize(tmp)
            if got != want:
                raise IOError(f"size {got} != Content-Length {want}")
            os.replace(tmp, path)
            return got
        except Exception as e:  # network hiccup: retry with backoff
            log(f"  download attempt {attempt} failed: {e}")
            if attempt == tries:
                raise
            time.sleep(10 * attempt)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while b := f.read(1 << 20):
            h.update(b)
    return h.hexdigest()


def r_make_names(s):
    s = re.sub(r"[^A-Za-z0-9._]", ".", s)
    return "X" + s if re.match(r"^([0-9]|\.[0-9])", s) else s


def read_h5(path):
    a = sc.read_10x_h5(path)  # gene-expression features only; antibody capture rows are dropped
    a.X = a.X.astype(np.float32)
    return a


def read_txt(path, ref_var):
    """Dense genes x cells table -> cells x genes sparse, renamed to the .h5 gene list (checked by position)."""
    # R write.table layout: the header lists only the barcodes; each data row is gene name + one value per barcode.
    with pd.io.common.get_handle(path, "r", compression="gzip") as h:
        barcodes = [c.strip('"') for c in h.handle.readline().rstrip("\n").split("\t")]
    cols = ["gene"] + barcodes
    names, blocks = [], []
    for chunk in pd.read_csv(path, sep="\t", header=None, skiprows=1, names=cols, index_col=0, chunksize=1000,
                             dtype={**{"gene": str}, **{b: np.float32 for b in barcodes}}):
        names.extend(str(i).strip('"') for i in chunk.index)
        blocks.append(sp.csr_matrix(chunk.to_numpy()))
    x = sp.vstack(blocks).T.tocsr()
    n = ref_var.shape[0]
    ref = [r_make_names(g) for g in ref_var["symbol"]]
    if len(names) < n:
        raise ValueError(f"{path}: {len(names)} rows, fewer than the {n} reference genes")
    # Files differ: some have R-mangled names ("-" -> ".", digit-first names get "X"), some mangled without the
    # "X", some untouched. Accept any of the three forms, plus a ".N"/"-N" duplicate suffix; anything else fails.
    raw = list(ref_var["symbol"])
    alt = [g[1:] if g.startswith("X") and g[1:2].isdigit() else g for g in ref]
    ok = lambda i: any(names[i] == r or re.fullmatch(re.escape(r) + r"[.-]\d+", names[i])
                       for r in (ref[i], alt[i], raw[i]))
    bad = [(i, ref[i], names[i]) for i in range(n) if not ok(i)]
    if bad:
        raise ValueError(f"{path}: {len(bad)} gene rows do not match the reference by position, e.g. {bad[:5]}")
    a = ad.AnnData(X=x[:, :n], obs=pd.DataFrame(index=barcodes), var=ref_var.copy())
    a.var_names = ref_var["symbol"].to_numpy()
    return a, {"rows": len(names), "genes_kept": n, "extra_rows_dropped": len(names) - n,
               "dropped_examples": names[n:n + 5], "renamed_dup_suffix": sum(names[i] != ref[i] for i in range(n))}


def process(r, path, species, ref_var):
    if r["ext"] == "h5":
        a, note = read_h5(path), {}
    else:
        a, note = read_txt(path, ref_var)
    if ref_var is not None and r["ext"] == "h5":
        if list(a.var["gene_ids"]) != list(ref_var["gene_ids"]):
            raise ValueError(f"{r['code']}: gene list differs from the reference .h5")
    a.var_names_make_unique()
    a.obs_names = [f"guil_{r['code']}_{re.split(r'[-.]', bc)[0]}" for bc in a.obs_names]  # "-1" (h5) or ".1" (R)
    for k in ["gsm", "donor", "condition", "diet", "weeks", "fraction", "digestion"]:
        a.obs[k] = r[k]
    a.obs["dataset"], a.obs["species"], a.obs["sample"] = "guilliams", species, r["code"]
    n_loaded = a.n_obs
    add_qc_metrics(a, species)
    a = apply_qc(a, CUT[species])
    n_qc = a.n_obs
    if n_qc < 50:
        raise ValueError(f"{r['code']}: only {n_qc} cells pass QC")
    sc.pp.scrublet(a, sim_doublet_ratio=1.0)
    rate = float(a.obs["predicted_doublet"].mean())
    a = a[~a.obs["predicted_doublet"]].copy()
    a.obs = a.obs.join(celltypist_labels(a, MODEL[species]))
    a.obs = a.obs[KEEP_OBS]
    a.var = a.var[["gene_ids"]]
    counts = dict(sample=r["code"], gsm=r["gsm"], donor=r["donor"], condition=r["condition"], fraction=r["fraction"],
                  loaded=n_loaded, after_qc=n_qc, doublet_rate=round(rate, 3), after_doublets=a.n_obs)
    return a, counts, note


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--species", choices=["mouse", "human"], required=True)
    p.add_argument("--work", default="work")
    p.add_argument("--out", default="output")
    p.add_argument("--dev", action="store_true", help="two samples only (first .h5 and first .txt.gz)")
    args = p.parse_args()
    sp_ = args.species
    raw = os.path.join(args.work, "raw", "GSE192742")
    per = os.path.join(args.work, "per_sample")
    for d in (raw, per, args.out):
        os.makedirs(d, exist_ok=True)
    sc.settings.verbosity = 1

    rows = sample_table(sp_)
    if args.dev:
        rows = [next(r for r in rows if r["ext"] == "h5"), next(r for r in rows if r["ext"] == "txt.gz")]
    log(f"species={sp_} samples={len(rows)} cutoffs={CUT[sp_]} model={MODEL[sp_]}")

    # The first .h5 sample defines the gene list every other sample must match.
    ref_row = next(r for r in sample_table(sp_) if r["ext"] == "h5")
    ref_path = os.path.join(raw, ref_row["fname"])
    download(ref_row["url"], ref_path)
    ref = read_h5(ref_path).var
    ref_var = pd.DataFrame({"symbol": ref.index.astype(str), "gene_ids": ref["gene_ids"].to_numpy()})
    ref_var.index = ref_var["gene_ids"].to_numpy()
    log(f"reference gene list: {ref_row['code']} ({len(ref_var):,} genes)")

    downloads, counts, notes, files, n_cells_gene = [], [], {}, [], None
    for i, r in enumerate(rows, 1):
        path = os.path.join(raw, r["fname"])
        size = download(r["url"], path)
        downloads.append(dict(gsm=r["gsm"], file=r["fname"], bytes=size, sha256=sha256(path), url=r["url"]))
        log(f"[{i}/{len(rows)}] {r['code']} {r['donor']} {r['fraction']} {r['condition']} ({size / 1e6:.1f} MB)")
        a, c, note = process(r, path, sp_, ref_var)
        counts.append(c)
        if note:
            notes[r["code"]] = note
        nz = np.asarray((a.X > 0).sum(axis=0)).ravel()
        n_cells_gene = nz if n_cells_gene is None else n_cells_gene + nz
        f = os.path.join(per, f"{r['code']}.h5ad")
        a.write_h5ad(f)
        files.append(f)
        log(f"   loaded {c['loaded']:,} -> QC {c['after_qc']:,} -> doublets removed {c['after_doublets']:,} "
            f"(rate {c['doublet_rate']})")
        ram(r["code"])
        del a

    # Same gene filter as 01/02 (gene seen in >= MIN_CELLS cells across all kept cells), applied per file.
    keep = n_cells_gene >= MIN_CELLS
    log(f"genes kept (>= {MIN_CELLS} cells): {int(keep.sum()):,} of {keep.size:,}")
    for f in files:  # subset one file at a time, then concatenate on disk (never two full copies in RAM)
        a = ad.read_h5ad(f)[:, keep].copy()
        a.write_h5ad(f)
        del a
    joined = os.path.join(args.work, f"guilliams_{sp_}_joined.h5ad")
    concat_on_disk(files, joined, join="inner", merge="same")
    adata = ad.read_h5ad(joined)
    for c in ["dataset", "species", "sample", "gsm", "donor", "condition", "diet", "fraction", "digestion",
              "celltypist_label", "celltype_native"]:
        adata.obs[c] = adata.obs[c].astype("category")
    ram("after concat")

    out = os.path.join(args.out, f"guilliams_{sp_}_qc{'_dev' if args.dev else ''}.h5ad")
    adata.write_h5ad(out, compression="gzip")
    chk = ad.read_h5ad(out, backed="r")
    assert chk.shape == adata.shape, "written file has the wrong shape"
    chk.file.close()
    log(f"wrote {out}: {adata.n_obs:,} cells x {adata.n_vars:,} genes, {os.path.getsize(out) / 1e9:.2f} GB")

    tag = f"{sp_}{'_dev' if args.dev else ''}"
    ct = pd.DataFrame(counts)
    ct.loc[len(ct)] = ["total", "", "", "", "", ct.loaded.sum(), ct.after_qc.sum(), "", ct.after_doublets.sum()]
    ct.to_csv(os.path.join(args.out, f"cells_per_sample_{tag}.csv"), index=False)
    pd.DataFrame(downloads).to_csv(os.path.join(args.out, f"downloads_{tag}.csv"), index=False)
    pd.crosstab(adata.obs["celltype_native"], [adata.obs["condition"], adata.obs["fraction"]]).to_csv(
        os.path.join(args.out, f"celltypes_{tag}.csv"))
    info = dict(species=sp_, dev=args.dev, cutoffs=CUT[sp_], celltypist_model=MODEL[sp_], min_cells=MIN_CELLS,
                reference_sample=ref_row["code"], n_cells=adata.n_obs, n_genes=adata.n_vars, txt_gene_checks=notes,
                python=platform.python_version(), scanpy=sc.__version__, anndata=ad.__version__,
                celltypist=_version("celltypist"))
    with open(os.path.join(args.out, f"run_info_{tag}.json"), "w") as fh:
        json.dump(info, fh, indent=2, default=str)
    log("done")


def _version(pkg):
    from importlib.metadata import version
    return version(pkg)


if __name__ == "__main__":
    sys.exit(main())
