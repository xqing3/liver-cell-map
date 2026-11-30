#!/usr/bin/env python3
"""Label human donors in guilliams_human_qc.h5ad as healthy / disease from the paper's Table S6.

Table S6 ("Human Samples") of Guilliams et al. 2022, Cell 185:379 (PMC8809252, supplementary file mmc6.xlsx)
gives histology per donor. livercellatlas.org, which holds the same metadata, was down on 2026-11-12.

Rule (the paper's own cut, "> 10% hepatic steatosis"; cirrhosis counts as disease as in Ramachandran):
  disease    upper steatosis estimate > 10%, or fibrosis column says cirrhosis
  healthy    "No" / 0 steatosis, or an estimate <= 10%, and no cirrhosis
  unlabeled  "unknown", or a bound that does not settle it (e.g. "> 5%")
The table's own words are kept in obs (steatosis_tableS6, fibrosis_tableS6) so the rule can be changed later.

Usage: python 06b_label_guilliams_human.py [--h5ad PATH] [--table PATH]   (defaults resolve via config.py)
"""
import argparse
import os
import re

import anndata as ad
import pandas as pd

from config import PROCESSED, RAW

DEFAULT_TABLE = os.path.join(RAW, "guilliams_tableS6", "mmc6.xlsx")
DEFAULT_H5AD = os.path.join(PROCESSED, "guilliams_human_qc.h5ad")
CUTOFF = 10.0


def classify(steatosis, fibrosis):
    s, f = str(steatosis).strip().lower(), str(fibrosis).strip().lower()
    if "cirrhosis" in f:
        return "disease", "cirrhosis"
    if s in ("", "nan", "unknown"):
        return "unlabeled", "steatosis unknown"
    if s in ("no", "0"):
        return "healthy", "no steatosis"
    nums = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", s)]
    if not nums:
        return "unlabeled", f"cannot read {steatosis!r}"
    if "%" not in s and all(n <= 1 for n in nums):  # fractions such as 0.15
        nums = [n * 100 for n in nums]
    if s.startswith(">"):
        return ("disease", f"> {nums[0]:g}%") if nums[0] >= CUTOFF else ("unlabeled", f"only known to be > {nums[0]:g}%")
    hi = max(nums)
    return ("disease" if hi > CUTOFF else "healthy"), f"up to {hi:g}% steatosis"


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--h5ad", default=DEFAULT_H5AD)
    p.add_argument("--table", default=DEFAULT_TABLE)
    p.add_argument("--donor-csv", default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                        "figures", "06_guilliams", "human_donor_labels.csv"))
    args = p.parse_args()

    t = pd.read_excel(args.table)
    t.columns = [c.strip() for c in t.columns]
    t["donor_id"] = t["Sample Number Flow"].astype(str).str.strip()

    a = ad.read_h5ad(args.h5ad)
    donors = sorted(a.obs["donor"].astype(str).unique())  # "human_H02", ...
    rows = []
    for d in donors:
        hit = t[t["donor_id"] == d.removeprefix("human_")]
        if len(hit) != 1:
            raise SystemExit(f"{d}: found {len(hit)} rows in Table S6")
        r = hit.iloc[0]
        cond, why = classify(r["Steatosis"], r["Fibrosis"])
        rows.append(dict(donor=d, condition=cond, reason=why, steatosis_tableS6=str(r["Steatosis"]).strip(),
                         fibrosis_tableS6=str(r["Fibrosis"]).strip(), procedure=str(r["Procedure"]).strip(),
                         cells=int((a.obs["donor"] == d).sum())))
    lab = pd.DataFrame(rows).set_index("donor")
    print(lab.to_string())

    for col in ("condition", "steatosis_tableS6", "fibrosis_tableS6"):
        a.obs[col] = a.obs["donor"].astype(str).map(lab[col]).astype("category")
    a.uns["condition_rule"] = (f"Table S6 (Guilliams 2022, mmc6.xlsx): disease if steatosis > {CUTOFF:g}% or cirrhosis; "
                               "healthy if none or <= cutoff; unlabeled if unknown/undecidable")
    print("\ncells per condition:", a.obs["condition"].value_counts().to_dict())

    tmp = args.h5ad + ".tmp"
    a.write_h5ad(tmp, compression="gzip")
    chk = ad.read_h5ad(tmp, backed="r")
    assert chk.shape == a.shape and "steatosis_tableS6" in chk.obs, "rewritten file failed its check"
    chk.file.close()
    os.replace(tmp, args.h5ad)
    os.makedirs(os.path.dirname(args.donor_csv), exist_ok=True)
    lab.to_csv(args.donor_csv)
    print(f"updated {args.h5ad}\nwrote {args.donor_csv}")


if __name__ == "__main__":
    main()
