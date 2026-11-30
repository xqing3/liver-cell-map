# Preprocessing pipeline

Turns the two public liver datasets into one mouse + human cell map and the team data contract
(`cells.parquet`, `graph.npz`, `signaling.csv`) that the web tool reads. It is modeled on the Leone Lab
scanpy pipeline (`DataProcessing.ipynb` → `Annotation.ipynb`), adapted for two species.

| Notebook | What it does | Output (under `DATA_ROOT`) |
|---|---|---|
| `00_download.ipynb` | Downloads the GEO files and the MGI mouse–human gene table, checking file sizes | `raw/` |
| `01_xiong_qc.ipynb` | Mouse (GSE129516): load → QC → Scrublet → CellTypist `Healthy_Mouse_Liver` | `processed/xiong_qc.h5ad` |
| `02_ramachandran_qc.ipynb` | Human (GSE136103, 20 liver samples): same steps, CellTypist `Healthy_Human_Liver` | `processed/ramachandran_qc.h5ad` |
| `03_merge_embed.ipynb` | One-to-one gene matching, merge, HVG/PCA, Harmony (by donor), kNN (k=15), Leiden, UMAP, PAGA, shared cell-type names | `processed/merged.h5ad` |
| `04_check.ipynb` | Biology checks: species mixing, donor islands, TREM2+CD9+ macrophages in disease, cells kept per step | `figures/04_check/` |
| `05_export.ipynb` | Writes the data contract, plus a 5,000-cell subsample for the prototype | `export/full/`, `export/n5000/`, `../prototype/data_real.json` |
| `06_guilliams_qc.py`, `06b_label_guilliams_human.py` | Liver Cell Atlas (GSE192742), mouse and human: QC → Scrublet → CellTypist; human healthy/disease from the paper's Table S6 | `processed/guilliams_{mouse,human}_qc.h5ad` |
| `07_merge_all.ipynb` | **All three datasets** (4 files, about 361k cells): same recipe as 03, one file at a time; runs on Google Colab with a GPU | `processed/merged_all.h5ad` |
| `08_disease_scores.ipynb` | Two disease scores per cell: gradient-boosting classifier on Harmony PCA (per study, leave-one-donor-out) and MELD on the prototype's kNN graph; comparison tables. Colab, CPU is enough | `processed/disease_scores.csv.gz`, `figures/08_disease_scores/` (under `DATA_ROOT`) |
| `09_signaling.ipynb` | CellPhoneDB and CellChat through LIANA, per study × condition, on the shared cell types; method agreement and disease changes. Runs on the laptop (~25 min) | `processed/signaling_all.csv.gz`, `figures/09_signaling/` |

`config.py` holds the paths, the sample sheets and the QC cutoffs. `lcm.py` holds helpers shared by 01 and 02.
Figures and per-step cell counts go to `figures/` (in this folder, small enough to share).

## Setup

Uses the existing `scrnaseq` conda env (Python 3.11, scanpy 1.11). Two extra packages were added:
```bash
conda run -n scrnaseq python -m pip install pyarrow scikit-misc
```
Data lives in `data/CSE6242_data` at the project root (about 0.4 GB raw), found relative to `config.py`.
A teammate with a different location sets `LCM_DATA_ROOT=/their/path` before starting Jupyter.

## Run

Open the notebooks with the **Python (scrnaseq)** kernel and run them in order, or headless:
```bash
for nb in 00_download 01_xiong_qc 02_ramachandran_qc 03_merge_embed 04_check 05_export; do
  conda run -n scrnaseq jupyter nbconvert --to notebook --execute --inplace \
    --ExecutePreprocessor.kernel_name=scrnaseq --ExecutePreprocessor.timeout=7200 $nb.ipynb
done
```
For a quick logic test, set `DEV_SUBSET = 2` in `config.py` (two samples per dataset).

## Choices worth knowing

- **QC cutoffs** follow each paper where it says: Ramachandran ≥ 300 genes and < 30% mitochondrial reads; Xiong > 500 genes.
  The upper gene cap (6,000) and Xiong's 10% mito cap are ours. Check the percentile table in 01/02 before changing them.
- **Gene matching** keeps only one-to-one mouse–human pairs from MGI, so each gene means the same thing in both species.
- **Variable genes** exclude mitochondrial, ribosomal and hemoglobin genes (Leone Lab convention). These genes stay in `.X`.
- **Harmony corrects by donor**, not by sequencing run. Ramachandran sorted each donor's cells into immune (CD45+) and
  non-immune (CD45−) runs, so runs differ in cell make-up on purpose and should not be forced together.
- **Cell-type labels** come from CellTypist models trained on *healthy* liver, so disease-only states get the nearest
  healthy label. `03` maps both label sets to one shared list (`figures/03_merge/celltype_mapping.csv`).
- **Not done here:** MELD disease scores (`meld_score` is empty) and CellPhoneDB. `signaling.csv` is a placeholder
  (mean ligand × mean receptor expression per cell type).

## Merging all three datasets on Colab (`07_merge_all.ipynb`)

The 2-dataset map (03) fits on a laptop; the 3-dataset map (about 361k cells) runs on Google Colab.

1. On Google Drive, make `MyDrive/CSE6242_data/` with `processed/xiong_qc.h5ad`, `processed/ramachandran_qc.h5ad`,
   `processed/guilliams_mouse_qc.h5ad`, `processed/guilliams_human_qc.h5ad` and `raw/orthologs/HOM_MouseHumanSequence.rpt`
   (copy them from the team OneDrive folder).
2. Open `07_merge_all.ipynb` in Colab, choose **Runtime → Change runtime type → T4 GPU**, then **Run all**. It mounts
   Drive, installs scanpy and rapids-singlecell, and falls back to CPU for any GPU step that fails.
3. Download `processed/merged_all.h5ad` from Drive into `data/CSE6242_data/processed/`, then run `04_check` and
   `05_export` locally. `config.MERGED` picks the merged file (default `merged_all.h5ad`; `LCM_MERGED=merged.h5ad` for
   the 2-dataset map). `05_export` stops unless all three datasets are present, and writes the prototype files,
   including the full graph split into pieces under 12 MB.

Choices in 07: the two atlas human donors without a healthy/disease label (H02, H14) are dropped; genes are those shared
by all four files under one-to-one mouse–human matching; each file votes for its own variable genes (samples with at
least 300 cells), and the 3,000 picked by the most files are used. `merged_all.h5ad` keeps only about 60 panel genes
in `.X` (signaling and TREM2 genes, markers); raw counts stay in the four QC files.

To test 07 on a laptop first: `LCM_DEV_CELLS=3000` keeps 3,000 cells per file and writes `merged_all_dev.h5ad`.

## Disease scores and signaling (08, 09)

- `08_disease_scores` needs `merged_all.h5ad`; install note: `pip install meld` downgrades pandas, so the notebook installs
  `meld graphtools PyGSP tasklogger Deprecated future scprep` with `--no-deps`.
- `09_signaling` needs the four QC files and `merged_all.h5ad`, plus `pip install liana` in the `scrnaseq` env.
- `05_export` joins both outputs when present: `meld_score` / `classifier_score` per cell, and a signaling table built from
  CellPhoneDB (averaged within each species, top 40 significant pairs per sender → receiver).
