# Liver Cell Map

An interactive graph of liver cells in health and disease, from mouse and human. Each cell is a node linked
to the 15 cells with the most similar gene activity. A user selects cells in the browser, finds similar
cells by a random walk with restart, and compares disease scores and cell-to-cell signals between healthy
and diseased livers.

CSE6242 Data and Visual Analytics, Fall 2026, Team 186: Crystal Xin Qing, Ying Lei, Yalin Zhu, Jiancheng Zhu.

## Status (Nov 2026)

- All three datasets are merged: Xiong et al. 2019 (mouse NASH, GEO GSE129516), Ramachandran et al. 2019
  (human cirrhosis, GEO GSE136103) and the Liver Cell Atlas (Guilliams et al. 2022, mouse and human,
  GSE192742): 360,877 cells, 36 clusters, 4,203,795 graph edges.
- Two disease scores per cell: a gradient-boosting classifier tested on held-out donors, and MELD on the
  cell graph (`08_disease_scores`).
- Cell-to-cell signalling from CellPhoneDB and CellChat through LIANA, per study and condition
  (`09_signaling`); the prototype shows the CellPhoneDB results.
- The browser prototype runs on all 360,877 cells, a 5,000-cell sample, and synthetic data, with a
  Classifier / MELD score switch and a colour-by-dataset option.
- Known gap: the classifier does not generalise across the 3 diseased atlas human donors (held-out donor
  AUROC 0.00), so those scores are shown as is for now.

## Layout

| Folder | Contents |
| --- | --- |
| `pipeline/` | Notebooks `00_download` … `09_signaling` (QC, merge, checks, export, atlas QC scripts `06_*.py`, 3-dataset merge, disease scores, signalling), shared settings (`config.py`), helpers (`lcm.py`), figures. See `pipeline/README.md`. |
| `src/` | `make_fake_data.py` (synthetic data with a planted answer) and `export_for_web.py` (data contract → browser JSON). |
| `prototype/` | `index.html` (D3 7.9 + canvas) and its data files. |

## Run the prototype

```bash
cd prototype
python3 -m http.server 8000
```

Open `http://localhost:8000/` for all real cells, `#sample` for the 5,000-cell sample, or `#synthetic` for
fake data.

## Rebuild the data

1. Create the `scrnaseq` conda env (Python 3.11, scanpy 1.11, harmonypy, scrublet, celltypist, pyarrow,
   scikit-misc, liana; MELD installed with `--no-deps`, see `pipeline/README.md`).
2. Run the pipeline in order (details and headless commands in `pipeline/README.md`): `00`–`02` and the
   `06_*.py` scripts for QC, `07_merge_all` on Google Colab (GPU) for the 3-dataset map, `08_disease_scores`
   (Colab or laptop), `09_signaling` (laptop, about 25 min), then `04_check` and `05_export`. Data goes to
   `data/CSE6242_data/`; set `LCM_DATA_ROOT` to put it elsewhere.
3. `05_export` writes the 5,000-cell `prototype/data_real.json` itself. Convert the full export for the
   browser with:

```bash
python3 src/export_for_web.py data/CSE6242_data/export/full prototype/data_full.json --graph-bin
```

Add `--split` to cut the graph into pieces under 12 MB (only needed for hosting as a claude.ai artifact).

## Data

Data files are not in this repository; all sources are public direct downloads.

The team's copy of the raw downloads and the processed and exported data (`raw/`, `processed/*.h5ad`,
`export/`) is in the shared Team 186 folder on Georgia Tech OneDrive (GT login required):
[CSE6242_data](https://gtvault-my.sharepoint.com/:f:/r/personal/jzhu477_gatech_edu/Documents/CSE6242_26Fall_Team186/01.%20Project%20Data/CSE6242_data?d=wa53c6d26cc174656929cad18e5abe6d5&csf=1&web=1&e=nB38kH).
Download it to `data/CSE6242_data/` at the repository root (or point `LCM_DATA_ROOT` at it) to skip
`00_download` and the slower notebooks.
