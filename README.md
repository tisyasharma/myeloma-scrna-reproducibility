# Reproducing Boiarsky et al. 2022: Single-Cell Characterization of Myeloma

BINF 6310 group reproducibility project. We reproduce parts of the scRNA-seq analysis from:

> Boiarsky, R., Haradhvala, N. J., Alberge, J.-B., et al. (2022). Single cell characterization of myeloma and its precursor conditions reveals transcriptional signatures of early tumorigenesis. *Nature Communications*, 13(1), 7040. https://doi.org/10.1038/s41467-022-33944-z

Data: [GEO GSE193531](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193531), the processed UMI count matrix and cell-level metadata for 29,387 plasma cells.

## Setup

```bash
git clone <repo-url> && cd <repo-name>
conda env create -f environment.yml
conda activate myeloma-repro
nbstripout --install          # clears notebook outputs on commit
bash scripts/download_data.sh # saves to data/raw/ (Windows: run in Git Bash)
```

## Layout

| Folder | Contents |
|---|---|
| `notebooks/00_preprocessing.ipynb` | Loads GEO data and writes `data/processed/adata.h5ad`. **All figure notebooks start from this file.** |
| `notebooks/fig*/` | One notebook per assigned set of panels |
| `results/` | Exported figures and tables, organized by figure |
| `docs/` | Proposal, individual write-ups, presentation |

`data/` is not tracked by git. Run the download script and the preprocessing notebook to rebuild it.

## Shared data object

`adata.h5ad` will contain:

| Key | Contents |
|---|---|
| `adata.X` | Raw UMI counts, cells by genes |
| `adata.obs` | The authors' cell metadata, unchanged: `sample_ID`, `disease_stage`, QC metrics, `cluster`, `normal_or_neoplastic` |

## Assignments

| Figure | Panels | Owner | Notebook |
|---|---|---|---|
| Preprocessing | Download, load, AnnData setup | Tisya | `notebooks/00_preprocessing.ipynb` |
| Figure 1 (UMAP) | B, C, D | Aria | `notebooks/fig1_umap/fig1_bcd.ipynb` |
| Figure 1 (UMAP) | E, F | Tisya | `notebooks/fig1_umap/fig1_ef.ipynb` |
| Figure 2 | B, D | Hamdan | `notebooks/fig2/fig2_bd.ipynb` |
| Figure 2 | E, G (tentative) | Nicholas | `notebooks/fig2/fig2_eg.ipynb` |
| Figure 3 (Signature Analyzer) | | Aswini | `notebooks/fig3_signatures/fig3.ipynb` |

## Contributing

1. Clone the repo and create a branch for your figure: `git checkout -b fig1-ef`
2. Put your notebook at the path in the table above. If you already started locally, copy it in.
3. Load the shared preprocessed data with `sc.read_h5ad("../../data/processed/adata.h5ad")` instead of your own preprocessing or an absolute path.
4. Save output figures to `results/figures/<fig>/`.
5. Commit, push your branch, and open a pull request into `main`.

Never commit data files. The `.gitignore` already excludes them, so don't force-add them.
