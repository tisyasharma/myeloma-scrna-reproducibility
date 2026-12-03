# Reproducing Boiarsky et al. 2022: Single-Cell Characterization of Myeloma

BINF 6310 group reproducibility project. We reproduce parts of the scRNA-seq analysis from:

> Boiarsky, R., Haradhvala, N. J., Alberge, J.-B., et al. (2022). Single cell characterization of myeloma and its precursor conditions reveals transcriptional signatures of early tumorigenesis. *Nature Communications*, 13(1), 7040. https://doi.org/10.1038/s41467-022-33944-z

Data: [GEO GSE193531](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193531), the processed UMI count matrix and cell-level metadata for 29,387 plasma cells, plus the paper's Supplementary Data 2 (clinical) and 3 (batch / fresh-frozen) tables. The authors' own analysis code is at https://github.com/getzlab/Boiarsky-etal-2022.

## Setup

The repo is private, so the shared data file downloads through the GitHub CLI. Install it once (`brew install gh` on Mac, `winget install GitHub.cli` on Windows) and run `gh auth login`.

```bash
git clone https://github.com/tisyasharma/myeloma-scrna-reproducibility.git
cd myeloma-scrna-reproducibility
conda env create -f environment.yml
conda activate myeloma-repro
nbstripout --install          # clears notebook outputs on commit
bash scripts/download_data.sh # GEO files + supp tables -> data/raw/, shared adata.h5ad -> data/processed/ (Windows: run in Git Bash)
```

The download script checks the SHA-256 of `adata.h5ad`. If it reports a mismatch, delete the file and run the script again. If the download itself fails, you can also download `adata.h5ad` from the `data-v1` release page on GitHub into `data/processed/` and run the script to check it.

## Layout

| Folder | Contents |
|---|---|
| `notebooks/00_preprocessing.ipynb` | Builds `data/processed/adata.h5ad` from the GEO files. **Run once by the preprocessing owner; everyone else downloads the released file.** |
| `notebooks/fig*/` | One notebook per assigned set of panels |
| `resources/` | Gene annotation (Ensembl 84, the reference behind Cell Ranger GRCh38-1.2.0) and the Ig-locus gene list used for gene exclusion, built by `scripts/build_gene_resources.py` |
| `results/` | Exported figures and tables, organized by figure |
| `docs/` | Proposal, individual write-ups, presentation |

`data/` is not tracked by git. `scripts/download_data.sh` rebuilds it.

## Shared data object

Every figure notebook starts from the same file, so PCA, the neighbor graph, UMAP and Leiden clusters match across all our figures.

- Release: `data-v1`, file `adata.h5ad` (~217 MB)
- SHA-256: `61198b6e2841a637b2da9f2b8047fed5ee97010ffbed462bb233260b7c23e670`

**How to use it**

- Get the file with `bash scripts/download_data.sh`. It checks the SHA-256: "checksum OK" means you have the right file. On a mismatch, delete the file and run the script again.
- Please don't run `00_preprocessing.ipynb` (it stops itself at the first cell). A re-run gives a slightly different file even with the pinned versions: float32 rounding in the normalized values (about 1e-6) varies between days and machines, and UMAP and Leiden amplify it. In one re-run, Leiden still found 25 clusters, but they matched the released labels only at ARI 0.94.
- Don't save over `data/processed/adata.h5ad`. Save changed versions in your `results/` folder under a new name.
- The data are already normalized, and the PCA, UMAP and clusters are in the file, so there is no need to redo them on the full dataset. Extra analysis for your own figure (for example, re-clustering one sample) is fine in your notebook.
- If the preprocessing should change, tell the group, and a new release (`data-v2`) will replace this one.

Start each figure notebook with this cell. It stops if the file isn't the shared one:

```python
import hashlib

import scanpy as sc

H5AD = "../../data/processed/adata.h5ad"  # path from notebooks/fig*/
H5AD_SHA256 = (
    "61198b6e2841a637b2da9f2b8047fed5ee97010ffbed462bb233260b7c23e670"
)

with open(H5AD, "rb") as f:
    if hashlib.file_digest(f, "sha256").hexdigest() != H5AD_SHA256:
        raise ValueError("Not the shared file; run scripts/download_data.sh")
adata = sc.read_h5ad(H5AD)
```

| Key | Contents |
|---|---|
| `adata.X` | Log-normalized expression, `log1p(1e4 * counts / N)` (sparse). Genes holding >20% of a cell's UMIs are excluded from `N`, as in the paper's Methods eq. 1 |
| `adata.layers["counts"]` | Raw UMI counts. Use these for pseudobulk / limma-voom and NMF |
| `adata.obs` | The authors' cell metadata, unchanged (`sample_ID`, `disease_stage`, `n_genes`, `frac_mito`, `n_counts`, `cluster`, `normal_or_neoplastic`), plus per-sample columns from Supp. Data 2–3 (`age_range`, `sex`, `ig_isotype`, `fish_1`, `fish_2`, `progression_to_mm`, `batch`, `fresh_or_frozen`, ...), `fish_group` (the authors' Fig. 1F cytogenetic grouping), `patient_ID` (SMM-1 and MM-8 are the same patient), `hemoglobin_score`, `leiden_repro` |
| `adata.var` | Ensembl 84 annotation (`gene_id`, `chrom`, `start`, `end`, `biotype`) and flags: `ig_locus`, `sex_gene` (XIST, RPS4Y1), `hemoglobin`, `mt`, `highly_variable` |
| `adata.obsm` | `X_pca` (50 PCs; the paper uses the first 14), `X_umap` |
| `adata.obsp` | `connectivities`, `distances` (15 neighbors on 14 PCs) |
| `adata.uns` | `preprocessing` (all parameters + package versions), `disease_stage_colors` and `normal_or_neoplastic_colors` (the authors' colors) |

Preprocessing follows the paper's Methods, cross-checked against the authors' notebook:
- **Highly variable genes:** Scanpy defaults with `max_mean=4`, then Ig-locus and sex genes removed (1,395 genes).
- **PCA:** the hemoglobin score is regressed out, the data are scaled (max 10), then arpack PCA.
- **Neighbors, UMAP and Leiden:** 15 neighbors on 14 PCs, UMAP, then Leiden at resolution 1.5 with `leidenalg`.
- **`leiden_repro` is unmerged.** Merging the healthy clusters and comparing to the authors' `cluster` labels belongs to the Fig. 1 notebooks.

**Gene exclusion.** For PCA/UMAP/clustering, DE and NMF the paper removes Ig-locus genes (`adata.var.ig_locus`) and, except for DE, the sex genes (`adata.var.sex_gene`). Use the flags rather than matching gene names by prefix.

### Known data caveats
- **20 unlabeled cells.** These MGUS-2 cells have `normal_or_neoplastic` = NaN; the authors left them unclassified (low MALAT1). Drop them in normal-vs-abnormal analyses.
- **Age is only a decade range** (`age_range`) in the public table. The paper's limma model used exact age.
- **Barcode suffixes use internal sample names** (e.g. `SMMh-1` is SMM-4). Always use `sample_ID`.
- **`n_genes` differs slightly from a recount.** Total UMIs match the authors' metadata exactly. The authors' `n_genes` is 1–16 higher than a recount from the GEO matrix in 8.9% of cells, probably because features sharing a gene symbol were merged when the matrix was exported. The QC thresholds hold either way.
- **The Ig-locus list is coordinate-based (the authors' method).** It also removes a few non-Ig genes inside those loci, e.g. PRAME, VPREB1 and ZNF280B. We remove IGHA2 as well, following the paper text. The authors' code appears to keep IGHA2, because it reads its gene list back with the first line treated as a header.
- **Version pins matter.** `umap-learn` 0.6 and `pynndescent` 0.8 break `scanpy` 1.11.5, so they are pinned in `environment.yml`. The paper used Scanpy 1.7.1, so exact cluster numbering will not match the paper.

## Assignments

| Figure | Panels | Owner | Notebook |
|---|---|---|---|
| Preprocessing | Download, load, QC check, normalization, shared embedding | Aria Agarwal, Tisya Sharma | `notebooks/00_preprocessing.ipynb` |
| Figure 1 (UMAP) | B, C, D | Aria Agarwal | `notebooks/fig1_umap/fig1_bcd.ipynb` |
| Figure 1 (UMAP) | E, F | Tisya Sharma | `notebooks/fig1_umap/fig1_ef.ipynb` |
| Figure 2 | B, D | Hamdan Al-Shahrani | `notebooks/fig2/fig2_bd.ipynb` |
| Figure 2 | E, G (tentative) | Nicholas Catalano | `notebooks/fig2/fig2_eg.ipynb` |
| Figure 3 (Signature Analyzer) | | Aswini Patro | `notebooks/fig3_signatures/fig3.ipynb` |

## Contributing

1. Clone the repo and create a branch for your figure: `git checkout -b fig1-ef`
2. Put your notebook at the path in the table above. If you already started locally, copy it in.
3. Start your notebook with the loading cell above. Do not redo the preprocessing or point to an absolute path.
4. Save output figures to `results/figures/<fig>/`.
5. Run `ruff format` and `ruff check` on your notebook (PEP 8, settings in `pyproject.toml`).
6. Commit, push your branch, and open a pull request into `main`.

Never commit data files. The `.gitignore` already excludes them, so don't force-add them.
