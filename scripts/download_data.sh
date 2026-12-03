#!/usr/bin/env bash
# Downloads the inputs for this project into data/:
#   1. GEO GSE193531 processed UMI count matrix + cell metadata          -> data/raw/
#   2. Boiarsky et al. 2022 Supplementary Data 2 (clinical) and 3 (QC)  -> data/raw/
#   3. The shared preprocessed AnnData (GitHub release data-v1)         -> data/processed/
# Usage: bash scripts/download_data.sh            (everything)
#        bash scripts/download_data.sh --raw-only (skip the shared adata.h5ad)
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
RAW_DIR="$ROOT/data/raw"
PROC_DIR="$ROOT/data/processed"
mkdir -p "$RAW_DIR" "$PROC_DIR"

fetch() {  # fetch <url> <dest>
    if [[ -f "$2" ]]; then
        echo "Skipping $(basename "$2"), already downloaded"
    else
        echo "Downloading $(basename "$2")"
        curl -fL --retry 3 -o "$2" "$1"
    fi
}

GEO_URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193531/suppl"
for file in GSE193531_umi-count-matrix.csv.gz GSE193531_cell-level-metadata.csv.gz; do
    fetch "$GEO_URL/$file" "$RAW_DIR/$file"
done

SUPP_URL="https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-33944-z/MediaObjects"
fetch "$SUPP_URL/41467_2022_33944_MOESM5_ESM.xlsx" "$RAW_DIR/boiarsky2022_supp_table2_clinical.xlsx"
fetch "$SUPP_URL/41467_2022_33944_MOESM6_ESM.xlsx" "$RAW_DIR/boiarsky2022_supp_table3_sample_qc.xlsx"

[[ "${1:-}" == "--raw-only" ]] && exit 0

# Shared preprocessed object. Built once by notebooks/00_preprocessing.ipynb; everyone uses this copy.
REPO="tisyasharma/myeloma-scrna-reproducibility"
TAG="data-v1"
SHA256="61198b6e2841a637b2da9f2b8047fed5ee97010ffbed462bb233260b7c23e670"
H5AD="$PROC_DIR/adata.h5ad"
if [[ ! -f "$H5AD" ]]; then
    echo "Downloading adata.h5ad (release $TAG, ~217 MB)"
    # The repo is private, so the GitHub CLI (logged in with `gh auth login`)
    # is the reliable way to download release files.
    if command -v gh >/dev/null 2>&1; then
        gh release download "$TAG" --repo "$REPO" --pattern adata.h5ad --dir "$PROC_DIR"
    elif curl -fL --retry 3 -o "$H5AD.part" "https://github.com/$REPO/releases/download/$TAG/adata.h5ad"; then
        mv "$H5AD.part" "$H5AD"
    else
        rm -f "$H5AD.part"
        echo "Could not download adata.h5ad. Either install the GitHub CLI and run" >&2
        echo "'gh auth login', or download adata.h5ad from the $TAG release page on" >&2
        echo "GitHub into data/processed/. Then run this script again." >&2
        exit 1
    fi
fi
if command -v sha256sum >/dev/null 2>&1; then got=$(sha256sum "$H5AD" | cut -d' ' -f1); else got=$(shasum -a 256 "$H5AD" | cut -d' ' -f1); fi
if [[ "$got" == "$SHA256" ]]; then
    echo "adata.h5ad checksum OK"
else
    echo "ERROR: adata.h5ad checksum mismatch (got $got). Delete it and re-run this script." >&2
    exit 1
fi
