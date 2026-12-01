#!/usr/bin/env bash
# Downloads the processed UMI count matrix and cell metadata for GSE193531 from GEO.
set -euo pipefail

GEO_URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193531/suppl"
RAW_DIR="$(cd "$(dirname "$0")/.." && pwd)/data/raw"

mkdir -p "$RAW_DIR"

for file in GSE193531_umi-count-matrix.csv.gz GSE193531_cell-level-metadata.csv.gz; do
    if [[ -f "$RAW_DIR/$file" ]]; then
        echo "Skipping $file, already downloaded"
    else
        echo "Downloading $file"
        curl -fL --retry 3 -o "$RAW_DIR/$file" "$GEO_URL/$file"
    fi
done
