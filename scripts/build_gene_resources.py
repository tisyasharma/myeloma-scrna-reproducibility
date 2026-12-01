"""Build the gene resources used by notebooks/00_preprocessing.ipynb.

Writes resources/gene_annotation_ens84.csv and resources/ig_locus_genes.csv
from the Ensembl release 84 GTF, the annotation behind the Cell Ranger
GRCh38-1.2.0 reference that Boiarsky et al. 2022 aligned to. Gene names are
taken from the GEO count matrix, so run scripts/download_data.sh first.

Usage:
    curl -LO https://ftp.ensembl.org/pub/release-84/gtf/homo_sapiens/Homo_sapiens.GRCh38.84.gtf.gz
    python scripts/build_gene_resources.py Homo_sapiens.GRCh38.84.gtf.gz
"""

import argparse
import gzip
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
COUNT_MATRIX = ROOT / "data" / "raw" / "GSE193531_umi-count-matrix.csv.gz"

# GRCh38 immunoglobulin loci, from the authors' Ig_genes.ipynb.
IG_LOCI = {
    "IGH": ("14", 105_586_437, 106_879_844),
    "IGL": ("22", 22_026_076, 22_922_913),
    "IGK": ("2", 88_857_361, 90_235_368),
}
ATTRIBUTE = re.compile(r'(\S+) "([^"]*)"')


def read_gtf_genes(path):
    """Return one row per gene record in a gzipped GTF."""
    rows = []
    with gzip.open(path, "rt") as gtf:
        for line in gtf:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 8)
            if fields[2] != "gene":
                continue
            attributes = dict(ATTRIBUTE.findall(fields[8]))
            rows.append(
                {
                    "gene_id": attributes["gene_id"],
                    "gene_name": attributes.get("gene_name"),
                    "chrom": fields[0],
                    "start": int(fields[3]),
                    "end": int(fields[4]),
                    "strand": fields[6],
                    "biotype": attributes.get("gene_biotype"),
                }
            )
    return pd.DataFrame(rows)


def find_ig_locus_genes(genes):
    """Return genes that start or end inside an Ig locus (authors' rule)."""
    hits = []
    for locus, (chrom, start, end) in IG_LOCI.items():
        starts_inside = genes["start"].between(start, end)
        ends_inside = genes["end"].between(start, end)
        in_locus = (genes["chrom"] == chrom) & (starts_inside | ends_inside)
        hits.append(genes[in_locus].assign(locus=locus))
    columns = [
        "gene_name",
        "locus",
        "chrom",
        "start",
        "end",
        "gene_id",
        "biotype",
    ]
    return pd.concat(hits).drop_duplicates("gene_name")[columns]


def annotate_matrix_genes(matrix_genes, genes):
    """Attach the Ensembl record of each gene in the count matrix.

    Cell Ranger made repeated gene names unique by adding "-1", so those
    names are matched without the suffix. A name that occurs more than once
    in the GTF gets its first record and is flagged as ambiguous.
    """
    known = matrix_genes.isin(genes["gene_name"])
    gtf_name = matrix_genes.where(
        known, matrix_genes.str.replace(r"-1$", "", regex=True)
    )
    first_record = genes.drop_duplicates("gene_name").set_index("gene_name")
    name_counts = genes["gene_name"].value_counts()

    table = pd.DataFrame({"gene": matrix_genes, "gtf_name": gtf_name})
    table = table.join(first_record, on="gtf_name")
    table["name_is_dedup_suffix"] = matrix_genes.ne(gtf_name)
    table["name_ambiguous_in_gtf"] = gtf_name.map(name_counts).fillna(0).gt(1)
    return table.drop(columns="gtf_name")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("gtf", type=Path, help="Homo_sapiens.GRCh38.84.gtf.gz")
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "resources",
        help="output folder (default: resources/)",
    )
    args = parser.parse_args()

    genes = read_gtf_genes(args.gtf)
    matrix_genes = pd.read_csv(COUNT_MATRIX, usecols=[0]).iloc[:, 0]

    args.out_dir.mkdir(parents=True, exist_ok=True)
    annotation = annotate_matrix_genes(matrix_genes, genes)
    annotation.to_csv(args.out_dir / "gene_annotation_ens84.csv", index=False)
    ig_genes = find_ig_locus_genes(genes)
    ig_genes.to_csv(args.out_dir / "ig_locus_genes.csv", index=False)
    print(
        f"{len(annotation):,} matrix genes annotated, "
        f"{len(ig_genes)} genes in Ig loci"
    )


if __name__ == "__main__":
    main()
