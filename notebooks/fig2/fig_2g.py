"""Recreate Figure 2G."""

import matplotlib

matplotlib.use("Agg")
import hashlib
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib.lines import Line2D
from scipy import sparse
from scipy.stats import false_discovery_control

H5AD = "../../data/processed/adata.h5ad"  # path from notebooks/fig*/
H5AD_SHA256 = (
    "61198b6e2841a637b2da9f2b8047fed5ee97010ffbed462bb233260b7c23e670"
)

with open(H5AD, "rb") as f:
    if hashlib.file_digest(f, "sha256").hexdigest() != H5AD_SHA256:
        raise ValueError("Not the shared file; run scripts/download_data.sh")
adata = sc.read_h5ad(H5AD)

# Within-patient DE: for each sample with both normal and abnormal cells,
# Wilcoxon rank-sum test of abnormal vs normal on the log-normalized data
adata = adata[adata.obs["normal_or_neoplastic"].notna()].copy()
status = adata.obs["normal_or_neoplastic"].astype(str)
# Paper's fold-change offset: half the smallest nonzero log-normalized value
offset = (
    adata.X.data.min() / 2
    if sparse.issparse(adata.X)
    else (adata.X[adata.X > 0].min() / 2)
)

results = []
for person in adata.obs["sample_ID"].cat.categories:
    in_sample = (adata.obs["sample_ID"] == person).to_numpy()
    sub = adata[in_sample].copy()
    sub.obs["status"] = status[in_sample].to_numpy()
    if sub.obs["status"].nunique() < 2:  # all normal or all abnormal
        continue
    sc.tl.rank_genes_groups(
        sub,
        "status",
        groups=["neoplastic"],
        reference="normal",
        method="wilcoxon",
        tie_correct=False,
    )
    res = sc.get.rank_genes_groups_df(sub, "neoplastic").set_index("names")
    # Scanpy-style fold change: exp(mean of log values) - 1, plus offset
    is_abn = (sub.obs["status"] == "neoplastic").to_numpy()
    mean_abn = np.expm1(np.asarray(sub.X[is_abn].mean(axis=0)).ravel())
    mean_nor = np.expm1(np.asarray(sub.X[~is_abn].mean(axis=0)).ravel())
    res["log2FC"] = pd.Series(
        np.log2((mean_abn + offset) / (mean_nor + offset)),
        index=sub.var_names,
    )
    res["qval"] = false_discovery_control(res["pvals"])  # BH across genes
    res["person"] = person
    results.append(res.rename(columns={"pvals": "pval"}))

# DEG: q < 0.1 and |log2 fold change| > log2(1.5)
degs = pd.concat(results).rename_axis("gene").reset_index()
degs = degs[(degs["qval"] < 0.1) & (degs["log2FC"].abs() > np.log2(1.5))]

# Collapse per-patient DEG rows to one row per gene and direction (up or
# down), as in the paper: the maximum is taken separately for each
degs = degs.assign(
    neg_log_p=-np.log10(degs["pval"]),
    direction=np.where(degs["log2FC"] > 0, "up", "down"),
)
grouped = degs.groupby(["gene", "direction"])
summary = pd.DataFrame(
    {
        "n_samples": grouped["person"].nunique(),
        "max_neg_log_q": grouped["neg_log_p"].max(),
        # signed maximum: for down genes this is the smallest drop
        "max_log2fc": grouped["log2FC"].max(),
    }
).reset_index()
summary = summary.set_index("gene")

# Single-sample genes plotted first so multi-sample genes sit on top
sc.set_figure_params(figsize=(6, 5), facecolor="white")
fig, axis = plt.subplots(figsize=(6.5, 5.2))
ordered = summary.sort_values("n_samples")
ramp = ["#f0d4d9", "#e5b4bc", "#cc8aa0", "#a15785", "#6e3069", "#2a1a3a"]
color_by_n = {
    n: "#d6e4f5" if n == 1 else ramp[min(n - 2, len(ramp) - 1)]
    for n in range(1, int(summary["n_samples"].max()) + 1)
}
axis.scatter(
    ordered["max_log2fc"],
    ordered["max_neg_log_q"],
    s=4.0 + 2.0 * np.minimum(ordered["n_samples"].to_numpy(dtype=float), 7),
    c=ordered["n_samples"].map(color_by_n),
    linewidths=0,
)
axis.set_xlim(-4.3, 4.3)
axis.set_ylim(0, 75)
axis.axvline(0, color="grey", linestyle=":", linewidth=1.2)
axis.grid(True, color="#dddddd", linewidth=0.8)
axis.set_axisbelow(True)

# Label the genes highlighted in the paper's Figure 2G
labeled_genes = [
    "RPS28",
    "RPLP1",
    "SSR4",
    "RPL14",
    "RPL32",
    "RPL36",
    "TPT1",
    "RPL13A",
    "RPS15",
    "RPS16",
    "RPL24",
    "HIST1H1C",
    "GNB2L1",
    "CD48",
    "CADM1",
    "TXN",
    "SOCS3",
    "FRZB",
    "RPS6",
    "PRR15",
    "AREG",
    "DDIT4",
    "NPM1",
    "PTP4A3",
    "CD59",
    "MYC",
    "ITM2C",
    "JCHAIN",
]
# Labels were overlapping, need custom offset for these
custom_offsets = {
    "RPS16": (-34, -4),
    "RPL24": (16, 12),
    "PRR15": (-6, 12),
    "AREG": (10, -14),
    "RPLP1": (18, -2),
    "ITM2C": (-30, -4),
}
center_x = summary["max_log2fc"].mean()
center_y = summary["max_neg_log_q"].mean()
# Genes whose labeled dot in the paper is the downregulated one
down_labeled = {"SSR4", "ITM2C", "TPT1"}
for gene in labeled_genes:
    direction = "down" if gene in down_labeled else "up"
    dots = summary[summary["direction"] == direction]
    if gene in dots.index:
        x = dots.loc[gene, "max_log2fc"]
        y = dots.loc[gene, "max_neg_log_q"]
        dx = x - center_x
        dy = y - center_y
        length = max((dx**2 + dy**2) ** 0.5, 1e-9)
        offset = custom_offsets.get(gene, (12 * dx / length, 12 * dy / length))
        axis.annotate(
            gene,
            (x, y),
            xytext=offset,
            textcoords="offset points",
            ha="left" if dx >= 0 else "right",
            fontsize=6,
            arrowprops={
                "arrowstyle": "-",
                "linewidth": 0.4,
                "color": "#555555",
            },
        )

# Titles, axis labels and legend
axis.set_title(
    "DEG Uniquely Discovered Using Within Patient Approach", fontsize=9
)
axis.set_xlabel("maximum log$_2$(fold change) across patients", fontsize=8)
axis.set_ylabel("maximum -log$_{10}$(p-value) across patients", fontsize=8)
axis.tick_params(labelsize=8)
levels = list(range(1, min(int(summary["n_samples"].max()), 7) + 1))
handles = [
    Line2D(
        [],
        [],
        marker="o",
        linestyle="",
        color=color_by_n[n],
        markersize=2.5 + 0.3 * n,
        label=str(n),
    )
    for n in levels
]
axis.legend(
    handles=handles,
    title="n samples\nwith DEG\ndetected",
    title_fontsize=7,
    fontsize=7,
    frameon=False,
    loc="upper left",
    bbox_to_anchor=(1.01, 1.0),
)
fig.tight_layout()

# Save figure
os.makedirs(os.path.dirname("../../results/figures/fig2/fig_2g_volcano.png"), exist_ok=True)
fig.savefig("../../results/figures/fig2/fig_2g_volcano.png", dpi=300, bbox_inches="tight")
