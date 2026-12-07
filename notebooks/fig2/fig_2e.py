"""Recreate Figure 2E."""

import hashlib
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from matplotlib.colors import LinearSegmentedColormap, to_rgba_array
from matplotlib.patches import Patch
from scipy import stats
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.special import digamma, polygamma
from scipy.stats import zscore
from statsmodels.nonparametric.smoothers_lowess import lowess

H5AD = "../../data/processed/adata.h5ad"  # path from notebooks/fig*/
H5AD_SHA256 = (
    "61198b6e2841a637b2da9f2b8047fed5ee97010ffbed462bb233260b7c23e670"
)


with open(H5AD, "rb") as f:
    if hashlib.file_digest(f, "sha256").hexdigest() != H5AD_SHA256:
        raise ValueError("Not the shared file; run scripts/download_data.sh")
adata = sc.read_h5ad(H5AD)
# 20 MGUS-2 cells have no normal/neoplastic label, so they cannot be used
adata = adata[adata.obs["normal_or_neoplastic"].notna()].copy()
counts = adata.layers["counts"]  # raw UMI counts (adata.X is log-normalized)

SAMPLE_ORDER = [
    "MM-6 normal",
    "MM-3 normal",
    "MM-4 normal",
    "SMM-2 normal",
    "SMM-8 normal",
    "SMM-9 normal",
    "MGUS-5 normal",
    "SMM-10 normal",
    "MGUS-4 normal",
    "NBM-3 normal",
    "MGUS-6 normal",
    "SMM-3 normal",
    "MGUS-1 normal",
    "MGUS-3 normal",
    "NBM-1 normal",
    "NBM-2 normal",
    "NBM-4 normal",
    "NBM-6 normal",
    "NBM-8 normal",
    "NBM-11 normal",
    "NBM-10 normal",
    "NBM-7 normal",
    "MGUS-6 abnormal",
    "MGUS-2 normal",
    "MGUS-2 abnormal",
    "SMM-4 abnormal",
    "SMM-12 abnormal",
    "SMM-5 abnormal",
    "SMM-10 abnormal",
    "MM-8 abnormal",
    "SMM-1 abnormal",
    "MGUS-3 abnormal",
    "MM-7 abnormal",
    "SMM-6 abnormal",
    "SMM-9 abnormal",
    "SMM-7 abnormal",
    "MM-1 abnormal",
    "SMM-8 abnormal",
    "SMM-11 abnormal",
    "MM-4 abnormal",
    "MM-3 abnormal",
    "MM-2 abnormal",
    "MM-5 abnormal",
    "SMM-2 abnormal",
    "MM-6 abnormal",
    "SMM-3 abnormal",
]
STAGE_COLORS = {
    "NBM": "#6495ed",
    "MGUS": "#f2d04a",
    "SMM": "#d9731a",
    "MM": "#8b1a10",
}
STATUS_COLORS = {"abnormal": "#800080", "normal": "#ffd700"}
EVENT_COLORS = {
    "translocation": "#0000ff",
    "hyperdiploidy": "#ff0000",
    "both": "#008000",
    "other/unknown": "#808080",
}
HEAT_COLORS = [
    (0.0, "#a8e0dc"),
    (0.25, "#4a4fd0"),
    (0.5, "#000000"),
    (0.75, "#b03040"),
    (1.0, "#fbd0a8"),
]

# Cell labels: the paper calls abnormal cells "neoplastic"
status = adata.obs["normal_or_neoplastic"].astype(str)
labels = pd.DataFrame(
    {
        "sample_ID": adata.obs["sample_ID"].astype(str),
        "disease_stage": adata.obs["disease_stage"].astype(str),
        "status": status.replace({"neoplastic": "abnormal"}),
    }
)
labels["pseudosample"] = labels["sample_ID"] + " " + labels["status"]
meta = labels.drop_duplicates("pseudosample").set_index("pseudosample")

# Per-sample table (sex, batch, age, iFISH results are constant per sample)
samples = adata.obs.drop_duplicates("sample_ID").set_index("sample_ID")

# Map each sample ID to its driver event using both iFISH time points
combined = (
    samples["fish_1"].astype(object).fillna("")
    + "; "
    + samples["fish_2"].astype(object).fillna("")
)
has_translocation = combined.str.contains(r"t\(\d+;\d+\)", regex=True)
has_hyperdiploidy = combined.str.contains(
    r"trisomy|tetrasomy", case=False, regex=True
)
events = pd.Series(
    np.select(
        [
            has_translocation & has_hyperdiploidy,
            has_translocation,
            has_hyperdiploidy,
        ],
        ["both", "translocation", "hyperdiploidy"],
        default="other/unknown",
    ),
    index=combined.index,
)

# Sum the counts of all cells in each pseudosample (genes x pseudosamples)
groups = pd.Categorical(labels["pseudosample"])
indicator = sp.csr_matrix(
    (np.ones(len(groups)), (np.arange(len(groups)), groups.codes))
)
sums = pd.DataFrame(
    (indicator.T @ counts).T.toarray(),
    index=adata.var_names,
    columns=groups.categories,
)

# Gene filter from the paper: drop immunoglobulin genes, genes with CPM < 5
# in every pseudosample, and genes detected in < 5% of both cell populations
cpm = sums.div(sums.sum(axis=0), axis=1) * 1e6
detected = (counts > 0).astype(np.float32).tocsr()
is_abnormal = (labels["status"] == "abnormal").to_numpy()
frac_abnormal = np.asarray(detected[is_abnormal].mean(axis=0)).ravel()
frac_normal = np.asarray(detected[~is_abnormal].mean(axis=0)).ravel()
ig_genes = pd.read_csv("../../resources/ig_locus_genes.csv")["gene_name"]
keep = (
    ~sums.index.isin(ig_genes)
    & (cpm >= 5).any(axis=1).to_numpy()
    & ((frac_abnormal >= 0.05) | (frac_normal >= 0.05))
)
expressed = sums[keep]  # the 6,521 genes the paper normalized and tested

# TMM normalization factor for every pseudosample
expressed_totals = expressed.sum(axis=0)
upper = expressed.div(expressed_totals, axis=1).quantile(0.75, axis=0)
ref = (upper - upper.mean()).abs().idxmin()
factors = {}
for sample in expressed.columns:
    if sample == ref:
        factors[sample] = 1.0
        continue
    both = (expressed[sample] > 0) & (expressed[ref] > 0)
    obs_prop = (
        expressed.loc[both, sample].to_numpy(float) / expressed_totals[sample]
    )
    ref_prop = expressed.loc[both, ref].to_numpy(float) / expressed_totals[ref]
    log_ratio = np.log2(obs_prop / ref_prop)
    log_abundance = 0.5 * (np.log2(obs_prop) + np.log2(ref_prop))
    # variance of each log ratio, written with proportions
    variance = (1 - obs_prop) / (obs_prop * expressed_totals[sample]) + (
        1 - ref_prop
    ) / (ref_prop * expressed_totals[ref])
    # edgeR trimming: drop the lowest and highest fraction of each set
    keep = np.ones(len(log_ratio), dtype=bool)
    for values, fraction in ((log_ratio, 0.3), (log_abundance, 0.05)):
        low = int(np.floor(len(values) * fraction)) + 1
        ranks = pd.Series(values).rank().to_numpy()
        keep &= (ranks >= low) & (ranks <= len(values) + 1 - low)
    factors[sample] = 2 ** (
        np.sum(log_ratio[keep] / variance[keep]) / np.sum(1 / variance[keep])
    )
factors = pd.Series(factors)
factors = factors / np.exp(np.log(factors).mean())


# Limma-Voom normalization of pseudobulk counts (log2 CPM)
effective = expressed.sum(axis=0) * factors
expr = np.log2((expressed + 0.5).div(effective + 1, axis=1) * 1e6)

# Design matrix: abnormal vs normal, adjusted for age, sex, batch and
# fresh/frozen (as in the paper). Age is only public as a 10-year range, so
# use the midpoint; the one missing NBM age gets the mean of the other NBMs.
age = (
    samples["age_range"]
    .astype(object)
    .map(
        lambda r: (
            np.mean([float(x) for x in r.split("-")])
            if isinstance(r, str)
            else np.nan
        )
    )
)
age = age.fillna(age[samples["disease_stage"] == "NBM"].mean())
owner = meta.loc[expressed.columns, "sample_ID"]
covariates = samples.loc[owner, ["sex", "batch", "fresh_or_frozen"]].astype(
    str
)
covariates["age"] = age.loc[owner].to_numpy()
covariates["abnormal"] = (
    (meta.loc[expressed.columns, "status"] == "abnormal")
    .astype(float)
    .to_numpy()
)
covariates.index = expressed.columns
design = pd.get_dummies(
    covariates,
    columns=["sex", "batch", "fresh_or_frozen"],
    drop_first=True,
    dtype=float,
)
design.insert(0, "intercept", 1.0)
x = design.to_numpy()
resid_df = x.shape[0] - x.shape[1]


def fit_weighted(y, weights):
    """Weighted least squares for every gene (row of y) at once."""
    xtwx_inv = np.linalg.inv(np.einsum("gn,np,nq->gpq", weights, x, x))
    beta = np.einsum(
        "gpq,gq->gp", xtwx_inv, np.einsum("gn,np,gn->gp", weights, x, y)
    )
    residuals = y - beta @ x.T
    variance = (weights * residuals**2).sum(axis=1) / resid_df
    return (
        beta,
        np.sqrt(np.einsum("gpp->gp", xtwx_inv)),
        variance,
        y - residuals,
    )


# voom: fit once without weights, model how the standard deviation depends on
# the mean count (lowess), and turn it into a precision weight per value
log_cpm = expr.to_numpy()
lib = effective.to_numpy() + 1
_, _, variance0, fitted0 = fit_weighted(log_cpm, np.ones_like(log_cpm))
mean_log_count = log_cpm.mean(axis=1) + np.log2(lib).mean() - np.log2(1e6)
trend = lowess(
    variance0**0.25,
    mean_log_count,
    frac=0.5,
    it=3,
    delta=0.01 * np.ptp(mean_log_count),
)
trend_x, first = np.unique(trend[:, 0], return_index=True)
fitted_log_count = fitted0 + np.log2(lib) - np.log2(1e6)
weights = 1 / np.interp(fitted_log_count, trend_x, trend[first, 1]) ** 4
beta, stdev_unscaled, variance, _ = fit_weighted(log_cpm, weights)

# eBayes: shrink each gene's variance toward a common prior (limma fitFDist)
log_var = np.log(np.maximum(variance, 1e-5 * np.median(variance)))
shifted = log_var - digamma(resid_df / 2) + np.log(resid_df / 2)
excess = shifted.var(ddof=1) - polygamma(1, resid_df / 2)
inverse = 0.5 + 1 / excess  # Newton iterations for the inverse trigamma
for _ in range(50):
    inverse += (
        polygamma(1, inverse)
        * (1 - polygamma(1, inverse) / excess)
        / polygamma(2, inverse)
    )
prior_df = 2 * inverse
prior_var = np.exp(
    shifted.mean() + digamma(prior_df / 2) - np.log(prior_df / 2)
)
post_var = (resid_df * variance + prior_df * prior_var) / (resid_df + prior_df)

# Moderated t-test of the "abnormal" coefficient, then Benjamini-Hochberg
col = list(design.columns).index("abnormal")
log_fc = beta[:, col]
t_stat = log_fc / (np.sqrt(post_var) * stdev_unscaled[:, col])
p_value = 2 * stats.t.sf(np.abs(t_stat), resid_df + prior_df)
q_value = stats.false_discovery_control(p_value, method="bh")
is_deg = (q_value < 0.1) & (np.abs(log_fc) > np.log2(1.5))
genes = expr.index[is_deg].tolist()  # the differentially expressed genes
expr = expr.loc[genes]

# Z-score each gene across pseudosamples, in the fixed sample order
zscores = pd.DataFrame(
    zscore(expr, axis=1, ddof=1), index=expr.index, columns=expr.columns
).dropna()
zscores = zscores[SAMPLE_ORDER]

# Build the four annotation color rows (stage, status, pairing, driver event)
columns = list(zscores.columns)
info = meta.loc[columns]
n_status = info.groupby("sample_ID")["status"].transform("nunique")
paired_ids = sorted(info.loc[n_status == 2, "sample_ID"].unique())
base = np.vstack(
    [plt.get_cmap("Set1")(np.arange(9)), plt.get_cmap("tab10")(np.arange(10))]
)
palette = base[np.arange(len(paired_ids)) % len(base)]
pair_color = {sid: palette[i] for i, sid in enumerate(paired_ids)}
annotations = pd.DataFrame(
    {
        "disease stage": [STAGE_COLORS[s] for s in info["disease_stage"]],
        "normal or abnormal": [STATUS_COLORS[s] for s in info["status"]],
        "paired samples": [
            pair_color.get(s, "black") for s in info["sample_ID"]
        ],
        "patient driver event": [
            EVENT_COLORS[events.get(s, "other/unknown")]
            for s in info["sample_ID"]
        ],
    },
    index=columns,
)

# Column tree: average linkage (correlation distance) that only merges
# neighbours in order
matrix = zscores.T.to_numpy()
dist = 1 - np.corrcoef(matrix)
clusters = [(i, [i]) for i in range(len(matrix))]
rows = []
for step in range(len(matrix) - 1):
    # find the pair of side-by-side clusters with the smallest average distance
    gaps = [
        float(dist[np.ix_(clusters[i][1], clusters[i + 1][1])].mean())
        for i in range(len(clusters) - 1)
    ]
    best = int(np.argmin(gaps))
    gap = gaps[best]
    (left_id, left), (right_id, right) = clusters[best], clusters[best + 1]
    rows.append([left_id, right_id, gap, len(left) + len(right)])
    clusters[best : best + 2] = [(len(matrix) + step, left + right)]
col_linkage = np.array(rows, dtype=float)
row_linkage = linkage(zscores.to_numpy(), method="average")

# Leaf order and (leaf-axis, height) line segments of each tree
col_tree = dendrogram(col_linkage, no_plot=True)
row_tree = dendrogram(row_linkage, no_plot=True)
col_order = col_tree["leaves"]
row_order = row_tree["leaves"]
col_segments = list(zip(col_tree["icoord"], col_tree["dcoord"], strict=True))
row_segments = list(zip(row_tree["icoord"], row_tree["dcoord"], strict=True))
data = zscores.iloc[row_order, col_order]
annotations = annotations.iloc[col_order]

# Figure layout
plt.rcParams["axes.grid"] = False
plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
plt.rcParams["legend.handletextpad"] = 0.4
fig = plt.figure(figsize=(8, 8), facecolor="white")
grid = fig.add_gridspec(
    6,
    3,
    width_ratios=[0.15, 1, 0.0001],
    height_ratios=[0.25, 0.04, 0.04, 0.04, 0.04, 1],
    left=0.08,
    right=0.72,
    top=0.94,
    bottom=0.2,
    wspace=0.01,
    hspace=0.02,
)
col_axis = fig.add_subplot(grid[0, 1])
annotation_axes = [fig.add_subplot(grid[i, 1]) for i in range(1, 5)]
row_axis = fig.add_subplot(grid[5, 0])
axis = fig.add_subplot(grid[5, 1])

# Draw the dendrograms; leaf positions are rescaled to 0..n-1 to line up
# with heatmap cells
for dendro_axis, segments, vertical in (
    (col_axis, col_segments, False),
    (row_axis, row_segments, True),
):
    for leaf_axis, height in segments:
        pos = [(p - 5) / 10 for p in leaf_axis]
        dendro_axis.plot(
            *((height, pos) if vertical else (pos, height)),
            color="#333333",
            linewidth=0.6,
        )
    dendro_axis.axis("off")
col_axis.set_xlim(-0.5, len(col_order) - 0.5)
row_axis.set_ylim(len(row_order) - 0.5, -0.5)
row_axis.invert_xaxis()

# Draw each annotation row
for annotation_axis, name in zip(
    annotation_axes, annotations.columns, strict=True
):
    annotation_axis.imshow(
        to_rgba_array(list(annotations[name]))[None, :, :],
        aspect="auto",
        interpolation="nearest",
    )
    annotation_axis.axis("off")
    annotation_axis.plot(
        [1.0, 1.008],
        [0.5, 0.5],
        transform=annotation_axis.transAxes,
        color="black",
        linewidth=0.8,
        clip_on=False,
    )
    annotation_axis.text(
        1.012,
        0.5,
        name,
        transform=annotation_axis.transAxes,
        va="center",
        fontsize=7,
    )

# Heatmap
image = axis.pcolormesh(
    data.to_numpy(),
    cmap=LinearSegmentedColormap.from_list("icefire", HEAT_COLORS),
    vmin=-4.0,
    vmax=4.0,
    edgecolors=(0.5, 0.5, 0.5, 0.35),
    linewidth=0.05,
    rasterized=True,
)
axis.set_xlim(0, data.shape[1])
axis.set_ylim(data.shape[0], 0)
axis.set_yticks([])
axis.set_xticks(np.arange(data.shape[1]) + 0.5)
axis.set_xticklabels(data.columns, rotation=90, fontsize=7, color="#333333")
axis.set_xlabel("normal or abnormal cell population per sample", fontsize=7)
fig.colorbar(image, cax=fig.add_axes((0.03, 0.88, 0.02, 0.1))).ax.tick_params(
    labelsize=6
)

# Legends
legend_specs = [
    ("disease stage", STAGE_COLORS, 0.76),
    ("normal or abnormal", STATUS_COLORS, 0.60),
    ("patient driver event", EVENT_COLORS, 0.46),
]
for title, colors, top in legend_specs:
    handles = [
        Patch(facecolor=col, label=name) for name, col in colors.items()
    ]
    fig.legend(
        handles=handles,
        title=title,
        alignment="left",
        loc="upper left",
        bbox_to_anchor=(0.86, top),
        frameon=False,
        fontsize=6,
        title_fontsize=6,
        handlelength=0.8,
        handleheight=0.8,
    )

# Save figure
os.makedirs(os.path.dirname("../../results/figures/fig2/fig_2e_heatmap"), exist_ok=True)
fig.savefig("../../results/figures/fig2/fig_2e_heatmap", dpi=300, bbox_inches="tight")
