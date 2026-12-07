# How `fig_2g.py` works

## Goal of the program

Recreate Figure 2G of the myeloma paper: a volcano-style scatter plot of genes that were found to be differentially expressed (DEGs) only when each patient is analyzed on their own ("within patient approach").

Each dot is one gene. Its position says how strongly it was up-regulated and how significant that was, taking the best value seen in any patient. Its color and size say in how many patients (samples) the gene was detected as a DEG. A few genes are labeled by name.

Pipeline in one sentence:

> load the processed data -> test abnormal vs normal cells inside each patient (Wilcoxon) -> keep the DEGs -> collapse to one row per gene (patients counted, best fold change, best p-value) -> scatter plot colored by patient count -> label chosen genes -> add title, axis labels and legend -> save PNG.

The script is a single flat file: no functions and no `main()`. It runs once from top to bottom (about 10 seconds), and each step is marked with a `#` comment. It needs no supplementary files: the per-patient DEG table (Supplementary Data 7) is re-derived from the processed data.

---

## The modules used (quick primer)

**`pandas`** (as `pd`)
Tables. Its main objects are:

- `DataFrame`: a table with named rows (the "index") and named columns.
- `Series`: a single labeled column (like a dict with order).

Things used here:

- `concat`: stacks several tables (one per patient) into one.
- `rename_axis(...).reset_index()`: turns the gene row labels into an ordinary column.
- `assign`: returns a copy of a table with a new column added (the original is left alone).
- `groupby("gene")`: splits the rows into groups that share the same gene name. You then pick a column from the groups and apply a summary to it, such as `.nunique()` (count of distinct values) or `.max()`. The result has one entry per group, labeled by the group name.
- `sort_values`: orders the rows by a column.
- `.map`: replaces each value in a Series by looking it up in a dict.
- `.loc[row_label, column_label]`: picks a value by label.
- `.index`: the row labels. `gene in summary.index` asks "is this gene a row label?"
- `.mean()`, `.max()`: summary of a column.

**`numpy`** (as `np`)
Fast math on whole arrays at once (no for-loops). Used here for `log10` and `log2` (applied to whole columns), `expm1` (undo a `log1p`), `minimum` (element-by-element smaller of two things), and `to_numpy`, which converts a pandas column into a plain numpy array.

**`scipy`**
`scipy.sparse` is used only to ask whether the expression matrix is stored sparsely. `scipy.stats.false_discovery_control` applies the Benjamini-Hochberg correction, turning p-values into q-values (false discovery rates).

**`matplotlib`** (`matplotlib.pyplot` as `plt`, plus `Line2D`)
The plotting library. A *Figure* is the whole canvas; an *Axes* (called `axis` in this program) is one plotting area on it. Used here:

- `plt.subplots`: creates a Figure and one Axes together.
- `axis.scatter`: draws dots.
- `axis.annotate`: draws a text label with an optional line (arrow) pointing at a spot.
- `Line2D`: a line/marker object. Here it is used with no data (`[], []`) purely to build a legend entry: a colored dot with a label.
- `matplotlib.use("Agg")`: tells matplotlib to draw into image files only, with no pop-up window. This must be called before `pyplot` is imported, which is why the imports are in an unusual order (see "Things worth knowing").

**`scanpy`** (as `sc`)
A library for single-cell data analysis. It does three jobs here: `sc.read_h5ad` loads the processed data, `sc.tl.rank_genes_groups` runs the per-patient Wilcoxon test, and `sc.get.rank_genes_groups_df` pulls the test results into a table. `sc.set_figure_params(...)` also sets matplotlib's global style.

**`hashlib`, `os`** (standard library)
`hashlib` computes the SHA-256 checksum of the data file. `os` makes the output folder.

---

## The input data

The script reads one file, `data/processed/adata.h5ad`, an AnnData object with 29,387 cells x 22,273 genes. It replaces `supplementary_data/supp_data_7.xlsx`, which the script used to read. The pieces used are:

| Piece | Meaning |
|---|---|
| `adata.X` | Log-normalized expression, one row per cell (what the Wilcoxon test and fold changes use). |
| `adata.var_names` | Gene symbols. |
| `adata.obs["sample_ID"]` | Which patient (sample) each cell came from. |
| `adata.obs["normal_or_neoplastic"]` | Whether the cell is labeled `normal` or `neoplastic` (abnormal). 20 cells have no label and are dropped. |

`adata.layers["counts"]` (raw counts) is not used here.

---

## The script, section by section

### Imports, constants and loading
The file starts with a docstring. `matplotlib.use("Agg")` has to run before `pyplot` is imported (see "Things worth knowing"), so the imports are in an unusual order.

- `FIGURE` is the output path, `../../results/figures/fig2/fig_2g_volcano.png`.
- `H5AD` is the data path and `H5AD_SHA256` its expected checksum. The script hashes the file and raises an error if it is not the shared file (the fix is `scripts/download_data.sh`).
- `adata = sc.read_h5ad(H5AD)` loads it.

### Within-patient DE (replaces Supplementary Data 7)
This follows the paper's Methods ("Within-patient differential expression testing").

1. **Drop unlabeled cells.** `adata.obs["normal_or_neoplastic"].notna()` keeps only cells labeled normal or neoplastic.
2. **Fold-change offset.** `offset` is half the smallest nonzero value in `adata.X`. The paper does the same to stop tiny expression values inflating fold changes. Here it is 0.1263, matching the paper's 0.126.
3. **Loop over samples.** For each `sample_ID`, the script takes that sample's cells (`sub`). If the sample has only normal or only abnormal cells it is skipped (the paper excludes these too). That leaves 11 samples, of which 10 end up with DEGs (MGUS-2 has none).
4. **Wilcoxon test.** `sc.tl.rank_genes_groups(... method="wilcoxon", reference="normal")` compares abnormal against normal cells for every gene and gives a p-value per gene. `tie_correct=False` is scanpy's default.
5. **Fold change.** Scanpy's formula: take the mean of the log values in each group, undo the log with `expm1`, add `offset`, divide abnormal by normal and take log2. The fold change is positive when the gene is higher in abnormal cells. Note the mean is taken *before* undoing the log (a geometric-style mean), not after.
6. **q-values.** `false_discovery_control` applies Benjamini-Hochberg across all genes tested in that sample.
7. `results` collects one table per sample.

Finally the tables are stacked into `degs` (one row per gene and patient) and filtered to DEGs: **q < 0.1 and |log2 fold change| > log2(1.5)**. The columns used afterwards are:

| Column | Meaning |
|---|---|
| `gene` | Gene symbol. The same gene appears once for each patient it is a DEG in. |
| `person` | Which patient the row comes from. |
| `pval` | Wilcoxon p-value in that patient (smaller = more significant). |
| `log2FC` | log2 fold change in that patient (positive = higher in the abnormal cells). |

### Collapse per-patient rows to one row per gene and direction
The paper takes the maximum "separately for upregulated and downregulated instances of DEGs". A gene that is up in some patients and down in others therefore gets **two dots**.

1. `degs.assign(...)` adds `neg_log_p`, which is -log10 of the p-value (p = 0.01 becomes 2, p = 0.000001 becomes 6, so bigger means more significant), and `direction`, which is `"up"` if `log2FC > 0` and `"down"` otherwise.
2. `degs.groupby(["gene", "direction"])` groups the rows by gene and direction.
3. `summary` has one row per group, with three columns:
   - `n_samples`: how many different patients the gene is a DEG in, in that direction.
   - `max_neg_log_q`: the largest -log10(p) across those patients.
   - `max_log2fc`: the signed maximum log2 fold change. For up genes this is the biggest rise. For down genes it is the *smallest drop* (the value closest to zero), because the maximum of negative numbers is the least negative. This matches the paper's plot.
4. `reset_index().set_index("gene")` leaves genes as row labels (a gene can now appear twice) with `direction` as a column.

The column is called `..._q` but is computed from `pval`, so it really is a p-value. See "Things worth knowing".

### Draw order, colors and scatter
1. **Style and canvas.** `sc.set_figure_params(...)` applies scanpy's global style (white background). `plt.subplots(figsize=(6.5, 5.2))` then creates the actual figure, 6.5 x 5.2 inches. (The `figsize=(6, 5)` given to scanpy is overridden by this call.)
2. **Draw order.** `ordered = summary.sort_values("n_samples")` sorts the genes from fewest patients to most. Matplotlib draws dots in the order given and later dots sit on top, so genes found in many patients end up on top of single-patient genes.
3. **Colors.**
   - `ramp` is a list of six colors going from pale pink to very dark purple.
   - `color_by_n` is a dict built with a *dict comprehension* (`{key: value for n in range(...)}`): patient count -> color. A count of 1 is light blue. A count of 2 or more uses `ramp[n - 2]`. `min(n - 2, len(ramp) - 1)` stops the index running off the end of the list, so every count of 7 or more shares the darkest color.
   - The range goes up to the largest `n_samples` in the data (`int(summary["n_samples"].max())`).
4. **Scatter.** `axis.scatter(x, y, s=..., c=..., linewidths=0)`:
   - x is `max_log2fc`, y is `max_neg_log_q`.
   - `s` is the dot area: `4 + 2 * min(n, 7)`, so dots grow with the patient count up to a limit. `np.minimum(..., 7)` does the "min with 7" on the whole column at once. `to_numpy(dtype=float)` makes it a plain float array first.
   - `c=ordered["n_samples"].map(color_by_n)` looks up each gene's color from its patient count.
   - `linewidths=0` removes the outline around each dot.
5. **Axes decoration.**
   - `set_xlim(-4.3, 4.3)` and `set_ylim(0, 75)` fix the plotted range (matching the paper's figure). Genes outside it are cut off.
   - `axvline(0, ...)` draws a dotted vertical grey line at log2 fold change = 0.
   - `grid(True, ...)` adds light grey grid lines, and `set_axisbelow(True)` puts them behind the dots.

### Label the genes highlighted in the paper
- `labeled_genes` is a hard-coded list of the gene names to label (copied from the paper's figure).
- `custom_offsets` is a dict of hand-picked label positions for the few genes whose labels overlapped others. Each value is `(x, y)` in *points* (a printing unit, 1/72 inch) away from the dot.
- `down_labeled` is the set of genes (SSR4, ITM2C, TPT1) whose labeled dot in the paper is the downregulated one. Every other label goes on the upregulated dot.
- `center_x` and `center_y` are the mean x and y of all dots: the middle of the cloud.

A `for gene in labeled_genes:` loop then goes through the list. It picks the dots in the gene's direction (`down` for the three genes in `down_labeled`, otherwise `up`) and skips the gene if it has no dot there (so missing genes cause no error). For each remaining gene:

1. `x` and `y` are the gene's dot position, found with `.loc`.
2. `dx` and `dy` are how far the dot is from the middle of the cloud, and `length` is that distance (Pythagoras: `(dx**2 + dy**2) ** 0.5`). `max(..., 1e-9)` stops the next division from ever dividing by zero.
3. `offset`: if the gene has a custom offset, use it. Otherwise use `(12 * dx / length, 12 * dy / length)`, which is a step of 12 points pointing *away from the middle of the cloud*. This pushes labels outward so they sit in open space instead of on top of the dots. `dict.get(key, default)` is what picks the custom value or falls back to the default.
4. `axis.annotate(...)` draws the label:
   - `gene` is the text and `(x, y)` is the spot it points to.
   - `xytext=offset` with `textcoords="offset points"` puts the text that many points away from `(x, y)` (rather than at data coordinates).
   - `ha="left" if dx >= 0 else "right"` aligns the text so it extends away from the dot: labels right of the center grow rightward, labels left of it grow leftward.
   - `arrowprops` draws a thin grey line from the text to the dot. `arrowstyle="-"` means a plain line with no arrowhead.

### Titles, axis labels and legend
1. The title and axis labels are set. The `$_2$` and `$_{10}$` pieces are matplotlib math text that makes subscripts: log$_2$ is log₂. `tick_params(labelsize=8)` sets the tick number size.
2. **Legend.**
   - `levels` is `1, 2, ... up to 7` (or fewer if the data's maximum is lower).
   - `handles` holds one `Line2D` per level: a legend dot of that level's color and a size that grows a bit with `n`. `label=str(n)` is its text.
   - `axis.legend(...)` shows them. `loc="upper left"` with `bbox_to_anchor=(1.01, 1.0)` anchors the legend's upper-left corner just outside the right edge of the plot (x = 1.01 of the axes width), so it does not cover any dots. `frameon=False` removes the box around it.
3. `fig.tight_layout()` adjusts the spacing so labels are not clipped.

### Save
`os.makedirs(...)` first creates the output folder if needed. Then `fig.savefig(FIGURE, dpi=300, bbox_inches="tight")` writes `results/figures/fig2/fig_2g_volcano.png`. It saves the image at 300 dots per inch, trimming extra whitespace around it (this is also what keeps the outside-the-axes legend in the saved file).

Because the script is flat, there is no `if __name__ == "__main__":` guard. Running `python fig_2g.py` runs everything, and importing the file would run everything too.

---

## Data flow summary

```
adata.h5ad --> SHA-256 check --> read_h5ad --> adata
adata --> per-sample Wilcoxon + fold change + BH --> degs (one row per gene + patient)
degs --> assign + groupby --> summary (one row per gene:
                                       n_samples, max_neg_log_q, max_log2fc)
summary --> sort + scatter --> dots (+ gene labels, title, legend) --> fig
fig --> savefig --> results/figures/fig2/fig_2g_volcano.png
```

---

## Things worth knowing

- **Flat script, lowercase variables.** The file has no functions or `main()`, matching the style used by classmates. Only the constants (`FIGURE`, `H5AD`, `H5AD_SHA256`) are upper case.
- **Odd import order.** `matplotlib.use("Agg")` has to run before `pyplot` is imported, so the code imports `matplotlib`, calls `use`, and only then imports the rest.
- **Re-derived, not copied.** The per-patient DEG table is recomputed from `adata.h5ad`. Checked against Supplementary Data 7 (kept outside the script, as a test only): the p-values agree to 3 significant figures, log2 fold changes correlate at 1.000, and 3,016 of the paper's 3,024 (gene, patient) DEG calls are reproduced. The script finds 3,142 calls in total (1,794 genes against the paper's 1,760, before the up/down split), so it has about 126 extra calls near the q and fold-change cut-offs. The plot is very close to the paper's, but the numbers are not guaranteed to match exactly.
- **"q" vs "p".** The column `max_neg_log_q` talks about a q-value in its name, but the data is `pval`, and the plot's y-axis label correctly says p-value. Only the variable name is misleading.
- **"Maximum" is taken separately.** The highest fold change and the highest significance for a gene may come from different patients. The dot's position is a combination of the best of each, not one patient's result.
- **Plot range is fixed.** The axis limits (-4.3 to 4.3 and 0 to 75) are copied from the paper. A gene beyond those limits would not be visible.
- **Labels are copied from the paper.** The list of labeled genes and the custom offsets are hand-chosen to match the published figure, not computed from the data.
- **Dot size and color cap out at 7 patients.** Genes found in 7 or more patients all look the same (darkest color, largest size), and the legend stops at 7.
- **Running it.** From `notebooks/fig2/`, run `python fig_2g.py`. It takes about 10 seconds and writes `results/figures/fig2/fig_2g_volcano.png`. `data/processed/adata.h5ad` must exist (see `scripts/download_data.sh`).
- **Linting.** The file passes `ruff format` and `ruff check` (the project linter, 79-character lines).
- **Issues fixed.** ITM2C and SSR4 used to land on the wrong side of the plot, because the maximum was taken over all rows of a gene together and the upregulated rows won. Splitting by direction, and labeling their downregulated dots, puts SSR4, TPT1 and ITM2C where the paper has them.
