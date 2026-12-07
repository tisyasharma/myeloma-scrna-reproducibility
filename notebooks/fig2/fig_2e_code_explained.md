Had Claude generate this to explain how it works.
# How `fig_2e.py` works

## Goal of the program

Recreate Figure 2E of the myeloma paper: a clustered heatmap of the differentially expressed genes (DEGs) between abnormal and normal plasma cells across "pseudosamples". The DEGs are re-derived inside the script with a limma-voom-style test (657 genes; the paper lists 764).

A pseudosample is all the normal cells, or all the abnormal cells, of one patient sample, added together into one bulk-like expression profile (e.g. "MM-6 normal", "MM-6 abnormal"). The heatmap has 46 columns (the pseudosamples) and 657 rows (the genes), with a dendrogram (clustering tree) on top and on the left, and colored annotation strips above the heatmap.

Pipeline in one sentence:

> single-cell counts -> sum into pseudosamples -> filter + TMM + voom -> limma-style DE test -> z-score the DEGs -> cluster -> draw -> save PNG.

The script is a flat file with no `main()`; the only function is the small helper `fit_weighted` in the DE step. It runs once from top to bottom, and each step is marked with a `#` comment.

---

## The modules used (quick primer)

**`pandas`** (as `pd`)
Tables. Its main objects are:

- `DataFrame`: a table with named rows (the "index") and named columns.
- `Series`: a single labeled column/row (like a dict with order).

Things used here: `read_csv` (load the Ig gene list), `get_dummies` (turn categories like batch into 0/1 columns), `set_index` (choose which column labels the rows), `.loc[rows, cols]` (select by label), `.iloc[...]` (select by position number), `groupby` (split rows into groups and combine each, e.g. sum), `.T` (transpose: swap rows and columns), `.replace` (convert values), `.fillna` (replace missing values), `.str.contains` (test text against a pattern), `.div` (divide with alignment along an axis), `.quantile`, `.rank`, `.idxmin` (label of the smallest value).

In many calls `axis=0` means "down the rows, per column" and `axis=1` means "across the columns, per row".

**`numpy`** (as `np`)
Fast arrays of numbers and math on whole arrays at once. Used for `log2`, `floor`, `sum`, `argmin` (position of the smallest value), `corrcoef` (correlation matrix), `np.ix_` (pick a sub-block of a matrix by a list of rows and a list of columns), `vstack` (stack arrays on top of each other), `select` (pick a value per row from the first condition that is true), and `np.array`.

**`scanpy` / `anndata`**
`sc.read_h5ad` loads the shared `adata`: `adata.obs` is the per-cell table, `adata.var_names` the genes, `adata.layers["counts"]` the raw counts matrix (sparse).

**`scipy.sparse`, `scipy.special`, `scipy.stats`, `statsmodels`**
`sparse` builds the cells x pseudosamples indicator used to sum counts. `special` (`digamma`, `polygamma`) is used in the empirical-Bayes variance prior. `stats.t` gives p-values and `stats.false_discovery_control` the Benjamini-Hochberg q-values. `statsmodels`' `lowess` fits the voom mean-variance trend.

**`scipy.cluster.hierarchy`** (`linkage`, `dendrogram`)
Hierarchical clustering. `linkage(...)` repeatedly merges the two closest items/clusters and returns a "linkage matrix": one row per merge with `[id of cluster A, id of cluster B, distance between them, number of items in the new cluster]`. `dendrogram(...)` turns that matrix into the coordinates of the tree's lines and the left-to-right order of the leaves.

**`scipy.stats.zscore`**
Standardizes values: subtract the mean, divide by the standard deviation. Here it is applied to each gene (row) across the samples.

**`matplotlib`** (`matplotlib.pyplot` as `plt`, plus colors and patches)
The plotting library. A *Figure* is the whole canvas; an *Axes* (called `axis` and `*_axis` in this program) is one plotting area on it. Used here:

- `LinearSegmentedColormap`: builds a smooth color scale from color stops.
- `to_rgba_array`: converts color names/hex codes into numeric RGBA rows.
- `Patch`: a small colored square used as a legend swatch.
- `fig.add_gridspec`: splits the canvas into a grid of cells so that several Axes can be lined up precisely.
- `plt.rcParams`: matplotlib's global style settings (see "Figure layout").

---

## Constants (top of the file)

| Constant | Meaning |
|---|---|
| `H5AD`, `H5AD_SHA256` | Path to the shared `adata.h5ad` and its expected checksum; the script stops if the file does not match. |
| `IG_GENES` | `resources/ig_locus_genes.csv`, the immunoglobulin genes removed by the gene filter. |
| `FIGURE` | Output path of the PNG (`results/figures/fig2/fig_2e_heatmap`). |
| `SAMPLE_ORDER` | The exact left-to-right order of the 46 columns, copied from the paper's figure. See "Column tree" for how this order is used. |
| `STAGE_COLORS` | A dict: disease stage -> color (NBM = normal bone marrow, MGUS, SMM, MM). Used for the annotation strip and the legend. |
| `STATUS_COLORS` | Colors for "abnormal" (purple) and "normal" (gold). |
| `EVENT_COLORS` | Colors for the patient driver event: translocation, hyperdiploidy, both, or other/unknown. |
| `HEAT_COLORS` | `(position, color)` stops for the heatmap color scale. Positions run 0..1 and map to z-scores -4..4, so 0.5 (black) is z = 0. |

These stay in `UPPER_CASE` because they are true constants. The rest of the module-level variables are lowercase.

---

## The script, section by section

### Load the data
`adata` is the shared preprocessed AnnData (`data/processed/adata.h5ad`, SHA-256 checked). The script uses only this file plus `resources/ig_locus_genes.csv`; no supplementary Excel files or raw matrix are read. `adata.layers["counts"]` holds the raw UMI counts (identical to the GEO matrix; `adata.X` is log-normalized and is not used). 20 MGUS-2 cells have no normal/neoplastic label and are dropped.

### Cell labels
`labels` has one row per cell from `adata.obs`: `sample_ID`, `disease_stage`, `status` ("neoplastic" renamed "abnormal") and `pseudosample` (e.g. `"SMM-2 abnormal"`). `meta` is the same table with one row per pseudosample, and `samples` is `adata.obs` with one row per patient sample (sex, batch, age, iFISH are constant per sample).

### Driver event per sample
The iFISH text comes from `samples["fish_1"]` and `["fish_2"]` (categoricals converted to text, missing -> empty). The regexes and `np.select` are unchanged: `t(x;y)` -> translocation, trisomy/tetrasomy -> hyperdiploidy, both, or other/unknown.

### Sum counts per pseudosample
A sparse cells x pseudosamples indicator matrix multiplied by the counts layer gives `sums`, a genes x 46 table of summed raw counts (about a second; the old chunked CSV read took ~75 s).

### Gene filter (before TMM)
The paper's filter: remove immunoglobulin genes, genes with CPM < 5 in every pseudosample, and genes detected in < 5% of both abnormal and normal cells (cell level, from the counts layer). This leaves exactly the paper's 6,521 genes (`expressed`).

### TMM normalization factors
Calculates the TMM ("trimmed mean of M-values") factor of every pseudosample. TMM corrects for composition differences (e.g. a few very highly expressed genes in one sample squeezing everything else down). It uses the filtered counts in `expressed`.

Setup:

- `expressed_totals` = each pseudosample's filtered library size.
- `upper` = each sample's 75th percentile of gene proportions. The reference sample `ref` is the one whose 75th percentile is closest to the mean of all of them (`idxmin` of the absolute difference).

Then a `for sample in expressed.columns` loop goes over every sample:

- The reference gets exactly `1.0`.
- Every other sample is compared with the reference:
  - `both`: use only genes with counts > 0 in both samples.
  - `obs_prop` / `ref_prop`: each gene's share (proportion) of its sample's total counts.
  - `log_ratio` ("M"): `log2(obs_prop / ref_prop)`.
  - `log_abundance` ("A"): the average log2 proportion of the two samples.
  - `variance`: an approximate variance of each log ratio, `(1 - p) / (p * total)` summed for the two samples. Genes with small counts are noisier (larger variance).
  - `keep`: starts as all True, then an inner loop over `(log_ratio, 0.3)` and `(log_abundance, 0.05)` trims 30% of the log ratios and 5% of the abundances, and keeps only genes that pass both (see below).
  - The factor is the weighted mean of the kept log ratios (weights = 1 / variance, so reliable genes count more), converted back from log2 with `2 ** value`.

Finally the dict is turned into a Series and divided by its geometric mean (`exp` of the mean of the logs) so that the factors multiply to about 1. The result is `factors`: pseudosample -> factor.

**The trimming (inner loop).** For each set of values, `low = floor(n * fraction) + 1`, and `rank()` ranks the values from smallest to largest. A value is kept if its rank is between `low` and `n + 1 - low`, so the lowest and highest `fraction` of values are dropped and the middle ones stay. (Example: fraction 0.3 keeps roughly the middle 40%.) This is the "trimming" of extreme values that edgeR does.

**Why ranks and not sorting:** the counts are small integers, so many log ratios are exactly tied. `pandas.rank` gives tied values the same (average) rank, which is how edgeR treats them. A simpler sort-and-slice version trims different tied values, which changed the TMM factors by up to about 0.019 and visibly changed the clustering. So the rank version was deliberately kept.

### Limma-voom and differential expression (replaces Supplementary Data 6)
The 764-gene list from the paper (Supp Data 6) is no longer read; the DEGs are re-derived from the paper's recipe, in Python because R is not available:

1. `expr` = log2 CPM with effective library size (filtered counts x TMM factor), as voom does.
2. `design`: intercept, abnormal (the tested effect), age, sex, batch, fresh/frozen. Age is public only as a 10-year range, so the midpoint is used; the one missing NBM age is the mean of the other NBMs.
3. `fit_weighted` does weighted least squares for all genes at once. voom: fit unweighted, lowess-smooth sqrt(sd) against mean log count, and use 1/trend^4 as precision weights, then refit.
4. eBayes: shrink each gene's variance toward a prior estimated from all genes (limma's fitFDist), then a moderated t-test for the abnormal coefficient and Benjamini-Hochberg q-values.
5. DEG: q < 0.1 and |log2 FC| > log2(1.5). `genes` is this list and `expr` is cut to it.

**Match with the paper.** This finds 657 DEGs, 577 of them in the paper's 764. The gene filter matches exactly, logFC correlates 0.999 and t 0.994 with Supp Data 6. The remaining gap probably comes from the authors using exact ages (not public). Alternatives tried (other age/batch coding, no voom weights, TMM on all genes, eBayes trend, dropping tiny pseudosamples) were all worse. So the heatmap has 657 rows, not 764.

**Why TMM can't simply be removed:** TMM gives each sample its own scaling factor, so it shifts each column of the log table by a different amount. The per-gene z-score later cannot cancel a shift that differs between samples.

### Z-scores
`scipy.stats.zscore(expr, axis=1, ddof=1)` standardizes each gene (row) across samples (`ddof=1` = sample standard deviation). This is the "z-scored per gene" from the figure legend. The result is a plain array, so it is wrapped back into a DataFrame with the original row and column labels, and `dropna()` removes any gene with an undefined value (e.g. no variance). Then `zscores[SAMPLE_ORDER]` selects and orders the 46 columns.

### Annotation colors
Builds `annotations`, a table of COLORS (not numbers) for the four colored strips above the heatmap, one row per pseudosample (in `columns` order, the names of the z-score columns):

- `meta` is one row per pseudosample (built from `labels` earlier); `.loc[columns]` puts them in the heatmap's column order (this is `info`).
- **paired samples:** a patient is "paired" if both their normal and abnormal pseudosamples exist (`groupby` sample_ID, count distinct status values == 2). Each paired patient gets a color from a palette made by stacking matplotlib's `Set1` and `tab10` color lists (cycling with `%` if there are more patients than colors). Unpaired samples are black.
- **disease stage:** looked up directly in the `STAGE_COLORS` dict.
- **normal or abnormal:** `STATUS_COLORS` lookup.
- **patient driver event:** `events.get(sample_ID, "other/unknown")` finds the event (with a default if the sample is missing), then looks up its color in `EVENT_COLORS`.

### Column tree (forced order)
Builds the column dendrogram, but in a way that respects the fixed `SAMPLE_ORDER`. Normal clustering decides the leaf order itself; here the order is already known from the paper, and we need a tree that goes with it. So:

- `matrix` is the transposed z-scores, so rows are pseudosamples. `dist` = 1 - correlation between every pair of rows (`np.corrcoef`). Highly correlated samples are "close".
- `clusters` starts as one cluster per sample, kept in left-to-right order. Each is `(id, [member positions])`.
- Loop (one pass per merge, 45 in all):
  1. `gaps` = the average distance between every pair of **side-by-side** clusters. `np.ix_` pulls out the block of distances between every member of the left cluster and every member of the right one, and `.mean()` averages it (the "average linkage" distance).
  2. `best` = `np.argmin(gaps)`, the position of the closest neighboring pair, and `gap` is its distance.
  3. Record the merge as a row `[left id, right id, distance, size]` in `rows`, and replace the two clusters with one merged cluster whose new id is `len(matrix) + step` (the same numbering scipy uses). Because only neighbors can merge, the final leaf order is guaranteed to equal the input order.

`col_linkage` is the finished scipy-style linkage matrix.

### Row tree
`row_linkage = linkage(zscores.to_numpy(), method="average")` is scipy's regular clustering on the DEG rows. Here scipy chooses the order itself (default distance is Euclidean). So the gene order in the figure comes from this clustering, not from any list.

### Leaf order and line segments
`dendrogram(..., no_plot=True)` computes each tree's geometry without drawing it. For each tree:

- `col_order` / `row_order` is `leaves`, the order of the observations along the tree. Because the samples were already put in `SAMPLE_ORDER`, `col_order` is just 0, 1, 2, ... in that order.
- `col_segments` / `row_segments` is a list of line segments: `icoord` = positions along the leaf axis, `dcoord` = heights (merge distances), zipped into pairs per segment.

`data = zscores.iloc[row_order, col_order]` reorders the table by position, and `annotations` is reordered with the same column order.

### Figure layout
1. **Style settings** (`plt.rcParams`): grid lines off, the font list set to Arial/Helvetica first (falling back to DejaVu Sans), and the legend text padding set to 0.4.
2. `fig.add_gridspec(6, 3, ...)` creates a 6-row x 3-column grid:
   - row 0, middle column: column dendrogram (`col_axis`)
   - rows 1-4, middle: the four annotation strips (`annotation_axes`)
   - row 5, left column: row dendrogram (`row_axis`)
   - row 5, middle column: the heatmap itself (`axis`)
   - third column: an almost zero-width spacer

   `width_ratios` / `height_ratios` set relative sizes, and `left` / `right` / `top` / `bottom` / `wspace` / `hspace` set the margins and gaps. The figure is created with `figsize=(8, 8)` and `facecolor="white"`. Each Axes is made with `fig.add_subplot(grid[row, col])`.

### Draw the dendrograms
One loop handles both trees, over `(col_axis, col_segments, False)` and `(row_axis, row_segments, True)`. scipy places leaves at positions 5, 15, 25, ...; `(p - 5) / 10` rescales them to 0, 1, 2, ... so each leaf lines up with one heatmap cell. For the left (row) dendrogram `vertical=True`, which swaps x and y so the tree grows sideways. The expression `plot(*((height, pos) if vertical else (pos, height)))` picks the argument order, with `*` unpacking the pair into the two arguments x and y. `axis("off")` hides the frame and ticks.

After the loop, `set_xlim` / `set_ylim` force the dendrograms to span exactly the same range as the heatmap cells, and `invert_xaxis` makes the row tree open toward the heatmap.

### Draw the annotation strips
For each of the four thin Axes and each annotation column: converts the color list to an RGBA array, reshapes it to one row of colored pixels (`[None, :, :]` adds a leading dimension of size 1), and shows it with `imshow` (image display) with `aspect="auto"` so it stretches to the Axes and `interpolation="nearest"` so cells stay crisp blocks. It then hides the frame and adds a small tick mark and the strip's name on the right side. `transform=transAxes` means those coordinates are fractions of the Axes (0-1) rather than data values; `clip_on=False` lets the tick and text appear outside the Axes.

### Heatmap
1. `axis.pcolormesh(...)` paints the heatmap: one colored rectangle per value, using the "icefire" colormap built from `HEAT_COLORS`, fixed to the range -4..4 (`vmin` / `vmax`), with faint grey cell borders and `rasterized=True` so the many rectangles are saved as one image.
2. Limits are set so the heatmap fills exactly the cells (`set_xlim(0, n)`, `set_ylim(n, 0)`, which puts row 0 at the top).
3. Tick labels: no row ticks; column ticks at cell centers (+ 0.5) with the pseudosample names rotated 90 degrees. The x label is "normal or abnormal cell population per sample".
4. A colorbar is drawn in a small hand-placed Axes (`fig.add_axes` takes `(left, bottom, width, height)` in figure fractions).

### Legends
A `for` loop over `legend_specs` draws three legends (disease stage, normal/abnormal, patient driver event) at fixed positions on the right side of the figure (`bbox_to_anchor` is the corner position as a fraction of the figure; `top` is its height). Each entry is a `Patch` (colored square) plus its label. `alignment="left"` left-aligns the legend title.

### Save
`fig.savefig(FIGURE, ...)` writes `results/figures/fig2/fig_2e_heatmap.png` (folder created if needed) at 300 dots per inch, trimming extra whitespace.

Because the script is flat, there is no `if __name__ == "__main__":` guard. Running `python fig_2e.py` runs everything, and importing the file would run everything too.

---

## Data flow summary

```
adata.obs            --> labels, meta, samples, events (fish_1/fish_2)
adata.layers[counts] --> sparse indicator product --> sums (genes x pseudosamples)
sums + Ig list --> paper's gene filter --> expressed (6,521 genes) --> TMM --> factors
expressed + factors --> log2 CPM --> voom weights --> WLS + eBayes --> DEGs (genes)
log2 CPM of DEGs --> z-score --> zscores
labels + events + column names --> annotations
zscores --> column tree + row tree --> orders and line segments
zscores + annotations + trees --> gridspec figure --> fig_2e_heatmap.png
```

---

## Things worth knowing

- **Flat script, lowercase variables.** The file has no `main()` (one small helper function, `fit_weighted`), matching the style used by classmates. Module-level variables are lowercase; the real constants stay in `UPPER_CASE`.
- **Loop variables stay around.** In a flat script, names like `sample`, `step` and `gaps` keep their last values after their loops end. Nothing later reads them, but be careful about reusing those names for something new.
- **Two different clusterings.** Columns use correlation distance with a forced left-to-right order; rows use scipy's default Euclidean average linkage, where scipy decides the order. Any remaining visual difference from the paper in the gene (row) order could come from that distance/linkage choice or from the DEG list differing from the paper's (657 vs 764 genes).
- **The z-scores, the heatmap color range (-4 to 4), TMM + log-CPM normalization and the voom DE test** are all attempts to reproduce what the paper describes (limma-voom, z-scored per gene).
- **Running it.** Run `python fig_2e.py` from `notebooks/fig2/` (relative paths). It takes about 10 seconds and needs `data/processed/adata.h5ad` (`scripts/download_data.sh`). `statsmodels` is needed for lowess.
- **Linting.** The project uses `ruff format` and `ruff check` (79-character lines); the file passes both.
