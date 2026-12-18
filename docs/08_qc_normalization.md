# Chapter 8 · Quality control and normalization

**What you will learn**

- The descriptive statistics needed to read QC plots: median, quantiles, skewness, and the MAD.
- How each QC metric is computed, and what high or low values mean.
- Two ways to choose a threshold from the data, and why spatial data needs a map check.
- Why gene filtering helps.
- What total-count normalization does mathematically, and its known problems.
- Why the log transform is used.
- How highly variable genes are selected, step by step.

**Where this appears in the project:** notebook 02, `src/spatialproj/qc.py`, and the `qc` and `normalization` sections of `config.yaml`.

---

## 8.1 What quality control is for

Some measurements in a dataset are unreliable. **Quality control (QC)** finds and removes them before the analysis, so they cannot distort the results.

QC works on two levels:

- **Spot QC** removes spots (or cells) with too little signal, or with signs of damage.
- **Gene QC** removes genes with almost no counts, which carry no useful information.

QC is a trade-off. Too little filtering keeps bad data, which can form artificial clusters. Too much filtering removes real biology. In spatial data, the second risk is larger. A spot with few counts may lie in tissue with few cells, for example connective tissue. Removing it removes a real tissue region (Section 8.4).

---

## 8.2 Descriptive statistics

QC decisions are based on distributions (Chapter 3, Section 3.10). This section defines the statistics you need to read them.

### Centre: mean and median

- The **mean** is the sum of all values divided by their number.
- The **median** is the middle value after sorting. Half of the values are below it, and half are above.

The median is **robust**: a few extreme values do not change it much. The mean is not robust. Example: the values 10, 11, 12, 13, 1000 have a mean of 209.2, but a median of 12. Count data often contains extreme values, so QC usually uses the median.

### Spread: quantiles and the MAD

A **quantile** is a value below which a given share of the data lies. The 5% quantile (also called the 5th **percentile**) has 5% of the values below it. The median is the 50% quantile.

The **MAD (median absolute deviation)** is a robust measure of spread:

1. Compute the median of the values.
2. Compute each value's absolute distance from the median.
3. The MAD is the median of these distances.

$$\text{MAD} = \text{median}\big(\,|x_i - \text{median}(x)|\,\big)$$

The MAD is to the median what the **standard deviation** is to the mean. The standard deviation is the square root of the variance. It is the most common measure of spread, but it is not robust.

### Shape: skewness and log scales

A distribution is **skewed** when one side has a longer tail than the other. Count distributions are usually **right-skewed**: most values are moderate, and a few are very large.

A **log scale** shows values by their logarithm. On a log scale, equal distances mean equal **ratios**: the distance from 1,000 to 10,000 equals the distance from 10,000 to 100,000. Right-skewed count data often looks more symmetric on a log scale. This is why many QC thresholds are computed on log-transformed values.

### Histograms

A **histogram** divides the range of values into intervals, called **bins**, and shows the number of values in each bin. You plotted histograms of the three QC metrics in notebook 02.

Two features of a histogram matter for QC:

- A **peak** (or **mode**) is a bin with more values than its neighbours. The main peak holds the typical spots.
- A **valley** between two peaks suggests two groups of spots, for example good spots and failed spots.

---

## 8.3 The QC metrics

For spot *i*, let *x*ᵢⱼ be the count of gene *j*. Scanpy's `calculate_qc_metrics` computes:

| Metric | Formula | Meaning |
|---|---|---|
| `total_counts` | Σⱼ *x*ᵢⱼ | Library size: all UMIs in the spot |
| `n_genes_by_counts` | number of genes with *x*ᵢⱼ > 0 | Genes detected in the spot |
| `pct_counts_mt` | 100 · Σⱼ∈MT *x*ᵢⱼ / `total_counts` | Percentage of UMIs from mitochondrial genes |
| `pct_counts_ribo` | 100 · Σⱼ∈ribo *x*ᵢⱼ / `total_counts` | Percentage of UMIs from ribosomal protein genes |

The symbol **Σ** means "sum over". Σⱼ *x*ᵢⱼ is the sum over all genes *j*.

### How the metrics relate

`total_counts` and `n_genes_by_counts` are strongly related. More UMIs means more chances to detect rare genes. In the scatter plot of notebook 02, the points formed a curve that rises fast at first and then flattens. Spots far below this curve have few genes for their number of counts. This can mean that a few genes dominate the spot, for example immunoglobulin genes in plasma-cell regions.

### What the metrics show

| Pattern | Possible technical cause | Possible biological cause |
|---|---|---|
| Low `total_counts` and `n_genes` | Poor RNA capture, tissue fold, tissue edge, RNA loss | Few cells in the spot (connective tissue, fat) |
| High `pct_counts_mt` | Damaged cells: cytoplasmic RNA leaked out, mitochondrial RNA stayed | Cell types with many mitochondria and high energy use (muscle, some stromal cells) |
| Very high `total_counts` | Two overlapping tissue layers (fold) | Very dense tissue, or cells with very high RNA content |

Each pattern has a technical and a biological explanation. The data alone cannot decide between them. This is why your project checked **where** the spots lie (Section 8.4).

### Mitochondrial percentage in spatial data

In single-cell data, a high mitochondrial percentage is a common sign of a damaged cell. A typical single-cell threshold lies between 5% and 20%, depending on the tissue.

In spatial data, the tissue is not dissociated, so cells are not damaged in the same way. Your data had a median of 1.0% and a maximum of 5.4%. The highest values formed one connected region, which notebook 03 later identified as stroma. So a mitochondrial threshold copied from a single-cell tutorial would have been meaningless here.

---

## 8.4 Choosing thresholds

### Fixed thresholds

A **fixed threshold** is a number chosen in advance, often from a tutorial: for example "remove spots with fewer than 500 counts". Fixed thresholds are simple, but they ignore the data. The right value depends on the tissue, the platform, and the sequencing depth.

### Data-driven thresholds: the valley

If the histogram shows a valley between a small low group and the main peak, the valley is a natural threshold. It separates two groups that the data itself shows.

Your project used this method: the total-counts histogram had a valley around 5,000 counts, so `min_counts = 5000`.

### Data-driven thresholds: the MAD rule

When there is no clear valley, a common rule uses the MAD (Section 8.2):

$$\text{threshold} = \text{median} - k \cdot \text{MAD}$$

It is usually computed on log-transformed counts, because of the skew (Section 8.2). Common choices are *k* = 3 or *k* = 5. A spot is an **outlier** when it lies more than *k* MADs from the median. An outlier is a value far from the bulk of the data.

The MAD rule adapts to each dataset. But it assumes that most spots are good, and that the good spots form one peak. Exercise 8.2 applies it to your data and compares it with the valley.

### The spatial check

In spatial data, every threshold needs a second check: **where are the removed spots?**

- If the removed spots form a shape that does not follow tissue structure, such as your **rectangular block**, the cause is likely technical. Removing them is safe.
- If the removed spots follow a tissue structure, such as a band of connective tissue, they may be real biology. Removing them would delete a tissue region from the analysis.

Notebook 02 made this check with the `qc_status` map before filtering. The same function, `qc_pass_mask`, created both the map and the filter. So the map showed exactly what would be removed.

### Record the decision

Your project wrote each threshold into `config.yaml`, with a comment on why it was chosen. A reader can see every decision, and anyone can change a threshold in one place and rerun the analysis.

---

## 8.5 Gene filtering

Notebook 02 removed genes detected in fewer than 10 spots (`min_cells_per_gene: 10`). The gene count dropped from 36,601 to 19,812.

Most removed genes had zero counts in every spot. They were in the 10x gene list but not expressed in lymph node tissue. The rest were detected in a few spots only.

Gene filtering has three benefits:

1. **Less noise.** A gene detected in 2 of 4,000 spots carries almost no information about patterns. But it still adds random variation to the analysis.
2. **Less memory and time.** Every later step is faster with fewer genes.
3. **More reliable statistics.** Statistical tests on genes with almost no counts give unstable results.

The threshold should be lower than the size of the smallest group you want to detect. A gene expressed only in one small region of 15 spots must not be removed. With 10 spots, the threshold is safe for all regions in your data.

---

## 8.6 Normalization

### The problem

Library sizes differ between spots (Chapter 3, Section 3.10). Your spots ranged from about 5,000 to more than 50,000 counts. A gene with 20 counts in a spot with 10,000 total counts is more strongly expressed than a gene with 20 counts in a spot with 40,000 total counts. Raw counts cannot be compared between spots.

**Normalization** removes this technical difference in scale.

### Total-count normalization

The simplest method scales each spot to the same total. For spot *i* with library size *s*ᵢ:

$$x'_{ij} = \frac{x_{ij}}{s_i} \cdot T$$

*T* is the **target sum**. Your project used *T* = 10,000. After normalization, every spot sums to exactly 10,000. Each value is the expected count of the gene if the spot had 10,000 UMIs.

This is `sc.pp.normalize_total(adata, target_sum=10000)`. With *T* = 1,000,000, the result is called **CPM** (counts per million), a common unit in bulk RNA-seq.

The choice of *T* matters only in combination with the log transform (Section 8.7). Without a log, *T* only scales all values by the same factor.

### Problem 1: composition

Total-count normalization assumes that most genes have the same expression across spots. This assumption fails when a few genes take a very large share of the counts in some spots.

Your data has a clear example. In plasma-cell regions, immunoglobulin genes (`IGKC`, `IGHG1`, `JCHAIN`) take a large share of each spot's counts. These spots have high library sizes. So after normalization, all other genes in these spots get smaller values, even if their real expression did not change. This is called a **composition effect**. Exercise 8.4 measures it.

### Problem 2: in spatial data, library size is partly biology

In single-cell data, library size differences are mostly technical. In spatial data, a spot's library size also depends on **how many cells** it covers. Dense lymphoid regions have more cells, so more RNA. Total-count normalization removes this difference. So after normalization, a region with few cells and a region with many cells look equally "full".

This is a known open question in the field. Your project handled it in two ways:

- Clustering, marker genes, and spatial statistics used normalized data. For these steps, the relative mix of genes in a spot matters most.
- cell2location used **raw counts**. It models library size differences explicitly, and it estimates the number of cells per spot.

### Other normalization methods

| Method | Idea | In Python |
|---|---|---|
| Total-count (this project) | Scale each spot to the same total | `sc.pp.normalize_total` |
| scran pooling | Estimate size factors from pools of similar spots, to reduce composition effects | R package `scran` |
| Pearson residuals | Fit a count model per gene, use the difference between observed and expected counts | `sc.experimental.pp.normalize_pearson_residuals` |
| SCTransform | Similar to Pearson residuals, with a regularized model per gene | R package `sctransform` |

**R** is a programming language for statistics. Many single-cell methods were first written in R.

For a first analysis, total-count normalization with a log transform is the standard choice. It is simple, fast, and works well in most comparisons.

---

## 8.7 The log transform

After normalization, notebook 02 applied `sc.pp.log1p`:

$$y_{ij} = \ln(1 + x'_{ij})$$

**ln** is the **natural logarithm**: the logarithm with base *e* ≈ 2.718. "log1p" means "log of 1 plus".

### Why add 1

The logarithm of 0 is not defined. Many values are 0. Adding 1 before the logarithm maps 0 to ln(1) = 0. The added number is called a **pseudocount**.

### Why take the logarithm

The log transform has three effects:

1. **It reduces skew.** A few very high values no longer dominate. For example, the values 0, 10, 100, and 1,000 become about 0, 2.4, 4.6, and 6.9.
2. **It stabilizes the variance.** In count data, the variance grows with the mean (Chapter 3, Section 3.10). Highly expressed genes would dominate methods like PCA only because of their scale. After the log, the variance depends much less on the mean. This is called **variance stabilization**. Exercise 8.5 shows it.
3. **It turns ratios into differences.** ln(*a*) − ln(*b*) = ln(*a*/*b*). So a difference of log values is the logarithm of a **fold change**. A fold change is the ratio between two expression values. For example, "4-fold higher" means 4 times higher. Marker gene tests report log fold changes (Chapter 10).

### The role of the target sum

The pseudocount of 1 is added to the **normalized** values. So the target sum *T* sets how strong the pseudocount is compared with the data. With *T* = 10,000, a gene with 1 count in a spot of 20,000 UMIs gets 0.5 before the log. With *T* = 1,000,000, it would get 50. The pseudocount of 1 matters much less in the second case.

*T* = 10,000 is the Scanpy convention. It is close to the typical library size of single cells. Your spots had a median near 20,000, so the choice is reasonable for this data.

---

## 8.8 Highly variable genes

### Why select genes

After QC, your data still had 19,812 genes. Most of them vary little across spots. Their variation is mostly noise. Methods like PCA (Chapter 9) work better when they use only genes with strong variation. Choosing a subset of genes for analysis is called **feature selection**. A **feature** is a measured variable, here a gene.

### The problem with plain variance

The simplest idea is to pick the genes with the highest variance. But variance depends on the mean (Chapter 3, Section 3.10). Highly expressed genes have high variance even when they are equally expressed in all spots. So plain variance would select mostly highly expressed genes.

### The method used in notebook 02

Your project used Scanpy's default, `flavor="seurat"`. It works on log-normalized data, in four steps:

1. For each gene, compute the mean and the **dispersion**. The dispersion is the variance divided by the mean: var / mean.
2. Sort the genes into 20 bins by their mean expression.
3. Within each bin, convert each gene's dispersion into a **z-score**: (dispersion − bin mean) / bin standard deviation. A z-score measures how many standard deviations a value lies from the mean of its group.
4. Select the 2,000 genes with the highest z-scores (`n_top_genes=2000`). This z-score is stored as `dispersions_norm`.

Step 3 is the key idea. Each gene is compared only with genes of similar mean expression. So a gene is selected because it varies **more than expected for its expression level**, not because it is highly expressed.

### Other flavors

- `flavor="cell_ranger"`: similar to `"seurat"`, but uses the median and MAD within each bin instead of the mean and standard deviation.
- `flavor="seurat_v3"`: works on **raw counts**. It fits the mean–variance trend across all genes and ranks genes by their variance after removing this trend. It needs the additional package `scikit-misc`.

The different flavors usually select largely overlapping gene sets.

### How many genes

The number 2,000 is a convention, not a rule. Values between 1,000 and 5,000 are common. Results should not depend strongly on this choice. Exercise 8.6 checks the overlap.

### Highly variable is not spatially variable

Highly variable genes vary across spots, but the variation can be random in space. Chapter 12 introduces spatially variable genes. In notebook 05, only about half of your 2,000 highly variable genes had a spatial pattern.

---

## 8.9 What each step changed in the AnnData object

| Step (notebook 02) | Changed slot | Result |
|---|---|---|
| `add_qc_metrics` | `var` (`mt`, `ribo`, gene metrics), `obs` (spot metrics) | New columns |
| `adata[mask].copy()` | All slots linked to spots | 4,035 → 3,991 spots |
| `sc.pp.filter_genes` | All slots linked to genes | 36,601 → 19,812 genes |
| `adata.layers["counts"] = adata.X.copy()` | `layers` | Raw counts saved |
| `sc.pp.normalize_total` | `X` | Every spot sums to 10,000 |
| `sc.pp.log1p` | `X`, `uns["log1p"]` | ln(1 + x) |
| `sc.pp.highly_variable_genes` | `var` (`highly_variable`, `means`, `dispersions`, `dispersions_norm`) | 2,000 genes flagged |

`highly_variable_genes` does not remove any genes. It only marks them. Later functions, such as `sc.pp.pca`, use the mark automatically.

---

## Hands-on

Use your scratch notebook.

### Setup

```python
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import squidpy as sq
from scipy.stats import median_abs_deviation

from spatialproj.io import load_config
from spatialproj.qc import add_qc_metrics

cfg = load_config()
PROCESSED = cfg["paths"]["processed_dir"]

raw = sc.read_h5ad(PROCESSED / "00_raw.h5ad")
add_qc_metrics(raw)
```

### Exercise 8.1: Compute the QC metrics by hand

Compute the metrics with the formulas from Section 8.3, and compare them with Scanpy's values.

```python
X = raw.X
total = np.asarray(X.sum(axis=1)).ravel()
n_genes = np.asarray((X > 0).sum(axis=1)).ravel()
mt_counts = np.asarray(X[:, raw.var["mt"].to_numpy()].sum(axis=1)).ravel()
pct_mt = 100 * mt_counts / total

print("total_counts equal:", np.allclose(total, raw.obs["total_counts"]))
print("n_genes equal:     ", np.allclose(n_genes, raw.obs["n_genes_by_counts"]))
print("pct_counts_mt equal:", np.allclose(pct_mt, raw.obs["pct_counts_mt"]))
```

`np.allclose` checks whether two arrays are equal, allowing tiny rounding differences.

**Question:** All three lines should print `True`. Which line of code corresponds to which formula in Section 8.3?

### Exercise 8.2: The MAD rule

Apply the MAD rule to log total counts, and compare it with the valley threshold of 5,000.

```python
log_counts = np.log1p(raw.obs["total_counts"])
med = np.median(log_counts)
mad = median_abs_deviation(log_counts)

for k in [3, 5]:
    threshold = np.expm1(med - k * mad)
    n_removed = (raw.obs["total_counts"] < threshold).sum()
    print(f"k={k}: threshold = {threshold:,.0f} counts, removes {n_removed} spots")

print(f"Valley threshold: 5,000 counts, removes {(raw.obs['total_counts'] < 5000).sum()} spots")
```

`np.expm1` is the inverse of `np.log1p`: it computes eˣ − 1. It converts the threshold back to counts.

Now show the spots that the *k* = 3 rule would remove:

```python
threshold_k3 = np.expm1(med - 3 * mad)
raw.obs["mad_flag"] = pd.Categorical(
    np.where(raw.obs["total_counts"] < threshold_k3, "outlier", "keep")
)
sq.pl.spatial_scatter(raw, color="mad_flag", title="MAD rule, k = 3")
```

**Questions:**
1. Is the *k* = 3 threshold higher or lower than 5,000? Is the *k* = 5 threshold?
2. Does the *k* = 3 rule remove only the rectangular block, or also other spots? Where are the other spots?
3. Which threshold would you defend in an interview, and why?

### Exercise 8.3: Normalization by hand

```python
from scipy import sparse

target = 10_000
scale = target / total
X_norm_manual = sparse.diags(scale) @ X

check = raw.copy()
sc.pp.normalize_total(check, target_sum=target)

print("Equal to Scanpy:", np.allclose(X_norm_manual.toarray()[:50], check.X[:50].toarray()))
print("Row sums (first 5):", np.asarray(check.X.sum(axis=1)).ravel()[:5])
```

`sparse.diags(scale)` builds a diagonal matrix with the scale factors. Multiplying it with `X` (the `@` operator is matrix multiplication) multiplies each row by its own factor. This is the formula from Section 8.6, applied to all spots at once. The check compares only the first 50 spots, to keep memory low.

**Question:** Why does every row sum to exactly 10,000 after normalization?

### Exercise 8.4: The composition effect

Measure the share of each spot's counts that comes from immunoglobulin genes, per region.

```python
adata = sc.read_h5ad(PROCESSED / "03_clusters.h5ad")
counts = adata.layers["counts"]

is_ig = adata.var_names.str.startswith(("IGH", "IGK", "IGL", "JCHAIN"))
ig_counts = np.asarray(counts[:, is_ig].sum(axis=1)).ravel()
all_counts = np.asarray(counts.sum(axis=1)).ravel()

df = pd.DataFrame({
    "region": adata.obs["region"],
    "ig_share": ig_counts / all_counts,
    "total_counts": all_counts,
})
df.groupby("region", observed=True).median().sort_values("ig_share", ascending=False).round(3)
```

**Questions:**
1. In which region do immunoglobulin genes take the largest share of counts?
2. Suppose a gene has the same real expression in a medulla spot and in a T-zone spot. After total-count normalization, in which spot will it look lower? Why?

### Exercise 8.5: Variance before and after the log

Compare the mean–variance relationship of normalized data before and after the log transform.

```python
def mean_var(M):
    mean = np.asarray(M.mean(axis=0)).ravel()
    var = np.asarray(M.multiply(M).mean(axis=0)).ravel() - mean**2
    return mean, var

norm_only = adata.layers["counts"].copy()
norm_only = sparse.diags(10_000 / np.asarray(norm_only.sum(axis=1)).ravel()) @ norm_only
logged = norm_only.log1p()

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for ax, M, title in [(axes[0], norm_only, "Normalized"), (axes[1], logged, "Normalized + log1p")]:
    m, v = mean_var(M)
    keep = m > 0
    ax.scatter(m[keep], v[keep], s=2, alpha=0.3)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Mean")
    ax.set_ylabel("Variance")
    ax.set_title(title)
plt.tight_layout()
plt.show()
```

`norm_only.log1p()` applies log1p to the non-zero values of the sparse matrix. Zeros stay zero, because ln(1 + 0) = 0.

**Questions:**
1. In the left plot, how does the variance change as the mean grows?
2. In the right plot, is the relation weaker? What does this mean for PCA?

### Exercise 8.6: Highly variable genes

Plot the selection and look at the top genes.

```python
sc.pl.highly_variable_genes(adata)

hvg = adata.var[adata.var["highly_variable"]].sort_values("dispersions_norm", ascending=False)
print(hvg[["means", "dispersions_norm"]].head(15))
```

The plot shows each gene's mean against its dispersion, before and after the binning step. Selected genes are black.

Check whether known markers were selected:

```python
markers = ["MS4A1", "CD3E", "CR2", "CCL21", "IGKC", "LYVE1", "MKI67", "ACTB", "GAPDH"]
print(adata.var.loc[markers, "highly_variable"])
```

Finally, compare with the `cell_ranger` flavor:

```python
alt = sc.pp.highly_variable_genes(adata, flavor="cell_ranger", n_top_genes=2000, inplace=False)
alt_genes = set(adata.var_names[alt["highly_variable"].to_numpy()])
our_genes = set(adata.var_names[adata.var["highly_variable"]])
print(f"Overlap: {len(alt_genes & our_genes)} of 2,000 genes")
```

`inplace=False` returns the result as a table instead of writing it into `adata.var`. `&` gives the intersection of two sets: the genes in both.

**Questions:**
1. Are the cell-type markers selected? Are the housekeeping genes `ACTB` and `GAPDH` selected? Why or why not?
2. How large is the overlap between the two flavors? Would you expect the clustering to change much?

---

## Self-check

1. Why is the median preferred over the mean for QC statistics?
2. How is the MAD computed?
3. Give one technical and one biological reason for low total counts in a Visium spot.
4. Why was the mitochondrial threshold not useful in this dataset?
5. Your threshold removes a band of spots that follows the capsule of the lymph node. What do you conclude?
6. Why are genes detected in very few spots removed?
7. Write the formula for total-count normalization. What does every spot sum to afterwards?
8. Explain the composition effect with the example of plasma-cell regions.
9. Give three reasons for the log transform.
10. Why does the `seurat` flavor compare each gene's dispersion only with genes of similar mean expression?

---

## Key terms

| Term | Definition |
|---|---|
| Quality control (QC) | Finding and removing unreliable measurements before analysis |
| Robust statistic | Statistic that a few extreme values barely change |
| Median | Middle value after sorting |
| Quantile / percentile | Value below which a given share of the data lies |
| Standard deviation | Square root of the variance; common, non-robust measure of spread |
| MAD (median absolute deviation) | Median of the absolute distances from the median; robust spread |
| Skewed distribution | Distribution with a longer tail on one side |
| Log scale | Axis on which equal distances mean equal ratios |
| Histogram | Plot of the number of values in each interval (bin) |
| Peak (mode) / valley | Bin with more / fewer values than its neighbours |
| Σ (sum) | Symbol for "sum over" |
| Fixed threshold | Threshold chosen in advance, independent of the data |
| Outlier | Value far from the bulk of the data |
| MAD rule | Threshold at median − k·MAD, usually on log values |
| Normalization | Removing technical scale differences between spots |
| Total-count normalization | Scaling each spot to the same total count |
| Target sum | Total that each spot is scaled to (here 10,000) |
| CPM | Counts per million: total-count normalization with target 1,000,000 |
| Composition effect | Distortion of normalized values when a few genes take a large share of counts |
| R | Programming language for statistics |
| Natural logarithm (ln) | Logarithm with base e ≈ 2.718 |
| Pseudocount | Number added before a logarithm to avoid log(0) |
| Variance stabilization | Making the variance less dependent on the mean |
| Fold change | Ratio between two expression values |
| Feature / feature selection | Measured variable (gene) / choosing a subset of features |
| Dispersion | Variance divided by mean |
| z-score | Distance from the group mean in standard deviations |
| Highly variable gene (HVG) | Gene that varies more than expected for its mean expression |

---

## Further reading

- Luecken M. D., Theis F. J. Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology* 15, e8746 (2019). Sections on QC and normalization.
- The free online book *Single-cell best practices* (sc-best-practices.org), chapters "Quality control", "Normalization", and "Feature selection". It explains the MAD rule and compares normalization methods with Scanpy code.
- Ahlmann-Eltze C., Huber W. Comparison of transformations for single-cell RNA-seq data. *Nature Methods* 20, 665–672 (2023). A comparison showing that the simple log transform performs well.

---

## Answers to the self-check

1. Count data contains extreme values. The median is robust to them, while the mean can be pulled far away by a few large values.
2. Compute the median of the values. Compute each value's absolute distance from this median. The MAD is the median of these distances.
3. Technical: poor RNA capture, for example from a tissue fold or detachment. Biological: few cells in the spot, for example in connective tissue.
4. All spots had low values (maximum 5.4%), and the highest values formed a connected stromal region. So the high values reflected tissue composition, not damage, and no common threshold would have removed bad spots.
5. The removed spots follow tissue structure, so they likely reflect real tissue with few cells. The threshold may be too strict and would remove a real region. Lower it, or keep these spots.
6. They carry almost no information about patterns, add noise, cost memory and time, and make statistical tests unstable.
7. x′ᵢⱼ = xᵢⱼ / sᵢ · T, where sᵢ is the library size of spot i. Every spot then sums to T, here 10,000.
8. In plasma-cell regions, immunoglobulin genes take a large share of the counts, so these spots have large library sizes. Dividing by the large library size makes all other genes look lower, even if their real expression is the same as elsewhere.
9. It reduces skew, stabilizes the variance, and turns ratios into differences, so differences of log values are log fold changes.
10. Dispersion depends on the mean expression. Comparing within groups of similar mean selects genes that vary more than expected for their expression level, instead of selecting mostly highly expressed genes.