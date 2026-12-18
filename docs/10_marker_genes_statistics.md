# Chapter 10 · Marker genes and statistical testing

**What you will learn**

- What a marker gene is, and what makes a good one.
- The logic of a hypothesis test: null hypothesis, p-value, and the two kinds of errors.
- The difference between statistical significance and effect size.
- How the t-test and the Wilcoxon rank-sum test work.
- How Scanpy computes log fold changes.
- Why testing thousands of genes needs correction, and how the Benjamini–Hochberg method works.
- Why marker p-values for clusters are too optimistic ("double dipping"), and how to use them correctly.
- How to read and filter a marker table.

**Where this appears in the project:** notebook 03, cells 10–12 (`sc.tl.rank_genes_groups`, the dot plots, and `results/03_markers.csv`), and the region names.

---

## 10.1 What a marker gene is

A **marker gene** is a gene with higher expression in one group of spots or cells than in the others. Markers have two uses:

1. **Naming groups.** After clustering, the markers of each cluster show what it is. In notebook 03, cluster 5 had `BCL6`, `AICDA`, and `MKI67`, so you named it "Germinal centres".
2. **Detecting a group in new data.** A good marker identifies the group in other datasets.

A good marker has three properties:

- **Large difference:** much higher expression in the group than outside.
- **Specificity:** expressed in few spots outside the group.
- **Consistency:** expressed in most spots inside the group.

A gene can be a statistically strong marker without being a useful one. For example, the mitochondrial genes were top markers of cluster 4. They separated the stroma region from the others, but they say little about cell identity (Chapter 8, Section 8.3).

---

## 10.2 Hypothesis testing

### The question

Suppose `MS4A1` has a mean of 2.1 in cluster 6 and 0.9 in all other spots. Is this difference real, or could it come from random variation? A **hypothesis test** answers this question in a formal way.

### The steps

1. **State the null hypothesis (H₀).** The null hypothesis is the "no difference" statement. Here: "the expression of `MS4A1` has the same distribution in cluster 6 and in the other spots".
2. **State the alternative hypothesis (H₁).** Here: "the distributions differ".
3. **Compute a test statistic.** A test statistic is one number that summarizes how far the data are from what H₀ predicts. Each test has its own statistic (Section 10.4).
4. **Compute the p-value.** The p-value is **the probability of getting a test statistic at least as extreme as the observed one, if H₀ were true**.
5. **Decide.** If the p-value is below a chosen threshold, called the **significance level α** (alpha), reject H₀. The usual choice is α = 0.05.

### What a p-value is not

The p-value is often misread. It is **not**:

- the probability that H₀ is true;
- the probability that the result is due to chance;
- a measure of how large or important the difference is.

A small p-value says only: "if there were no difference, data like these would be rare".

### Two kinds of errors

| | H₀ is true (no real difference) | H₀ is false (real difference) |
|---|---|---|
| **Test rejects H₀** | **Type I error** (false positive) | Correct |
| **Test does not reject H₀** | Correct | **Type II error** (false negative) |

- With α = 0.05, a test makes a type I error in 5% of cases where H₀ is true.
- The **power** of a test is the probability of rejecting H₀ when there is a real difference. Power increases with the size of the difference and with the number of observations.

---

## 10.3 Significance and effect size

### Large samples make small p-values

With many observations, even a tiny difference becomes significant. Your clusters contain hundreds of spots each. So a gene with a difference too small to matter biologically can still have a p-value of 10⁻²⁰. You saw the same effect with Moran's I in notebook 05 and with the z-scores in notebook 06.

So a p-value alone is not enough. We also need the **effect size**: a measure of how large the difference is.

### Log fold change

The main effect size for markers is the **log fold change (logFC)**. A fold change is the ratio of two expression values (Chapter 8, Section 8.7). Scanpy reports it on a **log₂ scale**:

| logFC (log₂) | Fold change | Meaning |
|---|---|---|
| 0 | 1 | No difference |
| 1 | 2 | Twice as high in the group |
| 2 | 4 | Four times as high |
| −1 | 0.5 | Half as high in the group |

A log₂ scale is symmetric: twice as high (+1) and half as high (−1) have the same size with opposite signs.

### How Scanpy computes logFC

Scanpy's default computation has three steps:

1. Compute the mean of the **log-normalized** values in the group and outside it.
2. Convert each mean back with expm1 (eˣ − 1), the inverse of log1p.
3. Take log₂ of the ratio of the two results. A tiny number (10⁻⁹) is added to both to avoid dividing by zero.

$$\text{logFC} = \log_2 \frac{\text{expm1}(\overline{y}_{\text{group}}) + 10^{-9}}{\text{expm1}(\overline{y}_{\text{rest}}) + 10^{-9}}$$

The bar over *y* means "mean".

Averaging log values is not the same as averaging the original values. So this logFC differs from the ratio of mean normalized counts. For genes with almost zero expression outside the group, the small added number makes the logFC very large, for example 20 or more. Treat such extreme logFC values with care, and check the percentage of expressing spots (Section 10.7).

### Detection rates

A second effect size is the share of spots that express the gene:

- `pct_nz_group`: the share of spots **inside** the group with a non-zero value;
- `pct_nz_reference`: the share of spots **outside** the group with a non-zero value.

"nz" means "non-zero". Scanpy computes these when you call `rank_genes_groups(..., pts=True)`. A specific marker has a high value inside and a low value outside. The dot plots in notebook 03 showed exactly this: dot size was the detection rate.

---

## 10.4 Two tests

### The t-test

The **t-test** compares the means of two groups. Its statistic is the difference of means divided by its standard error. The **standard error** measures how much the mean would vary between repeated samples:

$$t = \frac{\overline{y}_1 - \overline{y}_2}{\sqrt{s_1^2 / n_1 + s_2^2 / n_2}}$$

*s*² is the variance and *n* the number of spots in each group. This version, which allows different variances in the two groups, is called **Welch's t-test**.

The t-test assumes roughly normally distributed values, or large groups. A **normal distribution** is the symmetric, bell-shaped distribution. Log-normalized expression is not normal: it has many zeros. With hundreds of spots per group, the t-test still works reasonably, but it is sensitive to a few extreme values.

The t-test is Scanpy's default method. Your project chose `method="wilcoxon"` instead.

### The Wilcoxon rank-sum test

The **Wilcoxon rank-sum test** (also called the **Mann–Whitney U test**) does not use the values directly. It uses their **ranks**. It is a **non-parametric** test: it does not assume a specific distribution, such as the normal distribution.

The steps:

1. Pool the values of both groups.
2. Sort them, and give each value its **rank**: 1 for the smallest, 2 for the next, and so on. Equal values (**ties**) get the average of their ranks.
3. Sum the ranks of group 1. Call this *R*₁.
4. Compute *U* = *R*₁ − *n*₁(*n*₁ + 1)/2.

*U* counts how many pairs (one value from each group) have the group-1 value higher. If the groups do not differ, *U* is about half of *n*₁ · *n*₂.

**A small example.** Group 1 has the values 1.2, 3.4, 2.2, 5.0. Group 2 has 0.5, 1.0, 2.0.

| Value | 0.5 | 1.0 | 1.2 | 2.0 | 2.2 | 3.4 | 5.0 |
|---|---|---|---|---|---|---|---|
| Group | 2 | 2 | 1 | 2 | 1 | 1 | 1 |
| Rank | 1 | 2 | 3 | 4 | 5 | 6 | 7 |

*R*₁ = 3 + 5 + 6 + 7 = 21. *U* = 21 − 4 · 5 / 2 = 11. The maximum possible *U* is 4 · 3 = 12. So group 1 is almost always higher. But with only 7 values, the p-value is 0.11: this pattern could still occur by chance. Exercise 10.1 computes it.

For large groups, Scanpy converts *U* into a **z-score** with a normal approximation. This z-score is the `scores` column of the marker table. A large positive score means higher expression in the group.

**Why Wilcoxon for markers?** Ranks are robust: one spot with an extreme value changes its rank by at most a few positions. This matters for genes like `IGKC`, which have extreme values in some spots.

Expression data has many ties, because many values are 0. Scanpy's option `tie_correct=True` adjusts the computation for ties. The default is `False`. With many zeros, the correction makes the p-values slightly larger and more accurate.

### One against the rest

`sc.tl.rank_genes_groups` compares each cluster with **all other spots combined** (`reference="rest"`). This is called a **one-versus-rest** comparison. It finds genes that make a cluster different from the whole tissue.

You can also compare two specific clusters, with `groups=["5"]` and `reference="6"`. This finds genes that separate germinal centres from the follicles around them. Such a comparison is useful when two clusters share most of their markers.

---

## 10.5 Testing many genes

### The problem

In notebook 03, Scanpy tested 19,812 genes for each of 8 clusters. That is about 158,000 tests.

With α = 0.05, each test has a 5% chance of a false positive when H₀ is true. If all 19,812 genes were truly not different, we would still expect about 990 genes with p < 0.05 per cluster. This is the **multiple testing problem**. Exercise 10.2 simulates it.

### Bonferroni correction

The **family-wise error rate (FWER)** is the probability of at least one false positive among all tests. The **Bonferroni correction** controls it by dividing α by the number of tests *m*:

$$\alpha_{\text{Bonferroni}} = \frac{\alpha}{m}$$

With *m* = 19,812, the threshold becomes 0.05 / 19,812 ≈ 2.5 · 10⁻⁶. Bonferroni is very strict. It misses many real differences, so it has low power.

### The false discovery rate

The **false discovery rate (FDR)** is the expected share of false positives among all **significant** results. An FDR of 5% means: of all genes called significant, about 5% are expected to be false.

FDR control is less strict than Bonferroni. It accepts a few false positives in exchange for many more true discoveries. This is the standard choice in genomics.

### The Benjamini–Hochberg procedure

The **Benjamini–Hochberg (BH) procedure** controls the FDR at a chosen level *q* (usually 0.05):

1. Sort the *m* p-values from smallest to largest: *p*₍₁₎ ≤ *p*₍₂₎ ≤ … ≤ *p*₍ₘ₎.
2. For each rank *i*, compute the threshold (*i* / *m*) · *q*.
3. Find the largest *i* where *p*₍ᵢ₎ ≤ (*i* / *m*) · *q*.
4. Call the tests with ranks 1 to *i* significant.

**A small example** with *m* = 5 and *q* = 0.05:

| Rank *i* | p-value | Threshold (*i*/5) · 0.05 | p ≤ threshold? |
|---|---|---|---|
| 1 | 0.001 | 0.01 | yes |
| 2 | 0.012 | 0.02 | yes |
| 3 | 0.020 | 0.03 | yes |
| 4 | 0.040 | 0.04 | yes |
| 5 | 0.300 | 0.05 | no |

BH calls 4 tests significant. Bonferroni would use 0.05 / 5 = 0.01 for all tests and call only 1 significant.

### Adjusted p-values

Instead of a pass/fail decision, software reports an **adjusted p-value** for each test. For BH, the adjusted p-value of the test with rank *i* is *p*₍ᵢ₎ · *m* / *i*, with two corrections: it is never larger than the adjusted value of a higher rank, and never above 1. A test is significant at FDR level *q* if its adjusted p-value is below *q*. In the example, the adjusted p-values are 0.005, 0.03, 0.033, 0.05, and 0.3.

The `pvals_adj` column in your marker table contains BH-adjusted p-values. This is Scanpy's default (`corr_method="benjamini-hochberg"`).

---

## 10.6 Double dipping

### The problem

The p-values in a marker table rest on one hidden assumption: that the groups were defined **independently** of the data being tested. In notebook 03, this assumption is false.

The clusters were found from the expression data. Leiden placed each spot into the group whose expression it matched best. Then we tested whether the expression differs between these groups. It must differ: that is how the groups were made. Using the same data to define groups and to test them is called **double dipping** (or **circular analysis**).

### The consequence

Even data with **no real groups** give "significant" markers after clustering. Exercise 10.5 shows this. It creates random data from one single distribution, so all spots are truly the same. Leiden still finds several clusters, and the Wilcoxon test then reports hundreds of significant markers. With random labels of the same sizes, the test reports almost none.

So for markers of clusters:

- **The p-values are too small.** They cannot prove that the clusters are real.
- **The ranking is still useful.** Genes at the top of the list are still the ones that separate the clusters best.

### How your project handled this

Your project did not use the p-values as evidence for the clusters. The evidence came from independent sources:

1. **Known biology.** The markers matched known cell types and anatomy (Chapter 2).
2. **Spatial coherence.** The clusters formed connected tissue regions, although location was not used (Chapter 9, Section 9.7).
3. **An independent reference.** cell2location, based on a separate single-cell dataset, gave the same regional cell types (notebook 04b).

This is the correct use: marker tests rank genes, and independent evidence supports the groups.

### Formal solutions

Some methods correct for double dipping. **Count splitting** divides each count randomly into two parts: one part is used for clustering, the other for testing. Other methods, such as ClusterDE, compare the real result with results from simulated data without groups. These methods are newer and not yet standard.

---

## 10.7 Spots are not independent replicates

A statistical test assumes that observations are **independent**: one observation gives no information about another. Neighbouring Visium spots are not independent. They share cells at their borders, RNA diffuses between them (Chapter 5, Section 5.8), and they come from the same tissue structure.

There is a second, more important issue. All your spots come from **one tissue section of one donor**. The tests compare regions **within this one sample**. They cannot show that the same difference exists in other people. Treating many measurements from one sample as if they were independent samples is called **pseudoreplication**.

This matters when you compare **conditions**, for example healthy and diseased lymph nodes. Then the unit of comparison is the donor, not the spot. The standard approach is a **pseudobulk** analysis: sum the counts of all spots of one region in each sample, then compare samples with bulk RNA-seq methods. With one sample, your project correctly limited itself to describing this tissue.

---

## 10.8 Reading a marker table

`sc.get.rank_genes_groups_df` returns one row per gene and group:

| Column | Meaning |
|---|---|
| `group` | The cluster |
| `names` | The gene |
| `scores` | Test statistic (Wilcoxon z-score); used for ranking |
| `logfoldchanges` | log₂ fold change, group versus rest |
| `pvals` | Raw p-value |
| `pvals_adj` | BH-adjusted p-value |
| `pct_nz_group`, `pct_nz_reference` | Detection rates inside and outside (only with `pts=True`) |

The table is sorted by `scores` within each group.

### Filtering

A practical filter for good markers combines effect size and specificity:

- `pvals_adj < 0.05` (a minimum requirement; see Section 10.6),
- `logfoldchanges > 1` (at least twice as high),
- `pct_nz_group > 0.5` (expressed in most spots of the group),
- `pct_nz_reference < 0.3` (expressed in few spots outside).

These thresholds are conventions, not rules. In Visium data, the detection rate outside the group is often high, because every spot contains a mix of cells. A very strict filter can then remove good markers.

### Visualization

Always check markers visually:

- **Dot plot:** detection rate and mean for many genes and groups at once (notebook 03).
- **Violin plot:** the full distribution of one gene per group (`sc.pl.violin`).
- **Spatial plot:** where the gene is expressed on the tissue. For spatial data, this is the most convincing check.

A **volcano plot** shows all genes of one comparison at once: logFC on the x-axis and −log₁₀ of the adjusted p-value on the y-axis. Genes in the upper right corner have a large effect and a small p-value (Exercise 10.6).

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
from scipy import sparse
from scipy.stats import false_discovery_control, mannwhitneyu, rankdata

from spatialproj.io import load_config

cfg = load_config()
adata = sc.read_h5ad(cfg["paths"]["processed_dir"] / "03_clusters.h5ad")
```

### Exercise 10.1: The Wilcoxon test by hand

Compute the example from Section 10.4 by hand, and check it with SciPy.

```python
group1 = [1.2, 3.4, 2.2, 5.0]
group2 = [0.5, 1.0, 2.0]

ranks = rankdata(group1 + group2)
r1 = ranks[: len(group1)].sum()
n1 = len(group1)
u = r1 - n1 * (n1 + 1) / 2
print(f"Ranks: {ranks}   R1 = {r1}   U = {u}")

result = mannwhitneyu(group1, group2, alternative="two-sided")
print(f"SciPy: U = {result.statistic}, p = {result.pvalue:.3f}")
```

`group1 + group2` joins the two Python lists into one list.

**Questions:**
1. Does your *U* match SciPy's?
2. Add three more values to group 1 (for example 4.1, 3.9, 6.0) and three to group 2 (0.8, 1.5, 0.2). What happens to the p-value? Why?

### Exercise 10.2: The multiple testing problem

Simulate 10,000 tests where H₀ is true. Under H₀, p-values are spread evenly between 0 and 1.

```python
rng = np.random.default_rng(0)
p_null = rng.uniform(0, 1, size=10_000)

print(f"Raw p < 0.05:        {(p_null < 0.05).sum()}")
print(f"BH-adjusted < 0.05:  {(false_discovery_control(p_null) < 0.05).sum()}")
print(f"Bonferroni < 0.05:   {(np.minimum(p_null * len(p_null), 1) < 0.05).sum()}")

plt.hist(p_null, bins=20)
plt.xlabel("p-value")
plt.ylabel("Number of tests")
plt.show()
```

`false_discovery_control` is SciPy's implementation of the BH procedure. It returns adjusted p-values.

Now add 500 tests with real differences, which give small p-values:

```python
p_real = rng.uniform(0, 0.001, size=500)
p_all = np.concatenate([p_null, p_real])
is_real = np.r_[np.zeros(10_000, bool), np.ones(500, bool)]

sig = false_discovery_control(p_all) < 0.05
print(f"BH significant: {sig.sum()},  of which false: {(sig & ~is_real).sum()}")
```

`~` inverts a boolean array: True becomes False.

**Questions:**
1. How many raw p-values are below 0.05 when no test has a real difference? Does this match 5%?
2. In the mixed set, what share of the BH-significant tests is false? Is it close to or below 5%?

### Exercise 10.3: BH by hand

Implement the BH procedure, and check it against the example in Section 10.5.

```python
def bh_adjust(p):
    p = np.asarray(p, dtype=float)
    m = len(p)
    order = np.argsort(p)
    ranked = p[order] * m / np.arange(1, m + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]   # never above a higher rank
    out = np.empty(m)
    out[order] = np.minimum(adjusted, 1)
    return out

p = [0.001, 0.012, 0.02, 0.04, 0.3]
print("By hand:", bh_adjust(p).round(4))
print("SciPy:  ", false_discovery_control(p).round(4))
```

`np.minimum.accumulate` computes a running minimum. Applied to the reversed array, it makes sure each adjusted value is not larger than the value of any higher rank.

**Question:** Which line of the function corresponds to the formula *p*₍ᵢ₎ · *m* / *i*?

### Exercise 10.4: A full marker table

Recompute the markers with detection rates, then filter them.

```python
sc.tl.rank_genes_groups(adata, groupby="leiden_0.5", method="wilcoxon", pts=True, tie_correct=True)
markers = sc.get.rank_genes_groups_df(adata, group=None)

good = markers[
    (markers["pvals_adj"] < 0.05)
    & (markers["logfoldchanges"] > 1)
    & (markers["pct_nz_group"] > 0.5)
    & (markers["pct_nz_reference"] < 0.3)
]
print(good.groupby("group", observed=True).size())
good[good["group"] == "5"].head(10)
```

**Questions:**
1. How many genes pass the filter for each cluster? Which cluster has the fewest? Why might that be? (Hint: look at the B/T boundary.)
2. Are the germinal-centre markers from notebook 03 (`BCL6`, `AICDA`, `MKI67`) in the filtered list for cluster 5? If not, which filter removed them?
3. Change `pct_nz_reference < 0.3` to `< 0.5`. How do the numbers change?

### Exercise 10.5: Double dipping

Create data with **no real groups**, cluster them, and test for markers.

```python
rng = np.random.default_rng(0)
mu = rng.gamma(0.5, 4, size=1000)                       # a mean for each gene
X = rng.poisson(mu, size=(3000, 1000)).astype(np.float32)

null = sc.AnnData(sparse.csr_matrix(X))
null.var_names = [f"G{i}" for i in range(1000)]
sc.pp.normalize_total(null, target_sum=10_000)
sc.pp.log1p(null)
sc.pp.pca(null, n_comps=10, random_state=0)
sc.pp.neighbors(null, random_state=0)
sc.tl.leiden(null, resolution=0.6, flavor="igraph", n_iterations=2, directed=False, random_state=0)
print("Leiden clusters:", null.obs["leiden"].nunique())

sc.tl.rank_genes_groups(null, "leiden", method="wilcoxon")
leiden_markers = sc.get.rank_genes_groups_df(null, group=None)

null.obs["random"] = pd.Categorical(rng.permutation(null.obs["leiden"].astype(str).to_numpy()))
sc.tl.rank_genes_groups(null, "random", method="wilcoxon", key_added="rg_random")
random_markers = sc.get.rank_genes_groups_df(null, group=None, key="rg_random")

print("Significant markers, Leiden clusters:", (leiden_markers["pvals_adj"] < 0.05).sum())
print("Significant markers, random labels:  ", (random_markers["pvals_adj"] < 0.05).sum())
```

Every spot is drawn from the same distribution: each gene has one mean for all spots. `rng.permutation` shuffles the Leiden labels, so the random groups have the same sizes as the clusters.

**Questions:**
1. How many clusters does Leiden find in data without real groups?
2. How many "significant" markers do the Leiden clusters get? How many do the random labels get?
3. Explain the difference in your own words. What does this mean for the p-values in notebook 03?

### Exercise 10.6: A volcano plot

```python
gc = markers[markers["group"] == "5"].copy()
gc["neg_log10_padj"] = -np.log10(gc["pvals_adj"].clip(lower=1e-300))

fig, ax = plt.subplots(figsize=(6, 5))
ax.scatter(gc["logfoldchanges"], gc["neg_log10_padj"], s=3, alpha=0.4, color="grey")
top = gc[(gc["logfoldchanges"] > 1)].nlargest(10, "scores")
ax.scatter(top["logfoldchanges"], top["neg_log10_padj"], s=10, color="red")
for _, row in top.iterrows():
    ax.annotate(row["names"], (row["logfoldchanges"], row["neg_log10_padj"]), fontsize=7)
ax.axvline(1, ls="--", color="black", lw=0.8)
ax.set_xlim(-5, 8)
ax.set_xlabel("log2 fold change (germinal centres vs rest)")
ax.set_ylabel("-log10 adjusted p-value")
plt.show()
```

`.clip(lower=1e-300)` replaces adjusted p-values of exactly 0 with a tiny number, because log₁₀(0) is not defined. `nlargest(10, "scores")` selects the 10 rows with the highest test score. The x-axis is limited to −5 … 8 to hide the extreme logFC values of nearly unexpressed genes (Section 10.3).

**Questions:**
1. Are there genes with a very small adjusted p-value but a logFC below 1? What does this show about significance and effect size?
2. Plot two of the top genes on the tissue with `sq.pl.spatial_scatter`. Do they follow the germinal centres?

---

## Self-check

1. What three properties make a good marker gene?
2. Define the p-value in one sentence.
3. What is the difference between a type I and a type II error?
4. Why is a tiny p-value common in spatial data, even for small differences?
5. A gene has logFC = −2. What does this mean?
6. Why is the Wilcoxon test more robust than the t-test?
7. You test 20,000 genes, and none has a real difference. About how many raw p-values below 0.05 do you expect?
8. What does an FDR of 5% mean?
9. What is double dipping, and why does it affect the p-values of cluster markers?
10. How did your project support its clusters without relying on marker p-values?
11. Why can a single tissue section not show that a difference exists in other people?

---

## Key terms

| Term | Definition |
|---|---|
| Marker gene | Gene with higher expression in one group than in the others |
| Hypothesis test | Formal procedure to decide whether data contradict a "no difference" statement |
| Null hypothesis (H₀) | The statement of no difference |
| Alternative hypothesis (H₁) | The statement that there is a difference |
| Test statistic | One number that summarizes how far the data are from H₀ |
| p-value | Probability of a result at least as extreme as observed, if H₀ were true |
| Significance level (α) | Threshold below which a p-value leads to rejecting H₀ (usually 0.05) |
| Type I error (false positive) | Rejecting H₀ when it is true |
| Type II error (false negative) | Not rejecting H₀ when it is false |
| Power | Probability of rejecting H₀ when there is a real difference |
| Effect size | Measure of how large a difference is |
| Log fold change (logFC) | log₂ ratio of expression in a group and outside it |
| Detection rate (`pct_nz`) | Share of spots with a non-zero value for a gene |
| Standard error | Measure of how much a mean varies between repeated samples |
| t-test / Welch's t-test | Test comparing two means / version allowing unequal variances |
| Normal distribution | Symmetric, bell-shaped distribution |
| Non-parametric test | Test that does not assume a specific distribution |
| Rank / tie | Position of a value after sorting / equal values sharing a rank |
| Wilcoxon rank-sum test (Mann–Whitney U) | Test comparing two groups by the ranks of their values |
| One-versus-rest | Comparing one group with all other observations combined |
| Multiple testing problem | Many tests produce many false positives by chance |
| Family-wise error rate (FWER) | Probability of at least one false positive among all tests |
| Bonferroni correction | Dividing α by the number of tests; controls the FWER |
| False discovery rate (FDR) | Expected share of false positives among significant results |
| Benjamini–Hochberg (BH) procedure | Method that controls the FDR |
| Adjusted p-value | p-value corrected for multiple testing |
| Double dipping (circular analysis) | Using the same data to define groups and to test differences between them |
| Count splitting | Dividing counts into two parts: one for clustering, one for testing |
| Independence | One observation gives no information about another |
| Pseudoreplication | Treating many measurements from one sample as independent samples |
| Pseudobulk | Summing counts per sample and group, to compare samples |
| Volcano plot | Plot of logFC against −log₁₀ p-value for all genes |

---

## Further reading

- Greenland S. et al. Statistical tests, P values, confidence intervals, and power: a guide to misinterpretations. *European Journal of Epidemiology* 31, 337–350 (2016).
- Benjamini Y., Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B* 57, 289–300 (1995). The original BH paper.
- Squair J. W. et al. Confronting false discoveries in single-cell differential expression. *Nature Communications* 12, 5692 (2021). Shows the pseudoreplication problem and the pseudobulk solution.
- Neufeld A. et al. Inference after latent variable estimation for single-cell RNA sequencing data. *Biostatistics* 25, 270–287 (2024). Introduces count splitting for double dipping.
- *Single-cell best practices* (sc-best-practices.org), chapter "Differential gene expression analysis".

---

## Answers to the self-check

1. A large difference between inside and outside the group, high specificity (expressed in few spots outside), and consistency (expressed in most spots inside).
2. The probability of getting a test statistic at least as extreme as the observed one, if the null hypothesis were true.
3. A type I error rejects a true null hypothesis (false positive). A type II error fails to reject a false null hypothesis (false negative).
4. Groups contain hundreds of spots. With so many observations, tests have high power and detect even very small differences.
5. The gene's expression in the group is a quarter of its expression outside the group (2⁻² = 0.25).
6. It uses ranks instead of values. A single extreme value changes its rank by only a few positions, so it cannot dominate the result.
7. About 1,000 (5% of 20,000).
8. Among all genes called significant, about 5% are expected to be false positives.
9. Double dipping means using the same data to define groups and to test them. The clusters were formed to separate spots with different expression, so tests between them find differences even in data without real groups. The p-values are therefore too small.
10. With independent evidence: the markers matched known biology, the clusters formed connected tissue regions without using location, and an independent single-cell reference gave the same regional cell types.
11. All spots come from one donor. Differences between regions within one sample say nothing about variation between people. That needs several samples, with the donor as the unit of comparison.