# Chapter 12 · Spatial statistics

**What you will learn**

- What spatial autocorrelation is, and why it is the central idea of spatial statistics.
- How spatial graphs and weight matrices describe "who is a neighbour of whom".
- The formula of Moran's I, with a worked example, and how to read its value.
- How permutation tests work, and why your p-values had a minimum of 0.0099.
- Geary's C as an alternative measure.
- What Moran's I depends on, including why thin structures score low.
- Local statistics, which show **where** a pattern is strongest.

**Where this appears in the project:** notebook 05 (`sq.gr.spatial_neighbors_grid`, `sq.gr.spatial_autocorr`), `results/05_moran_genes.csv`, `results/05_moran_celltypes.csv`, and the `spatial` section of `config.yaml`.

---

## 12.1 Spatial autocorrelation

### The idea

In most tissues, things that are close together are more similar than things that are far apart. Neighbouring spots share cell types, so they have similar expression. The geographer Waldo Tobler stated this idea for maps in 1970, and it is often called the **first law of geography**.

**Spatial autocorrelation** is the correlation of a variable with itself across space. "Auto" means "self". It answers one question: if I know the value at one location, how much do I know about the values at nearby locations?

- **Positive spatial autocorrelation:** neighbours have similar values. High values cluster together, and low values cluster together. Example: `CR2` is high in all spots of a follicle and low around it.
- **No spatial autocorrelation:** neighbours are no more similar than random pairs of spots.
- **Negative spatial autocorrelation:** neighbours have opposite values, like a chessboard. This is rare in tissue.

### Why it matters

Spatial autocorrelation gives two kinds of results in your project:

1. **Spatially variable genes (SVGs).** Genes with strong positive autocorrelation follow tissue structures (notebook 05).
2. **Spatially organized cell types.** The same measure applied to cell2location abundances shows which cell types form regions and which are spread evenly (notebook 05, Cell 9).

It is also a warning. Spatial autocorrelation means that neighbouring spots are not independent (Chapter 10, Section 10.7). Standard tests that assume independence give p-values that are too small for spatial data.

---

## 12.2 Spatial graphs and weights

### Defining neighbours

Every spatial statistic needs a definition of "neighbour". This definition is a **spatial graph**: each spot is a node, and edges connect neighbouring spots (Chapter 9, Section 9.3).

There are four common ways to build it:

| Method | Rule | Typical use |
|---|---|---|
| **Grid** | Direct neighbours on a regular grid | Visium (6 neighbours on the hexagonal grid) |
| **k nearest neighbours** | The *k* closest points by physical distance | Irregular point patterns |
| **Radius** | All points within a fixed distance | When a physical range matters, for example 50 µm |
| **Delaunay triangulation** | Connects points into non-overlapping triangles | Single-cell imaging data |

A **Delaunay triangulation** connects a set of points with triangles so that no point lies inside the circle through the corners of any triangle. It connects each cell to its natural surrounding cells, without a fixed number.

Your project used the grid method, `sq.gr.spatial_neighbors_grid(adata, n_neighs=6)`. The parameter `n_rings` sets how far the neighbourhood reaches:

- `n_rings=1`: the 6 direct neighbours (spots 100 µm away).
- `n_rings=2`: also the next ring, 18 spots in total.

### The weight matrix

The graph is stored as a **spatial weight matrix** *W*. Its entry *w*ᵢⱼ describes how much spot *j* counts as a neighbour of spot *i*. For the grid graph, *w*ᵢⱼ = 1 for neighbours and 0 otherwise. This is `adata.obsp["spatial_connectivities"]`.

Many statistics use a **row-standardized** weight matrix: each row is divided by its sum, so each row sums to 1. A spot with 6 neighbours gives each of them weight 1/6. A spot at the tissue edge with 3 neighbours gives each weight 1/3. Squidpy does this by default (`transformation=True` in `spatial_autocorr`). Row-standardization gives each spot the same total influence, whatever its number of neighbours.

### The spatial lag

With a row-standardized *W*, the product *W* · *x* has a simple meaning. For each spot, it is the **average value of its neighbours**. This average is called the **spatial lag**:

$$\text{lag}_i = \sum_j w_{ij} \, x_j$$

The spatial lag is the basis of Moran's I. Exercise 12.4 plots it.

---

## 12.3 Moran's I

### The formula

For *N* spots with values *x*ᵢ, mean *x̄*, and weights *w*ᵢⱼ:

$$I = \frac{N}{W} \cdot \frac{\sum_i \sum_j w_{ij}\,(x_i - \bar{x})(x_j - \bar{x})}{\sum_i (x_i - \bar{x})^2}$$

*W* (without indices) is the sum of all weights.

Read the formula in parts:

- (*x*ᵢ − *x̄*) is the **deviation** of spot *i* from the mean. It is positive for high spots and negative for low spots.
- The product (*x*ᵢ − *x̄*)(*x*ⱼ − *x̄*) is **positive** when two spots are both above or both below the mean. It is **negative** when one is above and one is below.
- The numerator sums this product over all **neighbour pairs** (where *w*ᵢⱼ > 0).
- The denominator is the total squared deviation. It scales the result, so that *I* does not depend on the units of *x*.
- The factor *N* / *W* corrects for the number of neighbour pairs.

So Moran's I asks: across all neighbour pairs, do neighbours tend to be on the same side of the mean?

### Reading the value

| Value of *I* | Meaning |
|---|---|
| Close to +1 | Strong positive autocorrelation: smooth regions of high and low values |
| Close to 0 | No spatial pattern |
| Below 0 | Negative autocorrelation: neighbours tend to be opposite |

Under the null hypothesis of no spatial pattern, the expected value is not exactly 0. It is −1 / (*N* − 1). With about 4,000 spots, this is −0.00025, so it is effectively 0.

With a row-standardized *W*, Moran's I is also the **slope** of a straight line that predicts the spatial lag from the spot's own value. This plot is called the **Moran scatterplot** (Exercise 12.4).

### A worked example

Take six spots in a line. Each spot's neighbours are the spots directly left and right of it. Compare three arrangements of the same values: three 1s and three 0s.

**Arrangement A: two blocks**, `1 1 1 0 0 0`.

- The mean is 0.5. The deviations are +0.5, +0.5, +0.5, −0.5, −0.5, −0.5.
- There are 5 neighbour pairs: (1,2), (2,3), (3,4), (4,5), (5,6). Their products are +0.25, +0.25, −0.25, +0.25, +0.25.
- Each pair counts twice in the double sum (*i* to *j* and *j* to *i*). So the numerator is 2 · 0.75 = 1.5.
- The denominator is 6 · 0.25 = 1.5.
- *W* is the number of directed neighbour links: 2 · 5 = 10.

$$I = \frac{6}{10} \cdot \frac{1.5}{1.5} = 0.6$$

**Arrangement B: alternating**, `1 0 1 0 1 0`. Every neighbour pair has one 1 and one 0, so every product is −0.25. The numerator is 2 · (−1.25) = −2.5, and *I* = 0.6 · (−2.5 / 1.5) = **−1.0**.

**Arrangement C: mixed**, `1 0 0 1 1 0`. This gives *I* = **−0.2**.

The values are the same in all three arrangements. Only their **positions** differ. Moran's I measures exactly this: the arrangement of values in space. Exercise 12.1 computes these examples.

### Moran's I in notebook 05

`sq.gr.spatial_autocorr(adata, mode="moran", genes=hvg, ...)` computed *I* for each of the 2,000 highly variable genes, using the log-normalized values in `adata.X` and the row-standardized grid graph. The results were stored in `adata.uns["moranI"]` and saved to `results/05_moran_genes.csv`.

---

## 12.4 Testing Moran's I

Moran's I measures the strength of a pattern. A test asks whether this strength could come from chance. Squidpy reports two kinds of p-values.

### The analytical test

Under the null hypothesis of no spatial pattern, statisticians have derived the mean and variance of *I*. For large *N*, *I* is approximately normally distributed. So *I* can be turned into a z-score, and the z-score into a p-value. This is `pval_norm` in your table. It is fast, but it relies on the normal approximation.

### The permutation test

A **permutation test** builds the null distribution directly from the data:

1. Compute *I* for the real arrangement of values.
2. Shuffle the values randomly over the spots. The spots and the graph stay the same; only the values move. This destroys any spatial pattern but keeps the distribution of values.
3. Compute *I* for the shuffled arrangement.
4. Repeat steps 2–3 many times, here `n_perms=100`.
5. The p-value is the share of shuffled arrangements with an *I* at least as high as the real one:

$$p = \frac{1 + \text{number of shuffles with } I_{\text{shuffled}} \geq I_{\text{real}}}{1 + \text{number of shuffles}}$$

The "1 +" in the numerator and denominator counts the real arrangement as one of the possible arrangements. It also prevents a p-value of exactly 0.

This is `pval_sim` in your table. The permutation test assumes that, without a spatial pattern, every arrangement of the values would be equally likely. This assumption is called **exchangeability**.

### Why the minimum p-value was 0.0099

If none of the 100 shuffles reaches the real *I*, the p-value is (1 + 0) / (1 + 100) = 1/101 ≈ **0.0099**. This is the smallest possible value with 100 permutations. All your top genes had exactly this value. To get smaller p-values, you need more permutations: 1,000 permutations give a minimum of about 0.001.

So for strong patterns, the permutation p-value only says "stronger than every shuffle". It cannot rank genes. This is one reason why notebook 05 ranked genes by *I*, not by p-value.

### Significance is easy to reach

With about 4,000 spots, even a weak pattern with *I* = 0.05 can be significant. In notebook 05, 1,037 of 2,000 genes had FDR < 0.05. Effect size matters more than significance here, as for markers (Chapter 10, Section 10.3).

---

## 12.5 Geary's C

**Geary's C** is a second measure of spatial autocorrelation. It compares the **differences** between neighbours, instead of their deviations from the mean:

$$C = \frac{(N - 1)}{2W} \cdot \frac{\sum_i \sum_j w_{ij}\,(x_i - x_j)^2}{\sum_i (x_i - \bar{x})^2}$$

| Value of *C* | Meaning |
|---|---|
| Between 0 and 1 | Positive autocorrelation: neighbours have similar values |
| Close to 1 | No spatial pattern |
| Above 1 | Negative autocorrelation |

The scale runs the opposite way to Moran's I: smaller *C* means a stronger pattern.

Moran's I and Geary's C usually rank genes similarly. They differ in what they emphasize. Moran's I is more sensitive to large regions that differ from the overall mean. Geary's C is more sensitive to local differences between direct neighbours. Squidpy computes Geary's C with `mode="geary"` (Exercise 12.8).

For the worked example in Section 12.3, Geary's C is 0.33 for the blocks, 1.67 for the alternating pattern, and 1.0 for the mixed pattern.

---

## 12.6 What Moran's I depends on

Moran's I is not only a property of a gene. It also depends on the graph and on the shape of the pattern. Five factors matter.

### 1. The size of a structure compared with the graph

Moran's I compares each spot with its direct neighbours, 100 µm away. A structure that is much larger than this distance, such as the T-cell zone, gives high *I*: almost all neighbours of a T-zone spot are also T-zone spots.

### 2. Thin structures

A structure that is **one spot wide**, such as a vessel or a sinus, has a problem. Each spot of the structure has at most two neighbours inside it, and four or more outside. So most neighbour pairs have opposite values, and *I* is low, even if the structure is real and clear on the map.

This is why `Endo` had a low Moran's I (0.39) in notebook 05, although endothelial cells formed a clear network of lines. Exercise 12.5 shows this effect with a synthetic line and a synthetic blob of the same size.

### 3. One large region compared with many small ones

One connected region has fewer border spots than many small regions with the same total size. Border spots lower *I*, because their neighbours are mixed. So `B_IFN`, in one compact region, had the highest *I* (0.87). Follicle markers, in about 20 small round follicles, had lower *I* values, although their pattern is equally clear.

### 4. Noise and expression level

Moran's I uses the measured values. A gene with low counts has much random noise from sampling (Chapter 3, Section 3.10). This noise has no spatial pattern, so it lowers *I*. A gene with the same true pattern but higher expression gets a higher *I*. This is partly why genes like `IGKC`, with very high counts, rank at the top.

### 5. Smoothing in the data

Anything that makes neighbouring spots more similar raises *I*. RNA diffusion between spots (Chapter 5, Section 5.8) is one example. Smoothing steps in an analysis are another. A high *I* reflects both biology and the measurement process.

### Multi-scale analysis

Because of factors 1–3, results can change with the neighbourhood size. Computing Moran's I with `n_rings=1` and `n_rings=2` shows which patterns are local and which extend further. Exercise 12.6 does this.

---

## 12.7 Local statistics

Moran's I is a **global** statistic: one number for the whole tissue. It does not say **where** the pattern is strongest.

A **local indicator of spatial association (LISA)** gives one value per spot. The **local Moran's I** of spot *i* is:

$$I_i = \frac{(x_i - \bar{x})}{m_2} \sum_j w_{ij} \, (x_j - \bar{x})$$

where *m*₂ = Σᵢ (*x*ᵢ − *x̄*)² / *N* is the average squared deviation.

Each spot falls into one of four groups, by the sign of its own deviation and its spatial lag:

| Spot value | Neighbour average | Group | Meaning |
|---|---|---|---|
| High | High | **High–high** | Hotspot: part of a high region |
| Low | Low | **Low–low** | Coldspot: part of a low region |
| High | Low | High–low | High spot surrounded by low spots |
| Low | High | Low–high | Low spot surrounded by high spots |

A positive local *I*ᵢ means high–high or low–low. A negative local *I*ᵢ means one of the two mixed groups. With row-standardized weights, the average of all local values equals the global Moran's I.

High–low spots are interesting. They can be noise, or small real structures that a global statistic misses.

Squidpy does not compute local Moran's I directly. The PySAL library (package `esda`) does, with permutation p-values for each spot. Exercise 12.7 computes the values with NumPy.

Another common local statistic is the **Getis–Ord Gi\***. It measures whether a spot and its neighbours together have unusually high or low values. It finds hotspots and coldspots.

---

## 12.8 Other methods for spatially variable genes

Moran's I is fast and simple. Several specialized methods also detect spatially variable genes:

| Method | Approach |
|---|---|
| **SpatialDE** | Models expression as a smooth function of location (a Gaussian process) and tests whether the spatial part is needed |
| **SPARK-X** | Tests whether expression is related to location, with a fast non-parametric test |
| **nnSVG** | Gaussian process model that scales to many spots |
| **Hotspot** | Uses a neighbour graph, similar to Moran's I, with a model for count data |

A **Gaussian process** is a statistical model for smooth functions. It assumes that values at nearby points are correlated, with a correlation that decreases with distance.

Model-based methods can estimate the **length scale** of a pattern: the distance over which values stay similar. This addresses the size problems of Section 12.6. Moran's I remains a common baseline because it is fast, simple to explain, and needs no model assumptions.

---

## 12.9 Summary of notebook 05

| Step | Function | Result |
|---|---|---|
| Build the spatial graph | `sq.gr.spatial_neighbors_grid(n_neighs=6)` | `obsp["spatial_connectivities"]` |
| Moran's I for 2,000 HVGs | `sq.gr.spatial_autocorr(mode="moran", n_perms=100)` | `results/05_moran_genes.csv` |
| Moran's I for 34 cell types | `sq.gr.spatial_autocorr(..., attr="obs")` | `results/05_moran_celltypes.csv` |

Your main findings, explained with this chapter:

- **About half of the HVGs had no spatial pattern.** High variance across spots does not require spatial structure (Chapter 8, Section 8.8).
- **The minimum permutation p-value was 1/101.** So genes were ranked by *I*.
- **Immunoglobulin genes ranked highest.** They have very high counts (factor 4) and large connected regions in the medulla (factor 1).
- **`Endo` scored low.** Its structures are one spot wide (factor 2).
- **`B_IFN` scored highest.** It occupies one compact region (factor 3).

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

from spatialproj.io import load_config

cfg = load_config()
PROCESSED = cfg["paths"]["processed_dir"]
RESULTS = cfg["paths"]["results_dir"]
adata = sc.read_h5ad(PROCESSED / "05_svg.h5ad")


def moran(W, x):
    """Global Moran's I for values x and weight matrix W."""
    W = sparse.csr_matrix(W, dtype=float)
    z = np.asarray(x, dtype=float) - np.mean(x)
    return len(z) / W.sum() * (z @ (W @ z)) / (z @ z)


def row_standardize(W):
    """Divide each row by its sum; rows without neighbours stay 0."""
    W = sparse.csr_matrix(W, dtype=float)
    sums = np.asarray(W.sum(axis=1)).ravel()
    inv = np.divide(1.0, sums, out=np.zeros_like(sums), where=sums > 0)
    return sparse.diags(inv) @ W
```

`moran` implements the formula from Section 12.3. The `@` operator is matrix multiplication. `W @ z` gives each spot the weighted sum of its neighbours' deviations.

### Exercise 12.1: The worked example

```python
W_line = np.zeros((6, 6))
for i in range(5):
    W_line[i, i + 1] = W_line[i + 1, i] = 1

for name, x in {"blocks": [1, 1, 1, 0, 0, 0],
                "alternating": [1, 0, 1, 0, 1, 0],
                "mixed": [1, 0, 0, 1, 1, 0]}.items():
    print(f"{name:12s} I = {moran(W_line, x):+.2f}")
```

**Questions:**
1. Do the values match Section 12.3?
2. Find an arrangement of three 1s and three 0s with a higher *I* than "blocks". Is it possible? Why or why not?

### Exercise 12.2: Moran's I for a real gene

Compute Moran's I by hand with the project's spatial graph, and compare with the value from notebook 05.

```python
W = row_standardize(adata.obsp["spatial_connectivities"])
moran_table = pd.read_csv(RESULTS / "05_moran_genes.csv", index_col=0)

for gene in ["IGKC", "CR2", "CCL21", "CD3E"]:
    x = adata[:, gene].X.toarray().ravel()
    print(f"{gene:6s} by hand: {moran(W, x):.3f}   notebook 05: {moran_table.loc[gene, 'I']:.3f}")
```

**Question:** Do the values match? If they differ slightly, which step could cause it? (Hint: the 3 isolated spots without neighbours.)

### Exercise 12.3: A permutation test by hand

```python
rng = np.random.default_rng(0)
x = adata[:, "CD3E"].X.toarray().ravel()
I_real = moran(W, x)

n_perms = 999
I_null = np.array([moran(W, rng.permutation(x)) for _ in range(n_perms)])
p = (1 + np.sum(I_null >= I_real)) / (1 + n_perms)

print(f"Real I = {I_real:.3f}")
print(f"Shuffled I: mean {I_null.mean():.4f}, max {I_null.max():.4f}")
print(f"Permutation p-value = {p:.4f}  (minimum possible: {1 / (1 + n_perms):.4f})")

plt.hist(I_null, bins=40)
plt.axvline(I_real, color="red", label="real I")
plt.xlabel("Moran's I")
plt.legend()
plt.show()
```

`rng.permutation(x)` returns the values in a random order. This takes about a minute.

**Questions:**
1. Is the mean of the shuffled values close to −1/(*N* − 1)?
2. How far is the real *I* from the shuffled values? Is the p-value at its minimum?
3. With 999 permutations, what is the smallest possible p-value? How does it compare with notebook 05?

### Exercise 12.4: The Moran scatterplot

```python
x = adata[:, "CCL21"].X.toarray().ravel()
z = (x - x.mean()) / x.std()
lag = W @ z

slope = np.polyfit(z, lag, 1)[0]
print(f"Slope = {slope:.3f}   Moran's I = {moran(W, x):.3f}")

fig, ax = plt.subplots(figsize=(5, 5))
ax.scatter(z, lag, s=3, alpha=0.4)
ax.axhline(0, color="grey", lw=0.8)
ax.axvline(0, color="grey", lw=0.8)
ax.set_xlabel("CCL21 (z-score)")
ax.set_ylabel("Average of neighbours (spatial lag)")
plt.show()
```

`np.polyfit(z, lag, 1)` fits a straight line and returns its slope and intercept.

**Questions:**
1. Is the slope equal to Moran's I? (It is close, but not identical, because of the isolated spots.)
2. Which corner of the plot holds the T-cell zone spots? Which holds the follicle spots?

### Exercise 12.5: Thin structures and compact regions

Create two synthetic patterns on your real spot grid, with the same number of spots: a compact round region and a thin line.

```python
xy = adata.obsm["spatial"].astype(float)
centre = np.median(xy, axis=0)
dist = np.linalg.norm(xy - centre, axis=1)

n = 150
blob = np.zeros(adata.n_obs)
blob[np.argsort(dist)[:n]] = 1                      # the 150 spots closest to the centre

line = np.zeros(adata.n_obs)
row = adata.obs["array_row"].to_numpy()
middle_row = int(np.median(row))
line_spots = np.where(row == middle_row)[0]
line[line_spots[:n]] = 1                            # up to 150 spots in one grid row

print(f"Blob: {int(blob.sum())} spots, I = {moran(W, blob):.3f}")
print(f"Line: {int(line.sum())} spots, I = {moran(W, line):.3f}")

adata.obs["synthetic_blob"] = blob
adata.obs["synthetic_line"] = line
sq.pl.spatial_scatter(adata, color=["synthetic_blob", "synthetic_line"], ncols=2)
```

**Questions:**
1. Which pattern has the higher Moran's I? By how much?
2. Both patterns are perfectly clear on the map. What does this show about using Moran's I to compare structures of different shapes?
3. Relate this to the result for `Endo` in notebook 05.

### Exercise 12.6: Neighbourhood size

Build a second graph with two rings of neighbours, and compare Moran's I for cell types with different shapes.

```python
sq.gr.spatial_neighbors_grid(adata, n_neighs=6, n_rings=2, key_added="spatial2")
W2 = row_standardize(adata.obsp["spatial2_connectivities"])

rows = []
for ct in ["B_IFN", "T_CD4+_naive", "B_GC_DZ", "FDC", "Endo", "Mast"]:
    x = adata.obs[ct].to_numpy()
    rows.append({"cell type": ct, "I (1 ring)": moran(W, x), "I (2 rings)": moran(W2, x)})
pd.DataFrame(rows).set_index("cell type").round(3)
```

`key_added="spatial2"` stores the new graph as `obsp["spatial2_connectivities"]`, so the original graph stays unchanged.

**Questions:**
1. Does *I* go up or down for each cell type with the larger neighbourhood?
2. Which cell types lose the most? Are they the ones with small or thin structures?

### Exercise 12.7: Local Moran's I

Compute the local Moran's I for `CXCL13`, and map the four groups from Section 12.7.

```python
x = adata[:, "CXCL13"].X.toarray().ravel()
z = x - x.mean()
m2 = (z @ z) / len(z)
lag = W @ z
local_I = z * lag / m2

group = np.select(
    [(z > 0) & (lag > 0), (z < 0) & (lag < 0), (z > 0) & (lag < 0), (z < 0) & (lag > 0)],
    ["high-high", "low-low", "high-low", "low-high"],
    default="none",
)
adata.obs["CXCL13_local_I"] = local_I
adata.obs["CXCL13_lisa"] = pd.Categorical(group)

print(adata.obs["CXCL13_lisa"].value_counts())
print(f"Mean of local I: {local_I.mean():.3f}   Global I: {moran(W, x):.3f}")
sq.pl.spatial_scatter(adata, color=["CXCL13", "CXCL13_lisa"], ncols=2)
```

`np.select` picks a label for each spot from the first condition that is true. This simple version shows all spots, without a significance test for each spot.

**Questions:**
1. Where are the high–high spots? Do they match the follicles?
2. Is the mean of the local values close to the global Moran's I?
3. Look at the high–low spots. Are they scattered, or do they form small structures?

### Exercise 12.8: Geary's C

```python
top = moran_table.index[~moran_table.index.str.startswith("MT-")][:200].tolist()
sq.gr.spatial_autocorr(adata, mode="geary", genes=top, n_perms=None)
geary = adata.uns["gearyC"]

both = moran_table.loc[top, ["I"]].join(geary[["C"]])
print(both.corr(method="spearman").round(3))
both.head(10)
```

`n_perms=None` skips the permutation test, which is faster.

**Questions:**
1. Is the Spearman correlation between *I* and *C* positive or negative? Why? (Hint: Section 12.5, the direction of the scales.)
2. Are there genes with a high rank by *I* but a lower rank by *C*? What could make them different?

---

## Self-check

1. What is spatial autocorrelation? Give an example of positive autocorrelation from your data.
2. Name three ways to build a spatial graph. Which one did your project use?
3. What does row-standardization do, and why is it useful at the tissue edge?
4. What is the spatial lag of a spot?
5. In the Moran's I formula, when is the product (*x*ᵢ − *x̄*)(*x*ⱼ − *x̄*) negative?
6. What value of Moran's I do you expect with no spatial pattern?
7. Describe the steps of a permutation test.
8. Why was the smallest p-value in notebook 05 equal to 0.0099?
9. How does Geary's C differ from Moran's I in what it measures and in the direction of its scale?
10. Why does a vessel that is one spot wide get a low Moran's I?
11. What does a high–low spot in a local Moran's I map mean?

---

## Key terms

| Term | Definition |
|---|---|
| First law of geography | Near things are more related than distant things (Tobler, 1970) |
| Spatial autocorrelation | Correlation of a variable with itself across space |
| Positive / negative autocorrelation | Neighbours similar / neighbours opposite |
| Spatial graph | Graph whose edges connect neighbouring locations |
| Delaunay triangulation | Graph that connects points into non-overlapping triangles |
| `n_rings` | Number of grid rings counted as neighbours |
| Spatial weight matrix (*W*) | Matrix of neighbour weights between all pairs of spots |
| Row-standardization | Dividing each row of *W* by its sum, so each row sums to 1 |
| Spatial lag | Weighted average of a spot's neighbours' values |
| Moran's I | Global measure of spatial autocorrelation based on deviations from the mean |
| Deviation | Difference between a value and the mean |
| Moran scatterplot | Plot of each spot's value against its spatial lag; slope ≈ Moran's I |
| Permutation test | Test that builds the null distribution by shuffling values |
| Exchangeability | Assumption that all arrangements are equally likely under the null hypothesis |
| Geary's C | Global measure of spatial autocorrelation based on differences between neighbours |
| Global / local statistic | One value for the whole tissue / one value per spot |
| LISA | Local indicator of spatial association |
| Local Moran's I | Per-spot version of Moran's I |
| Hotspot / coldspot | Region of high values / low values surrounded by similar values |
| Getis–Ord Gi\* | Local statistic that finds hotspots and coldspots |
| Gaussian process | Statistical model for smooth functions with distance-dependent correlation |
| Length scale | Distance over which values stay similar |

---

## Further reading

- Moran P. A. P. Notes on continuous stochastic phenomena. *Biometrika* 37, 17–23 (1950). The original paper.
- Anselin L. Local indicators of spatial association—LISA. *Geographical Analysis* 27, 93–115 (1995).
- The PySAL documentation (pysal.org), package `esda`, for global and local spatial statistics in Python.
- Palla G. et al. Squidpy: a scalable framework for spatial omics analysis. *Nature Methods* 19, 171–178 (2022).
- Svensson V., Teichmann S. A., Stegle O. SpatialDE: identification of spatially variable genes. *Nature Methods* 15, 343–346 (2018).

---

## Answers to the self-check

1. Spatial autocorrelation is the correlation of a variable with itself across space. Example: `CR2` is high in all spots of a follicle and low around it.
2. Grid neighbours, k nearest neighbours, radius, or Delaunay triangulation. The project used the grid method with 6 neighbours.
3. It divides each spot's weights by their sum, so each spot's weights sum to 1. At the edge, a spot with fewer neighbours then has the same total influence as a spot with six.
4. The weighted average of its neighbours' values.
5. When one spot is above the mean and the other is below.
6. −1/(N − 1), which is close to 0 for many spots.
7. Compute the statistic for the real data. Shuffle the values over the spots many times, and compute the statistic each time. The p-value is the share of shuffles with a statistic at least as extreme as the real one, counting the real data as one of them.
8. With 100 permutations, if no shuffle reaches the real value, the p-value is 1/(1 + 100) = 1/101 ≈ 0.0099.
9. Moran's I uses deviations from the mean; Geary's C uses squared differences between neighbours, so it is more sensitive to local differences. Strong positive autocorrelation gives a high I, but a low C (below 1).
10. Each spot of the vessel has most of its neighbours outside the vessel. So most neighbour pairs have opposite values, which lowers I even when the structure is real.
11. A spot with a high value whose neighbours have low values. It can be noise or a small real structure.