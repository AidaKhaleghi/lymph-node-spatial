# Chapter 13 · Neighbourhood analysis and cellular niches

**What you will learn**

- How to count which regions touch each other, and why raw counts depend on region size.
- How neighbourhood enrichment turns contact counts into z-scores with a permutation test, and what this test can and cannot show.
- How co-occurrence measures contacts across distances.
- How co-localization within spots works, and why proportions can be better than abundances.
- Three ways to find cellular niches: clustering compositions, neighbourhood compositions, and matrix factorization.
- What ligand–receptor analysis is, and why it needs care.

**Where this appears in the project:** notebook 06 (`sq.gr.interaction_matrix`, `sq.gr.nhood_enrichment`, the cell-type clustermap), `results/06_*.csv`, and the `nhood_perms` setting in `config.yaml`.

---

## 13.1 From single patterns to pairs

Chapter 12 measured the pattern of **one** variable at a time: is this gene or cell type spatially organized? This chapter studies **pairs**:

- Which regions touch each other?
- Which regions touch each other **more or less than expected by chance**?
- Which cell types appear **together** in the same spots?
- Which groups of cell types form recurring local environments?

These questions answer the second half of your project's research question: which cell types sit next to each other.

Two kinds of input are used:

| Input | Type | Example from the project |
|---|---|---|
| A **label** per spot | Categorical | The region from notebook 03 |
| **Abundances** per spot | Continuous | The 34 cell-type abundances from cell2location |

Labels lead to contact statistics (Sections 13.2–13.4). Abundances lead to co-localization and niches (Sections 13.5–13.6).

---

## 13.2 The interaction matrix

### Counting contacts

The simplest question is: how often does a spot of region A have a neighbour of region B?

The **interaction matrix** counts this for every pair of regions. It uses the spatial graph from notebook 05 (Chapter 12, Section 12.2). For every edge in the graph, it looks at the regions of the two spots, and adds 1 to the matching cell of the matrix.

With *k* regions, the result is a *k* × *k* table. Entry (A, B) is the number of edges from a spot of A to a spot of B.

### A small example

Take six spots in a line, with labels `A A B B B C`. Each spot's neighbours are the spots directly left and right of it. Counting each edge in both directions gives:

| | A | B | C |
|---|---|---|---|
| **A** | 2 | 1 | 0 |
| **B** | 1 | 4 | 1 |
| **C** | 0 | 1 | 0 |

The diagonal counts edges inside one region. The off-diagonal entries count contacts between regions. A and C never touch.

### Normalization

Notebook 06 used `normalized=True`. This divides each row by its sum, so each row sums to 1. Then entry (A, B) means: **of all neighbours of A spots, what share belongs to B?** In the example, row A becomes 0.67, 0.33, 0.

### The size problem

The normalized interaction matrix depends strongly on region size. A large region, such as the T-cell zone, is a neighbour of almost everything, only because it is large. A small region, such as the B/T boundary, appears as a rare neighbour, only because it is small.

So the interaction matrix shows **what is**, but not **what is unusual**. To find unusual contacts, we need to compare with what chance would produce. This is the job of the next method.

---

## 13.3 Neighbourhood enrichment

### The permutation test for pairs

**Neighbourhood enrichment** compares the observed contact counts with counts from random arrangements. It is a permutation test (Chapter 12, Section 12.4), applied to labels:

1. Count the contacts for every pair of regions in the real data. This gives the observed count matrix.
2. Shuffle the region labels randomly over the spots. The spot positions and the graph stay fixed. The number of spots in each region also stays fixed.
3. Count the contacts again.
4. Repeat steps 2–3 many times, here `n_perms=1000`.
5. For each pair of regions, compute a **z-score**:

$$z_{A,B} = \frac{\text{observed}_{A,B} - \text{mean of shuffled}_{A,B}}{\text{standard deviation of shuffled}_{A,B}}$$

The z-score says how many standard deviations the real count lies above or below the counts expected by chance. Squidpy stores the matrix of z-scores in `adata.uns["region_nhood_enrichment"]["zscore"]`, and the observed counts in `["count"]`.

### What the shuffle keeps and removes

The shuffle keeps the number of spots in each region. So a large region is also large in every shuffle. This removes the size problem of Section 13.2. A positive z-score means "more contact than expected for regions of these sizes".

The shuffle destroys all spatial structure. In a shuffled tissue, every region is scattered randomly over all spots.

### Reading the z-scores

- **Positive (red in your heatmap):** the two regions touch more than chance. They are **enriched** next to each other.
- **Negative (blue):** they touch less than chance. They are **depleted**, or they avoid each other.
- **Near 0:** no difference from chance.

### The diagonal

The diagonal (a region with itself) is always strongly positive. Regions from clustering are spatially connected (Chapter 9, Section 9.7). In a shuffle, they are scattered, so self-contacts are rare. This is expected, and it is not an interesting result. The interesting values are **off the diagonal**.

### A limitation of the null model

The shuffle compares the real tissue with a **completely random** tissue. Real regions are always connected, so almost every pair of regions differs strongly from this random tissue. Two consequences follow:

1. **The z-scores are very large.** Your values reached 94. With about 4,000 spots, even a small difference from random gives a large z-score (Chapter 12, Section 12.4). Compare z-scores with each other; do not read them as absolute measures of strength.
2. **Depletion is common.** Two regions can be "depleted" simply because each is compact. A compact region has most of its neighbours inside itself, which leaves few contacts for any other region.

A stricter null model would keep the shape of each region and only move it, but such models are more complex and not standard. The simple permutation test is useful when you focus on the **relative** order of the off-diagonal values.

### Your results

| Pair | z-score | Reason |
|---|---|---|
| Medulla – Sinuses | +17 | Medullary cords and medullary sinuses alternate (Chapter 2, Section 2.8) |
| Germinal centres – B-cell follicles | +4 | Germinal centres lie inside follicles |
| T-cell zone – B-cell follicles | −24 | B and T compartments are separated by chemokines (Chapter 2, Section 2.9) |
| T-cell zone – Stroma / capsule | −29 | The T zone lies deep in the node, away from the capsule |

---

## 13.4 Co-occurrence across distances

Neighbourhood enrichment uses only direct neighbours, 100 µm apart. Some relations work over longer distances. For example, the T-cell zone may avoid the follicles at 100 µm, but be common at 500 µm, because the two compartments alternate.

**Co-occurrence** measures contacts at increasing distances. For regions A and B and a distance interval *d*:

$$\text{co-occurrence}_{A,B}(d) = \frac{P(\text{B} \mid \text{A at distance } d)}{P(\text{B at distance } d)}$$

- The numerator is the share of B among all spots at distance *d* from an A spot.
- The denominator is the share of B among all spot pairs at distance *d*.

A value above 1 means B is found near A more often than expected at that distance. A value of 1 means no relation. At very large distances, the value approaches 1 for all pairs.

Squidpy computes this with `sq.gr.co_occurrence(adata, cluster_key="region", interval=...)`. The `interval` gives the distance edges in the same units as `adata.obsm["spatial"]`, which are pixels. Exercise 13.3 converts them into micrometres.

Co-occurrence shows the **scale** of a relation. A curve that falls quickly from a high value to 1 describes a close contact. A curve that stays above 1 over a long distance describes a broader association.

---

## 13.5 Co-localization within spots

### Correlating abundances

Contact statistics need a label per spot. But each Visium spot contains several cell types. cell2location gives the abundance of each type in each spot. So we can ask: **which cell types appear together in the same spots?**

Notebook 06 computed the **Spearman correlation** between the abundances of every pair of cell types across all spots. A high correlation means the two types are high in the same spots and low in the same spots. This is called **co-localization**.

The clustermap then reordered the cell types so that co-localized types sit next to each other. Blocks of high correlation showed groups of cell types that live together.

### The total-cell problem

Abundances are **numbers of cells**. A spot with many cells has higher abundances for **all** types. A spot with few cells, for example in the capsule, has lower abundances for all types. So the total number of cells per spot creates a positive correlation between all cell types, even without any real co-localization.

One solution is to use **proportions** instead of abundances. The proportion of type *f* in spot *s* is its abundance divided by the spot's total:

$$p_{s,f} = \frac{w_{s,f}}{\sum_{f'} w_{s,f'}}$$

Proportions remove the effect of the total. But they create a different effect: proportions sum to 1, so if one type goes up, others must go down. This introduces **negative** correlations. Data that sum to a fixed total are called **compositional data**.

Neither choice is perfect. Comparing both is a good check: a co-localization that appears with abundances **and** with proportions is more reliable. Exercise 13.4 does this.

### Within-spot and between-spot

Co-localization within spots and neighbourhood enrichment between spots measure different scales:

| Method | Scale | Question |
|---|---|---|
| Co-localization (notebook 06, Cell 5) | Inside one 55 µm spot | Do two cell types share the same spot? |
| Neighbourhood enrichment (notebook 06, Cell 4) | Between spots 100 µm apart | Do two regions touch? |
| Co-occurrence (Section 13.4) | From 100 µm to millimetres | At which distances do two regions meet? |

---

## 13.6 Cellular niches

### Definition

A **cellular niche** is a local tissue environment with a typical combination of cell types. The germinal centre is a classic niche: GC B cells, Tfh cells, FDCs, and tingible body macrophages always occur together, because they depend on each other (Chapter 2, Section 2.10).

Niches are related to regions, but the two concepts start from different data:

- **Regions** in notebook 03 came from **gene expression**.
- **Niches** come from **cell-type composition**: the mix of cell types in each spot, or around it.

There are three common ways to find niches.

### Method 1: cluster the compositions

Treat each spot's proportions (Section 13.5) as a vector with 34 entries. Cluster these vectors, for example with **k-means**. **k-means clustering** divides points into *k* groups. It places *k* group centres, assigns each point to its nearest centre, moves each centre to the mean of its points, and repeats until the assignments stop changing. Each cluster is a niche: a group of spots with a similar cell-type mix.

### Method 2: cluster the neighbourhood compositions

A niche is about a cell's **surroundings**, not only its own spot. So instead of each spot's own proportions, use the **average proportions in its neighbourhood**: the spot itself and its neighbours. With a row-standardized spatial graph (Chapter 12, Section 12.2), this average is one matrix multiplication. Then cluster these averaged vectors.

This approach is known as **cellular neighbourhood** analysis. It was introduced for single-cell imaging data, where each cell gets the composition of its nearest neighbours. It finds larger, smoother niches than Method 1.

### Method 3: matrix factorization

**Non-negative matrix factorization (NMF)** describes a table of non-negative numbers as the product of two smaller non-negative tables. For the abundance table (spots × cell types):

$$\text{Abundances} \;\approx\; \underbrace{\text{Spot weights}}_{\text{spots} \times k} \;\cdot\; \underbrace{\text{Factor loadings}}_{k \times \text{cell types}}$$

- Each of the *k* **factors** is a group of cell types that tend to occur together. Its loadings show how much each cell type belongs to it.
- Each spot gets a **weight** for each factor: how strongly the factor is present there.

Because all numbers are non-negative, factors can only **add** cell types together. They cannot subtract. This makes factors easy to read: each factor is a list of cell types with positive weights.

Unlike clustering, NMF does not force each spot into one group. A spot at the border of a follicle and the T zone can have weight on both factors. This fits Visium, where spots are mixtures. The cell2location authors use NMF in their tutorials to find groups of co-located cell types.

### Choosing the number of niches

As with clustering resolution (Chapter 9, Section 9.6), there is no single correct *k*. Useful criteria are: each niche should have a clear biological meaning, a clear spatial shape, and results should be stable across random starts.

---

## 13.7 Ligand–receptor analysis

### The idea

Cells communicate with signalling molecules. A **ligand** is a molecule released or displayed by one cell. A **receptor** is a protein on another cell that binds the ligand and passes a signal into that cell (Chapter 2, Section 2.9).

**Ligand–receptor analysis** looks for pairs where one cell type expresses a ligand and a nearby cell type expresses its receptor. Your project already showed two such pairs, without calling them that:

| Ligand (source) | Receptor (target) | Effect |
|---|---|---|
| `CXCL13` (FDCs) | `CXCR5` (B cells, Tfh cells) | Attracts cells into follicles |
| `CCL21` (FRCs) | `CCR7` (naive T cells, DCs) | Attracts cells into the T-cell zone |

Other well-known pairs in lymph nodes are `CD40LG` (Tfh cells) with `CD40` (B cells), which helps B cells survive in germinal centres, and `CXCL12` with `CXCR4`, which guides B cells into the dark zone.

### Databases and tools

Ligand–receptor pairs come from curated **databases**, such as CellPhoneDB and OmniPath. Tools use them to score all known pairs:

- **Squidpy** (`sq.gr.ligrec`): for each pair of clusters, computes the mean ligand expression in one and the mean receptor expression in the other, and tests the result with a permutation test.
- **LIANA**: combines several scoring methods.

For spatial data, newer methods also require that the ligand and the receptor are expressed **near each other**. A simple version is a **bivariate spatial correlation**: the correlation between the ligand in each spot and the average receptor expression in its neighbours (Exercise 13.6).

### Caution

Ligand–receptor results are hypotheses, not proof of communication, for four reasons:

1. **RNA is not protein.** A gene's mRNA level does not show how much protein is made, released, or active (Chapter 1, Section 1.9).
2. **Expression is not interaction.** Two cell types can express a pair without signalling to each other.
3. **Databases are incomplete**, and many pairs need extra proteins to work.
4. **In Visium, each spot is a mixture.** The ligand and the receptor may come from different cells in the same spot, or from the same cell.

Confirmation needs other experiments, for example protein staining or functional tests.

---

## 13.8 Interpretation and limits

The results of notebook 06 describe one tissue section. Four limits apply to all methods in this chapter:

1. **Spots, not cells.** All contacts are measured between 55 µm spots, 100 µm apart. Direct cell–cell contacts happen at about 10 µm. Visium cannot see them.
2. **Labels come from the same data.** The regions were defined from expression. The "B/T boundary" region exists **because** its spots are mixed. Its contacts with both compartments partly follow from how it was defined.
3. **One sample.** Without more samples, we cannot say whether a contact pattern is typical for lymph nodes or specific to this donor.
4. **Large z-scores.** They show that the tissue is not random, which is always true. Focus on the relative order of the off-diagonal values.

Your interpretation in notebook 06 followed these limits. It compared the z-scores with each other, explained the strongest contacts with known anatomy, and stated the scale problem.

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
import seaborn as sns
import squidpy as sq
from scipy import sparse

from spatialproj.io import load_config

cfg = load_config()
PROCESSED = cfg["paths"]["processed_dir"]
RESULTS = cfg["paths"]["results_dir"]
adata = sc.read_h5ad(PROCESSED / "05_svg.h5ad")

regions = adata.obs["region"].cat.categories
A = sparse.csr_matrix(adata.obsp["spatial_connectivities"])
A.data[:] = 1                                   # binary: 1 for every neighbour
abund = adata.obsm["c2l_q05"]
```

### Exercise 13.1: The interaction matrix by hand

Count contacts with one matrix product. `M` has one row per spot and one column per region, with a 1 in the spot's region. This is called **one-hot encoding**.

```python
codes = adata.obs["region"].cat.codes.to_numpy()
M = sparse.csr_matrix((np.ones(adata.n_obs), (np.arange(adata.n_obs), codes)),
                      shape=(adata.n_obs, len(regions)))

counts = (M.T @ A @ M).toarray()
by_hand = pd.DataFrame(counts / counts.sum(axis=1, keepdims=True), index=regions, columns=regions)

saved = pd.read_csv(RESULTS / "06_interaction_matrix.csv", index_col=0)
print("Matches notebook 06:", np.allclose(by_hand.to_numpy(), saved.to_numpy(), atol=1e-6))
by_hand.round(2)
```

Mᵀ · A · M sums, for every pair of regions, the edges between their spots. `keepdims=True` keeps the row sums as a column, so each row is divided by its own sum.

**Questions:**
1. Does your matrix match the one from notebook 06?
2. Which region is the most common neighbour of the "B/T boundary"? Is this because of contact, or because of size? (Hint: count the spots per region with `adata.obs["region"].value_counts()`.)

### Exercise 13.2: Neighbourhood enrichment by hand

```python
rng = np.random.default_rng(0)

def contact_counts(labels):
    M = sparse.csr_matrix((np.ones(len(labels)), (np.arange(len(labels)), labels)),
                          shape=(len(labels), len(regions)))
    return (M.T @ A @ M).toarray()

observed = contact_counts(codes)
shuffled = np.stack([contact_counts(rng.permutation(codes)) for _ in range(200)])

z = (observed - shuffled.mean(axis=0)) / shuffled.std(axis=0)
z = pd.DataFrame(z, index=regions, columns=regions)

saved_z = pd.read_csv(RESULTS / "06_nhood_zscore.csv", index_col=0)
print("Correlation with notebook 06:", np.corrcoef(z.to_numpy().ravel(), saved_z.to_numpy().ravel())[0, 1].round(3))
z.round(0)
```

This uses 200 shuffles instead of 1,000, to save time. `np.stack` combines the 200 matrices into one 3-dimensional array, so the mean and standard deviation can be computed for every pair at once.

**Questions:**
1. Are your z-scores close to the ones from notebook 06? Why are they not identical?
2. Look at the shuffled counts for Medulla – Sinuses: `shuffled[:, i, j]` for their positions. How far is the observed count from this distribution?

### Exercise 13.3: Co-occurrence across distances

```python
sf = adata.uns["spatial"][list(adata.uns["spatial"])[0]]["scalefactors"]
um_per_px = 55 / sf["spot_diameter_fullres"]

edges_um = np.arange(0, 1550, 100)                 # 0, 100, ..., 1500 µm
sq.gr.co_occurrence(adata, cluster_key="region", interval=edges_um / um_per_px)

occ = adata.uns["region_co_occurrence"]["occ"]     # regions × regions × distance bins
centres_um = edges_um[1:]

ref = list(regions).index("T-cell zone")
fig, ax = plt.subplots(figsize=(7, 4))
for i, name in enumerate(regions):
    if i != ref:
        ax.plot(centres_um, occ[i, ref, :], label=name)
ax.axhline(1, color="grey", ls="--")
ax.set_xlabel("Distance from T-cell zone spots (µm)")
ax.set_ylabel("Co-occurrence ratio")
ax.legend(fontsize=7)
plt.show()
```

The distances are converted from micrometres to pixels before the computation, because the spot coordinates are in pixels (Chapter 5, Section 5.6).

**Questions:**
1. Which region has the lowest ratio near the T-cell zone? Does it rise towards 1 with distance?
2. At about which distance do most curves approach 1? What does this distance tell you about the size of the tissue compartments?

### Exercise 13.4: Abundances or proportions?

```python
props = abund.div(abund.sum(axis=1), axis=0)

corr_abund = abund.corr(method="spearman")
corr_props = props.corr(method="spearman")

upper = np.triu_indices(len(abund.columns), k=1)
print(f"Mean pairwise correlation, abundances:  {corr_abund.to_numpy()[upper].mean():.3f}")
print(f"Mean pairwise correlation, proportions: {corr_props.to_numpy()[upper].mean():.3f}")

for a, b in [("B_GC_LZ", "T_CD4+_TfH_GC"), ("B_plasma", "T_CD8+_cytotoxic"), ("T_CD4+_naive", "B_naive")]:
    print(f"{a} vs {b}: abundances {corr_abund.loc[a, b]:+.2f}, proportions {corr_props.loc[a, b]:+.2f}")
```

`np.triu_indices(n, k=1)` gives the positions above the diagonal of an *n* × *n* matrix, so each pair is counted once.

**Questions:**
1. Is the mean correlation higher with abundances or with proportions? Which effect from Section 13.5 explains this?
2. Which of the three pairs keeps a positive correlation with both inputs? Which pairs change sign?

### Exercise 13.5: Three ways to find niches

**Method 1: k-means on proportions.**

```python
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score

k = 7
adata.obs["niche_spot"] = pd.Categorical(
    KMeans(n_clusters=k, n_init=10, random_state=0).fit_predict(props).astype(str)
)
```

**Method 2: k-means on neighbourhood proportions.** Include each spot itself in its neighbourhood, then average.

```python
A_self = A + sparse.identity(adata.n_obs, format="csr")
row_sums = np.asarray(A_self.sum(axis=1)).ravel()
W = sparse.diags(1 / row_sums) @ A_self
props_nb = W @ props.to_numpy()

adata.obs["niche_nb"] = pd.Categorical(
    KMeans(n_clusters=k, n_init=10, random_state=0).fit_predict(props_nb).astype(str)
)

for col in ["niche_spot", "niche_nb"]:
    print(f"{col}: ARI with regions = {adjusted_rand_score(adata.obs['region'], adata.obs[col]):.2f}")
sq.pl.spatial_scatter(adata, color=["region", "niche_spot", "niche_nb"], ncols=3)
```

`sparse.identity` is a matrix with 1 on the diagonal. Adding it connects each spot to itself.

**Method 3: NMF on abundances.**

```python
from sklearn.decomposition import NMF

nmf = NMF(n_components=k, init="nndsvda", random_state=0, max_iter=1000)
spot_weights = nmf.fit_transform(abund.to_numpy())
loadings = pd.DataFrame(nmf.components_, columns=abund.columns,
                        index=[f"factor_{i}" for i in range(k)])

for f in loadings.index:
    top = loadings.loc[f].sort_values(ascending=False).index[:5].tolist()
    print(f, top)

for i in range(k):
    adata.obs[f"factor_{i}"] = spot_weights[:, i]
sq.pl.spatial_scatter(adata, color=[f"factor_{i}" for i in range(k)], ncols=4, cmap="magma")
```

`init="nndsvda"` chooses a fixed starting point for NMF, which makes the result more stable.

**Questions:**
1. Which method gives the smoothest niches on the tissue? Why?
2. Which method agrees best with the expression regions (highest ARI)?
3. For each NMF factor, name the region or niche from Chapter 2 that its top cell types describe. Is there a germinal-centre factor?

### Exercise 13.6: A ligand next to its receptor

Correlate each spot's ligand expression with the average receptor expression of its neighbours.

```python
W_nb = sparse.diags(1 / np.maximum(np.asarray(A.sum(axis=1)).ravel(), 1)) @ A

def neighbour_corr(ligand, receptor):
    lig = adata[:, ligand].X.toarray().ravel()
    rec = adata[:, receptor].X.toarray().ravel()
    return np.corrcoef(lig, W_nb @ rec)[0, 1]

pairs = [("CXCL13", "CXCR5"), ("CCL21", "CCR7"), ("CCL19", "CCR7"),
         ("CD40LG", "CD40"), ("CXCL12", "CXCR4")]
for lig, rec in pairs:
    if lig in adata.var_names and rec in adata.var_names:
        print(f"{lig:7s} → {rec:6s}: r = {neighbour_corr(lig, rec):+.2f}")
```

`np.maximum(..., 1)` avoids division by zero for the isolated spots.

**Questions:**
1. Which pairs have a positive correlation? Do they match the chemokine systems from Chapter 2?
2. `CCR7` is expressed by naive T cells and naive B cells (Chapter 2, Exercise 2.2). How could this affect the result for `CCL21 → CCR7`?
3. Why is a positive correlation here not proof that the cells signal to each other?

---

## Self-check

1. What does entry (A, B) of the normalized interaction matrix mean?
2. Why does the interaction matrix favour large regions?
3. In neighbourhood enrichment, what does the shuffle keep, and what does it destroy?
4. Why is the diagonal of the z-score matrix always strongly positive?
5. Why are the z-scores in notebook 06 so large, and how should you read them?
6. What does a co-occurrence ratio above 1 at 300 µm mean?
7. Why does the total number of cells per spot create positive correlations between abundances?
8. What problem do proportions introduce?
9. What is the difference between Method 1 and Method 2 for finding niches?
10. Why does NMF suit Visium spots better than clustering into one group per spot?
11. Give two reasons why a ligand–receptor result is a hypothesis, not proof.

---

## Key terms

| Term | Definition |
|---|---|
| Interaction matrix | Counts of neighbour pairs between every two labels |
| Neighbourhood enrichment | Permutation test of whether two labels touch more or less than chance |
| Enriched / depleted | More / fewer contacts than expected by chance |
| Null model | Description of what data would look like without the effect of interest |
| Co-occurrence | Ratio of finding one label near another at a given distance, compared with chance |
| Co-localization | Two cell types appearing in the same spots |
| Spearman correlation | Correlation of the ranks of two variables |
| Proportion | Abundance of one type divided by the spot's total |
| Compositional data | Data whose parts sum to a fixed total |
| Cellular niche | Local tissue environment with a typical combination of cell types |
| k-means clustering | Clustering by repeatedly assigning points to the nearest of k centres |
| Cellular neighbourhood | Niche defined by the composition around each cell or spot |
| Non-negative matrix factorization (NMF) | Describing a non-negative table as the product of two smaller non-negative tables |
| Factor / loading (NMF) | A group of co-occurring cell types / a cell type's weight in it |
| One-hot encoding | Table with one column per category and a 1 in the column of each item's category |
| Ligand | Molecule from one cell that binds a receptor on another |
| Receptor | Protein that binds a ligand and passes a signal into the cell |
| Ligand–receptor analysis | Search for ligand and receptor pairs expressed by nearby cell types |
| Bivariate spatial correlation | Correlation of one variable with the neighbour average of another |

---

## Further reading

- Palla G. et al. Squidpy: a scalable framework for spatial omics analysis. *Nature Methods* 19, 171–178 (2022). Describes neighbourhood enrichment, co-occurrence, and ligand–receptor analysis in Squidpy.
- Schürch C. M. et al. Coordinated cellular neighborhoods orchestrate antitumoral immunity at the colorectal cancer invasive front. *Cell* 182, 1341–1359 (2020). Introduces cellular neighbourhood analysis.
- Lee D. D., Seung H. S. Learning the parts of objects by non-negative matrix factorization. *Nature* 401, 788–791 (1999). The original NMF paper.
- Armingol E. et al. Deciphering cell–cell interactions and communication from gene expression. *Nature Reviews Genetics* 22, 71–88 (2021). A review of ligand–receptor methods and their limits.
- Dimitrov D. et al. Comparison of methods and resources for cell–cell communication inference from single-cell RNA-seq data. *Nature Communications* 13, 3224 (2022). Introduces LIANA.

---

## Answers to the self-check

1. Of all neighbours of spots in region A, the share that belongs to region B.
2. A large region has many spots, so it is a neighbour of many other spots by size alone, without any special preference.
3. It keeps the spot positions, the graph, and the number of spots per region. It destroys all spatial structure of the labels.
4. Real regions are spatially connected, so most of their neighbours are in the same region. In a random shuffle, regions are scattered, and self-contacts are rare.
5. With about 4,000 spots, any difference from a completely random tissue gives a large z-score, and real tissue is never random. Compare the values with each other rather than reading them as absolute measures.
6. At about 300 µm from spots of region A, region B is found more often than expected for that distance.
7. Spots with more cells have higher abundances for all cell types, and spots with fewer cells have lower abundances for all. So all types rise and fall together with the total.
8. Proportions sum to 1, so when one type increases, others must decrease. This creates negative correlations that do not reflect biology.
9. Method 1 clusters each spot's own composition. Method 2 clusters the average composition of each spot and its neighbours, which describes the surroundings and gives smoother niches.
10. NMF gives each spot a weight for every factor, so a spot can contain several niches. Visium spots are mixtures, especially at borders, so this fits better than one label per spot.
11. RNA level is not protein level, and expression of a pair does not show that the cells interact. Also, databases are incomplete, and in Visium the ligand and receptor may come from the same or unrelated cells in a spot.