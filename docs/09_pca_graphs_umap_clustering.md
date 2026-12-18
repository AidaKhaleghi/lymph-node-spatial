# Chapter 9 · PCA, neighbour graphs, UMAP, and clustering

**What you will learn**

- Why each spot can be seen as a point in a space with thousands of dimensions, and why this is a problem.
- How principal component analysis (PCA) reduces these dimensions, and how to read its results.
- What a k-nearest-neighbour graph is, and how Scanpy builds it.
- What UMAP does, and which features of a UMAP plot you can and cannot interpret.
- How Leiden clustering finds groups in a graph, and what the resolution parameter controls.
- How to choose a resolution, and what is special about clustering spatial data.

**Where this appears in the project:** notebook 03, cells 3–7, and the `clustering` section of `config.yaml`.

---

## 9.1 Spots as points in gene space

### Vectors

After normalization (Chapter 8), each spot is described by a list of numbers: one value per gene. A list of numbers is called a **vector**. If we use the 2,000 highly variable genes, each spot is a vector with 2,000 entries.

A vector with 2 entries can be drawn as a point on a flat plane: the first entry is the x-coordinate, the second the y-coordinate. A vector with 3 entries is a point in 3-dimensional space. In the same way, a vector with 2,000 entries is a point in a **2,000-dimensional space**. We cannot draw this space, but the mathematics works the same way. This space is often called **gene expression space**.

### Distance

Two spots with similar expression are close in this space. The usual measure of closeness is the **Euclidean distance**: the straight-line distance between two points. For two spots *a* and *b* with values *a*₁ … *a*ₙ and *b*₁ … *b*ₙ:

$$d(a, b) = \sqrt{(a_1 - b_1)^2 + (a_2 - b_2)^2 + \dots + (a_n - b_n)^2}$$

In 2 dimensions, this is the Pythagorean theorem. In 2,000 dimensions, it is the same formula with 2,000 terms.

### The curse of dimensionality

Distances in very high-dimensional spaces behave badly. Every gene adds some noise to the distance. With thousands of genes, the noise from all genes adds up, and the real differences from a few important genes become small in comparison. As a result, all spots appear roughly equally far from each other. This problem is called the **curse of dimensionality**.

The solution is to find a smaller number of new dimensions that keep the real differences and leave out most of the noise. This is called **dimensionality reduction**. PCA is the standard first step.

---

## 9.2 Principal component analysis (PCA)

### The idea

Many genes vary together. For example, all immunoglobulin genes are high in plasma-cell spots and low elsewhere. So their 20 or more dimensions carry mostly one piece of information: "how many plasma cells are in this spot".

**PCA** finds new axes, called **principal components (PCs)**, that capture such shared variation:

- **PC1** is the direction in gene space along which the spots vary most.
- **PC2** is the direction of the next largest variation, at a right angle to PC1.
- **PC3** is at a right angle to both, and so on.

"At a right angle" is also called **orthogonal**. Orthogonal components carry no overlapping information.

### A small example

Imagine only two genes, A and B, that are strongly related: spots with high A also have high B. The points form a long, thin cloud along a diagonal line.

- PC1 lies along this diagonal. It captures almost all the variation: "A and B together are high or low".
- PC2 lies across the diagonal. It captures only the small differences between A and B.

If we keep only PC1, we lose little information, and we have one dimension instead of two. Exercise 9.1 computes this example.

### The steps

1. **Centre** the data: subtract each gene's mean, so every gene has mean 0.
2. Compute the **covariance matrix**: a table with one row and one column per gene. Each entry measures how strongly two genes vary together. **Covariance** is positive when two genes rise and fall together, and negative when one rises as the other falls.
3. Find the **eigenvectors** of the covariance matrix. An eigenvector of a matrix is a direction that the matrix only stretches, without turning. For a covariance matrix, the eigenvectors are the principal components. Each eigenvector has an **eigenvalue**: the variance along that direction.
4. Sort the components by eigenvalue, from largest to smallest.
5. Project each spot onto the first *k* components. The projection gives each spot *k* new coordinates.

In practice, software uses a method called **singular value decomposition (SVD)**, which gives the same result without computing the large covariance matrix. You do not need the details of SVD to use PCA.

### What PCA produces

| Result | Meaning | Where Scanpy stores it |
|---|---|---|
| **Scores** | Each spot's coordinates on each PC | `adata.obsm["X_pca"]` (spots × PCs) |
| **Loadings** | Each gene's weight in each PC | `adata.varm["PCs"]` (genes × PCs) |
| **Explained variance ratio** | Share of total variance captured by each PC | `adata.uns["pca"]["variance_ratio"]` |

A gene with a large positive or negative **loading** on a PC contributes strongly to it. The top-loading genes show what a PC means biologically. For example, if PC1 has high loadings for immunoglobulin genes, PC1 separates plasma-cell spots from the rest (Exercise 9.2).

In notebook 03, PCA used only the 2,000 highly variable genes. The loadings of all other genes are 0.

### How many components

Each PC explains less variance than the previous one. The first PCs capture real biological structure. Later PCs capture mostly noise.

The **elbow plot** (notebook 03, `sc.pl.pca_variance_ratio`) shows the explained variance ratio of each PC. The curve falls fast and then flattens. The point where it flattens is the **elbow**. Components after the elbow add little.

Your elbow was around PC 15–20, and you used 30. Using a few more PCs than the elbow is safe: the extra PCs add a little noise, but they also keep weaker biological signals. Using too few PCs can lose a small cell population completely.

### Scaling

Some workflows **scale** each gene to variance 1 before PCA (`sc.pp.scale`). Then every gene has the same weight. Without scaling, genes with high variance after the log transform have more influence. Your project did not scale. Both choices are common. Scaling gives more weight to genes with small but consistent differences, and also to noisy genes.

---

## 9.3 The neighbour graph

### Graphs

A **graph** is a set of **nodes** connected by **edges**. In the neighbour graph, each spot is a node. An edge connects two spots with similar expression.

Some terms:

- A **weighted graph** has a number on each edge, its **weight**. Here, a larger weight means more similar spots.
- The **degree** of a node is the number of its edges, or the sum of its edge weights.
- An **adjacency matrix** stores a graph as a table: one row and one column per node. The entry at row *i* and column *j* is the weight of the edge between *i* and *j*, or 0 if there is none. Most entries are 0, so it is stored as a sparse matrix (Chapter 6, Section 6.4).

### The k-nearest-neighbour graph

A **k-nearest-neighbour (kNN) graph** connects each node to its *k* closest nodes. `sc.pp.neighbors` builds it in three steps:

1. **Find neighbours.** For each spot, find the *k* = 15 spots with the smallest Euclidean distance in PCA space, using the first 30 PCs (`n_neighbors=15`, `n_pcs=30`). The spot counts as its own first neighbour, so 14 other spots are stored. These distances go into `adata.obsp["distances"]`.
2. **Convert distances into weights.** Scanpy's default (`method="umap"`) gives each edge a weight between 0 and 1. The closest neighbour gets weight 1. More distant neighbours get smaller weights. The scale of this decrease is set separately for each spot. So spots in dense and in sparse regions of gene space are treated fairly.
3. **Make the graph symmetric.** If *a* is a neighbour of *b*, but *b* is not a neighbour of *a*, the two weights are combined so that the edge exists in both directions. As a result, some spots have more than 14 edges. The weights go into `adata.obsp["connectivities"]`.

The connectivities matrix is the input for both UMAP and Leiden.

### Why a graph

A graph keeps only the local structure: who is close to whom. It ignores large distances, which are unreliable in high-dimensional data (Section 9.1). Clustering on a graph finds groups of spots that are well connected to each other.

### Choosing k

- A **small k** (for example 5) keeps very local structure. It can find small groups, but the graph is noisy and can break into pieces.
- A **large k** (for example 50) gives a smoother graph. It can merge small groups into larger ones.

Values between 10 and 30 are common. 15 is the Scanpy default.

### Two different graphs

Your project built two graphs on the same spots:

| | Expression graph (notebook 03) | Spatial graph (notebook 05) |
|---|---|---|
| Edges connect | Spots with similar expression | Spots that touch on the slide |
| Built from | PCA coordinates | Spot positions on the hexagonal grid |
| Stored in | `obsp["connectivities"]`, `obsp["distances"]` | `obsp["spatial_connectivities"]`, `obsp["spatial_distances"]` |
| Used for | UMAP, Leiden clustering | Moran's I, neighbourhood enrichment |

Exercise 9.3 compares them: how many of a spot's expression neighbours are also its physical neighbours?

---

## 9.4 UMAP

### The goal

We want to look at the structure of the data, but we can only see two dimensions. **UMAP** (uniform manifold approximation and projection) places each spot in two dimensions so that spots that are neighbours in the graph lie close together.

A **manifold** is a shape that looks flat when you view a small part of it, but can be curved as a whole, like the surface of the Earth. UMAP assumes that the data lies on such a shape inside gene space. This explains its name.

### The steps

1. **Start from the neighbour graph** with its edge weights (Section 9.3).
2. **Choose a starting layout** in two dimensions. Scanpy uses a layout computed from the graph structure.
3. **Improve the layout step by step.** In each step:
   - Spots connected by an edge **attract** each other. Strong edges attract more.
   - Randomly chosen pairs of unconnected spots **repel** each other.
4. Stop after a fixed number of steps.

The result is stored in `adata.obsm["X_umap"]`.

### Parameters

- `min_dist` sets how tightly points may be packed together. Small values (0.1) give tight, separated groups. Large values (0.8) give a more even spread.
- The neighbour graph's *k* also shapes the result, because UMAP uses the same graph.

Exercise 9.4 shows the effect of `min_dist`.

### What you can and cannot read from a UMAP

UMAP keeps **local** structure well, and **global** structure poorly.

| You can read | You cannot read |
|---|---|
| Which spots are similar to each other | Distances between distant groups |
| Whether a cluster is connected or split | The size of a cluster: tight or spread out has no meaning |
| Smooth transitions between groups | The relative position of separate groups |

Your UMAP in notebook 03 showed one connected shape without separate islands. This fits Visium data: spots are mixtures of cell types, so they form gradients between regions (Chapter 5, Section 5.8).

UMAP is for **visualization only**. The project did not use UMAP coordinates for clustering or statistics. Leiden used the neighbour graph directly.

An older method with the same purpose is **t-SNE** (t-distributed stochastic neighbour embedding). It has similar strengths and limits.

---

## 9.5 Leiden clustering

### Communities

**Clustering** means dividing data points into groups so that points in one group are similar to each other. On a graph, a good group is a **community**: a set of nodes with many edges inside the set and few edges to the rest of the graph.

### Modularity

**Modularity** is a number that measures how good a division into communities is. It compares the edges inside each community with the number expected by chance, if the edges were placed randomly but each node kept its degree.

For an unweighted graph with *m* edges, divided into communities *c*:

$$Q = \sum_{c} \left[ \frac{L_c}{m} - \gamma \left( \frac{d_c}{2m} \right)^2 \right]$$

- *L*꜀ is the number of edges inside community *c*.
- *d*꜀ is the sum of the degrees of all nodes in community *c*.
- The first term is the share of all edges that lie inside *c*.
- The second term is the share expected by chance.
- **γ** (gamma) is the **resolution parameter** (Section 9.6).

A high *Q* means that communities have many more internal edges than expected. For weighted graphs, the formula uses sums of weights instead of numbers of edges.

**A worked example.** Take two triangles, nodes {0, 1, 2} and {3, 4, 5}, connected by one edge between nodes 2 and 3. There are *m* = 7 edges. Each triangle has 3 internal edges, and the degrees in each triangle sum to 7. With γ = 1:

$$Q = 2 \cdot \left[ \frac{3}{7} - \left( \frac{7}{14} \right)^2 \right] = 2 \cdot (0.429 - 0.25) = 0.357$$

If all six nodes form one community, *Q* = 0: everything is inside, but that is also what chance predicts. Exercise 9.6 computes these values.

### The Leiden algorithm

Finding the division with the highest modularity is too slow to compute exactly for large graphs. The **Leiden algorithm** finds a very good division in three repeated phases:

1. **Local moving.** Start with each node in its own community. Move single nodes to a neighbouring community whenever this increases *Q*.
2. **Refinement.** Split each community into well-connected sub-communities. This step is the main improvement over the older **Louvain algorithm**. Louvain can produce communities whose parts are poorly connected or even disconnected. Leiden guarantees that every community is connected.
3. **Aggregation.** Merge each community into a single node, and repeat from step 1 on this smaller graph.

`n_iterations=2` in notebook 03 runs this cycle twice. The algorithm visits nodes in a random order, so it uses the random seed (Chapter 7, Section 7.9).

Leiden assigns cluster numbers by size: cluster 0 is the largest, cluster 1 the second largest, and so on.

---

## 9.6 Choosing the resolution

### What γ does

In the modularity formula, γ multiplies the chance term.

- **Small γ** (for example 0.1): the chance term is small. Large communities score well. Leiden finds **few, large clusters**.
- **Large γ** (for example 2): the chance term is large. Only very dense groups score well. Leiden finds **many, small clusters**.

In the worked example, with γ = 2, the two-triangle division has *Q* = −0.143, and one community with all six nodes has *Q* = −1. So a high γ penalizes large communities strongly. On a real graph, this pushes Leiden towards smaller, denser groups.

There is no "correct" resolution. Different resolutions show the data at different levels of detail, similar to the broad and detailed cell-type labels in the reference (Chapter 4, Section 4.9).

### Criteria

Your project computed clusters at three resolutions (0.3, 0.5, 1.0) and chose 0.5. Four criteria help with this choice:

1. **Biological meaning.** Do the clusters have clear marker genes (Chapter 10)? Do they match known anatomy (Chapter 2)? At 0.5, follicles formed their own cluster.
2. **Spatial coherence.** In spatial data, real tissue regions form connected areas. At resolution 1.0, several clusters were scattered like salt and pepper. This suggests that the extra clusters split mixed spots without a tissue meaning.
3. **Stability.** Do the clusters stay similar with other seeds, or with small changes in *k* or the number of PCs? Exercise 7.2 measured this with the ARI.
4. **The question.** A study of germinal centre zones needs finer clusters than a study of the main compartments.

### Over-clustering and under-clustering

- **Under-clustering** merges different regions. Two biologically different regions share one cluster, and their differences are lost.
- **Over-clustering** splits one region into several clusters. This is less harmful, because the clusters can be merged later, after checking their markers. Many analysts start with a higher resolution and merge clusters with the same markers.

---

## 9.7 Clustering spatial data

The clustering in notebook 03 used **only expression**. The spot positions played no role. Still, the clusters formed connected tissue regions. This is a strong result: spots that are close in the tissue have similar expression, because neighbouring spots share cell types.

Expression-only clustering has two limits on spatial data:

1. **Isolated spots.** A single spot can be assigned to a cluster that differs from all its neighbours. This can be noise, or a real small structure.
2. **Mixed spots.** Spots at region borders contain cells from two regions. They may form their own cluster, such as your "B/T boundary" cluster.

**Spatially aware clustering** methods use both expression and location. Some combine the expression graph with the spatial graph. Others smooth each spot's expression with its neighbours before clustering. Examples are BayesSpace, GraphST, and CellCharter. These methods give smoother regions, but they can also blur real sharp borders.

Expression-only clustering is a good first step, as in your project. Its spatial coherence is an independent check: location was not used, so a coherent map is evidence that the clusters are real.

---

## 9.8 Summary of the workflow

```mermaid
flowchart LR
    A["Log-normalized data<br/>3,991 spots × 2,000 HVGs"] -->|"sc.pp.pca"| B["PCA scores<br/>3,991 × 50"]
    B -->|"sc.pp.neighbors<br/>k = 15, 30 PCs"| C["Neighbour graph<br/>obsp['connectivities']"]
    C -->|"sc.tl.umap"| D["UMAP<br/>2D picture"]
    C -->|"sc.tl.leiden<br/>resolution 0.5"| E["8 clusters<br/>obs['leiden_0.5']"]
```

Note that UMAP and Leiden are parallel steps. Both use the graph. Neither uses the other's result.

**Clusters are not cell types.** A cluster is a group of similar spots. Its meaning comes only from the marker genes and the anatomy. In Visium data, a cluster usually describes a tissue region with a typical cell mixture. Chapter 10 explains how to find and test marker genes.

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

from spatialproj.io import load_config

cfg = load_config()
adata = sc.read_h5ad(cfg["paths"]["processed_dir"] / "03_clusters.h5ad")
```

### Exercise 9.1: PCA by hand in two dimensions

Create two related genes, and find their principal components with the steps from Section 9.2.

```python
rng = np.random.default_rng(0)
gene_a = rng.normal(0, 2, 300)
gene_b = 0.8 * gene_a + rng.normal(0, 0.5, 300)
data = np.column_stack([gene_a, gene_b])

centred = data - data.mean(axis=0)               # step 1
cov = np.cov(centred, rowvar=False)              # step 2
eigenvalues, eigenvectors = np.linalg.eigh(cov)  # step 3
order = np.argsort(eigenvalues)[::-1]            # step 4: largest first
eigenvalues, eigenvectors = eigenvalues[order], eigenvectors[:, order]

print("Covariance matrix:\n", cov.round(2))
print("Explained variance ratio:", (eigenvalues / eigenvalues.sum()).round(3))

fig, ax = plt.subplots(figsize=(5, 5))
ax.scatter(centred[:, 0], centred[:, 1], s=5, alpha=0.5)
for value, vector, colour in zip(eigenvalues, eigenvectors.T, ["red", "orange"]):
    ax.arrow(0, 0, *(vector * 2 * np.sqrt(value)), color=colour, width=0.05)
ax.set_xlabel("Gene A (centred)")
ax.set_ylabel("Gene B (centred)")
ax.set_aspect("equal")
plt.show()
```

`np.cov(..., rowvar=False)` treats each column as one variable. `np.linalg.eigh` computes eigenvalues and eigenvectors of a symmetric matrix. `np.argsort(...)[::-1]` gives the positions that sort the values from largest to smallest.

**Questions:**
1. What share of the variance does PC1 (red arrow) explain?
2. Is the covariance between gene A and gene B positive or negative? How does the plot show this?

### Exercise 9.2: What do the first PCs mean?

Find the top-loading genes of PC1 and PC2, and plot the PC scores on the tissue.

```python
loadings = pd.DataFrame(adata.varm["PCs"][:, :2], index=adata.var_names, columns=["PC1", "PC2"])
for pc in ["PC1", "PC2"]:
    ordered = loadings[pc].sort_values()
    print(f"{pc} negative:", ordered.index[:8].tolist())
    print(f"{pc} positive:", ordered.index[-8:].tolist(), "\n")

adata.obs["PC1"] = adata.obsm["X_pca"][:, 0]
adata.obs["PC2"] = adata.obsm["X_pca"][:, 1]
sq.pl.spatial_scatter(adata, color=["PC1", "PC2"], cmap="RdBu_r", ncols=2)

ratio = adata.uns["pca"]["variance_ratio"]
print(f"PC1: {ratio[0]:.1%}, PC2: {ratio[1]:.1%}, first 30 PCs: {ratio[:30].sum():.1%}")
```

The sign of a PC is arbitrary: the software can flip it. Only the contrast between the positive and negative side has meaning.

**Questions:**
1. Which gene groups (Chapters 1 and 2) load strongly on PC1? Which tissue regions are high and low on PC1?
2. Which contrast does PC2 describe?
3. What share of the variance in the 2,000 genes do the first 30 PCs capture?

### Exercise 9.3: Expression neighbours and physical neighbours

For each spot, compute how many of its expression neighbours are also close on the slide.

```python
sf = adata.uns["spatial"][list(adata.uns["spatial"])[0]]["scalefactors"]
um_per_px = 55 / sf["spot_diameter_fullres"]
xy_um = adata.obsm["spatial"] * um_per_px

D = adata.obsp["distances"].tocsr()
close_share = []
for i in range(adata.n_obs):
    neighbours = D.indices[D.indptr[i]:D.indptr[i + 1]]
    physical = np.linalg.norm(xy_um[neighbours] - xy_um[i], axis=1)
    close_share.append(np.mean(physical < 250))

adata.obs["expr_nb_close"] = close_share
print(f"Mean share of expression neighbours within 250 µm: {np.mean(close_share):.1%}")
sq.pl.spatial_scatter(adata, color="expr_nb_close", cmap="viridis")
```

250 µm covers the first two rings of spots around each spot. The code uses the CSR arrays from Chapter 6, Section 6.4. `np.linalg.norm(..., axis=1)` computes the Euclidean distance for each row.

**Questions:**
1. On average, what share of a spot's 14 expression neighbours lies within 250 µm?
2. A spot has about 18 spots within 250 µm, out of almost 4,000. If neighbours were chosen randomly, the expected share would be below 1%. What does your result show?
3. Where on the tissue is the share low? Which regions might have similar expression in distant places? (Hint: follicles are separate structures with the same composition.)

### Exercise 9.4: The effect of `min_dist`

```python
fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
for ax, md in zip(axes, [0.05, 0.5, 1.0]):
    tmp = adata.copy()
    sc.tl.umap(tmp, min_dist=md, random_state=0)
    sc.pl.umap(tmp, color="region", ax=ax, show=False, legend_loc=None, title=f"min_dist = {md}")
plt.tight_layout()
plt.show()
```

Each run computes a new UMAP on a copy, so your original UMAP stays unchanged. Each run takes a few seconds.

**Questions:**
1. How does the picture change as `min_dist` grows?
2. Do the regions that are neighbours stay neighbours in all three pictures?
3. Which features of the plot changed, and should you interpret them?

### Exercise 9.5: A resolution sweep

```python
from sklearn.metrics import adjusted_rand_score

resolutions = [0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0]
n_clusters, ari = [], []
for r in resolutions:
    sc.tl.leiden(adata, resolution=r, key_added="sweep", flavor="igraph",
                 n_iterations=2, directed=False, random_state=0)
    n_clusters.append(adata.obs["sweep"].nunique())
    ari.append(adjusted_rand_score(adata.obs["leiden_0.5"], adata.obs["sweep"]))

fig, ax1 = plt.subplots(figsize=(6, 4))
ax1.plot(resolutions, n_clusters, "o-")
ax1.set_xlabel("Resolution")
ax1.set_ylabel("Number of clusters")
ax2 = ax1.twinx()
ax2.plot(resolutions, ari, "s--", color="orange")
ax2.set_ylabel("ARI vs. resolution 0.5", color="orange")
plt.show()
```

`ax1.twinx()` creates a second y-axis on the right side of the same plot.

**Questions:**
1. How does the number of clusters change with resolution? Is the increase smooth or in steps?
2. Over which range of resolutions does the clustering stay similar to 0.5 (high ARI)? What does a wide range of high ARI suggest?

### Exercise 9.6: Modularity on a small graph

Compute the modularity of the two-triangle example from Section 9.5.

```python
import networkx as nx
from networkx.algorithms.community import modularity

G = nx.Graph([(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (2, 3)])

partitions = {
    "two triangles": [{0, 1, 2}, {3, 4, 5}],
    "all together": [{0, 1, 2, 3, 4, 5}],
    "mixed": [{0, 1, 3}, {2, 4, 5}],
}
for name, parts in partitions.items():
    print(f"{name:14s} Q = {modularity(G, parts):.3f}")

print(f"two triangles, γ = 2: Q = {modularity(G, partitions['two triangles'], resolution=2):.3f}")
nx.draw(G, with_labels=True, node_color="lightblue")
plt.show()
```

NetworkX is a Python library for graphs. Scanpy installs it as a dependency.

**Questions:**
1. Does the value for "two triangles" match the worked example in Section 9.5?
2. Why is the "mixed" partition negative?
3. Compute *Q* for "all together" with `resolution=2`. Compare it with the two triangles at γ = 2. What does this tell you about the clusters that Leiden prefers at high resolution?

---

## Self-check

1. What does it mean that each spot is a point in a 2,000-dimensional space?
2. Explain the curse of dimensionality in two sentences.
3. What is the difference between PCA scores and PCA loadings? Where does Scanpy store each?
4. Why did the project use more PCs than the elbow suggests?
5. How does Scanpy turn distances into edge weights in the neighbour graph?
6. What is the difference between `obsp["connectivities"]` and `obsp["spatial_connectivities"]`?
7. Name two things you cannot interpret in a UMAP plot.
8. What does modularity measure?
9. What problem of the Louvain algorithm does Leiden solve?
10. Name four criteria for choosing a clustering resolution.
11. The clustering did not use spot positions. Why is it meaningful that the clusters form connected tissue regions?

---

## Key terms

| Term | Definition |
|---|---|
| Vector | List of numbers; here, one spot's expression values |
| Gene expression space | Space with one dimension per gene, in which each spot is a point |
| Euclidean distance | Straight-line distance between two points |
| Curse of dimensionality | In many dimensions, accumulated noise makes all distances similar |
| Dimensionality reduction | Replacing many dimensions with fewer that keep the main structure |
| Principal component analysis (PCA) | Method that finds orthogonal directions of largest variance |
| Principal component (PC) | One of these directions |
| Orthogonal | At a right angle; carrying no overlapping information |
| Covariance / covariance matrix | Measure of how two variables vary together / table of it for all pairs |
| Eigenvector / eigenvalue | Direction that a matrix only stretches / the stretch factor (variance for PCA) |
| Singular value decomposition (SVD) | Matrix method used to compute PCA efficiently |
| Score (PCA) | A spot's coordinate on a principal component |
| Loading | A gene's weight in a principal component |
| Explained variance ratio | Share of total variance captured by one PC |
| Elbow plot | Plot of explained variance per PC, used to choose the number of PCs |
| Scaling | Setting each gene to variance 1 before PCA |
| Graph / node / edge | Set of points (nodes) connected by links (edges) |
| Weighted graph / weight | Graph with a number on each edge |
| Degree | Number of edges of a node, or the sum of their weights |
| Adjacency matrix | Table of edge weights between all pairs of nodes |
| k-nearest-neighbour (kNN) graph | Graph that connects each node to its k closest nodes |
| UMAP | Method that places points in 2D so that graph neighbours lie close together |
| Manifold | Shape that is locally flat but can be curved as a whole |
| `min_dist` | UMAP parameter that sets how tightly points can be packed |
| t-SNE | Older 2D visualization method with similar goals to UMAP |
| Clustering | Dividing points into groups of similar points |
| Community | Set of graph nodes with many internal and few external edges |
| Modularity (Q) | Measure of how much a division has more internal edges than expected by chance |
| Resolution parameter (γ) | Number that controls the size of communities in modularity |
| Leiden algorithm | Community detection method that guarantees connected communities |
| Louvain algorithm | Older community detection method; can produce poorly connected communities |
| Under-clustering / over-clustering | Merging different groups / splitting one group into several |
| Spatially aware clustering | Clustering that uses both expression and location |

---

## Further reading

- Jolliffe I. T., Cadima J. Principal component analysis: a review and recent developments. *Philosophical Transactions of the Royal Society A* 374, 20150202 (2016).
- McInnes L., Healy J., Melville J. UMAP: uniform manifold approximation and projection for dimension reduction. arXiv:1802.03426 (2018). The original UMAP paper. The UMAP documentation (umap-learn.readthedocs.io) has a readable section "How UMAP works".
- Traag V. A., Waltman L., van Eck N. J. From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports* 9, 5233 (2019).
- Chari T., Pachter L. The specious art of single-cell genomics. *PLOS Computational Biology* 19, e1011288 (2023). A critical paper on what 2D embeddings can and cannot show.

---

## Answers to the self-check

1. Each spot is described by 2,000 numbers, one per gene. These numbers are its coordinates in a space with one axis per gene.
2. In many dimensions, small noise from every gene adds up in the distance. Real differences become small in comparison, so all points appear roughly equally far apart.
3. Scores are the spots' coordinates on each PC, stored in `obsm["X_pca"]`. Loadings are the genes' weights in each PC, stored in `varm["PCs"]`.
4. A few extra PCs add little noise but keep weaker biological signals. Too few PCs can lose a small population completely.
5. Each spot's nearest neighbour gets weight 1, and more distant neighbours get smaller weights. The rate of decrease is set separately for each spot, and the graph is then made symmetric.
6. `connectivities` connects spots with similar expression (from PCA). `spatial_connectivities` connects spots that touch on the slide.
7. The distances between separate groups, and the size or spread of a group.
8. How many more edges lie inside the communities than expected by chance, given each node's degree.
9. Louvain can create communities that are poorly connected or disconnected. Leiden's refinement phase guarantees connected communities.
10. Biological meaning (clear markers and anatomy), spatial coherence, stability across seeds and parameters, and the research question.
11. Location was not an input. So the connected regions show that expression similarity alone recovers tissue structure. This is independent evidence that the clusters are real.