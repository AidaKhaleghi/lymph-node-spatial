# Chapter 6 · The Python data stack and the AnnData object

**What you will learn**

- Which Python libraries form the base of single-cell and spatial analysis, and how they depend on each other.
- How NumPy arrays and pandas tables work, and the operations you used in every notebook.
- How a sparse matrix is stored, step by step.
- How AnnData combines a matrix with tables, coordinates, graphs, and other results.
- The difference between a view and a copy, and why `.copy()` appeared in notebook 02.
- How Scanpy and Squidpy organize their functions, and where each function stores its result.

**Where this appears in the project:** every notebook. This chapter explains the data structures behind every line of code you ran.

---

## 6.1 The scientific Python stack

Python itself has no tools for large numerical data. These tools come from **libraries**. A library is a collection of code that other programs can import and use. In Python, a library is installed as a **package**.

The libraries for single-cell and spatial analysis build on each other in layers:

```mermaid
flowchart BT
    NP["NumPy<br/>arrays and fast math"] --> SP["SciPy<br/>sparse matrices, statistics"]
    NP --> PD["pandas<br/>tables with labels"]
    NP --> MPL["Matplotlib<br/>plots"]
    MPL --> SNS["seaborn<br/>statistical plots"]
    SP --> AD["AnnData<br/>annotated data matrix"]
    PD --> AD
    AD --> SC["Scanpy<br/>single-cell analysis"]
    SC --> SQ["Squidpy<br/>spatial analysis"]
    AD --> C2L["cell2location<br/>deconvolution"]
```

Read the diagram from bottom to top. Each library uses the ones below it.

AnnData, Scanpy, and Squidpy belong to **scverse**, a group of open-source projects for single-cell and spatial omics. **Omics** is a collective term for measurements of all molecules of one kind, for example genomics (DNA), transcriptomics (RNA), and proteomics (proteins). The scverse tools share the AnnData format. So data from one tool works directly in the others.

---

## 6.2 NumPy arrays

### What an array is

**NumPy** provides the **array** (type: `ndarray`, for n-dimensional array). An array is a grid of numbers. All numbers in one array have the same type.

- A **1-dimensional array** is a list of numbers, for example the total counts of all spots.
- A **2-dimensional array** is a table of numbers with rows and columns, for example the spot coordinates in `adata.obsm["spatial"]`.

Every array has three basic properties:

| Property | Meaning | Example for `adata.obsm["spatial"]` |
|---|---|---|
| `shape` | Size along each dimension | `(4035, 2)`: 4,035 rows (spots), 2 columns (x, y) |
| `ndim` | Number of dimensions | `2` |
| `dtype` | Data type of the numbers | for example `int64` or `float64` |

The **data type** sets how each number is stored. Common types:

- `int64`: whole numbers, 8 bytes each.
- `float32`: decimal numbers, 4 bytes each, about 7 digits of precision.
- `float64`: decimal numbers, 8 bytes each, about 16 digits of precision.
- `bool`: True or False.

A **byte** is the basic unit of computer memory. One megabyte (MB) is one million bytes. So the data type decides how much memory an array needs.

### Indexing

**Indexing** selects part of an array. Python counts from 0.

```python
xy = adata.obsm["spatial"]
xy[0]        # first row: x and y of the first spot
xy[:5]       # first 5 rows
xy[:, 0]     # all rows, column 0: all x coordinates
xy[10, 1]    # row 10, column 1: y of spot 10
```

`:` means "all". `:5` means "from the start up to, but not including, 5".

### Axes

Many NumPy functions take an `axis` argument. It names the dimension along which the function works:

- `axis=0` works **down the rows**. It gives one result per column.
- `axis=1` works **across the columns**. It gives one result per row.

For a count matrix with spots as rows and genes as columns:

- `X.sum(axis=0)`: total count of each **gene** over all spots.
- `X.sum(axis=1)`: total count of each **spot** over all genes. This is the library size (Chapter 3, Section 3.9).

You used `axis=1` in notebook 05 to count each spot's neighbours.

### Boolean masks

A **boolean mask** is an array of True and False values. It selects the elements where the value is True.

```python
x = xy[:, 0]
left_half = x < np.median(x)     # boolean array, one value per spot
xy[left_half]                     # only spots in the left half
left_half.sum()                   # number of True values
```

The last line works because Python treats True as 1 and False as 0.

You used boolean masks many times. For example, `adata.var["highly_variable"]` in notebook 05 is a boolean mask over genes.

### Vectorization

**Vectorization** means applying an operation to a whole array at once, instead of writing a loop over the elements:

```python
# Vectorized: one line, fast
log_counts = np.log1p(total_counts)

# Loop: same result, much slower
log_counts = np.array([np.log1p(v) for v in total_counts])
```

NumPy runs vectorized operations in compiled C code. A Python loop runs each step in the Python interpreter. For large arrays, vectorized code is often 10–100 times faster.

### Broadcasting

**Broadcasting** is NumPy's rule for operations on arrays of different shapes. A smaller array is repeated along the missing dimension.

```python
xy_hires = adata.obsm["spatial"] * 0.17   # each of the 8,070 numbers × 0.17
```

The single number `0.17` is applied to every element. You did this in Chapter 5, Exercise 5.4, with the scale factor.

---

## 6.3 pandas tables

### Series and DataFrame

**pandas** adds labels to arrays. It has two main types:

- A **Series** is a 1-dimensional array with a label for each element. The labels form the **index**.
- A **DataFrame** is a table. Each column is a Series. All columns share one index.

`adata.obs` and `adata.var` are DataFrames:

- The index of `adata.obs` is the spot barcodes. Its columns are spot properties, such as `total_counts` and `region`.
- The index of `adata.var` is the gene symbols. Its columns are gene properties, such as `gene_ids` and `highly_variable`.

### Selecting data

pandas has two ways to select rows:

| Method | Selects by | Example |
|---|---|---|
| `.loc[...]` | **Label** | `adata.var.loc["MS4A1", "gene_ids"]` |
| `.iloc[...]` | **Position** (0, 1, 2, …) | `adata.obs.iloc[0]` |

Boolean masks work too:

```python
gc_spots = adata.obs[adata.obs["region"] == "Germinal centres"]
```

### Grouping

`groupby` splits a table into groups, applies a function to each group, and combines the results. In notebook 04b, you computed the mean cell-type abundance per region:

```python
by_region = adata.obs.groupby("region", observed=True)[cell_types].mean()
```

`observed=True` tells pandas to use only categories that actually appear. Without it, pandas includes empty categories, and newer versions warn about the default.

### Categorical data

A **categorical** column stores values from a fixed set of categories, for example the 8 region names. Internally, pandas stores each value as a small integer code plus one list of category names. This saves memory and keeps a defined order.

```python
adata.obs["region"].cat.categories   # the 8 names
adata.obs["region"].cat.codes        # an integer code per spot
```

Scanpy and Squidpy expect cluster labels to be categorical. This is why notebook 03 used `.astype("category")`.

### Joining tables by index

pandas matches rows by their **index labels**, not by their position. In notebook 04b:

```python
abund = abund.reindex(adata.obs_names)
adata.obs = adata.obs.join(abund)
```

`reindex` reorders the abundance table to the same spot order as `adata`. `join` adds its columns to `adata.obs`, matching rows by barcode. If a barcode is missing, the value becomes `NaN` (not a number). The `assert` in notebook 04b checked that no value was missing.

### Copy-on-write

Since pandas 3.0, every selection from a DataFrame behaves as a new, independent object. This is called **copy-on-write**. One consequence: **chained assignment** does not change the original table.

```python
# Does NOT change df (chained assignment: two selection steps)
df[df["x"] > 0]["y"] = 1

# Changes df (one .loc call)
df.loc[df["x"] > 0, "y"] = 1
```

To change a subset of a table, always use one `.loc[...]` call.

---

## 6.4 Sparse matrices

Chapter 3 (Section 3.10) showed that most entries of a count matrix are zero. A **sparse matrix** stores only the non-zero entries.

### The CSR format, step by step

Scanpy uses the **CSR format** (compressed sparse row) from the SciPy library. CSR stores a matrix in three arrays. Take this small matrix with 3 spots and 4 genes:

```
            gene0  gene1  gene2  gene3
spot0   [     0,     3,     0,     0 ]
spot1   [     1,     0,     0,     2 ]
spot2   [     0,     0,     0,     0 ]
```

The three CSR arrays are:

| Array | Content | Value |
|---|---|---|
| `data` | The non-zero values, row by row | `[3, 1, 2]` |
| `indices` | The column of each value in `data` | `[1, 0, 3]` |
| `indptr` | For each row, where its values start in `data`; plus the total at the end | `[0, 1, 3, 3]` |

To read row *i*, take the elements of `data` from position `indptr[i]` up to `indptr[i+1]`:

- Row 0: positions 0 to 1 → value 3 in column 1.
- Row 1: positions 1 to 3 → value 1 in column 0, value 2 in column 3.
- Row 2: positions 3 to 3 → no values. The row is all zeros.

`indptr` stands for "index pointer". It has one more element than the matrix has rows.

### Why CSR is fast for some operations and slow for others

- **Fast:** reading one row (one spot), and summing each row. The values of one row lie next to each other in `data`.
- **Slow:** reading one column (one gene). Its values are spread over all rows.

The **CSC format** (compressed sparse column) does the opposite: it stores values column by column. Some functions convert between the two formats internally.

### Converting to a dense array

`.toarray()` converts a sparse matrix into a normal NumPy array, with all zeros stored. This is safe for a small part of the matrix, for example one gene:

```python
x = adata[:, "CD3E"].X.toarray().ravel()   # one column: 4,035 values
```

But it is not safe for the whole matrix. In Chapter 3, Exercise 3.4, you computed that the dense form would need many times more memory. For larger datasets, `.toarray()` on the full matrix can use all the memory of a computer.

`.ravel()` turns a 2-dimensional array with one column into a 1-dimensional array.

---

## 6.5 The AnnData object

### The idea

An **AnnData** object (annotated data) stores a data matrix together with all its annotations. "Annotation" here means any extra information about the rows or columns.

The key rule of AnnData is **alignment**. Every slot is linked to the rows (observations), the columns (variables), or both. When you select a subset of rows, all row-linked slots are subset in the same way. So the data can never get out of order.

### The slots

```
                     var  (DataFrame: one row per gene)
                     varm (arrays: one row per gene)
                   ┌──────────────────────────┐
obs                │                          │  obsm  (arrays: one row per spot)
(DataFrame:        │   X  (spots × genes)     │  obsp  (spots × spots graphs)
 one row per spot) │   layers (same shape)    │
                   │                          │
                   └──────────────────────────┘
                     uns (anything else: dictionary)
```

| Slot | Shape and type | Content | Examples from the project |
|---|---|---|---|
| `X` | spots × genes; array or sparse matrix | The main data matrix | Raw counts (notebooks 01–02), then normalized values |
| `layers` | Dictionary of matrices with the same shape as `X` | Other versions of the main matrix | `layers["counts"]` (raw counts, notebook 02) |
| `obs` | DataFrame, one row per spot | Spot annotations | `total_counts`, `leiden_0.5`, `region`, cell-type abundances |
| `var` | DataFrame, one row per gene | Gene annotations | `gene_ids`, `mt`, `highly_variable` |
| `obsm` | Dictionary of arrays with one row per spot | Multi-column spot data | `spatial`, `X_pca`, `X_umap`, `c2l_q05` |
| `varm` | Dictionary of arrays with one row per gene | Multi-column gene data | `PCs` (PCA loadings) |
| `obsp` | Dictionary of spots × spots matrices | Graphs between spots | `connectivities`, `distances` (expression graph); `spatial_connectivities`, `spatial_distances` (spatial graph) |
| `uns` | Dictionary | Unstructured data: anything that fits no other slot | `spatial` (images, scale factors), `rank_genes_groups`, `moranI`, colours |

A **dictionary** is a Python object that maps names (keys) to values, for example `{"counts": matrix}`.

The letter **m** in `obsm` and `varm` stands for **multi-dimensional**. The letter **p** in `obsp` stands for **pairwise**: each entry describes a pair of spots.

### Names

- `adata.obs_names` is the index of `obs`: the spot barcodes.
- `adata.var_names` is the index of `var`: the gene symbols.
- `adata.n_obs` and `adata.n_vars` are the numbers of spots and genes.

Names must be unique. This is why notebook 01 used `adata.var_names_make_unique()` (Chapter 1, Section 1.8).

### Selecting a subset

AnnData uses the same indexing style as NumPy, with `[rows, columns]`:

```python
adata[:100]                            # first 100 spots, all genes
adata[:, "MS4A1"]                      # all spots, one gene
adata[adata.obs["region"] == "Germinal centres", :]   # spots by a mask
adata[:, adata.var["highly_variable"]] # genes by a mask
```

Rows and columns can be selected by position, by name, or by a boolean mask.

---

## 6.6 Views and copies

### The difference

When you select a subset, AnnData does not copy the data. It returns a **view**. A view is an object that points to the original data and records which rows and columns were selected. Views save memory and time.

```python
sub = adata[adata.obs["region"] == "Germinal centres"]
sub.is_view   # True
```

A **copy** is an independent object with its own data. Changes to a copy do not affect the original.

```python
sub = adata[adata.obs["region"] == "Germinal centres"].copy()
sub.is_view   # False
```

### Why this matters

If you change a view, for example by adding a column to `sub.obs`, AnnData must first turn the view into a real object. It does this automatically and shows an `ImplicitModificationWarning`. The warning means: "you changed a view, so I made a copy".

This is why notebook 02 wrote:

```python
adata = adata[mask].copy()
```

The explicit `.copy()` turns the filtered data into a normal, independent object. This avoids the warning and makes the code's intent clear.

**Rule:** when you keep a subset for further work, add `.copy()`.

---

## 6.7 Layers and raw

### Layers

Many analysis steps change `X`. For example, normalization in notebook 02 replaced the raw counts with normalized values. But cell2location needed the raw counts (Chapter 3, Section 3.10). So notebook 02 saved them first:

```python
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=10000)
sc.pp.log1p(adata)
```

After these lines, `adata.X` holds normalized values, and `adata.layers["counts"]` holds the raw counts. Many functions take a `layer` argument to choose which matrix to use. In notebook 04, `setup_anndata(..., layer="counts")` pointed cell2location to the raw counts.

### Raw

AnnData has one more slot, `.raw`. It stores a frozen copy of `X` and `var`, usually from before gene filtering. Older tutorials use it to keep all genes while `X` contains only some. This project did not use `.raw`. Layers are the clearer modern choice, because the purpose of each layer is in its name.

---

## 6.8 Files: h5ad and HDF5

### The h5ad format

AnnData objects are saved as **h5ad** files. You used `adata.write_h5ad(path)` at the end of most notebooks and `sc.read_h5ad(path)` at the start.

An h5ad file is an **HDF5** file with a fixed internal structure. HDF5 is a file format for large numerical data (Chapter 3, Section 3.9). It stores data in **groups** and **datasets**, similar to folders and files:

```
05_svg.h5ad
├── X/                  sparse matrix: data, indices, indptr
├── layers/
│   └── counts/
├── obs/                one dataset per column
├── var/
├── obsm/
│   ├── spatial
│   ├── X_pca
│   └── ...
├── obsp/
└── uns/
```

Exercise 6.5 shows the real structure of one of your files.

### Reading large files partly

For very large files, AnnData can open a file in **backed mode**: `sc.read_h5ad(path, backed="r")`. The tables `obs` and `var` are loaded into memory, but `X` stays on disk and is read only when needed. `"r"` means read-only.

### Other formats

**Zarr** is a format similar to HDF5. It stores each dataset as separate files in a folder, which works better on cloud storage. AnnData can write it with `adata.write_zarr(path)`.

**SpatialData** is a newer scverse format for spatial data. It can store several images, cell shapes, and transcript positions together with AnnData tables. It is useful for imaging-based platforms (Chapter 5, Section 5.9). For Visium, AnnData alone is enough, as in this project.

---

## 6.9 How Scanpy and Squidpy are organized

### Modules

Scanpy and Squidpy group their functions into **modules** by purpose. A module is a part of a package, accessed with a dot, for example `sc.pp`.

| Module | Purpose | Functions used in the project |
|---|---|---|
| `sc.pp` | **Preprocessing**: change the data | `calculate_qc_metrics`, `filter_genes`, `normalize_total`, `log1p`, `highly_variable_genes`, `pca`, `neighbors` |
| `sc.tl` | **Tools**: compute results | `umap`, `leiden`, `rank_genes_groups` |
| `sc.pl` | **Plotting** | `umap`, `dotplot`, `violin`, `scatter`, `pca_variance_ratio` |
| `sc.get` | **Get** results as tables | `rank_genes_groups_df` |
| `sq.gr` | **Graph**: spatial graphs and statistics | `spatial_neighbors_grid`, `spatial_autocorr`, `nhood_enrichment`, `interaction_matrix` |
| `sq.pl` | **Plotting** | `spatial_scatter`, `nhood_enrichment` |
| `sq.datasets` | Example **datasets** | `visium` |

### In-place modification

Most `pp`, `tl`, and `gr` functions do not return a new object. They change `adata` directly and write their result into one of its slots. This is called **in-place modification**.

So a line like `sc.tl.leiden(adata, ...)` returns nothing, but afterwards `adata.obs` has a new column. To know where a result went, use this table:

| Function | Writes its result to |
|---|---|
| `sc.pp.calculate_qc_metrics` | `obs` (spot metrics), `var` (gene metrics) |
| `sc.pp.normalize_total`, `sc.pp.log1p` | `X` (replaced) |
| `sc.pp.highly_variable_genes` | `var["highly_variable"]` and other `var` columns |
| `sc.pp.pca` | `obsm["X_pca"]`, `varm["PCs"]`, `uns["pca"]` |
| `sc.pp.neighbors` | `obsp["connectivities"]`, `obsp["distances"]`, `uns["neighbors"]` |
| `sc.tl.umap` | `obsm["X_umap"]` |
| `sc.tl.leiden(..., key_added="leiden_0.5")` | `obs["leiden_0.5"]` |
| `sc.tl.rank_genes_groups` | `uns["rank_genes_groups"]` |
| `sq.gr.spatial_neighbors_grid` | `obsp["spatial_connectivities"]`, `obsp["spatial_distances"]` |
| `sq.gr.spatial_autocorr` | `uns["moranI"]` |
| `sq.gr.nhood_enrichment(..., cluster_key="region")` | `uns["region_nhood_enrichment"]` |
| `sq.gr.interaction_matrix(..., cluster_key="region")` | `uns["region_interactions"]` |

Arguments like `key_added` let you choose the name of the new entry. This is how notebook 03 kept three Leiden results with different resolutions side by side.

In-place modification has one risk: running a cell twice can change the data twice. For example, running `sc.pp.log1p(adata)` twice takes the logarithm of already-logged values. This is one reason to run notebooks from top to bottom with **Restart Kernel and Run All**.

---

## Hands-on

Use your scratch notebook.

### Setup

```python
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData
from scipy import sparse

from spatialproj.io import load_config

cfg = load_config()
PROCESSED = cfg["paths"]["processed_dir"]
adata = sc.read_h5ad(PROCESSED / "05_svg.h5ad")
```

`h5py` is the Python library for HDF5 files. AnnData installs it as a dependency.

### Exercise 6.1: NumPy arrays

```python
xy = adata.obsm["spatial"]
print(type(xy).__name__, xy.shape, xy.ndim, xy.dtype)

x = xy[:, 0]
left_half = x < np.median(x)
print(f"Spots in the left half: {left_half.sum():,}")

print("Mean x, y over all spots:", xy.mean(axis=0))
print("Mean of x and y for the first 3 spots:", xy[:3].mean(axis=1))
```

**Questions:**
1. What does `xy.mean(axis=0)` return, and how many values does it have?
2. What does `xy[:3].mean(axis=1)` return? Does it have any useful meaning for coordinates?

### Exercise 6.2: pandas tables

```python
obs = adata.obs
print(obs["region"].dtype)
print(obs["region"].cat.categories.tolist())

summary = obs.groupby("region", observed=True).agg(
    n_spots=("total_counts", "size"),
    median_counts=("total_counts", "median"),
    median_genes=("n_genes_by_counts", "median"),
)
summary.sort_values("n_spots", ascending=False)
```

`agg` computes several summaries at once. Each argument has the form `new_name=(column, function)`.

**Questions:**
1. Which region has the most spots?
2. Which region has the lowest median counts? Does this fit what you saw in Chapter 2 and in the H&E image? (Hint: fibre-rich tissue has fewer cells.)

### Exercise 6.3: Inside a sparse matrix

First, build the small matrix from Section 6.4:

```python
dense = np.array([[0, 3, 0, 0],
                  [1, 0, 0, 2],
                  [0, 0, 0, 0]])
m = sparse.csr_matrix(dense)
print("data:   ", m.data)
print("indices:", m.indices)
print("indptr: ", m.indptr)
```

**Question:** Do the three arrays match the table in Section 6.4?

Now read one spot of your real raw counts with the same logic:

```python
counts = adata.layers["counts"]
i = 0
start, end = counts.indptr[i], counts.indptr[i + 1]
genes = adata.var_names[counts.indices[start:end]]
values = counts.data[start:end]

top = pd.Series(values, index=genes).sort_values(ascending=False)
print(f"Spot {adata.obs_names[i]}: {end - start:,} non-zero genes")
print(top.head(10))
```

**Questions:**
1. How many genes are non-zero in this spot? Does it match `adata.obs["n_genes_by_counts"].iloc[0]`? (Note: QC metrics were computed before gene filtering, so the numbers can differ slightly.)
2. Which genes have the highest counts in this spot? Which region does this spot belong to? Check with `adata.obs["region"].iloc[0]`.

### Exercise 6.4: Build an AnnData object

Build a small AnnData object from scratch, to see how the slots connect.

```python
X = sparse.csr_matrix(np.array([[0, 3, 0, 0],
                                [1, 0, 0, 2],
                                [5, 0, 1, 0]], dtype=np.float32))
obs = pd.DataFrame({"region": pd.Categorical(["A", "B", "A"])},
                   index=["spot0", "spot1", "spot2"])
var = pd.DataFrame({"gene_ids": ["ENSG01", "ENSG02", "ENSG03", "ENSG04"]},
                   index=["GeneA", "GeneB", "GeneC", "GeneD"])

toy = AnnData(X=X, obs=obs, var=var)
toy.obsm["spatial"] = np.array([[0, 0], [100, 0], [50, 87]])
toy.layers["counts"] = toy.X.copy()
toy
```

Now test alignment and views:

```python
sub = toy[toy.obs["region"] == "A"]
print(sub.is_view)
print(sub.obs_names.tolist())
print(sub.obsm["spatial"])

sub.obs["new"] = 1      # changes a view: watch for the warning
print(sub.is_view)
```

**Questions:**
1. After the selection, does `sub.obsm["spatial"]` contain only the coordinates of spot0 and spot2?
2. What warning appears after `sub.obs["new"] = 1`? What is `sub.is_view` after that line?
3. Try `toy.obsm["bad"] = np.zeros((2, 2))`. Why does AnnData refuse it?

### Exercise 6.5: The structure of an h5ad file

```python
def show(name, obj):
    depth = name.count("/")
    if depth <= 1:
        kind = "group" if isinstance(obj, h5py.Group) else f"dataset {obj.shape}"
        print("  " * depth + name.split("/")[-1], "—", kind)

with h5py.File(PROCESSED / "05_svg.h5ad", "r") as f:
    f.visititems(show)
```

`visititems` calls the function `show` for every group and dataset in the file. The function prints only the first two levels, to keep the output short.

**Questions:**
1. Find `X`. Which three datasets does it contain? Where have you seen these names before?
2. Find `obsp`. Which graphs are stored in this file?

### Exercise 6.6: Where did each result go?

List all slots of your final object and match each entry to the notebook that created it.

```python
print("layers:", list(adata.layers.keys()))
print("obsm:  ", list(adata.obsm.keys()))
print("varm:  ", list(adata.varm.keys()))
print("obsp:  ", list(adata.obsp.keys()))
print("uns:   ", list(adata.uns.keys()))
print("obs columns:", len(adata.obs.columns))
```

**Question:** For each entry in `obsm`, `obsp`, and `uns`, write down the function and the notebook that created it. Use the table in Section 6.9.

---

## Self-check

1. What is the difference between `X.sum(axis=0)` and `X.sum(axis=1)` for a spots × genes matrix?
2. Why is vectorized NumPy code faster than a Python loop?
3. What is the difference between `.loc` and `.iloc`?
4. Why should cluster labels be stored as a categorical column?
5. In a CSR matrix, how do you find the non-zero values of row 5?
6. Why is it dangerous to call `.toarray()` on the full count matrix?
7. Which AnnData slot stores the spatial neighbour graph? Why that slot?
8. What is a view, and when should you call `.copy()`?
9. Why did notebook 02 save the raw counts in a layer before normalization?
10. Why can running a Scanpy cell twice give a wrong result?

---

## Key terms

| Term | Definition |
|---|---|
| Library / package | Collection of reusable code / its installable form |
| scverse | Group of open-source Python projects for single-cell and spatial omics |
| Omics | Measurements of all molecules of one kind (genomics, transcriptomics, proteomics) |
| Array (`ndarray`) | NumPy grid of numbers of one data type |
| Shape | Size of an array along each dimension |
| Data type (`dtype`) | How each number is stored, for example `int64`, `float32`, `bool` |
| Byte | Basic unit of computer memory |
| Indexing | Selecting part of an array or table |
| Axis | Dimension along which a function works (`axis=0` down rows, `axis=1` across columns) |
| Boolean mask | Array of True/False values that selects elements |
| Vectorization | Applying an operation to a whole array at once |
| Broadcasting | NumPy rule that repeats a smaller array to match a larger one |
| Series / DataFrame | pandas 1-dimensional labelled array / labelled table |
| Index (pandas) | Row labels of a Series or DataFrame |
| `.loc` / `.iloc` | Select by label / by position |
| `groupby` | Split a table into groups, compute per group, combine |
| Categorical | Column with values from a fixed set of categories |
| `NaN` | Not a number: marks a missing value |
| Copy-on-write | pandas 3 behaviour: every selection acts as an independent object |
| Chained assignment | Assigning through two selection steps; does not change the original |
| CSR / CSC format | Sparse matrix stored row by row / column by column |
| `data`, `indices`, `indptr` | The three arrays of a CSR matrix |
| AnnData | Data matrix with aligned annotations for rows and columns |
| Alignment | AnnData rule: slots linked to rows or columns are always subset together |
| `obs` / `var` | AnnData tables for observations (spots) / variables (genes) |
| `obsm` / `varm` | Multi-dimensional arrays per spot / per gene |
| `obsp` | Pairwise spots × spots matrices, such as graphs |
| `uns` | Unstructured data in a dictionary |
| Layer | Alternative matrix with the same shape as `X` |
| Dictionary | Python object that maps keys to values |
| View | Subset that points to the original data without copying it |
| Copy | Independent object with its own data |
| h5ad | File format for AnnData, based on HDF5 |
| Backed mode | Reading an h5ad file with `X` left on disk |
| Zarr | Folder-based storage format, suited to cloud storage |
| SpatialData | scverse format for images, shapes, and tables of spatial data |
| Module | Part of a package, for example `sc.pp` |
| In-place modification | A function changes its input object instead of returning a new one |

---

## Further reading

- VanderPlas J. *Python Data Science Handbook.* Chapters 2 (NumPy) and 3 (pandas). Free online.
- The AnnData documentation, especially the "Getting started" tutorial (anndata.readthedocs.io).
- Virshup I. et al. The scverse project provides a computational ecosystem for single-cell omics data analysis. *Nature Biotechnology* 41, 604–606 (2023).
- The Scanpy documentation, "API" page: lists every function by module.

---

## Answers to the self-check

1. `axis=0` sums down the rows and gives one total per gene. `axis=1` sums across the columns and gives one total per spot.
2. NumPy runs vectorized operations in compiled C code. A Python loop runs every step in the slower Python interpreter.
3. `.loc` selects by label, for example a barcode or gene symbol. `.iloc` selects by position, starting at 0.
4. Categorical columns store each value once as a category and use small integer codes, which saves memory. They also keep a defined order. Scanpy and Squidpy expect cluster labels in this form.
5. Take the elements of `data` (values) and `indices` (columns) from position `indptr[5]` up to `indptr[6]`.
6. A dense matrix stores every zero. For large datasets, this can need more memory than the computer has.
7. `obsp`, because the graph has one entry for every pair of spots: its shape is spots × spots.
8. A view is a subset that points to the original data without copying it. Call `.copy()` when you keep a subset for further work or want to change it.
9. Normalization replaces `X`. cell2location needs raw counts, so they had to be saved before `X` changed.
10. Most Scanpy functions change `adata` in place. Running a cell again applies the change a second time, for example taking the logarithm of already-logged values.
