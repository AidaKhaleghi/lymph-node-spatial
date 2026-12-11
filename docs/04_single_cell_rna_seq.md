# Chapter 4 · Single-cell RNA sequencing

**What you will learn**

- Why measuring single cells gives information that bulk RNA-seq hides.
- How a tissue becomes a suspension of single cells, and what is lost on the way.
- How droplets and barcodes separate thousands of cells in one experiment.
- What empty droplets, ambient RNA, and doublets are.
- What batch effects are, and why they matter when datasets are combined.
- How cell types are annotated, and how a reference atlas is built.
- Why single-cell data and spatial data complement each other.

**Where this appears in the project:** the cell2location reference in notebook 04. Its 34 cell types, its `Sample` batch key, and its `Method` covariate all come from single-cell experiments.

---

## 4.1 Why single cells

Chapter 3 described three forms of RNA-seq (Section 3.6). Bulk RNA-seq measures a mix of millions of cells. The result is an average.

An average can hide what each cell does. Here is a numerical example. A tissue sample contains two cell types:

| | Share of cells | Expression of gene X |
|---|---|---|
| Cell type A | 90% | 0 |
| Cell type B | 10% | 100 |
| **Bulk average** | | **10** |

The bulk value of 10 fits two very different situations:

1. All cells express gene X at a low level of 10.
2. 10% of cells express it at 100, and the rest do not express it at all.

Bulk RNA-seq cannot tell these situations apart. **Single-cell RNA sequencing (scRNA-seq)** measures each cell separately, so it can.

With scRNA-seq, we can:

- find which cell types a tissue contains, including rare ones;
- see which genes each cell type expresses;
- compare the same cell type between conditions, for example healthy and diseased tissue.

The first scRNA-seq experiment was published in 2009. Since about 2015, droplet methods have made it possible to measure thousands to millions of cells per study.

---

## 4.2 From tissue to single cells

### Dissociation

Cells in a tissue are attached to each other and to fibres around them. Before single-cell sequencing, the tissue must be separated into single cells. This step is called **dissociation**.

Dissociation usually combines two treatments:

1. **Mechanical treatment:** cutting the tissue into small pieces.
2. **Enzymatic treatment:** enzymes that break down the proteins that hold cells together.

The result is a **cell suspension**: single cells floating in a liquid.

### What dissociation costs

Dissociation has three side effects. Each one matters for this project.

1. **The location of each cell is lost.** After dissociation, we no longer know where in the tissue a cell was. This is the main gap that spatial transcriptomics fills (Chapter 5).
2. **Some cell types are lost more than others.** Fragile cells or cells tightly bound in fibres survive dissociation less often. In lymph nodes, immune cells come out easily, but stromal cells such as fibroblasts and FRCs are often under-represented. This explains a result from Chapter 2, Exercise 2.4: the reference used in notebook 04 has no fibroblast types.
3. **Cells react to the stress.** During dissociation, cells activate **stress-response genes**, for example `FOS`, `JUN`, and `HSPA1A`. These genes then appear in the data, even though they were not active in the tissue.

### Single-nucleus RNA-seq

For tissues that are hard to dissociate, such as brain or frozen tissue, scientists isolate only the cell **nuclei**. This is **single-nucleus RNA-seq (snRNA-seq)**. It loses the RNA in the cytoplasm, but it works on frozen samples. Nuclear RNA contains more unspliced RNA, so more reads fall in introns.

---

## 4.3 Droplet-based single-cell RNA-seq

The most widely used method is the **10x Genomics Chromium** system. It separates cells into tiny droplets. The chemical reactions for each cell take place inside its own droplet.

### Gel beads

A **gel bead** is a small sphere of soft gel, about 50 µm wide. Millions of DNA oligonucleotides are attached to each bead. An **oligonucleotide** (short: **oligo**) is a short synthetic DNA strand. Each oligo on a bead has four parts:

```
[ adapter ] [ cell barcode ] [ UMI ] [ oligo-dT ]
```

- The **adapter** is used later for sequencing (Chapter 3, Section 3.4).
- The **cell barcode** (16 bases) is the **same for all oligos on one bead**, but different between beads.
- The **UMI** (12 bases) is **different for each oligo**.
- The **oligo-dT** sequence binds the poly(A) tail of mRNA.

### Droplet formation

A **microfluidic chip** brings three liquids together. A microfluidic chip is a small plastic device with very thin channels, less than a millimetre wide. The three liquids are:

1. the cell suspension,
2. the gel beads,
3. oil.

Where the channels meet, the oil cuts the water stream into tiny droplets. Most droplets that contain a bead contain exactly one bead. 10x calls such a droplet a **GEM** (gel bead-in-emulsion). An **emulsion** is a mix of two liquids that do not combine, here water droplets in oil.

Inside each GEM:

1. The cell breaks open. This is called **cell lysis**. Its mRNA is released.
2. The mRNA binds to the oligo-dT ends of the oligos on the bead.
3. Reverse transcription creates cDNA. Each cDNA now carries the bead's cell barcode and one UMI.

After this step, the droplets are broken, and all cDNA is pooled. The cell barcode keeps the information about which cell each molecule came from. Library preparation and sequencing then follow as in Chapter 3.

One 10x run typically captures between 1,000 and 10,000 cells per sample.

### Other single-cell methods

**Plate-based methods**, such as Smart-seq2, put each cell into its own well of a plastic plate. They read the full length of each RNA and detect more genes per cell. But they process far fewer cells, usually hundreds. Droplet methods dominate large studies and reference atlases.

---

## 4.4 Empty droplets and ambient RNA

### Cell loading follows a Poisson distribution

Cells enter droplets randomly. The number of cells per droplet then follows a **Poisson distribution** (Chapter 3, Section 3.10). The distribution has one parameter, **λ** (lambda): the average number of cells per droplet.

To avoid two cells in one droplet, the cell suspension is diluted so that λ is low, for example 0.1. With λ = 0.1:

| Cells in a droplet | Share of droplets |
|---|---|
| 0 | 90.5% |
| 1 | 9.0% |
| 2 or more | 0.5% |

So **most droplets are empty**. Exercise 4.1 computes these numbers.

### Ambient RNA

The cell suspension also contains free RNA from cells that broke during dissociation. This **ambient RNA** enters every droplet, including empty ones. So an empty droplet still produces a few UMIs.

Ambient RNA has two effects:

1. Empty droplets are not completely empty in the data.
2. Every real cell receives some RNA from other cells. For example, a T cell can show a few UMIs of `IGKC`, because broken plasma cells released a lot of antibody RNA into the suspension.

### Cell calling

**Cell calling** is the step that decides which barcodes belong to real cells and which to empty droplets. Cell Ranger, the single-cell version of Space Ranger, does this. It uses the fact that real cells have many more UMIs than empty droplets.

A common plot for this is the **knee plot**. It ranks all barcodes by their UMI count, from highest to lowest, on log scales. The curve drops sharply where real cells end and empty droplets begin.

Visium does not need cell calling. Its spots have fixed positions, and Space Ranger simply selects the spots that lie under the tissue (Chapter 3, Section 3.9).

---

## 4.5 Doublets

A **doublet** is a droplet that contained two cells. Both cells share one barcode, so the data shows them as one "cell" with the RNA of both.

Doublets are a problem because they can look like a new cell type. For example, a B cell and a T cell in one droplet give a "cell" that expresses both `MS4A1` and `CD3E`. An analyst might report it as a new type that does not exist.

The doublet rate rises with the number of loaded cells. In 10x experiments, it is roughly 0.5–1% for every 1,000 recovered cells. So 10,000 cells give about 5–10% doublets.

**Doublet detection** methods, such as Scrublet, create artificial doublets by adding the profiles of random pairs of real cells. They then score each real cell by its similarity to these artificial doublets. A high score suggests a doublet.

The reference in notebook 04 contains the columns `doublet_score` and `predicted_doublet`. The authors computed these scores and removed doublets before building the reference.

---

## 4.6 3′ and 5′ chemistry, and immune receptors

10x offers two main kits:

- **3′ chemistry** reads near the poly(A) end of each RNA (Chapter 3, Section 3.2).
- **5′ chemistry** reads near the start of each RNA, called the **5′ end**.

The 5′ kit has an important use in immunology. The variable regions of antibodies and T-cell receptors (Chapter 2, Sections 2.4 and 2.5) lie near the 5′ end of their mRNA. So with 5′ chemistry, scientists can also sequence each cell's full BCR or TCR. This is called **immune repertoire sequencing**, or **V(D)J sequencing**. V, D, and J are the gene segments that combine to form the variable region.

With BCR sequencing, one can see:

- which cells belong to the same **clone** (Chapter 2, Section 2.2);
- which antibody **isotype** each B cell uses;
- how many mutations each antibody gene carries. This measures **somatic hypermutation** (Chapter 2, Section 2.10).

The reference in notebook 04 contains such data. Its columns `BCELL_CLONE`, `ISOTYPE`, and `IGH_MU_FREQ` come from BCR sequencing. You explore them in Exercise 4.3.

The 3′ and 5′ kits measure the same genes, but with systematic differences in the counts. This is why the reference model used `Method` (3′ or 5′) as a covariate in notebook 04 (Section 4.8).

---

## 4.7 Properties of single-cell data

Single-cell data has the same three properties as any count data (Chapter 3, Section 3.10): sparsity, library size differences, and overdispersion. But it is more extreme.

A typical cell in a droplet experiment has a few thousand UMIs. A Visium spot in your data had a median of about 20,000 UMIs, because a spot covers several cells.

With fewer UMIs per cell, many more genes are missed. A gene with a few mRNA copies in a cell often gets 0 UMIs. In single-cell data, these missed detections are often called **dropouts**. Typically, more than 90% of the entries in a single-cell count matrix are zero.

This has a practical consequence: a single marker gene is not reliable for one cell. Robust methods combine information from many genes and many cells. cell2location does this with its cell-type signatures (Chapter 11).

---

## 4.8 Batch effects

### Definition

A **batch** is a group of samples processed together, for example on the same day, with the same kit, by the same person.

A **batch effect** is a systematic difference in the data caused by technical conditions, not by biology. Sources include:

- different kits or chemistry (3′ or 5′);
- different sequencing runs;
- different laboratories or protocols;
- different dissociation times.

### Why batch effects matter

Batch effects can look like biology. Suppose all samples from healthy donors were processed in March, and all samples from patients in June. Any difference between the groups could then come from the disease or from the processing month. The two causes cannot be separated. This situation is called **confounding**.

The donor is also a source of variation. Different people differ genetically and in their health status. This variation is real biology, but it is not usually the question of a study. So analyses often treat each donor or sample as a batch.

### Correcting batch effects

**Batch correction** methods remove technical differences while keeping biological ones. Examples are **Harmony** and **scVI**. The idea is to find variation that separates batches but does not separate cell types, and to remove it.

In notebook 04, the reference model handled batch effects directly:

```python
RegressionModel.setup_anndata(
    adata=adata_ref,
    batch_key="Sample",                    # each sample is a batch
    labels_key="Subset",                   # the cell types
    categorical_covariate_keys=["Method"], # 3' vs 5' chemistry
)
```

The model estimates, for each gene, how much each sample and each chemistry shifts the counts. It then computes cell-type signatures with these shifts removed. In the QC plot of notebook 04, the learned signatures differed slightly from simple averages for this reason.

---

## 4.9 Cell-type annotation

**Cell-type annotation** means assigning a cell-type name to each cell or cluster. There are two main approaches.

### 1. Clustering and marker genes

This is the approach you used for Visium spots in notebook 03:

1. Group cells with similar expression into clusters (Chapter 9).
2. Find the genes that are higher in each cluster than in all other cells (Chapter 10).
3. Compare these genes with known markers from the literature and name each cluster.

This approach works on any dataset, but it needs expert knowledge. Different experts can choose different names or different levels of detail.

### 2. Reference mapping

A new dataset is compared with an already annotated **reference**. Each new cell gets the label of the most similar reference cells. This is faster and more consistent. But it can only find cell types that exist in the reference. cell2location is a form of reference mapping for spatial data.

### Levels of detail

Cell types can be described at several levels of detail. The reference in notebook 04 has two levels:

- `Subset_Broad`: broad groups, for example B cells or T cells.
- `Subset`: detailed types, for example `B_GC_DZ` or `T_CD4+_TfH_GC`.

You used the detailed level.

### Cell types and cell states

Not every difference between cells is a different type. A **cell state** is a temporary condition of a cell, for example dividing, activated, or responding to interferon. A cell can change its state, but not its type.

Several reference labels describe states of one type. For example, `B_Cycling` describes B cells that are dividing, and `B_IFN` describes B cells that respond to interferon. The boundary between type and state is not always sharp.

---

## 4.10 Reference atlases

A **cell atlas** is a large, annotated collection of single-cell data from one or many tissues. Its purpose is to serve as a reference for other studies.

The largest effort is the **Human Cell Atlas**, an international project started in 2016. Its goal is to describe every cell type in the human body.

### The reference used in this project

The reference in notebook 04 was assembled by the authors of cell2location (Kleshchevnikov et al., 2022). It combines several published datasets:

- **73,260 cells**,
- from **lymph nodes, tonsils, and spleen**. These are all **secondary lymphoid organs**: organs where adaptive immune responses start;
- from several studies and donors, measured with 3′ and 5′ chemistry;
- annotated into **34 cell types**.

Combining several studies has two benefits. More cells give more reliable signatures for rare types. Several donors make the signatures less dependent on one person.

The combination also has costs. The datasets differ in protocol and quality, so batch effects must be handled (Section 4.8). And the tissues differ: a tonsil or spleen cell type may not be identical to its lymph node equivalent.

---

## 4.11 Why combine single-cell and spatial data

Single-cell and spatial data have opposite strengths:

| | Single-cell RNA-seq | Visium spatial data |
|---|---|---|
| Resolution | One cell | One spot, with several cells |
| Location | Lost | Kept |
| Cell-type identification | Direct | Indirect: each spot is a mixture |
| Fragile and stromal cells | Often lost in dissociation | Kept in the tissue section |

**Deconvolution** combines the two. It uses cell-type signatures from single-cell data to estimate which cell types each spot contains. This was the purpose of notebook 04. Chapter 11 explains how cell2location does it.

---

## Hands-on

### Exercise 4.1: Poisson loading of droplets (local)

Compute the share of empty, single-cell, and multi-cell droplets for different loading levels.

```python
import numpy as np
from scipy.stats import poisson

for lam in [0.05, 0.1, 0.2, 0.5]:
    p0 = poisson.pmf(0, lam)
    p1 = poisson.pmf(1, lam)
    p2plus = 1 - p0 - p1
    doublet_share = p2plus / (1 - p0)
    print(f"λ={lam:4.2f}  empty={p0:6.1%}  one cell={p1:6.1%}  "
          f"2+ cells={p2plus:6.2%}  doublets among occupied={doublet_share:5.1%}")
```

`poisson.pmf(k, lam)` is the **probability mass function**: the probability of exactly *k* events when the average is λ. SciPy is installed as a dependency of Scanpy.

**Questions:**
1. With λ = 0.1, what share of droplets with cells contains two or more cells?
2. If you double λ to load more cells, what happens to the doublet share? This is the trade-off every experiment has to make.

Now check the computation with a simulation. Simulate one million droplets:

```python
rng = np.random.default_rng(0)
cells_per_droplet = rng.poisson(lam=0.1, size=1_000_000)
values, counts = np.unique(cells_per_droplet, return_counts=True)
for v, c in zip(values, counts):
    print(f"{v} cells: {c / len(cells_per_droplet):.4%}")
```

**Question:** Do the simulated shares match the computed ones?

### Before Exercises 4.2–4.4: get the reference

Exercises 4.2–4.4 use the single-cell reference from notebook 04. It is on your Google Drive at `lymph-node-spatial/data/raw/lymphoid_reference_sc.h5ad` (552 MB). Download it into `data/raw/` of your local project. The `data/` folder is in `.gitignore`, so git ignores it.

Loading the file needs about 2–3 GB of memory.

```python
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.sparse import issparse

from spatialproj.io import load_config

cfg = load_config()
ref = sc.read_h5ad(cfg["paths"]["raw_dir"] / "lymphoid_reference_sc.h5ad")
ref
```

### Exercise 4.2: The structure of the reference

```python
print(ref.obs["Tissue"].value_counts(), "\n")
print(ref.obs["Method"].value_counts(), "\n")
print(f"Studies: {ref.obs['Study'].nunique()}   Donors: {ref.obs['Donor'].nunique()}   "
      f"Samples: {ref.obs['Sample'].nunique()}")

print(f"\nMedian UMIs per cell: {ref.obs['n_counts'].median():,.0f}")
print(f"Median genes per cell: {ref.obs['n_genes'].median():,.0f}")
nnz = ref.X.nnz if issparse(ref.X) else np.count_nonzero(ref.X)
print(f"Non-zero entries: {nnz / (ref.n_obs * ref.n_vars):.1%}")
```

`n_counts` and `n_genes` were computed by the reference authors on the full gene set, before they filtered genes. So they can be larger than the values you would get from `ref.X`.

**Questions:**
1. Which tissues does the reference contain? Which tissue has the most cells?
2. Compare the median UMIs per cell with the median UMIs per Visium spot in your data (about 20,000). What explains the difference?
3. Compare the share of non-zero entries with the value you found for your Visium data in Chapter 3, Exercise 3.4.

### Exercise 4.3: B-cell receptor data

These columns come from BCR sequencing (Section 4.6). First, look at their content:

```python
print(ref.obs[["ISOTYPE", "IGH_MU_FREQ", "BCELL_CLONE"]].dropna().head(10))
```

Now compare the mutation frequency of the antibody heavy chain between B-cell types:

```python
b_types = ["B_naive", "B_preGC", "B_GC_DZ", "B_GC_LZ", "B_mem", "B_plasma"]
b = ref.obs[ref.obs["Subset"].isin(b_types)].copy()
b["IGH_MU_FREQ"] = pd.to_numeric(b["IGH_MU_FREQ"], errors="coerce")

summary = (
    b.groupby("Subset", observed=True)["IGH_MU_FREQ"]
    .agg(["count", "median"])
    .reindex(b_types)
)
summary
```

`pd.to_numeric(..., errors="coerce")` converts the column to numbers. Values that are not numbers become missing values (`NaN`). Cells without BCR data are missing.

**Questions:**
1. Which B-cell type has the lowest mutation frequency? Does this fit Chapter 2? (Naive B cells have not yet entered a germinal centre.)
2. Which types have higher mutation frequencies? Where did these cells acquire their mutations?

Then compare the isotypes:

```python
iso = pd.crosstab(b["Subset"], b["ISOTYPE"], normalize="index").reindex(b_types)
iso.round(2)
```

`pd.crosstab` counts how often each combination of two columns occurs. `normalize="index"` converts each row into shares that sum to 1.

**Questions:**
3. Which isotypes dominate in naive B cells?
4. Which isotypes dominate in plasma cells? Which process explains the difference? (Chapter 2, Section 2.4.)

### Exercise 4.4: Batch effects in the reference

The reference contains a UMAP embedding computed by its authors. A **UMAP embedding** places each cell as a point in two dimensions, so that cells with similar expression lie close together. Chapter 9 explains it.

```python
sc.pl.umap(ref, color=["Subset_Broad", "Method", "Tissue"], ncols=1)
```

**Questions:**
1. Do cells group mainly by cell type, or by chemistry and tissue?
2. If cells of the same type separate by `Method`, what does this suggest about the 3′ and 5′ data?
3. Why did notebook 04 include `Method` as a covariate?

---

## Self-check

1. A bulk sample shows medium expression of a gene. Give two different cell-level situations that produce this result.
2. Name three side effects of tissue dissociation.
3. What are the four parts of an oligo on a 10x gel bead, and what does each part do?
4. Why are most droplets in a 10x run empty?
5. What is ambient RNA, and how can it affect a T cell's expression profile?
6. Why can doublets be mistaken for a new cell type?
7. Why is 5′ chemistry useful for studying B and T cells?
8. All patient samples were processed in one month and all healthy samples in another. What problem does this create?
9. What is the difference between a cell type and a cell state? Give an example from the reference.
10. Name one strength of single-cell data and one strength of Visium data.

---

## Key terms

| Term | Definition |
|---|---|
| Single-cell RNA-seq (scRNA-seq) | RNA sequencing of individual cells |
| Dissociation | Separating a tissue into single cells |
| Cell suspension | Single cells floating in a liquid |
| Stress-response genes | Genes activated by stress, for example during dissociation (`FOS`, `JUN`) |
| Single-nucleus RNA-seq (snRNA-seq) | RNA sequencing of isolated nuclei instead of whole cells |
| Oligonucleotide (oligo) | Short synthetic DNA strand |
| Gel bead | Gel sphere carrying millions of oligos with one shared cell barcode |
| Microfluidic chip | Device with very thin channels that forms droplets |
| GEM | Gel bead-in-emulsion: a droplet with one gel bead |
| Cell lysis | Breaking a cell open to release its contents |
| Cell barcode | Barcode that labels all molecules from one droplet (one cell) |
| Plate-based method | Single-cell method with one cell per well, for example Smart-seq2 |
| λ (lambda) | The average number of events in a Poisson distribution |
| Ambient RNA | Free RNA in the cell suspension that enters all droplets |
| Cell calling | Deciding which barcodes belong to real cells |
| Knee plot | Ranked UMI counts per barcode on log scales, used for cell calling |
| Doublet | Droplet that contained two cells, which share one barcode |
| 3′ / 5′ chemistry | Kits that read near the end or near the start of each RNA |
| V(D)J sequencing | Sequencing of the variable regions of BCRs and TCRs |
| Dropout | A gene expressed in a cell but not detected (0 UMIs) |
| Batch | Samples processed together under the same technical conditions |
| Batch effect | Systematic technical difference between batches |
| Confounding | When two possible causes of a difference cannot be separated |
| Batch correction | Methods that remove batch effects and keep biological differences |
| Cell-type annotation | Assigning cell-type names to cells or clusters |
| Reference mapping | Labelling new cells by similarity to an annotated reference |
| Cell state | Temporary condition of a cell, for example dividing or activated |
| Cell atlas | Large annotated single-cell collection used as a reference |
| Secondary lymphoid organs | Organs where adaptive immune responses start: lymph nodes, tonsils, spleen |
| Deconvolution | Estimating the cell-type mixture of each spot from reference signatures |
| UMAP embedding | Two-dimensional placement of cells by expression similarity |

---

## Further reading

- Luecken M. D., Theis F. J. Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology* 15, e8746 (2019).
- Heumos L. et al. Best practices for single-cell analysis across modalities. *Nature Reviews Genetics* 24, 550–572 (2023). The free online book "Single-cell best practices" (sc-best-practices.org) is based on this paper and uses Scanpy.
- Kleshchevnikov V. et al. Cell2location maps fine-grained cell types in spatial transcriptomics. *Nature Biotechnology* 40, 661–671 (2022). Describes how the lymphoid reference was assembled.

---

## Answers to the self-check

1. All cells express the gene at a medium level. Or a small share of cells expresses it at a high level and the other cells do not express it.
2. The location of each cell is lost. Some cell types, especially fragile and stromal cells, are lost more than others. Cells activate stress-response genes.
3. Adapter: for sequencing. Cell barcode: the same on the whole bead, labels the cell. UMI: different on each oligo, labels each molecule. Oligo-dT: binds the poly(A) tail of mRNA.
4. Cells are diluted so that the average number of cells per droplet is low, to avoid doublets. With a Poisson distribution and a low λ, most droplets get no cell.
5. Ambient RNA is free RNA from broken cells in the suspension. It enters all droplets, so a T cell can show some UMIs of genes from other cell types, for example `IGKC` from plasma cells.
6. A doublet combines the RNA of two cells. It expresses markers of both types, so it can look like a cell type with an unusual combination of markers.
7. The variable regions of antibodies and T-cell receptors are near the 5′ end of their mRNA. 5′ chemistry can read them, which shows clones, isotypes, and mutations.
8. Confounding: differences between the groups could come from the disease or from the processing month, and the data cannot separate the two.
9. A cell type is a stable identity. A cell state is a temporary condition. Example: `B_Cycling` is a dividing state of B cells, and `B_IFN` is an interferon-responding state.
10. Single-cell data identifies cell types directly at single-cell resolution. Visium data keeps the location of the measurement in the tissue.