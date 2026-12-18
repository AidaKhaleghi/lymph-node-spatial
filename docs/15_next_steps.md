# Chapter 15 · Next steps

**What you will learn**

- Which skills you have built with this project, and which are the next ones to learn.
- How to extend this project with little extra cost.
- How to plan a second project that strengthens your profile, with public lymph node data at higher resolution.
- Which methods and tools are worth learning next.
- A 12-week learning plan, and where to find help.

**Where this appears in the project:** this chapter looks beyond the current repository. It connects your project to the wider field.

---

## 15.1 Where you are now

This table summarizes the skills that this project and booklet covered. Use it to describe your experience precisely, for example in a CV or an interview.

| Area | Skill | Where you used it |
|---|---|---|
| **Biology** | Lymph node anatomy and immune cell types | Region annotation (notebook 03); Chapter 2 |
| | Gene expression and marker genes | Notebooks 01–03; Chapters 1, 10 |
| **Measurement** | RNA-seq, UMIs, count matrices | All notebooks; Chapter 3 |
| | Single-cell references and batch effects | Notebook 04; Chapter 4 |
| | Visium technology and spatial coordinates | Notebooks 01, 05; Chapter 5 |
| **Data handling** | NumPy, pandas, sparse matrices, AnnData | All notebooks; Chapter 6 |
| **Reproducibility** | uv, git, config files, a Python package | The whole repository; Chapter 7 |
| **Analysis** | QC with data-driven thresholds | Notebook 02; Chapter 8 |
| | PCA, graphs, UMAP, Leiden | Notebook 03; Chapter 9 |
| | Statistical testing and FDR | Notebook 03; Chapter 10 |
| | Bayesian deconvolution on a GPU | Notebook 04; Chapter 11 |
| | Spatial autocorrelation | Notebook 05; Chapter 12 |
| | Neighbourhood enrichment and niches | Notebook 06; Chapter 13 |
| **Communication** | Results, limitations, figures, README | All notebooks, README; Chapter 14 |

When you describe this project, be specific. "I performed spatial transcriptomics analysis" says little. "I deconvolved a Visium lymph node with cell2location, validated the result against unsupervised clusters, and quantified region contacts with permutation tests" shows what you can do.

---

## 15.2 Extending this project

These extensions reuse your data and code. Each one can become a new notebook in the same repository.

### 1. A sensitivity notebook

Collect the robustness checks from the booklet into `notebooks/07_sensitivity.ipynb`: the QC threshold (Exercise 14.1), seeds (Exercise 7.2), resolution (Exercise 9.5), and neighbourhood size (Exercise 12.6). Add one summary table. This shows reviewers that your conclusions do not depend on arbitrary choices.

### 2. A niche notebook

Turn Exercise 13.5 into a full analysis: NMF factors on the cell2location abundances, their spatial maps, and their relation to the expression regions. Name each factor with the anatomy from Chapter 2.

### 3. Ligand–receptor analysis

Run `sq.gr.ligrec` on the regions, and combine it with the neighbour correlation from Exercise 13.6. Report the top pairs with the caveats from Chapter 13, Section 13.7.

### 4. A second deconvolution method

Compare cell2location with a second method on the same data and reference. **Tangram** and **DestVI** (part of scvi-tools) run in Python. Where both methods agree, the result is more robust. Where they disagree, you learn about the limits of each method.

### 5. Tests for `src/`

You removed the `tests/` folder in Stage 0. Adding two or three small tests is a good exercise. For example, test that `qc_pass_mask` returns the expected spots on a tiny AnnData object (Chapter 6, Exercise 6.4). **pytest** is the standard Python testing tool. A test is a small function that checks one behaviour with an `assert` statement.

---

## 15.3 A second project

### Why a second project

One project shows that you can follow an analysis from start to end. A second project can show something the first cannot:

- **Higher resolution:** single-cell or near single-cell spatial data.
- **A different data structure:** cells with shapes, instead of spots.
- **A comparison:** the same tissue on two platforms, or several samples.

### Option A: the same tissue at higher resolution

10x Genomics provides public human lymph node datasets on its newer platforms:

| Dataset | Platform | Resolution | Genes |
|---|---|---|---|
| Human Lymph Node (FFPE) | Visium HD | 2 µm squares, usually binned to 8 µm | Whole transcriptome (probe-based) |
| Human Lymph Node (fresh frozen) | Visium HD 3′ | 2 µm squares | Whole transcriptome (poly(A) capture) |
| Human Lymph Node | Xenium, Multi-Tissue and Cancer panel | Single cells and single molecules | 377 genes |
| Human Lymph Node (preview) | Xenium Prime 5K | Single cells and single molecules | About 5,000 genes |

All are on the 10x Genomics datasets page. A project that analyses one of them and **compares it with your Visium results** is a strong portfolio piece. It shows that you understand what each platform can and cannot resolve.

Example questions for such a project:

- Can the higher resolution separate the dark zone and the light zone of germinal centres? (In Chapter 2, Exercise 2.3, Visium could not.)
- Which direct cell–cell contacts exist between Tfh cells and germinal centre B cells?
- Do the regions found in Visium match the cell-level niches?

### What changes with single-cell resolution

| Step | Visium (this project) | Xenium or segmented Visium HD |
|---|---|---|
| Unit | 55 µm spot with several cells | One cell |
| Data format | AnnData | SpatialData: images, cell shapes, transcripts, and AnnData tables |
| QC | Per spot | Per cell: transcripts per cell, cell area |
| Cell types | Deconvolution | Direct annotation: clustering with markers, or reference mapping |
| Spatial graph | Hexagonal grid | Delaunay triangulation or radius around each cell |
| Neighbourhood analysis | Between regions of spots | Between cell types, at real contact distances |

For Visium HD, the 2 µm squares must first be grouped into cells. The tool **Bin2cell** does this with cell segmentation of the H&E image and the gene expression data. Alternatively, many analyses start with the 8 µm bins.

### Option B: several samples

A project with several samples can answer comparative questions, for example how lymph nodes differ between donors or conditions. It needs the methods from Chapter 10, Section 10.7: the donor as the unit of comparison, and pseudobulk statistics. It also needs **integration**: methods that align samples so that the same cell types match across them, such as Harmony or scVI (Chapter 4, Section 4.8).

### Option C: a different tissue

The methods of this project apply to any tissue. Tumours are a common choice, because their spatial organization, such as the position of immune cells around the tumour, is clinically relevant. Squidpy's built-in `sq.datasets.visium` includes several human tumour sections, for example breast, ovarian, and colorectal cancer.

### Where to find data

| Resource | Content |
|---|---|
| **10x Genomics datasets** | Public Visium, Visium HD, Xenium, and single-cell datasets |
| **CZ CELLxGENE Discover** | A large collection of annotated single-cell datasets, useful as references |
| **Human Cell Atlas Data Portal** | Single-cell and spatial data from the Human Cell Atlas project |
| **GEO (Gene Expression Omnibus)** | The main public archive for published gene expression data |

Before you start, check four things: the data license, the number of samples, whether a matching single-cell reference exists, and whether the data fits into your computer's memory.

---

## 15.4 Methods and tools to learn next

### Data and infrastructure

- **SpatialData** and **spatialdata-io**: the scverse format and readers for all major spatial platforms (Chapter 6, Section 6.8). Needed for Xenium and Visium HD.
- **Napari**: an image viewer for Python, with a SpatialData plugin. It shows images, cell shapes, and transcripts together.

### Analysis

| Topic | Tools | Builds on |
|---|---|---|
| Spatially aware clustering | BANKSY, CellCharter, GraphST | Chapter 9, Section 9.7 |
| Cell segmentation | Cellpose, Bin2cell | Chapter 5, Section 5.9 |
| Reference mapping for single cells | scANVI, CellTypist | Chapter 4, Section 4.9 |
| Sample integration | Harmony, scVI | Chapter 4, Section 4.8 |
| Pseudobulk differential expression | PyDESeq2, decoupler | Chapter 10, Section 10.7 |
| Cell–cell communication | LIANA+ | Chapter 13, Section 13.7 |
| Spatially variable genes | SpatialDE, SPARK-X, nnSVG | Chapter 12, Section 12.8 |

### Statistics

Two statistical topics will deepen your understanding of most methods in this booklet:

1. **Generalized linear models (GLMs).** A GLM extends linear regression to counts and other non-normal data. Negative binomial regression (Chapter 11, Section 11.5) is a GLM. Most differential expression tools are based on GLMs.
2. **Mixed models.** A mixed model includes both fixed effects, such as a condition, and random effects, such as a donor. It is the standard way to handle several measurements per donor.

### Engineering

- **Testing** with pytest (Section 15.2).
- **Workflow managers** such as **Snakemake** or **Nextflow**. A workflow manager runs a pipeline of steps, reruns only the steps whose inputs changed, and records what ran. Your notebook chain 01–06 is a manual version of this.
- **R and Bioconductor.** Many methods are only available in R. Basic R, and the packages Seurat and SpatialExperiment, let you read most method papers and use tools such as RCTD.

---

## 15.5 A 12-week learning plan

This plan assumes about 6–8 hours per week. Adjust it to your time.

| Weeks | Focus | Output |
|---|---|---|
| 1–2 | Complete the booklet exercises you skipped; write your 30-second and 2-minute summaries | Notes; a practised presentation |
| 3–4 | Extensions 1 and 2 (sensitivity and niche notebooks) | Two new notebooks in the repository |
| 5 | Learn SpatialData; explore the Xenium lymph node data in the web viewer and in Python | A scratch notebook that loads the data |
| 6–8 | Second project, part 1: QC, clustering, and cell-type annotation of the Xenium or Visium HD lymph node | A new repository with notebooks 01–03 |
| 9–10 | Second project, part 2: neighbourhood analysis at cell level, and comparison with your Visium results | Notebooks 04–05 and a comparison figure |
| 11 | Statistics: GLMs and pseudobulk analysis, with a small practice dataset | A short notebook of worked examples |
| 12 | README for the second project; a short write-up of both projects, for example a blog post | A public write-up that links both repositories |

The last step matters. A short public write-up, with one or two figures and a clear summary, reaches more people than a repository alone. It also shows that you can explain your work.

---

## 15.6 Where to find help

- **scverse forum** (discourse.scverse.org): questions about Scanpy, Squidpy, AnnData, and SpatialData. Developers of the tools answer there.
- **GitHub issues** of each tool: for errors that look like bugs. Search the existing issues first. Your Pyro problem was the kind of issue that other users often report.
- **Biostars** (biostars.org): a question-and-answer site for bioinformatics.
- **Single-cell best practices** (sc-best-practices.org): a free online book that extends Chapters 8–10 with current recommendations.
- **bioRxiv** (biorxiv.org): the main server for biology **preprints**. A preprint is a paper shared publicly before peer review. Most new methods appear here first. Read them with the checklist from Chapter 14, and remember that they have not been reviewed yet.

### Asking a good question

A good question in a forum or an issue contains:

1. What you tried to do, in one sentence.
2. The **minimal code** that shows the problem: the shortest code that still produces the error.
3. The full error message.
4. The versions of the packages (for example from `uv pip list`).

This is the same information you sent during this project when you shared your errors. It gets faster and better answers.

---

## 15.7 Closing

You started this project with no background in biology or bioinformatics. You now have a public, reproducible analysis of real spatial data, and a booklet that explains every step from the biology to the statistics.

The most important skill you practised is not a single method. It is the habit of checking each result against independent evidence: the H&E image, an external reference, a shuffled control, a different parameter. Methods and tools will change. This habit transfers to every new dataset and every new technology.

---

## Hands-on

### Exercise 15.1: Self-assessment

Rate yourself from 1 (I could not explain it) to 5 (I could teach it) for each skill in the table in Section 15.1. For each skill rated 3 or lower, find the chapter and redo its exercises.

### Exercise 15.2: Plan a second project

Fill in this template for Option A, B, or C from Section 15.3:

```markdown
## Project plan

**Question:** (one sentence)
**Data:** (dataset name, platform, number of samples, size)
**Reference:** (single-cell reference, if needed)
**Main methods:** (3–5 steps)
**Validation:** (at least two independent lines of evidence)
**Comparison with project 1:** (what this project shows that the first could not)
**Risks:** (memory, missing reference, unclear annotation, …)
**Output:** (repository, 3–4 key figures, README)
```

### Exercise 15.3: Explore the Xenium lymph node

The 10x Genomics website offers a web viewer (Xenium Explorer web demo) for the Xenium Prime 5K lymph node dataset. Open it without downloading any files.

1. Find a germinal centre. Can you see the dark zone and the light zone?
2. Show the genes `CR2`, `MS4A1`, `CD3E`, and `CCL21`. Compare the pattern with your Visium maps from Chapter 2, Exercise 2.1.
3. Estimate how many Xenium cells fit into one 55 µm Visium spot. Compare with your estimate from Chapter 5, Exercise 5.3.

### Exercise 15.4: First steps with SpatialData

Create a new uv project for your second project. Then install SpatialData and the readers:

```powershell
uv init --package spatial-project-2
cd spatial-project-2
uv add spatialdata spatialdata-io scanpy squidpy
uv add --dev jupyterlab ipykernel
```

Download a Xenium or Visium HD output folder from the 10x Genomics datasets page. Then follow the "Getting started" tutorial in the SpatialData documentation to load it. The readers are in `spatialdata_io`, for example `spatialdata_io.xenium(path)` and `spatialdata_io.visium_hd(path)`. Check the current documentation for the exact arguments, because this library changes often.

**Questions:**
1. Which elements does the SpatialData object contain (images, shapes, points, tables)?
2. Where is the AnnData table? How many cells and genes does it have?

### Exercise 15.5: Write it up

Write a short public summary of your project: 400–600 words and two figures. Use the structure from Chapter 14, Section 14.8. Ask one person without a biology background to read it, and note which parts they found unclear.

---

## Key terms

| Term | Definition |
|---|---|
| Test (software) | Small function that checks one behaviour of code with an `assert` |
| pytest | Standard Python tool for running tests |
| Integration (samples) | Aligning several samples so that the same cell types match |
| Generalized linear model (GLM) | Regression model for counts and other non-normal data |
| Mixed model | Model with fixed effects (for example a condition) and random effects (for example a donor) |
| Workflow manager | Tool that runs a pipeline of steps and reruns only changed parts (Snakemake, Nextflow) |
| Bioconductor | Collection of R packages for genomics |
| Preprint | Paper shared publicly before peer review |
| Minimal code example | Shortest code that still reproduces a problem |

---

## Further reading

- Marconato L. et al. SpatialData: an open and universal data framework for spatial omics. *Nature Methods* (2025).
- Heumos L. et al. Best practices for single-cell analysis across modalities. *Nature Reviews Genetics* 24, 550–572 (2023).
- Polański K. et al. Bin2cell reconstructs cells from high resolution Visium HD data. *Bioinformatics* 40, btae546 (2024).
- Moses L., Pachter L. Museum of spatial transcriptomics. *Nature Methods* 19, 534–546 (2022).