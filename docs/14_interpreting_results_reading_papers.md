# Chapter 14 · Interpreting results and reading papers

**What you will learn**

- The difference between an observation, an interpretation, and a claim.
- Which kinds of claims a single-sample spatial study can support.
- How to build evidence from independent sources, controls, and sensitivity analyses.
- The most common errors in interpreting omics results.
- How to write results, limitations, and figures that others can trust.
- How to read a spatial transcriptomics paper efficiently and critically.
- How to present this project in an interview.

**Where this appears in the project:** the Markdown interpretation cells of every notebook, the "Key findings" and "Limitations" sections of the README, and every figure.

---

## 14.1 Observations, interpretations, and claims

Every result statement belongs to one of three levels. Mixing them up is the most common source of weak or wrong conclusions.

| Level | Definition | Example from the project |
|---|---|---|
| **Observation** | What the data show, stated with numbers | "Cluster 5 has the highest expression of `BCL6`, `AICDA`, and `MKI67`." |
| **Interpretation** | What the observation means, based on prior knowledge | "Cluster 5 corresponds to germinal centres." |
| **Claim** | A general statement beyond this dataset | "Germinal centres in human lymph nodes contain proliferating B cells." |

Observations are direct. Interpretations need a reason, for example known marker genes. Claims need evidence beyond one dataset, usually from many samples or earlier studies.

A good result paragraph states the observation first, then the interpretation, and then the evidence that links them. The reader can then judge each step.

### Words that signal strength

The words you choose tell the reader how strong your evidence is:

| Strength | Words | Use when |
|---|---|---|
| Strong | "shows", "demonstrates" | Several independent lines of evidence agree, ideally across samples |
| Medium | "indicates", "is consistent with", "supports" | The evidence fits the interpretation, but alternatives remain |
| Weak | "suggests", "may reflect", "could indicate" | One line of evidence, or a plausible but untested explanation |

In your README, you wrote "The T-cell zone is depleted next to B-cell follicles (z = −24)". This is an observation with a number. The explanation with chemokines was stated as consistent with known biology, not as proven by your data. This is the correct level.

---

## 14.2 What kind of claim can this study support?

### Three kinds of questions

1. **Descriptive:** What is there, and where? ("Which cell types are in this lymph node, and where are they?")
2. **Comparative:** How do groups differ? ("Do lymph nodes from patients have smaller germinal centres than lymph nodes from healthy donors?")
3. **Causal:** What causes what? ("Does CXCL13 cause B cells to gather in follicles?")

Each kind needs a different study design:

| Question | Needs at least |
|---|---|
| Descriptive, about this sample | One sample |
| Descriptive, about lymph nodes in general | Several samples from several donors |
| Comparative | Several samples per group; the donor is the unit of comparison (Chapter 10, Section 10.7) |
| Causal | An experiment that changes one factor, for example blocking CXCL13 in an animal model |

Your project has **one sample from one donor**. So it supports **descriptive claims about this sample**. When it connects its results to general biology, for example to the role of chemokines, it relies on earlier studies, not on its own data. Your README states this clearly in its limitations.

### Correlation is not causation

Spatial data are full of correlations: two cell types in the same spots, a ligand near its receptor, a gene in a region. A correlation between A and B has several possible explanations:

1. A causes B.
2. B causes A.
3. A third factor C causes both. This is **confounding** (Chapter 4, Section 4.8).
4. Chance.

Example: `B_plasma` and `T_CD8+_cytotoxic` co-localize in your data (Chapter 13). This does not show that plasma cells attract cytotoxic T cells. Both could simply prefer the medulla for separate reasons, for example because both enter through nearby vessels.

---

## 14.3 Building evidence

### Triangulation

**Triangulation** means supporting a conclusion with several **independent** lines of evidence. Independent means that each line uses different data or methods, so their errors are unlikely to be the same.

Your project used triangulation for its regions:

| Line of evidence | Data used | Independent of clustering? |
|---|---|---|
| Marker genes match anatomy | Visium expression + literature | Partly: same data, but external knowledge |
| Regions form connected tissue areas | Spot positions | Yes: positions were not used for clustering |
| H&E structures match the regions | Microscope image | Yes |
| cell2location cell types match the regions | External single-cell reference | Yes |

Each line alone would be weak. Together, they make the region annotation convincing.

### Controls

A **control** is a test where the correct answer is known in advance. It checks that a method works as expected.

- A **positive control** should give a clear result. Known structures, such as follicles marked by `CR2`, are positive controls for spatial methods. If a method did not find follicles, something would be wrong.
- A **negative control** should give no result. Shuffled labels are negative controls. In Chapter 10, Exercise 10.5, random labels gave almost no markers, while Leiden clusters on random data gave hundreds. This control revealed double dipping.

### Sensitivity analysis

A **sensitivity analysis** repeats an analysis with different reasonable choices and checks whether the conclusion changes. If a conclusion holds for many reasonable choices, it is **robust**. Choices to vary in this project:

| Choice | Value used | Reasonable alternatives |
|---|---|---|
| QC threshold | 5,000 counts | 3,000; 7,000; the MAD rule |
| Number of HVGs | 2,000 | 1,000; 3,000 |
| Number of PCs | 30 | 20; 40 |
| Leiden resolution | 0.5 | 0.3–0.7 |
| Random seed | 0 | 1, 2, 3 |
| Neighbourhood size | 1 ring | 2 rings |

You already did parts of this: seeds in Chapter 7 (Exercise 7.2), resolution in Chapter 9 (Exercise 9.5), and rings in Chapter 12 (Exercise 12.6). Exercise 14.1 tests the QC threshold.

---

## 14.4 Common errors

These errors appear often in published omics studies. Knowing them helps you avoid them and recognize them in papers.

### 1. Circular reasoning

Using the same data to define groups and to test them (Chapter 10, Section 10.6). Also: defining a region by a gene, then reporting that the gene is high in the region.

### 2. Over-reading 2D embeddings

Interpreting distances between clusters or cluster sizes in a UMAP plot (Chapter 9, Section 9.4).

### 3. Significance without effect size

Reporting tiny p-values without the size of the difference. With thousands of spots, almost everything is significant (Chapter 10, Section 10.3).

### 4. Ignoring multiple testing

Reporting raw p-values from thousands of tests (Chapter 10, Section 10.5).

### 5. Pseudoreplication

Treating spots or cells from one sample as independent replicates (Chapter 10, Section 10.7).

### 6. The garden of forking paths

Every analysis has many choices. If you try many choices and report only the one that gives the most interesting result, the result is likely a false positive. This is called the **garden of forking paths**, or **p-hacking** when it targets p-values.

The protection is to decide choices for good reasons **before** you see the final result, to record them (your `config.yaml` with comments does this), and to report sensitivity analyses.

### 7. Confirmation bias

**Confirmation bias** is the tendency to look for, and accept, evidence that fits what you expect, and to ignore evidence against it. In spatial data, it is easy to see expected structures in noisy maps. Check expected results with the same care as surprising ones.

### 8. Cherry-picking

Showing only the most convincing example, such as the clearest follicle, as if it were typical. Show representative examples, and give numbers for all of them.

### 9. Trusting the reference completely

Deconvolution can only find cell types in the reference (Chapter 11, Section 11.8). Missing types, such as fibroblasts in your reference, are assigned to other types. A result for a reference type in a region where a missing type lives needs care.

---

## 14.5 Writing limitations

A limitation section is not a list of weaknesses to apologize for. It tells the reader how far each result can be trusted. Reviewers and employers read it as a sign of good judgement.

A good limitation has three parts:

1. **The limitation:** what is missing or imperfect.
2. **The consequence:** which result it affects, and how.
3. **The response:** what you did about it, or what would solve it.

**Weak:** "Visium has low resolution."

**Strong:** "Each Visium spot is 55 µm wide and contains several cells. So region labels describe mixtures, and co-localization within spots cannot show direct cell contacts. We used deconvolution to estimate the mixtures. Single-cell imaging, for example Xenium, would be needed to study direct contacts."

Your README limitations follow this pattern in a short form. For a longer write-up, such as a thesis chapter or a paper, use all three parts for each limitation.

---

## 14.6 Writing results and making figures

### A result paragraph

A clear result paragraph has five parts:

1. **The question:** what this analysis asks.
2. **The method:** in one sentence, with a reference to the figure or notebook.
3. **The observation:** with numbers.
4. **The interpretation:** with its supporting evidence.
5. **The caveat:** where needed.

**Example:**

> To find which regions touch more often than expected, we compared neighbour contacts with 1,000 random label permutations (Figure 4). Medulla and sinus spots were the most enriched pair of different regions (z = 17). This is consistent with the alternating medullary cords and sinuses in lymph node anatomy. Because real regions are always more connected than random labels, we compare z-scores with each other rather than reading them as absolute effect sizes.

### Figures

A figure should make **one main point**. Before you make it, write that point in one sentence. Then remove everything that does not support it.

Five rules for spatial figures:

1. **Add a scale bar.** A spatial map without a scale bar hides the size of the structures. Add a bar of, for example, 500 µm (Exercise 14.3).
2. **Keep colours consistent.** If "Germinal centres" is orange in one figure, it should be orange in every figure.
3. **Use colour-blind-safe palettes.** About 8% of men have some form of colour vision deficiency. Avoid red–green contrasts as the only difference. Perceptually uniform colour maps such as `viridis` and `magma` work for continuous values.
4. **Use the same colour scale for values you compare.** Two maps with different maximum values look similar even when one gene is ten times higher.
5. **Write a complete legend.** The figure legend states what is shown, the units, the sample size, and the method. A reader should understand the figure without reading the text.

---

## 14.7 Reading a paper

### The parts of a research paper

| Section | Content |
|---|---|
| **Abstract** | The question, the approach, and the main findings in one paragraph |
| **Introduction** | Background, and the gap the paper fills |
| **Results** | The findings, organized around the figures |
| **Discussion** | Interpretation, comparison with earlier work, limitations |
| **Methods** | Exactly how each step was done |
| **Supplementary material** | Extra figures, tables, and methods details |

### An efficient reading order

Do not read a paper from start to end. Read it in passes:

1. **Abstract.** What is the claim?
2. **Figures and their legends.** Most of the evidence is in the figures. For each figure, write down its main point in one sentence.
3. **Results.** Read the parts that explain the figures you did not understand.
4. **Methods.** Read the parts that matter for the main claims: the samples, the QC, the statistics.
5. **Discussion.** How do the authors limit their own claims?

After each pass, decide whether you need the next one. For many papers, the first two passes are enough.

### A checklist for spatial transcriptomics papers

Use these questions for every spatial paper you read. Each one connects to a chapter of this booklet.

| Question | Why it matters | Chapter |
|---|---|---|
| Which platform, and which resolution? | Spot-based data describe mixtures; imaging data describe cells | 5 |
| How many samples, and how many donors? | Decides whether claims can be general | 10, 14 |
| How was QC done? Were thresholds justified? | Over-filtering can remove real tissue | 8 |
| How was the data normalized? | Affects all downstream comparisons | 8 |
| How were cell types or regions defined? | Clustering, deconvolution, or annotation by experts | 9, 11 |
| Which reference was used for deconvolution? Which types are missing? | Missing types are assigned to others | 4, 11 |
| What is the statistical unit: spot, cell, or donor? | Spots as replicates give false confidence | 10 |
| Are effect sizes reported, or only p-values? | Large data make tiny effects significant | 10, 12 |
| Is there independent validation? | For example protein staining, or a second platform | 14 |
| Are the code and data available? | Needed to check and reproduce the work | 7 |

**Independent validation** in spatial studies often uses **immunohistochemistry (IHC)** or **immunofluorescence (IF)**: staining tissue with antibodies that bind specific proteins, so the protein becomes visible under the microscope. Another common method is **RNA in situ hybridization** for a few selected genes (Chapter 5, Section 5.9). These confirm RNA findings with a different measurement.

---

## 14.8 Presenting this project

### A 30-second summary

A short summary should name the data, the question, the approach, and one result:

> "I analysed a 10x Visium section of a human lymph node, to find which cell types are present and which sit next to each other. I built a reproducible pipeline in Python: QC, clustering, cell2location deconvolution with a single-cell reference, and spatial statistics with Squidpy. The clustering and the deconvolution agreed on all main compartments, and the neighbourhood analysis recovered known anatomy, such as the separation of B- and T-cell zones."

### A two-minute structure

1. **Problem (15 s):** single-cell data lose location; Visium keeps it, but each spot is a mixture.
2. **Data (15 s):** one public Visium lymph node section, 4,035 spots; a 73,260-cell reference.
3. **Approach (30 s):** QC with a data-driven threshold and a spatial check; Leiden clustering; cell2location on a GPU; Moran's I; neighbourhood enrichment.
4. **Findings (30 s):** eight regions; deconvolution agreed with them; half of the HVGs had no spatial pattern; B and T zones avoid each other.
5. **Limits and next steps (20 s):** one sample; spot resolution; missing fibroblasts in the reference.
6. **What you learned (10 s):** for example, solving the Pyro version problem, or recognizing double dipping.

### Interview questions you should be ready for

These questions are typical. A suggested answer follows each one. Write your own version, in your own words.

**"How did you choose the QC threshold?"**
From the data, not from a tutorial. The total-count histogram had a valley at about 5,000 counts. Then I mapped the spots below it: most formed a rectangular block that did not follow tissue structure, so it was likely technical. I removed 44 spots, about 1%.

**"Why did you keep the high-mitochondrial spots?"**
They formed one connected region, and all values were low (maximum 5.4%). Later, clustering showed that the region is stroma, with collagen expression. So it was tissue composition, not damage.

**"How do you know your clusters are real?"**
Not from the marker p-values, because those are biased by double dipping. The evidence came from independent sources: the clusters formed connected regions although location was not used, they matched the H&E image, and cell2location with an external reference gave the expected cell types for each region.

**"Why cell2location and not a simpler method?"**
It models raw counts with a negative binomial distribution, and it estimates spot-level capture differences, technology effects, and background RNA. It was also among the most accurate methods in independent benchmarks. In the booklet, I compared it with a simple non-negative least squares fit.

**"What would you do with more samples?"**
Compare donors or conditions with the donor as the unit, for example with pseudobulk per region. Test whether the region composition and the neighbourhood patterns are consistent across donors.

**"What was the hardest technical problem?"**
cell2location failed to import on Colab. I traced the error to a function that Pyro removed in version 1.9.2, pinned Pyro to 1.9.1, and recorded the full environment in `requirements-colab.txt`.

**"What is a limitation of your Moran's I results?"**
Moran's I depends on the shape of a structure. Thin structures, such as vessels one spot wide, get a low value even when they are clear. So I used it to rank genes, not to compare structures of different shapes.

### Data and ethics

The data in this project come from human donors. The public datasets were collected with the donors' consent, and their use is governed by the providers' terms. When you use public data:

- **Cite the source** of every dataset and the papers that describe it.
- **Follow the license** or terms of use.
- **Do not try to identify donors.** Genetic and clinical data can identify people, even without names.

---

## Hands-on

### Exercise 14.1: Sensitivity of the regions to the QC threshold

Rerun the pipeline from QC to clustering with three thresholds, and compare the clusters with your final regions.

```python
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score

from spatialproj.io import load_config
from spatialproj.qc import add_qc_metrics, qc_pass_mask

cfg = load_config()
PROCESSED = cfg["paths"]["processed_dir"]
SEED = cfg["project"]["seed"]
final = sc.read_h5ad(PROCESSED / "03_clusters.h5ad")


def pipeline(min_counts):
    adata = sc.read_h5ad(PROCESSED / "00_raw.h5ad")
    add_qc_metrics(adata)
    adata = adata[qc_pass_mask(adata, min_counts, cfg["qc"]["max_pct_mt"])].copy()
    sc.pp.filter_genes(adata, min_cells=cfg["qc"]["min_cells_per_gene"])
    sc.pp.normalize_total(adata, target_sum=cfg["normalization"]["target_sum"])
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=cfg["normalization"]["n_top_genes"])
    sc.pp.pca(adata, n_comps=cfg["clustering"]["n_pcs_compute"], random_state=SEED)
    sc.pp.neighbors(adata, n_neighbors=cfg["clustering"]["n_neighbors"],
                    n_pcs=cfg["clustering"]["n_pcs"], random_state=SEED)
    sc.tl.leiden(adata, resolution=cfg["clustering"]["resolution"], flavor="igraph",
                 n_iterations=2, directed=False, random_state=SEED)
    return adata


rows = []
for threshold in [3000, 5000, 7000]:
    ad = pipeline(threshold)
    shared = ad.obs_names.intersection(final.obs_names)
    ari = adjusted_rand_score(final.obs.loc[shared, "region"], ad.obs.loc[shared, "leiden"])
    rows.append({"min_counts": threshold, "spots": ad.n_obs,
                 "clusters": ad.obs["leiden"].nunique(), "ARI vs final": round(ari, 3)})
pd.DataFrame(rows)
```

The ARI is computed only on spots that are present in both results. The function repeats notebooks 02 and 03, with every setting from `config.yaml` except the threshold.

**Questions:**
1. Does the threshold of 5,000 give an ARI of 1.0? It should, because it repeats your analysis exactly.
2. How much do the clusters change with 3,000 or 7,000? Is the region annotation robust to this choice?

### Exercise 14.2: Observation, interpretation, or overclaim?

Classify each statement as an **observation** (O), a reasonable **interpretation** (I), or an **overclaim** (X) for this project. Answers are at the end of the chapter.

1. "Cluster 0 has the highest expression of `IGKC`, `IGHG1`, and `JCHAIN`."
2. "Cluster 0 corresponds to the medulla, where plasma cells gather."
3. "Plasma cells in human lymph nodes always gather in the medulla."
4. "The interferon-high region shows that this donor had a viral infection."
5. "`B_IFN` has the highest Moran's I of all cell types (0.87)."
6. "The interferon-high region is consistent with a local immune response at the time of tissue collection."
7. "Because `CCL21` is a top spatially variable gene, CCL21 causes T cells to stay in the T-cell zone."
8. "The T-cell zone and the B-cell follicles touch less often than expected under random label permutations (z = −24)."

### Exercise 14.3: A spatial figure with a scale bar

```python
import matplotlib.pyplot as plt
import squidpy as sq

adata = sc.read_h5ad(PROCESSED / "03_clusters.h5ad")
library_id = list(adata.uns["spatial"])[0]
sf = adata.uns["spatial"][library_id]["scalefactors"]
um_per_px = 55 / sf["spot_diameter_fullres"]

sq.pl.spatial_scatter(adata, color="region", figsize=(8, 8), title="Tissue regions")
ax = plt.gca()

bar_um = 500
bar_px = bar_um / um_per_px * sf["tissue_hires_scalef"]   # length in hires image pixels
x0, x1 = ax.get_xlim()
y0, y1 = ax.get_ylim()
x_start = x0 + 0.05 * (x1 - x0)
y_pos = y0 - 0.05 * (y0 - y1)
ax.plot([x_start, x_start + bar_px], [y_pos, y_pos], color="black", lw=4)
ax.text(x_start + bar_px / 2, y_pos - 0.02 * (y0 - y1), f"{bar_um} µm", ha="center", va="bottom")
plt.show()
```

Squidpy plots the spots on the `hires` image, so the bar length is converted from micrometres to full-resolution pixels and then to `hires` pixels (Chapter 5, Section 5.6). The y-axis of an image runs downwards, so `y0` is the bottom edge.

**Questions:**
1. How many follicles fit along the 500 µm bar? Estimate the typical follicle diameter.
2. Write a complete legend for this figure, following the rules in Section 14.6.

### Exercise 14.4: Read a paper with the checklist

Open the cell2location paper (Kleshchevnikov et al., 2022, *Nature Biotechnology*). Find the part that analyses human lymph node Visium data.

1. Fill in the checklist from Section 14.7 for this part of the paper.
2. For one figure about the lymph node, write its main point in one sentence.
3. Which validation did the authors use? Is it independent of the method they test?
4. Compare their lymph node results with yours. Name one agreement and one difference.

### Exercise 14.5: Your own presentation

1. Write your 30-second summary in your own words. Read it aloud and time it.
2. Write answers to three of the interview questions in Section 14.8, in your own words.
3. Add one question that you think an interviewer might ask about your project, and answer it.

---

## Self-check

1. What is the difference between an observation and an interpretation?
2. Which kind of claim can a one-sample spatial study support?
3. Give four possible explanations for a correlation between two cell types.
4. What is triangulation? Name the independent lines of evidence for your regions.
5. What is the difference between a positive and a negative control? Give one example of each from this booklet.
6. What is a sensitivity analysis, and what does a robust result look like?
7. Describe the garden of forking paths, and how your project protected against it.
8. Name the three parts of a strong limitation.
9. Why does a spatial map need a scale bar?
10. In which order should you read a paper, and why?
11. Why is protein staining a stronger validation than a second analysis of the same RNA data?

---

## Key terms

| Term | Definition |
|---|---|
| Observation | What the data show, stated with numbers |
| Interpretation | What an observation means, based on prior knowledge |
| Claim | General statement beyond one dataset |
| Descriptive / comparative / causal question | What is there / how groups differ / what causes what |
| Confounding | A third factor that causes two observed variables |
| Triangulation | Supporting a conclusion with independent lines of evidence |
| Control | Test with a known correct answer |
| Positive / negative control | Test that should / should not give a result |
| Sensitivity analysis | Repeating an analysis with other reasonable choices |
| Robust | Unchanged across reasonable analysis choices |
| Garden of forking paths | False positives from trying many analysis choices and reporting the best |
| p-hacking | Choosing analyses to reach small p-values |
| Confirmation bias | Favouring evidence that fits expectations |
| Cherry-picking | Showing only the most convincing examples |
| Scale bar | Bar of known length on an image or map |
| Colour-blind-safe palette | Colours that people with colour vision deficiency can tell apart |
| Figure legend | Text that explains a figure: content, units, sample size, method |
| Abstract | One-paragraph summary of a paper |
| Supplementary material | Extra figures, tables, and methods published with a paper |
| Independent validation | Confirmation with a different measurement or dataset |
| Immunohistochemistry (IHC) / immunofluorescence (IF) | Staining proteins in tissue with antibodies, visible by colour / by fluorescence |

---

## Further reading

- Gelman A., Loken E. The statistical crisis in science. *American Scientist* 102, 460–465 (2014). Explains the garden of forking paths.
- Rougier N. P., Droettboom M., Bourne P. E. Ten simple rules for better figures. *PLOS Computational Biology* 10, e1003833 (2014).
- Crameri F., Shephard G. E., Heron P. J. The misuse of colour in science communication. *Nature Communications* 11, 5444 (2020).
- Keshav S. How to read a paper. *ACM SIGCOMM Computer Communication Review* 37, 83–84 (2007). The three-pass reading method.

---

## Answers to Exercise 14.2

1. **O.** A direct statement about the data.
2. **I.** Based on known plasma-cell markers and anatomy. Supported by cell2location and the H&E image.
3. **X.** One sample cannot show what is always true in human lymph nodes.
4. **X.** The data show an interferon response, but not its cause. A virus is one possibility among several.
5. **O.** A direct statement with a number.
6. **I.** A careful interpretation with the word "consistent".
7. **X.** Spatial variability does not show causation. The role of CCL21 is known from experiments in other studies, not from these data.
8. **O.** A direct statement of a test result, with its comparison and its number.

---

## Answers to the self-check

1. An observation states what the data show, with numbers. An interpretation explains what the observation means, using prior knowledge.
2. Descriptive claims about this sample.
3. A causes B, B causes A, a third factor causes both, or chance.
4. Supporting a conclusion with several independent lines of evidence. For the regions: spatial coherence without using location, agreement with the H&E image, agreement with cell2location using an external reference, and markers that match anatomy.
5. A positive control should give a result, for example known follicles found by spatial methods. A negative control should give none, for example shuffled labels that produce almost no markers.
6. Repeating the analysis with other reasonable choices and checking whether the conclusion changes. A robust result stays the same across these choices.
7. Trying many analysis choices and reporting only the most interesting result, which produces false positives. The project chose its settings for stated reasons, recorded them in `config.yaml`, and tested several choices in sensitivity analyses.
8. The limitation, its consequence for the results, and the response or the solution.
9. Without it, the reader cannot judge the size of structures or the distances between them.
10. Abstract, figures with legends, results, methods, discussion. Most evidence is in the figures, and each pass shows whether the next one is needed.
11. It uses a different measurement, so its errors are independent of the RNA data. A second analysis of the same data shares the same technical biases.