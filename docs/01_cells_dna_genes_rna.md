# Chapter 1 · Cells, DNA, genes, and RNA

**What you will learn**

- What a cell is, and why different cells in the same body do different jobs.
- How DNA stores genes, and how a gene becomes RNA and then protein.
- What "gene expression" means, and why we measure RNA.
- How genes are named, and why this matters for data analysis.
- How all of this appears inside the lymph node dataset of this project.

**Where this appears in the project:** every notebook. The count matrix in notebook 01 is a table of RNA molecules per gene. Gene names, mitochondrial genes, and ribosomal genes appear in notebooks 01–03.

---

## 1.1 The cell

A **cell** is the smallest unit of life. A human body contains roughly 30–40 trillion cells.

Each cell has an outer **membrane**. The membrane is a thin layer of fat molecules. It separates the inside of the cell from its surroundings.

Inside the membrane, most human cells have:

- a **nucleus**: a compartment that holds the cell's DNA.
- **cytoplasm**: the fluid and structures between the nucleus and the membrane. Proteins are built here.
- **mitochondria**: small compartments that produce most of the cell's chemical energy. A cell has hundreds to thousands of them.

Cells are small. A typical human cell is about 10–20 µm wide. One **micrometre (µm)** is one thousandth of a millimetre. This size matters in Chapter 5: one Visium spot is 55 µm wide, so it covers several cells.

### Cell types

The body has hundreds of **cell types**. A cell type is a group of cells with the same structure and the same job. Examples from this project:

- **B cells** produce antibodies.
- **T cells** detect and kill infected cells, or help other immune cells.
- **Endothelial cells** form the inner wall of blood and lymphatic vessels.
- **Fibroblasts** produce the fibres that hold tissue together.

Chapter 2 explains the immune cell types in detail.

A **tissue** is a group of cells that work together, for example lymph node tissue or muscle tissue. An **organ** is a structure made of several tissues, for example a lymph node or the liver.

---

## 1.2 DNA and the genome

### What DNA is

**DNA (deoxyribonucleic acid)** is a long molecule that stores the instructions a cell uses to build its proteins.

DNA is a chain of small units called **nucleotides**. Each nucleotide contains one of four **bases**:

| Base | Letter |
|---|---|
| Adenine | A |
| Cytosine | C |
| Guanine | G |
| Thymine | T |

The order of the bases is the **DNA sequence**, for example `ATGGCTTCA...`. The information is in this order.

DNA has two strands. The bases on one strand pair with the bases on the other strand by fixed rules: A pairs with T, and C pairs with G. So if you know one strand, you know the other. Each pair is called a **base pair (bp)**.

### The genome

The **genome** is the complete DNA of an organism. The human genome has about 3.1 billion base pairs.

In the nucleus, the DNA is split into 46 pieces called **chromosomes**: 23 from the mother and 23 from the father.

**Almost every cell in the body has the same genome.** A B cell and a skin cell from the same person carry the same DNA sequence. This fact is central to everything in this booklet. Section 1.6 explains why cells with the same DNA can still be so different.

### Mitochondrial DNA

Mitochondria have their own small genome, separate from the DNA in the nucleus. Human mitochondrial DNA has 16,569 base pairs and 37 genes. 13 of these genes code for proteins. All 13 proteins are parts of the energy production system of the mitochondrion.

These 13 genes appear in your data with the prefix `MT-`, for example `MT-CO1` and `MT-ND3`. You used them in notebook 02 for quality control. Chapter 8 explains why.

---

## 1.3 Genes

A **gene** is a section of DNA that contains the instructions for one functional product. In most cases, the product is a protein.

The human genome has about 20,000 **protein-coding genes**. It also has tens of thousands of genes that produce RNA molecules but no protein (Section 1.7).

Protein-coding genes make up only about 1–2% of the genome. The rest of the DNA includes **regulatory regions**, which control when a gene is used, and long stretches whose function is still partly unknown.

### Structure of a gene

A protein-coding gene has two kinds of segments:

- **Exons:** segments whose sequence ends up in the final RNA.
- **Introns:** segments between the exons. They are removed before the RNA is used (Section 1.4).

In front of each gene is a **promoter**. A promoter is a DNA region where transcription of the gene starts (Section 1.4).

---

## 1.4 From DNA to RNA: transcription

### What RNA is

**RNA (ribonucleic acid)** is a molecule similar to DNA, with three differences:

1. RNA usually has one strand, not two.
2. RNA uses the base **uracil (U)** instead of thymine (T).
3. RNA is much shorter. A typical RNA molecule has a few thousand bases. A chromosome has tens to hundreds of millions.

### Transcription

**Transcription** is the process that copies a gene's DNA sequence into an RNA molecule. An enzyme called **RNA polymerase** binds to the promoter. It then moves along the gene and builds an RNA strand with the matching sequence.

An **enzyme** is a protein that speeds up a specific chemical reaction.

### Processing of messenger RNA

The RNA copy of a protein-coding gene is called **messenger RNA (mRNA)**. Before it leaves the nucleus, three changes happen:

1. **Splicing:** the introns are cut out, and the exons are joined together.
2. **5′ cap:** a special chemical group is added to the start of the RNA. It protects the RNA and helps the cell use it.
3. **Poly(A) tail:** a chain of 50–250 adenine bases (`AAAA...`) is added to the end of the RNA.

The **poly(A) tail is very important for this booklet.** Most transcriptomics methods, including Visium, catch RNA molecules by their poly(A) tail. Chapters 3 and 5 explain how. This also means these methods mainly measure mRNA and other RNAs with a poly(A) tail.

After processing, the mRNA moves from the nucleus to the cytoplasm.

### RNA does not last long

An mRNA molecule exists for minutes to hours, then the cell breaks it down. So the RNA in a cell shows what the cell is doing **now**. This is why measuring RNA tells us about a cell's current state.

---

## 1.5 From RNA to protein: translation

**Translation** is the process that builds a protein from an mRNA.

A **protein** is a chain of small molecules called **amino acids**. There are 20 kinds of amino acids. The order of the amino acids determines the protein's shape and function.

The mRNA sequence is read in groups of three bases. Each group of three is a **codon**. Each codon specifies one amino acid, or the signal to stop. For example, the codon `AUG` specifies the amino acid methionine and also marks the start of a protein.

Translation takes place on **ribosomes**. A ribosome is a large complex made of about 80 proteins and a few RNA molecules. It reads the mRNA codon by codon and joins the amino acids in the correct order.

The proteins of the ribosome are encoded by the **ribosomal protein genes**. Their names start with `RPS` (proteins of the small ribosome subunit) or `RPL` (large subunit). You computed `pct_counts_ribo` from these genes in notebook 02. Every cell needs ribosomes, so these genes are expressed at high levels in almost all cells.

### The central dogma

The flow of information from DNA to RNA to protein is called the **central dogma of molecular biology**:

```mermaid
flowchart LR
    DNA["DNA<br/>(gene in the nucleus)"] -->|transcription| RNA["mRNA"]
    RNA -->|translation| P["Protein"]
```

---

## 1.6 Gene expression: why cells are different

### Definition

**Gene expression** is the process by which a cell uses a gene to produce RNA and, for protein-coding genes, protein.

When a gene is transcribed often, we say it is **highly expressed**. When it is not transcribed at all, it is **not expressed**.

### Same DNA, different expression

All cells in a body have the same genome. But each cell type expresses a **different set of genes**:

- A B cell expresses `MS4A1` and `CD19`. These genes code for proteins on the B cell surface.
- A T cell expresses `CD3E`. It codes for part of the T cell receptor complex.
- A plasma cell, which is a B cell specialized in antibody production, expresses the antibody genes `IGKC` and `IGHG1` at extremely high levels.

The pattern of expressed genes defines what a cell is and what it does. **This is the reason why gene expression measurements can identify cell types.** In notebook 03, you used this idea to name clusters with marker genes.

### How a cell controls expression

Cells control expression mainly at the transcription step. **Transcription factors** are proteins that bind to DNA near a gene. Some transcription factors increase transcription of the gene. Others decrease it.

Each cell type has its own combination of active transcription factors. For example, `BCL6` is a transcription factor that is active in germinal centre B cells. You saw it in the dot plot of notebook 03.

Signals from outside the cell also change expression. For example, when a cell detects a virus, it activates **interferon-stimulated genes** like `ISG15` and `MX1`. In notebook 03, one region of the lymph node had high expression of these genes.

### Two groups of genes

- **Housekeeping genes** are expressed in almost all cells, because every cell needs them. Examples: `ACTB` (a structural protein), `GAPDH` (an energy metabolism enzyme), and the ribosomal protein genes.
- **Cell-type-specific genes** are expressed only in one or a few cell types. Examples: `MS4A1` (B cells), `CD3E` (T cells), `CR2` (follicular dendritic cells).

Cell-type-specific genes are the most useful for identifying cell types. These are the **marker genes** of Chapter 10.

---

## 1.7 Types of RNA genes

Not all genes code for proteins. A **non-coding gene** produces an RNA that functions directly, without translation. The main groups:

| RNA type | Function | Appears in Visium data? |
|---|---|---|
| **mRNA** | Carries the sequence for building a protein | Yes, the main signal |
| **Long non-coding RNA (lncRNA)** | Longer than 200 bases, not translated. Many help regulate gene expression. | Yes, if it has a poly(A) tail |
| **Ribosomal RNA (rRNA)** | Structural part of the ribosome | Mostly no: it has no poly(A) tail |
| **Transfer RNA (tRNA)** | Brings amino acids to the ribosome during translation | No: too short, no poly(A) tail |
| **Mitochondrial mRNA** | Carries the sequences of the 13 mitochondrial proteins | Yes: genes with the `MT-` prefix |

Many lncRNA genes have names that start with `LINC`, for example `LINC00926`. This gene was a top marker of cluster 7 in notebook 03.

This table explains a detail of your data. The 10x Genomics gene list used for this dataset contains **36,601 genes**. This is much more than the 20,000 protein-coding genes. The difference is mostly lncRNA genes.

---

## 1.8 Gene names and gene IDs

Every gene has two kinds of names. This difference causes many errors in data analysis.

**Gene symbol.** A short name, for example `MS4A1` or `CD3E`. The HGNC (HUGO Gene Nomenclature Committee) assigns official symbols for human genes. Symbols are easy to read. But they have two problems:

1. **Symbols change.** When scientists learn more about a gene, the HGNC sometimes gives it a new symbol. Older datasets keep the old symbol.
2. **Symbols are not always unique in a dataset.** Two different gene entries can have the same symbol.

**Ensembl ID.** A stable identifier from the Ensembl database, for example `ENSG00000156738` for `MS4A1`. Human gene IDs start with `ENSG`. An Ensembl ID does not change when the symbol changes.

This is why the project uses both:

- In notebook 01, `adata.var_names_make_unique()` fixed duplicate symbols.
- In notebook 04, the Visium data and the single-cell reference were matched by **Ensembl ID**, not by symbol. 10,039 genes matched.

**Rule:** use symbols for reading and plotting. Use Ensembl IDs for matching datasets.

---

## 1.9 What transcriptomics measures

The **transcriptome** is the complete set of RNA molecules in a cell or a tissue sample at one moment. **Transcriptomics** is the measurement of the transcriptome.

A typical human cell contains a few hundred thousand mRNA molecules. Highly expressed genes have thousands of copies. Many genes have only a few copies, or none.

In this project, the basic measurement is a **count**: the number of RNA molecules detected for each gene in each spot. Chapter 3 explains how these counts are produced. For now, three properties are important:

1. **A count covers only part of the RNA.** The technology catches only a fraction of the RNA molecules in a cell, often 10–30% or less. So a count of 0 does not prove that the gene is not expressed.
2. **RNA level is not the same as protein level.** A gene can have a lot of RNA but little protein, or the opposite. Transcriptomics measures RNA only.
3. **A measurement shows one moment in time.** RNA changes within hours. The data show the tissue at the moment it was frozen.

**Spatial transcriptomics** adds one more piece of information: **where** in the tissue each RNA molecule came from. Chapter 5 explains how.

---

## Hands-on

Use a scratch notebook in the project (for example `notebooks/scratch.ipynb`). Start it with `uv run jupyter lab` from the repository root.

### Setup

```python
import numpy as np
import scanpy as sc

from spatialproj.io import load_config

cfg = load_config()
adata = sc.read_h5ad(cfg["paths"]["processed_dir"] / "00_raw.h5ad")
adata
```

### Exercise 1.1: Symbols and Ensembl IDs

Find the Ensembl IDs of a few marker genes.

```python
adata.var.loc[["MS4A1", "CD3E", "CR2", "ACTB"], ["gene_ids"]]
```

**Question:** Look up `ENSG00000156738` on the Ensembl website (ensembl.org). Which gene is it?

### Exercise 1.2: Gene groups in the dataset

Count how many genes belong to each group from Sections 1.2, 1.5, and 1.7.

```python
names = adata.var_names

groups = {
    "Mitochondrial (MT-)": names.str.startswith("MT-"),
    "Ribosomal protein (RPS/RPL)": names.str.startswith(("RPS", "RPL")),
    "lncRNA named LINC...": names.str.startswith("LINC"),
    "Immunoglobulin (IGH/IGK/IGL)": names.str.startswith(("IGH", "IGK", "IGL")),
}

for group, mask in groups.items():
    print(f"{group}: {mask.sum()} genes")
print(f"All genes: {adata.n_vars:,}")
```

**Questions:**
1. How many mitochondrial genes are there? Does the number match Section 1.2?
2. The ribosome has about 80 proteins. Is your count larger? If yes, why? (Hint: print the names with `print(list(names[groups["Ribosomal protein (RPS/RPL)"]]))`. Some genes share the prefix but are not ribosome proteins. For example, `RPS6KA1` codes for a **kinase**, an enzyme that adds phosphate groups to other proteins. Its name means "ribosomal protein S6 kinase", because it acts on the ribosomal protein RPS6.)

### Exercise 1.3: Housekeeping genes and cell-type-specific genes

Compare a housekeeping gene with cell-type-specific genes. For each gene, compute the fraction of spots where it was detected, and its total count.

```python
genes = ["ACTB", "GAPDH", "MS4A1", "CD3E", "CR2", "IGKC"]

for g in genes:
    x = adata[:, g].X.toarray().ravel()
    print(f"{g:6s}  detected in {np.mean(x > 0):6.1%} of spots   total counts: {x.sum():>10,.0f}")
```

**Questions:**
1. Which genes are detected in almost all spots? Does this match Section 1.6?
2. `IGKC` has the highest total count of these genes. Which cell type causes this? (Hint: Section 1.6, plasma cells.)
3. `CD3E` is a T-cell marker, and T cells are common in lymph nodes. Why is its total count still low? (Hint: Section 1.9, point 1.)

### Exercise 1.4: Duplicate symbols

In notebook 01, duplicate symbols were made unique by adding `-1` to the second copy. Find these genes.

```python
symbols = set(adata.var_names)
renamed = [g for g in adata.var_names if g.endswith("-1") and g[:-2] in symbols]
print(renamed)
```

We check `g[:-2] in symbols` because some real gene symbols end in `-1`, for example `NKX2-1`. Only names whose base form also exists are renamed duplicates.

**Question:** Pick one of these genes. Compare the Ensembl IDs of the two copies with `adata.var.loc[[name, name + "-1"], "gene_ids"]`. Are they the same gene?

---

## Self-check

1. A B cell and a T cell from the same person have the same DNA. Why do they express different genes?
2. What are the three processing steps of mRNA, and which one matters for capturing RNA in Visium?
3. Why does the RNA in a tissue reflect what cells are doing now, more than the DNA does?
4. Why do we match datasets by Ensembl ID and not by gene symbol?
5. A spot has 0 counts for `CD3E`. Can you conclude that there are no T cells in that spot? Why or why not?
6. Why are ribosomal protein genes expressed in almost every cell?
7. What kind of gene is `LINC00926`, and does it code for a protein?

---

## Key terms

| Term | Definition |
|---|---|
| Cell type | A group of cells with the same structure and job |
| DNA | Double-stranded molecule that stores genetic information as a sequence of A, C, G, T |
| Genome | The complete DNA of an organism |
| Gene | A section of DNA with instructions for one functional product |
| Exon / intron | Gene segments that are kept / removed during splicing |
| RNA | Single-stranded molecule similar to DNA, with U instead of T |
| mRNA | Messenger RNA: the RNA copy of a protein-coding gene |
| Transcription | Copying a gene's DNA into RNA |
| Translation | Building a protein from an mRNA on a ribosome |
| Poly(A) tail | Chain of adenine bases at the end of most mRNAs; used to capture RNA |
| Gene expression | The use of a gene to produce RNA and protein |
| Transcription factor | A protein that binds DNA and increases or decreases transcription |
| Housekeeping gene | A gene expressed in almost all cells |
| Marker gene | A gene expressed mainly in one cell type or region |
| lncRNA | Long non-coding RNA: longer than 200 bases, not translated |
| Gene symbol | Short, readable gene name; can change |
| Ensembl ID | Stable gene identifier, for example `ENSG00000156738` |
| Transcriptome | All RNA molecules in a cell or sample at one moment |
| Count | Number of RNA molecules detected for one gene in one spot or cell |

---

## Further reading

- Alberts B. et al. *Molecular Biology of the Cell.* Chapters 1, 4, and 6 cover cells, DNA, and gene expression. The 4th edition is free on the NCBI Bookshelf.
- Alberts B. et al. *Essential Cell Biology.* A shorter textbook for beginners. Chapters 5–8 cover the same topics.

---

## Answers to the self-check

1. Each cell type has a different combination of active transcription factors and receives different external signals. So each cell type transcribes a different set of genes from the same DNA.
2. Splicing, adding the 5′ cap, and adding the poly(A) tail. The poly(A) tail matters, because Visium captures RNA by binding to it.
3. DNA is almost the same in every cell and does not change with the cell's activity. mRNA exists for minutes to hours and is produced when the cell uses a gene, so it shows current activity.
4. Symbols can change over time and can be duplicated within a dataset. Ensembl IDs are stable and unique.
5. No. The technology detects only a fraction of the RNA molecules. A low-expressed gene like `CD3E` often gets 0 counts even when T cells are present. This is why notebook 04 uses many genes per cell type instead of one marker.
6. Every cell builds proteins, and protein building needs ribosomes. So every cell needs ribosomal proteins.
7. A long non-coding RNA (lncRNA). It does not code for a protein.