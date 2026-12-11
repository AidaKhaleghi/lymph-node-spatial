# Chapter 3 · RNA sequencing: reads, UMIs, and the count matrix

**What you will learn**

- How RNA molecules in a tissue become text files on a computer.
- What reverse transcription, PCR, and a sequencing library are.
- How an Illumina sequencer reads DNA, and what a FASTQ file contains.
- How reads are assigned to genes with a reference genome.
- What barcodes and UMIs are, and how they turn reads into molecule counts.
- The main statistical properties of count data.

**Where this appears in the project:** the count matrix in `.X` of every notebook, `total_counts` and `n_genes_by_counts` in notebook 02, and the raw counts used by cell2location in notebook 04.

---

## 3.1 Overview

Chapter 1 ended with this question: how do we count the RNA molecules of each gene? The answer is **RNA sequencing (RNA-seq)**. RNA-seq determines the base sequences of many RNA molecules and then identifies the gene of each molecule.

The full process has a laboratory part and a computational part:

```mermaid
flowchart TD
    subgraph Lab["Laboratory"]
        A["RNA in cells"] --> B["Reverse transcription<br/>RNA → cDNA"]
        B --> C["Amplification (PCR)<br/>many copies"]
        C --> D["Library preparation<br/>fragments + adapters"]
        D --> E["Sequencing<br/>FASTQ files"]
    end
    subgraph Comp["Computation"]
        E --> F["Alignment<br/>reads → genome positions"]
        F --> G["Gene assignment<br/>reads → genes"]
        G --> H["UMI counting<br/>reads → molecules"]
        H --> I["Count matrix<br/>genes × cells or spots"]
    end
```

For Visium data, 10x Genomics provides the software **Space Ranger**. It runs all computational steps and produces the count matrix. The dataset in this project was already processed with Space Ranger. Still, you need to understand each step, because each step affects the numbers in your matrix.

---

## 3.2 Reverse transcription: from RNA to cDNA

Sequencers read DNA, not RNA. Also, RNA breaks down easily, while DNA is stable. So the first step converts RNA into DNA.

**Reverse transcription** builds a DNA strand with the sequence that matches an RNA molecule. The enzyme that does this is **reverse transcriptase**. The DNA product is called **complementary DNA (cDNA)**. "Complementary" means that its bases pair with the bases of the RNA (A with U, C with G).

An enzyme needs a starting point to build a new strand. This starting point is a short single-stranded DNA piece called a **primer**. A primer binds to a matching sequence on the RNA.

To catch mRNA, most methods use an **oligo-dT primer**. "Oligo" means a short chain, and "dT" means thymine nucleotides. So an oligo-dT primer is a chain of T bases, for example 30 Ts. T pairs with A, so the primer binds the **poly(A) tail** of mRNA (Chapter 1, Section 1.4).

This has two consequences:

1. RNAs without a poly(A) tail, such as most ribosomal RNA and transfer RNA, are mostly not captured.
2. Reverse transcription starts at the end of the RNA, at the poly(A) tail. So the sequenced part of each molecule is near this end. The poly(A) end is called the **3′ end** of the RNA. Methods that read near this end are called **3′ methods**. Visium (the version used in this project) is a 3′ method.

The fraction of RNA molecules in a sample that the method actually converts and detects is the **capture efficiency**. It is often only 10–30%, or less. This is the main reason for the many zeros in the data (Section 3.10).

---

## 3.3 Amplification: PCR

One cell contains only picograms of RNA. A **picogram** is one trillionth of a gram. This is far too little for a sequencer. So the cDNA is copied many times.

**PCR (polymerase chain reaction)** is a method that copies a DNA sequence. It repeats three steps in **cycles**:

1. **Denaturation:** heat separates the two DNA strands.
2. **Annealing:** the temperature drops, and primers bind to each single strand.
3. **Extension:** an enzyme called **DNA polymerase** builds a new strand from each primer.

Each cycle roughly doubles the number of copies. After 20 cycles, one molecule becomes about one million copies (2²⁰ ≈ 1,000,000).

PCR creates two problems for counting:

1. **Duplicates.** After PCR, one original RNA molecule appears as many identical reads. If we count reads, a gene with one molecule copied 1,000 times looks like a gene with 1,000 molecules.
2. **Amplification bias.** Some sequences copy more efficiently than others. So the number of copies per original molecule varies.

**UMIs** (Section 3.8) solve both problems.

---

## 3.4 The sequencing library

A **sequencing library** is the final collection of DNA fragments that goes into the sequencer. To prepare it:

1. The amplified cDNA is cut into shorter **fragments**, because sequencers read only a few hundred bases per molecule.
2. **Adapters** are attached to the ends of each fragment. An adapter is a short, known DNA sequence. It lets the fragment bind to the sequencer and provides a binding site for the sequencing primer.
3. A **sample index** may be added. This is a short sequence that identifies the sample. It lets several samples be sequenced together and separated afterwards.

---

## 3.5 Sequencing

### How an Illumina sequencer works

Most RNA-seq data, including Visium data, is produced on **Illumina** sequencers. They use a method called **sequencing by synthesis**:

1. The library fragments bind to a glass surface called a **flow cell**.
2. Each fragment is copied in place into a small group of identical copies, called a **cluster**. A cluster gives a strong enough signal to detect.
3. In each **cycle**, the sequencer adds the four nucleotides. Each kind carries a different fluorescent label. A **fluorescent** molecule emits light of a specific colour when light shines on it.
4. In each cluster, the polymerase adds exactly one matching nucleotide to the growing strand. A chemical block stops it after one nucleotide.
5. A camera records the colour of each cluster. The colour shows which base was added.
6. The label and the block are removed. The next cycle begins.

One cycle reads one base. So 100 cycles read 100 bases. A modern sequencer reads hundreds of millions to billions of clusters in parallel.

### Reads

A **read** is the base sequence that the sequencer reports for one fragment.

In **paired-end sequencing**, each fragment is read from both ends. This gives two reads per fragment: **Read 1** and **Read 2**. In 10x methods, the two reads carry different information (Section 3.8):

- **Read 1** contains the barcode and the UMI.
- **Read 2** contains the cDNA sequence, which identifies the gene.

**Sequencing depth** is the number of reads per sample, per cell, or per spot. 10x Genomics recommends at least 50,000 reads per Visium spot.

### Quality scores

The sequencer is not perfect. For each base, it reports a **quality score (Q)**. This is a **Phred score**, defined as:

$$Q = -10 \cdot \log_{10}(p)$$

where *p* is the probability that the base is wrong. So:

| Q | Error probability | Accuracy |
|---|---|---|
| 10 | 1 in 10 | 90% |
| 20 | 1 in 100 | 99% |
| 30 | 1 in 1,000 | 99.9% |
| 40 | 1 in 10,000 | 99.99% |

Q30 is the common threshold for a good base.

### The FASTQ format

Sequencers write reads into **FASTQ files**. Each read takes four lines:

```
@SPOT_001 read 1
ACGTTGCAAGCT
+
IIIIIHHG?5+#
```

1. A line starting with `@`: the read name.
2. The base sequence.
3. A line starting with `+`: a separator.
4. The quality string: one character per base.

Each quality character encodes a number. To get Q, take the character's ASCII code and subtract 33. **ASCII** is a standard that gives each text character a number. For example, `I` has ASCII code 73, so Q = 73 − 33 = 40. In the example, the quality falls towards the end of the read, from Q40 (`I`) to Q2 (`#`). This drop is typical for Illumina reads.

FASTQ files are large. One Visium sample produces tens to hundreds of gigabytes. This is why projects usually start from the count matrix, as this project did.

---

## 3.6 Bulk, single-cell, and spatial RNA-seq

RNA-seq exists in three main forms. They differ in **where each read comes from**:

| Method | One measurement represents | Main strength | Main limitation |
|---|---|---|---|
| **Bulk RNA-seq** | The whole sample: millions of cells mixed together | Simple, cheap, sensitive | Averages over all cell types |
| **Single-cell RNA-seq** | One cell | Shows each cell type separately | Cells are removed from the tissue, so their location is lost |
| **Spatial transcriptomics** | One location in a tissue section | Keeps the location | Often several cells per location (Visium), or fewer genes (imaging methods) |

Single-cell RNA-seq is explained in Chapter 4, and spatial transcriptomics in Chapter 5. In this project, the two are combined: the single-cell reference identifies cell types, and Visium shows where they are.

---

## 3.7 From reads to genes: alignment

A read is only a sequence of letters, for example 90 bases of Read 2. To know which gene it came from, we compare it with the human genome.

### The reference genome and the annotation

A **reference genome** is a complete, standard DNA sequence of a species. The current human reference genome is **GRCh38** (Genome Reference Consortium human build 38).

A **gene annotation** is a file that lists the position of every gene on the reference genome: where each gene starts and ends, and where its exons are. Common sources are **Ensembl** and **GENCODE**. The annotation file format is called **GTF** (gene transfer format).

The 10x reference used for this dataset combines GRCh38 with a filtered GENCODE annotation. It contains the 36,601 genes you saw in notebook 01.

### Alignment

**Alignment** (also called **mapping**) finds the position in the reference genome where a read's sequence matches. The program that does this is an **aligner**. Space Ranger uses the aligner **STAR**.

Alignment must handle three problems:

1. **Sequencing errors and genetic differences.** A read can differ from the reference at a few positions. Aligners allow a small number of mismatches.
2. **Splicing.** An mRNA has no introns, but the genome does (Chapter 1, Section 1.3). So a read that covers two exons matches two separate places in the genome. An aligner that handles this is **splice-aware**. STAR is splice-aware.
3. **Multi-mapping reads.** Some reads match several genome positions equally well, for example in genes with very similar copies. These reads cannot be assigned to one gene. Space Ranger discards them.

### Assigning reads to genes

After alignment, each read has a genome position. The annotation shows which gene lies at that position. Space Ranger then assigns the read to that gene. Reads that fall outside all genes, or that overlap two genes, are not counted.

---

## 3.8 Barcodes and UMIs

### Barcodes

In single-cell and spatial methods, all cells or spots are sequenced together. So each read needs a label that shows its origin.

A **barcode** is a short DNA sequence attached to every cDNA molecule from the same cell or spot. All molecules from one spot carry the same barcode. Molecules from different spots carry different barcodes. After sequencing, the software groups reads by barcode.

In Visium, each spot has its own **spatial barcode** of 16 bases. Space Ranger knows the position of every barcode on the slide. So each read can be placed at its spot position. Chapter 5 explains how the barcodes get onto the slide.

The rows of your `adata.obs` table are named by these barcodes, for example `AAACAAGTATCTCCCA-1`.

### UMIs

A **UMI (unique molecular identifier)** is a short random DNA sequence attached to each RNA molecule **before** PCR. In Visium, the UMI has 12 bases. With 4 possible bases at each of 12 positions, there are 4¹² ≈ 16.8 million different UMIs.

Two molecules of the same gene in the same spot almost always get different UMIs. But all PCR copies of one molecule carry the **same** UMI. So:

- Reads with the **same barcode, same gene, and same UMI** are PCR copies of one molecule. They count as **1**.
- Reads with the **same barcode and gene, but different UMIs** come from different molecules. They count separately.

**Example.** Spot `AAAC` has six reads of gene `CD3E`:

| Read | Barcode | UMI | Gene |
|---|---|---|---|
| 1 | AAAC | GATTACAGATTA | CD3E |
| 2 | AAAC | GATTACAGATTA | CD3E |
| 3 | AAAC | GATTACAGATTA | CD3E |
| 4 | AAAC | CCGTAATTGCAA | CD3E |
| 5 | AAAC | CCGTAATTGCAA | CD3E |
| 6 | AAAC | TTTGCACGATCC | CD3E |

There are 6 reads but only 3 different UMIs. So the count for `CD3E` in spot `AAAC` is **3**.

This step is called **UMI deduplication**. It removes the PCR duplicates and most of the amplification bias. After it, a count represents molecules, not reads. This is why your counts are called **UMI counts**.

### Sequencing saturation

**Sequencing saturation** is the fraction of reads that are PCR duplicates of an already seen molecule. With more sequencing, more reads repeat molecules that were already seen, and saturation rises. At high saturation, extra sequencing finds few new molecules. Space Ranger reports this value for each sample.

---

## 3.9 The count matrix

The final product is the **count matrix**. It has one row per spot (or cell) and one column per gene. Each entry is the number of UMIs for that gene in that spot.

In your AnnData object, the count matrix is in `.X` (notebooks 01–02) and later in `.layers["counts"]`.

| | MS4A1 | CD3E | CR2 | … |
|---|---|---|---|---|
| AAACAAGTATCTCCCA-1 | 12 | 0 | 3 | … |
| AAACAATCTACTAGCA-1 | 2 | 1 | 0 | … |
| … | … | … | … | … |

(The numbers in this table are for illustration only.)

### Two important definitions

- **Library size** (in Scanpy: `total_counts`) is the sum of all UMI counts in one spot. It shows how many molecules were detected there. In your data, the median was about 20,000.
- **Genes detected** (in Scanpy: `n_genes_by_counts`) is the number of genes with at least one count in a spot.

Do not confuse library size with sequencing depth. **Sequencing depth counts reads. Library size counts molecules (UMIs).** Because of duplicates, a spot with 50,000 reads may have only 20,000 UMIs.

### Filtered and raw matrices

Space Ranger writes two matrices:

- The **raw matrix** contains all barcodes on the slide, including spots outside the tissue.
- The **filtered matrix** contains only spots that lie on the tissue.

Squidpy downloaded the filtered matrix. This is why all spots in your data had `in_tissue = 1`.

### File formats

Space Ranger saves count matrices in two formats:

- **HDF5 (`.h5`)**: one binary file. HDF5 is a file format for large numerical data. This is the format Squidpy downloaded.
- **MEX (Market Exchange)**: a folder with three files: `matrix.mtx` (the counts), `barcodes.tsv` (row names), and `features.tsv` (gene names and IDs).

---

## 3.10 Properties of count data

Count data has three properties that shape every later analysis step.

### 1. Sparsity

Most entries in the count matrix are 0. A matrix with mostly zeros is called **sparse**. The zeros have two causes:

- **Biological zeros:** the gene is not expressed in that spot.
- **Technical zeros:** the gene is expressed, but no molecule was captured, because of low capture efficiency (Section 3.2).

The data alone cannot tell these two apart for one entry.

To save memory, software stores only the non-zero entries and their positions. This is a **sparse matrix** format. Scanpy uses the **CSR** format (compressed sparse row) from the SciPy library.

### 2. Library size differences

Library size varies between spots, for example because of different cell density or different capture efficiency. A gene with 10 counts in a spot with 5,000 total counts is relatively more expressed than a gene with 10 counts in a spot with 50,000 total counts. **Normalization** corrects for this (Chapter 8).

### 3. Overdispersion

For random counting, a simple statistical model is the **Poisson distribution**. A **distribution** describes how often each possible value occurs. In a Poisson distribution, the **variance** equals the **mean**. The mean is the average value. The variance measures how far values spread around the mean.

Real gene counts vary more than this. Their variance is larger than their mean, especially for highly expressed genes. This is called **overdispersion**. It comes from real biological differences between spots, for example different cell-type mixtures, in addition to random sampling.

The **negative binomial distribution** is a count distribution with an extra parameter that allows variance larger than the mean. Many methods model counts with it. cell2location uses it in notebook 04. Chapter 11 explains it.

---

## Hands-on

Use your scratch notebook.

### Setup

```python
from collections import Counter

import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc

from spatialproj.io import load_config

cfg = load_config()
RAW = cfg["paths"]["raw_dir"]
adata = sc.read_h5ad(cfg["paths"]["processed_dir"] / "00_raw.h5ad")
```

### Exercise 3.1: The files from Space Ranger

List the downloaded files and their sizes.

```python
for path in sorted(RAW.rglob("*")):
    if path.is_file():
        print(f"{path.relative_to(RAW)}   {path.stat().st_size / 1e6:8.1f} MB")
```

**Questions:**
1. Which file is the count matrix? Which format is it (Section 3.9)?
2. The `spatial/` folder holds the images and positions. We look at it in Chapter 5.

### Exercise 3.2: Read a FASTQ record

Decode the quality string from Section 3.5.

```python
record = """@SPOT_001 read 1
ACGTTGCAAGCT
+
IIIIIHHG?5+#"""

name, seq, _, qual = record.splitlines()
q_scores = [ord(c) - 33 for c in qual]
error_prob = [10 ** (-q / 10) for q in q_scores]

for base, q, p in zip(seq, q_scores, error_prob):
    print(f"{base}  Q={q:2d}  error probability={p:.4f}")
```

`ord(c)` returns the ASCII code of a character.

**Question:** How many bases in this read pass the Q30 threshold?

### Exercise 3.3: UMI deduplication

Count molecules from the reads in the table of Section 3.8, plus reads from a second gene.

```python
reads = [
    ("AAAC", "GATTACAGATTA", "CD3E"),
    ("AAAC", "GATTACAGATTA", "CD3E"),
    ("AAAC", "GATTACAGATTA", "CD3E"),
    ("AAAC", "CCGTAATTGCAA", "CD3E"),
    ("AAAC", "CCGTAATTGCAA", "CD3E"),
    ("AAAC", "TTTGCACGATCC", "CD3E"),
    ("AAAC", "ACGTACGTACGT", "MS4A1"),
    ("GGTC", "GATTACAGATTA", "CD3E"),
]

read_counts = Counter((barcode, gene) for barcode, umi, gene in reads)
unique_molecules = set(reads)
umi_counts = Counter((barcode, gene) for barcode, umi, gene in unique_molecules)

print("Read counts:", dict(read_counts))
print("UMI counts: ", dict(umi_counts))
```

**Questions:**
1. What is the UMI count of `CD3E` in spot `AAAC`? Does it match Section 3.8?
2. Spot `GGTC` has a read with the same UMI as one in spot `AAAC`. Why is it still counted as a separate molecule?
3. What is the sequencing saturation of spot `AAAC` in this example? (Hint: duplicate reads divided by all reads.)

### Exercise 3.4: Sparsity

```python
X = adata.X
n_total = adata.n_obs * adata.n_vars
print(f"Matrix type: {type(X).__name__}")
print(f"Non-zero entries: {X.nnz:,} of {n_total:,} ({X.nnz / n_total:.1%})")

dense_mb = n_total * 4 / 1e6
sparse_mb = (X.data.nbytes + X.indices.nbytes + X.indptr.nbytes) / 1e6
print(f"Memory as dense matrix: {dense_mb:,.0f} MB")
print(f"Memory as sparse matrix: {sparse_mb:,.0f} MB")
```

The dense estimate assumes 4 bytes per entry (a 32-bit number).

**Questions:**
1. What fraction of the matrix is zero?
2. How much memory does the sparse format save?

### Exercise 3.5: Where do the counts go?

Some genes take a large share of all counts.

```python
sc.pl.highest_expr_genes(adata, n_top=20)
```

The plot shows, for each gene, the percentage of a spot's counts that comes from this gene, across all spots.

**Questions:**
1. Which gene groups from Chapters 1 and 2 dominate the top 20? (Hint: immunoglobulins, mitochondrial genes, ribosomal genes.)
2. Why can a few very highly expressed genes be a problem when we compare spots? (Hint: they change the library size.)

### Exercise 3.6: Overdispersion

Compare each gene's variance with its mean, and with the Poisson expectation (variance = mean).

```python
X = adata.X
mean = np.asarray(X.mean(axis=0)).ravel()
mean_sq = np.asarray(X.multiply(X).mean(axis=0)).ravel()
var = mean_sq - mean**2

keep = mean > 0
fig, ax = plt.subplots(figsize=(5, 5))
ax.scatter(mean[keep], var[keep], s=2, alpha=0.3)
lims = [mean[keep].min(), mean[keep].max()]
ax.plot(lims, lims, color="red", label="Poisson: variance = mean")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("Mean count per spot")
ax.set_ylabel("Variance")
ax.legend()
plt.show()
```

This code uses the formula variance = mean of squares − square of the mean. It works directly on the sparse matrix, without converting it to a dense one.

**Questions:**
1. At low means, are the points close to the red line?
2. At high means, are the points above or below the line? What does this show?

---

## Self-check

1. Why is RNA converted to cDNA before sequencing?
2. Why does Visium capture mainly mRNA and not ribosomal RNA?
3. What problem does PCR create for counting, and how do UMIs solve it?
4. What do Read 1 and Read 2 contain in a 10x experiment?
5. A base has quality score Q20. What is the probability that it is wrong?
6. What does a splice-aware aligner do, and why is it needed for RNA?
7. What is the difference between sequencing depth and library size?
8. Give two reasons why a count can be 0.
9. What is overdispersion, and which distribution is used to model it?

---

## Key terms

| Term | Definition |
|---|---|
| RNA sequencing (RNA-seq) | Determining the sequences of many RNA molecules to measure gene expression |
| Reverse transcription | Building a DNA strand from an RNA template |
| cDNA | Complementary DNA: the DNA copy of an RNA molecule |
| Primer | Short single-stranded DNA that gives an enzyme a starting point |
| Oligo-dT primer | Primer made of T bases; binds the poly(A) tail of mRNA |
| 3′ method | Sequencing method that reads near the poly(A) end of RNA |
| Capture efficiency | Fraction of RNA molecules that a method detects |
| PCR | Polymerase chain reaction: repeated cycles that copy DNA |
| Amplification bias | Unequal copying of different sequences during PCR |
| Sequencing library | Final collection of DNA fragments with adapters, ready for sequencing |
| Adapter | Known DNA sequence attached to fragment ends for sequencing |
| Sequencing by synthesis | Illumina method that reads one base per cycle with fluorescent nucleotides |
| Read | Base sequence reported for one fragment |
| Paired-end sequencing | Reading each fragment from both ends (Read 1, Read 2) |
| Sequencing depth | Number of reads per sample, cell, or spot |
| Phred quality score | Q = −10·log₁₀(p), where p is the probability of a wrong base |
| FASTQ | Text format for reads: name, sequence, separator, quality |
| Reference genome | Standard DNA sequence of a species, for example GRCh38 |
| Gene annotation (GTF) | File with the positions of genes and exons on the reference genome |
| Alignment (mapping) | Finding the genome position that matches a read |
| Splice-aware aligner | Aligner that can map reads across exon junctions |
| Multi-mapping read | Read that matches several genome positions equally well |
| Barcode | DNA sequence that labels all molecules from one cell or spot |
| UMI | Unique molecular identifier: random sequence that labels one original molecule |
| UMI deduplication | Counting unique UMIs instead of reads, to remove PCR duplicates |
| Sequencing saturation | Fraction of reads that are duplicates of already seen molecules |
| Count matrix | Table of UMI counts: spots or cells × genes |
| Library size | Total UMI count of one spot or cell (`total_counts`) |
| Space Ranger | 10x Genomics software that turns Visium FASTQ files into a count matrix |
| Sparse matrix | Matrix with mostly zeros, stored as non-zero entries and positions |
| Mean / variance | Average value / measure of spread around the average |
| Distribution | Description of how often each possible value occurs |
| Poisson distribution | Count distribution where variance equals mean |
| Overdispersion | Variance larger than the mean in count data |
| Negative binomial distribution | Count distribution that allows variance larger than the mean |

---

## Further reading

- Stark R., Grzelak M., Hadfield J. RNA sequencing: the teenage years. *Nature Reviews Genetics* 20, 631–656 (2019). A review of RNA-seq methods and their uses.
- Illumina's free online material "An Introduction to Next-Generation Sequencing Technology" explains sequencing by synthesis with figures.
- The 10x Genomics Space Ranger documentation describes each step of the Visium pipeline and the output files.

---

## Answers to the self-check

1. Sequencers read DNA, not RNA. Also, DNA is more stable than RNA.
2. Visium uses oligo-dT capture, which binds poly(A) tails. Most ribosomal RNA has no poly(A) tail.
3. PCR makes many copies of each molecule, so read counts overstate the number of molecules and vary with amplification efficiency. All copies of one molecule share the same UMI, so counting unique UMIs counts each original molecule once.
4. Read 1 contains the barcode and the UMI. Read 2 contains the cDNA sequence, which identifies the gene.
5. 1 in 100 (1%).
6. It maps reads across exon junctions, where the read matches two separate places in the genome. RNA has no introns, but the genome does, so reads from spliced mRNA span these junctions.
7. Sequencing depth is the number of reads. Library size is the number of unique molecules (UMIs). Library size is smaller, because several reads can come from one molecule.
8. The gene is not expressed in that spot (biological zero), or it is expressed but no molecule was captured (technical zero).
9. Overdispersion means the variance of counts is larger than their mean. The negative binomial distribution models it.