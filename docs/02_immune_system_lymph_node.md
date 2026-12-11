# Chapter 2 · The immune system and the lymph node

**What you will learn**

- What the immune system does, and the difference between innate and adaptive immunity.
- The main immune cell types, and the 34 cell types in the cell2location reference.
- How B cells make antibodies, and how antibody genes appear in the data.
- What T cells do, and the main T-cell subtypes.
- The anatomy of a lymph node: capsule, sinuses, cortex, paracortex, and medulla.
- How cells find their correct region, and what happens inside a germinal centre.

**Where this appears in the project:** the region names in notebook 03, the cell types in notebook 04, and the interpretation of notebooks 05 and 06.

---

## 2.1 What the immune system does

The **immune system** is the set of cells, tissues, and molecules that protect the body against infection and damage.

A **pathogen** is an organism that causes disease. Examples are viruses, bacteria, fungi, and parasites.

An **antigen** is any molecule that the immune system can recognize. Most antigens are parts of proteins, for example a piece of a virus surface protein.

The immune system has three main tasks:

1. **Detect** pathogens and damaged cells.
2. **Remove** them.
3. **Remember** them, so that a second infection with the same pathogen is removed faster. This is called **immunological memory**. Vaccines work by creating this memory without a real infection.

---

## 2.2 Innate and adaptive immunity

The immune system has two parts. They work together.

| | Innate immunity | Adaptive immunity |
|---|---|---|
| Speed | Minutes to hours | Days to weeks at first contact |
| Recognition | General patterns shared by many pathogens | One specific antigen per cell |
| Memory | No | Yes |
| Main cells | Macrophages, monocytes, dendritic cells, neutrophils, NK cells, mast cells | B cells and T cells |

**Innate immunity** reacts fast. Its cells recognize molecular patterns that many pathogens share, for example parts of bacterial cell walls.

**Adaptive immunity** reacts slower, but it is highly specific. Each B cell and each T cell carries a receptor that recognizes **one** antigen. The body has millions of B and T cells with different receptors. When a pathogen enters, the few cells whose receptor matches its antigen are selected. They then divide many times. This process is called **clonal expansion**. A **clone** is a group of cells that descend from one cell and carry the same receptor.

**Lymph nodes are where adaptive immune responses start.** This is why they contain so many B and T cells.

---

## 2.3 Immune cell types

All immune cells are **leukocytes** (white blood cells). They develop in the **bone marrow** from **hematopoietic stem cells**. A stem cell is a cell that can divide and develop into several cell types.

Leukocytes form two lineages. A **lineage** is a group of cell types that develop from the same precursor cell.

```mermaid
flowchart TD
    HSC["Hematopoietic stem cell<br/>(bone marrow)"] --> L["Lymphoid lineage"]
    HSC --> M["Myeloid lineage"]
    L --> B["B cells"]
    L --> T["T cells"]
    L --> NK["NK cells and ILCs"]
    M --> Mo["Monocytes"]
    Mo --> Mac["Macrophages"]
    M --> DC["Dendritic cells"]
    M --> Mast["Mast cells"]
```

### Lymphoid cells

- **B cells:** produce antibodies (Section 2.4).
- **T cells:** kill infected cells or coordinate other immune cells (Section 2.5).
- **NK cells (natural killer cells):** kill infected cells and tumour cells without prior antigen-specific activation. They belong to innate immunity.
- **ILCs (innate lymphoid cells):** related to NK cells. They release signalling molecules early in an immune response.

### Myeloid cells

- **Monocytes:** circulate in the blood. They enter tissues and develop into macrophages.
- **Macrophages:** large cells that **phagocytose** pathogens and dead cells. To phagocytose means to take a particle into the cell and digest it. In lymph nodes, macrophages line the sinuses and catch particles in the lymph fluid. The reference names `Macrophages_M1` and `Macrophages_M2` use an older two-group system. **M1** macrophages promote inflammation. **M2** macrophages support tissue repair. Real macrophages show many states between these two groups, so treat the labels as approximate.
- **Dendritic cells (DCs):** collect antigens in tissues, travel to lymph nodes, and present the antigens to T cells (Section 2.6).
- **Mast cells:** release **histamine** and other molecules that cause inflammation. Inflammation is the local response to infection or damage: blood vessels widen, fluid and immune cells enter the tissue.

### Stromal cells

**Stromal cells** are the non-immune cells that build the structure of an organ. In the lymph node, they include:

- **Fibroblastic reticular cells (FRCs):** form a network of fibres in the T-cell zone. They produce the chemokines CCL19 and CCL21 (Section 2.9).
- **Follicular dendritic cells (FDCs):** stromal cells in B-cell follicles. They hold antigens on their surface for B cells. Despite the name, FDCs are **not** related to the dendritic cells of the myeloid lineage.
- **Endothelial cells:** form the inner wall of blood vessels and lymphatic vessels.
- **Vascular smooth muscle cells (VSMCs):** form the muscle layer in the walls of blood vessels.

### The 34 cell types of the cell2location reference

The reference in notebook 04 has 34 cell types. You can now place each of them:

| Group | Reference names |
|---|---|
| B cells | `B_naive`, `B_mem`, `B_activated`, `B_preGC`, `B_Cycling`, `B_GC_DZ`, `B_GC_LZ`, `B_GC_prePB`, `B_plasma`, `B_IFN` |
| CD4+ T cells | `T_CD4+`, `T_CD4+_naive`, `T_CD4+_TfH`, `T_CD4+_TfH_GC`, `T_Treg`, `T_TfR` |
| CD8+ T cells | `T_CD8+_naive`, `T_CD8+_cytotoxic`, `T_CD8+_CD161+` |
| Other T cells | `T_TIM3+`, `NKT` |
| NK and ILC | `NK`, `ILC` |
| Myeloid | `Monocytes`, `Macrophages_M1`, `Macrophages_M2`, `DC_cDC1`, `DC_cDC2`, `DC_pDC`, `DC_CCR7+`, `Mast` |
| Stromal | `FDC`, `Endo`, `VSMC` |

The following sections explain most of these names.

---

## 2.4 B cells and antibodies

### Antibodies

An **antibody** is a Y-shaped protein that binds one specific antigen. Antibodies circulate in blood and lymph. When they bind a pathogen, they block it and mark it for destruction by other immune cells.

Each antibody has four protein chains:

- two identical **heavy chains**, encoded by genes starting with `IGH`.
- two identical **light chains**, of one of two kinds: **kappa** (`IGK` genes) or **lambda** (`IGL` genes).

Each chain has two parts:

- A **variable region** at the tip of the Y. It binds the antigen. Its sequence differs between B-cell clones.
- A **constant region**. It is the same for all antibodies of one class.

### Antibody classes

The constant region of the heavy chain sets the antibody **class** (also called **isotype**). Each class has its own gene:

| Class | Gene | Main role |
|---|---|---|
| IgM | `IGHM` | First class produced in a response; on naive B cells |
| IgD | `IGHD` | On naive B cells, together with IgM |
| IgG | `IGHG1`, `IGHG2`, `IGHG3`, `IGHG4` | Main class in blood; long-term protection |
| IgA | `IGHA1`, `IGHA2` | Protects mucosal surfaces, for example the gut |
| IgE | `IGHE` | Responses to parasites; allergies |

The kappa light chain constant region is encoded by `IGKC`. This gene was the top spatially variable gene in notebook 05.

### The life of a B cell

1. A **naive B cell** has never met its antigen. It carries its antibody on its surface as a receptor, the **B-cell receptor (BCR)**. Naive B cells express IgM and IgD. They live in B-cell follicles.
2. When the BCR binds its antigen, the B cell becomes an **activated B cell**.
3. Many activated B cells enter a **germinal centre** (Section 2.10). There, they improve their antibody.
4. They leave as one of two cell types:
   - **Plasma cells** produce and secrete very large amounts of antibody. In lymph nodes, they gather in the medulla. A plasma cell devotes a large part of its mRNA to antibody genes. This is why `IGKC`, `IGHG1`, and `JCHAIN` dominated the medulla region in your data. `JCHAIN` codes for a small protein that joins IgM and IgA molecules into larger complexes.
   - **Memory B cells** live for years. They react fast if the same antigen appears again.

During this process, B cells can change their antibody class, for example from IgM to IgG. This is called **class switching**. It keeps the variable region, so the antigen specificity stays the same.

---

## 2.5 T cells

### The T-cell receptor

Each T cell carries a **T-cell receptor (TCR)**. Like the BCR, it recognizes one specific antigen. Most TCRs consist of an alpha and a beta chain. The gene `TRAC` encodes the constant region of the alpha chain. It was a top marker of the T-cell zone in notebook 03.

The TCR works together with the **CD3** protein complex, which passes the signal into the cell. `CD3E` encodes one CD3 protein. It is present on all T cells.

**CD** stands for **cluster of differentiation**. It is a naming system for proteins on the cell surface, for example CD3, CD4, CD8, CD19. Many marker genes have CD names.

Unlike a BCR, a TCR does not bind free antigens. It only binds an antigen fragment that another cell presents on its surface (Section 2.6).

### Main T-cell types

| Type | Key genes | Function | Reference names |
|---|---|---|---|
| **CD4+ helper T cells** | `CD4` | Coordinate other immune cells with signalling molecules | `T_CD4+` |
| **CD8+ cytotoxic T cells** | `CD8A`, `GZMB`, `PRF1` | Kill infected cells and tumour cells | `T_CD8+_cytotoxic` |
| **T follicular helper cells (Tfh)** | `CXCR5`, `BCL6`, `PDCD1` | Help B cells in follicles and germinal centres | `T_CD4+_TfH`, `T_CD4+_TfH_GC` |
| **Regulatory T cells (Treg)** | `FOXP3` | Suppress immune responses and prevent attacks on the body's own cells | `T_Treg` |
| **T follicular regulatory cells (Tfr)** | `FOXP3`, `CXCR5` | Regulate the germinal centre reaction | `T_TfR` |

"CD4+" means that the cell has the CD4 protein on its surface. "CD8+" means it has CD8.

**Naive T cells** have not yet met their antigen. They circulate between blood and lymph nodes and wait in the T-cell zone. This is why `T_CD4+_naive` and `T_CD8+_naive` were the main cell types of the T-cell zone in notebook 04b.

---

## 2.6 Antigen presentation

T cells need another cell to show them the antigen. This is called **antigen presentation**.

Cells present antigen fragments on **MHC proteins** (major histocompatibility complex). In humans, the MHC genes are called **HLA genes** (human leukocyte antigen), for example `HLA-A` and `HLA-DRA`.

There are two MHC classes:

- **MHC class I** is on almost all cells. It presents fragments of proteins made inside the cell. **CD8+ T cells** recognize MHC class I. So if a virus infects a cell, viral fragments appear on MHC class I, and CD8+ T cells can kill the cell.
- **MHC class II** is mainly on **antigen-presenting cells**: dendritic cells, macrophages, and B cells. It presents fragments of proteins the cell has taken up from outside. **CD4+ T cells** recognize MHC class II.

**Dendritic cells** are the most important antigen-presenting cells for starting a response:

1. In a tissue, for example the skin, they take up antigens.
2. They become activated and express the receptor **CCR7**.
3. CCR7 guides them through lymphatic vessels to the T-cell zone of a lymph node (Section 2.9).
4. There, they present the antigen to naive T cells.

This explains the reference type `DC_CCR7+`, and why it was highest in the T-cell zone in notebook 04b. The other DC types are `DC_cDC1` and `DC_cDC2` (two kinds of **conventional DCs**, which mainly present to CD8+ and CD4+ T cells, respectively) and `DC_pDC` (**plasmacytoid DCs**, which produce large amounts of interferon during viral infections).

---

## 2.7 The lymphatic system

**Lymph** is a clear fluid. It forms when fluid from the blood leaves small blood vessels and enters the tissue. Lymph collects in **lymphatic vessels**, which return it to the blood near the heart.

**Lymph nodes** sit along the lymphatic vessels. The human body has several hundred of them. Most are bean-shaped and between a few millimetres and about 2 cm long. They are found, for example, in the neck, the armpits, the groin, and around the intestines.

Lymph nodes filter the lymph. Lymph from a tissue carries antigens and dendritic cells from that tissue. So each lymph node monitors the tissue it drains. If you have a throat infection, the lymph nodes in your neck often swell. This is the clonal expansion of B and T cells (Section 2.2).

Lymph flows through a node in one direction:

```mermaid
flowchart LR
    A["Afferent lymphatic vessels<br/>(several, enter at the surface)"] --> S["Subcapsular sinus"]
    S --> C["Cortical sinuses"]
    C --> M["Medullary sinuses"]
    M --> E["Efferent lymphatic vessel<br/>(one, leaves at the hilum)"]
```

- **Afferent** means "carrying towards". **Efferent** means "carrying away".
- The **hilum** is a small indentation on one side of the node. Blood vessels enter and leave here, and the efferent lymphatic vessel leaves here.

Lymphocytes enter the node mainly from the **blood**, not from the lymph. They leave the blood through special small vessels in the T-cell zone, called **high endothelial venules (HEVs)**.

---

## 2.8 Anatomy of a lymph node

A lymph node has an outer part and an inner part:

| Region | Location | Main cells | Function |
|---|---|---|---|
| **Capsule** | Outer layer | Fibroblasts | Connective tissue that surrounds the node |
| **Subcapsular sinus** | Directly under the capsule | Macrophages, lymphatic endothelial cells | First channel for incoming lymph |
| **Cortex** | Outer part, under the capsule | B cells, FDCs | Contains the **B-cell follicles** |
| **Paracortex** (T-cell zone) | Deeper, between cortex and medulla | T cells, dendritic cells, FRCs | Antigen presentation to T cells |
| **Medulla** | Inner part, near the hilum | Plasma cells, macrophages | **Medullary cords** (strands of plasma cells) alternate with **medullary sinuses** (lymph channels) |
| **Trabeculae** | Extend from the capsule into the node | Fibroblasts, blood vessels | Support structure |

**Connective tissue** is tissue that supports and connects other tissues. It consists mainly of fibres, such as collagen, and of fibroblasts that produce them.

**Lymphatic endothelial cells** line the sinuses. They express `LYVE1` and `STAB1`. Sinus macrophages express `MARCO`. You saw all three genes as markers of the "Sinuses" region in notebook 03.

### B-cell follicles

A **follicle** is a round cluster of B cells in the cortex.

- A **primary follicle** contains mostly resting naive B cells and an FDC network.
- A **secondary follicle** contains a **germinal centre** in the middle (Section 2.10). The ring of naive B cells around it is called the **mantle zone**.

### Matching the project regions to anatomy

| Region in notebook 03 | Anatomical structure |
|---|---|
| Germinal centres | Germinal centres of secondary follicles |
| B-cell follicles | Mantle zones and primary follicles |
| T-cell zone | Paracortex |
| Interferon-high T zone | A part of the paracortex with an active interferon response (Section 2.11) |
| B/T boundary | The border between follicles and paracortex |
| Medulla (plasma cells) | Medullary cords |
| Sinuses | Subcapsular, cortical, and medullary sinuses |
| Stroma / capsule | Capsule, trabeculae, and connective tissue around large vessels |

The neighbourhood results of notebook 06 follow this anatomy. Medullary cords and medullary sinuses alternate, so "Medulla" and "Sinuses" touched more often than chance. Follicles sit in the cortex under the capsule, so "B-cell follicles" touched "Stroma / capsule".

---

## 2.9 How cells find their region: chemokines

A lymph node has no walls between its regions. Still, B cells stay in follicles and T cells stay in the paracortex. The reason is **chemokines**.

A **chemokine** is a small secreted protein that attracts cells. A cell moves towards a higher chemokine concentration if it has the matching **chemokine receptor** on its surface. This directed movement is called **chemotaxis**.

The two most important chemokine systems in the lymph node:

| Chemokine (gene) | Produced by | Receptor (gene) | Cells attracted | Target region |
|---|---|---|---|---|
| CXCL13 (`CXCL13`) | FDCs and follicular stromal cells | CXCR5 (`CXCR5`) | B cells, Tfh cells | B-cell follicles |
| CCL19, CCL21 (`CCL19`, `CCL21`) | FRCs in the T-cell zone | CCR7 (`CCR7`) | Naive T cells, activated DCs | T-cell zone |

Chemokine names have a pattern. "CXC" and "CC" describe the protein structure. "L" means **ligand**: the molecule that binds the receptor. "R" means **receptor**.

These two systems explain three results of your project:

1. `CXCL13` and `CCL21` were among the top spatially variable genes in notebook 05. They mark the two compartments.
2. The T-cell zone and the B-cell follicles avoided each other in notebook 06 (z = −24). Each cell type follows its own chemokine.
3. Tfh cells express CXCR5. So they enter follicles, where they help B cells. This is why `T_CD4+_TfH_GC` was in the germinal centre niche.

---

## 2.10 The germinal centre reaction

A **germinal centre (GC)** is a structure that forms inside a follicle during an immune response. Its purpose is to produce B cells with antibodies that bind the antigen more strongly. Binding strength is called **affinity**.

A germinal centre has two zones:

```mermaid
flowchart LR
    DZ["Dark zone<br/>B cells divide fast<br/>and mutate their antibody genes"] -->|move| LZ["Light zone<br/>B cells test their antibody<br/>on antigen held by FDCs"]
    LZ -->|"selected by Tfh cells:<br/>return for more rounds"| DZ
    LZ -->|"selected: leave"| OUT["Plasma cells<br/>Memory B cells"]
    LZ -->|"not selected"| DIE["Cell death<br/>(removed by macrophages)"]
```

**Dark zone.** B cells divide very fast. While they divide, the enzyme **AID** introduces random mutations into the variable regions of their antibody genes. This is called **somatic hypermutation**. AID is encoded by the gene `AICDA`. AID also causes class switching (Section 2.4). Each B cell now has a slightly different antibody.

**Light zone.** B cells test their new antibody. FDCs hold the antigen on their surface. B cells with higher affinity bind more antigen. They present it to **Tfh cells**, which then send survival signals to the best B cells.

**Outcome.** Selected B cells either return to the dark zone for more rounds or leave as plasma cells or memory B cells. B cells that are not selected die. Special macrophages, called **tingible body macrophages**, remove the dead cells.

**Markers you saw in notebook 03:**

| Gene | Meaning |
|---|---|
| `MKI67` | Encodes a protein present only in dividing cells. A general marker of cell division. |
| `AICDA` | Encodes AID; active in GC B cells |
| `BCL6` | Transcription factor required for GC B cells and Tfh cells |
| `MEF2B` | Transcription factor active in GC B cells |
| `CR2`, `FDCSP` | FDC markers |

**The reference types** `B_GC_DZ` (dark zone), `B_GC_LZ` (light zone), `B_Cycling` (dividing B cells), and `B_GC_prePB` (GC B cells that start to become plasma cells) all describe stages of this cycle. They were all highest in the "Germinal centres" region in notebook 04b.

---

## 2.11 Interferons

**Interferons** are signalling proteins that cells release when they detect a virus. They are named for their ability to "interfere" with virus replication.

When a cell receives an interferon signal, it activates hundreds of **interferon-stimulated genes (ISGs)**. Their proteins block different steps of virus replication. Common ISGs are `ISG15`, `MX1`, `IFI6`, `IFIT1`, and `OAS1`.

Plasmacytoid DCs (`DC_pDC`) are the main producers of type I interferon during viral infections.

In your data, one connected T-zone region had high ISG expression, and the reference type `B_IFN` (B cells with an interferon response) mapped to it. A local interferon response suggests that this part of the node was responding to a viral infection or another immune signal when the tissue was collected. With one sample and no clinical information, the cause cannot be determined.

---

## Hands-on

Use your scratch notebook. These exercises use `03_clusters.h5ad`, which contains normalized expression in `.X` and the region labels, and `04_c2l.h5ad`, which also contains the cell-type abundances.

### Setup

```python
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

import pandas as pd
import scanpy as sc
import squidpy as sq

from spatialproj.io import load_config

cfg = load_config()
adata = sc.read_h5ad(cfg["paths"]["processed_dir"] / "04_c2l.h5ad")
```

### Exercise 2.1: Antibody classes on the tissue

Naive B cells express IgM and IgD (`IGHM`, `IGHD`). Plasma cells mostly express class-switched antibodies, such as IgG (`IGHG1`).

**Before you run the code, predict:** where will `IGHD` be high, and where will `IGHG1` be high? Use Sections 2.4 and 2.8.

```python
sq.pl.spatial_scatter(adata, color=["IGHD", "IGHM", "IGHG1", "IGHA1"], ncols=2, cmap="viridis")
```

**Questions:**
1. Does `IGHD` follow the B-cell follicles or the medulla?
2. `IGHM` is expressed by naive B cells and by some plasma cells. Does its pattern look like a mix of the other two?

### Exercise 2.2: Chemokines and their receptors

Compare each chemokine with its receptor, per region.

```python
genes = {
    "Follicle system": ["CXCL13", "CXCR5"],
    "T-zone system": ["CCL19", "CCL21", "CCR7"],
}
sc.pl.dotplot(adata, genes, groupby="region", standard_scale="var")
```

**Questions:**
1. In which region is `CXCL13` highest? In which region is `CCL21` highest?
2. `CXCR5` should be high where B cells are. Is it high in both "Germinal centres" and "B-cell follicles"?
3. `CCR7` is expressed by naive T cells and also by naive B cells. Does this explain why it is not limited to the T-cell zone?

### Exercise 2.3: The germinal centre zones

Check whether the dark-zone and light-zone cell types sit in the same spots.

```python
gc_types = ["B_GC_DZ", "B_GC_LZ", "B_Cycling", "FDC", "T_CD4+_TfH_GC"]
sq.pl.spatial_scatter(adata, color=gc_types, ncols=3, cmap="magma")

print(adata.obs[gc_types].corr(method="spearman").round(2))
```

**Questions:**
1. Do `B_GC_DZ` and `B_GC_LZ` appear in the same follicles?
2. A Visium spot is 55 µm wide. A germinal centre is a few hundred µm wide. Can Visium separate the dark zone from the light zone inside one germinal centre? Explain with these two numbers.

### Exercise 2.4: Lineage composition per region

Group the 34 cell types into lineages (Section 2.3), then compute the share of each lineage per region.

```python
lineages = {
    "B cells": ["B_naive", "B_mem", "B_activated", "B_preGC", "B_Cycling",
                "B_GC_DZ", "B_GC_LZ", "B_GC_prePB", "B_plasma", "B_IFN"],
    "T cells": ["T_CD4+", "T_CD4+_naive", "T_CD4+_TfH", "T_CD4+_TfH_GC", "T_Treg",
                "T_TfR", "T_CD8+_naive", "T_CD8+_cytotoxic", "T_CD8+_CD161+",
                "T_TIM3+", "NKT"],
    "NK and ILC": ["NK", "ILC"],
    "Myeloid": ["Monocytes", "Macrophages_M1", "Macrophages_M2", "DC_cDC1",
                "DC_cDC2", "DC_pDC", "DC_CCR7+", "Mast"],
    "Stromal": ["FDC", "Endo", "VSMC"],
}

lineage_abund = pd.DataFrame(
    {name: adata.obs[types].sum(axis=1) for name, types in lineages.items()}
)
lineage_abund["region"] = adata.obs["region"]

per_region = lineage_abund.groupby("region", observed=True).mean()
shares = per_region.div(per_region.sum(axis=1), axis=0)
shares.round(2)
```

**Questions:**
1. Which region has the highest share of B cells? Which has the highest share of T cells?
2. The "Stroma / capsule" region should be rich in fibroblasts. Is the "Stromal" share high there? If not, look at the stromal types in the reference (Section 2.3). Which important stromal cell types are missing from the reference? (Hint: fibroblasts and FRCs.)

---

## Self-check

1. What is the difference between an antigen and an antibody?
2. Name two differences between innate and adaptive immunity.
3. Why do plasma cells dominate the expression of `IGKC` and `IGHG1`?
4. Which cells present antigens on MHC class I, and which T cells recognize them?
5. Why do B cells stay in follicles and naive T cells stay in the paracortex?
6. What happens in the dark zone and in the light zone of a germinal centre?
7. Why do the regions "Medulla" and "Sinuses" touch each other more often than expected by chance?
8. Follicular dendritic cells and dendritic cells have similar names. Are they related?

---

## Key terms

| Term | Definition |
|---|---|
| Immune system | Cells, tissues, and molecules that protect the body against infection and damage |
| Pathogen | An organism that causes disease |
| Antigen | A molecule that the immune system can recognize |
| Innate immunity | Fast, general immune response without memory |
| Adaptive immunity | Slower, antigen-specific immune response with memory |
| Clonal expansion | Repeated division of a B or T cell after it recognizes its antigen |
| Leukocyte | White blood cell; any immune cell |
| Lineage | A group of cell types that develop from the same precursor cell |
| Phagocytosis | Taking a particle into a cell and digesting it |
| Stromal cell | A non-immune cell that builds the structure of an organ |
| Antibody | Y-shaped protein that binds one specific antigen |
| Heavy chain / light chain | The two kinds of protein chains in an antibody (`IGH`; `IGK` or `IGL` genes) |
| Isotype (antibody class) | IgM, IgD, IgG, IgA, or IgE; set by the heavy-chain constant region |
| Class switching | Change of a B cell's antibody class, keeping its antigen specificity |
| Plasma cell | B cell specialized in secreting large amounts of antibody |
| Memory B cell | Long-lived B cell that reacts fast to a known antigen |
| B-cell receptor (BCR) / T-cell receptor (TCR) | Antigen receptors on B and T cells |
| CD (cluster of differentiation) | Naming system for cell surface proteins |
| Tfh cell | T follicular helper cell; helps B cells in germinal centres |
| Treg | Regulatory T cell; suppresses immune responses |
| MHC / HLA | Proteins that present antigen fragments to T cells; HLA in humans |
| Antigen presentation | Display of antigen fragments on MHC proteins for T cells |
| Lymph | Fluid that collects in lymphatic vessels |
| Afferent / efferent | Carrying towards / carrying away |
| Hilum | Indentation where vessels enter and leave a lymph node |
| High endothelial venule (HEV) | Small blood vessel where lymphocytes enter a lymph node |
| Cortex / paracortex / medulla | Outer B-cell zone / middle T-cell zone / inner zone of a lymph node |
| Sinus | Channel in a lymph node that carries lymph |
| Follicle | Round cluster of B cells in the cortex |
| Mantle zone | Ring of naive B cells around a germinal centre |
| Germinal centre | Structure in a follicle where B cells improve their antibodies |
| Somatic hypermutation | Random mutation of antibody genes in germinal centre B cells |
| Affinity | Strength of binding between an antibody and its antigen |
| Chemokine | Small secreted protein that attracts cells with the matching receptor |
| Chemotaxis | Directed cell movement towards a higher chemokine concentration |
| Interferon | Signalling protein released after virus detection |
| Interferon-stimulated gene (ISG) | Gene activated by interferon signalling |
| FDC | Follicular dendritic cell; stromal cell that holds antigen for B cells |
| FRC | Fibroblastic reticular cell; stromal cell of the T-cell zone that produces CCL19 and CCL21 |

---

## Further reading

- Murphy K., Weaver C. *Janeway's Immunobiology.* The standard immunology textbook. Chapter 1 gives an overview of the immune system. The chapters on B-cell and T-cell responses cover Sections 2.4–2.10 in depth.
- Abbas A. K., Lichtman A. H., Pillai S. *Basic Immunology.* A shorter introduction for beginners.
- Victora G. D., Nussenzweig M. C. Germinal centers. *Annual Review of Immunology* 40, 413–442 (2022). A review article on the germinal centre reaction.

---

## Answers to the self-check

1. An antigen is a molecule that the immune system recognizes, for example a piece of a virus protein. An antibody is a protein made by B cells that binds a specific antigen.
2. Innate immunity is fast and recognizes general patterns; adaptive immunity is slower and recognizes one specific antigen per cell. Adaptive immunity has memory; innate immunity does not.
3. Plasma cells secrete very large amounts of antibody, so a large part of their mRNA comes from antibody genes. `IGKC` encodes the kappa light chain constant region, and `IGHG1` encodes the IgG1 heavy chain constant region.
4. Almost all cells present on MHC class I. CD8+ T cells recognize MHC class I.
5. B cells express CXCR5 and follow CXCL13, which follicular cells produce. Naive T cells express CCR7 and follow CCL19 and CCL21, which FRCs in the T-cell zone produce.
6. In the dark zone, B cells divide fast and AID mutates their antibody genes. In the light zone, B cells test their antibody on antigen held by FDCs, and Tfh cells select the B cells with the highest affinity.
7. In the medulla, medullary cords (with plasma cells) and medullary sinuses (lymph channels) alternate. So spots of the two regions lie next to each other.
8. No. FDCs are stromal cells. Dendritic cells are myeloid immune cells. They share part of a name only because both have long thin extensions.