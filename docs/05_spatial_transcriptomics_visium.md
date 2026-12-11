# Chapter 5 · Spatial transcriptomics and the Visium platform

**What you will learn**

- What spatial transcriptomics measures, and why location matters.
- How a Visium slide is built, and how a spatial barcode records the position of each RNA molecule.
- The steps of a Visium experiment, from frozen tissue to a count matrix with coordinates.
- What the H&E image, the fiducial frame, and the scale factors are.
- How spatial information is stored in an AnnData object.
- The main limitations of Visium, and how newer platforms address them.

**Where this appears in the project:** the H&E image and spot coordinates in notebook 01, all `sq.pl.spatial_scatter` plots, the `in_tissue` column, and the spatial neighbour graph in notebook 05.

---

## 5.1 Why location matters

Chapter 4 showed that single-cell RNA-seq identifies cell types, but loses their location in the tissue (Section 4.2).

Location carries biological information. Three examples from the lymph node (Chapter 2):

1. **Function depends on location.** A B cell in a germinal centre and a B cell in the mantle zone are in different stages of an immune response.
2. **Cells act on their neighbours.** Tfh cells help B cells only when they touch them. FDCs show antigens only to the B cells next to them.
3. **Structure shows the state of the organ.** The number and size of germinal centres show how active an immune response is.

**Spatial transcriptomics** is the group of methods that measure gene expression and keep the position of each measurement in the tissue. Your project used it to answer a question that single-cell data cannot answer: which cell types sit next to each other.

---

## 5.2 Two families of methods

Spatial transcriptomics methods fall into two families. They differ in how they identify each RNA molecule.

| | Sequencing-based methods | Imaging-based methods |
|---|---|---|
| How RNA is identified | RNA is captured on a barcoded surface, then sequenced | RNA is detected in place with fluorescent probes, then imaged under a microscope |
| Genes measured | Usually the whole transcriptome | A selected **gene panel**: a predefined list of genes |
| Typical resolution | From multi-cell spots down to a few micrometres | Single molecules, below cell size |
| Examples | Visium, Visium HD, Slide-seq, Stereo-seq | MERFISH, Xenium, CosMx, seqFISH |

A **probe** is a short DNA or RNA strand designed to bind one specific target sequence. Imaging methods use probes that carry fluorescent labels, or that can be read by fluorescent labels in later steps.

**Resolution** is the smallest distance at which two points can still be told apart. A method with 55 µm resolution cannot separate two cells that are 10 µm apart.

Your project used **Visium**, the most widely used sequencing-based method. Sections 5.3–5.8 explain it in detail. Section 5.9 returns to the other platforms.

---

## 5.3 The Visium slide

### The capture area

A Visium slide is a glass slide with marked squares called **capture areas**. The version used in this project (Visium v1) has four capture areas per slide. Each capture area is 6.5 mm × 6.5 mm.

Each capture area contains about 5,000 **spots**. A spot is a small circle where capture oligos are attached to the glass:

- Each spot is **55 µm** in diameter.
- The distance between the centres of two neighbouring spots is **100 µm**.
- The spots sit on a **hexagonal grid**. In a hexagonal grid, each spot has six direct neighbours at equal distance. This is why you used `n_neighs=6` in notebook 05.

So there are gaps between the spots. The tissue in these gaps is not measured. Exercise 5.2 computes how much of the tissue the spots cover.

### The spot oligos

Each spot carries millions of oligos. Every oligo has four parts, similar to the oligos on a 10x gel bead (Chapter 4, Section 4.3):

```
[ partial Read 1 adapter ] [ spatial barcode ] [ UMI ] [ poly(dT) ]
```

- The **adapter** is used for sequencing.
- The **spatial barcode** is the same for all oligos in one spot and different between spots. 10x knows which barcode is at which position on the slide. This is how a sequence read is linked to a position.
- The **UMI** labels each captured molecule (Chapter 3, Section 3.8).
- The **poly(dT)** sequence binds the poly(A) tail of mRNA (Chapter 3, Section 3.2).

The main difference from single-cell methods: in a 10x droplet, a barcode identifies a **cell**. On a Visium slide, a barcode identifies a **position**.

### The fiducial frame

Each capture area is surrounded by a pattern of printed dots called the **fiducial frame**. "Fiducial" means "used as a fixed reference point". The fiducial frame is 8 mm × 8 mm.

The fiducial dots are visible in the microscope image. Space Ranger uses them to find the exact position of the capture area in the image. Then it knows where each spot lies relative to the tissue. You saw the fiducial dots as small circles around the border of the tissue image in notebook 01.

---

## 5.4 The Visium experiment

### Step 1: Tissue preparation

Visium v1 needs **fresh-frozen tissue**. The tissue is frozen quickly after collection, to stop RNA from breaking down.

The frozen tissue is embedded in **OCT**, a gel that holds the tissue during cutting and freezes solid. Then a **cryostat** cuts it into thin sections. A cryostat is a cutting instrument that works at low temperature. A typical section is 10 µm thick, which is about the thickness of one cell layer.

### Step 2: Placing, fixing, and staining

The section is placed on a capture area. It is then:

1. **Fixed** with methanol. Fixation stops all biological processes and keeps the tissue structure in place.
2. **Stained** with H&E (Section 5.5).
3. **Imaged** with a microscope. This produces the tissue image in your data.

### Step 3: Permeabilization and capture

**Permeabilization** makes the cell membranes porous with enzymes, so that the mRNA can leave the cells. The mRNA moves down from the tissue onto the slide surface. There, its poly(A) tail binds the poly(dT) sequence of the oligos in the spot below it.

The permeabilization time is a trade-off. Too short, and little RNA leaves the cells. Too long, and the RNA spreads sideways to neighbouring spots. Scientists determine the best time for each tissue type in a separate **tissue optimization** experiment.

### Step 4: Reverse transcription on the slide

Reverse transcription happens directly on the slide (Chapter 3, Section 3.2). Each new cDNA molecule now contains the spatial barcode and the UMI of the oligo that captured it.

### Step 5: Library preparation and sequencing

The cDNA is released from the slide and pooled. Library preparation and sequencing follow as in Chapter 3.

### Step 6: Space Ranger

Space Ranger combines two inputs:

1. the **FASTQ files**, which give the barcode, UMI, and gene of each read;
2. the **tissue image**, which shows where the tissue lies on the slide.

It produces:

- a count matrix: spots × genes (Chapter 3, Section 3.9);
- the position of each spot in the image;
- for each spot, whether it lies under tissue (`in_tissue = 1`) or not (`in_tissue = 0`);
- smaller copies of the image and the scale factors to use them (Section 5.6).

```mermaid
flowchart TD
    A["Fresh-frozen tissue"] --> B["10 µm section on a capture area"]
    B --> C["Fix, H&E stain, image"]
    C --> D["Permeabilize: mRNA binds spot oligos"]
    D --> E["Reverse transcription on the slide<br/>cDNA gets spatial barcode + UMI"]
    E --> F["Library preparation and sequencing"]
    F --> G["Space Ranger<br/>FASTQ + image → counts + positions"]
    C -.->|"tissue image"| G
```

---

## 5.5 The H&E image

**H&E** stands for **hematoxylin and eosin**. It is the most common stain in **histology**, the study of tissue structure under the microscope. Two dyes colour different parts of the tissue:

| Dye | Binds | Colour | What it shows |
|---|---|---|---|
| **Hematoxylin** | DNA and RNA in the nucleus | Dark blue to purple | Cell nuclei |
| **Eosin** | Proteins in the cytoplasm and fibres | Pink | Cytoplasm, collagen, connective tissue |

So in an H&E image:

- **Areas with many dark purple dots** have many cells close together. Lymphocytes have a large nucleus and little cytoplasm. So lymphocyte-rich regions, such as follicles and the T-cell zone, look dark purple.
- **Pink areas** have few cells and many fibres, for example the capsule, trabeculae, and vessel walls.

In your H&E image from notebook 01, the follicles appeared as round, dark structures near the edge. The pink strands in the centre were connective tissue. In notebook 03, these pink areas matched the "Stroma / capsule" region.

The H&E image is an independent source of information. A **pathologist** is a doctor who diagnoses disease from tissue images. A pathologist could annotate the same regions from the H&E image alone. Agreement between this annotation and the gene expression clusters is another way to validate a result.

---

## 5.6 Images, coordinates, and scale factors

### Three image resolutions

The original microscope image is very large, often more than 20,000 × 20,000 **pixels**. A pixel is one point of a digital image. Such an image is too large to plot quickly. So Space Ranger saves two smaller copies:

- `hires`: a high-resolution copy, at most 2,000 pixels wide;
- `lowres`: a low-resolution copy, at most 600 pixels wide.

The original image is called the **full-resolution** image.

### Spot coordinates

Space Ranger records the centre of each spot as an (x, y) position in **full-resolution pixels**. These coordinates are stored in `adata.obsm["spatial"]`.

To place the spots on the `hires` image, the coordinates must be multiplied by a **scale factor**:

$$\text{position in hires image} = \text{full-resolution position} \times \text{tissue\_hires\_scalef}$$

The scale factors are stored in `adata.uns["spatial"][library_id]["scalefactors"]`:

| Key | Meaning |
|---|---|
| `tissue_hires_scalef` | Factor from full resolution to the `hires` image |
| `tissue_lowres_scalef` | Factor from full resolution to the `lowres` image |
| `spot_diameter_fullres` | Spot diameter (55 µm) in full-resolution pixels |
| `fiducial_diameter_fullres` | Fiducial dot diameter in full-resolution pixels |

Squidpy uses these values automatically when it plots. Exercise 5.4 does the same steps by hand.

The spot diameter is useful for one more conversion. We know that a spot is 55 µm wide. So:

$$\text{µm per full-resolution pixel} = \frac{55}{\text{spot\_diameter\_fullres}}$$

With this value, any distance in pixels can be converted into micrometres (Exercise 5.1).

### Grid indices

Each spot also has a position on the hexagonal grid: `array_row` and `array_col` in `adata.obs`. These are integers, not pixels. In the Visium v1 grid, neighbouring spots in the same row differ by 2 in `array_col`, and rows are shifted by one column against each other. This layout represents the hexagonal pattern with integer indices.

`sq.gr.spatial_neighbors_grid` in notebook 05 used this grid structure to find the six neighbours of each spot.

---

## 5.7 Spatial data in AnnData

This table summarizes where the spatial information is stored in your AnnData object:

| Location | Content | Used in |
|---|---|---|
| `adata.X` / `adata.layers["counts"]` | Count matrix: spots × genes | All notebooks |
| `adata.obs_names` | Spatial barcodes, for example `AAACAAGTATCTCCCA-1` | Joining tables (notebook 04b) |
| `adata.obs["in_tissue"]` | 1 if the spot lies under tissue | Notebook 01 |
| `adata.obs["array_row"]`, `["array_col"]` | Grid position | Spatial graph (notebook 05) |
| `adata.obsm["spatial"]` | (x, y) in full-resolution pixels | All spatial plots |
| `adata.uns["spatial"][library_id]["images"]` | `hires` and `lowres` images as arrays | All spatial plots |
| `adata.uns["spatial"][library_id]["scalefactors"]` | Scale factors | All spatial plots |
| `adata.obsp["spatial_connectivities"]` | Spatial neighbour graph | Notebooks 05, 06 |

The **library ID** is the name of the sample. In your data, it is `V1_Human_Lymph_Node`. One AnnData object can contain several samples, each with its own library ID and images.

Chapter 6 explains the AnnData object in general.

---

## 5.8 Limitations of Visium

Visium has five limitations. Each one shaped a decision in your project.

### 1. A spot contains several cells

A spot is 55 µm wide. A lymphocyte is about 7–10 µm wide. So one spot covers several cells, often of different types. Each spot's counts are a **mixture**.

This is why notebook 03 named **regions**, not cell types. It is also why notebook 04 used deconvolution: to estimate the cell-type mixture in each spot.

The number of cells per spot depends on the tissue. In loose tissue, a spot may cover a few cells. In dense lymphoid tissue, it covers many more. In notebook 04, you set `N_cells_per_location = 30`. This was a prior estimate for dense tissue (Chapter 11).

### 2. Gaps between spots

The spots cover only part of the capture area (Exercise 5.2). Small structures in the gaps can be missed completely.

### 3. RNA diffusion

During permeabilization, some RNA moves sideways before it binds an oligo. So a spot can contain some RNA from cells next to it. This makes boundaries between regions less sharp.

### 4. Capture efficiency

As in all RNA-seq methods, only a fraction of the RNA molecules is captured (Chapter 3, Section 3.2). Low-expressed genes, such as `CD3E`, often have 0 counts in a spot even when the cell type is present.

### 5. Fresh-frozen tissue only (v1)

Hospitals usually store tissue as **FFPE** blocks. FFPE means **formalin-fixed, paraffin-embedded**: the tissue is fixed with formalin and embedded in wax. FFPE preserves tissue structure for decades, but its RNA is broken into short pieces, and the poly(A) tails are often lost. So Visium v1, which captures poly(A) tails, does not work well on FFPE tissue.

Newer Visium versions solve this with **probes**. Pairs of probes bind next to each other on each target RNA, are joined together, and are then captured instead of the RNA itself. This works on short RNA pieces. The current probe-based Visium versions (v2 and Visium HD) use an instrument called **CytAssist**, which transfers the probes from the tissue slide to the Visium slide.

---

## 5.9 Other spatial platforms

The field changes fast. This section describes the platforms as of late 2026.

### Visium HD

**Visium HD** replaces the spots with a continuous grid of 2 µm × 2 µm squares, about 11 million per capture area. There are no gaps. The squares are smaller than a cell.

Each 2 µm square has very few counts. So the squares are usually combined into larger **bins**. Space Ranger reports 2 µm, 8 µm, and 16 µm bins. 10x recommends 8 µm bins as the starting point. A newer approach groups squares by **cell segmentation**: it finds cell borders in the image and assigns each square to a cell.

### Imaging-based platforms

Imaging methods detect each RNA molecule as a light spot under a microscope. They use many rounds of probe binding and imaging. In each round, different probes light up. The sequence of colours across rounds identifies each gene.

Examples:

- **MERFISH** (multiplexed error-robust fluorescence in situ hybridization), sold as MERSCOPE.
- **Xenium** by 10x Genomics. Its largest standard panel measures about 5,000 genes.
- **CosMx** by NanoString (now part of Bruker).

"In situ" means "in the original place". **In situ hybridization** is the binding of probes to RNA inside the tissue.

These platforms have single-molecule resolution. But they measure only the genes in their panel, not the whole transcriptome. The panel must be chosen before the experiment.

### Other sequencing-based platforms

- **Slide-seq** uses small barcoded beads, about 10 µm wide, packed on a surface.
- **Stereo-seq** uses DNA arrays with sub-micrometre spots.

### Choosing a platform

| Question | Better choice |
|---|---|
| Unknown biology, all genes needed | Sequencing-based (Visium, Visium HD) |
| Known cell types, single-cell resolution needed | Imaging-based (Xenium, MERFISH, CosMx) |
| FFPE hospital archive | Probe-based Visium (v2, HD) or imaging methods |
| Low cost per sample, large tissue regions | Visium |

Many current studies combine two platforms on neighbouring sections of the same tissue. For example, Visium measures all genes, and Xenium resolves single cells for a panel of key genes.

The analysis methods you learned in this project apply to all platforms. Imaging data and Visium HD data are also stored in AnnData, with coordinates in `.obsm["spatial"]`. Quality control, normalization, clustering, spatial graphs, Moran's I, and neighbourhood enrichment work the same way. The main difference is that with single-cell resolution, deconvolution is often not needed.

---

## Hands-on

Use your scratch notebook.

### Setup

```python
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc

from spatialproj.io import load_config

cfg = load_config()
adata = sc.read_h5ad(cfg["paths"]["processed_dir"] / "00_raw.h5ad")

library_id = list(adata.uns["spatial"].keys())[0]
spatial = adata.uns["spatial"][library_id]
sf = spatial["scalefactors"]
print(library_id)
print(sf)
```

### Exercise 5.1: From pixels to micrometres

Convert pixel distances into micrometres, and check the 100 µm spot distance.

```python
um_per_px = 55 / sf["spot_diameter_fullres"]
print(f"1 full-resolution pixel = {um_per_px:.3f} µm")

# Find two neighbouring spots in the same grid row (array_col differs by 2)
obs = adata.obs[["array_row", "array_col"]].copy()
obs["x"], obs["y"] = adata.obsm["spatial"][:, 0], adata.obsm["spatial"][:, 1]

middle_row = int(obs["array_row"].median())
row = obs[obs["array_row"] == middle_row].sort_values("array_col")
pairs = row[row["array_col"].diff() == 2]
first = pairs.index[0]
prev = row.index[row.index.get_loc(first) - 1]

dist_px = np.hypot(obs.loc[first, "x"] - obs.loc[prev, "x"],
                   obs.loc[first, "y"] - obs.loc[prev, "y"])
print(f"Distance between neighbours: {dist_px:.0f} px = {dist_px * um_per_px:.0f} µm")
```

`np.hypot(dx, dy)` computes the straight-line distance √(dx² + dy²).

**Questions:**
1. Is the distance between neighbours close to 100 µm?
2. How large is the tissue region covered by spots, in millimetres? Compute it with `(obs["x"].max() - obs["x"].min()) * um_per_px / 1000`, and the same for y.

### Exercise 5.2: How much tissue do the spots cover?

On a hexagonal grid with centre distance *d*, each spot owns an area of (√3 / 2) · d². Compare this area with the area of the spot itself.

```python
d = 100      # µm between spot centres
r = 55 / 2   # spot radius in µm

area_per_spot = np.sqrt(3) / 2 * d**2
spot_area = np.pi * r**2
print(f"Area per grid position: {area_per_spot:,.0f} µm²")
print(f"Area of one spot:       {spot_area:,.0f} µm²")
print(f"Share of tissue measured: {spot_area / area_per_spot:.0%}")
```

**Questions:**
1. What share of the tissue do the spots measure?
2. A germinal centre is a few hundred µm wide. Can the gaps between spots make a germinal centre disappear completely? What about a structure that is 30 µm wide?

### Exercise 5.3: Cells per spot, a rough estimate

Estimate how many cells fit in one spot. A 10 µm section holds roughly one layer of small lymphocytes, which are about 7 µm wide. So we can count cells in two dimensions: the spot area divided by the area of one cell.

```python
cell_diameter = 7   # µm, small lymphocyte
packing = 0.6       # share of the area covered by cells; the rest is space and fibres

cell_area = np.pi * (cell_diameter / 2) ** 2
print(f"Rough estimate: {spot_area * packing / cell_area:.0f} cells per spot")
```

This is a rough estimate for dense lymphoid tissue. In pink, fibre-rich areas, the real number is much lower.

**Questions:**
1. Is the cell2location prior of 30 cells per spot (notebook 04) in a reasonable range for dense lymphoid tissue?
2. How does the estimate change if the cells are 10 µm wide instead of 7 µm?

### Exercise 5.4: Plot spots on the image by hand

Do what Squidpy does automatically: scale the coordinates and draw them on the `hires` image.

```python
img = spatial["images"]["hires"]
xy_hires = adata.obsm["spatial"] * sf["tissue_hires_scalef"]

fig, ax = plt.subplots(figsize=(7, 7))
ax.imshow(img)
total_counts = np.asarray(adata.X.sum(axis=1)).ravel()
ax.scatter(xy_hires[:, 0], xy_hires[:, 1], s=2, c=np.log1p(total_counts), cmap="viridis")
ax.set_title("Spots on the hires image (colour: log total counts)")
ax.axis("off")
plt.show()

print(f"hires image size: {img.shape[1]} × {img.shape[0]} pixels")
```

`np.log1p` computes log(1 + x). It makes very high values less dominant in the colour scale.

**Questions:**
1. What happens if you remove `* sf["tissue_hires_scalef"]`? Try it.
2. Where are the fiducial dots? Are they inside or outside the spots' area?

### Exercise 5.5: The hexagonal grid

Plot the grid positions instead of the pixel positions.

```python
fig, ax = plt.subplots(figsize=(7, 6))
ax.scatter(adata.obs["array_col"], adata.obs["array_row"], s=3)
ax.invert_yaxis()
ax.set_aspect(np.sqrt(3))
ax.set_xlabel("array_col")
ax.set_ylabel("array_row")
plt.show()

print(adata.obs[["array_row", "array_col"]].head(8))
```

Rows on a hexagonal grid are √3 / 2 · *d* apart, while neighbours in a row are *d* apart. In grid units, one row step is 1 and one neighbour step in a row is 2. So the aspect ratio √3 makes the plot match the real layout.

**Questions:**
1. Does the shape match the tissue shape in the image?
2. In the printed rows, do neighbouring spots in one row differ by 2 in `array_col`?

---

## Self-check

1. What information does spatial transcriptomics add to single-cell RNA-seq?
2. What is the difference between a cell barcode in a 10x droplet and a spatial barcode on a Visium slide?
3. Why does Visium need the fiducial frame?
4. Why is the permeabilization time a trade-off?
5. In an H&E image, why do lymphocyte-rich regions look dark purple?
6. You want to plot spots on the `lowres` image. Which scale factor do you use?
7. Why did notebook 03 annotate regions instead of cell types?
8. Why does Visium v1 not work well on FFPE tissue, and how do newer versions solve this?
9. Name one advantage and one disadvantage of imaging-based platforms compared with Visium.

---

## Key terms

| Term | Definition |
|---|---|
| Spatial transcriptomics | Methods that measure gene expression and keep the position of each measurement |
| Sequencing-based method | Spatial method that captures RNA on a barcoded surface and sequences it |
| Imaging-based method | Spatial method that detects RNA in place with fluorescent probes |
| Gene panel | Predefined list of genes that a targeted method measures |
| Probe | Short DNA or RNA strand that binds one specific target sequence |
| Resolution | Smallest distance at which two points can be told apart |
| Capture area | Square region of a Visium slide with barcoded spots (6.5 × 6.5 mm) |
| Spot | 55 µm circle of capture oligos on a Visium slide |
| Hexagonal grid | Arrangement where each spot has six neighbours at equal distance |
| Spatial barcode | Barcode that identifies one spot position on the slide |
| Fiducial frame | Printed dot pattern around a capture area, used to align the image |
| Fresh-frozen tissue | Tissue frozen quickly after collection to preserve RNA |
| OCT | Gel used to embed frozen tissue for cutting |
| Cryostat | Instrument that cuts frozen tissue into thin sections |
| Fixation | Stopping biological processes and preserving tissue structure |
| Permeabilization | Making cell membranes porous so that RNA can leave the cells |
| Tissue optimization | Experiment that finds the best permeabilization time for a tissue |
| H&E | Hematoxylin (nuclei, purple) and eosin (cytoplasm and fibres, pink) stain |
| Histology | The study of tissue structure under the microscope |
| Pathologist | Doctor who diagnoses disease from tissue |
| Pixel | One point of a digital image |
| Full-resolution / hires / lowres image | Original microscope image / smaller copies saved by Space Ranger |
| Scale factor | Number that converts full-resolution coordinates to a smaller image |
| `array_row`, `array_col` | Integer grid position of a spot |
| Library ID | Name of a sample in `adata.uns["spatial"]` |
| RNA diffusion | Sideways movement of RNA before capture, which blurs boundaries |
| FFPE | Formalin-fixed, paraffin-embedded: the standard way hospitals store tissue |
| CytAssist | 10x instrument that transfers probes from a tissue slide to a Visium slide |
| Visium HD | Visium version with a continuous grid of 2 µm squares |
| Bin | Group of neighbouring Visium HD squares combined into one unit |
| Cell segmentation | Finding cell borders in an image |
| In situ hybridization | Binding of probes to RNA inside the tissue |

---

## Further reading

- Ståhl P. L. et al. Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. *Science* 353, 78–82 (2016). The original method on which Visium is based.
- Rao A., Barkley D., França G. S., Yanai I. Exploring tissue architecture using spatial transcriptomics. *Nature* 596, 211–220 (2021). A review of methods and applications.
- Moses L., Pachter L. Museum of spatial transcriptomics. *Nature Methods* 19, 534–546 (2022). A history and comparison of spatial methods.
- The 10x Genomics Space Ranger documentation explains the output files and the spatial folder.

---

## Answers to the self-check

1. The position of each measurement in the tissue. This shows where cell types are and which cells are next to each other.
2. A cell barcode identifies one cell, because each droplet contains one cell. A spatial barcode identifies one position on the slide, which may contain several cells.
3. To find the exact position of the capture area in the tissue image. Then each spot can be placed on the image.
4. Too short, and little RNA leaves the cells. Too long, and RNA spreads sideways to other spots, which blurs the spatial pattern.
5. Hematoxylin stains nuclei dark purple. Lymphocytes have a large nucleus and little cytoplasm, and they are packed closely together.
6. `tissue_lowres_scalef`.
7. Each 55 µm spot contains several cells, often of different types. So each spot is a mixture, and a cluster of spots describes a tissue region.
8. FFPE RNA is broken into short pieces and often loses its poly(A) tail, which Visium v1 needs for capture. Newer versions use probe pairs that bind short RNA pieces and are captured instead of the RNA.
9. Advantage: single-molecule resolution. Disadvantage: only a predefined gene panel is measured, not the whole transcriptome.