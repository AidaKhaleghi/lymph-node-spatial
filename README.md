# Spatial transcriptomics of the human lymph node

End-to-end analysis of a 10x Visium section of a human lymph node: quality control, unsupervised clustering, cell-type deconvolution with cell2location, spatially variable genes, and neighbourhood analysis.

**Research question:** Which cell types are present in the lymph node, and which cell types sit next to each other in the tissue?

<p align="center">
  <img src="figures/03_regions_on_tissue.png" width="48%" alt="Tissue regions from Leiden clustering">
  <img src="figures/06_nhood_enrichment.png" width="48%" alt="Neighbourhood enrichment between regions">
</p>

## Key findings

1. **Eight tissue regions from expression alone.** Leiden clustering (resolution 0.5) recovers the main compartments of the lymph node: germinal centres, B-cell follicles, T-cell zone, medulla, sinuses, stroma/capsule, a B/T boundary, and one compact interferon-high T-zone region.
2. **Deconvolution agrees with clustering.** cell2location maps 34 cell types from an independent single-cell reference. Each region is highest for the expected cell types: germinal-centre B cells and follicular dendritic cells in germinal centres, naive T cells in the T-cell zone, plasma cells in the medulla, macrophages and endothelial cells in the sinuses.
3. **Half of the highly variable genes have no spatial pattern.** 1,037 of 2,000 highly variable genes have FDR < 0.05 for Moran's I, and about 600 have Moran's I close to 0. The top spatially variable genes mark the medulla (immunoglobulins), follicles (FDCSP, CR2, CXCL13), and T-cell zone (CCL21).
4. **B and T compartments avoid each other.** The T-cell zone is depleted next to B-cell follicles (z = −24). Medulla and sinuses are enriched next to each other (z = 17), matching the alternating medullary cords and sinuses.
5. **Five cellular niches.** Cell-type co-localization within spots separates a T-zone niche, a sinus/myeloid niche, a medullary effector niche, a germinal-centre niche, and a follicle niche.

<p align="center">
  <img src="figures/04_celltype_maps.png" width="70%" alt="cell2location abundance maps for nine cell types">
</p>

<p align="center">
  <img src="figures/04_celltype_by_region_heatmap.png" width="45%" alt="Mean cell-type abundance per region">
</p>

## Data

| Dataset | Source |
|---|---|
| Visium human lymph node (`V1_Human_Lymph_Node`), 4,035 spots × 36,601 genes | 10x Genomics, downloaded with `squidpy.datasets.visium` |
| Integrated human lymphoid organ scRNA-seq reference, 73,260 cells, 34 cell types | Kleshchevnikov et al., 2022 (cell2location paper) |

Data files are not stored in this repository. `scripts/download_data.py` downloads the Visium data, and notebook 04 downloads the reference.

## Methods

| Notebook | Step | Main tools |
|---|---|---|
| [01](notebooks/01_load_and_explore.ipynb) | Load the data, inspect the AnnData structure and the H&E image | Scanpy, Squidpy |
| [02](notebooks/02_qc_and_normalization.ipynb) | QC on spots and genes, normalization, highly variable genes | Scanpy |
| [03](notebooks/03_clustering_and_markers.ipynb) | PCA, Leiden clustering at three resolutions, marker genes, region annotation | Scanpy |
| [04](notebooks/04_deconvolution_cell2location.ipynb) | Reference signatures and spatial mapping of 34 cell types (Colab, GPU) | cell2location |
| [04b](notebooks/04b_deconvolution_results.ipynb) | Abundance maps and validation against the clustering regions | Squidpy, seaborn |
| [05](notebooks/05_spatially_variable_genes.ipynb) | Spatial neighbour graph and Moran's I for genes and cell types | Squidpy |
| [06](notebooks/06_neighborhood_analysis.ipynb) | Interaction matrix, neighbourhood enrichment, cell-type co-localization | Squidpy, seaborn |

**Key decisions** (all parameters are in [`config.yaml`](config.yaml)):

- **QC threshold from the data, not from a tutorial.** Spots with fewer than 5,000 counts were removed, at the valley of the count distribution. Most removed spots formed a rectangular block that does not follow tissue structure, which suggests a technical artifact. In total, 44 spots (1.1%) were removed.
- **High-mitochondrial spots were kept.** They form one connected region. Clustering later showed that this region is stroma (collagen and VIM expression), not damaged tissue.
- **Resolution 0.5** was chosen because follicles form their own cluster, while resolution 1.0 gives scattered clusters without tissue structure.
- **cell2location on raw counts with Ensembl IDs.** The model used `layers["counts"]`, mitochondrial genes were removed, and genes were matched by Ensembl ID (10,039 shared genes). Plots use the 5% posterior quantile (q05), a conservative abundance estimate.
- **Spatial statistics ranked by effect size.** With about 4,000 spots, almost any pattern is significant, so genes are ranked by Moran's I rather than by p-value.

## Limitations

- **One tissue section from one donor.** The findings describe this section and need replication in more samples.
- **Spots are not cells.** Each Visium spot is 55 µm wide and contains several cells. Region labels and co-localization describe mixtures, not single cells.
- **Manual annotation.** Region names are based on marker genes and anatomy knowledge, not on a formal classifier.
- **Partly circular evidence.** The interferon-high region and the `B_IFN` cell type are both defined by interferon-stimulated genes, so their agreement is expected.
- **Rare reference cell types.** Mast cells (18 cells), VSMC (40), DC_CCR7+ (42), and FDC (76) have less reliable signatures.
- **Default priors.** `N_cells_per_location = 30` and `detection_alpha = 20` follow the cell2location tutorial and were not tuned with cell counts from the H&E image.

## Reproduce the analysis

This project uses [uv](https://docs.astral.sh/uv/) and Python 3.13.

```bash
git clone https://github.com/AidaKhaleghi/lymph-node-spatial.git
cd lymph-node-spatial
uv sync
uv run python scripts/download_data.py
uv run jupyter lab
```

Run the notebooks in order. Notebook 04 needs a GPU and runs on Google Colab:
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/AidaKhaleghi/lymph-node-spatial/blob/main/notebooks/04_deconvolution_cell2location.ipynb)

Its exact package versions are in [`requirements-colab.txt`](requirements-colab.txt). cell2location 0.1.5 needs `pyro-ppl==1.9.1`, because Pyro 1.9.2 removed a function that cell2location imports.

The cell2location output, [`results/04_cell_abundance_q05.csv`](results/04_cell_abundance_q05.csv), is included in the repository. So notebooks 04b, 05, and 06 run without a GPU.

## Repository structure

```
lymph-node-spatial/
├── config.yaml              all paths and parameters
├── pyproject.toml, uv.lock  local environment (Python 3.13)
├── requirements-colab.txt   Colab environment for notebook 04
├── scripts/
│   └── download_data.py     downloads the Visium data
├── src/spatialproj/         shared code: config loading, QC, plotting
├── notebooks/               analysis notebooks 01–06
├── results/                 tables: markers, abundances, Moran's I, enrichment
└── figures/                 all figures
```

## References

- Kleshchevnikov V. et al. Cell2location maps fine-grained cell types in spatial transcriptomics. *Nature Biotechnology* 40, 661–671 (2022).
- Palla G. et al. Squidpy: a scalable framework for spatial omics analysis. *Nature Methods* 19, 171–178 (2022).
- Wolf F. A., Angerer P., Theis F. J. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology* 19, 15 (2018).
- Traag V. A., Waltman L., van Eck N. J. From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports* 9, 5233 (2019).

## License

MIT. See [LICENSE](LICENSE).