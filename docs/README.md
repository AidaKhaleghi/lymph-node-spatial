# Spatial Transcriptomics from Zero

A step-by-step guide to spatial transcriptomics for readers with no background in biology or bioinformatics.

Every chapter starts from the basics. It explains the biology, the technical methods, and the tools. Then it connects each idea to a real analysis: the [lymph node project](../README.md) in this repository.

## How each chapter is organized

1. **Concepts from zero:** what the thing is, with no assumed knowledge.
2. **Technical detail:** the math, statistics, or algorithm, step by step.
3. **Tools:** the Python functions that do this, and what their parameters mean.
4. **Hands-on:** the notebook cells in this project where the method is used, plus small exercises.
5. **Self-check:** questions to test your understanding, with answers at the end of the chapter.

Every technical term is defined the first time it appears. The [glossary](glossary.md) collects all terms in one place.

## Chapters

| # | Chapter | Status |
|---|---|---|
| | **Part I: Biology foundations** | |
| 1 | [Cells, DNA, genes, and RNA](01_cells_dna_genes_rna.md) | ✅ |
| 2 | [The immune system and the lymph node](02_immune_system_lymph_node.md) | ✅ |
| | **Part II: How gene expression is measured** | |
| 3 | [RNA sequencing: reads, UMIs, and the count matrix](03_rna_sequencing.md) | ✅ |
| 4 | [Single-cell RNA sequencing](04_single_cell_rna_seq.md) | ✅ |
| 5 | [Spatial transcriptomics and the Visium platform](05_spatial_transcriptomics_visium.md) | ✅ |
| | **Part III: Data and working environment** | |
| 6 | [The Python data stack and the AnnData object](06_python_data_stack_anndata.md) | ✅ |
| 7 | [A reproducible analysis project](07_reproducible_project.md) | ✅ |
| | **Part IV: Analysis methods** | |
| 8 | [Quality control and normalization](08_qc_normalization.md) | ✅ |
| 9 | [PCA, neighbour graphs, UMAP, and clustering](09_pca_graphs_umap_clustering.md) | ✅ |
| 10 | [Marker genes and statistical testing](10_marker_genes_statistics.md) | ✅ |
| 11 | [Deconvolution and Bayesian models](11_deconvolution_bayesian_models.md) | ✅ |
| 12 | [Spatial statistics](12_spatial_statistics.md) | ✅ |
| 13 | [Neighbourhood analysis and cellular niches](13_neighbourhoods_niches.md) | ✅ |
| | **Part V: Beyond the project** | |
| 14 | [Interpreting results and reading papers](14_interpreting_results_reading_papers.md) | ✅ |
| 15 | [Next steps](15_next_steps.md) | ✅ |
| | [Glossary](glossary.md) | ✅ |

## How to use the hands-on parts

The exercises use the data from this project. Set up the project first (see the main [README](../README.md#reproduce-the-analysis)), then run `scripts/download_data.py`.

Do the exercises in a separate notebook, for example `notebooks/scratch.ipynb`, so the analysis notebooks stay clean. You do not need to commit this scratch notebook.