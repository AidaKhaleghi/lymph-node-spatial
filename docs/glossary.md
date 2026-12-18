# Glossary

All technical terms from the booklet, in alphabetical order. The chapter column shows where each term is first explained.

| Term | Definition | Chapter |
|---|---|---|
| 3′ / 5′ chemistry | Kits that read near the end or near the start of each RNA | [4](04_single_cell_rna_seq.md) |
| 3′ method | Sequencing method that reads near the poly(A) end of RNA | [3](03_rna_sequencing.md) |
| Absolute path | Full path from the drive or root folder | [7](07_reproducible_project.md) |
| Adapter | Known DNA sequence attached to fragment ends for sequencing | [3](03_rna_sequencing.md) |
| Adaptive immunity | Slower, antigen-specific immune response with memory | [2](02_immune_system_lymph_node.md) |
| Adjacency matrix | Table of edge weights between all pairs of nodes | [9](09_pca_graphs_umap_clustering.md) |
| Adjusted Rand index (ARI) | Similarity of two clusterings: 1 identical, about 0 random | [7](07_reproducible_project.md) |
| Afferent / efferent | Carrying towards / carrying away | [2](02_immune_system_lymph_node.md) |
| Affinity | Strength of binding between an antibody and its antigen | [2](02_immune_system_lymph_node.md) |
| Alignment | AnnData rule: slots linked to rows or columns are always subset together | [6](06_python_data_stack_anndata.md) |
| Alignment (mapping) | Finding the genome position that matches a read | [3](03_rna_sequencing.md) |
| Ambient RNA | Free RNA in the cell suspension that enters all droplets | [4](04_single_cell_rna_seq.md) |
| Amplification bias | Unequal copying of different sequences during PCR | [3](03_rna_sequencing.md) |
| AnnData | Data matrix with aligned annotations for rows and columns | [6](06_python_data_stack_anndata.md) |
| Antibody | Y-shaped protein that binds one specific antigen | [2](02_immune_system_lymph_node.md) |
| Antigen | A molecule that the immune system can recognize | [2](02_immune_system_lymph_node.md) |
| Antigen presentation | Display of antigen fragments on MHC proteins for T cells | [2](02_immune_system_lymph_node.md) |
| Array (`ndarray`) | NumPy grid of numbers of one data type | [6](06_python_data_stack_anndata.md) |
| `array_row`, `array_col` | Integer grid position of a spot | [5](05_spatial_transcriptomics_visium.md) |
| Axis | Dimension along which a function works (`axis=0` down rows, `axis=1` across columns) | [6](06_python_data_stack_anndata.md) |
| B-cell receptor (BCR) / T-cell receptor (TCR) | Antigen receptors on B and T cells | [2](02_immune_system_lymph_node.md) |
| Backed mode | Reading an h5ad file with `X` left on disk | [6](06_python_data_stack_anndata.md) |
| Barcode | DNA sequence that labels all molecules from one cell or spot | [3](03_rna_sequencing.md) |
| Batch | Samples processed together under the same technical conditions | [4](04_single_cell_rna_seq.md) |
| Batch correction | Methods that remove batch effects and keep biological differences | [4](04_single_cell_rna_seq.md) |
| Batch effect | Systematic technical difference between batches | [4](04_single_cell_rna_seq.md) |
| Bin | Group of neighbouring Visium HD squares combined into one unit | [5](05_spatial_transcriptomics_visium.md) |
| Boolean mask | Array of True/False values that selects elements | [6](06_python_data_stack_anndata.md) |
| Branch | Independent line of commits | [7](07_reproducible_project.md) |
| Broadcasting | NumPy rule that repeats a smaller array to match a larger one | [6](06_python_data_stack_anndata.md) |
| Byte | Basic unit of computer memory | [6](06_python_data_stack_anndata.md) |
| Capture area | Square region of a Visium slide with barcoded spots (6.5 × 6.5 mm) | [5](05_spatial_transcriptomics_visium.md) |
| Capture efficiency | Fraction of RNA molecules that a method detects | [3](03_rna_sequencing.md) |
| Categorical | Column with values from a fixed set of categories | [6](06_python_data_stack_anndata.md) |
| CD (cluster of differentiation) | Naming system for cell surface proteins | [2](02_immune_system_lymph_node.md) |
| cDNA | Complementary DNA: the DNA copy of an RNA molecule | [3](03_rna_sequencing.md) |
| Cell atlas | Large annotated single-cell collection used as a reference | [4](04_single_cell_rna_seq.md) |
| Cell barcode | Barcode that labels all molecules from one droplet (one cell) | [4](04_single_cell_rna_seq.md) |
| Cell calling | Deciding which barcodes belong to real cells | [4](04_single_cell_rna_seq.md) |
| Cell lysis | Breaking a cell open to release its contents | [4](04_single_cell_rna_seq.md) |
| Cell segmentation | Finding cell borders in an image | [5](05_spatial_transcriptomics_visium.md) |
| Cell state | Temporary condition of a cell, for example dividing or activated | [4](04_single_cell_rna_seq.md) |
| Cell suspension | Single cells floating in a liquid | [4](04_single_cell_rna_seq.md) |
| Cell type | A group of cells with the same structure and job | [1](01_cells_dna_genes_rna.md) |
| Cell-type annotation | Assigning cell-type names to cells or clusters | [4](04_single_cell_rna_seq.md) |
| Chained assignment | Assigning through two selection steps; does not change the original | [6](06_python_data_stack_anndata.md) |
| Chemokine | Small secreted protein that attracts cells with the matching receptor | [2](02_immune_system_lymph_node.md) |
| Chemotaxis | Directed cell movement towards a higher chemokine concentration | [2](02_immune_system_lymph_node.md) |
| Class switching | Change of a B cell's antibody class, keeping its antigen specificity | [2](02_immune_system_lymph_node.md) |
| Clonal expansion | Repeated division of a B or T cell after it recognizes its antigen | [2](02_immune_system_lymph_node.md) |
| Clustering | Dividing points into groups of similar points | [9](09_pca_graphs_umap_clustering.md) |
| Commit | Saved record of the state of all tracked files, with a message and an ID | [7](07_reproducible_project.md) |
| Community | Set of graph nodes with many internal and few external edges | [9](09_pca_graphs_umap_clustering.md) |
| Composition effect | Distortion of normalized values when a few genes take a large share of counts | [8](08_qc_normalization.md) |
| Configuration file | File that stores settings separately from code | [7](07_reproducible_project.md) |
| Confounding | When two possible causes of a difference cannot be separated | [4](04_single_cell_rna_seq.md) |
| Copy | Independent object with its own data | [6](06_python_data_stack_anndata.md) |
| Copy-on-write | pandas 3 behaviour: every selection acts as an independent object | [6](06_python_data_stack_anndata.md) |
| Cortex / paracortex / medulla | Outer B-cell zone / middle T-cell zone / inner zone of a lymph node | [2](02_immune_system_lymph_node.md) |
| Count | Number of RNA molecules detected for one gene in one spot or cell | [1](01_cells_dna_genes_rna.md) |
| Count matrix | Table of UMI counts: spots or cells × genes | [3](03_rna_sequencing.md) |
| Covariance / covariance matrix | Measure of how two variables vary together / table of it for all pairs | [9](09_pca_graphs_umap_clustering.md) |
| CPM | Counts per million: total-count normalization with target 1,000,000 | [8](08_qc_normalization.md) |
| Cryostat | Instrument that cuts frozen tissue into thin sections | [5](05_spatial_transcriptomics_visium.md) |
| CSR / CSC format | Sparse matrix stored row by row / column by column | [6](06_python_data_stack_anndata.md) |
| Curse of dimensionality | In many dimensions, accumulated noise makes all distances similar | [9](09_pca_graphs_umap_clustering.md) |
| CytAssist | 10x instrument that transfers probes from a tissue slide to a Visium slide | [5](05_spatial_transcriptomics_visium.md) |
| Data type (`dtype`) | How each number is stored, for example `int64`, `float32`, `bool` | [6](06_python_data_stack_anndata.md) |
| `data`, `indices`, `indptr` | The three arrays of a CSR matrix | [6](06_python_data_stack_anndata.md) |
| Deconvolution | Estimating the cell-type mixture of each spot from reference signatures | [4](04_single_cell_rna_seq.md) |
| Degree | Number of edges of a node, or the sum of their weights | [9](09_pca_graphs_umap_clustering.md) |
| Dependency | Package that a project needs | [7](07_reproducible_project.md) |
| Development dependency | Package needed to work on a project, not to run the analysis | [7](07_reproducible_project.md) |
| Dictionary | Python object that maps keys to values | [6](06_python_data_stack_anndata.md) |
| Dimensionality reduction | Replacing many dimensions with fewer that keep the main structure | [9](09_pca_graphs_umap_clustering.md) |
| Direct / transitive dependency | Listed by you / needed by one of your dependencies | [7](07_reproducible_project.md) |
| Dispersion | Variance divided by mean | [8](08_qc_normalization.md) |
| Dissociation | Separating a tissue into single cells | [4](04_single_cell_rna_seq.md) |
| Distribution | Description of how often each possible value occurs | [3](03_rna_sequencing.md) |
| DNA | Double-stranded molecule that stores genetic information as a sequence of A, C, G, T | [1](01_cells_dna_genes_rna.md) |
| Docstring | Text in triple quotes that documents a function | [7](07_reproducible_project.md) |
| Doublet | Droplet that contained two cells, which share one barcode | [4](04_single_cell_rna_seq.md) |
| Dropout | A gene expressed in a cell but not detected (0 UMIs) | [4](04_single_cell_rna_seq.md) |
| Editable mode | Installing a package as a link to its source folder | [7](07_reproducible_project.md) |
| Eigenvector / eigenvalue | Direction that a matrix only stretches / the stretch factor (variance for PCA) | [9](09_pca_graphs_umap_clustering.md) |
| Elbow plot | Plot of explained variance per PC, used to choose the number of PCs | [9](09_pca_graphs_umap_clustering.md) |
| Ensembl ID | Stable gene identifier, for example `ENSG00000156738` | [1](01_cells_dna_genes_rna.md) |
| Euclidean distance | Straight-line distance between two points | [9](09_pca_graphs_umap_clustering.md) |
| Exon / intron | Gene segments that are kept / removed during splicing | [1](01_cells_dna_genes_rna.md) |
| Explained variance ratio | Share of total variance captured by one PC | [9](09_pca_graphs_umap_clustering.md) |
| FASTQ | Text format for reads: name, sequence, separator, quality | [3](03_rna_sequencing.md) |
| FDC | Follicular dendritic cell; stromal cell that holds antigen for B cells | [2](02_immune_system_lymph_node.md) |
| Feature / feature selection | Measured variable (gene) / choosing a subset of features | [8](08_qc_normalization.md) |
| FFPE | Formalin-fixed, paraffin-embedded: the standard way hospitals store tissue | [5](05_spatial_transcriptomics_visium.md) |
| Fiducial frame | Printed dot pattern around a capture area, used to align the image | [5](05_spatial_transcriptomics_visium.md) |
| Fixation | Stopping biological processes and preserving tissue structure | [5](05_spatial_transcriptomics_visium.md) |
| Fixed threshold | Threshold chosen in advance, independent of the data | [8](08_qc_normalization.md) |
| Fold change | Ratio between two expression values | [8](08_qc_normalization.md) |
| Follicle | Round cluster of B cells in the cortex | [2](02_immune_system_lymph_node.md) |
| FRC | Fibroblastic reticular cell; stromal cell of the T-cell zone that produces CCL19 and CCL21 | [2](02_immune_system_lymph_node.md) |
| Fresh-frozen tissue | Tissue frozen quickly after collection to preserve RNA | [5](05_spatial_transcriptomics_visium.md) |
| Full-resolution / hires / lowres image | Original microscope image / smaller copies saved by Space Ranger | [5](05_spatial_transcriptomics_visium.md) |
| Gel bead | Gel sphere carrying millions of oligos with one shared cell barcode | [4](04_single_cell_rna_seq.md) |
| GEM | Gel bead-in-emulsion: a droplet with one gel bead | [4](04_single_cell_rna_seq.md) |
| Gene | A section of DNA with instructions for one functional product | [1](01_cells_dna_genes_rna.md) |
| Gene annotation (GTF) | File with the positions of genes and exons on the reference genome | [3](03_rna_sequencing.md) |
| Gene expression | The use of a gene to produce RNA and protein | [1](01_cells_dna_genes_rna.md) |
| Gene expression space | Space with one dimension per gene, in which each spot is a point | [9](09_pca_graphs_umap_clustering.md) |
| Gene panel | Predefined list of genes that a targeted method measures | [5](05_spatial_transcriptomics_visium.md) |
| Gene symbol | Short, readable gene name; can change | [1](01_cells_dna_genes_rna.md) |
| Genome | The complete DNA of an organism | [1](01_cells_dna_genes_rna.md) |
| Germinal centre | Structure in a follicle where B cells improve their antibodies | [2](02_immune_system_lymph_node.md) |
| Git / GitHub | Version control system / website that hosts git repositories | [7](07_reproducible_project.md) |
| `.gitignore` | File listing what git should not track | [7](07_reproducible_project.md) |
| Graph / node / edge | Set of points (nodes) connected by links (edges) | [9](09_pca_graphs_umap_clustering.md) |
| `groupby` | Split a table into groups, compute per group, combine | [6](06_python_data_stack_anndata.md) |
| H&E | Hematoxylin (nuclei, purple) and eosin (cytoplasm and fibres, pink) stain | [5](05_spatial_transcriptomics_visium.md) |
| h5ad | File format for AnnData, based on HDF5 | [6](06_python_data_stack_anndata.md) |
| Hash | Short code computed from a file's content; changes if the file changes | [7](07_reproducible_project.md) |
| Heavy chain / light chain | The two kinds of protein chains in an antibody (`IGH`; `IGK` or `IGL` genes) | [2](02_immune_system_lymph_node.md) |
| Hexagonal grid | Arrangement where each spot has six neighbours at equal distance | [5](05_spatial_transcriptomics_visium.md) |
| Hidden state | Notebook memory that no longer matches the visible code and outputs | [7](07_reproducible_project.md) |
| High endothelial venule (HEV) | Small blood vessel where lymphocytes enter a lymph node | [2](02_immune_system_lymph_node.md) |
| Highly variable gene (HVG) | Gene that varies more than expected for its mean expression | [8](08_qc_normalization.md) |
| Hilum | Indentation where vessels enter and leave a lymph node | [2](02_immune_system_lymph_node.md) |
| Histogram | Plot of the number of values in each interval (bin) | [8](08_qc_normalization.md) |
| Histology | The study of tissue structure under the microscope | [5](05_spatial_transcriptomics_visium.md) |
| Housekeeping gene | A gene expressed in almost all cells | [1](01_cells_dna_genes_rna.md) |
| Imaging-based method | Spatial method that detects RNA in place with fluorescent probes | [5](05_spatial_transcriptomics_visium.md) |
| Immune system | Cells, tissues, and molecules that protect the body against infection and damage | [2](02_immune_system_lymph_node.md) |
| In situ hybridization | Binding of probes to RNA inside the tissue | [5](05_spatial_transcriptomics_visium.md) |
| In-place modification | A function changes its input object instead of returning a new one | [6](06_python_data_stack_anndata.md) |
| Index (pandas) | Row labels of a Series or DataFrame | [6](06_python_data_stack_anndata.md) |
| Indexing | Selecting part of an array or table | [6](06_python_data_stack_anndata.md) |
| Innate immunity | Fast, general immune response without memory | [2](02_immune_system_lymph_node.md) |
| Interferon | Signalling protein released after virus detection | [2](02_immune_system_lymph_node.md) |
| Interferon-stimulated gene (ISG) | Gene activated by interferon signalling | [2](02_immune_system_lymph_node.md) |
| Isotype (antibody class) | IgM, IgD, IgG, IgA, or IgE; set by the heavy-chain constant region | [2](02_immune_system_lymph_node.md) |
| JSON | Text format for structured data; used by notebook files | [7](07_reproducible_project.md) |
| k-nearest-neighbour (kNN) graph | Graph that connects each node to its k closest nodes | [9](09_pca_graphs_umap_clustering.md) |
| Knee plot | Ranked UMI counts per barcode on log scales, used for cell calling | [4](04_single_cell_rna_seq.md) |
| Layer | Alternative matrix with the same shape as `X` | [6](06_python_data_stack_anndata.md) |
| Leiden algorithm | Community detection method that guarantees connected communities | [9](09_pca_graphs_umap_clustering.md) |
| Leukocyte | White blood cell; any immune cell | [2](02_immune_system_lymph_node.md) |
| Library / package | Collection of reusable code / its installable form | [6](06_python_data_stack_anndata.md) |
| Library ID | Name of a sample in `adata.uns["spatial"]` | [5](05_spatial_transcriptomics_visium.md) |
| Library size | Total UMI count of one spot or cell (`total_counts`) | [3](03_rna_sequencing.md) |
| Lineage | A group of cell types that develop from the same precursor cell | [2](02_immune_system_lymph_node.md) |
| lncRNA | Long non-coding RNA: longer than 200 bases, not translated | [1](01_cells_dna_genes_rna.md) |
| Loading | A gene's weight in a principal component | [9](09_pca_graphs_umap_clustering.md) |
| `.loc` / `.iloc` | Select by label / by position | [6](06_python_data_stack_anndata.md) |
| Lock file | File with the exact versions and hashes of all packages (`uv.lock`) | [7](07_reproducible_project.md) |
| Log scale | Axis on which equal distances mean equal ratios | [8](08_qc_normalization.md) |
| Louvain algorithm | Older community detection method; can produce poorly connected communities | [9](09_pca_graphs_umap_clustering.md) |
| Lymph | Fluid that collects in lymphatic vessels | [2](02_immune_system_lymph_node.md) |
| MAD (median absolute deviation) | Median of the absolute distances from the median; robust spread | [8](08_qc_normalization.md) |
| MAD rule | Threshold at median − k·MAD, usually on log values | [8](08_qc_normalization.md) |
| Manifold | Shape that is locally flat but can be curved as a whole | [9](09_pca_graphs_umap_clustering.md) |
| Mantle zone | Ring of naive B cells around a germinal centre | [2](02_immune_system_lymph_node.md) |
| Marker gene | A gene expressed mainly in one cell type or region | [1](01_cells_dna_genes_rna.md) |
| Mean / variance | Average value / measure of spread around the average | [3](03_rna_sequencing.md) |
| Median | Middle value after sorting | [8](08_qc_normalization.md) |
| Memory B cell | Long-lived B cell that reacts fast to a known antigen | [2](02_immune_system_lymph_node.md) |
| MHC / HLA | Proteins that present antigen fragments to T cells; HLA in humans | [2](02_immune_system_lymph_node.md) |
| Microfluidic chip | Device with very thin channels that forms droplets | [4](04_single_cell_rna_seq.md) |
| `min_dist` | UMAP parameter that sets how tightly points can be packed | [9](09_pca_graphs_umap_clustering.md) |
| MIT License | Permissive open-source license that allows reuse with attribution | [7](07_reproducible_project.md) |
| Modularity (Q) | Measure of how much a division has more internal edges than expected by chance | [9](09_pca_graphs_umap_clustering.md) |
| Module | Part of a package, for example `sc.pp` | [6](06_python_data_stack_anndata.md) |
| mRNA | Messenger RNA: the RNA copy of a protein-coding gene | [1](01_cells_dna_genes_rna.md) |
| Multi-mapping read | Read that matches several genome positions equally well | [3](03_rna_sequencing.md) |
| `__name__ == "__main__"` | Check that is true only for the file run directly | [7](07_reproducible_project.md) |
| `NaN` | Not a number: marks a missing value | [6](06_python_data_stack_anndata.md) |
| Natural logarithm (ln) | Logarithm with base e ≈ 2.718 | [8](08_qc_normalization.md) |
| nbstripout | Tool that removes notebook outputs before commits | [7](07_reproducible_project.md) |
| Negative binomial distribution | Count distribution that allows variance larger than the mean | [3](03_rna_sequencing.md) |
| Normalization | Removing technical scale differences between spots | [8](08_qc_normalization.md) |
| `obs` / `var` | AnnData tables for observations (spots) / variables (genes) | [6](06_python_data_stack_anndata.md) |
| `obsm` / `varm` | Multi-dimensional arrays per spot / per gene | [6](06_python_data_stack_anndata.md) |
| `obsp` | Pairwise spots × spots matrices, such as graphs | [6](06_python_data_stack_anndata.md) |
| OCT | Gel used to embed frozen tissue for cutting | [5](05_spatial_transcriptomics_visium.md) |
| Oligo-dT primer | Primer made of T bases; binds the poly(A) tail of mRNA | [3](03_rna_sequencing.md) |
| Oligonucleotide (oligo) | Short synthetic DNA strand | [4](04_single_cell_rna_seq.md) |
| Omics | Measurements of all molecules of one kind (genomics, transcriptomics, proteomics) | [6](06_python_data_stack_anndata.md) |
| Orthogonal | At a right angle; carrying no overlapping information | [9](09_pca_graphs_umap_clustering.md) |
| Outlier | Value far from the bulk of the data | [8](08_qc_normalization.md) |
| Overdispersion | Variance larger than the mean in count data | [3](03_rna_sequencing.md) |
| Paired-end sequencing | Reading each fragment from both ends (Read 1, Read 2) | [3](03_rna_sequencing.md) |
| `pathlib.Path` | Python object for file paths on any operating system | [7](07_reproducible_project.md) |
| Pathogen | An organism that causes disease | [2](02_immune_system_lymph_node.md) |
| Pathologist | Doctor who diagnoses disease from tissue | [5](05_spatial_transcriptomics_visium.md) |
| PCR | Polymerase chain reaction: repeated cycles that copy DNA | [3](03_rna_sequencing.md) |
| Peak (mode) / valley | Bin with more / fewer values than its neighbours | [8](08_qc_normalization.md) |
| Permeabilization | Making cell membranes porous so that RNA can leave the cells | [5](05_spatial_transcriptomics_visium.md) |
| Phagocytosis | Taking a particle into a cell and digesting it | [2](02_immune_system_lymph_node.md) |
| Phred quality score | Q = −10·log₁₀(p), where p is the probability of a wrong base | [3](03_rna_sequencing.md) |
| Pinning | Fixing a package to one exact version | [7](07_reproducible_project.md) |
| `pip freeze` | Command that lists the exact versions of all installed packages | [7](07_reproducible_project.md) |
| Pixel | One point of a digital image | [5](05_spatial_transcriptomics_visium.md) |
| Plasma cell | B cell specialized in secreting large amounts of antibody | [2](02_immune_system_lymph_node.md) |
| Plate-based method | Single-cell method with one cell per well, for example Smart-seq2 | [4](04_single_cell_rna_seq.md) |
| Poisson distribution | Count distribution where variance equals mean | [3](03_rna_sequencing.md) |
| Poly(A) tail | Chain of adenine bases at the end of most mRNAs; used to capture RNA | [1](01_cells_dna_genes_rna.md) |
| Primer | Short single-stranded DNA that gives an enzyme a starting point | [3](03_rna_sequencing.md) |
| Principal component (PC) | One of these directions | [9](09_pca_graphs_umap_clustering.md) |
| Principal component analysis (PCA) | Method that finds orthogonal directions of largest variance | [9](09_pca_graphs_umap_clustering.md) |
| Probe | Short DNA or RNA strand that binds one specific target sequence | [5](05_spatial_transcriptomics_visium.md) |
| Pseudo-random number generator | Algorithm that produces random-looking numbers from a seed | [7](07_reproducible_project.md) |
| Pseudocount | Number added before a logarithm to avoid log(0) | [8](08_qc_normalization.md) |
| Quality control (QC) | Finding and removing unreliable measurements before analysis | [8](08_qc_normalization.md) |
| Quantile / percentile | Value below which a given share of the data lies | [8](08_qc_normalization.md) |
| R | Programming language for statistics | [8](08_qc_normalization.md) |
| Read | Base sequence reported for one fragment | [3](03_rna_sequencing.md) |
| Reference genome | Standard DNA sequence of a species, for example GRCh38 | [3](03_rna_sequencing.md) |
| Reference mapping | Labelling new cells by similarity to an annotated reference | [4](04_single_cell_rna_seq.md) |
| Remote | Copy of a repository on another computer (`origin`) | [7](07_reproducible_project.md) |
| Replicability | A new experiment with new samples gives the same conclusion | [7](07_reproducible_project.md) |
| Repository | Project folder with recorded history | [7](07_reproducible_project.md) |
| Reproducibility | Same data and same code give the same results | [7](07_reproducible_project.md) |
| Resolution | Smallest distance at which two points can be told apart | [5](05_spatial_transcriptomics_visium.md) |
| Resolution parameter (γ) | Number that controls the size of communities in modularity | [9](09_pca_graphs_umap_clustering.md) |
| Reverse transcription | Building a DNA strand from an RNA template | [3](03_rna_sequencing.md) |
| RNA | Single-stranded molecule similar to DNA, with U instead of T | [1](01_cells_dna_genes_rna.md) |
| RNA diffusion | Sideways movement of RNA before capture, which blurs boundaries | [5](05_spatial_transcriptomics_visium.md) |
| RNA sequencing (RNA-seq) | Determining the sequences of many RNA molecules to measure gene expression | [3](03_rna_sequencing.md) |
| Robust statistic | Statistic that a few extreme values barely change | [8](08_qc_normalization.md) |
| Scale factor | Number that converts full-resolution coordinates to a smaller image | [5](05_spatial_transcriptomics_visium.md) |
| Scaling | Setting each gene to variance 1 before PCA | [9](09_pca_graphs_umap_clustering.md) |
| Score (PCA) | A spot's coordinate on a principal component | [9](09_pca_graphs_umap_clustering.md) |
| scverse | Group of open-source Python projects for single-cell and spatial omics | [6](06_python_data_stack_anndata.md) |
| Secondary lymphoid organs | Organs where adaptive immune responses start: lymph nodes, tonsils, spleen | [4](04_single_cell_rna_seq.md) |
| Seed | Starting value of a pseudo-random number generator | [7](07_reproducible_project.md) |
| Semantic versioning | `MAJOR.MINOR.PATCH` version numbers that signal the size of a change | [7](07_reproducible_project.md) |
| Sequencing by synthesis | Illumina method that reads one base per cycle with fluorescent nucleotides | [3](03_rna_sequencing.md) |
| Sequencing depth | Number of reads per sample, cell, or spot | [3](03_rna_sequencing.md) |
| Sequencing library | Final collection of DNA fragments with adapters, ready for sequencing | [3](03_rna_sequencing.md) |
| Sequencing saturation | Fraction of reads that are duplicates of already seen molecules | [3](03_rna_sequencing.md) |
| Sequencing-based method | Spatial method that captures RNA on a barcoded surface and sequences it | [5](05_spatial_transcriptomics_visium.md) |
| Series / DataFrame | pandas 1-dimensional labelled array / labelled table | [6](06_python_data_stack_anndata.md) |
| Shape | Size of an array along each dimension | [6](06_python_data_stack_anndata.md) |
| Single-cell RNA-seq (scRNA-seq) | RNA sequencing of individual cells | [4](04_single_cell_rna_seq.md) |
| Single-nucleus RNA-seq (snRNA-seq) | RNA sequencing of isolated nuclei instead of whole cells | [4](04_single_cell_rna_seq.md) |
| Singular value decomposition (SVD) | Matrix method used to compute PCA efficiently | [9](09_pca_graphs_umap_clustering.md) |
| Sinus | Channel in a lymph node that carries lymph | [2](02_immune_system_lymph_node.md) |
| Skewed distribution | Distribution with a longer tail on one side | [8](08_qc_normalization.md) |
| Software license | Statement of what others may do with code | [7](07_reproducible_project.md) |
| Somatic hypermutation | Random mutation of antibody genes in germinal centre B cells | [2](02_immune_system_lymph_node.md) |
| Space Ranger | 10x Genomics software that turns Visium FASTQ files into a count matrix | [3](03_rna_sequencing.md) |
| Sparse matrix | Matrix with mostly zeros, stored as non-zero entries and positions | [3](03_rna_sequencing.md) |
| Spatial barcode | Barcode that identifies one spot position on the slide | [5](05_spatial_transcriptomics_visium.md) |
| Spatial transcriptomics | Methods that measure gene expression and keep the position of each measurement | [5](05_spatial_transcriptomics_visium.md) |
| SpatialData | scverse format for images, shapes, and tables of spatial data | [6](06_python_data_stack_anndata.md) |
| Spatially aware clustering | Clustering that uses both expression and location | [9](09_pca_graphs_umap_clustering.md) |
| Splice-aware aligner | Aligner that can map reads across exon junctions | [3](03_rna_sequencing.md) |
| Spot | 55 µm circle of capture oligos on a Visium slide | [5](05_spatial_transcriptomics_visium.md) |
| `src/` layout | Convention of placing the package one level below the project root | [7](07_reproducible_project.md) |
| Staging area | Changes selected for the next commit | [7](07_reproducible_project.md) |
| Standard deviation | Square root of the variance; common, non-robust measure of spread | [8](08_qc_normalization.md) |
| Stress-response genes | Genes activated by stress, for example during dissociation (`FOS`, `JUN`) | [4](04_single_cell_rna_seq.md) |
| Stromal cell | A non-immune cell that builds the structure of an organ | [2](02_immune_system_lymph_node.md) |
| t-SNE | Older 2D visualization method with similar goals to UMAP | [9](09_pca_graphs_umap_clustering.md) |
| Target sum | Total that each spot is scaled to (here 10,000) | [8](08_qc_normalization.md) |
| Tfh cell | T follicular helper cell; helps B cells in germinal centres | [2](02_immune_system_lymph_node.md) |
| Tissue optimization | Experiment that finds the best permeabilization time for a tissue | [5](05_spatial_transcriptomics_visium.md) |
| Total-count normalization | Scaling each spot to the same total count | [8](08_qc_normalization.md) |
| Transcription | Copying a gene's DNA into RNA | [1](01_cells_dna_genes_rna.md) |
| Transcription factor | A protein that binds DNA and increases or decreases transcription | [1](01_cells_dna_genes_rna.md) |
| Transcriptome | All RNA molecules in a cell or sample at one moment | [1](01_cells_dna_genes_rna.md) |
| Translation | Building a protein from an mRNA on a ribosome | [1](01_cells_dna_genes_rna.md) |
| Treg | Regulatory T cell; suppresses immune responses | [2](02_immune_system_lymph_node.md) |
| Type hint | Annotation of the expected type of a variable or return value | [7](07_reproducible_project.md) |
| UMAP | Method that places points in 2D so that graph neighbours lie close together | [9](09_pca_graphs_umap_clustering.md) |
| UMAP embedding | Two-dimensional placement of cells by expression similarity | [4](04_single_cell_rna_seq.md) |
| UMI | Unique molecular identifier: random sequence that labels one original molecule | [3](03_rna_sequencing.md) |
| UMI deduplication | Counting unique UMIs instead of reads, to remove PCR duplicates | [3](03_rna_sequencing.md) |
| Under-clustering / over-clustering | Merging different groups / splitting one group into several | [9](09_pca_graphs_umap_clustering.md) |
| `uns` | Unstructured data in a dictionary | [6](06_python_data_stack_anndata.md) |
| V(D)J sequencing | Sequencing of the variable regions of BCRs and TCRs | [4](04_single_cell_rna_seq.md) |
| Variance stabilization | Making the variance less dependent on the mean | [8](08_qc_normalization.md) |
| Vector | List of numbers; here, one spot's expression values | [9](09_pca_graphs_umap_clustering.md) |
| Vectorization | Applying an operation to a whole array at once | [6](06_python_data_stack_anndata.md) |
| Version control system | Software that records the history of changes to files | [7](07_reproducible_project.md) |
| Version specifier | Rule for allowed versions, for example `>=1.13.0` or `==1.9.1` | [7](07_reproducible_project.md) |
| View | Subset that points to the original data without copying it | [6](06_python_data_stack_anndata.md) |
| Virtual environment | Separate folder with its own Python and packages (`.venv`) | [7](07_reproducible_project.md) |
| Visium HD | Visium version with a continuous grid of 2 µm squares | [5](05_spatial_transcriptomics_visium.md) |
| Weighted graph / weight | Graph with a number on each edge | [9](09_pca_graphs_umap_clustering.md) |
| Working tree | The files as they are on disk | [7](07_reproducible_project.md) |
| YAML | Text format for configuration files | [7](07_reproducible_project.md) |
| z-score | Distance from the group mean in standard deviations | [8](08_qc_normalization.md) |
| Zarr | Folder-based storage format, suited to cloud storage | [6](06_python_data_stack_anndata.md) |
| λ (lambda) | The average number of events in a Poisson distribution | [4](04_single_cell_rna_seq.md) |
| Σ (sum) | Symbol for "sum over" | [8](08_qc_normalization.md) |