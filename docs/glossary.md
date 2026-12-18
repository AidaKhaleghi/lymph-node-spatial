# Glossary

All technical terms from the booklet, in alphabetical order. The chapter column shows where each term is first explained.

| Term | Definition | Chapter |
|---|---|---|
| 3′ / 5′ chemistry | Kits that read near the end or near the start of each RNA | [4](04_single_cell_rna_seq.md) |
| 3′ method | Sequencing method that reads near the poly(A) end of RNA | [3](03_rna_sequencing.md) |
| Absolute path | Full path from the drive or root folder | [7](07_reproducible_project.md) |
| Abstract | One-paragraph summary of a paper | [14](14_interpreting_results_reading_papers.md) |
| Abundance (*w*s,f) | Estimated number of cells of type f in spot s | [11](11_deconvolution_bayesian_models.md) |
| Adam | Gradient descent variant with adaptive step sizes | [11](11_deconvolution_bayesian_models.md) |
| Adapter | Known DNA sequence attached to fragment ends for sequencing | [3](03_rna_sequencing.md) |
| Adaptive immunity | Slower, antigen-specific immune response with memory | [2](02_immune_system_lymph_node.md) |
| Adjacency matrix | Table of edge weights between all pairs of nodes | [9](09_pca_graphs_umap_clustering.md) |
| Adjusted p-value | p-value corrected for multiple testing | [10](10_marker_genes_statistics.md) |
| Adjusted Rand index (ARI) | Similarity of two clusterings: 1 identical, about 0 random | [7](07_reproducible_project.md) |
| Afferent / efferent | Carrying towards / carrying away | [2](02_immune_system_lymph_node.md) |
| Affinity | Strength of binding between an antibody and its antigen | [2](02_immune_system_lymph_node.md) |
| Alignment | AnnData rule: slots linked to rows or columns are always subset together | [6](06_python_data_stack_anndata.md) |
| Alignment (mapping) | Finding the genome position that matches a read | [3](03_rna_sequencing.md) |
| Alternative hypothesis (H₁) | The statement that there is a difference | [10](10_marker_genes_statistics.md) |
| Ambient RNA | Free RNA in the cell suspension that enters all droplets | [4](04_single_cell_rna_seq.md) |
| Amortised inference | A neural network computes the guide's parameters from each data point | [11](11_deconvolution_bayesian_models.md) |
| Amplification bias | Unequal copying of different sequences during PCR | [3](03_rna_sequencing.md) |
| AnnData | Data matrix with aligned annotations for rows and columns | [6](06_python_data_stack_anndata.md) |
| Antibody | Y-shaped protein that binds one specific antigen | [2](02_immune_system_lymph_node.md) |
| Antigen | A molecule that the immune system can recognize | [2](02_immune_system_lymph_node.md) |
| Antigen presentation | Display of antigen fragments on MHC proteins for T cells | [2](02_immune_system_lymph_node.md) |
| Approximate posterior (guide, *q*) | The simpler distribution used in variational inference | [11](11_deconvolution_bayesian_models.md) |
| Array (`ndarray`) | NumPy grid of numbers of one data type | [6](06_python_data_stack_anndata.md) |
| `array_row`, `array_col` | Integer grid position of a spot | [5](05_spatial_transcriptomics_visium.md) |
| Axis | Dimension along which a function works (`axis=0` down rows, `axis=1` across columns) | [6](06_python_data_stack_anndata.md) |
| B-cell receptor (BCR) / T-cell receptor (TCR) | Antigen receptors on B and T cells | [2](02_immune_system_lymph_node.md) |
| Backed mode | Reading an h5ad file with `X` left on disk | [6](06_python_data_stack_anndata.md) |
| Barcode | DNA sequence that labels all molecules from one cell or spot | [3](03_rna_sequencing.md) |
| Batch | Samples processed together under the same technical conditions | [4](04_single_cell_rna_seq.md) |
| Batch correction | Methods that remove batch effects and keep biological differences | [4](04_single_cell_rna_seq.md) |
| Batch effect | Systematic technical difference between batches | [4](04_single_cell_rna_seq.md) |
| Bayes' theorem | Posterior ∝ likelihood × prior | [11](11_deconvolution_bayesian_models.md) |
| Bayesian statistics | Statistics that combines data with prior distributions over parameters | [11](11_deconvolution_bayesian_models.md) |
| Benjamini–Hochberg (BH) procedure | Method that controls the FDR | [10](10_marker_genes_statistics.md) |
| Bin | Group of neighbouring Visium HD squares combined into one unit | [5](05_spatial_transcriptomics_visium.md) |
| Bioconductor | Collection of R packages for genomics | [15](15_next_steps.md) |
| Bivariate spatial correlation | Correlation of one variable with the neighbour average of another | [13](13_neighbourhoods_niches.md) |
| Bonferroni correction | Dividing α by the number of tests; controls the FWER | [10](10_marker_genes_statistics.md) |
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
| Cellular neighbourhood | Niche defined by the composition around each cell or spot | [13](13_neighbourhoods_niches.md) |
| Cellular niche | Local tissue environment with a typical combination of cell types | [13](13_neighbourhoods_niches.md) |
| Chained assignment | Assigning through two selection steps; does not change the original | [6](06_python_data_stack_anndata.md) |
| Chemokine | Small secreted protein that attracts cells with the matching receptor | [2](02_immune_system_lymph_node.md) |
| Chemotaxis | Directed cell movement towards a higher chemokine concentration | [2](02_immune_system_lymph_node.md) |
| Cherry-picking | Showing only the most convincing examples | [14](14_interpreting_results_reading_papers.md) |
| Claim | General statement beyond one dataset | [14](14_interpreting_results_reading_papers.md) |
| Class switching | Change of a B cell's antibody class, keeping its antigen specificity | [2](02_immune_system_lymph_node.md) |
| Clonal expansion | Repeated division of a B or T cell after it recognizes its antigen | [2](02_immune_system_lymph_node.md) |
| Clustering | Dividing points into groups of similar points | [9](09_pca_graphs_umap_clustering.md) |
| Co-localization | Two cell types appearing in the same spots | [13](13_neighbourhoods_niches.md) |
| Co-occurrence | Ratio of finding one label near another at a given distance, compared with chance | [13](13_neighbourhoods_niches.md) |
| Colour-blind-safe palette | Colours that people with colour vision deficiency can tell apart | [14](14_interpreting_results_reading_papers.md) |
| Commit | Saved record of the state of all tracked files, with a message and an ID | [7](07_reproducible_project.md) |
| Community | Set of graph nodes with many internal and few external edges | [9](09_pca_graphs_umap_clustering.md) |
| Composition effect | Distortion of normalized values when a few genes take a large share of counts | [8](08_qc_normalization.md) |
| Compositional data | Data whose parts sum to a fixed total | [13](13_neighbourhoods_niches.md) |
| Configuration file | File that stores settings separately from code | [7](07_reproducible_project.md) |
| Confirmation bias | Favouring evidence that fits expectations | [14](14_interpreting_results_reading_papers.md) |
| Confounding | When two possible causes of a difference cannot be separated | [4](04_single_cell_rna_seq.md) |
| Control | Test with a known correct answer | [14](14_interpreting_results_reading_papers.md) |
| Converged | Training reached a point where more steps do not improve the fit | [11](11_deconvolution_bayesian_models.md) |
| Copy | Independent object with its own data | [6](06_python_data_stack_anndata.md) |
| Copy-on-write | pandas 3 behaviour: every selection acts as an independent object | [6](06_python_data_stack_anndata.md) |
| Cortex / paracortex / medulla | Outer B-cell zone / middle T-cell zone / inner zone of a lymph node | [2](02_immune_system_lymph_node.md) |
| Count | Number of RNA molecules detected for one gene in one spot or cell | [1](01_cells_dna_genes_rna.md) |
| Count matrix | Table of UMI counts: spots or cells × genes | [3](03_rna_sequencing.md) |
| Count splitting | Dividing counts into two parts: one for clustering, one for testing | [10](10_marker_genes_statistics.md) |
| Covariance / covariance matrix | Measure of how two variables vary together / table of it for all pairs | [9](09_pca_graphs_umap_clustering.md) |
| CPM | Counts per million: total-count normalization with target 1,000,000 | [8](08_qc_normalization.md) |
| Credible interval | Range that contains the parameter with a given posterior probability | [11](11_deconvolution_bayesian_models.md) |
| Cryostat | Instrument that cuts frozen tissue into thin sections | [5](05_spatial_transcriptomics_visium.md) |
| CSR / CSC format | Sparse matrix stored row by row / column by column | [6](06_python_data_stack_anndata.md) |
| Curse of dimensionality | In many dimensions, accumulated noise makes all distances similar | [9](09_pca_graphs_umap_clustering.md) |
| CytAssist | 10x instrument that transfers probes from a tissue slide to a Visium slide | [5](05_spatial_transcriptomics_visium.md) |
| Data type (`dtype`) | How each number is stored, for example `int64`, `float32`, `bool` | [6](06_python_data_stack_anndata.md) |
| `data`, `indices`, `indptr` | The three arrays of a CSR matrix | [6](06_python_data_stack_anndata.md) |
| Deconvolution | Estimating the cell-type mixture of each spot from reference signatures | [4](04_single_cell_rna_seq.md) |
| Degree | Number of edges of a node, or the sum of their weights | [9](09_pca_graphs_umap_clustering.md) |
| Delaunay triangulation | Graph that connects points into non-overlapping triangles | [12](12_spatial_statistics.md) |
| Density | Curve whose area over an interval gives the probability of that interval | [11](11_deconvolution_bayesian_models.md) |
| Dependency | Package that a project needs | [7](07_reproducible_project.md) |
| Descriptive / comparative / causal question | What is there / how groups differ / what causes what | [14](14_interpreting_results_reading_papers.md) |
| Detection efficiency (*y*s) | Spot-specific RNA capture level | [11](11_deconvolution_bayesian_models.md) |
| Detection rate (`pct_nz`) | Share of spots with a non-zero value for a gene | [10](10_marker_genes_statistics.md) |
| Development dependency | Package needed to work on a project, not to run the analysis | [7](07_reproducible_project.md) |
| Deviation | Difference between a value and the mean | [12](12_spatial_statistics.md) |
| Dictionary | Python object that maps keys to values | [6](06_python_data_stack_anndata.md) |
| Dimensionality reduction | Replacing many dimensions with fewer that keep the main structure | [9](09_pca_graphs_umap_clustering.md) |
| Direct / transitive dependency | Listed by you / needed by one of your dependencies | [7](07_reproducible_project.md) |
| Discrete / continuous variable | Takes separate values (counts) / any value in a range | [11](11_deconvolution_bayesian_models.md) |
| Dispersion | Variance divided by mean | [8](08_qc_normalization.md) |
| Dissociation | Separating a tissue into single cells | [4](04_single_cell_rna_seq.md) |
| Distribution | Description of how often each possible value occurs | [3](03_rna_sequencing.md) |
| DNA | Double-stranded molecule that stores genetic information as a sequence of A, C, G, T | [1](01_cells_dna_genes_rna.md) |
| Docstring | Text in triple quotes that documents a function | [7](07_reproducible_project.md) |
| Double dipping (circular analysis) | Using the same data to define groups and to test differences between them | [10](10_marker_genes_statistics.md) |
| Doublet | Droplet that contained two cells, which share one barcode | [4](04_single_cell_rna_seq.md) |
| Dropout | A gene expressed in a cell but not detected (0 UMIs) | [4](04_single_cell_rna_seq.md) |
| Editable mode | Installing a package as a link to its source folder | [7](07_reproducible_project.md) |
| Effect size | Measure of how large a difference is | [10](10_marker_genes_statistics.md) |
| Eigenvector / eigenvalue | Direction that a matrix only stretches / the stretch factor (variance for PCA) | [9](09_pca_graphs_umap_clustering.md) |
| ELBO (evidence lower bound) | Quantity that variational inference maximizes; the loss is its negative | [11](11_deconvolution_bayesian_models.md) |
| Elbow plot | Plot of explained variance per PC, used to choose the number of PCs | [9](09_pca_graphs_umap_clustering.md) |
| Enriched / depleted | More / fewer contacts than expected by chance | [13](13_neighbourhoods_niches.md) |
| Ensembl ID | Stable gene identifier, for example `ENSG00000156738` | [1](01_cells_dna_genes_rna.md) |
| Euclidean distance | Straight-line distance between two points | [9](09_pca_graphs_umap_clustering.md) |
| Evidence | Probability of the data over all parameter values | [11](11_deconvolution_bayesian_models.md) |
| Exchangeability | Assumption that all arrangements are equally likely under the null hypothesis | [12](12_spatial_statistics.md) |
| Exon / intron | Gene segments that are kept / removed during splicing | [1](01_cells_dna_genes_rna.md) |
| Explained variance ratio | Share of total variance captured by one PC | [9](09_pca_graphs_umap_clustering.md) |
| Factor / loading (NMF) | A group of co-occurring cell types / a cell type's weight in it | [13](13_neighbourhoods_niches.md) |
| False discovery rate (FDR) | Expected share of false positives among significant results | [10](10_marker_genes_statistics.md) |
| Family-wise error rate (FWER) | Probability of at least one false positive among all tests | [10](10_marker_genes_statistics.md) |
| FASTQ | Text format for reads: name, sequence, separator, quality | [3](03_rna_sequencing.md) |
| FDC | Follicular dendritic cell; stromal cell that holds antigen for B cells | [2](02_immune_system_lymph_node.md) |
| Feature / feature selection | Measured variable (gene) / choosing a subset of features | [8](08_qc_normalization.md) |
| FFPE | Formalin-fixed, paraffin-embedded: the standard way hospitals store tissue | [5](05_spatial_transcriptomics_visium.md) |
| Fiducial frame | Printed dot pattern around a capture area, used to align the image | [5](05_spatial_transcriptomics_visium.md) |
| Figure legend | Text that explains a figure: content, units, sample size, method | [14](14_interpreting_results_reading_papers.md) |
| First law of geography | Near things are more related than distant things (Tobler, 1970) | [12](12_spatial_statistics.md) |
| Fixation | Stopping biological processes and preserving tissue structure | [5](05_spatial_transcriptomics_visium.md) |
| Fixed threshold | Threshold chosen in advance, independent of the data | [8](08_qc_normalization.md) |
| Fold change | Ratio between two expression values | [8](08_qc_normalization.md) |
| Follicle | Round cluster of B cells in the cortex | [2](02_immune_system_lymph_node.md) |
| FRC | Fibroblastic reticular cell; stromal cell of the T-cell zone that produces CCL19 and CCL21 | [2](02_immune_system_lymph_node.md) |
| Fresh-frozen tissue | Tissue frozen quickly after collection to preserve RNA | [5](05_spatial_transcriptomics_visium.md) |
| Full-resolution / hires / lowres image | Original microscope image / smaller copies saved by Space Ranger | [5](05_spatial_transcriptomics_visium.md) |
| Gamma distribution | Continuous distribution for positive values, with shape and rate | [11](11_deconvolution_bayesian_models.md) |
| Gamma–Poisson mixture | Poisson counts whose rate is drawn from a Gamma distribution; gives the NB distribution | [11](11_deconvolution_bayesian_models.md) |
| Garden of forking paths | False positives from trying many analysis choices and reporting the best | [14](14_interpreting_results_reading_papers.md) |
| Gaussian process | Statistical model for smooth functions with distance-dependent correlation | [12](12_spatial_statistics.md) |
| Geary's C | Global measure of spatial autocorrelation based on differences between neighbours | [12](12_spatial_statistics.md) |
| Gel bead | Gel sphere carrying millions of oligos with one shared cell barcode | [4](04_single_cell_rna_seq.md) |
| GEM | Gel bead-in-emulsion: a droplet with one gel bead | [4](04_single_cell_rna_seq.md) |
| Gene | A section of DNA with instructions for one functional product | [1](01_cells_dna_genes_rna.md) |
| Gene annotation (GTF) | File with the positions of genes and exons on the reference genome | [3](03_rna_sequencing.md) |
| Gene expression | The use of a gene to produce RNA and protein | [1](01_cells_dna_genes_rna.md) |
| Gene expression space | Space with one dimension per gene, in which each spot is a point | [9](09_pca_graphs_umap_clustering.md) |
| Gene panel | Predefined list of genes that a targeted method measures | [5](05_spatial_transcriptomics_visium.md) |
| Gene symbol | Short, readable gene name; can change | [1](01_cells_dna_genes_rna.md) |
| Generalized linear model (GLM) | Regression model for counts and other non-normal data | [15](15_next_steps.md) |
| Genome | The complete DNA of an organism | [1](01_cells_dna_genes_rna.md) |
| Germinal centre | Structure in a follicle where B cells improve their antibodies | [2](02_immune_system_lymph_node.md) |
| Getis–Ord Gi\* | Local statistic that finds hotspots and coldspots | [12](12_spatial_statistics.md) |
| Git / GitHub | Version control system / website that hosts git repositories | [7](07_reproducible_project.md) |
| `.gitignore` | File listing what git should not track | [7](07_reproducible_project.md) |
| Global / local statistic | One value for the whole tissue / one value per spot | [12](12_spatial_statistics.md) |
| Gradient / gradient descent | Rate of change of the loss / repeatedly stepping against it | [11](11_deconvolution_bayesian_models.md) |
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
| Hotspot / coldspot | Region of high values / low values surrounded by similar values | [12](12_spatial_statistics.md) |
| Housekeeping gene | A gene expressed in almost all cells | [1](01_cells_dna_genes_rna.md) |
| Hypothesis test | Formal procedure to decide whether data contradict a "no difference" statement | [10](10_marker_genes_statistics.md) |
| Imaging-based method | Spatial method that detects RNA in place with fluorescent probes | [5](05_spatial_transcriptomics_visium.md) |
| Immune system | Cells, tissues, and molecules that protect the body against infection and damage | [2](02_immune_system_lymph_node.md) |
| Immunohistochemistry (IHC) / immunofluorescence (IF) | Staining proteins in tissue with antibodies, visible by colour / by fluorescence | [14](14_interpreting_results_reading_papers.md) |
| In situ hybridization | Binding of probes to RNA inside the tissue | [5](05_spatial_transcriptomics_visium.md) |
| In-place modification | A function changes its input object instead of returning a new one | [6](06_python_data_stack_anndata.md) |
| Independence | One observation gives no information about another | [10](10_marker_genes_statistics.md) |
| Independent validation | Confirmation with a different measurement or dataset | [14](14_interpreting_results_reading_papers.md) |
| Index (pandas) | Row labels of a Series or DataFrame | [6](06_python_data_stack_anndata.md) |
| Indexing | Selecting part of an array or table | [6](06_python_data_stack_anndata.md) |
| Innate immunity | Fast, general immune response without memory | [2](02_immune_system_lymph_node.md) |
| Integration (samples) | Aligning several samples so that the same cell types match | [15](15_next_steps.md) |
| Interaction matrix | Counts of neighbour pairs between every two labels | [13](13_neighbourhoods_niches.md) |
| Interferon | Signalling protein released after virus detection | [2](02_immune_system_lymph_node.md) |
| Interferon-stimulated gene (ISG) | Gene activated by interferon signalling | [2](02_immune_system_lymph_node.md) |
| Interpretation | What an observation means, based on prior knowledge | [14](14_interpreting_results_reading_papers.md) |
| Isotype (antibody class) | IgM, IgD, IgG, IgA, or IgE; set by the heavy-chain constant region | [2](02_immune_system_lymph_node.md) |
| JSON | Text format for structured data; used by notebook files | [7](07_reproducible_project.md) |
| k-means clustering | Clustering by repeatedly assigning points to the nearest of k centres | [13](13_neighbourhoods_niches.md) |
| k-nearest-neighbour (kNN) graph | Graph that connects each node to its k closest nodes | [9](09_pca_graphs_umap_clustering.md) |
| Knee plot | Ranked UMI counts per barcode on log scales, used for cell calling | [4](04_single_cell_rna_seq.md) |
| Layer | Alternative matrix with the same shape as `X` | [6](06_python_data_stack_anndata.md) |
| Leiden algorithm | Community detection method that guarantees connected communities | [9](09_pca_graphs_umap_clustering.md) |
| Length scale | Distance over which values stay similar | [12](12_spatial_statistics.md) |
| Leukocyte | White blood cell; any immune cell | [2](02_immune_system_lymph_node.md) |
| Library / package | Collection of reusable code / its installable form | [6](06_python_data_stack_anndata.md) |
| Library ID | Name of a sample in `adata.uns["spatial"]` | [5](05_spatial_transcriptomics_visium.md) |
| Library size | Total UMI count of one spot or cell (`total_counts`) | [3](03_rna_sequencing.md) |
| Ligand | Molecule from one cell that binds a receptor on another | [13](13_neighbourhoods_niches.md) |
| Ligand–receptor analysis | Search for ligand and receptor pairs expressed by nearby cell types | [13](13_neighbourhoods_niches.md) |
| Likelihood | Probability of the observed data for a given parameter value | [11](11_deconvolution_bayesian_models.md) |
| Lineage | A group of cell types that develop from the same precursor cell | [2](02_immune_system_lymph_node.md) |
| LISA | Local indicator of spatial association | [12](12_spatial_statistics.md) |
| lncRNA | Long non-coding RNA: longer than 200 bases, not translated | [1](01_cells_dna_genes_rna.md) |
| Loading | A gene's weight in a principal component | [9](09_pca_graphs_umap_clustering.md) |
| `.loc` / `.iloc` | Select by label / by position | [6](06_python_data_stack_anndata.md) |
| Local Moran's I | Per-spot version of Moran's I | [12](12_spatial_statistics.md) |
| Lock file | File with the exact versions and hashes of all packages (`uv.lock`) | [7](07_reproducible_project.md) |
| Log fold change (logFC) | log₂ ratio of expression in a group and outside it | [10](10_marker_genes_statistics.md) |
| Log scale | Axis on which equal distances mean equal ratios | [8](08_qc_normalization.md) |
| Log-likelihood | Logarithm of the likelihood; a sum over observations | [11](11_deconvolution_bayesian_models.md) |
| Louvain algorithm | Older community detection method; can produce poorly connected communities | [9](09_pca_graphs_umap_clustering.md) |
| Lymph | Fluid that collects in lymphatic vessels | [2](02_immune_system_lymph_node.md) |
| MAD (median absolute deviation) | Median of the absolute distances from the median; robust spread | [8](08_qc_normalization.md) |
| MAD rule | Threshold at median − k·MAD, usually on log values | [8](08_qc_normalization.md) |
| Manifold | Shape that is locally flat but can be curved as a whole | [9](09_pca_graphs_umap_clustering.md) |
| Mantle zone | Ring of naive B cells around a germinal centre | [2](02_immune_system_lymph_node.md) |
| Marker gene | A gene expressed mainly in one cell type or region | [1](01_cells_dna_genes_rna.md) |
| Maximum likelihood estimation | Choosing the parameter value with the highest likelihood | [11](11_deconvolution_bayesian_models.md) |
| Mean / variance | Average value / measure of spread around the average | [3](03_rna_sequencing.md) |
| Median | Middle value after sorting | [8](08_qc_normalization.md) |
| Memory B cell | Long-lived B cell that reacts fast to a known antigen | [2](02_immune_system_lymph_node.md) |
| Method of moments | Estimating parameters by matching observed mean and variance | [11](11_deconvolution_bayesian_models.md) |
| MHC / HLA | Proteins that present antigen fragments to T cells; HLA in humans | [2](02_immune_system_lymph_node.md) |
| Microfluidic chip | Device with very thin channels that forms droplets | [4](04_single_cell_rna_seq.md) |
| `min_dist` | UMAP parameter that sets how tightly points can be packed | [9](09_pca_graphs_umap_clustering.md) |
| Minimal code example | Shortest code that still reproduces a problem | [15](15_next_steps.md) |
| MIT License | Permissive open-source license that allows reuse with attribution | [7](07_reproducible_project.md) |
| Mixed model | Model with fixed effects (for example a condition) and random effects (for example a donor) | [15](15_next_steps.md) |
| Modularity (Q) | Measure of how much a division has more internal edges than expected by chance | [9](09_pca_graphs_umap_clustering.md) |
| Module | Part of a package, for example `sc.pp` | [6](06_python_data_stack_anndata.md) |
| Moran scatterplot | Plot of each spot's value against its spatial lag; slope ≈ Moran's I | [12](12_spatial_statistics.md) |
| Moran's I | Global measure of spatial autocorrelation based on deviations from the mean | [12](12_spatial_statistics.md) |
| mRNA | Messenger RNA: the RNA copy of a protein-coding gene | [1](01_cells_dna_genes_rna.md) |
| Multi-mapping read | Read that matches several genome positions equally well | [3](03_rna_sequencing.md) |
| Multiple testing problem | Many tests produce many false positives by chance | [10](10_marker_genes_statistics.md) |
| `n_rings` | Number of grid rings counted as neighbours | [12](12_spatial_statistics.md) |
| `__name__ == "__main__"` | Check that is true only for the file run directly | [7](07_reproducible_project.md) |
| `NaN` | Not a number: marks a missing value | [6](06_python_data_stack_anndata.md) |
| Natural logarithm (ln) | Logarithm with base e ≈ 2.718 | [8](08_qc_normalization.md) |
| nbstripout | Tool that removes notebook outputs before commits | [7](07_reproducible_project.md) |
| Negative binomial distribution | Count distribution that allows variance larger than the mean | [3](03_rna_sequencing.md) |
| Neighbourhood enrichment | Permutation test of whether two labels touch more or less than chance | [13](13_neighbourhoods_niches.md) |
| Neural network | Flexible function with many adjustable numbers | [11](11_deconvolution_bayesian_models.md) |
| Non-negative least squares (NNLS) | Finding non-negative coefficients that best fit data in squared distance | [11](11_deconvolution_bayesian_models.md) |
| Non-negative matrix factorization (NMF) | Describing a non-negative table as the product of two smaller non-negative tables | [13](13_neighbourhoods_niches.md) |
| Non-parametric test | Test that does not assume a specific distribution | [10](10_marker_genes_statistics.md) |
| Normal distribution | Symmetric, bell-shaped distribution | [10](10_marker_genes_statistics.md) |
| Normalization | Removing technical scale differences between spots | [8](08_qc_normalization.md) |
| Null hypothesis (H₀) | The statement of no difference | [10](10_marker_genes_statistics.md) |
| Null model | Description of what data would look like without the effect of interest | [13](13_neighbourhoods_niches.md) |
| `obs` / `var` | AnnData tables for observations (spots) / variables (genes) | [6](06_python_data_stack_anndata.md) |
| Observation | What the data show, stated with numbers | [14](14_interpreting_results_reading_papers.md) |
| `obsm` / `varm` | Multi-dimensional arrays per spot / per gene | [6](06_python_data_stack_anndata.md) |
| `obsp` | Pairwise spots × spots matrices, such as graphs | [6](06_python_data_stack_anndata.md) |
| OCT | Gel used to embed frozen tissue for cutting | [5](05_spatial_transcriptomics_visium.md) |
| Oligo-dT primer | Primer made of T bases; binds the poly(A) tail of mRNA | [3](03_rna_sequencing.md) |
| Oligonucleotide (oligo) | Short synthetic DNA strand | [4](04_single_cell_rna_seq.md) |
| Omics | Measurements of all molecules of one kind (genomics, transcriptomics, proteomics) | [6](06_python_data_stack_anndata.md) |
| One-hot encoding | Table with one column per category and a 1 in the column of each item's category | [13](13_neighbourhoods_niches.md) |
| One-versus-rest | Comparing one group with all other observations combined | [10](10_marker_genes_statistics.md) |
| Orthogonal | At a right angle; carrying no overlapping information | [9](09_pca_graphs_umap_clustering.md) |
| Outlier | Value far from the bulk of the data | [8](08_qc_normalization.md) |
| Overdispersion | Variance larger than the mean in count data | [3](03_rna_sequencing.md) |
| Overdispersion (1/α) | Strength of extra variance beyond Poisson in an NB distribution | [11](11_deconvolution_bayesian_models.md) |
| p-hacking | Choosing analyses to reach small p-values | [14](14_interpreting_results_reading_papers.md) |
| p-value | Probability of a result at least as extreme as observed, if H₀ were true | [10](10_marker_genes_statistics.md) |
| Paired-end sequencing | Reading each fragment from both ends (Read 1, Read 2) | [3](03_rna_sequencing.md) |
| Parameter | Number that sets the shape of a distribution | [11](11_deconvolution_bayesian_models.md) |
| `pathlib.Path` | Python object for file paths on any operating system | [7](07_reproducible_project.md) |
| Pathogen | An organism that causes disease | [2](02_immune_system_lymph_node.md) |
| Pathologist | Doctor who diagnoses disease from tissue | [5](05_spatial_transcriptomics_visium.md) |
| PCR | Polymerase chain reaction: repeated cycles that copy DNA | [3](03_rna_sequencing.md) |
| Peak (mode) / valley | Bin with more / fewer values than its neighbours | [8](08_qc_normalization.md) |
| Permeabilization | Making cell membranes porous so that RNA can leave the cells | [5](05_spatial_transcriptomics_visium.md) |
| Permutation test | Test that builds the null distribution by shuffling values | [12](12_spatial_statistics.md) |
| Phagocytosis | Taking a particle into a cell and digesting it | [2](02_immune_system_lymph_node.md) |
| Phred quality score | Q = −10·log₁₀(p), where p is the probability of a wrong base | [3](03_rna_sequencing.md) |
| Pinning | Fixing a package to one exact version | [7](07_reproducible_project.md) |
| `pip freeze` | Command that lists the exact versions of all installed packages | [7](07_reproducible_project.md) |
| Pixel | One point of a digital image | [5](05_spatial_transcriptomics_visium.md) |
| Plasma cell | B cell specialized in secreting large amounts of antibody | [2](02_immune_system_lymph_node.md) |
| Plate-based method | Single-cell method with one cell per well, for example Smart-seq2 | [4](04_single_cell_rna_seq.md) |
| Poisson distribution | Count distribution where variance equals mean | [3](03_rna_sequencing.md) |
| Poly(A) tail | Chain of adenine bases at the end of most mRNAs; used to capture RNA | [1](01_cells_dna_genes_rna.md) |
| Positive / negative autocorrelation | Neighbours similar / neighbours opposite | [12](12_spatial_statistics.md) |
| Positive / negative control | Test that should / should not give a result | [14](14_interpreting_results_reading_papers.md) |
| Posterior | Distribution of a parameter after seeing the data | [11](11_deconvolution_bayesian_models.md) |
| Posterior mean | Average of the posterior distribution | [11](11_deconvolution_bayesian_models.md) |
| Power | Probability of rejecting H₀ when there is a real difference | [10](10_marker_genes_statistics.md) |
| Preprint | Paper shared publicly before peer review | [15](15_next_steps.md) |
| Primer | Short single-stranded DNA that gives an enzyme a starting point | [3](03_rna_sequencing.md) |
| Principal component (PC) | One of these directions | [9](09_pca_graphs_umap_clustering.md) |
| Principal component analysis (PCA) | Method that finds orthogonal directions of largest variance | [9](09_pca_graphs_umap_clustering.md) |
| Prior | Distribution of a parameter before seeing the data | [11](11_deconvolution_bayesian_models.md) |
| Probe | Short DNA or RNA strand that binds one specific target sequence | [5](05_spatial_transcriptomics_visium.md) |
| Proportion | Abundance of one type divided by the spot's total | [13](13_neighbourhoods_niches.md) |
| Pseudo-random number generator | Algorithm that produces random-looking numbers from a seed | [7](07_reproducible_project.md) |
| Pseudobulk | Summing counts per sample and group, to compare samples | [10](10_marker_genes_statistics.md) |
| Pseudocount | Number added before a logarithm to avoid log(0) | [8](08_qc_normalization.md) |
| Pseudoreplication | Treating many measurements from one sample as independent samples | [10](10_marker_genes_statistics.md) |
| pytest | Standard Python tool for running tests | [15](15_next_steps.md) |
| q05 / q95 | 5% / 95% quantiles of the posterior | [11](11_deconvolution_bayesian_models.md) |
| Quality control (QC) | Finding and removing unreliable measurements before analysis | [8](08_qc_normalization.md) |
| Quantile / percentile | Value below which a given share of the data lies | [8](08_qc_normalization.md) |
| R | Programming language for statistics | [8](08_qc_normalization.md) |
| Random variable | Quantity whose value is uncertain | [11](11_deconvolution_bayesian_models.md) |
| Rank / tie | Position of a value after sorting / equal values sharing a rank | [10](10_marker_genes_statistics.md) |
| Read | Base sequence reported for one fragment | [3](03_rna_sequencing.md) |
| Receptor | Protein that binds a ligand and passes a signal into the cell | [13](13_neighbourhoods_niches.md) |
| Reference genome | Standard DNA sequence of a species, for example GRCh38 | [3](03_rna_sequencing.md) |
| Reference mapping | Labelling new cells by similarity to an annotated reference | [4](04_single_cell_rna_seq.md) |
| Regression | Explaining a measured value as a function of known variables | [11](11_deconvolution_bayesian_models.md) |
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
| Robust | Unchanged across reasonable analysis choices | [14](14_interpreting_results_reading_papers.md) |
| Robust statistic | Statistic that a few extreme values barely change | [8](08_qc_normalization.md) |
| Row-standardization | Dividing each row of *W* by its sum, so each row sums to 1 | [12](12_spatial_statistics.md) |
| Scale bar | Bar of known length on an image or map | [14](14_interpreting_results_reading_papers.md) |
| Scale factor | Number that converts full-resolution coordinates to a smaller image | [5](05_spatial_transcriptomics_visium.md) |
| Scaling | Setting each gene to variance 1 before PCA | [9](09_pca_graphs_umap_clustering.md) |
| Score (PCA) | A spot's coordinate on a principal component | [9](09_pca_graphs_umap_clustering.md) |
| scverse | Group of open-source Python projects for single-cell and spatial omics | [6](06_python_data_stack_anndata.md) |
| Secondary lymphoid organs | Organs where adaptive immune responses start: lymph nodes, tonsils, spleen | [4](04_single_cell_rna_seq.md) |
| Seed | Starting value of a pseudo-random number generator | [7](07_reproducible_project.md) |
| Semantic versioning | `MAJOR.MINOR.PATCH` version numbers that signal the size of a change | [7](07_reproducible_project.md) |
| Sensitivity analysis | Repeating an analysis with other reasonable choices | [14](14_interpreting_results_reading_papers.md) |
| Sequencing by synthesis | Illumina method that reads one base per cycle with fluorescent nucleotides | [3](03_rna_sequencing.md) |
| Sequencing depth | Number of reads per sample, cell, or spot | [3](03_rna_sequencing.md) |
| Sequencing library | Final collection of DNA fragments with adapters, ready for sequencing | [3](03_rna_sequencing.md) |
| Sequencing saturation | Fraction of reads that are duplicates of already seen molecules | [3](03_rna_sequencing.md) |
| Sequencing-based method | Spatial method that captures RNA on a barcoded surface and sequences it | [5](05_spatial_transcriptomics_visium.md) |
| Series / DataFrame | pandas 1-dimensional labelled array / labelled table | [6](06_python_data_stack_anndata.md) |
| Shape | Size of an array along each dimension | [6](06_python_data_stack_anndata.md) |
| Signature | Expected expression of every gene in one cell of a given type | [11](11_deconvolution_bayesian_models.md) |
| Significance level (α) | Threshold below which a p-value leads to rejecting H₀ (usually 0.05) | [10](10_marker_genes_statistics.md) |
| Single-cell RNA-seq (scRNA-seq) | RNA sequencing of individual cells | [4](04_single_cell_rna_seq.md) |
| Single-nucleus RNA-seq (snRNA-seq) | RNA sequencing of isolated nuclei instead of whole cells | [4](04_single_cell_rna_seq.md) |
| Singular value decomposition (SVD) | Matrix method used to compute PCA efficiently | [9](09_pca_graphs_umap_clustering.md) |
| Sinus | Channel in a lymph node that carries lymph | [2](02_immune_system_lymph_node.md) |
| Skewed distribution | Distribution with a longer tail on one side | [8](08_qc_normalization.md) |
| Software license | Statement of what others may do with code | [7](07_reproducible_project.md) |
| Somatic hypermutation | Random mutation of antibody genes in germinal centre B cells | [2](02_immune_system_lymph_node.md) |
| Space Ranger | 10x Genomics software that turns Visium FASTQ files into a count matrix | [3](03_rna_sequencing.md) |
| Sparse matrix | Matrix with mostly zeros, stored as non-zero entries and positions | [3](03_rna_sequencing.md) |
| Spatial autocorrelation | Correlation of a variable with itself across space | [12](12_spatial_statistics.md) |
| Spatial barcode | Barcode that identifies one spot position on the slide | [5](05_spatial_transcriptomics_visium.md) |
| Spatial graph | Graph whose edges connect neighbouring locations | [12](12_spatial_statistics.md) |
| Spatial lag | Weighted average of a spot's neighbours' values | [12](12_spatial_statistics.md) |
| Spatial transcriptomics | Methods that measure gene expression and keep the position of each measurement | [5](05_spatial_transcriptomics_visium.md) |
| Spatial weight matrix (*W*) | Matrix of neighbour weights between all pairs of spots | [12](12_spatial_statistics.md) |
| SpatialData | scverse format for images, shapes, and tables of spatial data | [6](06_python_data_stack_anndata.md) |
| Spatially aware clustering | Clustering that uses both expression and location | [9](09_pca_graphs_umap_clustering.md) |
| Spearman correlation | Correlation of the ranks of two variables | [13](13_neighbourhoods_niches.md) |
| Splice-aware aligner | Aligner that can map reads across exon junctions | [3](03_rna_sequencing.md) |
| Spot | 55 µm circle of capture oligos on a Visium slide | [5](05_spatial_transcriptomics_visium.md) |
| `src/` layout | Convention of placing the package one level below the project root | [7](07_reproducible_project.md) |
| Staging area | Changes selected for the next commit | [7](07_reproducible_project.md) |
| Standard deviation | Square root of the variance; common, non-robust measure of spread | [8](08_qc_normalization.md) |
| Standard error | Measure of how much a mean varies between repeated samples | [10](10_marker_genes_statistics.md) |
| Stress-response genes | Genes activated by stress, for example during dissociation (`FOS`, `JUN`) | [4](04_single_cell_rna_seq.md) |
| Stromal cell | A non-immune cell that builds the structure of an organ | [2](02_immune_system_lymph_node.md) |
| Supplementary material | Extra figures, tables, and methods published with a paper | [14](14_interpreting_results_reading_papers.md) |
| t-SNE | Older 2D visualization method with similar goals to UMAP | [9](09_pca_graphs_umap_clustering.md) |
| t-test / Welch's t-test | Test comparing two means / version allowing unequal variances | [10](10_marker_genes_statistics.md) |
| Target sum | Total that each spot is scaled to (here 10,000) | [8](08_qc_normalization.md) |
| Technology effect (*m*g) | Gene-specific detection difference between Visium and single-cell data | [11](11_deconvolution_bayesian_models.md) |
| Test (software) | Small function that checks one behaviour of code with an `assert` | [15](15_next_steps.md) |
| Test statistic | One number that summarizes how far the data are from H₀ | [10](10_marker_genes_statistics.md) |
| Tfh cell | T follicular helper cell; helps B cells in germinal centres | [2](02_immune_system_lymph_node.md) |
| Tissue optimization | Experiment that finds the best permeabilization time for a tissue | [5](05_spatial_transcriptomics_visium.md) |
| Total-count normalization | Scaling each spot to the same total count | [8](08_qc_normalization.md) |
| Transcription | Copying a gene's DNA into RNA | [1](01_cells_dna_genes_rna.md) |
| Transcription factor | A protein that binds DNA and increases or decreases transcription | [1](01_cells_dna_genes_rna.md) |
| Transcriptome | All RNA molecules in a cell or sample at one moment | [1](01_cells_dna_genes_rna.md) |
| Translation | Building a protein from an mRNA on a ribosome | [1](01_cells_dna_genes_rna.md) |
| Treg | Regulatory T cell; suppresses immune responses | [2](02_immune_system_lymph_node.md) |
| Triangulation | Supporting a conclusion with independent lines of evidence | [14](14_interpreting_results_reading_papers.md) |
| Type hint | Annotation of the expected type of a variable or return value | [7](07_reproducible_project.md) |
| Type I error (false positive) | Rejecting H₀ when it is true | [10](10_marker_genes_statistics.md) |
| Type II error (false negative) | Not rejecting H₀ when it is false | [10](10_marker_genes_statistics.md) |
| UMAP | Method that places points in 2D so that graph neighbours lie close together | [9](09_pca_graphs_umap_clustering.md) |
| UMAP embedding | Two-dimensional placement of cells by expression similarity | [4](04_single_cell_rna_seq.md) |
| UMI | Unique molecular identifier: random sequence that labels one original molecule | [3](03_rna_sequencing.md) |
| UMI deduplication | Counting unique UMIs instead of reads, to remove PCR duplicates | [3](03_rna_sequencing.md) |
| Under-clustering / over-clustering | Merging different groups / splitting one group into several | [9](09_pca_graphs_umap_clustering.md) |
| `uns` | Unstructured data in a dictionary | [6](06_python_data_stack_anndata.md) |
| V(D)J sequencing | Sequencing of the variable regions of BCRs and TCRs | [4](04_single_cell_rna_seq.md) |
| Variance stabilization | Making the variance less dependent on the mean | [8](08_qc_normalization.md) |
| Variational inference | Approximating a posterior with a simpler distribution | [11](11_deconvolution_bayesian_models.md) |
| Vector | List of numbers; here, one spot's expression values | [9](09_pca_graphs_umap_clustering.md) |
| Vectorization | Applying an operation to a whole array at once | [6](06_python_data_stack_anndata.md) |
| Version control system | Software that records the history of changes to files | [7](07_reproducible_project.md) |
| Version specifier | Rule for allowed versions, for example `>=1.13.0` or `==1.9.1` | [7](07_reproducible_project.md) |
| View | Subset that points to the original data without copying it | [6](06_python_data_stack_anndata.md) |
| Virtual environment | Separate folder with its own Python and packages (`.venv`) | [7](07_reproducible_project.md) |
| Visium HD | Visium version with a continuous grid of 2 µm squares | [5](05_spatial_transcriptomics_visium.md) |
| Volcano plot | Plot of logFC against −log₁₀ p-value for all genes | [10](10_marker_genes_statistics.md) |
| Weighted graph / weight | Graph with a number on each edge | [9](09_pca_graphs_umap_clustering.md) |
| Wilcoxon rank-sum test (Mann–Whitney U) | Test comparing two groups by the ranks of their values | [10](10_marker_genes_statistics.md) |
| Workflow manager | Tool that runs a pipeline of steps and reruns only changed parts (Snakemake, Nextflow) | [15](15_next_steps.md) |
| Working tree | The files as they are on disk | [7](07_reproducible_project.md) |
| YAML | Text format for configuration files | [7](07_reproducible_project.md) |
| z-score | Distance from the group mean in standard deviations | [8](08_qc_normalization.md) |
| Zarr | Folder-based storage format, suited to cloud storage | [6](06_python_data_stack_anndata.md) |
| λ (lambda) | The average number of events in a Poisson distribution | [4](04_single_cell_rna_seq.md) |
| Σ (sum) | Symbol for "sum over" | [8](08_qc_normalization.md) |