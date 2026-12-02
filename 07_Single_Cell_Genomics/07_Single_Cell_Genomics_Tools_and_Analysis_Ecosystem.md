
# 07. Single-Cell Genomics Tools and Analysis Ecosystem

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Identify the major tools used in single-cell RNA-seq analysis.
- Understand the purpose of Cell Ranger.
- Understand the roles of Seurat and Scanpy.
- Identify tools used for quality control, normalisation, clustering and visualisation.
- Understand the purpose of doublet detection tools.
- Identify tools used for cell-type annotation and differential expression.
- Understand the role of integration and batch correction tools.
- Distinguish between command-line tools, R packages and Python packages.
- Select appropriate tools for different stages of a single-cell analysis workflow.

---

## 2. Introduction

Single-cell RNA sequencing produces large datasets containing gene-expression measurements from individual cells.

These datasets require several computational steps before biological interpretation.

Different tools are designed for different stages of the workflow.

For example:

- Cell Ranger processes sequencing data generated using supported 10x Genomics workflows.
- Seurat provides an R-based framework for single-cell analysis.
- Scanpy provides a Python-based framework for single-cell analysis.
- FastQC evaluates raw sequencing read quality.
- Scrublet and DoubletFinder identify potential doublets.
- Harmony and fastMNN help address batch-associated variation.

No single tool performs every task in a complete single-cell analysis.

The tools must be selected according to the data format, experimental platform and research objective.

---

## 3. Overview of the single-cell analysis workflow

A typical single-cell RNA-seq computational workflow contains the following stages:

1. Raw sequencing data generation.
2. Read quality assessment.
3. Sequencing data processing.
4. Gene-expression matrix generation.
5. Quality control.
6. Normalisation.
7. Feature selection.
8. Dimensionality reduction.
9. Clustering.
10. Cell-type annotation.
11. Differential expression analysis.
12. Biological interpretation.

### Workflow overview

```text
Raw sequencing data
        |
        v
FASTQ files
        |
        v
Read quality assessment
        |
        v
Cell Ranger or another compatible processing pipeline
        |
        v
Gene-expression matrix
        |
        v
Seurat or Scanpy
        |
        v
Quality control
        |
        v
Normalisation
        |
        v
Highly variable gene selection
        |
        v
PCA
        |
        v
Neighbourhood graph
        |
        v
Clustering
        |
        v
UMAP / t-SNE visualisation
        |
        v
Cell-type annotation
        |
        v
Differential expression
        |
        v
Biological interpretation
```

This is a simplified workflow. The exact order and available steps depend on the experimental technology and analysis objective.

---

## 4. Tools for sequencing quality control

Before analysing gene-expression matrices, sequencing read quality should be assessed.

### 4.1 FastQC

FastQC is a widely used tool for evaluating sequencing read quality.

It analyses FASTQ files and generates an HTML report.

Common quality-control metrics include:

- Per-base sequence quality.
- Per-sequence quality scores.
- GC content.
- Sequence length distribution.
- Adapter content.
- Overrepresented sequences.

FastQC does not perform single-cell clustering or generate a gene-expression matrix.

It evaluates the quality of sequencing reads.

**Website:**  
https://www.bioinformatics.babraham.ac.uk/projects/fastqc/

### Example command

```bash
fastqc sample_R1.fastq.gz sample_R2.fastq.gz
```

To save reports in a separate directory:

```bash
mkdir -p fastqc_results

fastqc \
    sample_R1.fastq.gz \
    sample_R2.fastq.gz \
    -o fastqc_results
```

### 4.2 MultiQC

MultiQC combines quality-control reports from multiple samples into one report.

It can collect results from tools such as:

- FastQC.
- STAR.
- Salmon.
- Cutadapt.
- Other supported bioinformatics tools.

Example:

```bash
multiqc fastqc_results/
```

This is useful when analysing multiple sequencing samples.

**Website:**  
https://multiqc.info/

---

## 5. Tools for single-cell sequencing data processing

Raw sequencing reads must be processed to identify cell-associated transcripts and generate gene-expression matrices.

### 5.1 Cell Ranger

Cell Ranger is a software suite developed by 10x Genomics.

It processes sequencing data generated using supported 10x Genomics single-cell workflows.

Its functions include:

- FASTQ processing.
- Read alignment.
- Cell barcode identification.
- UMI processing.
- Gene-expression quantification.
- Cell-associated barcode identification.
- Feature-barcode matrix generation.

A common workflow is:

```text
FASTQ files
     |
     v
Cell Ranger count
     |
     v
Read alignment and UMI processing
     |
     v
Cell identification
     |
     v
Feature-barcode matrix
```

### Common Cell Ranger commands

Check the installed version:

```bash
cellranger --version
```

Run a gene-expression analysis:

```bash
cellranger count \
    --id=sample_01 \
    --transcriptome=/path/to/reference \
    --fastqs=/path/to/fastq \
    --sample=sample_01
```

The paths and sample name must be replaced with the actual locations and names.

The reference transcriptome must be compatible with the organism and assay.

**Important:** Cell Ranger is designed for supported 10x Genomics workflows. Other single-cell platforms may require different processing tools.

**Website:**  
https://www.10xgenomics.com/support/software/cell-ranger

---

## 6. Main frameworks for single-cell RNA-seq analysis

Two widely used analysis frameworks are:

1. Seurat — R.
2. Scanpy — Python.

Both support many common single-cell analysis tasks.

### 6.1 Seurat

Seurat is an R package developed for single-cell genomics analysis.

It supports:

- Data import.
- Quality control.
- Normalisation.
- Feature selection.
- Dimensionality reduction.
- Clustering.
- Visualisation.
- Differential expression.
- Data integration.
- Cell annotation workflows.

**Website:**  
https://satijalab.org/seurat/

### Installing Seurat

Open R or RStudio:

```r
install.packages("Seurat")
```

Load the package:

```r
library(Seurat)
```

Check the installed version:

```r
packageVersion("Seurat")
```

### Importing a 10x matrix

```r
library(Seurat)

data_matrix <- Read10X(
    data.dir = "filtered_feature_bc_matrix/"
)
```

Create a Seurat object:

```r
seurat_object <- CreateSeuratObject(
    counts = data_matrix,
    project = "SingleCell_Project"
)
```

Inspect the object:

```r
seurat_object
```

### 6.2 Scanpy

Scanpy is a Python-based toolkit for analysing single-cell gene-expression data.

It is built around the AnnData data structure.

It supports:

- Data import.
- Quality control.
- Normalisation.
- Highly variable gene selection.
- Dimensionality reduction.
- Clustering.
- Visualisation.
- Differential expression.

**Website:**  
https://scanpy.readthedocs.io/

### Installing Scanpy

Using pip:

```bash
pip install scanpy
```

Import the package:

```python
import scanpy as sc
```

Check the version:

```python
print(sc.__version__)
```

### Importing a 10x matrix

```python
adata = sc.read_10x_mtx(
    "filtered_feature_bc_matrix/",
    var_names="gene_symbols",
    cache=True
)
```

Inspect the object:

```python
print(adata)
```

---

## 7. Seurat versus Scanpy

Both tools perform many similar analytical tasks, but they use different programming languages and data structures.

| Feature | Seurat | Scanpy |
|---|---|---|
| Programming language | R | Python |
| Main data structure | Seurat object | AnnData |
| Data import | Read10X() | read_10x_mtx() |
| Quality control | PercentageFeatureSet(), subset() | sc.pp.calculate_qc_metrics() |
| Normalisation | NormalizeData() | sc.pp.normalize_total() |
| Feature selection | FindVariableFeatures() | sc.pp.highly_variable_genes() |
| PCA | RunPCA() | sc.tl.pca() |
| Clustering | FindClusters() | sc.tl.leiden() |
| UMAP | RunUMAP() | sc.tl.umap() |
| Visualisation | FeaturePlot(), DimPlot() | sc.pl.umap() |
| Differential expression | FindMarkers() | sc.tl.rank_genes_groups() |

The exact methods and available options may differ between software versions.

### Which one should you use?

Seurat may be convenient when:

- You are working primarily in R.
- Your workflow uses R-based statistical packages.
- You want to use the Seurat analysis ecosystem.

Scanpy may be convenient when:

- You are working primarily in Python.
- Your project uses Python-based data science tools.
- You want to work with AnnData and related Python packages.

The choice depends on the project, available tools and reproducibility requirements.

---

## 8. Tools for quality control and filtering

Quality control identifies low-quality cells, genes and other technical problems.

Different tools provide different approaches.

### 8.1 Seurat quality-control functions

Common functions include:

| Function | Purpose |
|---|---|
| CreateSeuratObject() | Create a Seurat object |
| PercentageFeatureSet() | Calculate the percentage of counts from selected genes |
| subset() | Retain cells or features meeting specified conditions |
| VlnPlot() | Visualise quality-control metrics |
| FeatureScatter() | Examine relationships between metrics |

Example:

```r
library(Seurat)

seurat_object[["percent.mt"]] <- PercentageFeatureSet(
    seurat_object,
    pattern = "^MT-"
)
```

Visualise mitochondrial percentage:

```r
VlnPlot(
    seurat_object,
    features = c(
        "nFeature_RNA",
        "nCount_RNA",
        "percent.mt"
    )
)
```

The mitochondrial gene pattern must be adjusted for the organism and gene naming convention.

### 8.2 Scanpy quality-control functions

Common functions include:

| Function | Purpose |
|---|---|
| sc.pp.calculate_qc_metrics() | Calculate quality-control metrics |
| sc.pp.filter_cells() | Filter cells using specified criteria |
| sc.pp.filter_genes() | Filter genes |
| sc.pl.violin() | Visualise quality-control metrics |
| sc.pl.scatter() | Examine relationships between metrics |

Example:

```python
import scanpy as sc

sc.pp.calculate_qc_metrics(
    adata,
    inplace=True
)
```

Visualise the metrics:

```python
sc.pl.violin(
    adata,
    ["n_genes_by_counts", "total_counts"],
    jitter=0.4
)
```

Filtering thresholds should be selected after examining the dataset.

Do not apply arbitrary thresholds without considering tissue type, assay chemistry and biological objectives.

---

## 9. Tools for doublet detection

Doublets are cell profiles that contain expression from more than one captured cell.

They may interfere with clustering and cell-type identification.

Several tools can help identify potential doublets.

### 9.1 DoubletFinder

DoubletFinder is an R package commonly used with Seurat workflows.

It identifies potential doublets using artificial doublet generation and neighbourhood-based analysis.

**Repository:**  
https://github.com/chris-mcginnis-ucsf/DoubletFinder

### 9.2 Scrublet

Scrublet is a Python tool for detecting potential doublets in single-cell RNA-seq data.

It simulates doublets and evaluates their similarity to observed cell profiles.

**Repository:**  
https://github.com/swolock/scrublet

### 9.3 scDblFinder

scDblFinder is an R/Bioconductor package for doublet detection.

It can be used in single-cell workflows involving Bioconductor data structures.

**Bioconductor:**  
https://bioconductor.org/packages/scDblFinder/

### Comparison

| Tool | Language | Main use |
|---|---|---|
| DoubletFinder | R | Doublet detection |
| Scrublet | Python | Doublet detection |
| scDblFinder | R | Doublet detection |

These tools estimate potential doublets rather than providing perfect identification.

Their results should be interpreted alongside experimental loading information and cell-type markers.

---

## 10. Tools for dimensionality reduction and visualisation

Single-cell datasets can contain thousands of genes across thousands of cells.

Dimensionality reduction helps represent high-dimensional expression data in fewer dimensions.

### 10.1 Principal Component Analysis (PCA)

PCA identifies directions of variation in the data.

It is commonly used before neighbourhood graph construction and clustering.

Seurat:

```r
seurat_object <- RunPCA(
    seurat_object,
    features = VariableFeatures(seurat_object)
)
```

Scanpy:

```python
sc.tl.pca(adata)
```

### 10.2 UMAP

UMAP is commonly used to visualise relationships between cells in a low-dimensional representation.

Seurat:

```r
seurat_object <- RunUMAP(
    seurat_object,
    dims = 1:20
)
```

Scanpy:

```python
sc.pp.neighbors(adata)
sc.tl.umap(adata)
```

### 10.3 t-SNE

t-SNE is another dimensionality-reduction method used to visualise high-dimensional data.

Seurat:

```r
seurat_object <- RunTSNE(
    seurat_object,
    dims = 1:20
)
```

Scanpy:

```python
sc.tl.tsne(adata)
```

### Important distinction

PCA, UMAP and t-SNE are not cell-type annotation methods.

They help represent data structure and visualise relationships between cells.

A cluster on a UMAP plot does not automatically represent a known biological cell type.

---

## 11. Tools for clustering

Clustering groups cells according to similarities in their expression profiles.

Common approaches include graph-based clustering.

### 11.1 Seurat clustering

```r
seurat_object <- FindNeighbors(
    seurat_object,
    dims = 1:20
)

seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5
)
```

### 11.2 Scanpy clustering

```python
sc.pp.neighbors(
    adata,
    n_neighbors=15,
    n_pcs=20
)

sc.tl.leiden(
    adata,
    resolution=0.5
)
```

The resolution parameter influences the number and granularity of clusters.

Higher resolution often produces more clusters, while lower resolution often produces fewer.

However, the appropriate resolution depends on the dataset and biological question.

Clustering results should be evaluated using marker genes and biological knowledge.

---

## 12. Tools for cell-type annotation

After clustering, researchers investigate the identity of each cell population.

This process is called cell-type annotation.

Annotation can be performed using:

- Known marker genes.
- Reference gene-expression datasets.
- Automated annotation methods.
- Biological knowledge.

### 12.1 Marker-based annotation

Researchers examine genes that are enriched in particular clusters.

For example, in an illustrative tissue dataset:

| Marker | Possible association |
|---|---|
| EPCAM | Epithelial cells |
| COL1A1 | Fibroblast-associated populations |
| PECAM1 | Endothelial cells |
| PTPRC | Immune cells |
| ACTA2 | Smooth muscle or myofibroblast-associated populations |

These are examples, not universal or exclusive markers. Marker expression must be interpreted using tissue context and combinations of genes.

### 12.2 Automated annotation tools

Examples include:

| Tool | Main purpose |
|---|---|
| SingleR | Reference-based cell annotation |
| CellTypist | Automated cell-type classification |
| scmap | Reference-based cell mapping |
| Azimuth | Reference mapping and annotation |

Websites:

- SingleR: https://bioconductor.org/packages/SingleR/
- CellTypist: https://www.celltypist.org/
- scmap: https://bioconductor.org/packages/scmap/
- Azimuth: https://azimuth.hubmapconsortium.org/

Automated annotations should be checked against marker genes, tissue context and the quality of the reference dataset.

---

## 13. Tools for differential expression analysis

Differential expression analysis identifies genes with different expression patterns between selected cell groups or experimental conditions.

### 13.1 Seurat

The FindMarkers() function can identify genes differentially expressed between groups of cells.

Example:

```r
markers <- FindMarkers(
    seurat_object,
    ident.1 = 0,
    ident.2 = 1
)
```

This example compares two cell identities or clusters.

For condition-level comparisons, cells should not automatically be treated as independent biological replicates.

### 13.2 Scanpy

The rank_genes_groups() function can identify genes associated with selected groups.

Example:

```python
sc.tl.rank_genes_groups(
    adata,
    groupby="leiden",
    method="wilcoxon"
)
```

View the results:

```python
sc.pl.rank_genes_groups(
    adata,
    n_genes=20,
    sharey=False
)
```

### 13.3 Pseudobulk analysis

Pseudobulk analysis aggregates counts from cells belonging to the same biological sample and cell type.

This produces sample-level expression measurements for statistical comparison.

It is useful when comparing experimental conditions while accounting for biological replication.

Common tools include:

- edgeR.
- DESeq2.
- limma-voom.

These tools are widely used for count-based differential expression analysis.

The aggregation strategy and statistical model must match the experimental design.

---

## 14. Tools for integration and batch correction

When multiple samples or datasets are combined, technical differences may affect the analysis.

Integration and batch correction methods aim to reduce unwanted technical variation while retaining biological differences.

Common tools include:

| Tool | Ecosystem | Main purpose |
|---|---|---|
| Seurat integration | R | Integrate datasets |
| Harmony | R and Python | Correct batch-associated structure |
| fastMNN | R / Bioconductor | Mutual nearest-neighbour correction |
| Scanorama | Python | Integrate single-cell datasets |
| BBKNN | Python | Batch-balanced neighbour graph construction |

### Important consideration

Integration should not be applied automatically to every dataset.

Researchers should first determine whether batch-associated variation is present and whether integration is necessary.

Excessive correction may remove meaningful biological differences.

---

## 15. Tools for trajectory and pseudotime analysis

Some biological questions involve cellular transitions or developmental processes.

Trajectory analysis attempts to infer relationships between cell states using gene-expression patterns.

Pseudotime represents an inferred ordering of cells along a biological process.

Common tools include:

| Tool | Main purpose |
|---|---|
| Monocle 3 | Trajectory analysis |
| Slingshot | Lineage and trajectory inference |
| PAGA | Graph abstraction of cellular relationships |
| scVelo | RNA velocity analysis |

Websites:

- Monocle 3: https://cole-trapnell-lab.github.io/monocle3/
- Slingshot: https://bioconductor.org/packages/slingshot/
- PAGA: https://scanpy.readthedocs.io/
- scVelo: https://scvelo.readthedocs.io/

These methods generate computational hypotheses about cell-state relationships.

Pseudotime does not directly measure elapsed biological time, and trajectory inference does not independently prove lineage relationships.

---

## 16. R and Python tools: quick reference

| Analysis stage | R tools | Python tools |
|---|---|---|
| Read QC | FastQC (external tool) | FastQC (external tool) |
| Data processing | Cell Ranger (external tool) | Cell Ranger (external tool) |
| Main analysis | Seurat | Scanpy |
| Data structure | Seurat object | AnnData |
| Doublet detection | DoubletFinder, scDblFinder | Scrublet |
| Normalisation | Seurat functions | Scanpy functions |
| Dimensionality reduction | Seurat functions | Scanpy functions |
| Clustering | Seurat functions | Scanpy functions |
| Annotation | SingleR, Azimuth | CellTypist |
| Differential expression | Seurat, edgeR, DESeq2 | Scanpy and other Python tools |
| Integration | Seurat, Harmony, fastMNN | Harmony, Scanorama, BBKNN |
| Trajectory analysis | Monocle 3, Slingshot | Scanpy, scVelo |

---

## 17. Choosing the right tools

Tool selection should depend on the research objective and input data.

### Example 1: Processing 10x Genomics sequencing data

Possible workflow:

```text
FASTQ
  |
  v
FastQC
  |
  v
Cell Ranger
  |
  v
Feature-barcode matrix
```

### Example 2: Analysing a 10x dataset using R

Possible workflow:

```text
10x feature-barcode matrix
  |
  v
Seurat
  |
  v
Quality control
  |
  v
Normalisation
  |
  v
PCA
  |
  v
Clustering
  |
  v
UMAP
  |
  v
Cell annotation
  |
  v
Differential expression
```

### Example 3: Analysing a 10x dataset using Python

Possible workflow:

```text
10x feature-barcode matrix
  |
  v
Scanpy
  |
  v
Quality control
  |
  v
Normalisation
  |
  v
Highly variable genes
  |
  v
PCA
  |
  v
Neighbourhood graph
  |
  v
Leiden clustering
  |
  v
UMAP
  |
  v
Cell annotation
```

These are simplified workflows. Additional steps may be required depending on the experiment.

---

## 18. Software environment and reproducibility

Single-cell analysis often involves multiple packages and software dependencies.

Different versions may produce differences in results or cause compatibility problems.

Therefore, recording software versions is important.

### In R

List installed package versions:

```r
packageVersion("Seurat")
packageVersion("Matrix")
packageVersion("ggplot2")
```

Save the session information:

```r
sessionInfo()
```

### In Python

Check package versions:

```python
import scanpy as sc
import anndata
import numpy as np
import pandas as pd

print("Scanpy:", sc.__version__)
print("AnnData:", anndata.__version__)
print("NumPy:", np.__version__)
print("Pandas:", pd.__version__)
```

### In Ubuntu

Check command-line software versions:

```bash
fastqc --version
```

For reproducibility, record:

- Software name.
- Software version.
- Operating system.
- Package dependencies.
- Reference genome.
- Annotation version.
- Analysis parameters.
- Input dataset identifiers.

A reproducible workflow should preserve the commands and settings used to generate the results.

---

## 19. Practical exercise: identify the correct tool

Match each task with an appropriate tool.

| Task | Suitable tool |
|---|---|
| Inspect FASTQ read quality | FastQC |
| Combine multiple QC reports | MultiQC |
| Process supported 10x FASTQ files | Cell Ranger |
| Analyse single-cell data in R | Seurat |
| Analyse single-cell data in Python | Scanpy |
| Detect potential doublets in Python | Scrublet |
| Detect potential doublets in R | DoubletFinder |
| Reference-based cell annotation | SingleR |
| Batch correction | Harmony |
| Trajectory inference | Monocle 3 |

### Questions

1. Which tool generates a gene-expression matrix from supported 10x sequencing data?
2. Which two major frameworks are commonly used for single-cell analysis?
3. What is the main purpose of FastQC?
4. Which tool can identify potential doublets in Python?
5. Which method is commonly used to visualise cells in two dimensions?
6. Does UMAP perform cell-type annotation?
7. Why should software versions be recorded?

### Answers

1. Cell Ranger.
2. Seurat and Scanpy.
3. To evaluate sequencing read quality.
4. Scrublet.
5. UMAP.
6. No. UMAP visualises cell relationships but does not independently identify cell types.
7. To support reproducibility, troubleshooting and comparison of analysis results.

---

## 20. Key points to remember

- Single-cell analysis requires several computational tools.
- FastQC evaluates sequencing read quality.
- MultiQC combines quality-control reports.
- Cell Ranger processes supported 10x Genomics sequencing data.
- Seurat is an R-based single-cell analysis framework.
- Scanpy is a Python-based single-cell analysis framework.
- DoubletFinder, Scrublet and scDblFinder detect potential doublets.
- PCA, UMAP and t-SNE support dimensionality reduction and visualisation.
- Seurat and Scanpy provide graph-based clustering workflows.
- Cell annotation uses marker genes and reference datasets.
- Differential expression requires an appropriate statistical design.
- Pseudobulk analysis helps account for biological replication.
- Harmony, fastMNN and other methods support dataset integration.
- Trajectory tools investigate possible cellular transitions.
- Software versions and parameters should be recorded for reproducibility.

---

## 21. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.  
   https://doi.org/10.15252/msb.20188746

2. Hao Y et al. (2021). Integrated analysis of multimodal single-cell data. *Cell*.  
   https://doi.org/10.1016/j.cell.2021.04.048

3. Wolf FA, Angerer P, Theis FJ. (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology*.  
   https://doi.org/10.1186/s13059-017-1382-0

4. Stuart T et al. (2019). Comprehensive Integration of Single-Cell Data. *Cell*.  
   https://doi.org/10.1016/j.cell.2019.05.031

5. 10x Genomics — Cell Ranger documentation.  
   https://www.10xgenomics.com/support/software/cell-ranger

6. Seurat documentation.  
   https://satijalab.org/seurat/

7. Scanpy documentation.  
   https://scanpy.readthedocs.io/

8. Bioconductor.  
   https://bioconductor.org/
