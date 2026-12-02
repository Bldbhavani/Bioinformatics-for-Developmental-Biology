
# 08. Integrated Single-Cell QC and Preprocessing Workflow

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the complete single-cell RNA-seq QC workflow.
- Identify the correct order of major QC and preprocessing steps.
- Import raw and filtered count matrices.
- Inspect cell-level and gene-level QC metrics.
- Identify empty droplets and low-quality cells.
- Detect doublets and ambient RNA contamination.
- Apply cell and gene filtering.
- Perform normalisation and highly variable gene selection.
- Record QC decisions and parameters.
- Generate a reproducible QC report.

---

## 2. Introduction

Single-cell RNA sequencing produces gene-expression measurements for thousands of individual cells.

However, the initial expression matrix may contain technical artefacts and low-quality measurements.

Examples include:

- Empty droplets.
- Low-quality cells.
- Dead or damaged cells.
- Doublets and multiplets.
- Ambient RNA contamination.
- Genes detected in very few cells.

These issues can influence downstream analysis, including clustering, cell-type annotation and differential expression.

A structured QC workflow helps identify and address these problems before further analysis.

This chapter combines the methods introduced in the previous chapters into one practical workflow.

---

## 3. Overview of the integrated QC workflow

A typical droplet-based single-cell RNA-seq workflow can be organised as follows:

```text
Raw sequencing data
        |
        v
Read processing and alignment
        |
        v
Cell Ranger or another quantification pipeline
        |
        v
Raw feature-barcode matrix
        |
        v
Cell calling / empty droplet identification
        |
        v
Import expression matrix
        |
        v
Calculate cell-level QC metrics
        |
        v
Visualise QC metrics
        |
        v
Identify low-quality cells
        |
        v
Detect doublets
        |
        v
Assess ambient RNA contamination
        |
        v
Apply cell and gene filtering
        |
        v
Normalisation
        |
        v
Highly variable gene selection
        |
        v
Downstream single-cell analysis
```

The exact order may differ depending on the experimental platform and analysis software.

For example, ambient RNA correction may be performed before or after certain cell-level filtering steps, depending on the method.

Doublet detection also depends on the input data and the tool being used.

The workflow should therefore be adapted to the dataset rather than treated as a rigid sequence.

---

## 4. Step 1: Understand the input data

Before beginning QC, identify the files produced by the sequencing and quantification pipeline.

A typical 10x Genomics output directory may contain:

```text
filtered_feature_bc_matrix/
    barcodes.tsv.gz
    features.tsv.gz
    matrix.mtx.gz

raw_feature_bc_matrix/
    barcodes.tsv.gz
    features.tsv.gz
    matrix.mtx.gz
```

Some workflows also produce:

```text
filtered_feature_bc_matrix.h5
raw_feature_bc_matrix.h5
```

### 4.1 Raw feature-barcode matrix

The raw matrix contains barcodes from captured droplets, including droplets that may not contain cells.

It is useful for cell calling and methods that estimate ambient RNA.

### 4.2 Filtered feature-barcode matrix

The filtered matrix contains barcodes identified by the upstream cell-calling process as cell-containing barcodes.

It is commonly used as the starting point for downstream cell-level QC.

### 4.3 Check the metadata

Record:

- Sample identifier.
- Biological condition.
- Tissue or cell source.
- Experimental batch.
- Sequencing platform.
- Number of captured cells.
- Reference genome.
- Quantification pipeline and version.
- Available raw and filtered matrices.

Metadata is essential for comparing samples and interpreting technical variation.

---

## 5. Step 2: Import the expression matrix

### 5.1 Import using Seurat

```r
library(Seurat)

data_directory <- "path/to/filtered_feature_bc_matrix"

seurat_object <- Read10X(
    data.dir = data_directory
)

seurat_object <- CreateSeuratObject(
    counts = seurat_object,
    project = "Single_Cell_QC"
)
```

Check the object:

```r
seurat_object
```

Check its dimensions:

```r
dim(seurat_object)
```

For a typical gene-expression assay, the matrix contains:

```text
Rows    = genes
Columns = cells
```

### 5.2 Import using Scanpy

```python
import scanpy as sc

adata = sc.read_10x_mtx(
    "path/to/filtered_feature_bc_matrix/",
    var_names="gene_symbols",
    cache=True
)
```

Inspect the object:

```python
print(adata)
```

AnnData generally stores the expression matrix as:

```text
Rows    = cells
Columns = genes
```

### Important

The example paths must be replaced with the actual location of the dataset.

Do not assume that every 10x dataset uses exactly the same directory structure or feature types.

---

## 6. Step 3: Calculate cell-level QC metrics

Cell-level QC helps identify cells with unusual expression profiles.

The main metrics include:

- Number of detected genes.
- Total RNA counts.
- Mitochondrial percentage.
- Ribosomal percentage, where relevant.

### 6.1 Seurat

```r
seurat_object[["percent.mt"]] <- PercentageFeatureSet(
    seurat_object,
    pattern = "^MT-"
)
```

For human gene symbols, mitochondrial genes commonly use the `MT-` prefix.

For mouse gene symbols, the pattern is commonly:

```r
pattern = "^mt-"
```

Inspect the metadata:

```r
head(seurat_object@meta.data)
```

### 6.2 Scanpy

```python
adata.var["mt"] = adata.var_names.str.startswith("MT-")

sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    percent_top=None,
    log1p=False,
    inplace=True
)
```

For mouse gene symbols, the mitochondrial gene pattern may need to be changed to `mt-`.

Inspect the calculated metrics:

```python
print(
    adata.obs[
        [
            "n_genes_by_counts",
            "total_counts",
            "pct_counts_mt"
        ]
    ].head()
)
```

---

## 7. Step 4: Visualise QC metrics

Visualisation helps identify unusual cells and understand the distribution of QC measurements.

### 7.1 Seurat violin plots

```r
VlnPlot(
    seurat_object,
    features = c(
        "nFeature_RNA",
        "nCount_RNA",
        "percent.mt"
    ),
    ncol = 3
)
```

### 7.2 Seurat scatter plots

```r
FeatureScatter(
    seurat_object,
    feature1 = "nCount_RNA",
    feature2 = "percent.mt"
)

FeatureScatter(
    seurat_object,
    feature1 = "nCount_RNA",
    feature2 = "nFeature_RNA"
)
```

### 7.3 Scanpy violin plots

```python
sc.pl.violin(
    adata,
    [
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt"
    ],
    jitter=0.4,
    multi_panel=True
)
```

### 7.4 Scanpy scatter plots

```python
sc.pl.scatter(
    adata,
    x="total_counts",
    y="pct_counts_mt"
)

sc.pl.scatter(
    adata,
    x="total_counts",
    y="n_genes_by_counts"
)
```

### Interpretation

Look for:

- Cells with very few detected genes.
- Cells with unusually low total counts.
- Cells with unusually high mitochondrial percentages.
- Cells with extremely high counts or detected genes.
- Differences between samples or experimental groups.

Do not remove cells based on a plot without considering the biological context.

---

## 8. Step 5: Identify and remove low-quality cells

Low-quality cells may have:

- Very few detected genes.
- Low total RNA counts.
- High mitochondrial percentages.
- Evidence of damaged or dying cells.

Thresholds should be selected based on the dataset.

### 8.1 Example Seurat filtering

The following thresholds are illustrative only.

```r
seurat_filtered <- subset(
    seurat_object,
    subset =
        nFeature_RNA >= 200 &
        nFeature_RNA <= 6000 &
        percent.mt < 15
)
```

### 8.2 Example Scanpy filtering

```python
adata_filtered = adata.copy()

adata_filtered = adata_filtered[
    (adata_filtered.obs["n_genes_by_counts"] >= 200) &
    (adata_filtered.obs["n_genes_by_counts"] <= 6000) &
    (adata_filtered.obs["pct_counts_mt"] < 15)
].copy()
```

These thresholds are not universal recommendations.

The appropriate values depend on the tissue, sequencing depth, sample quality and cell types.

### 8.3 Compare retained cells

Seurat:

```r
cat("Before filtering:", ncol(seurat_object), "\n")

cat("After filtering:", ncol(seurat_filtered), "\n")
```

Scanpy:

```python
print("Before filtering:", adata.n_obs)

print("After filtering:", adata_filtered.n_obs)
```

Record the number and proportion of cells retained.

---

## 9. Step 6: Detect and remove doublets

A doublet occurs when two cells are captured within the same droplet or barcode.

Doublets can create misleading expression profiles.

They may:

- Express markers from two different cell populations.
- Form artificial clusters.
- Affect cell-type annotation.
- Distort differential-expression results.

Common doublet-detection tools include:

| Tool | Software | Main approach |
|---|---|---|
| DoubletFinder | R | Artificial doublet generation and classification |
| scDblFinder | R | Computational doublet detection |
| Scrublet | Python | Simulated doublet detection |

### 9.1 Example: scDblFinder

```r
library(SingleCellExperiment)
library(scDblFinder)

sce <- as.SingleCellExperiment(seurat_object)

sce <- scDblFinder(sce)

table(sce$scDblFinder.class)
```

Inspect the predicted classifications:

```r
table(sce$scDblFinder.class)
```

Use the predicted singlets for downstream analysis.

For example:

```r
singlet_cells <- colnames(sce)[
    sce$scDblFinder.class == "singlet"
]

seurat_singlets <- subset(
    seurat_object,
    cells = singlet_cells
)
```

This is an illustrative workflow. Confirm that the object and cell identifiers correspond correctly before transferring classifications.

### Important considerations

- Expected doublet rates depend on the experimental loading and platform.
- Multiplexed experiments may provide additional information for doublet identification.
- Homotypic doublets can be difficult to distinguish from genuine single cells.
- A predicted doublet should be interpreted in the context of the experiment.

---

## 10. Step 7: Assess ambient RNA contamination

Ambient RNA consists of extracellular RNA released from damaged or lysed cells.

It can be captured by droplets containing other cells.

This may cause cells to appear to express genes that are not genuinely produced by those cells.

Common correction methods include:

| Tool | Software | Main purpose |
|---|---|---|
| SoupX | R | Estimate and correct ambient RNA contamination |
| DecontX | R | Estimate contamination using expression profiles |
| CellBender | Python | Model and remove background RNA and related technical effects |

### 10.1 Example: SoupX

```r
library(SoupX)

tod <- Read10X("path/to/raw_feature_bc_matrix/")

toc <- Read10X("path/to/filtered_feature_bc_matrix/")

sc <- SoupChannel(
    tod = tod,
    toc = toc
)
```

A complete SoupX workflow also requires an estimate of the contamination fraction.

For example, after obtaining suitable cluster information and marker information:

```r
sc <- setClusters(
    sc,
    clusters
)

sc <- autoEstCont(sc)

corrected_counts <- adjustCounts(sc)
```

The `clusters` input must correspond to the cell barcodes in the filtered matrix.

The contamination estimate should be reviewed rather than accepted blindly.

### 10.2 Example: DecontX

```r
library(celda)

sce <- decontX(sce)

corrected_counts <- decontXcounts(sce)
```

### 10.3 Example: CellBender

CellBender is generally run on the raw count matrix before downstream analysis.

An illustrative command is:

```bash
cellbender remove-background \
    --input raw_feature_bc_matrix.h5 \
    --output cellbender_output.h5 \
    --cuda
```

The exact options depend on the installed CellBender version and available hardware.

### Important

Ambient RNA correction and doublet removal solve different problems.

Do not treat one as a replacement for the other.

Also, avoid repeatedly correcting the same data with multiple methods without a clear reason.

---

## 11. Step 8: Apply gene-level filtering

After assessing cell quality, examine gene detection frequency.

Genes detected in very few cells may be removed depending on the research objective.

### 11.1 Seurat example

```r
counts_matrix <- GetAssayData(
    seurat_object,
    assay = "RNA",
    layer = "counts"
)

gene_detection <- Matrix::rowSums(
    counts_matrix > 0
)

keep_genes <- gene_detection >= 3

filtered_counts <- counts_matrix[
    keep_genes,
]
```

Create a new object:

```r
gene_filtered_object <- CreateSeuratObject(
    counts = filtered_counts
)
```

### 11.2 Scanpy example

```python
adata_gene_filtered = adata.copy()

sc.pp.filter_genes(
    adata_gene_filtered,
    min_cells=3
)
```

The minimum number of cells is illustrative.

### Important considerations

- Rare cell markers may be detected in relatively few cells.
- Developmentally important genes may have restricted expression.
- Filtering should reflect the biological question.
- Preserve the original expression matrix.

---

## 12. Step 9: Compare QC results before and after filtering

A QC workflow should include quantitative comparisons.

Record the following:

| Metric | Before QC | After QC |
|---|---|---|
| Number of cells | Record value | Record value |
| Number of genes | Record value | Record value |
| Median detected genes per cell | Record value | Record value |
| Median total counts per cell | Record value | Record value |
| Median mitochondrial percentage | Record value | Record value |
| Predicted doublets | Record value | Record value |
| Ambient RNA correction | Record method | Record method |

These are values to calculate from the actual dataset, not expected results.

### 12.1 Calculate cell retention percentage

```r
initial_cells <- ncol(seurat_object)

final_cells <- ncol(seurat_filtered)

retention_percentage <- (
    final_cells / initial_cells
) * 100

retention_percentage
```

### 12.2 Calculate gene retention percentage

```r
initial_genes <- nrow(counts_matrix)

final_genes <- nrow(filtered_counts)

gene_retention <- (
    final_genes / initial_genes
) * 100

gene_retention
```

Interpret the results in the context of the experiment.

A high percentage of removed cells does not automatically mean the QC workflow was successful.

It may indicate poor sample quality or overly strict filtering.

---

## 13. Step 10: Normalisation

After QC and filtering, normalisation is commonly performed to make expression measurements more comparable across cells.

Sequencing depth and total RNA counts can vary between cells.

Normalisation helps address these differences.

### 13.1 Seurat normalisation

```r
seurat_filtered <- NormalizeData(
    seurat_filtered,
    normalization.method = "LogNormalize",
    scale.factor = 10000
)
```

### 13.2 Scanpy normalisation

```python
sc.pp.normalize_total(
    adata_gene_filtered,
    target_sum=10000
)
```

Log transformation:

```python
sc.pp.log1p(adata_gene_filtered)
```

### Important

Normalisation is not a replacement for QC.

It does not remove doublets, identify empty droplets or automatically correct ambient RNA contamination.

Also, preserve the original raw counts.

---

## 14. Step 11: Highly variable gene selection

After normalisation, highly variable genes can be selected for downstream analysis.

These are genes that show relatively high variation across cells.

They are commonly used for dimensionality reduction and clustering.

### 14.1 Seurat

```r
seurat_filtered <- FindVariableFeatures(
    seurat_filtered,
    selection.method = "vst",
    nfeatures = 2000
)
```

Inspect the selected genes:

```r
head(
    VariableFeatures(seurat_filtered)
)
```

### 14.2 Scanpy

```python
sc.pp.highly_variable_genes(
    adata_gene_filtered,
    n_top_genes=2000,
    flavor="seurat"
)
```

Inspect the result:

```python
print(
    adata_gene_filtered.var[
        "highly_variable"
    ].sum()
)
```

The number of genes selected is a parameter, not a universal requirement.

---

## 15. Step 12: Save the processed data

Save the processed object so that the analysis can be continued without repeating every preprocessing step.

### 15.1 Save Seurat object

```r
saveRDS(
    seurat_filtered,
    file = "single_cell_QC_processed.rds"
)
```

Load it later:

```r
seurat_filtered <- readRDS(
    "single_cell_QC_processed.rds"
)
```

### 15.2 Save AnnData object

```python
adata_gene_filtered.write_h5ad(
    "single_cell_QC_processed.h5ad"
)
```

Load it later:

```python
adata_gene_filtered = sc.read_h5ad(
    "single_cell_QC_processed.h5ad"
)
```

### Recommended practice

Keep separate files for:

- Original imported data.
- Cell-filtered data.
- Doublet-assessed data.
- Ambient RNA-corrected data, where applicable.
- Final QC-processed data.

Use clear filenames and record the processing steps.

---

## 16. Step 13: Create a QC report

A QC report documents the decisions made during preprocessing.

It should contain:

### Dataset information

- Dataset name.
- Sample identifiers.
- Tissue or cell source.
- Sequencing platform.
- Quantification software and version.
- Number of initial cells and genes.

### Cell-level QC

- Detected genes per cell.
- Total counts per cell.
- Mitochondrial percentage.
- Filtering thresholds.
- Number of retained cells.

### Doublet detection

- Software used.
- Software version.
- Parameters.
- Number of predicted doublets.
- Number of retained singlets.

### Ambient RNA assessment

- Method used.
- Input matrix.
- Estimated contamination, where available.
- Whether correction was applied.

### Gene-level QC

- Gene detection threshold.
- Number of genes before filtering.
- Number of genes after filtering.

### Preprocessing

- Normalisation method.
- Log transformation.
- Highly variable gene selection method.
- Number of selected genes.

### Final output

- Processed object filename.
- Date of analysis.
- Software environment.
- Important limitations.

---

## 17. Example QC directory organisation

A structured directory makes the analysis easier to reproduce.

```text
Single_Cell_Analysis/
|
├── data/
│   ├── raw_feature_bc_matrix/
│   └── filtered_feature_bc_matrix/
|
├── scripts/
│   ├── 01_import_data.R
│   ├── 02_cell_level_QC.R
│   ├── 03_cell_filtering.R
│   ├── 04_doublet_detection.R
│   ├── 05_ambient_RNA_correction.R
│   ├── 06_gene_filtering.R
│   └── 07_normalisation_and_HVG.R
|
├── results/
│   ├── QC_plots/
│   ├── QC_tables/
│   └── processed_data/
|
└── reports/
    └── QC_report.md
```

The exact directory structure can be adapted to the project.

Avoid modifying or overwriting original sequencing files.

---

## 18. Common mistakes in integrated QC

### Mistake 1: Using only one QC metric

A cell with high mitochondrial percentage may also have other unusual characteristics.

**Correction:** Interpret multiple metrics together.

### Mistake 2: Applying arbitrary thresholds

A threshold suitable for one tissue may be inappropriate for another.

**Correction:** Inspect distributions and biological context before filtering.

### Mistake 3: Removing doublets and ambient RNA as if they are the same problem

They represent different technical issues.

**Correction:** Use appropriate methods for each issue.

### Mistake 4: Ignoring raw data

The raw matrix may be required for cell calling and ambient RNA assessment.

**Correction:** Preserve raw and filtered matrices.

### Mistake 5: Filtering rare genes too aggressively

Rare markers may be important for biological interpretation.

**Correction:** Consider the intended downstream analysis.

### Mistake 6: Normalising before understanding the data

Normalisation does not repair poor-quality input data.

**Correction:** Assess QC before normalisation.

### Mistake 7: Overwriting the original object

This makes it difficult to compare processing stages.

**Correction:** Preserve original objects and save processed versions separately.

### Mistake 8: Failing to document parameters

Without parameter records, the workflow may be difficult to reproduce.

**Correction:** Record software versions, thresholds and decisions.

---

## 19. Practical exercise: Complete single-cell QC workflow

Use a publicly available 10x Genomics single-cell RNA-seq dataset.

### Part A: Inspect the input files

Identify:

- Raw feature-barcode matrix.
- Filtered feature-barcode matrix.
- Barcode file.
- Feature file.
- Matrix file.

Record the number of cells and genes.

### Part B: Import the filtered matrix

Import the dataset using either Seurat or Scanpy.

Inspect the matrix dimensions.

### Part C: Calculate cell-level QC metrics

Calculate:

- Number of detected genes.
- Total counts.
- Mitochondrial percentage.

Generate violin and scatter plots.

### Part D: Apply cell filtering

Select thresholds based on the dataset.

Record the number of cells retained.

### Part E: Assess doublets

Run a suitable doublet-detection tool.

Record predicted singlets and doublets.

### Part F: Assess ambient RNA

Determine whether ambient RNA correction is necessary.

If applying a correction method, record its input, parameters and output.

### Part G: Apply gene filtering

Calculate gene detection frequency.

Apply a justified threshold.

Record the number of genes retained.

### Part H: Normalise the data

Apply a suitable normalisation method.

Preserve the original count data.

### Part I: Select highly variable genes

Identify highly variable genes for downstream analysis.

### Part J: Save the final object

Save the processed object and prepare a short QC report.

---

## 20. Self-assessment questions

1. What are the main stages of a single-cell RNA-seq QC workflow?
2. What is the difference between raw and filtered feature-barcode matrices?
3. Which metrics are commonly used for cell-level QC?
4. Why should QC metrics be visualised before selecting filtering thresholds?
5. What is the purpose of doublet detection?
6. How does ambient RNA contamination affect gene-expression measurements?
7. Why are doublet detection and ambient RNA correction separate procedures?
8. What is gene detection frequency?
9. Why should rare cell markers be considered before gene filtering?
10. What is the difference between normalisation and QC?
11. What is the purpose of highly variable gene selection?
12. Why should original count data be preserved?
13. What information should be included in a QC report?
14. Why is it important to document software versions and filtering parameters?

---

## 21. Key points to remember

- Single-cell QC is a sequence of related quality-assessment and preprocessing steps.
- Raw and filtered matrices serve different purposes.
- Cell-level QC examines the quality of individual cell profiles.
- Gene-level QC examines the quality and detection of expression features.
- Empty droplets, low-quality cells, doublets and ambient RNA are distinct issues.
- Cell and gene filtering should be based on the dataset and research question.
- Normalisation and highly variable gene selection are downstream preprocessing steps.
- Original count data should be preserved.
- QC decisions should be recorded and reproducible.
- No single workflow or threshold is appropriate for every single-cell dataset.

---

## 22. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.  
   https://doi.org/10.15252/msb.20188746

2. Amezquita RA et al. (2020). Orchestrating single-cell analysis with Bioconductor. *Nature Methods*.  
   https://doi.org/10.1038/s41592-019-0654-x

3. Wolf FA, Angerer P, Theis FJ. (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology*.  
   https://doi.org/10.1186/s13059-017-1382-0

4. Seurat documentation.  
   https://satijalab.org/seurat/

5. Scanpy documentation.  
   https://scanpy.readthedocs.io/en/stable/

6. SoupX documentation.  
   https://github.com/constantAmateur/SoupX

7. CellBender documentation.  
   https://cellbender.readthedocs.io/

8. scDblFinder documentation.  
   https://bioconductor.org/packages/scDblFinder/

