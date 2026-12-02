
# 2. Preparing Multiple Single-Cell Datasets for Integration

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand why datasets must be prepared before integration.
- Inspect multiple single-cell datasets.
- Check gene identifiers and feature compatibility.
- Harmonise cell metadata across datasets.
- Handle duplicate cell barcodes.
- Identify differences in gene-expression matrices.
- Review sample quality and sequencing depth.
- Organise datasets for integration in Seurat and Scanpy.
- Recognise common preparation errors.
- Create a reproducible dataset preparation workflow.

---

## 2. Introduction

Before integrating multiple single-cell RNA-seq datasets, each dataset must be checked and prepared.

Datasets generated from different samples, sequencing runs, laboratories or platforms may differ in several ways.

For example:

- Gene identifiers may use different formats.
- Cell barcodes may overlap.
- Metadata columns may have different names.
- Different samples may contain different numbers of genes.
- Expression matrices may use different formats.
- One dataset may contain additional quality-control information.
- Gene expression may be represented using different assays or layers.

If these differences are not handled correctly, integration may fail or produce misleading results.

Dataset preparation ensures that the datasets have compatible features and consistent metadata.

### General workflow

```text
Dataset 1             Dataset 2             Dataset 3
    |                     |                     |
    v                     v                     v
Inspect files         Inspect files         Inspect files
    |                     |                     |
    v                     v                     v
Check expression matrices and metadata
                  |
                  v
          Standardise gene IDs
                  |
                  v
       Harmonise metadata columns
                  |
                  v
       Make cell barcodes unique
                  |
                  v
          Check data quality
                  |
                  v
        Prepare datasets for
             integration
```

---

## 3. Understanding the input datasets

Single-cell RNA-seq datasets commonly contain:

1. A gene-expression matrix.
2. Cell barcode information.
3. Gene or feature annotations.
4. Cell-level metadata.
5. Sample-level metadata.

### 3.1 Gene-expression matrix

The expression matrix contains gene-expression measurements for individual cells.

In a conventional matrix representation:

- Rows represent genes.
- Columns represent cells.
- Values represent expression measurements.

Example:

| Gene | Cell_001 | Cell_002 | Cell_003 |
|---|---:|---:|---:|
| EPCAM | 10 | 15 | 0 |
| COL1A1 | 0 | 2 | 20 |
| PECAM1 | 0 | 0 | 12 |

The matrix may contain raw counts, normalised values or another expression representation.

For count-based integration workflows, retain the original raw count matrix whenever available.

### 3.2 Cell metadata

Cell metadata describes individual cells.

Example:

| Cell ID | Sample ID | Condition | Batch |
|---|---|---|---|
| Cell_001 | Sample_1 | Control | Batch_1 |
| Cell_002 | Sample_1 | Control | Batch_1 |
| Cell_003 | Sample_2 | Treatment | Batch_2 |

### 3.3 Gene annotation

Gene annotation provides information about the features in the expression matrix.

Common identifiers include:

- Gene symbols.
- Ensembl gene IDs.
- Entrez Gene IDs.

Example:

| Gene symbol | Ensembl ID |
|---|---|
| EPCAM | ENSG00000119888 |
| COL1A1 | ENSG00000108821 |
| PECAM1 | ENSG00000261371 |

The examples are illustrative. Always verify identifiers against the appropriate organism-specific annotation release.

---

## 4. Inspecting dataset files

Before loading datasets, examine their directory structures.

Example:

```text
Single_Cell_Project/
|
|-- Dataset_1/
|   |-- matrix.mtx.gz
|   |-- features.tsv.gz
|   |-- barcodes.tsv.gz
|   |-- metadata.csv
|
|-- Dataset_2/
|   |-- matrix.mtx.gz
|   |-- features.tsv.gz
|   |-- barcodes.tsv.gz
|   |-- metadata.csv
|
|-- Dataset_3/
|   |-- matrix.mtx.gz
|   |-- features.tsv.gz
|   |-- barcodes.tsv.gz
|   |-- metadata.csv
```

The exact file structure depends on the data provider and processing pipeline.

### Linux commands

Move to the project directory:

```bash
cd ~/Single_Cell_Project
```

List files:

```bash
ls
```

Inspect dataset directories:

```bash
find . -maxdepth 2 -type f
```

Check file sizes:

```bash
du -sh Dataset_*
```

Inspect compressed file contents:

```bash
zcat Dataset_1/barcodes.tsv.gz | head
```

Inspect feature information:

```bash
zcat Dataset_1/features.tsv.gz | head
```

These commands help confirm that the expected files are present and readable.

---

## 5. Loading multiple datasets in Seurat

Seurat provides functions for reading common single-cell data formats.

### 5.1 Load required packages

```r
library(Seurat)
library(Matrix)
library(dplyr)
```

### 5.2 Load 10x Genomics data

```r
data_1 <- Read10X(
    data.dir = "Dataset_1/"
)

data_2 <- Read10X(
    data.dir = "Dataset_2/"
)
```

Create Seurat objects:

```r
seurat_1 <- CreateSeuratObject(
    counts = data_1,
    project = "Dataset_1"
)

seurat_2 <- CreateSeuratObject(
    counts = data_2,
    project = "Dataset_2"
)
```

### 5.3 Inspect the objects

```r
seurat_1
seurat_2
```

Check dimensions:

```r
dim(seurat_1)
dim(seurat_2)
```

Check metadata:

```r
head(seurat_1@meta.data)
head(seurat_2@meta.data)
```

Check gene names:

```r
head(rownames(seurat_1))
head(rownames(seurat_2))
```

### Important

`Read10X()` expects a compatible 10x-style directory structure.

If your files are organised differently, first identify the correct matrix and annotation files and use an appropriate import function.

---

## 6. Loading multiple datasets in Scanpy

Scanpy supports several common single-cell data formats.

### 6.1 Import packages

```python
import scanpy as sc
import pandas as pd
import numpy as np
```

### 6.2 Load 10x Genomics data

```python
adata_1 = sc.read_10x_mtx(
    "Dataset_1/",
    var_names="gene_symbols",
    cache=True
)

adata_2 = sc.read_10x_mtx(
    "Dataset_2/",
    var_names="gene_symbols",
    cache=True
)
```

Depending on the file structure, the directory may need to contain the standard 10x matrix, feature and barcode files.

### 6.3 Inspect datasets

```python
print(adata_1)
print(adata_2)
```

Check dimensions:

```python
print("Dataset 1:", adata_1.shape)
print("Dataset 2:", adata_2.shape)
```

Inspect cell metadata:

```python
print(adata_1.obs.head())
```

Inspect gene information:

```python
print(adata_1.var.head())
```

### Interpretation

The shape of an AnnData object is:

```text
(number of cells, number of genes)
```

This differs from the usual gene-by-cell orientation of the Seurat count matrix.

---

## 7. Checking gene identifiers

Gene identifiers must be consistent before datasets are compared or integrated.

### Common identifier formats

| Identifier | Example |
|---|---|
| Gene symbol | EPCAM |
| Ensembl gene ID | ENSG00000119888 |
| Entrez ID | 4072 |

### Why consistency matters

Suppose one dataset uses gene symbols:

```text
EPCAM
COL1A1
PECAM1
```

Another uses Ensembl IDs:

```text
ENSG00000119888
ENSG00000108821
ENSG00000261371
```

These identifiers do not directly match.

If the identifiers are not harmonised, the same biological gene may not be recognised as a shared feature.

### Inspect gene identifiers in Seurat

```r
head(rownames(seurat_1))
head(rownames(seurat_2))
```

### Inspect gene identifiers in Scanpy

```python
print(adata_1.var_names[:10])
print(adata_2.var_names[:10])
```

### Important considerations

- Use the correct organism.
- Check the reference genome and annotation release.
- Distinguish gene-level identifiers from transcript identifiers.
- Check Ensembl version suffixes.
- Investigate duplicate gene symbols.
- Do not assume that different identifiers refer to different genes.

### Ensembl version suffixes

An Ensembl ID may contain a version suffix.

Example:

```text
ENSG00000119888.5
```

The suffix indicates an annotation version.

It may be necessary to remove version suffixes when matching identifiers from different sources.

However, preserve the original identifiers in a separate column or mapping record.

Example in R:

```r
gene_ids <- rownames(seurat_1)

clean_gene_ids <- sub(
    "\\.[0-9]+$",
    "",
    gene_ids
)
```

Example in Python:

```python
clean_gene_ids = (
    adata_1.var_names
    .str.replace(r"\.[0-9]+$", "", regex=True)
)
```

Do not remove suffixes blindly without checking the annotation system and intended analysis.

---

## 8. Checking shared genes across datasets

Datasets generated using different gene annotations may contain different feature sets.

Before integration, inspect the overlap.

### Seurat

```r
genes_1 <- rownames(seurat_1)
genes_2 <- rownames(seurat_2)

shared_genes <- intersect(
    genes_1,
    genes_2
)

length(shared_genes)
```

Calculate the percentage of shared genes:

```r
length(shared_genes) /
    length(union(genes_1, genes_2)) * 100
```

### Scanpy

```python
genes_1 = set(adata_1.var_names)
genes_2 = set(adata_2.var_names)

shared_genes = genes_1.intersection(
    genes_2
)

print("Shared genes:", len(shared_genes))
```

Calculate the percentage of shared genes:

```python
all_genes = genes_1.union(genes_2)

percentage_shared = (
    len(shared_genes) / len(all_genes)
) * 100

print("Percentage shared:", percentage_shared)
```

### Interpretation

A low overlap may indicate:

- Different gene annotation versions.
- Different reference genomes.
- Different organisms.
- Different feature definitions.
- Inconsistent identifier formats.

Investigate the reason before proceeding.

### Important

Do not automatically remove all non-shared genes without understanding why they differ.

The appropriate feature set depends on the integration method and scientific objective.

---

## 9. Harmonising metadata

Metadata harmonisation means using consistent column names and definitions across datasets.

### Example problem

Dataset 1:

```text
sample
group
batch_id
```

Dataset 2:

```text
sample_id
condition
sequencing_batch
```

These columns may represent the same information but use different names.

Standardise them before integration.

### Seurat

Add consistent metadata:

```r
seurat_1$sample_id <- "Sample_1"
seurat_1$condition <- "Control"
seurat_1$batch <- "Batch_1"

seurat_2$sample_id <- "Sample_2"
seurat_2$condition <- "Treatment"
seurat_2$batch <- "Batch_2"
```

Inspect:

```r
head(seurat_1@meta.data)
head(seurat_2@meta.data)
```

### Scanpy

```python
adata_1.obs["sample_id"] = "Sample_1"
adata_1.obs["condition"] = "Control"
adata_1.obs["batch"] = "Batch_1"

adata_2.obs["sample_id"] = "Sample_2"
adata_2.obs["condition"] = "Treatment"
adata_2.obs["batch"] = "Batch_2"
```

Inspect:

```python
print(adata_1.obs.head())
print(adata_2.obs.head())
```

### Recommended metadata columns

```text
cell_id
sample_id
condition
batch
donor
tissue
technology
```

Use only the columns relevant to the experimental design.

### Important

A sequencing batch and a biological sample are not necessarily the same thing.

One biological sample may be processed across multiple technical batches, and one batch may contain multiple biological samples.

Represent these variables separately.

---

## 10. Handling duplicate cell barcodes

Cell barcodes are used to identify individual cells.

However, different datasets may contain identical barcode sequences.

For example:

```text
AAACCTGAGAAACCAT-1
AAACCTGAGAAACCAT-1
```

These may belong to different datasets and therefore represent different cells.

If datasets are combined without making identifiers unique, cell names may collide.

### Why is this a problem?

Duplicate cell identifiers can cause:

- Metadata mismatches.
- Incorrect cell selection.
- Overwritten information.
- Errors during object merging.
- Confusion when tracing cells to their original samples.

### Seurat

Add dataset-specific prefixes when creating objects:

```r
seurat_1 <- CreateSeuratObject(
    counts = data_1,
    project = "Dataset_1"
)

seurat_1 <- RenameCells(
    seurat_1,
    add.cell.id = "Dataset_1"
)
```

Repeat for the second dataset:

```r
seurat_2 <- CreateSeuratObject(
    counts = data_2,
    project = "Dataset_2"
)

seurat_2 <- RenameCells(
    seurat_2,
    add.cell.id = "Dataset_2"
)
```

Check:

```r
any(
    duplicated(
        c(
            colnames(seurat_1),
            colnames(seurat_2)
        )
    )
)
```

The expected result is `FALSE`.

### Scanpy

Make cell names unique by adding a dataset prefix:

```python
adata_1.obs_names = [
    "Dataset_1_" + barcode
    for barcode in adata_1.obs_names
]

adata_2.obs_names = [
    "Dataset_2_" + barcode
    for barcode in adata_2.obs_names
]
```

Check:

```python
print(adata_1.obs_names.is_unique)
print(adata_2.obs_names.is_unique)
```

Check across both datasets:

```python
combined_names = (
    list(adata_1.obs_names) +
    list(adata_2.obs_names)
)

print(
    len(combined_names) ==
    len(set(combined_names))
)
```

### Important

Retain the original barcode information in metadata when possible.

A dataset-specific prefix makes the combined cell identifiers unique without changing the biological identity of the cells.

---

## 11. Checking expression matrix compatibility

Before integration, confirm that the datasets contain compatible expression measurements.

Check:

- Are the matrices gene-by-cell or cell-by-gene?
- Are values raw counts or normalised expression?
- Are the same organisms represented?
- Are the same feature types being analysed?
- Are gene identifiers compatible?
- Are the data generated using comparable technologies?

### Raw counts versus normalised values

Raw counts represent the original observed gene-expression counts.

Normalised values have undergone transformations to account for factors such as library size.

These representations are not interchangeable.

### Why retain raw counts?

Raw counts are important for count-based statistical analyses, including pseudobulk differential expression.

Many integration workflows also require or benefit from access to the original counts.

### Seurat

Inspect assay information:

```r
Assays(seurat_1)
```

Inspect available layers:

```r
Layers(seurat_1[["RNA"]])
```

Depending on the Seurat version and object structure, the RNA assay may contain layers such as:

```text
counts
data
scale.data
```

### Scanpy

Inspect AnnData:

```python
print(adata_1)
```

Check whether a raw-count layer exists:

```python
print(adata_1.layers.keys())
```

Inspect the raw matrix if it is stored in a layer:

```python
print(adata_1.layers["counts"])
```

Only use `"counts"` if that layer actually exists and contains raw counts.

### Important

Never assume that the current expression matrix contains raw counts.

Check how the dataset was processed and document the representation being used.

---

## 12. Reviewing sample quality before integration

Integration should not be used to hide poor-quality datasets.

Each dataset should undergo appropriate quality assessment before being combined.

### Useful QC measurements

| Metric | What it indicates |
|---|---|
| Number of detected genes | Cellular transcript complexity |
| Total counts | Library size |
| Mitochondrial percentage | Possible cellular stress or damage |
| Ribosomal percentage | Ribosomal transcript contribution |
| Number of cells | Dataset size |
| Doublet score | Potential multiplets |

### Seurat

```r
VlnPlot(
    seurat_1,
    features = c(
        "nFeature_RNA",
        "nCount_RNA",
        "percent.mt"
    ),
    ncol = 3
)
```

Repeat for the other datasets.

### Scanpy

```python
sc.pl.violin(
    adata_1,
    [
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt"
    ],
    jitter=0.4,
    multi_panel=True
)
```

Repeat for the other datasets.

### Important

Quality-control thresholds should reflect tissue type, technology and experimental context.

Do not apply identical thresholds automatically if datasets have substantially different characteristics.

---

## 13. Standardising gene features

Gene names should be made consistent before matching or combining datasets.

### Potential problems

- Different gene symbols.
- Outdated gene symbols.
- Ensembl IDs in one dataset and gene symbols in another.
- Duplicate symbols.
- Different genome annotations.

### Recommended approach

1. Identify the organism.
2. Identify the reference genome.
3. Identify the gene annotation release.
4. Check the identifier type.
5. Map identifiers using an appropriate annotation resource.
6. Review mapping failures.
7. Check for duplicate identifiers.
8. Preserve the original identifiers.

### Important

When multiple Ensembl IDs map to the same gene symbol, do not simply rename all rows and assume the matrix remains valid.

Duplicate features require a deliberate handling strategy.

For example, counts associated with genuinely equivalent gene features may need to be combined, but only after verifying the annotation mapping and biological meaning.

---

## 14. Comparing dataset characteristics

A dataset summary table helps identify differences before integration.

Example:

| Feature | Dataset 1 | Dataset 2 |
|---|---:|---:|
| Number of cells | 5,000 | 6,000 |
| Number of genes | 20,000 | 19,500 |
| Organism | Human | Human |
| Technology | 10x | 10x |
| Condition | Control | Treatment |
| Batch | Batch 1 | Batch 2 |

These are illustrative values, not actual analysis results.

### Seurat summary

```r
dataset_summary <- data.frame(
    dataset = c(
        "Dataset_1",
        "Dataset_2"
    ),
    cells = c(
        ncol(seurat_1),
        ncol(seurat_2)
    ),
    genes = c(
        nrow(seurat_1),
        nrow(seurat_2)
    )
)

print(dataset_summary)
```

### Scanpy summary

```python
dataset_summary = pd.DataFrame({
    "dataset": [
        "Dataset_1",
        "Dataset_2"
    ],
    "cells": [
        adata_1.n_obs,
        adata_2.n_obs
    ],
    "genes": [
        adata_1.n_vars,
        adata_2.n_vars
    ]
})

print(dataset_summary)
```

Use this summary to identify major differences that need further investigation.

---

## 15. Preparing datasets in Seurat for integration

After checking compatibility and metadata, datasets can be prepared for integration.

The following is an initial preparation workflow using Seurat.

### Step 1: Normalise each dataset

```r
seurat_1 <- NormalizeData(
    seurat_1
)

seurat_2 <- NormalizeData(
    seurat_2
)
```

### Step 2: Identify variable features

```r
seurat_1 <- FindVariableFeatures(
    seurat_1,
    selection.method = "vst",
    nfeatures = 3000
)

seurat_2 <- FindVariableFeatures(
    seurat_2,
    selection.method = "vst",
    nfeatures = 3000
)
```

### Step 3: Select integration features

```r
integration_features <- SelectIntegrationFeatures(
    object.list = list(
        seurat_1,
        seurat_2
    ),
    nfeatures = 3000
)
```

### Step 4: Review selected features

```r
length(integration_features)

head(integration_features)
```

These features will be used in the subsequent anchor-identification workflow.

### Important

This is a preparation stage, not the complete integration procedure.

Anchor identification and integration are covered in later chapters.

The exact normalisation and integration workflow should be selected according to the Seurat version and analysis design.

---

## 16. Preparing datasets in Scanpy

Scanpy uses AnnData objects to store expression matrices and metadata.

A basic preparation workflow can be performed before selecting an integration method.

### Step 1: Confirm compatible gene identifiers

```python
print(adata_1.var_names[:5])
print(adata_2.var_names[:5])
```

### Step 2: Find shared genes

```python
shared_genes = adata_1.var_names.intersection(
    adata_2.var_names
)

print("Shared genes:", len(shared_genes))
```

### Step 3: Subset to shared genes when appropriate

```python
adata_1_shared = adata_1[
    :, shared_genes
].copy()

adata_2_shared = adata_2[
    :, shared_genes
].copy()
```

Only perform this step when the selected integration method requires a common feature set and the shared features have been verified.

### Step 4: Confirm dimensions

```python
print(adata_1_shared.shape)
print(adata_2_shared.shape)
```

### Step 5: Confirm unique cell identifiers

```python
assert adata_1_shared.obs_names.is_unique
assert adata_2_shared.obs_names.is_unique
```

### Important

Scanpy supports multiple integration approaches through its ecosystem.

Some methods require a shared feature matrix, while others have additional requirements.

Do not assume that every integration method uses exactly the same preparation steps.

---

## 17. Common preparation mistakes

### Mistake 1: Combining datasets with incompatible gene identifiers

**Problem:** Shared genes are not recognised correctly.

**Solution:** Harmonise gene identifiers using an appropriate annotation resource.

### Mistake 2: Ignoring duplicate cell barcodes

**Problem:** Different cells may receive identical identifiers.

**Solution:** Add dataset-specific prefixes and retain original barcode information.

### Mistake 3: Mixing sample and batch metadata

**Problem:** Biological replication and technical processing information become confused.

**Solution:** Store sample ID and batch as separate metadata columns.

### Mistake 4: Integrating poor-quality datasets

**Problem:** Low-quality cells may distort the integrated representation.

**Solution:** Complete quality assessment before integration.

### Mistake 5: Assuming all matrices contain raw counts

**Problem:** Incorrect data representations may be used for downstream analysis.

**Solution:** Inspect the assay, layer and processing history.

### Mistake 6: Removing non-shared genes without investigation

**Problem:** Useful biological information may be lost.

**Solution:** Understand why features differ before selecting the common feature set.

### Mistake 7: Ignoring organism differences

**Problem:** Gene identifiers and biological annotations may not match.

**Solution:** Confirm organism identity before mapping or integration.

### Mistake 8: Ignoring confounding

**Problem:** Biological condition and technical batch may be inseparable.

**Solution:** Inspect the experimental design before choosing a correction method.

---

## 18. Practical exercise

Prepare two single-cell RNA-seq datasets for integration.

### Dataset A

- Control sample.
- Batch 1.
- Human tissue.
- 10x Genomics data.

### Dataset B

- Treatment sample.
- Batch 2.
- Human tissue.
- 10x Genomics data.

### Part A: Inspect files

Use Linux commands to:

- List dataset files.
- Inspect feature files.
- Inspect barcode files.
- Check file sizes.

### Part B: Load datasets

Use Seurat or Scanpy to import both datasets.

### Part C: Inspect dimensions

Record:

- Number of cells.
- Number of genes.
- Gene identifier type.
- Expression matrix representation.

### Part D: Harmonise metadata

Create consistent columns:

```text
sample_id
condition
batch
```

### Part E: Check identifiers

- Compare gene identifiers.
- Identify shared genes.
- Check duplicate features.
- Confirm the organism.

### Part F: Make cell IDs unique

Add dataset-specific prefixes.

### Part G: Review QC

Generate violin plots or equivalent QC summaries.

### Part H: Prepare for integration

For Seurat:

- Normalise datasets.
- Identify variable features.
- Select integration features.

For Scanpy:

- Confirm compatible feature identifiers.
- Identify shared genes where required.
- Check AnnData structure.

### Part I: Document the preparation

Create a dataset summary table and record any compatibility issues.

Do not proceed to integration until the important inconsistencies have been investigated.

---

## 19. Self-assessment questions

1. Why should datasets be inspected before integration?
2. What information is stored in a single-cell expression matrix?
3. What is the purpose of cell metadata?
4. Why should gene identifiers be consistent?
5. What are Ensembl gene identifiers?
6. Why can cell barcodes overlap between datasets?
7. How can duplicate cell identifiers be avoided?
8. What is metadata harmonisation?
9. Why should sample ID and batch be stored separately?
10. Why should raw counts be preserved?
11. What is the purpose of identifying shared genes?
12. Why should quality control be performed before integration?
13. What does `SelectIntegrationFeatures()` do in Seurat?
14. Why should non-shared genes not be removed without investigation?
15. What problems can occur when biological condition and batch are confounded?

---

## 20. Key points to remember

- Dataset preparation is an essential step before integration.
- Inspect expression matrices, feature annotations and metadata.
- Use compatible gene identifiers.
- Check the overlap of gene features across datasets.
- Harmonise metadata column names and definitions.
- Add dataset-specific prefixes to prevent duplicate cell identifiers.
- Preserve original barcode and sample information.
- Distinguish biological samples from technical batches.
- Retain raw counts for appropriate downstream analyses.
- Review dataset quality before integration.
- Do not remove non-shared features without understanding why they differ.
- Integration workflows have method-specific preparation requirements.
- Document all preprocessing and compatibility decisions.

---

## 21. References and further reading

1. Seurat documentation:
   https://satijalab.org/seurat/

2. Seurat integration introduction:
   https://satijalab.org/seurat/articles/integration_introduction

3. Scanpy documentation:
   https://scanpy.readthedocs.io/

4. AnnData documentation:
   https://anndata.readthedocs.io/

5. Ensembl genome browser:
   https://www.ensembl.org/

6. NCBI Gene:
   https://www.ncbi.nlm.nih.gov/gene/

7. 10x Genomics support:
   https://www.10xgenomics.com/support

8. Bioconductor:
   https://www.bioconductor.org/
