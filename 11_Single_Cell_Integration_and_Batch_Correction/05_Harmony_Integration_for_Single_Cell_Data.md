
# 5. Harmony Integration for Single-Cell Data

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the purpose of Harmony integration.
- Explain how Harmony corrects batch effects.
- Understand the relationship between PCA and Harmony.
- Install and load the Harmony package.
- Apply Harmony to a Seurat object.
- Integrate multiple samples using batch metadata.
- Perform clustering and UMAP using Harmony embeddings.
- Evaluate batch correction and biological conservation.
- Identify common Harmony integration problems.
- Understand when Harmony is an appropriate integration method.

---

## 2. Introduction to Harmony

Harmony is an algorithm developed to correct batch effects in single-cell datasets.

It is commonly used with single-cell RNA sequencing data.

When multiple samples are combined, technical differences can cause cells from the same biological population to appear different simply because they were processed in different batches.

Harmony aims to reduce these unwanted differences.

### Why use Harmony?

Consider an experiment in which single-cell RNA-seq data are collected from three samples.

- Sample 1 is processed on one day.
- Sample 2 is processed on another day.
- Sample 3 is processed using a different sequencing batch.

Even if the samples contain similar cell types, technical differences may affect their expression profiles.

Harmony attempts to align corresponding cell populations across batches in a low-dimensional representation.

### General workflow

```text
Single-cell RNA-seq data
          |
          v
Quality control
          |
          v
Normalisation
          |
          v
Variable feature selection
          |
          v
Scaling
          |
          v
PCA
          |
          v
Harmony batch correction
          |
          v
Corrected low-dimensional embedding
          |
          v
Neighbour graph construction
          |
          v
Clustering and UMAP
          |
          v
Biological interpretation
```

### Important

Harmony does not replace the complete RNA-seq preprocessing workflow.

It is generally applied after initial preprocessing and PCA.

---

## 3. Understanding the principle of Harmony

Harmony works in a low-dimensional space, usually using principal components.

It uses information about batch membership to identify and reduce unwanted batch-associated variation.

### Main idea

Suppose two batches contain the same cell population.

However, technical differences cause their cells to occupy different regions in PCA space.

Harmony attempts to bring corresponding populations closer together while preserving meaningful biological structure.

### Conceptual example

Before Harmony:

```text
PCA space

Batch 1 cells:  ● ● ● ●

Batch 2 cells:                  ▲ ▲ ▲ ▲

The same cell population appears separated.
```

After Harmony:

```text
Harmony space

              ● ▲ ● ▲
             ▲ ● ▲ ●

Corresponding populations are better aligned.
```

These diagrams are conceptual illustrations, not actual analysis results.

### What information does Harmony use?

Harmony uses:

- Low-dimensional cell embeddings.
- Batch or covariate metadata.
- Clustering-like assignments.
- Iterative correction of cell embeddings.

### Important distinction

Harmony corrects low-dimensional embeddings.

It does not directly generate a corrected raw count matrix.

The original RNA counts remain available in the Seurat object.

---

## 4. Harmony and PCA

PCA is commonly performed before Harmony.

PCA reduces the dimensionality of gene-expression data and provides the input representation for Harmony.

### PCA

PCA identifies major directions of variation in the dataset.

```text
Normalised expression
        |
        v
       PCA
        |
        v
Principal component embeddings
```

### Harmony

Harmony uses the PCA embeddings and batch information to correct unwanted batch-associated differences.

```text
PCA embeddings
      |
      v
   Harmony
      |
      v
Corrected embeddings
```

### Why is this useful?

Instead of modifying thousands of gene-expression measurements directly, Harmony adjusts the low-dimensional representation used for downstream analysis.

This can make integration computationally efficient.

### Important

The number of principal components supplied to Harmony should be selected carefully.

Using too few components may miss important biological variation.

Using too many may introduce noise or unhelpful variation.

---

## 5. Installing Harmony

Harmony can be used with Seurat through the `harmony` R package.

Install it from CRAN:

```r
install.packages("harmony")
```

Load the required packages:

```r
library(Seurat)
library(harmony)
library(ggplot2)
```

Check the installed package version:

```r
packageVersion("harmony")
```

Check the Seurat version:

```r
packageVersion("Seurat")
```

### Installation note

Harmony installation may require additional R dependencies.

If installation fails, read the error message and check whether the required packages and system libraries are available.

---

## 6. Preparing the Seurat object

Harmony is commonly applied to a combined Seurat object containing multiple samples.

Each cell should have metadata identifying its sample or batch.

### Step 1: Load datasets

```r
data_1 <- Read10X(
    data.dir = "Dataset_1/"
)

data_2 <- Read10X(
    data.dir = "Dataset_2/"
)

data_3 <- Read10X(
    data.dir = "Dataset_3/"
)
```

### Step 2: Create Seurat objects

```r
seurat_1 <- CreateSeuratObject(
    counts = data_1,
    project = "Sample_1"
)

seurat_2 <- CreateSeuratObject(
    counts = data_2,
    project = "Sample_2"
)

seurat_3 <- CreateSeuratObject(
    counts = data_3,
    project = "Sample_3"
)
```

### Step 3: Add metadata

```r
seurat_1$sample_id <- "Sample_1"
seurat_1$batch <- "Batch_1"

seurat_2$sample_id <- "Sample_2"
seurat_2$batch <- "Batch_2"

seurat_3$sample_id <- "Sample_3"
seurat_3$batch <- "Batch_3"
```

If the experiment contains biological conditions, add them separately.

```r
seurat_1$condition <- "Control"
seurat_2$condition <- "Control"
seurat_3$condition <- "Treatment"
```

### Step 4: Make cell identifiers unique

```r
seurat_1 <- RenameCells(
    seurat_1,
    add.cell.id = "Sample_1"
)

seurat_2 <- RenameCells(
    seurat_2,
    add.cell.id = "Sample_2"
)

seurat_3 <- RenameCells(
    seurat_3,
    add.cell.id = "Sample_3"
)
```

### Step 5: Merge objects

```r
combined <- merge(
    x = seurat_1,
    y = list(
        seurat_2,
        seurat_3
    )
)
```

Inspect the object:

```r
combined
```

Check the metadata:

```r
head(combined@meta.data)
```

Check the number of cells in each batch:

```r
table(combined$batch)
```

Check the number of cells in each condition:

```r
table(combined$condition)
```

### Important

The batch variable should represent the technical grouping that you want Harmony to account for.

Do not automatically use condition as the batch variable.

If treatment and control are the biological groups being compared, correcting away the condition effect may remove the biological signal of interest.

---

## 7. Preprocessing before Harmony

Harmony is generally applied after normalisation, variable feature selection, scaling and PCA.

### Step 1: Normalise the data

```r
combined <- NormalizeData(
    combined,
    normalization.method = "LogNormalize",
    scale.factor = 10000
)
```

### Step 2: Identify variable features

```r
combined <- FindVariableFeatures(
    combined,
    selection.method = "vst",
    nfeatures = 3000
)
```

### Step 3: Scale the data

```r
combined <- ScaleData(
    combined,
    features = VariableFeatures(combined)
)
```

### Step 4: Run PCA

```r
combined <- RunPCA(
    combined,
    features = VariableFeatures(combined),
    npcs = 50
)
```

### Step 5: Inspect PCA

```r
ElbowPlot(
    combined,
    ndims = 50
)
```

Visualise the uncorrected PCA:

```r
DimPlot(
    combined,
    reduction = "pca",
    group.by = "batch"
)
```

### Why inspect PCA before Harmony?

This helps identify whether cells are separated according to batch before correction.

It also provides a reference for evaluating the corrected embeddings later.

---

## 8. Running Harmony in Seurat

Harmony can be applied using `RunHarmony()`.

### Basic workflow

```r
combined <- RunHarmony(
    object = combined,
    group.by.vars = "batch"
)
```

The `group.by.vars` argument identifies the metadata variable that represents the batch effect to correct.

### Specify the PCA dimensions

It is often useful to explicitly specify the dimensions used for integration.

```r
combined <- RunHarmony(
    object = combined,
    group.by.vars = "batch",
    reduction = "pca",
    dims.use = 1:30,
    reduction.save = "harmony"
)
```

### Understanding the parameters

| Parameter | Purpose |
|---|---|
| `object` | Seurat object containing the datasets |
| `group.by.vars` | Metadata variable representing batch |
| `reduction` | Input dimensional reduction |
| `dims.use` | Dimensions used for correction |
| `reduction.save` | Name of the stored Harmony reduction |

### What happens after running Harmony?

Harmony generates a corrected low-dimensional representation.

This is stored as a dimensional reduction in the Seurat object.

It is commonly named `harmony`.

Inspect available reductions:

```r
Reductions(combined)
```

Inspect the Harmony embedding:

```r
Embeddings(
    combined,
    reduction = "harmony"
)
```

### Important

Harmony does not replace the original PCA reduction.

Both representations can be retained for comparison.

---

## 9. Downstream analysis using Harmony embeddings

After Harmony correction, use the Harmony reduction for neighbour graph construction and downstream clustering.

### Step 1: Find neighbours

```r
combined <- FindNeighbors(
    combined,
    reduction = "harmony",
    dims = 1:30
)
```

### Step 2: Identify clusters

```r
combined <- FindClusters(
    combined,
    resolution = 0.5
)
```

### Step 3: Run UMAP

```r
combined <- RunUMAP(
    combined,
    reduction = "harmony",
    dims = 1:30
)
```

### Step 4: Visualise clusters

```r
DimPlot(
    combined,
    reduction = "umap",
    label = TRUE
)
```

### Step 5: Visualise batch distribution

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "batch"
)
```

### Step 6: Visualise biological condition

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "condition"
)
```

### Important

When using Harmony, downstream graph construction and UMAP should explicitly use the Harmony reduction.

Otherwise, the analysis may unintentionally use the original PCA representation.

---

## 10. Using Harmony with multiple batch variables

Some experiments contain more than one technical variable.

For example:

- Sequencing run.
- Processing day.
- Experimental site.
- Library preparation batch.

Harmony can accept multiple covariates through `group.by.vars`.

Example:

```r
combined <- RunHarmony(
    object = combined,
    group.by.vars = c(
        "sequencing_batch",
        "processing_day"
    ),
    reduction = "pca",
    dims.use = 1:30
)
```

### Important considerations

Before correcting multiple variables:

1. Check whether the variables represent genuine technical effects.
2. Check whether they are strongly associated with biological condition.
3. Check whether the experimental design allows their effects to be distinguished.
4. Avoid correcting variables that represent the biological question.

### Confounding

Suppose every control sample was processed in Batch 1 and every treatment sample was processed in Batch 2.

In this situation, batch and condition are completely confounded.

It may be impossible to distinguish a true treatment effect from a batch effect using the available data alone.

Harmony cannot solve this experimental-design problem.

---

## 11. Evaluating Harmony integration

After correction, evaluate whether batch-associated differences have been reduced without removing important biological variation.

### 11.1 Compare PCA and Harmony embeddings

Visualise the PCA representation:

```r
DimPlot(
    combined,
    reduction = "pca",
    group.by = "batch"
)
```

Visualise the Harmony-based UMAP:

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "batch"
)
```

Compare the distributions.

### 11.2 Check biological conditions

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "condition"
)
```

Check whether meaningful condition-associated differences remain.

### 11.3 Check cell-type markers

For example:

```r
DefaultAssay(combined) <- "RNA"

FeaturePlot(
    combined,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1"
    )
)
```

These genes are illustrative markers. Select markers appropriate to the tissue and cell populations being studied.

### 11.4 Check cluster markers

```r
DefaultAssay(combined) <- "RNA"

markers <- FindAllMarkers(
    combined,
    only.pos = TRUE
)
```

Review whether clusters have biologically meaningful marker expression.

### 11.5 Compare cell-type proportions

Check whether cell populations are represented across samples.

For example:

```r
table(
    combined$seurat_clusters,
    combined$batch
)
```

If cell-type annotations are available:

```r
table(
    combined$cell_type,
    combined$batch
)
```

### Important

Harmony should not be judged only by how well batches mix on UMAP.

A good result should also preserve:

- Cell-type identities.
- Marker-gene expression.
- Relevant condition-associated differences.
- Meaningful biological variation.

---

## 12. Quantitative evaluation of integration

Visual inspection is important, but quantitative metrics can provide additional evidence.

### 12.1 Batch mixing

These metrics assess how well cells from different batches are represented within shared populations.

Examples include:

- Local inverse Simpson's index (LISI).
- k-nearest-neighbour batch mixing.
- Graph connectivity.

### 12.2 Biological conservation

These metrics assess whether meaningful biological structure remains.

Examples include:

- Cell-type silhouette scores.
- Cell-type neighbourhood conservation.
- Marker-gene conservation.

### 12.3 Evaluate both objectives

Integration evaluation should consider two questions:

1. Have unwanted technical differences been reduced?
2. Has meaningful biological variation been preserved?

A method that produces excellent batch mixing but removes genuine biological differences is not a successful integration for many biological questions.

---

## 13. Harmony versus Seurat anchor-based integration

Harmony and Seurat anchor-based integration are different approaches.

| Feature | Harmony | Anchor-based integration |
|---|---|---|
| Main approach | Corrects low-dimensional embeddings | Identifies corresponding cells using anchors |
| Main input | PCA embeddings and metadata | Multiple expression datasets |
| Correction | Embedding correction | Integrated expression representation |
| Main function | `RunHarmony()` | `FindIntegrationAnchors()` and `IntegrateData()` |
| Seurat v5 support | Harmony integration workflow | `IntegrateLayers()` |
| Common output | Harmony dimensional reduction | Integrated assay or reduction |

### When might Harmony be useful?

- Large single-cell datasets.
- Multiple samples or batches.
- Efficient correction of low-dimensional embeddings.
- Workflows where corrected embeddings are used for clustering and visualisation.

### When might anchor-based integration be useful?

- When anchor-based matching is appropriate for the datasets.
- When an integrated expression representation is required.
- When comparing different Seurat integration strategies.

### Important

These approaches are not interchangeable in every situation.

Method selection should consider dataset structure, biological objectives, computational requirements and evaluation results.

---

## 14. Harmony in Seurat v5

Harmony can also be used in Seurat v5.

The central idea remains the same:

1. Prepare the expression data.
2. Run PCA.
3. Apply Harmony to the PCA embeddings.
4. Use the Harmony reduction for downstream analysis.

A typical Seurat v5 workflow is:

```r
library(Seurat)
library(harmony)

combined <- NormalizeData(combined)

combined <- FindVariableFeatures(
    combined,
    nfeatures = 3000
)

combined <- ScaleData(combined)

combined <- RunPCA(
    combined,
    npcs = 50
)

combined <- RunHarmony(
    combined,
    group.by.vars = "batch",
    reduction = "pca",
    dims.use = 1:30
)

combined <- FindNeighbors(
    combined,
    reduction = "harmony",
    dims = 1:30
)

combined <- FindClusters(
    combined,
    resolution = 0.5
)

combined <- RunUMAP(
    combined,
    reduction = "harmony",
    dims = 1:30
)
```

### Seurat v5 note

Seurat v5 introduced an assay layer-based structure.

The precise preprocessing steps may differ depending on whether the object contains one combined RNA layer or multiple split layers.

Harmony is applied to a dimensional reduction, so do not assume that `IntegrateLayers()` is required for every Harmony workflow.

Check the installed package documentation and object structure before running the analysis.

---

## 15. Common Harmony problems and troubleshooting

### Problem 1: Harmony does not improve batch mixing

Possible causes:

- Incorrect batch metadata.
- Strong technical differences.
- Poor PCA representation.
- Too few or inappropriate dimensions.
- Biological and technical effects are confounded.

Solutions:

- Check the batch metadata.
- Inspect PCA before correction.
- Review the experimental design.
- Compare different reasonable dimensional settings.

### Problem 2: Biological populations become mixed

Possible causes:

- Overcorrection.
- Batch is strongly associated with biological condition.
- Incorrect covariates were supplied.

Solutions:

- Check marker-gene expression.
- Compare with the uncorrected PCA.
- Reconsider which metadata variables should be corrected.
- Evaluate biological conservation.

### Problem 3: `RunHarmony()` cannot find the batch variable

Possible cause:

The metadata column supplied to `group.by.vars` does not exist.

Check:

```r
colnames(combined@meta.data)
```

Then:

```r
table(combined$batch)
```

### Problem 4: Harmony reduction is missing

Check:

```r
Reductions(combined)
```

If `harmony` is missing, confirm that `RunHarmony()` completed successfully.

### Problem 5: Downstream analysis still uses PCA

Possible cause:

The reduction argument was not changed in the downstream functions.

Use:

```r
FindNeighbors(
    combined,
    reduction = "harmony",
    dims = 1:30
)
```

### Problem 6: Installation fails

Check:

```r
install.packages("harmony")
```

Review the installation error and required dependencies.

Restart R after resolving package installation problems.

---

## 16. Practical exercise

Use two or more single-cell RNA-seq datasets.

### Part A: Prepare the data

1. Load the count matrices.
2. Create Seurat objects.
3. Add sample identifiers.
4. Add batch metadata.
5. Add biological condition metadata.
6. Make cell identifiers unique.
7. Merge the objects.

### Part B: Preprocess

1. Normalise the data.
2. Identify variable features.
3. Scale the data.
4. Run PCA.
5. Visualise PCA by batch.

### Part C: Apply Harmony

Run:

```r
combined <- RunHarmony(
    object = combined,
    group.by.vars = "batch",
    reduction = "pca",
    dims.use = 1:30
)
```

### Part D: Perform downstream analysis

1. Find neighbours using Harmony.
2. Identify clusters.
3. Run UMAP using Harmony.
4. Visualise the clusters.

### Part E: Evaluate integration

Generate plots grouped by:

- Batch.
- Condition.
- Cluster.
- Cell type.

### Part F: Interpret the results

Answer the following:

1. Did cells from different batches become better aligned?
2. Were known cell populations preserved?
3. Were condition-associated differences retained?
4. Did any clusters become difficult to interpret?
5. Is Harmony suitable for the biological question?

---

## 17. Best practices

- Perform quality control before integration.
- Use appropriate normalisation and variable feature selection.
- Inspect PCA before applying Harmony.
- Use accurate batch metadata.
- Do not automatically correct biological conditions.
- Select dimensions based on the data.
- Use the Harmony reduction for downstream graph-based analysis.
- Compare results before and after correction.
- Evaluate biological conservation as well as batch mixing.
- Keep original RNA counts available.
- Record the Harmony and Seurat package versions.
- Save the analysis parameters and metadata definitions.
- Do not interpret UMAP separation or mixing as definitive evidence by itself.

### Important note about differential expression

Harmony generates corrected embeddings, not a corrected raw count matrix.

Do not use Harmony embeddings as gene-expression counts for differential expression.

For count-based differential expression, use the appropriate original expression data and statistical design.

When multiple biological replicates are available, pseudobulk analysis can be useful for condition-level comparisons.

---

## 18. Self-assessment questions

1. What is Harmony?
2. Why is Harmony commonly applied after PCA?
3. What information does Harmony use to correct batch effects?
4. What is stored in the Harmony reduction?
5. Does Harmony modify raw RNA counts?
6. What does `group.by.vars` specify?
7. Why should batch and condition metadata be stored separately?
8. What happens when batch and condition are completely confounded?
9. Why should downstream neighbour construction use the Harmony reduction?
10. How can Harmony integration be evaluated?
11. What is overcorrection?
12. How does Harmony differ from anchor-based integration?
13. Why should original RNA counts be retained?
14. Why is batch mixing alone insufficient to evaluate integration?

---

## 19. Key points to remember

- Harmony is a method for correcting batch-associated differences in low-dimensional embeddings.
- It is commonly applied after PCA.
- `RunHarmony()` performs Harmony integration in a Seurat workflow.
- `group.by.vars` identifies the batch or covariate information used for correction.
- Harmony creates a corrected dimensional reduction.
- Downstream neighbour construction, clustering and UMAP can use the Harmony reduction.
- Harmony does not generate corrected raw RNA counts.
- Batch metadata and biological condition metadata should be distinguished.
- Confounded experimental designs cannot be solved by integration alone.
- Successful integration should reduce unwanted technical variation while preserving meaningful biology.

---

## 20. References and further reading

1. Korsunsky I et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods*.
   https://doi.org/10.1038/s41592-019-0619-0

2. Harmony GitHub repository:
   https://github.com/immunogenomics/harmony

3. Harmony documentation:
   https://portals.broadinstitute.org/harmony/

4. Seurat reference documentation:
   https://satijalab.org/seurat/reference/

5. Seurat integration introduction:
   https://satijalab.org/seurat/articles/integration_introduction

6. Seurat v5 integration:
   https://satijalab.org/seurat/articles/seurat5_integration
