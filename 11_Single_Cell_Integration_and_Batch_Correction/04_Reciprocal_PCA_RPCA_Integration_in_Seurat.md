
# 4. Reciprocal PCA (RPCA) Integration in Seurat

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the principle of Reciprocal PCA integration.
- Explain how RPCA differs from standard PCA-based anchor identification.
- Understand why reciprocal projections are used.
- Prepare multiple datasets for RPCA integration.
- Identify anchors using RPCA.
- Integrate datasets using the Seurat anchor-based workflow.
- Use RPCA through Seurat v5's `IntegrateLayers()` workflow.
- Evaluate the quality of RPCA integration.
- Identify situations where RPCA is appropriate.
- Troubleshoot common RPCA integration problems.

---

## 2. Introduction to Reciprocal PCA

Reciprocal PCA (RPCA) is an integration approach available in Seurat.

It is designed to identify corresponding cells across datasets using principal component analysis.

RPCA uses PCA representations calculated separately for the datasets.

The datasets are projected into each other's PCA spaces to identify corresponding cell populations.

These correspondences are then used to identify integration anchors.

### Why is RPCA useful?

Single-cell datasets can contain many cells and substantial technical variation.

Some integration methods can become computationally expensive when processing large datasets.

RPCA provides a computationally efficient alternative to the standard CCA-based anchor-finding approach in many situations.

It can be particularly useful when datasets contain broadly shared cell populations and similar biological structures.

### General workflow

```text
Dataset 1                  Dataset 2
    |                          |
    v                          v
Normalisation             Normalisation
    |                          |
    v                          v
Variable features         Variable features
    |                          |
    v                          v
PCA independently         PCA independently
    |                          |
    +------------+-------------+
                 |
                 v
       Reciprocal projection
                 |
                 v
       Identify matching cells
                 |
                 v
       Find integration anchors
                 |
                 v
        Integrate datasets
                 |
                 v
        Downstream analysis
```

---

## 3. Understanding PCA before RPCA

Principal component analysis (PCA) is a dimensionality-reduction method.

It transforms high-dimensional gene-expression data into a smaller number of principal components.

Each principal component represents a direction of variation in the data.

### Example

A single-cell dataset may contain expression measurements for thousands of genes.

Instead of analysing all genes directly, PCA represents the main patterns of variation using a smaller number of components.

```text
Gene expression matrix
       |
       v
      PCA
       |
       v
Principal components
       |
       v
Lower-dimensional representation
```

### Why is PCA useful for integration?

PCA provides a compact representation of each dataset.

RPCA uses these representations to identify corresponding cells across datasets.

### Important

PCA is performed independently for each dataset before reciprocal projection.

This is different from simply running PCA once on a combined dataset.

---

## 4. Understanding reciprocal projection

The term reciprocal refers to projecting each dataset into the PCA space of the other dataset.

Consider two datasets:

- Dataset A.
- Dataset B.

Each dataset has its own PCA representation.

### Projection process

```text
Dataset A                     Dataset B
    |                             |
    v                             v
PCA space A                  PCA space B
    |                             |
    v                             v
Project A into B             Project B into A
    |                             |
    +-------------+---------------+
                  |
                  v
       Identify corresponding cells
                  |
                  v
           Integration anchors
```

### Why use reciprocal projections?

Using both directions helps identify cell correspondences that are supported across the two PCA spaces.

This can improve the specificity of anchor identification.

### Conceptual example

Suppose an epithelial cell in Dataset A is compared with cells in Dataset B.

If the cells show consistent neighbourhood relationships across the reciprocal projections, they may be identified as a corresponding pair.

These correspondences contribute to anchor identification.

### Important

RPCA does not guarantee that every cell will have a match.

Some cell populations may be unique to one dataset or may differ substantially between conditions.

---

## 5. RPCA versus CCA-based integration

Seurat supports multiple approaches for identifying integration anchors.

Two commonly discussed approaches are:

- Canonical correlation analysis (CCA).
- Reciprocal PCA (RPCA).

### CCA-based integration

CCA identifies correlated patterns of variation across datasets.

It can help identify shared biological populations even when datasets contain substantial differences.

### RPCA-based integration

RPCA uses PCA representations calculated separately for each dataset and reciprocal projections to identify corresponding cells.

### Comparison

| Feature | CCA | RPCA |
|---|---|---|
| Main approach | Canonical correlation analysis | Reciprocal PCA |
| Projection | Uses shared correlated structure | Uses reciprocal PCA projections |
| Computational cost | Can be higher | Often lower |
| Dataset similarity | Can handle substantial differences | Often best with broadly comparable datasets |
| Integration behaviour | Can align strongly different datasets | More conservative in many settings |
| Main consideration | May require more computation | May fail to align highly dissimilar populations |

### When should RPCA be considered?

RPCA is often useful when:

- Datasets have similar cell populations.
- The same tissue is studied across multiple samples.
- Experimental protocols are reasonably comparable.
- Computational efficiency is important.
- A conservative integration approach is preferred.

### When might CCA be considered?

CCA may be useful when:

- Datasets contain substantial biological or technical differences.
- Shared populations are difficult to align.
- A more flexible alignment strategy is required.

The best method depends on the data and the biological question.

---

## 6. Preparing datasets for RPCA

Before performing RPCA, prepare each dataset carefully.

Each object should contain:

- Compatible gene identifiers.
- Appropriate quality-controlled cells.
- Consistent metadata.
- Unique cell identifiers.
- A suitable RNA expression assay.

### Load required packages

```r
library(Seurat)
library(ggplot2)
```

Check the Seurat version:

```r
packageVersion("Seurat")
```

### Load datasets

```r
data_1 <- Read10X(
    data.dir = "Dataset_1/"
)

data_2 <- Read10X(
    data.dir = "Dataset_2/"
)
```

Create objects:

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

### Add metadata

```r
seurat_1$sample_id <- "Sample_1"
seurat_1$condition <- "Control"
seurat_1$batch <- "Batch_1"

seurat_2$sample_id <- "Sample_2"
seurat_2$condition <- "Treatment"
seurat_2$batch <- "Batch_2"
```

### Rename cells

```r
seurat_1 <- RenameCells(
    seurat_1,
    add.cell.id = "Dataset_1"
)

seurat_2 <- RenameCells(
    seurat_2,
    add.cell.id = "Dataset_2"
)
```

### Inspect objects

```r
seurat_1
seurat_2
```

Confirm that the datasets are compatible before continuing.

---

## 7. Normalising datasets

RPCA requires a suitable expression representation for PCA.

A common workflow uses log-normalised data.

### Apply LogNormalize

```r
seurat_1 <- NormalizeData(
    seurat_1,
    normalization.method = "LogNormalize",
    scale.factor = 10000
)

seurat_2 <- NormalizeData(
    seurat_2,
    normalization.method = "LogNormalize",
    scale.factor = 10000
)
```

### Identify variable features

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

### Select shared integration features

```r
integration_features <- SelectIntegrationFeatures(
    object.list = list(
        seurat_1,
        seurat_2
    ),
    nfeatures = 3000
)
```

Inspect:

```r
length(integration_features)
```

### Why is this important?

The integration features provide a common gene set for comparing the datasets.

Inconsistent identifiers or insufficient shared features can affect anchor identification.

---

## 8. Scaling and running PCA independently

A major feature of RPCA is that PCA is performed separately for each dataset.

### Step 1: Scale the datasets

```r
seurat_1 <- ScaleData(
    seurat_1,
    features = integration_features,
    verbose = FALSE
)

seurat_2 <- ScaleData(
    seurat_2,
    features = integration_features,
    verbose = FALSE
)
```

### Step 2: Run PCA on Dataset 1

```r
seurat_1 <- RunPCA(
    seurat_1,
    features = integration_features,
    npcs = 50,
    verbose = FALSE
)
```

### Step 3: Run PCA on Dataset 2

```r
seurat_2 <- RunPCA(
    seurat_2,
    features = integration_features,
    npcs = 50,
    verbose = FALSE
)
```

### Why run PCA independently?

Each dataset may have its own technical and biological variation.

Independent PCA creates a separate low-dimensional representation for each dataset.

RPCA uses these representations during reciprocal projection.

### Inspect PCA

```r
ElbowPlot(
    seurat_1,
    ndims = 50
)
```

```r
ElbowPlot(
    seurat_2,
    ndims = 50
)
```

Review whether the selected dimensions capture useful variation.

---

## 9. Identifying anchors using RPCA

After scaling and PCA, identify integration anchors using `FindIntegrationAnchors()`.

### Run RPCA anchor identification

```r
anchors_rpca <- FindIntegrationAnchors(
    object.list = list(
        seurat_1,
        seurat_2
    ),
    anchor.features = integration_features,
    reduction = "rpca",
    dims = 1:30
)
```

### Understanding the parameters

| Parameter | Purpose |
|---|---|
| `object.list` | Contains the individual datasets |
| `anchor.features` | Features used to identify anchors |
| `reduction` | Specifies the anchor-finding reduction method |
| `dims` | Principal-component dimensions used |

### What does `reduction = "rpca"` mean?

It tells Seurat to use reciprocal PCA for identifying anchors.

This differs from the default CCA-based approach.

### Inspect the anchor object

```r
anchors_rpca
```

### Important

RPCA anchor finding depends on the selected dimensions and quality of the individual PCA representations.

The number of dimensions should be selected using the data rather than copied automatically from an example.

---

## 10. Integrating datasets using RPCA anchors

Once anchors have been identified, integrate the datasets.

```r
integrated_rpca <- IntegrateData(
    anchorset = anchors_rpca,
    dims = 1:30
)
```

Inspect the object:

```r
integrated_rpca
```

Check available assays:

```r
Assays(integrated_rpca)
```

Set the integrated assay as the default:

```r
DefaultAssay(integrated_rpca) <- "integrated"
```

### What happens during integration?

Seurat uses the anchor information to calculate corrections and construct an integrated expression representation.

This representation is intended to reduce unwanted differences while retaining shared biological structure.

### Important

The integrated assay is not the original raw count matrix.

Keep the RNA assay available for gene-expression analysis and count-based downstream methods.

---

## 11. Performing downstream analysis

After RPCA integration, downstream analysis can be performed using the integrated representation.

### Scale integrated data

```r
integrated_rpca <- ScaleData(
    integrated_rpca,
    verbose = FALSE
)
```

### Run PCA

```r
integrated_rpca <- RunPCA(
    integrated_rpca,
    npcs = 30,
    verbose = FALSE
)
```

### Find neighbours

```r
integrated_rpca <- FindNeighbors(
    integrated_rpca,
    dims = 1:20
)
```

### Identify clusters

```r
integrated_rpca <- FindClusters(
    integrated_rpca,
    resolution = 0.5
)
```

### Run UMAP

```r
integrated_rpca <- RunUMAP(
    integrated_rpca,
    dims = 1:20
)
```

### Visualise clusters

```r
DimPlot(
    integrated_rpca,
    reduction = "umap",
    label = TRUE
)
```

### Visualise by batch

```r
DimPlot(
    integrated_rpca,
    reduction = "umap",
    group.by = "batch"
)
```

### Visualise by condition

```r
DimPlot(
    integrated_rpca,
    reduction = "umap",
    group.by = "condition"
)
```

---

## 12. RPCA integration using Seurat v5

Seurat v5 provides a layer-based workflow through `IntegrateLayers()`.

RPCA can be used through the `RPCAIntegration` method.

This is an alternative to the older `FindIntegrationAnchors()` and `IntegrateData()` workflow.

### Step 1: Combine datasets

```r
combined <- merge(
    seurat_1,
    y = seurat_2
)
```

Ensure that cell identifiers are unique before merging.

### Step 2: Split the RNA assay by batch

```r
combined[["RNA"]] <- split(
    combined[["RNA"]],
    f = combined$batch
)
```

### Step 3: Normalise

```r
combined <- NormalizeData(
    combined
)
```

### Step 4: Identify variable features

```r
combined <- FindVariableFeatures(
    combined,
    nfeatures = 3000
)
```

### Step 5: Scale and run PCA

```r
combined <- ScaleData(
    combined
)

combined <- RunPCA(
    combined
)
```

### Step 6: Run RPCA integration

```r
combined <- IntegrateLayers(
    object = combined,
    method = RPCAIntegration,
    orig.reduction = "pca",
    new.reduction = "integrated.rpca",
    verbose = FALSE
)
```

### Step 7: Perform downstream analysis

```r
combined <- FindNeighbors(
    combined,
    reduction = "integrated.rpca",
    dims = 1:30
)

combined <- FindClusters(
    combined,
    resolution = 0.5
)

combined <- RunUMAP(
    combined,
    reduction = "integrated.rpca",
    dims = 1:30
)
```

Visualise:

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "batch"
)
```

### Important

This workflow is for Seurat v5 and assumes the appropriate RNA layers have been created.

Do not combine the older anchor-based workflow and the v5 layer-based workflow without a specific reason.

Check the official Seurat integration documentation for the exact requirements of the installed version.

---

## 13. Evaluating RPCA integration quality

A good integration should reduce unwanted technical differences without removing genuine biological variation.

### 13.1 Visualise by batch

```r
DimPlot(
    integrated_rpca,
    group.by = "batch"
)
```

Look for shared populations represented across datasets.

### 13.2 Visualise by condition

```r
DimPlot(
    integrated_rpca,
    group.by = "condition"
)
```

Check whether condition-associated biological patterns remain visible.

### 13.3 Visualise by cell type

```r
DimPlot(
    integrated_rpca,
    group.by = "cell_type",
    label = TRUE
)
```

### 13.4 Examine marker expression

```r
DefaultAssay(integrated_rpca) <- "RNA"

FeaturePlot(
    integrated_rpca,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1"
    )
)
```

### 13.5 Compare with unintegrated data

Review:

- PCA plots before integration.
- UMAP plots before integration.
- UMAP plots after integration.
- Marker expression.
- Sample distribution.
- Condition-associated variation.

### Important

Perfect batch mixing is not the objective.

A successful integration preserves meaningful biological differences.

---

## 14. RPCA integration metrics

Visual assessment is useful, but quantitative metrics can provide additional information.

Common integration evaluation approaches include:

### 14.1 Batch mixing metrics

These assess whether cells from different batches are represented together in shared populations.

Examples:

- Local inverse Simpson's index (LISI).
- k-nearest-neighbour batch mixing.
- Graph connectivity.

### 14.2 Biological conservation metrics

These assess whether biological structure remains meaningful.

Examples:

- Cell-type silhouette scores.
- Cell-type neighbourhood conservation.
- Marker-gene conservation.

### 14.3 Combined evaluation

Integration evaluation should consider both:

1. Batch removal.
2. Biological conservation.

A method that removes batch differences but destroys cell-type distinctions is not necessarily successful.

### Important

No single metric is sufficient for every dataset.

The choice of metric should reflect the biological question and the integration task.

---

## 15. When is RPCA a good choice?

RPCA can be useful when:

- Datasets share many cell populations.
- The tissue and experimental system are similar.
- Datasets have broadly comparable biological structures.
- A relatively conservative integration approach is desirable.
- Computational efficiency is important.

### Situations requiring caution

RPCA may be less effective when:

- Datasets are extremely dissimilar.
- Shared cell populations are limited.
- Technical differences are very large.
- Different technologies generate substantially different expression profiles.
- Important populations exist only in one dataset.

### Example

Suppose two datasets contain cells from the same tissue.

Both contain:

- Epithelial cells.
- Fibroblasts.
- Endothelial cells.
- Immune cells.

RPCA may be a reasonable method to evaluate because several shared populations are available for alignment.

However, the result must still be assessed.

---

## 16. Common RPCA problems and troubleshooting

### Problem 1: Very few anchors are identified

Possible causes:

- Incompatible gene identifiers.
- Insufficient shared cell populations.
- Incorrect feature selection.
- Poor PCA representation.
- Inappropriate dimensions.

Solution:

Check gene overlap, variable features, PCA quality and biological compatibility.

### Problem 2: Integration does not improve batch mixing

Possible causes:

- Strong technical differences.
- Limited shared populations.
- Poor anchor quality.
- Incorrect batch metadata.

Solution:

Review the experimental design and consider comparing RPCA with other integration approaches.

### Problem 3: Biological cell types become mixed

Possible cause:

- Overcorrection or inappropriate anchors.

Solution:

Compare marker expression and unintegrated results. Review whether the selected integration features and anchors are appropriate.

### Problem 4: Integration is computationally expensive

Possible causes:

- Large numbers of cells.
- Too many dimensions.
- Large feature sets.

Solution:

Use a suitable number of features and dimensions and consider alternative scalable approaches.

### Problem 5: PCA errors occur

Possible causes:

- Insufficient variable features.
- Incorrect scaling.
- Missing normalised data.
- Incompatible object structure.

Solution:

Inspect the RNA assay, available layers and selected features.

### Problem 6: Missing integrated assay

Possible causes:

- Integration was not completed.
- Incorrect assay selection.
- Different Seurat workflow.

Solution:

Inspect the returned object and available assays or reductions.

---

## 17. Practical exercise

Use two compatible single-cell RNA-seq datasets.

### Part A: Prepare datasets

1. Load both datasets.
2. Create Seurat objects.
3. Add sample metadata.
4. Add batch information.
5. Make cell identifiers unique.
6. Check shared genes.

### Part B: Normalise and select features

1. Apply LogNormalize.
2. Identify variable features.
3. Select integration features.

### Part C: Run PCA independently

1. Scale Dataset 1.
2. Run PCA on Dataset 1.
3. Scale Dataset 2.
4. Run PCA on Dataset 2.
5. Review PCA plots.

### Part D: Identify RPCA anchors

Run:

```r
anchors_rpca <- FindIntegrationAnchors(
    object.list = list(
        seurat_1,
        seurat_2
    ),
    anchor.features = integration_features,
    reduction = "rpca",
    dims = 1:30
)
```

### Part E: Integrate datasets

```r
integrated_rpca <- IntegrateData(
    anchorset = anchors_rpca,
    dims = 1:30
)
```

### Part F: Perform downstream analysis

- Scale integrated data.
- Run PCA.
- Build a neighbourhood graph.
- Perform clustering.
- Run UMAP.

### Part G: Evaluate results

Generate plots coloured by:

- Batch.
- Condition.
- Cluster.
- Cell type.

### Part H: Compare integration methods

If possible, repeat the analysis using CCA.

Compare:

- Computation time.
- Batch mixing.
- Cell-type conservation.
- Marker expression.
- Biological interpretability.

Do not assume that one method will always outperform the other.

---

## 18. Self-assessment questions

1. What is Reciprocal PCA?
2. Why is PCA performed independently for each dataset?
3. What does reciprocal projection mean?
4. How are anchors identified using RPCA?
5. How does RPCA differ from CCA?
6. Why can RPCA be computationally efficient?
7. What type of datasets are suitable for RPCA?
8. What does `reduction = "rpca"` specify?
9. What is the role of `IntegrateData()`?
10. What is the purpose of `IntegrateLayers()`?
11. What does `RPCAIntegration` do in Seurat v5?
12. How can integration quality be evaluated?
13. What is LISI?
14. Why is batch mixing not the only measure of success?
15. What is overcorrection?

---

## 19. Key points to remember

- RPCA is an integration approach available in Seurat.
- Each dataset is independently represented using PCA.
- Reciprocal projections help identify corresponding cell populations.
- Integration anchors are identified using the RPCA representation.
- `FindIntegrationAnchors()` can use `reduction = "rpca"`.
- `IntegrateData()` uses identified anchors to generate an integrated representation.
- Seurat v5 supports RPCA through `IntegrateLayers()` and `RPCAIntegration`.
- RPCA is often useful when datasets share broadly similar biological populations.
- RPCA may be less effective when datasets are highly dissimilar.
- Integration quality should be evaluated using both technical and biological measures.
- Overcorrection can remove meaningful biological signals.
- Preserve original RNA counts for appropriate downstream statistical analysis.

---

## 20. References and further reading

1. Seurat integration introduction:
   https://satijalab.org/seurat/articles/integration_introduction

2. Seurat v5 integration:
   https://satijalab.org/seurat/articles/seurat5_integration

3. Seurat reference:
   https://satijalab.org/seurat/reference/

4. Stuart T et al. (2019). Comprehensive Integration of Single-Cell Data. *Cell*.
   https://doi.org/10.1016/j.cell.2019.05.031

5. Hao Y et al. (2021). Integrated analysis of multimodal single-cell data. *Cell*.
   https://doi.org/10.1016/j.cell.2021.04.048

6. Korsunsky I et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods*.
   https://doi.org/10.1038/s41592-019-0619-0

7. Seurat GitHub repository:
   https://github.com/satijalab/seurat
