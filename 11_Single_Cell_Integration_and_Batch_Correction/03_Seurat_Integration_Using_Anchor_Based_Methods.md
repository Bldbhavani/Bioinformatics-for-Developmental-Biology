
# 3. Seurat Integration Using Anchor-Based Methods

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the principle of anchor-based integration.
- Explain what integration anchors represent.
- Understand the major steps in Seurat integration.
- Identify integration features.
- Find anchors between datasets.
- Generate an integrated Seurat object.
- Perform dimensionality reduction on integrated data.
- Visualise integrated datasets.
- Evaluate integration quality.
- Recognise common integration errors and limitations.

---

## 2. Introduction to Seurat integration

Seurat is an R package widely used for analysing single-cell RNA-seq data.

It provides methods for combining multiple datasets while accounting for unwanted technical differences.

One commonly used approach is anchor-based integration.

The method identifies pairs of cells across datasets that are considered to represent corresponding biological states.

These pairs are called integration anchors.

Anchors help establish relationships between datasets and guide the integration process.

### Example

Suppose two datasets contain epithelial cells and fibroblasts.

Dataset 1:

- Epithelial cells.
- Fibroblasts.

Dataset 2:

- Epithelial cells.
- Fibroblasts.

However, technical differences cause corresponding cell populations to appear separated.

Seurat attempts to identify corresponding cells across the datasets.

These correspondences are used to align the datasets.

### Conceptual workflow

```text
Dataset 1                     Dataset 2
    |                             |
    v                             v
Normalisation                Normalisation
    |                             |
    v                             v
Variable features            Variable features
    |                             |
    +-------------+---------------+
                  |
                  v
        Select integration features
                  |
                  v
          Find integration anchors
                  |
                  v
           Integrate datasets
                  |
                  v
       Integrated representation
                  |
                  v
        PCA and UMAP analysis
                  |
                  v
         Clustering and annotation
```

---

## 3. What are integration anchors?

An integration anchor is a pair of cells from different datasets that are identified as corresponding to a similar biological state.

These anchors provide information about how datasets relate to each other.

### Why are anchors important?

Different datasets may contain similar cell populations but display technical differences.

Anchors help identify corresponding populations so that the datasets can be aligned.

### Example

```text
Dataset 1                   Dataset 2

Cell A1                     Cell B1
Cell A2                     Cell B2
Cell A3                     Cell B3

     \                         /
      \                       /
       \                     /
        Corresponding cells
               |
               v
       Integration anchors
```

This is a simplified conceptual representation.

An anchor is not simply any pair of cells with similar expression.

Seurat uses a defined computational procedure involving dimensional reduction and neighbour relationships to identify and score anchors.

### Important

Anchor identification depends on the selected features, dimensions, normalisation method and other parameters.

Poorly chosen settings can produce unreliable correspondences.

---

## 4. Major steps in Seurat anchor-based integration

The standard anchor-based workflow involves several stages.

### Step 1: Prepare individual datasets

Each dataset should have:

- Appropriate quality control.
- Compatible gene identifiers.
- Consistent metadata.
- Unique cell identifiers.
- An appropriate expression assay.

### Step 2: Normalise datasets

Normalisation reduces differences related to sequencing depth and other technical factors.

### Step 3: Identify integration features

Seurat identifies genes that are informative across the datasets.

### Step 4: Find integration anchors

Seurat identifies corresponding cell pairs across datasets.

### Step 5: Integrate datasets

Anchor information is used to construct an integrated expression representation.

### Step 6: Perform downstream analysis

The integrated representation can be used for:

- PCA.
- Neighbourhood graph construction.
- Clustering.
- UMAP visualisation.
- Cell-type annotation.

---

## 5. Loading Seurat and preparing datasets

### 5.1 Load the required package

```r
library(Seurat)
library(ggplot2)
```

Check the installed version:

```r
packageVersion("Seurat")
```

Seurat v5 uses updated assay and layer structures.

Some older tutorials use Seurat v3 or v4 syntax.

Always check the documentation corresponding to your installed version.

### 5.2 Load datasets

If the datasets are stored as 10x Genomics output:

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

### 5.3 Add metadata

```r
seurat_1$sample_id <- "Sample_1"
seurat_1$condition <- "Control"
seurat_1$batch <- "Batch_1"

seurat_2$sample_id <- "Sample_2"
seurat_2$condition <- "Treatment"
seurat_2$batch <- "Batch_2"
```

### 5.4 Make cell identifiers unique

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

### 5.5 Inspect the objects

```r
seurat_1
seurat_2
```

Check dimensions:

```r
dim(seurat_1)
dim(seurat_2)
```

The objects should have compatible gene identifiers and an appropriate expression representation.

---

## 6. Normalising datasets using LogNormalize

One common Seurat integration workflow uses log-normalised expression.

The `NormalizeData()` function normalises each cell according to its total expression and applies a logarithmic transformation.

### Apply normalisation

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

### What does LogNormalize do?

For each cell:

1. Calculate the total counts.
2. Divide each gene count by the total cell counts.
3. Multiply by a scale factor.
4. Apply a logarithmic transformation.

A simplified formula is:

\[
\text{Normalized expression}
=
\log\left(
1+
\frac{\text{Gene count}}{\text{Total cell counts}}
\times 10,000
\right)
\]

### Why is normalisation needed?

Cells may contain different total numbers of detected transcripts.

Normalisation helps make expression measurements more comparable across cells.

### Important

Normalisation does not eliminate every technical difference between datasets.

Integration is used to address additional dataset-associated variation.

---

## 7. Identifying variable features

Variable features are genes that show substantial variation across cells.

They are useful because they capture informative expression differences.

### Run variable feature selection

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

### Inspect variable features

```r
head(
    VariableFeatures(seurat_1)
)
```

```r
head(
    VariableFeatures(seurat_2)
)
```

### Visualise variable features

```r
VariableFeaturePlot(
    seurat_1
)
```

### Why are variable features important?

They help focus integration on genes that contain useful information for distinguishing cell populations.

Using highly variable genes can reduce the influence of genes with little informative variation.

---

## 8. Selecting integration features

Different datasets may contain different sets of variable genes.

Seurat identifies a shared set of integration features across the datasets.

These features are used during anchor identification.

### Select integration features

```r
integration_features <- SelectIntegrationFeatures(
    object.list = list(
        seurat_1,
        seurat_2
    ),
    nfeatures = 3000
)
```

### Inspect the selected features

```r
length(integration_features)
```

```r
head(integration_features)
```

### Why is this step necessary?

A common feature set allows Seurat to compare datasets using genes that are informative across the datasets.

### Important

The selected features should be biologically and technically appropriate.

If gene identifiers are inconsistent, the integration feature selection process may not work as expected.

---

## 9. Preparing datasets for anchor identification

For the LogNormalize workflow, Seurat commonly uses `FindIntegrationAnchors()` with the selected integration features.

Before identifying anchors, the objects should be prepared consistently.

### Check the selected features

```r
length(integration_features)
```

### Confirm the assay

```r
DefaultAssay(seurat_1)
DefaultAssay(seurat_2)
```

For a standard RNA-based workflow, the RNA assay is commonly used.

### Confirm normalisation

```r
Layers(seurat_1[["RNA"]])
Layers(seurat_2[["RNA"]])
```

In Seurat v5, the normalised `data` layer should be available for the LogNormalize workflow.

---

## 10. Finding integration anchors

This is one of the central steps in Seurat anchor-based integration.

The `FindIntegrationAnchors()` function identifies corresponding cell pairs across datasets.

### Run anchor identification

```r
anchors <- FindIntegrationAnchors(
    object.list = list(
        seurat_1,
        seurat_2
    ),
    anchor.features = integration_features,
    dims = 1:30
)
```

### Understanding the parameters

| Parameter | Purpose |
|---|---|
| `object.list` | List of datasets |
| `anchor.features` | Features used to identify anchors |
| `dims` | Principal-component dimensions used |
| `reduction` | Dimensional reduction method |
| `k.anchor` | Number of neighbours considered during anchor finding |

The example uses 30 dimensions, but the appropriate number depends on the dataset.

### Inspect the anchors

```r
anchors
```

The returned object contains information about the identified anchors.

### What happens internally?

At a high level, Seurat:

1. Identifies neighbouring cells across datasets.
2. Finds candidate cell correspondences.
3. Uses reciprocal neighbour relationships.
4. Scores candidate anchors.
5. Retains suitable anchor pairs.

### Important

Anchor identification is not a guarantee that all matched cells are biologically identical.

It provides computationally identified correspondences that must be evaluated in the context of the experiment.

---

## 11. Integrating the datasets

After identifying anchors, the datasets can be integrated.

### Run integration

```r
integrated_object <- IntegrateData(
    anchorset = anchors,
    dims = 1:30
)
```

The resulting object contains an integrated expression representation.

### Inspect the integrated object

```r
integrated_object
```

Check available assays:

```r
Assays(integrated_object)
```

Set the integrated assay as the default assay:

```r
DefaultAssay(integrated_object) <- "integrated"
```

### Important

The integrated assay is intended for downstream analysis of aligned data.

Do not treat its values as raw gene counts.

Keep the original RNA assay and raw counts available for appropriate expression-level analyses.

---

## 12. Performing scaling and PCA

After integration, perform dimensionality reduction.

### Scale integrated data

```r
integrated_object <- ScaleData(
    integrated_object,
    verbose = FALSE
)
```

### Run PCA

```r
integrated_object <- RunPCA(
    integrated_object,
    npcs = 30,
    verbose = FALSE
)
```

### Visualise PCA

```r
DimPlot(
    integrated_object,
    reduction = "pca",
    group.by = "batch"
)
```

### Examine principal components

```r
ElbowPlot(
    integrated_object,
    ndims = 30
)
```

### Interpretation

PCA reduces the dimensionality of the integrated expression representation.

The principal components capture major patterns of variation in the selected feature space.

The appropriate number of dimensions should be assessed rather than automatically assuming that all 30 are informative.

---

## 13. Building the neighbourhood graph and clustering

After PCA, construct a cell-neighbourhood graph.

### Find neighbours

```r
integrated_object <- FindNeighbors(
    integrated_object,
    dims = 1:20
)
```

### Find clusters

```r
integrated_object <- FindClusters(
    integrated_object,
    resolution = 0.5
)
```

### Run UMAP

```r
integrated_object <- RunUMAP(
    integrated_object,
    dims = 1:20
)
```

### Visualise clusters

```r
DimPlot(
    integrated_object,
    reduction = "umap",
    label = TRUE
)
```

### Visualise by batch

```r
DimPlot(
    integrated_object,
    reduction = "umap",
    group.by = "batch"
)
```

### Visualise by condition

```r
DimPlot(
    integrated_object,
    reduction = "umap",
    group.by = "condition"
)
```

### Interpretation

The integrated representation can help corresponding populations align across datasets.

However, complete mixing is not always expected.

A cell population may be genuinely specific to one sample or condition.

---

## 14. Seurat v5 alternative: IntegrateLayers

Seurat v5 introduced a layer-based integration workflow.

Rather than using the older `FindIntegrationAnchors()` and `IntegrateData()` sequence, users can integrate layers within a Seurat object.

One commonly used approach is the reciprocal PCA (RPCA) integration method.

### 14.1 Create a combined Seurat object

First, create individual objects and make cell names unique.

Then combine them:

```r
combined <- merge(
    seurat_1,
    y = seurat_2,
    add.cell.ids = c(
        "Dataset_1",
        "Dataset_2"
    )
)
```

If the objects have already been renamed, ensure that additional prefixes are not unintentionally added.

### 14.2 Split the RNA assay by batch

```r
combined[["RNA"]] <- split(
    combined[["RNA"]],
    f = combined$batch
)
```

### 14.3 Normalise the split layers

```r
combined <- NormalizeData(
    combined
)
```

### 14.4 Identify variable features

```r
combined <- FindVariableFeatures(
    combined
)
```

### 14.5 Scale and run PCA

```r
combined <- ScaleData(
    combined
)

combined <- RunPCA(
    combined
)
```

### 14.6 Integrate layers

```r
combined <- IntegrateLayers(
    object = combined,
    method = RPCAIntegration,
    orig.reduction = "pca",
    new.reduction = "integrated.rpca",
    verbose = FALSE
)
```

### 14.7 Run downstream analysis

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

The layer-based workflow is an alternative to the older anchor-based workflow.

Do not run both approaches on the same object without a clear reason.

The exact requirements and available integration methods depend on the installed Seurat version.

Check the official documentation before adapting the workflow to a different version.

---

## 15. Evaluating integration quality

Integration should be evaluated using both technical and biological evidence.

### 15.1 Batch mixing

```r
DimPlot(
    integrated_object,
    group.by = "batch"
)
```

Look for corresponding cell populations represented across datasets.

### 15.2 Cell-type preservation

```r
DimPlot(
    integrated_object,
    group.by = "cell_type",
    label = TRUE
)
```

Known cell populations should remain biologically interpretable.

### 15.3 Marker expression

```r
DefaultAssay(integrated_object) <- "RNA"

FeaturePlot(
    integrated_object,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1"
    )
)
```

### 15.4 Compare before and after integration

Review:

- Batch-associated separation.
- Cell-type-specific clusters.
- Known marker expression.
- Condition-associated differences.
- Rare cell populations.

### Important

A visually mixed UMAP does not prove that integration was successful.

An integration method can remove meaningful biological variation.

---

## 16. Common problems and troubleshooting

### Problem 1: No integration anchors are identified

Possible causes:

- Poor feature overlap.
- Incorrect gene identifiers.
- Incompatible datasets.
- Too few shared biological populations.
- Inappropriate dimensionality settings.

Solution:

Review feature names, dataset compatibility and the selected integration dimensions.

### Problem 2: Integration takes a long time

Possible causes:

- Large numbers of cells.
- Too many integration features.
- Large numbers of datasets.
- High computational requirements.

Solution:

Use an appropriate number of features and dimensions, and consider scalable integration methods when necessary.

### Problem 3: Cells do not mix across batches

Possible causes:

- Strong technical differences.
- Genuine biological differences.
- Poor anchor identification.
- Incompatible cell populations.

Solution:

Review the experimental design and marker expression before changing parameters.

### Problem 4: Biological populations disappear after integration

Possible cause:

- Overcorrection.

Solution:

Compare the unintegrated and integrated representations and assess whether meaningful biology has been removed.

### Problem 5: Missing RNA assay information

Possible causes:

- Incorrect default assay.
- Different object structure.
- Seurat version differences.

Solution:

Inspect available assays and layers before running downstream functions.

### Problem 6: Duplicate cell names

Possible cause:

- Identical barcodes across datasets.

Solution:

Use dataset-specific cell identifiers before combining objects.

---

## 17. Practical exercise

Prepare two compatible single-cell RNA-seq datasets.

### Part A: Load datasets

- Import both datasets.
- Create Seurat objects.
- Inspect their dimensions.
- Check gene identifiers.

### Part B: Prepare objects

- Add sample metadata.
- Add condition information.
- Add batch information.
- Make cell names unique.

### Part C: Normalise and select features

- Apply LogNormalize.
- Identify variable features.
- Select integration features.

### Part D: Identify anchors

Use:

```r
FindIntegrationAnchors()
```

Inspect the returned anchor object.

### Part E: Integrate datasets

Use:

```r
IntegrateData()
```

Inspect the integrated assay.

### Part F: Perform downstream analysis

- Scale integrated data.
- Run PCA.
- Build a neighbourhood graph.
- Perform clustering.
- Generate UMAP.

### Part G: Evaluate the results

Generate UMAP plots coloured by:

- Batch.
- Condition.
- Cluster.
- Cell type, if known.

### Part H: Compare with Seurat v5

If using Seurat v5, repeat the workflow using `IntegrateLayers()` and RPCA.

Compare the resulting representations without assuming that one approach must always be superior.

---

## 18. Self-assessment questions

1. What is an integration anchor?
2. Why does Seurat identify anchors across datasets?
3. What is the purpose of `SelectIntegrationFeatures()`?
4. What does `FindIntegrationAnchors()` do?
5. What does `IntegrateData()` produce?
6. Why is normalisation required?
7. Why are variable features used?
8. What is the role of PCA after integration?
9. Why is the integrated assay not equivalent to raw counts?
10. What is the difference between the older anchor-based workflow and Seurat v5 layer-based integration?
11. What is RPCA integration?
12. How can integration quality be evaluated?
13. Why is UMAP mixing alone insufficient?
14. What is overcorrection?
15. Why should the original RNA assay be retained?

---

## 19. Key points to remember

- Seurat supports anchor-based integration of multiple single-cell datasets.
- Anchors represent computationally identified correspondences between cells.
- Integration features help identify shared biological structure.
- `FindIntegrationAnchors()` identifies candidate anchors.
- `IntegrateData()` uses anchor information to generate an integrated representation.
- PCA, neighbourhood graph construction and clustering can be performed after integration.
- Seurat v5 also supports layer-based integration using `IntegrateLayers()`.
- RPCA is one available integration approach.
- The integrated representation should not replace raw counts for count-based differential-expression analysis.
- Integration quality requires both technical and biological evaluation.
- Overcorrection can remove genuine biological differences.
- The appropriate workflow depends on the Seurat version and experimental design.

---

## 20. References and further reading

1. Seurat integration introduction:
   https://satijalab.org/seurat/articles/integration_introduction

2. Seurat reference:
   https://satijalab.org/seurat/reference/

3. Seurat v5 integration:
   https://satijalab.org/seurat/articles/seurat5_integration

4. Stuart T et al. (2019). Comprehensive Integration of Single-Cell Data. *Cell*.
   https://doi.org/10.1016/j.cell.2019.05.031

5. Hao Y et al. (2021). Integrated analysis of multimodal single-cell data. *Cell*.
   https://doi.org/10.1016/j.cell.2021.04.048

6. Seurat GitHub repository:
   https://github.com/satijalab/seurat
