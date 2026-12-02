
# 10. Complete Single-Cell Integration Workflow, Method Selection and Reproducibility

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Plan a complete multi-sample single-cell integration analysis.
- Organise datasets and sample metadata.
- Select an appropriate integration method.
- Understand the differences between Seurat anchor-based integration, RPCA and Harmony.
- Perform integration using a structured workflow.
- Evaluate technical correction and biological conservation.
- Preserve original expression data.
- Save intermediate and final analysis objects.
- Record package versions and analysis parameters.
- Prepare an integration report that can be reproduced.

---

## 2. Introduction

Single-cell integration is an important step when analysing data from multiple samples, experiments or batches.

A complete integration workflow includes more than applying an integration algorithm.

It involves:

1. Understanding the experimental design.
2. Organising input datasets.
3. Checking sample metadata.
4. Performing quality control.
5. Normalising and processing datasets.
6. Selecting an integration method.
7. Integrating datasets.
8. Evaluating integration quality.
9. Performing downstream analysis.
10. Saving results and documenting the workflow.

The objective is to create a useful shared representation of biologically comparable cells while reducing unwanted technical variation.

Integration should not replace careful experimental design or biological interpretation.

---

## 3. Overview of the complete workflow

A general integration workflow can be represented as:

```text
Multiple Single-Cell Datasets
             |
             v
      Sample Information
             |
             v
       Metadata Validation
             |
             v
       Quality Control
             |
             v
    Cell and Gene Filtering
             |
             v
     Dataset Normalisation
             |
             v
    Highly Variable Features
             |
             v
       PCA / Dimensionality
             |
             v
      Integration Method
             |
      +------+------+
      |             |
      v             v
 Seurat RPCA      Harmony
      |             |
      +------+------+
             |
             v
    Integrated Representation
             |
             v
       UMAP and Clustering
             |
             v
     Integration Evaluation
             |
             v
    Cell-Type Annotation
             |
             v
       Downstream Analysis
             |
             v
     Reporting and Storage
```

The exact workflow depends on the integration method and Seurat version.

---

## 4. Understanding the input data

Single-cell integration commonly begins with expression matrices generated from different samples.

### 4.1 Typical input formats

Common formats include:

- 10x Genomics feature-barcode matrices.
- Matrix Market files.
- CSV expression matrices.
- HDF5 files.
- Seurat objects.
- AnnData objects.

### 4.2 Required information

Before integration, collect:

- Gene identifiers.
- Cell barcodes.
- Expression counts.
- Sample identifiers.
- Biological conditions.
- Batch identifiers.
- Biological replicate information.

### 4.3 Sample metadata example

| Sample ID | Condition | Batch | Replicate |
|---|---|---|---|
| Control_1 | Control | Batch_1 | Replicate_1 |
| Control_2 | Control | Batch_2 | Replicate_2 |
| Treatment_1 | Treatment | Batch_1 | Replicate_1 |
| Treatment_2 | Treatment | Batch_2 | Replicate_2 |

Each sample should have a unique identifier.

Do not use the condition alone as the sample identifier.

---

## 5. Preparing the R environment

Load the required packages.

```r
library(Seurat)
library(ggplot2)
library(patchwork)
```

Check the installed Seurat version.

```r
packageVersion("Seurat")
```

If using Harmony:

```r
library(harmony)

packageVersion("harmony")
```

### Record the session information

```r
sessionInfo()
```

This records:

- R version.
- Operating system information.
- Loaded packages.
- Package versions.

Package versions matter because Seurat integration functions and object structures can change between releases.

---

## 6. Creating Seurat objects from individual samples

Suppose there are four samples.

Each sample has a separate count matrix.

```r
sample_1 <- CreateSeuratObject(
    counts = counts_1,
    project = "Control_1"
)

sample_2 <- CreateSeuratObject(
    counts = counts_2,
    project = "Control_2"
)

sample_3 <- CreateSeuratObject(
    counts = counts_3,
    project = "Treatment_1"
)

sample_4 <- CreateSeuratObject(
    counts = counts_4,
    project = "Treatment_2"
)
```

### Add metadata

```r
sample_1$sample_id <- "Control_1"
sample_1$condition <- "Control"
sample_1$batch <- "Batch_1"
sample_1$replicate <- "Replicate_1"

sample_2$sample_id <- "Control_2"
sample_2$condition <- "Control"
sample_2$batch <- "Batch_2"
sample_2$replicate <- "Replicate_2"

sample_3$sample_id <- "Treatment_1"
sample_3$condition <- "Treatment"
sample_3$batch <- "Batch_1"
sample_3$replicate <- "Replicate_1"

sample_4$sample_id <- "Treatment_2"
sample_4$condition <- "Treatment"
sample_4$batch <- "Batch_2"
sample_4$replicate <- "Replicate_2"
```

### Why create separate objects?

Separate objects make it easier to:

- Inspect individual samples.
- Perform sample-specific quality control.
- Compare sample-level cell recovery.
- Identify sample-specific problems.
- Prepare datasets for integration.

The metadata values above are illustrative. Replace them with the actual experimental information.

---

## 7. Quality control before integration

Quality control should be completed before combining datasets.

Common metrics include:

- Number of detected genes.
- Total UMI counts.
- Mitochondrial RNA percentage.
- Doublet scores.
- Ambient RNA contamination.

Example:

```r
sample_1[["percent.mt"]] <- PercentageFeatureSet(
    sample_1,
    pattern = "^MT-"
)
```

Visualise quality metrics:

```r
VlnPlot(
    sample_1,
    features = c(
        "nFeature_RNA",
        "nCount_RNA",
        "percent.mt"
    ),
    ncol = 3
)
```

Repeat the appropriate quality-control assessment for every sample.

### Important

Filtering thresholds should be justified using the dataset.

Do not automatically apply identical thresholds to every sample if their technical characteristics differ.

---

## 8. Preparing datasets for integration

Create a list of sample objects.

```r
sample_list <- list(
    Control_1 = sample_1,
    Control_2 = sample_2,
    Treatment_1 = sample_3,
    Treatment_2 = sample_4
)
```

Check the number of cells in each sample.

```r
sapply(
    sample_list,
    ncol
)
```

Check the number of genes.

```r
sapply(
    sample_list,
    nrow
)
```

### Ensure unique cell names

Cell barcodes may be repeated across different samples.

Add sample identifiers to cell names:

```r
sample_list <- lapply(
    names(sample_list),
    function(sample_name) {
        RenameCells(
            sample_list[[sample_name]],
            add.cell.id = sample_name
        )
    }
)

names(sample_list) <- c(
    "Control_1",
    "Control_2",
    "Treatment_1",
    "Treatment_2"
)
```

This helps prevent barcode collisions when combining datasets.

---

## 9. Integration workflow A: Seurat RPCA

Reciprocal PCA is an anchor-based integration strategy.

It uses principal component analysis to identify relationships between datasets and identify integration anchors.

### Step 1: Normalise each dataset

```r
sample_list <- lapply(
    sample_list,
    function(x) {
        NormalizeData(x)
    }
)
```

### Step 2: Identify variable features

```r
sample_list <- lapply(
    sample_list,
    function(x) {
        FindVariableFeatures(
            x,
            selection.method = "vst",
            nfeatures = 3000
        )
    }
)
```

### Step 3: Select integration features

```r
features <- SelectIntegrationFeatures(
    object.list = sample_list,
    nfeatures = 3000
)
```

### Step 4: Scale and run PCA

```r
sample_list <- lapply(
    sample_list,
    function(x) {
        x <- ScaleData(
            x,
            features = features
        )

        x <- RunPCA(
            x,
            features = features
        )

        return(x)
    }
)
```

### Step 5: Find integration anchors

```r
anchors <- FindIntegrationAnchors(
    object.list = sample_list,
    anchor.features = features,
    reduction = "rpca"
)
```

### Step 6: Integrate datasets

```r
combined_rpca <- IntegrateData(
    anchorset = anchors
)
```

### Step 7: Run downstream dimensionality reduction

```r
DefaultAssay(combined_rpca) <- "integrated"

combined_rpca <- ScaleData(
    combined_rpca
)

combined_rpca <- RunPCA(
    combined_rpca,
    npcs = 30
)

combined_rpca <- RunUMAP(
    combined_rpca,
    dims = 1:30
)

combined_rpca <- FindNeighbors(
    combined_rpca,
    dims = 1:30
)

combined_rpca <- FindClusters(
    combined_rpca,
    resolution = 0.5
)
```

### Step 8: Visualise the results

```r
DimPlot(
    combined_rpca,
    group.by = "sample_id"
)
```

```r
DimPlot(
    combined_rpca,
    group.by = "condition"
)
```

```r
DimPlot(
    combined_rpca,
    label = TRUE
)
```

### Important

This example uses the legacy anchor-based Seurat workflow.

It should not be mixed with the Seurat v5 layer-based workflow without adapting the object preparation and integration steps.

---

## 10. Integration workflow B: Harmony

Harmony is a batch-correction method that operates on a dimensional reduction.

It can be used to adjust a PCA representation for specified technical covariates.

### Step 1: Merge the sample objects

```r
combined_harmony <- merge(
    x = sample_list[[1]],
    y = sample_list[-1],
    add.cell.ids = names(sample_list)
)
```

If unique cell identifiers have already been added using `RenameCells()`, avoid adding redundant prefixes.

### Step 2: Normalise the merged object

```r
combined_harmony <- NormalizeData(
    combined_harmony
)
```

### Step 3: Identify variable features

```r
combined_harmony <- FindVariableFeatures(
    combined_harmony,
    selection.method = "vst",
    nfeatures = 3000
)
```

### Step 4: Scale the data

```r
combined_harmony <- ScaleData(
    combined_harmony
)
```

### Step 5: Run PCA

```r
combined_harmony <- RunPCA(
    combined_harmony,
    npcs = 30
)
```

### Step 6: Run Harmony

```r
combined_harmony <- RunHarmony(
    object = combined_harmony,
    group.by.vars = "batch",
    reduction = "pca",
    dims.use = 1:30
)
```

### Step 7: Run UMAP using Harmony dimensions

```r
combined_harmony <- RunUMAP(
    combined_harmony,
    reduction = "harmony",
    dims = 1:30
)
```

### Step 8: Build a neighbour graph

```r
combined_harmony <- FindNeighbors(
    combined_harmony,
    reduction = "harmony",
    dims = 1:30
)
```

### Step 9: Cluster cells

```r
combined_harmony <- FindClusters(
    combined_harmony,
    resolution = 0.5
)
```

### Step 10: Visualise

```r
DimPlot(
    combined_harmony,
    reduction = "umap",
    group.by = "batch"
)
```

```r
DimPlot(
    combined_harmony,
    reduction = "umap",
    group.by = "condition"
)
```

### Important

The `batch` variable should represent a technical grouping that is appropriate to correct.

Do not automatically use `condition` as the Harmony correction variable when condition-associated biology is the research question.

---

## 11. Seurat v5 layer-based integration

Seurat v5 supports integration workflows based on assay layers.

This approach differs from the legacy `FindIntegrationAnchors()` and `IntegrateData()` workflow.

### Step 1: Merge samples

```r
combined_v5 <- merge(
    x = sample_list[[1]],
    y = sample_list[-1],
    add.cell.ids = names(sample_list)
)
```

### Step 2: Inspect the RNA assay layers

```r
Layers(
    combined_v5[["RNA"]]
)
```

### Step 3: Split the RNA assay by batch

```r
combined_v5[["RNA"]] <- split(
    combined_v5[["RNA"]],
    f = combined_v5$batch
)
```

### Step 4: Normalise and identify variable features

```r
combined_v5 <- NormalizeData(
    combined_v5
)

combined_v5 <- FindVariableFeatures(
    combined_v5
)
```

### Step 5: Scale and run PCA

```r
combined_v5 <- ScaleData(
    combined_v5
)

combined_v5 <- RunPCA(
    combined_v5
)
```

### Step 6: Integrate using RPCA

```r
combined_v5 <- IntegrateLayers(
    object = combined_v5,
    method = RPCAIntegration,
    orig.reduction = "pca",
    new.reduction = "integrated.rpca"
)
```

### Step 7: Run downstream analysis

```r
combined_v5 <- RunUMAP(
    combined_v5,
    reduction = "integrated.rpca",
    dims = 1:30
)

combined_v5 <- FindNeighbors(
    combined_v5,
    reduction = "integrated.rpca",
    dims = 1:30
)

combined_v5 <- FindClusters(
    combined_v5,
    resolution = 0.5
)
```

### Important

This is a typical Seurat v5 layer-based example.

The input object must have the appropriate layer structure, and the relevant Seurat version must support the selected integration method.

For workflows using different layer configurations, follow the current Seurat documentation.

---

## 12. Comparing integration methods

Different methods have different strengths and limitations.

| Feature | Anchor-based integration | RPCA | Harmony |
|---|---|---|---|
| General approach | Identifies integration anchors | Uses reciprocal PCA for anchor identification | Corrects a dimensional reduction |
| Main purpose | Align shared biological populations | Conservative anchor-based alignment | Reduce batch-associated variation |
| Typical input | Multiple Seurat objects | Multiple Seurat objects | PCA representation and metadata |
| Main output | Integrated expression assay | Integrated representation or assay, depending on workflow | Harmony reduction |
| Key consideration | Anchor quality | Shared biological structure | Correct covariate selection |

### How to choose?

Consider:

- Number of samples.
- Number of cells.
- Degree of biological similarity.
- Strength of batch effects.
- Whether populations are shared.
- Whether condition-associated differences must be preserved.
- Computational resources.
- Seurat version and object structure.

Do not assume that one method is best for every experiment.

---

## 13. Evaluating integration quality

Integration evaluation should consider both technical correction and biological conservation.

### 13.1 Batch mixing

Check whether comparable cell populations are represented across batches.

```r
DimPlot(
    combined_harmony,
    group.by = "batch"
)
```

### 13.2 Biological conservation

Check whether known cell populations remain distinct.

```r
DimPlot(
    combined_harmony,
    group.by = "cell_type",
    label = TRUE
)
```

### 13.3 Marker expression

```r
DefaultAssay(combined_harmony) <- "RNA"

FeaturePlot(
    combined_harmony,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1"
    )
)
```

### 13.4 Sample representation

```r
table(
    combined_harmony$sample_id,
    combined_harmony$seurat_clusters
)
```

### 13.5 Condition representation

```r
table(
    combined_harmony$condition,
    combined_harmony$seurat_clusters
)
```

### 13.6 Quantitative metrics

Additional evaluation may include:

- iLISI.
- cLISI.
- Graph connectivity.
- Silhouette scores.
- Cell-type conservation metrics.

Metrics should be interpreted together rather than individually.

---

## 14. Downstream analysis after integration

After integration and evaluation, the resulting representation can support further analysis.

Common downstream steps include:

### 14.1 Cell-type annotation

Identify clusters using marker genes and biological knowledge.

### 14.2 Differential expression

Compare expression between conditions within defined cell types.

Use an appropriate expression assay and sample-aware statistical design.

### 14.3 Pseudobulk analysis

Aggregate raw counts by sample and cell type to perform replicate-aware differential expression.

### 14.4 Cell-type abundance analysis

Investigate changes in cell population proportions across samples or conditions.

### 14.5 Pathway analysis

Interpret differentially expressed genes using pathway and functional enrichment methods.

### Important

Integration is not a substitute for statistical modelling.

Downstream analysis must account for the experimental design and biological replicates.

---

## 15. Saving integrated objects

Save the final Seurat object.

```r
saveRDS(
    combined_harmony,
    file = "integrated_harmony_object.rds"
)
```

Save the RPCA object separately.

```r
saveRDS(
    combined_rpca,
    file = "integrated_rpca_object.rds"
)
```

### Load a saved object

```r
combined_harmony <- readRDS(
    "integrated_harmony_object.rds"
)
```

### Why save separate objects?

This allows you to:

- Compare methods.
- Revisit earlier analysis steps.
- Avoid repeating computationally expensive workflows.
- Preserve analysis decisions.
- Maintain a reproducible record.

---

## 16. Recording integration parameters

Record the following information:

| Parameter | Example |
|---|---|
| Integration method | Harmony |
| Technical variable | batch |
| Initial reduction | PCA |
| Number of dimensions | 30 |
| Normalisation | LogNormalize |
| Variable features | 3,000 |
| Clustering resolution | 0.5 |
| Seurat version | Recorded from R |
| Harmony version | Recorded from R |

These values are examples, not universal recommendations.

The final values should be selected based on the actual dataset.

### Save session information

```r
writeLines(
    capture.output(sessionInfo()),
    "session_info.txt"
)
```

### Save analysis metadata

```r
integration_parameters <- list(
    method = "Harmony",
    batch_variable = "batch",
    initial_reduction = "pca",
    dimensions = 1:30,
    variable_features = 3000,
    clustering_resolution = 0.5
)

saveRDS(
    integration_parameters,
    "integration_parameters.rds"
)
```

---

## 17. Suggested project folder structure

A structured project directory makes analysis easier to maintain.

```text
Single_Cell_Integration_Project/
│
├── data/
│   ├── raw/
│   └── metadata/
│
├── scripts/
│   ├── 01_create_objects.R
│   ├── 02_quality_control.R
│   ├── 03_preprocessing.R
│   ├── 04_rpca_integration.R
│   ├── 05_harmony_integration.R
│   └── 06_evaluation.R
│
├── results/
│   ├── integrated_objects/
│   ├── figures/
│   ├── marker_genes/
│   └── tables/
│
├── reports/
│   └── integration_report.md
│
└── session_info.txt
```

### Folder descriptions

| Folder | Purpose |
|---|---|
| data/raw | Original input datasets |
| data/metadata | Sample information and experimental design |
| scripts | R analysis scripts |
| integrated_objects | Saved Seurat objects |
| figures | UMAP and evaluation plots |
| marker_genes | Marker-gene results |
| tables | Sample and cluster summaries |
| reports | Written analysis reports |

Keep original input data unchanged.

Store processed objects and results separately.

---

## 18. Common troubleshooting

### Problem 1: Integration functions are not found

Possible causes:

- Required package is not installed.
- Package is not loaded.
- Function names differ between versions.

Solution:

```r
library(Seurat)

packageVersion("Seurat")
```

For Harmony:

```r
library(harmony)

packageVersion("harmony")
```

### Problem 2: Duplicate cell names

Possible cause:

Different samples contain identical cell barcodes.

Solution:

Use unique sample prefixes with `RenameCells()` or the appropriate merge arguments.

### Problem 3: Missing batch metadata

Possible cause:

The batch column was not added to the Seurat object.

Solution:

```r
colnames(combined@meta.data)
```

Check that the required metadata column exists and contains valid values.

### Problem 4: Different datasets have incompatible features

Possible causes:

- Different gene identifiers.
- Different reference annotations.
- Inconsistent feature names.

Solution:

Check gene identifiers and ensure that the input features are compatible before integration.

### Problem 5: Integration is computationally demanding

Possible causes:

- Large numbers of cells.
- Large numbers of features.
- Memory limitations.
- Inefficient object handling.

Solution:

- Perform sample-level quality control first.
- Remove clearly low-quality cells.
- Use an appropriate feature set.
- Select a suitable integration strategy.
- Save intermediate results.

### Problem 6: Batch mixing improves but biological structure disappears

Possible cause:

Overcorrection.

Solution:

Compare with the unintegrated representation, inspect marker genes and reassess correction variables.

### Problem 7: Seurat v5 reports layer-related errors

Possible cause:

The assay layers do not have the expected structure.

Solution:

```r
Layers(combined_v5[["RNA"]])
```

Inspect the layer structure and follow the appropriate Seurat v5 integration workflow.

---

## 19. Practical exercise: Compare RPCA and Harmony

### Objective

Perform integration using two methods and evaluate their results.

### Step 1: Prepare the samples

Create separate Seurat objects and add:

- Sample ID.
- Batch.
- Condition.
- Biological replicate.

### Step 2: Perform quality control

Apply appropriate sample-specific quality-control procedures.

### Step 3: Run RPCA integration

Use the anchor-based RPCA workflow.

Save the resulting object:

```r
saveRDS(
    combined_rpca,
    "comparison_rpca.rds"
)
```

### Step 4: Run Harmony integration

Use the same biological input samples and the appropriate technical batch variable.

Save the resulting object:

```r
saveRDS(
    combined_harmony,
    "comparison_harmony.rds"
)
```

### Step 5: Compare visualisations

Examine:

- Batch distribution.
- Condition distribution.
- Cell-type distribution.
- Sample representation.

### Step 6: Compare biological conservation

Check whether known marker genes and expected cell populations remain identifiable.

### Step 7: Document the comparison

Create a table containing:

| Evaluation criterion | RPCA | Harmony |
|---|---|---|
| Batch mixing | Record observations | Record observations |
| Cell-type conservation | Record observations | Record observations |
| Condition-associated patterns | Record observations | Record observations |
| Rare populations | Record observations | Record observations |
| Computational requirements | Record observations | Record observations |

Do not decide that one method is superior based only on UMAP appearance.

### Step 8: Write a conclusion

Explain which method is more suitable for the dataset and why.

Include any limitations.

---

## 20. Integration reporting checklist

Before finalising an integration analysis, confirm that the following information is documented.

### Experimental design

- [ ] Sample identifiers.
- [ ] Biological conditions.
- [ ] Biological replicates.
- [ ] Technical batches.
- [ ] Potential confounding.

### Preprocessing

- [ ] Input data formats.
- [ ] Quality-control metrics.
- [ ] Filtering thresholds.
- [ ] Normalisation method.
- [ ] Variable feature selection.
- [ ] Dimensionality reduction.

### Integration

- [ ] Integration method.
- [ ] Software versions.
- [ ] Technical variables.
- [ ] Integration parameters.
- [ ] Number of dimensions.
- [ ] Any excluded datasets.

### Evaluation

- [ ] Batch mixing.
- [ ] Biological conservation.
- [ ] Marker expression.
- [ ] Sample representation.
- [ ] Rare population assessment.
- [ ] Integrated versus unintegrated comparison.
- [ ] Quantitative metrics, where appropriate.

### Reproducibility

- [ ] R scripts saved.
- [ ] Intermediate objects saved.
- [ ] Final integrated objects saved.
- [ ] Session information recorded.
- [ ] Figures and tables saved.
- [ ] Limitations documented.

---

## 21. Best practices

- Understand the experimental design before integration.
- Maintain accurate sample metadata.
- Perform quality control before integration.
- Use unique cell identifiers.
- Select a method appropriate for the biological question.
- Avoid correcting biological conditions without justification.
- Preserve original expression data.
- Compare integrated and unintegrated representations.
- Evaluate both batch mixing and biological conservation.
- Use biological replicates in downstream statistical analysis.
- Save intermediate and final objects.
- Record software versions and parameters.
- Report limitations and potential confounding.
- Do not select a method solely because its UMAP looks attractive.

---

## 22. Self-assessment questions

1. What are the main stages of a complete integration workflow?
2. What information should be included in sample metadata?
3. Why should cell identifiers be unique?
4. What are the main stages of RPCA integration?
5. How does Harmony use a PCA representation?
6. How does Seurat v5 layer-based integration differ from the legacy workflow?
7. Why should technical batch variables be selected carefully?
8. How can batch mixing be evaluated?
9. How can biological conservation be evaluated?
10. Why should integrated and unintegrated representations be compared?
11. Why should original expression data be preserved?
12. What is the purpose of saving session information?
13. Why is integration not a replacement for replicate-aware differential expression?
14. What information should be included in an integration report?

---

## 23. Key points to remember

- Integration is a complete analytical workflow, not just an algorithm.
- Experimental design and metadata validation are essential.
- Quality control should precede integration.
- RPCA and Harmony use different integration approaches.
- Seurat v5 supports layer-based integration workflows.
- Batch correction should preserve meaningful biological information.
- Integration quality requires technical and biological evaluation.
- Integrated representations are not automatically suitable for differential expression.
- Original expression data should be preserved.
- Biological replication remains essential for statistical analysis.
- Saving objects, scripts, parameters and package versions improves reproducibility.
- Integration decisions should be justified and reported transparently.

---

## 24. References and further reading

1. Korsunsky I et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods*.
   https://doi.org/10.1038/s41592-019-0619-0

2. Luecken MD et al. (2022). Benchmarking atlas-level data integration in single-cell genomics. *Nature Methods*.
   https://doi.org/10.1038/s41592-021-01336-8

3. Stuart T et al. (2019). Comprehensive Integration of Single-Cell Data. *Cell*.
   https://doi.org/10.1016/j.cell.2019.05.031

4. Hao Y et al. (2021). Integrated analysis of multimodal single-cell data. *Cell*.
   https://doi.org/10.1016/j.cell.2021.04.048

5. Seurat integration documentation:
   https://satijalab.org/seurat/articles/integration_introduction

6. Harmony documentation:
   https://github.com/immunogenomics/harmony

7. Seurat v5 essential commands:
   https://satijalab.org/seurat/articles/essential_commands.html
