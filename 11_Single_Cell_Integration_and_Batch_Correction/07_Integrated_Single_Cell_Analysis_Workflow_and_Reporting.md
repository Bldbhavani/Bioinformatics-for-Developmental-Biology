
# 7. Integrated Single-Cell Analysis Workflow and Reporting

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the complete workflow for integrating multiple single-cell RNA-seq datasets.
- Prepare multiple datasets for integration.
- Perform quality control and preprocessing.
- Select an appropriate integration method.
- Apply Seurat RPCA or Harmony.
- Perform dimensionality reduction and clustering.
- Annotate cell populations.
- Evaluate integration quality.
- Perform downstream biological analysis.
- Save and document an integrated Seurat object.
- Prepare a reproducible integration report.

---

## 2. Introduction to integrated single-cell analysis

Single-cell RNA sequencing can be used to study cellular diversity across samples, conditions and experimental groups.

However, datasets generated independently may contain unwanted technical differences.

For example, a study may include:

- Control samples.
- Treatment samples.
- Multiple biological replicates.
- Different sequencing batches.
- Samples collected on different days.

These differences can affect the observed gene-expression profiles.

An integrated single-cell workflow aims to combine compatible datasets while reducing unwanted technical variation.

### General workflow

```text
Multiple single-cell datasets
             |
             v
      Data preparation
             |
             v
       Quality control
             |
             v
     Cell-level filtering
             |
             v
       Data normalisation
             |
             v
   Variable feature selection
             |
             v
        Dimensionality
          reduction
             |
             v
       Batch correction
             |
             v
       Integration quality
          evaluation
             |
             v
       Neighbour graph
        and clustering
             |
             v
       Cell-type annotation
             |
             v
      Downstream analysis
             |
             v
      Reporting and saving
```

### Important

Integration is one part of a larger single-cell analysis workflow.

Good integration cannot compensate for poor experimental design, low-quality data or incorrect metadata.

---

## 3. Input data and metadata

Before beginning the workflow, identify the input files and sample information.

### 3.1 Common input files

For 10x Genomics single-cell RNA-seq data, the input usually includes:

| File | Description |
|---|---|
| `matrix.mtx.gz` | Sparse gene-expression count matrix |
| `features.tsv.gz` | Gene or feature information |
| `barcodes.tsv.gz` | Cell barcode information |

These files are generally loaded using `Read10X()`.

Example:

```r
counts <- Read10X(
    data.dir = "Sample_1/"
)
```

### 3.2 Metadata requirements

Each cell should have appropriate sample-level information.

Useful metadata fields include:

| Metadata | Purpose |
|---|---|
| `sample_id` | Identifies the biological sample |
| `batch` | Identifies the technical batch |
| `condition` | Identifies the experimental condition |
| `replicate` | Identifies the biological replicate |
| `tissue` | Identifies the tissue source |
| `technology` | Identifies the sequencing platform or protocol |

### Example metadata structure

| Sample | Batch | Condition | Replicate |
|---|---|---|---|
| Sample_1 | Batch_1 | Control | Replicate_1 |
| Sample_2 | Batch_1 | Control | Replicate_2 |
| Sample_3 | Batch_2 | Treatment | Replicate_1 |
| Sample_4 | Batch_2 | Treatment | Replicate_2 |

### Important distinction

A sample, batch and biological replicate are not necessarily the same thing.

For example, two biological replicates may be processed in the same sequencing batch.

Keep these identifiers separate.

---

## 4. Preparing multiple datasets in Seurat

The following example uses four datasets.

### Step 1: Load packages

```r
library(Seurat)
library(ggplot2)
library(patchwork)
library(harmony)
```

Check package versions:

```r
packageVersion("Seurat")
packageVersion("harmony")
```

### Step 2: Load the count matrices

```r
data_1 <- Read10X(
    data.dir = "Sample_1/"
)

data_2 <- Read10X(
    data.dir = "Sample_2/"
)

data_3 <- Read10X(
    data.dir = "Sample_3/"
)

data_4 <- Read10X(
    data.dir = "Sample_4/"
)
```

### Step 3: Create Seurat objects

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

seurat_4 <- CreateSeuratObject(
    counts = data_4,
    project = "Sample_4"
)
```

### Step 4: Add metadata

```r
seurat_1$sample_id <- "Sample_1"
seurat_1$batch <- "Batch_1"
seurat_1$condition <- "Control"
seurat_1$replicate <- "Replicate_1"

seurat_2$sample_id <- "Sample_2"
seurat_2$batch <- "Batch_1"
seurat_2$condition <- "Control"
seurat_2$replicate <- "Replicate_2"

seurat_3$sample_id <- "Sample_3"
seurat_3$batch <- "Batch_2"
seurat_3$condition <- "Treatment"
seurat_3$replicate <- "Replicate_1"

seurat_4$sample_id <- "Sample_4"
seurat_4$batch <- "Batch_2"
seurat_4$condition <- "Treatment"
seurat_4$replicate <- "Replicate_2"
```

### Step 5: Rename cells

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

seurat_4 <- RenameCells(
    seurat_4,
    add.cell.id = "Sample_4"
)
```

### Step 6: Inspect the objects

```r
seurat_1
seurat_2
seurat_3
seurat_4
```

Check the metadata:

```r
head(seurat_1@meta.data)
```

Check the number of cells:

```r
sapply(
    list(
        seurat_1,
        seurat_2,
        seurat_3,
        seurat_4
    ),
    ncol
)
```

---

## 5. Quality control before integration

Quality control should be performed before combining datasets.

Poor-quality cells can affect normalisation, feature selection, PCA and integration.

### 5.1 Calculate mitochondrial percentage

```r
seurat_1[["percent.mt"]] <- PercentageFeatureSet(
    seurat_1,
    pattern = "^MT-"
)
```

Repeat for the other samples.

For human data, mitochondrial gene symbols commonly begin with `MT-`.

For mouse data, they commonly begin with `mt-`.

Check the feature naming convention before calculating mitochondrial percentages.

### 5.2 Visualise quality-control metrics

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

### 5.3 Filter low-quality cells

Example:

```r
seurat_1 <- subset(
    seurat_1,
    subset =
        nFeature_RNA > 200 &
        nFeature_RNA < 6000 &
        percent.mt < 15
)
```

These thresholds are illustrative.

Choose filtering criteria based on the tissue, protocol, sample quality and observed distributions.

Apply appropriate filtering to every sample.

### 5.4 Check doublets

Doublets are droplets containing more than one cell.

They can produce misleading expression profiles and artificial clusters.

Doublet detection should be considered before integration.

### 5.5 Check ambient RNA

Ambient RNA can introduce expression signals from lysed cells into other droplets.

If substantial contamination is present, consider an appropriate correction method before integration.

### Important

Do not apply identical numerical thresholds blindly to every sample.

Inspect each sample and justify the selected thresholds.

---

## 6. Merging the datasets

After quality control, combine the Seurat objects.

```r
combined <- merge(
    x = seurat_1,
    y = list(
        seurat_2,
        seurat_3,
        seurat_4
    )
)
```

Inspect the combined object:

```r
combined
```

Check the number of cells per sample:

```r
table(combined$sample_id)
```

Check the number of cells per batch:

```r
table(combined$batch)
```

Check the number of cells per condition:

```r
table(combined$condition)
```

### Why is metadata inspection important?

Incorrect sample or batch labels can lead to incorrect integration.

For example, if cells from two different batches are accidentally assigned the same batch identifier, Harmony or other integration methods may not correct the intended technical variation.

---

## 7. Preprocessing the combined dataset

The next steps prepare the expression data for dimensionality reduction.

### Step 1: Normalise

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

### Step 3: Scale data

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

Visualise by batch:

```r
DimPlot(
    combined,
    reduction = "pca",
    group.by = "batch"
)
```

Visualise by condition:

```r
DimPlot(
    combined,
    reduction = "pca",
    group.by = "condition"
)
```

These plots provide a view of the data before batch correction.

---

## 8. Selecting an integration method

The method should be selected according to the dataset and biological question.

Common choices include:

- CCA.
- RPCA.
- Harmony.

### General considerations

| Situation | Possible approach |
|---|---|
| Datasets have broadly similar cell populations | RPCA or Harmony |
| Datasets contain substantial differences | Evaluate CCA and alternative approaches |
| Large multi-sample dataset | Consider Harmony or RPCA |
| Anchor-based integrated expression representation required | CCA or RPCA |
| Corrected low-dimensional embedding required | Harmony |

### Important

These are general starting points.

Compare methods when the choice could materially affect the biological conclusions.

Do not assume that the most visually mixed UMAP represents the best integration.

---

## 9. Workflow A: Integration using RPCA

This workflow uses Seurat's anchor-based RPCA approach.

### Step 1: Create an object list

```r
object.list <- list(
    seurat_1,
    seurat_2,
    seurat_3,
    seurat_4
)
```

### Step 2: Normalise each object

```r
object.list <- lapply(
    object.list,
    NormalizeData
)
```

### Step 3: Identify variable features

```r
object.list <- lapply(
    object.list,
    FindVariableFeatures,
    selection.method = "vst",
    nfeatures = 3000
)
```

### Step 4: Select integration features

```r
integration_features <- SelectIntegrationFeatures(
    object.list = object.list,
    nfeatures = 3000
)
```

### Step 5: Scale each object and run PCA

```r
object.list <- lapply(
    object.list,
    function(x) {
        x <- ScaleData(
            x,
            features = integration_features
        )

        x <- RunPCA(
            x,
            features = integration_features,
            npcs = 50
        )

        return(x)
    }
)
```

### Step 6: Find RPCA anchors

```r
anchors_rpca <- FindIntegrationAnchors(
    object.list = object.list,
    anchor.features = integration_features,
    reduction = "rpca",
    dims = 1:30
)
```

### Step 7: Integrate datasets

```r
integrated_rpca <- IntegrateData(
    anchorset = anchors_rpca,
    dims = 1:30
)
```

### Step 8: Inspect the integrated object

```r
integrated_rpca
```

Check available assays:

```r
Assays(integrated_rpca)
```

### Step 9: Run downstream analysis

```r
DefaultAssay(integrated_rpca) <- "integrated"

integrated_rpca <- ScaleData(
    integrated_rpca
)

integrated_rpca <- RunPCA(
    integrated_rpca,
    npcs = 30
)

integrated_rpca <- FindNeighbors(
    integrated_rpca,
    dims = 1:20
)

integrated_rpca <- FindClusters(
    integrated_rpca,
    resolution = 0.5
)

integrated_rpca <- RunUMAP(
    integrated_rpca,
    dims = 1:20
)
```

### Step 10: Visualise

```r
DimPlot(
    integrated_rpca,
    reduction = "umap",
    group.by = "batch"
)
```

```r
DimPlot(
    integrated_rpca,
    reduction = "umap",
    group.by = "condition"
)
```

### Important

This example uses the legacy anchor-based workflow with `FindIntegrationAnchors()` and `IntegrateData()`.

For Seurat v5 layer-based integration, use the appropriate `IntegrateLayers()` workflow instead.

---

## 10. Workflow B: Integration using Harmony

Harmony provides an alternative approach by correcting the PCA embeddings.

### Step 1: Use the preprocessed combined object

The combined object should already have:

- Normalised expression.
- Variable features.
- Scaled data.
- PCA embeddings.
- Batch metadata.

### Step 2: Run Harmony

```r
library(harmony)

combined <- RunHarmony(
    object = combined,
    group.by.vars = "batch",
    reduction = "pca",
    dims.use = 1:30,
    reduction.save = "harmony"
)
```

### Step 3: Inspect reductions

```r
Reductions(combined)
```

### Step 4: Find neighbours

```r
combined <- FindNeighbors(
    combined,
    reduction = "harmony",
    dims = 1:30
)
```

### Step 5: Identify clusters

```r
combined <- FindClusters(
    combined,
    resolution = 0.5
)
```

### Step 6: Run UMAP

```r
combined <- RunUMAP(
    combined,
    reduction = "harmony",
    dims = 1:30
)
```

### Step 7: Visualise

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "batch"
)
```

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "condition"
)
```

### Important

The Harmony workflow and RPCA workflow generate different representations.

Do not treat the integrated assay from RPCA and the Harmony reduction as interchangeable.

---

## 11. Evaluating integration quality

After integration, evaluate both technical correction and biological conservation.

### 11.1 Batch distribution

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "batch"
)
```

Check whether corresponding cell populations are represented across batches.

### 11.2 Condition distribution

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "condition"
)
```

Check whether meaningful condition-associated differences remain.

### 11.3 Sample distribution

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "sample_id"
)
```

This can reveal whether one sample dominates a population or whether sample-specific effects remain.

### 11.4 Cell-type distribution

After annotation:

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "cell_type",
    label = TRUE
)
```

### 11.5 Marker expression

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

### 11.6 Evaluate quantitative metrics

Possible metrics include:

- iLISI.
- cLISI.
- kBET.
- Graph connectivity.
- Batch ASW.
- Cell-type ASW.

Use appropriate tools and consistent settings.

### Evaluation summary

| Evaluation | Question |
|---|---|
| Batch mixing | Are technical differences reduced? |
| Cell-type conservation | Are known cell types distinguishable? |
| Marker preservation | Are expected marker genes retained? |
| Rare population preservation | Are uncommon cell populations still detectable? |
| Condition preservation | Are biological differences retained? |

---

## 12. Clustering and cell-type annotation

After integration and evaluation, identify cell populations.

### Step 1: Inspect clusters

```r
DimPlot(
    combined,
    reduction = "umap",
    label = TRUE
)
```

### Step 2: Identify cluster marker genes

For a Harmony workflow, use the original RNA assay.

```r
DefaultAssay(combined) <- "RNA"

combined <- JoinLayers(combined)

markers <- FindAllMarkers(
    combined,
    only.pos = TRUE
)
```

The `JoinLayers()` step is relevant when the Seurat v5 RNA assay contains split layers that need to be joined for the intended marker-testing workflow. Check the object structure and Seurat version before using it.

### Step 3: Inspect top markers

```r
head(markers)
```

### Step 4: Visualise markers

```r
FeaturePlot(
    combined,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1"
    )
)
```

### Step 5: Assign cell-type labels

After reviewing marker expression and biological evidence:

```r
combined$cell_type <- "Unknown"
```

Replace the example assignment with justified labels for the relevant clusters.

### Important

Do not assign cell types using cluster numbers alone.

Use:

- Marker genes.
- Known biological functions.
- Reference datasets, when appropriate.
- Tissue-specific knowledge.
- Additional validation where available.

---

## 13. Downstream biological analysis

Once cell populations have been identified, several analyses can be performed.

### 13.1 Differential expression

Identify genes that differ between conditions within a cell type.

Use the original expression data and an appropriate statistical design.

### 13.2 Pseudobulk analysis

For experiments with biological replicates:

1. Group cells by sample and cell type.
2. Sum raw RNA counts.
3. Create pseudobulk count matrices.
4. Perform differential expression using an appropriate statistical model.
5. Account for biological replication and experimental design.

### 13.3 Cell-type proportions

Compare the relative abundance of cell types across conditions.

For example:

```r
table(
    combined$cell_type,
    combined$condition
)
```

For formal statistical comparisons, account for biological replicates rather than treating individual cells as independent samples.

### 13.4 Pathway enrichment

After identifying differentially expressed genes, perform appropriate pathway or functional enrichment analysis.

Possible approaches include:

- Gene Ontology enrichment.
- KEGG pathway analysis.
- Reactome pathway analysis.
- Gene set enrichment analysis.

### Important

Integration, cell annotation, differential expression and pathway analysis are separate analytical steps.

Each requires appropriate methods and interpretation.

---

## 14. Saving integrated Seurat objects

Saving the processed object makes the analysis reproducible and avoids repeating computationally expensive steps.

### Save RPCA object

```r
saveRDS(
    integrated_rpca,
    file = "integrated_rpca.rds"
)
```

### Save Harmony object

```r
saveRDS(
    combined,
    file = "integrated_harmony.rds"
)
```

### Load a saved object

```r
integrated_rpca <- readRDS(
    "integrated_rpca.rds"
)
```

Or:

```r
combined <- readRDS(
    "integrated_harmony.rds"
)
```

### Save marker tables

```r
write.csv(
    markers,
    file = "cluster_markers.csv",
    row.names = FALSE
)
```

### Save metadata

```r
write.csv(
    combined@meta.data,
    file = "cell_metadata.csv"
)
```

### Recommended output structure

```text
Single_Cell_Integration/
|
|-- Input_Data/
|
|-- Scripts/
|   |-- 01_Data_Preparation.R
|   |-- 02_Quality_Control.R
|   |-- 03_Preprocessing.R
|   |-- 04_RPCA_Integration.R
|   |-- 05_Harmony_Integration.R
|   |-- 06_Integration_Evaluation.R
|   |-- 07_Cell_Annotation.R
|   |-- 08_Downstream_Analysis.R
|
|-- Results/
|   |-- Integrated_Objects/
|   |-- UMAP_Plots/
|   |-- QC_Plots/
|   |-- Marker_Genes/
|   |-- Evaluation_Metrics/
|   |-- Differential_Expression/
|
|-- Reports/
|
|-- Session_Info/
```

---

## 15. Reproducibility and reporting

A good single-cell integration report should describe what was done and why.

### 15.1 Dataset information

Report:

- Number of samples.
- Number of biological replicates.
- Experimental conditions.
- Sequencing technology.
- Number of cells before quality control.
- Number of cells after quality control.
- Batch information.

### 15.2 Preprocessing information

Report:

- Normalisation method.
- Variable feature selection method.
- Number of variable features.
- Scaling strategy.
- Number of principal components.
- Cell-filtering criteria.
- Doublet detection approach.
- Ambient RNA correction, if performed.

### 15.3 Integration information

Report:

- Integration method.
- Software and package versions.
- Batch variables.
- Number of dimensions used.
- Integration parameters.
- Reasons for selecting the method.

### 15.4 Evaluation information

Report:

- Batch mixing assessment.
- Biological conservation assessment.
- Quantitative metrics, if used.
- Marker-gene validation.
- Rare population assessment.
- Potential overcorrection or undercorrection.

### 15.5 Downstream analysis information

Report:

- Clustering algorithm.
- Clustering resolution.
- Dimensionality-reduction method.
- Cell-type annotation strategy.
- Differential expression method.
- Biological replicate handling.

---

## 16. Recording software versions

Save the R session information.

```r
sessionInfo()
```

Save it to a text file:

```r
writeLines(
    capture.output(sessionInfo()),
    "session_info.txt"
)
```

This records information about:

- R version.
- Operating system.
- Loaded packages.
- Package versions.

### Why is this important?

Bioinformatics software changes over time.

Different package versions may use different functions, parameters or object structures.

Recording the environment helps reproduce the analysis later.

---

## 17. Common problems in integrated workflows

### Problem 1: Different samples contain different genes

Possible causes:

- Different gene identifiers.
- Different reference genomes.
- Inconsistent feature naming.

Solution:

Check the reference genome and gene identifiers before integration.

### Problem 2: Metadata is missing after merging

Possible causes:

- Metadata was not added before merging.
- Metadata was incorrectly assigned.
- Sample identifiers were not retained.

Solution:

Inspect:

```r
head(combined@meta.data)
```

And:

```r
table(combined$sample_id)
```

### Problem 3: Batch effects remain

Possible causes:

- Incorrect batch variable.
- Strong technical differences.
- Inappropriate integration method.

Solution:

Compare alternative methods and evaluate their results.

### Problem 4: Biological populations disappear

Possible cause:

Overcorrection.

Solution:

Compare marker expression and cell populations before and after integration.

### Problem 5: Differential expression fails

Possible causes:

- Incorrect assay.
- Split assay layers.
- Missing raw counts.
- Incorrect grouping variables.

Solution:

Inspect the assay structure and ensure that the statistical method uses the appropriate expression data.

### Problem 6: Results cannot be reproduced

Possible causes:

- Missing package versions.
- Missing scripts.
- Unrecorded parameters.
- Incomplete metadata.

Solution:

Save the analysis scripts, session information, input descriptions and parameter settings.

---

## 18. Practical exercise

Perform an integrated single-cell analysis using at least two compatible datasets.

### Part A: Prepare the data

- Load count matrices.
- Create Seurat objects.
- Add sample and batch metadata.
- Add biological condition metadata.
- Rename cell identifiers.
- Merge the datasets.

### Part B: Quality control

- Calculate mitochondrial percentage.
- Inspect cell-level QC metrics.
- Filter low-quality cells.
- Assess doublets.
- Consider ambient RNA contamination.

### Part C: Preprocess

- Normalise expression.
- Identify variable features.
- Scale data.
- Run PCA.
- Inspect PCA plots.

### Part D: Integrate

Perform at least one integration approach:

- RPCA.
- Harmony.

If possible, perform both.

### Part E: Evaluate

Generate plots grouped by:

- Batch.
- Sample.
- Condition.
- Cluster.
- Cell type.

Assess batch mixing and biological conservation.

### Part F: Cluster and annotate

- Build the neighbour graph.
- Identify clusters.
- Find marker genes.
- Assign cell-type labels.
- Validate annotations.

### Part G: Downstream analysis

- Examine marker expression.
- Compare cell-type proportions.
- Perform differential expression where appropriate.
- Consider pseudobulk analysis when biological replicates are available.
- Perform pathway enrichment if suitable.

### Part H: Save results

Save:

- Integrated Seurat objects.
- Cell metadata.
- Marker-gene tables.
- UMAP plots.
- Evaluation results.
- R scripts.
- Session information.

### Part I: Prepare a report

Summarise the complete workflow, integration method, evaluation results and biological interpretation.

Do not invent results or claim that integration succeeded without evaluating the data.

---

## 19. Reporting template

Use the following structure when documenting an integration analysis.

### 1. Study overview

Describe the biological question, samples, conditions and sequencing technology.

### 2. Dataset preparation

Describe input files, metadata and sample organisation.

### 3. Quality control

Report filtering criteria and the number of cells retained.

### 4. Preprocessing

Describe normalisation, variable feature selection, scaling and PCA.

### 5. Integration

Describe the selected integration method and parameters.

### 6. Integration evaluation

Report batch mixing, biological conservation and marker-gene validation.

### 7. Clustering and annotation

Describe the clustering strategy and cell-type annotation.

### 8. Downstream analysis

Report differential expression, cell-type composition or pathway analysis where applicable.

### 9. Limitations

Discuss technical limitations, sample size, batch confounding and possible overcorrection.

### 10. Conclusion

Summarise whether the integration was suitable for the biological question and how the results support further analysis.

---

## 20. Best practices

- Check input files and metadata before starting.
- Perform quality control independently for each sample.
- Keep sample, batch, condition and replicate identifiers separate.
- Use compatible gene identifiers.
- Inspect PCA before integration.
- Choose an integration method based on the dataset.
- Evaluate both batch removal and biological conservation.
- Avoid overcorrection.
- Validate cell types using marker genes.
- Preserve original RNA counts.
- Use biological replicates appropriately for differential expression.
- Save intermediate and final objects.
- Record software versions and parameters.
- Keep analysis scripts organised.
- Report limitations honestly.

---

## 21. Self-assessment questions

1. What is the purpose of single-cell data integration?
2. What metadata should be recorded before integration?
3. Why should quality control be performed before integration?
4. Why should sample and batch identifiers be separate?
5. What is the role of PCA?
6. How does RPCA integration work?
7. How does Harmony differ from RPCA?
8. What is overcorrection?
9. How can batch mixing be evaluated?
10. Why should biological conservation also be evaluated?
11. Why are marker genes important after integration?
12. Why should original RNA counts be retained?
13. What is the role of pseudobulk analysis?
14. Why should software versions be recorded?
15. What should be included in an integration report?

---

## 22. Key points to remember

- Integrated single-cell analysis involves several connected stages.
- Input preparation and metadata quality are essential.
- Quality control should be performed before integration.
- RPCA and Harmony use different approaches to correct batch-associated variation.
- Integration should reduce technical differences while preserving biological structure.
- Clustering and cell-type annotation follow integration and evaluation.
- Marker genes help validate biological identities.
- Original RNA counts are important for appropriate differential expression analysis.
- Biological replicates must be handled correctly.
- Reproducibility requires saved objects, scripts, parameters and software versions.
- A good report should describe both the workflow and its limitations.

---

## 23. References and further reading

1. Stuart T et al. (2019). Comprehensive Integration of Single-Cell Data. *Cell*.
   https://doi.org/10.1016/j.cell.2019.05.031

2. Korsunsky I et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods*.
   https://doi.org/10.1038/s41592-019-0619-0

3. Luecken MD et al. (2022). Benchmarking atlas-level data integration in single-cell genomics. *Nature Methods*.
   https://doi.org/10.1038/s41592-021-01336-8

4. Seurat integration documentation:
   https://satijalab.org/seurat/articles/integration_introduction

5. Seurat v5 integration documentation:
   https://satijalab.org/seurat/articles/seurat5_integration

6. Harmony GitHub repository:
   https://github.com/immunogenomics/harmony

7. scIB GitHub repository:
   https://github.com/theislab/scib
