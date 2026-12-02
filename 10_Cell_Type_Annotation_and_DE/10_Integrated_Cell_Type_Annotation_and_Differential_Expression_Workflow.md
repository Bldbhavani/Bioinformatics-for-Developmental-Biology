
# 10. Integrated Cell Type Annotation and Differential Expression Workflow

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the complete cell-type annotation and differential-expression workflow.
- Connect clustering, marker identification and cell-type annotation.
- Validate and refine cell-type annotations.
- Organise sample and cell metadata.
- Perform cell-type-specific differential expression.
- Understand when pseudobulk analysis is appropriate.
- Perform functional enrichment and pathway analysis.
- Generate visualisations for reporting.
- Organise analysis outputs and intermediate files.
- Document analytical decisions and software versions.
- Identify common errors in an integrated single-cell workflow.

---

## 2. Introduction

Single-cell RNA-seq analysis involves several connected stages.

After quality control, normalisation, dimensionality reduction and clustering, the next major objective is to identify the cell populations present in the dataset.

Cell-type annotation provides biological labels for the clusters.

Differential-expression analysis then helps identify genes associated with experimental conditions within those populations.

Finally, functional enrichment analysis connects the differentially expressed genes with biological processes and pathways.

This chapter combines the concepts from the previous chapters into one practical workflow.

### Complete workflow

```text
Raw single-cell RNA-seq data
          |
          v
Quality control and preprocessing
          |
          v
Normalisation and feature selection
          |
          v
Dimensionality reduction
          |
          v
Neighbourhood graph and clustering
          |
          v
Cluster marker identification
          |
          v
Cell-type annotation
          |
          v
Annotation validation and refinement
          |
          v
Condition-level differential expression
          |
          v
Pseudobulk analysis
          |
          v
Functional enrichment and pathway analysis
          |
          v
Visualisation and reporting
```

The first stages are covered in earlier folders. This chapter focuses on connecting them into a complete analytical workflow.

---

## 3. Starting with an annotated single-cell dataset

Before starting this workflow, the dataset should have undergone:

- Cell-level quality control.
- Low-quality cell removal.
- Doublet detection and removal where appropriate.
- Ambient RNA assessment and correction where necessary.
- Gene filtering.
- Normalisation.
- Dimensionality reduction.
- Neighbourhood graph construction.
- Clustering.

The dataset should also contain preliminary cluster annotations or cluster identifiers.

### Required information

| Information | Purpose |
|---|---|
| Gene-expression matrix | Contains expression measurements |
| Cell barcode | Identifies individual cells |
| Cluster ID | Identifies computationally defined groups |
| Sample ID | Identifies biological samples |
| Condition | Identifies experimental groups |
| Cell-type annotation | Provides biological population labels |

### Important metadata

A useful cell-level metadata table may contain:

```text
cell_id
sample_id
condition
batch
cluster
cell_type
```

Not every study requires all these columns, but sample identity and condition are particularly important for condition-level differential expression.

---

## 4. Reviewing the clustering results

Cell-type annotation begins with reviewing the clusters identified during clustering.

A cluster is a group of cells with similar expression profiles according to the selected computational method and parameters.

However, clusters do not automatically represent distinct biological cell types.

Some clusters may represent:

- Different cell types.
- Subtypes of the same cell type.
- Different activation states.
- Developmental stages.
- Cell-cycle states.
- Technical variation.

### Step 1: Review cluster sizes

Seurat:

```r
table(Idents(seurat_object))
```

Scanpy:

```python
print(
    adata.obs["leiden"].value_counts()
)
```

Replace `"leiden"` with the actual clustering column in the dataset.

### Step 2: Visualise clusters

Seurat:

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    label = TRUE
)
```

Scanpy:

```python
sc.pl.umap(
    adata,
    color="leiden",
    legend_loc="on data"
)
```

### Step 3: Review cluster distribution across samples

Seurat:

```r
table(
    seurat_object$seurat_clusters,
    seurat_object$sample_id
)
```

Scanpy:

```python
pd.crosstab(
    adata.obs["leiden"],
    adata.obs["sample_id"]
)
```

This helps identify whether a cluster is represented across multiple biological samples or dominated by one sample.

### Interpretation

A cluster that appears in only one sample should be investigated.

Possible explanations include:

- Genuine sample-specific biology.
- Batch effects.
- Differences in cell recovery.
- Rare cell populations.
- Technical artefacts.

Do not automatically remove a cluster because it is sample-specific.

---

## 5. Identifying cluster marker genes

Marker genes help identify the biological identity of each cluster.

A marker gene is a gene that is expressed more strongly or more frequently in a particular cell population compared with a reference group.

### Seurat

```r
cluster_markers <- FindAllMarkers(
    seurat_object,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25
)
```

Inspect:

```r
head(cluster_markers)
```

Extract the top markers:

```r
library(dplyr)

top_markers <- cluster_markers %>%
    group_by(cluster) %>%
    slice_max(
        order_by = avg_log2FC,
        n = 10
    )
```

### Scanpy

```python
sc.tl.rank_genes_groups(
    adata,
    groupby="leiden",
    method="wilcoxon"
)
```

Extract the results:

```python
marker_results = sc.get.rank_genes_groups_df(
    adata,
    group=None
)
```

### What should be reviewed?

- Gene identity.
- Average expression difference.
- Adjusted p-value.
- Percentage of cells expressing the gene.
- Specificity to the cluster.
- Known biological function.

### Important

Cluster marker analysis is used to support cell-type identification.

It is not the same as comparing treatment and control conditions.

---

## 6. Assigning biological cell-type labels

After identifying marker genes, assign biological labels to clusters.

### Example marker table

The following is an illustrative example:

| Cluster | Example marker genes | Possible identity |
|---|---|---|
| 0 | EPCAM, KRT8, KRT18 | Epithelial cells |
| 1 | COL1A1, DCN, LUM | Fibroblasts |
| 2 | PECAM1, VWF, KDR | Endothelial cells |
| 3 | PTPRC, CD3D, CD3E | T cells |
| 4 | MS4A1, CD79A, CD74 | B cells |

These marker combinations are examples, not universal rules.

### Recommended annotation approach

1. Examine several marker genes.
2. Compare marker expression across clusters.
3. Check known cell-type marker references.
4. Consider tissue and experimental context.
5. Compare annotations with published studies.
6. Record confidence and uncertainty.

### Annotation confidence

| Confidence | Interpretation |
|---|---|
| High | Several consistent and specific markers support the identity |
| Moderate | Some supporting markers are present, but specificity is limited |
| Low | Marker evidence is weak or conflicting |
| Unresolved | The population cannot be confidently assigned |

### Important

Do not assign a cell type using one marker alone.

A combination of markers provides stronger evidence.

---

## 7. Visualising and validating annotations

Annotations should be checked visually and biologically.

### 7.1 UMAP by cell type

Seurat:

```r
DimPlot(
    seurat_object,
    group.by = "cell_type",
    label = TRUE
)
```

Scanpy:

```python
sc.pl.umap(
    adata,
    color="cell_type",
    legend_loc="on data"
)
```

### 7.2 Dot plot

Seurat:

```r
DotPlot(
    seurat_object,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1",
        "PTPRC"
    ),
    group.by = "cell_type"
) +
    RotatedAxis()
```

Scanpy:

```python
sc.pl.dotplot(
    adata,
    var_names=[
        "EPCAM",
        "COL1A1",
        "PECAM1",
        "PTPRC"
    ],
    groupby="cell_type"
)
```

### 7.3 Feature plots

Seurat:

```r
FeaturePlot(
    seurat_object,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1"
    )
)
```

Scanpy:

```python
sc.pl.umap(
    adata,
    color=[
        "EPCAM",
        "COL1A1",
        "PECAM1"
    ]
)
```

### 7.4 Check sample distribution

Review whether the annotated cell populations are represented across samples.

```r
table(
    seurat_object$cell_type,
    seurat_object$sample_id
)
```

### Important

UMAP separation alone does not establish a cell identity.

Biological marker evidence and sample-level consistency are also important.

---

## 8. Refining ambiguous annotations

Some clusters may not have a clear identity.

Possible reasons include:

- Overlapping marker expression.
- Transitional cell states.
- Rare cell populations.
- Doublets.
- Ambient RNA contamination.
- Low-quality cells.
- Inadequate reference information.

### Recommended process

```text
Ambiguous cluster
       |
       v
Review marker genes
       |
       v
Check expression distributions
       |
       v
Review QC metrics
       |
       v
Check doublet evidence
       |
       v
Compare with reference datasets
       |
       v
Refine annotation
       |
       v
Retain uncertainty if unresolved
```

### Important

Do not force every cluster into a known cell type.

An unresolved or provisional annotation is more scientifically appropriate than an unsupported label.

---

## 9. Preparing metadata for differential expression

Once annotations are established, review the metadata before comparing experimental conditions.

### Required columns

```text
sample_id
condition
cell_type
```

Additional useful columns may include:

```text
batch
sex
age
donor
genotype
timepoint
```

### Seurat

Inspect metadata:

```r
head(seurat_object@meta.data)
```

Check condition distribution:

```r
table(
    seurat_object$condition,
    seurat_object$sample_id
)
```

Check cell types:

```r
table(seurat_object$cell_type)
```

### Scanpy

```python
print(adata.obs.head())
```

Check condition distribution:

```python
print(
    pd.crosstab(
        adata.obs["sample_id"],
        adata.obs["condition"]
    )
)
```

### Important

Check that each sample belongs to the correct condition.

Incorrect metadata assignment can invalidate the entire downstream analysis.

---

## 10. Performing exploratory differential expression within a cell type

The first comparison can be performed within one selected cell population.

Example:

```text
Fibroblasts:
Treatment versus Control
```

### Seurat

Select fibroblasts:

```r
fibroblast_cells <- subset(
    seurat_object,
    subset = cell_type == "Fibroblasts"
)
```

Set condition identities:

```r
Idents(fibroblast_cells) <- "condition"
```

Perform an exploratory comparison:

```r
fibroblast_de <- FindMarkers(
    fibroblast_cells,
    ident.1 = "Treatment",
    ident.2 = "Control",
    test.use = "wilcox",
    logfc.threshold = 0.25,
    min.pct = 0.1
)
```

Save the results:

```r
write.csv(
    fibroblast_de,
    "fibroblast_cell_level_DE.csv"
)
```

### Scanpy

Select fibroblasts:

```python
fibroblasts = adata[
    adata.obs["cell_type"] == "Fibroblasts"
].copy()
```

Perform the comparison:

```python
sc.tl.rank_genes_groups(
    fibroblasts,
    groupby="condition",
    groups=["Treatment"],
    reference="Control",
    method="wilcoxon"
)
```

Extract results:

```python
fibroblast_de = sc.get.rank_genes_groups_df(
    fibroblasts,
    group="Treatment"
)
```

Save:

```python
fibroblast_de.to_csv(
    "fibroblast_cell_level_DE.csv",
    index=False
)
```

### Important limitation

These are exploratory cell-level comparisons.

The tests do not automatically account for correlation between cells from the same biological sample.

Do not use cell-level p-values as a substitute for replicate-aware condition-level inference.

---

## 11. Performing pseudobulk differential expression

For formal condition-level inference, aggregate raw counts by biological sample and cell type.

### 11.1 Seurat aggregation

Select a cell type:

```r
fibroblast_cells <- subset(
    seurat_object,
    subset = cell_type == "Fibroblasts"
)
```

Aggregate raw counts:

```r
fibroblast_pseudobulk <- AggregateExpression(
    fibroblast_cells,
    assays = "RNA",
    group.by = "sample_id",
    return.seurat = FALSE
)
```

Extract the count matrix:

```r
pseudobulk_counts <- fibroblast_pseudobulk$RNA
```

### 11.2 Prepare sample metadata

```r
sample_metadata <- unique(
    fibroblast_cells@meta.data[
        ,
        c("sample_id", "condition")
    ]
)
```

Set row names:

```r
rownames(sample_metadata) <- sample_metadata$sample_id
```

Match metadata to the count matrix:

```r
sample_metadata <- sample_metadata[
    colnames(pseudobulk_counts),
    ,
    drop = FALSE
]
```

Check:

```r
identical(
    colnames(pseudobulk_counts),
    rownames(sample_metadata)
)
```

### 11.3 Run DESeq2

```r
library(DESeq2)

sample_metadata$condition <- factor(
    sample_metadata$condition,
    levels = c(
        "Control",
        "Treatment"
    )
)

dds <- DESeqDataSetFromMatrix(
    countData = round(pseudobulk_counts),
    colData = sample_metadata,
    design = ~ condition
)
```

Filter low-count genes:

```r
keep <- rowSums(
    counts(dds) >= 10
) >= 2

dds <- dds[keep, ]
```

Run differential expression:

```r
dds <- DESeq(dds)
```

Extract the treatment-versus-control contrast:

```r
res <- results(
    dds,
    contrast = c(
        "condition",
        "Treatment",
        "Control"
    )
)
```

Save the results:

```r
write.csv(
    as.data.frame(res),
    "fibroblast_pseudobulk_DESeq2.csv"
)
```

### Important

- Use raw gene counts for aggregation.
- Check the assay and count layer before analysis.
- Ensure sample metadata matches the count matrix.
- The number of biological samples determines the replication.
- Do not treat cells as independent biological replicates.
- Use an appropriate design for paired, multifactorial or batch-affected experiments.

The pseudobulk workflow is explained in detail in Chapter 08.

---

## 12. Repeating the analysis across cell types

Repeat the pseudobulk workflow for every sufficiently represented cell type.

Example:

```text
Cell type 1: Fibroblasts
       |
       v
Aggregate counts by sample
       |
       v
DESeq2 analysis
       |
       v
Fibroblast results


Cell type 2: Epithelial cells
       |
       v
Aggregate counts by sample
       |
       v
DESeq2 analysis
       |
       v
Epithelial results


Cell type 3: Endothelial cells
       |
       v
Aggregate counts by sample
       |
       v
DESeq2 analysis
       |
       v
Endothelial results
```

### Results organisation

| Cell type | Output |
|---|---|
| Fibroblasts | fibroblast_DE_results.csv |
| Epithelial cells | epithelial_DE_results.csv |
| Endothelial cells | endothelial_DE_results.csv |
| Immune cells | immune_DE_results.csv |

### Important

Some cell types may not be sufficiently represented in every sample.

Review the number of cells contributing to each pseudobulk profile before running differential expression.

Do not interpret missing or unreliable profiles as proof that a cell type is biologically absent.

---

## 13. Functional enrichment and pathway analysis

After differential expression, identify biological processes associated with the resulting gene lists.

### 13.1 Separate upregulated and downregulated genes

```r
res_df <- as.data.frame(res)

significant_genes <- subset(
    res_df,
    !is.na(padj) & padj < 0.05
)
```

Extract upregulated genes:

```r
upregulated_genes <- rownames(
    significant_genes[
        significant_genes$log2FoldChange > 0,
        ,
        drop = FALSE
    ]
)
```

Extract downregulated genes:

```r
downregulated_genes <- rownames(
    significant_genes[
        significant_genes$log2FoldChange < 0,
        ,
        drop = FALSE
    ]
)
```

### 13.2 Perform GO enrichment

```r
library(clusterProfiler)
library(org.Hs.eg.db)

gene_conversion <- bitr(
    upregulated_genes,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
)
```

Run enrichment:

```r
go_results <- enrichGO(
    gene = unique(gene_conversion$ENTREZID),
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH"
)
```

### 13.3 Visualise enriched terms

```r
dotplot(
    go_results,
    showCategory = 15
)
```

### 13.4 Run GSEA

Prepare the ranked gene list using the DESeq2 Wald statistic:

```r
ranked_genes <- res_df$stat

names(ranked_genes) <- rownames(res_df)

ranked_genes <- ranked_genes[
    !is.na(ranked_genes)
]

ranked_genes <- sort(
    ranked_genes,
    decreasing = TRUE
)
```

Convert identifiers and run GSEA using `gseGO()` as described in Chapter 09.

### Important

The example GO analysis uses human annotation.

For mouse datasets, use `org.Mm.eg.db` and an appropriate organism-specific workflow.

Use an appropriate background gene set for ORA and document the identifier conversion process.

---

## 14. Visualising the integrated results

Visualisation is important for reviewing the quality and interpretation of the analysis.

### 14.1 UMAP by cell type

```r
DimPlot(
    seurat_object,
    group.by = "cell_type",
    label = TRUE
)
```

### 14.2 Dot plot of marker genes

```r
DotPlot(
    seurat_object,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1",
        "PTPRC"
    ),
    group.by = "cell_type"
) +
    RotatedAxis()
```

### 14.3 Volcano plot

```r
library(ggplot2)

volcano_data <- as.data.frame(res)

volcano_data$gene <- rownames(volcano_data)

volcano_data <- volcano_data[
    !is.na(volcano_data$padj) &
    !is.na(volcano_data$log2FoldChange),
]

volcano_data$neg_log10_padj <- -log10(
    pmax(
        volcano_data$padj,
        .Machine$double.xmin
    )
)

ggplot(
    volcano_data,
    aes(
        x = log2FoldChange,
        y = neg_log10_padj
    )
) +
    geom_point(alpha = 0.6) +
    theme_classic() +
    labs(
        x = "Log2 fold change",
        y = "-log10 adjusted p-value",
        title = "Pseudobulk differential expression"
    )
```

### 14.4 Enrichment dot plot

```r
dotplot(
    go_results,
    showCategory = 15
)
```

### 14.5 Sample-level expression plot

```r
gene_counts <- plotCounts(
    dds,
    gene = "COL1A1",
    intgroup = "condition",
    returnData = TRUE
)
```

```r
ggplot(
    gene_counts,
    aes(
        x = condition,
        y = count
    )
) +
    geom_point() +
    theme_classic()
```

### Recommended figures

| Figure | Purpose |
|---|---|
| UMAP by cluster | Shows computational clusters |
| UMAP by cell type | Shows annotated populations |
| Marker dot plot | Validates annotations |
| Volcano plot | Shows differential-expression results |
| Heatmap | Displays expression patterns |
| GO dot plot | Summarises enriched biological processes |
| Sample-level expression plot | Displays biological sample variability |

---

## 15. Quality checks before final interpretation

Before drawing biological conclusions, review the following.

### Cell annotation

- Are marker genes consistent with the assigned identities?
- Are multiple markers supporting each label?
- Are ambiguous clusters documented?
- Are rare populations supported by sufficient evidence?

### Experimental design

- Are biological samples correctly identified?
- Are conditions assigned correctly?
- Are paired or multifactorial designs represented appropriately?
- Are batch effects or confounders considered?

### Differential expression

- Was the correct count matrix used?
- Were biological replicates accounted for?
- Were comparison directions checked?
- Were low-count genes handled appropriately?
- Was multiple-testing correction applied?

### Pseudobulk analysis

- Were raw counts aggregated?
- Were cells grouped by sample and cell type?
- Were sample metadata matched to the count matrix?
- Were cell numbers reviewed for each sample?
- Were insufficient profiles handled transparently?

### Functional enrichment

- Were the correct species and gene identifiers used?
- Was the background gene set appropriate?
- Were upregulated and downregulated genes interpreted separately?
- Were pathways reviewed for overlapping genes?
- Were enrichment results interpreted without assuming causality?

---

## 16. Common problems and troubleshooting

### Problem 1: Cell-type annotations are inconsistent

Possible causes:

- Inappropriate marker selection.
- Low-quality cells.
- Doublets.
- Ambient RNA contamination.
- Over-clustering.

Solution:

Review multiple markers, QC metrics and reference information.

### Problem 2: A cluster has no clear biological identity

Possible causes:

- Rare cell population.
- Transitional state.
- Insufficient marker information.
- Technical artefact.

Solution:

Investigate further and retain an unresolved label if necessary.

### Problem 3: A cell type is missing from one sample

Possible causes:

- True biological differences.
- Low cell recovery.
- Filtering.
- Sample-specific technical effects.

Solution:

Review cell numbers and sample quality before interpreting the result.

### Problem 4: No significant pseudobulk genes are detected

Possible causes:

- Small sample size.
- High biological variation.
- Low expression.
- Small condition effect.
- Inappropriate model.

Solution:

Review the design, counts and statistical assumptions.

### Problem 5: Too many significant cell-level genes

Possible causes:

- Pseudoreplication.
- Confounding.
- Technical differences.

Solution:

Use an appropriate replicate-aware analysis.

### Problem 6: No enriched pathways are detected

Possible causes:

- Small gene list.
- Incomplete gene annotation.
- Incorrect identifier mapping.
- Inappropriate background.
- Weak biological signal.

Solution:

Review the input genes, mapping rate and enrichment parameters.

### Problem 7: Many overlapping pathways are reported

Possible causes:

- Shared genes across related biological categories.
- Redundant GO terms.

Solution:

Review gene overlap and group related terms carefully.

---

## 17. Organising the complete analysis

A consistent directory structure makes the project easier to understand, reproduce and share.

Example:

```text
Single_Cell_Analysis/
|
|-- 01_Raw_Data/
|
|-- 02_Quality_Control/
|   |-- QC_Metrics/
|   |-- Filtered_Data/
|   |-- Doublet_Analysis/
|
|-- 03_Preprocessing/
|   |-- Normalisation/
|   |-- Feature_Selection/
|
|-- 04_Clustering/
|   |-- PCA/
|   |-- Neighbourhood_Graph/
|   |-- UMAP/
|   |-- Cluster_Results/
|
|-- 05_Cell_Type_Annotation/
|   |-- Cluster_Markers/
|   |-- Annotation_Tables/
|   |-- Validation_Figures/
|
|-- 06_Differential_Expression/
|   |-- Cell_Level/
|   |-- Pseudobulk/
|   |-- DESeq2_Results/
|
|-- 07_Functional_Enrichment/
|   |-- GO/
|   |-- KEGG/
|   |-- Reactome/
|   |-- GSEA/
|
|-- 08_Figures/
|
|-- 09_Reports/
|
|-- 10_Metadata/
|
|-- README.md
```

This is an example structure. Modify it according to the project and data volume.

### Recommended output files

| Output | Description |
|---|---|
| Cell_annotation.csv | Cell-type assignments |
| Cluster_markers.csv | Marker genes for clusters |
| Cell_counts_by_sample.csv | Number of cells per sample and cell type |
| Pseudobulk_counts.csv | Aggregated gene counts |
| Sample_metadata.csv | Biological sample metadata |
| DESeq2_results.csv | Differential-expression results |
| GO_results.csv | GO enrichment results |
| GSEA_results.csv | GSEA output |
| Analysis_summary.md | Analysis methods and interpretation |

---

## 18. Reproducibility and documentation

A reproducible analysis should record the methods and software versions used.

### 18.1 Record R package versions

```r
sessionInfo()
```

### 18.2 Record Python package versions

```python
import scanpy as sc
import pandas as pd
import numpy as np

print("Scanpy:", sc.__version__)
print("Pandas:", pd.__version__)
print("NumPy:", np.__version__)
```

### 18.3 Record analysis parameters

Document:

- QC thresholds.
- Normalisation method.
- Number of principal components.
- Clustering algorithm.
- Clustering resolution.
- Marker-gene thresholds.
- Annotation references.
- Differential-expression method.
- Pseudobulk aggregation strategy.
- Statistical design.
- Multiple-testing correction.
- Enrichment database and version.

### 18.4 Record annotation decisions

Example:

| Cluster | Assigned identity | Supporting markers | Confidence |
|---|---|---|---|
| 0 | Epithelial cells | EPCAM, KRT8, KRT18 | High |
| 1 | Fibroblasts | COL1A1, DCN, LUM | High |
| 2 | Endothelial cells | PECAM1, VWF | High |
| 3 | Unresolved | Conflicting markers | Low |

This makes the annotation process transparent.

---

## 19. Practical integrated exercise

Complete an end-to-end analysis using an annotated single-cell dataset.

### Part A: Review the dataset

Check:

- Number of cells.
- Number of genes.
- Number of biological samples.
- Experimental conditions.
- Cell-type annotations.

### Part B: Review clustering

Generate:

- UMAP by cluster.
- Cluster-size table.
- Cluster distribution across samples.

### Part C: Identify and validate markers

Generate:

- Marker-gene table.
- Dot plot.
- Feature plots.

### Part D: Annotate cell types

Prepare an annotation table containing:

- Cluster ID.
- Cell-type label.
- Supporting markers.
- Confidence level.

### Part E: Perform differential expression

Select a cell type and compare the experimental conditions.

Run an exploratory cell-level analysis if useful.

### Part F: Perform pseudobulk analysis

1. Select the same cell type.
2. Aggregate raw counts by biological sample.
3. Prepare sample metadata.
4. Match metadata and count columns.
5. Run DESeq2.
6. Save the results.

### Part G: Perform enrichment analysis

Use:

- GO enrichment.
- KEGG or Reactome.
- GSEA.

### Part H: Prepare figures

Generate:

1. UMAP by cell type.
2. Marker-gene dot plot.
3. Volcano plot.
4. Pseudobulk heatmap.
5. Enrichment dot plot.

### Part I: Prepare a short analysis report

Include:

- Experimental design.
- Data preprocessing.
- Clustering.
- Cell-type annotation.
- Differential-expression method.
- Pseudobulk strategy.
- Enriched pathways.
- Limitations.
- Biological interpretation.

Do not report invented gene lists or statistical results.

---

## 20. Recommended final report structure

A complete single-cell cell-type annotation and differential-expression report can follow this structure.

### 1. Introduction

- Research question.
- Experimental objective.
- Biological conditions.

### 2. Materials and methods

- Single-cell sequencing data.
- Quality control.
- Preprocessing.
- Normalisation.
- Dimensionality reduction.
- Clustering.
- Cell-type annotation.
- Differential-expression analysis.
- Pseudobulk analysis.
- Functional enrichment.

### 3. Results

- Dataset overview.
- Cluster identification.
- Cell-type annotation.
- Marker-gene validation.
- Cell-type distribution.
- Differential-expression results.
- Enriched pathways.

### 4. Discussion

- Main biological findings.
- Cell-type-specific responses.
- Shared biological responses.
- Possible mechanisms.
- Limitations.
- Future experiments.

### 5. Conclusion

Summarise the main findings and their biological relevance without overstating causality.

---

## 21. Self-assessment questions

1. What are the main stages of cell-type annotation?
2. Why are cluster markers important?
3. Why should cell identity not be assigned using a single marker?
4. How can ambiguous clusters be investigated?
5. Why is metadata important for differential-expression analysis?
6. What is the difference between cell-level and pseudobulk differential expression?
7. Why should biological replicates be considered?
8. What is pseudoreplication?
9. What is the purpose of functional enrichment?
10. What is the difference between ORA and GSEA?
11. Why should the background gene set be documented?
12. Why should pathway enrichment not automatically be interpreted as pathway activation?
13. What information should be included in an analysis report?
14. Why is software-version documentation important?

---

## 22. Key points to remember

- Cell-type annotation connects computational clusters with biological identities.
- Marker genes provide evidence for cell identity.
- Multiple markers and biological context improve annotation confidence.
- Ambiguous clusters should be investigated rather than forced into unsupported labels.
- Sample and condition metadata are essential for downstream analysis.
- Cell-level differential expression is useful for exploration but does not automatically account for biological replication.
- Pseudobulk analysis aggregates raw counts by sample and cell type.
- DESeq2 and other count-based methods can be used for replicate-aware inference.
- Functional enrichment connects gene lists with biological processes and pathways.
- ORA and GSEA answer related but different questions.
- Visualisation and sample-level checks improve interpretation.
- Reproducibility requires recording parameters, package versions and analytical decisions.
- Biological conclusions should reflect the limitations of the experimental design.

---

## 23. References and further reading

1. Seurat documentation:
   https://satijalab.org/seurat/

2. Scanpy documentation:
   https://scanpy.readthedocs.io/

3. Squair JW et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications*.
   https://doi.org/10.1038/s41467-021-25960-2

4. Crowell HL et al. (2020). Muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. *Nature Communications*.
   https://doi.org/10.1038/s41467-020-19894-4

5. DESeq2 documentation:
   https://bioconductor.org/packages/DESeq2/

6. clusterProfiler documentation:
   https://bioconductor.org/packages/clusterProfiler/

7. Gene Ontology:
   https://geneontology.org/

8. KEGG:
   https://www.genome.jp/kegg/

9. Reactome:
   https://reactome.org/

10. GSEA and MSigDB:
    https://www.gsea-msigdb.org/gsea/msigdb/
