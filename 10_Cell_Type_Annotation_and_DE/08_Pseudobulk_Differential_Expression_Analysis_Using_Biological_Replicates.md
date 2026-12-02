
# 08. Pseudobulk Differential Expression Analysis Using Biological Replicates

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain pseudobulk analysis in single-cell RNA-seq.
- Understand why biological replicates must be considered during differential expression.
- Distinguish cell-level expression data from sample-level pseudobulk data.
- Aggregate raw gene counts by biological sample and cell type.
- Understand the role of sample metadata.
- Prepare pseudobulk count matrices.
- Perform differential expression using DESeq2.
- Understand the basic pseudobulk workflow in Seurat and Scanpy.
- Interpret log2 fold changes and adjusted p-values.
- Recognise limitations of pseudobulk analysis.
- Report replicate-aware differential-expression results.

---

## 2. Introduction to pseudobulk analysis

Single-cell RNA sequencing measures gene expression in individual cells.

A typical dataset may contain thousands of cells collected from several biological samples.

Although individual cells provide information about cellular heterogeneity, cells from the same biological sample are not independent experimental replicates.

For example, a study may contain:

- Three control animals.
- Three treated animals.
- Several thousand cells collected from each animal.

Treating every cell as an independent replicate can lead to pseudoreplication.

Pseudobulk analysis addresses this problem by aggregating gene counts from cells belonging to the same biological sample and cell type.

The resulting aggregated profiles are analysed using statistical methods designed for sample-level gene-expression comparisons.

### Basic concept

```text
Single-cell RNA-seq data
          |
          v
Identify biological samples
          |
          v
Identify annotated cell types
          |
          v
Group cells by sample and cell type
          |
          v
Aggregate raw gene counts
          |
          v
Create pseudobulk count matrix
          |
          v
Perform sample-level differential expression
          |
          v
Identify condition-associated genes
```

### Example

Suppose a study contains six samples:

| Sample | Condition |
|---|---|
| Control_1 | Control |
| Control_2 | Control |
| Control_3 | Control |
| Treatment_1 | Treatment |
| Treatment_2 | Treatment |
| Treatment_3 | Treatment |

The dataset contains epithelial cells, fibroblasts and endothelial cells.

For fibroblast analysis, the counts from all fibroblasts belonging to each sample are aggregated.

This produces six pseudobulk fibroblast profiles.

The six samples, rather than the thousands of individual cells, form the biological replicates used in the condition-level analysis.

---

## 3. Why is pseudobulk analysis important?

### 3.1 Cells from the same sample are correlated

Cells collected from one biological sample share biological and technical characteristics.

For example, cells from one animal may share:

- Genetic background.
- Environmental exposure.
- Disease status.
- Tissue collection conditions.
- Sample-processing conditions.

Their expression measurements are therefore not fully independent.

### 3.2 Pseudoreplication

Pseudoreplication occurs when non-independent observations are treated as independent replicates.

Example:

| Condition | Biological samples | Number of cells |
|---|---:|---:|
| Control | 3 | 3,000 |
| Treatment | 3 | 3,000 |

The experiment contains six biological replicates, not 6,000.

A statistical analysis that treats all 6,000 cells as independent may underestimate variability and produce overly small p-values.

### 3.3 Advantages of pseudobulk analysis

- Preserves biological sample-level replication.
- Reduces pseudoreplication.
- Uses established bulk RNA-seq statistical methods.
- Supports biological variability estimation across samples.
- Can incorporate experimental covariates.
- Produces interpretable sample-level expression profiles.

### 3.4 Important distinction

Pseudobulk analysis does not mean that the original single-cell dataset becomes bulk RNA-seq data.

The original dataset still contains individual cell measurements.

Only the counts are aggregated for a particular statistical analysis.

---

## 4. Cell-level data versus pseudobulk data

### Cell-level data

Each column represents an individual cell.

Example:

| Gene | Cell_1 | Cell_2 | Cell_3 | Cell_4 |
|---|---:|---:|---:|---:|
| Gene_A | 10 | 12 | 8 | 15 |
| Gene_B | 4 | 2 | 6 | 3 |
| Gene_C | 0 | 1 | 2 | 0 |

### Pseudobulk data

Each column represents one biological sample within a selected cell type.

Example:

| Gene | Control_1 | Control_2 | Treatment_1 | Treatment_2 |
|---|---:|---:|---:|---:|
| Gene_A | 250 | 300 | 520 | 480 |
| Gene_B | 100 | 120 | 70 | 85 |
| Gene_C | 20 | 35 | 90 | 75 |

The values are aggregated gene counts.

### Comparison

| Feature | Cell-level data | Pseudobulk data |
|---|---|---|
| Observation | Individual cell | Biological sample and cell type |
| Replication | Cells nested within samples | Independent biological samples |
| Main use | Cellular heterogeneity and exploratory analysis | Sample-level condition comparison |
| Statistical concern | Cell dependence | Sample-level variability |
| Input | Single-cell expression matrix | Aggregated raw counts |

---

## 5. Understanding the pseudobulk aggregation process

Pseudobulk aggregation groups cells according to:

1. Biological sample.
2. Annotated cell type.

Counts for each gene are then summed across the cells in each group.

### Example

Suppose fibroblast cells from Control_1 have the following counts for Gene_A:

| Cell | Gene_A count |
|---|---:|
| Cell_1 | 5 |
| Cell_2 | 10 |
| Cell_3 | 7 |
| Cell_4 | 8 |

The pseudobulk count is:

\[
5 + 10 + 7 + 8 = 30
\]

Therefore:

```text
Gene_A pseudobulk count for Control_1 fibroblasts = 30
```

The same process is repeated for every gene and every sample-cell-type combination.

### General aggregation formula

\[
PB_{g,s,c} =
\sum_{i \in (s,c)} X_{g,i}
\]

Where:

- \(PB_{g,s,c}\) = pseudobulk count for gene \(g\), sample \(s\), and cell type \(c\).
- \(X_{g,i}\) = raw count for gene \(g\) in cell \(i\).
- \(i \in (s,c)\) = cells belonging to sample \(s\) and cell type \(c\).

### Important

Use raw, unnormalised gene counts for aggregation.

Do not sum:

- Scaled expression values.
- Z-scores.
- Integrated expression values.
- Log-normalised expression values.

Pseudobulk count matrices are generally analysed using count-based methods such as DESeq2 or edgeR.

---

## 6. Requirements before starting

Before aggregation, check that the single-cell dataset contains the necessary information.

### 6.1 Expression matrix

The dataset should contain gene-level raw counts.

For a typical 10x Genomics dataset, the original count matrix is usually stored in a feature-barcode matrix.

### 6.2 Cell metadata

Each cell should have:

- Sample identifier.
- Experimental condition.
- Cell-type annotation.

Example:

| Cell | sample_id | condition | cell_type |
|---|---|---|---|
| Cell_1 | Control_1 | Control | Fibroblasts |
| Cell_2 | Control_1 | Control | Fibroblasts |
| Cell_3 | Control_1 | Control | Epithelial |
| Cell_4 | Treatment_1 | Treatment | Fibroblasts |

### 6.3 Sample metadata

A separate sample-level table is useful.

Example:

| sample_id | condition | batch |
|---|---|---|
| Control_1 | Control | Batch_1 |
| Control_2 | Control | Batch_1 |
| Control_3 | Control | Batch_2 |
| Treatment_1 | Treatment | Batch_1 |
| Treatment_2 | Treatment | Batch_2 |
| Treatment_3 | Treatment | Batch_2 |

### 6.4 Biological replicates

Confirm the number of independent biological samples in each condition.

A larger number of cells does not compensate for a lack of biological replicates.

### 6.5 Experimental design

Check whether the study is:

- Unpaired: independent control and treatment samples.
- Paired: the same biological subjects contribute observations to both conditions, such as before and after treatment.
- Multifactorial: conditions involve additional variables such as sex, genotype, time point or batch.

The statistical design must reflect the actual experiment.

---

## 7. Preparing a pseudobulk dataset using Seurat

Seurat provides functions for aggregating expression counts.

The following example assumes that:

- `seurat_object` contains the annotated cells.
- `sample_id` identifies the biological sample.
- `condition` identifies the experimental condition.
- `cell_type` contains the cell-type annotations.
- Raw counts are available in the RNA assay.

### Step 1: Inspect metadata

```r
head(seurat_object@meta.data)
```

Check the available columns:

```r
colnames(seurat_object@meta.data)
```

### Step 2: Check sample distribution

```r
table(seurat_object$sample_id)
```

### Step 3: Check condition distribution

```r
table(
    seurat_object$sample_id,
    seurat_object$condition
)
```

### Step 4: Check cell-type distribution

```r
table(
    seurat_object$cell_type,
    seurat_object$condition
)
```

This helps identify cell types that are missing or poorly represented in particular samples.

### Step 5: Select one cell type

For example, select fibroblasts:

```r
fibroblast_cells <- subset(
    seurat_object,
    subset = cell_type == "Fibroblasts"
)
```

### Step 6: Aggregate counts by sample

Use `AggregateExpression()`:

```r
fibroblast_pseudobulk <- AggregateExpression(
    fibroblast_cells,
    assays = "RNA",
    group.by = "sample_id",
    return.seurat = FALSE
)
```

The result contains aggregated counts grouped by sample.

For a typical Seurat object, the result is a list containing an aggregated matrix for each requested assay.

### Step 7: Extract the RNA count matrix

```r
pseudobulk_counts <- fibroblast_pseudobulk$RNA
```

Inspect the matrix:

```r
dim(pseudobulk_counts)
```

```r
pseudobulk_counts[1:5, 1:5]
```

Rows represent genes.

Columns represent biological samples.

### Step 8: Check the count matrix

```r
summary(as.numeric(pseudobulk_counts))
```

Confirm that the values are non-negative count values.

### Important

`AggregateExpression()` performs aggregation of counts.

Do not use a scaled or integrated assay as the input for count-based pseudobulk differential expression.

Seurat versions and assay structures can differ. Check the assay and layer containing raw counts before aggregation.

---

## 8. Preparing sample metadata

The pseudobulk count matrix and sample metadata must have matching sample identifiers.

### Example metadata

```r
sample_metadata <- data.frame(
    sample_id = c(
        "Control_1",
        "Control_2",
        "Control_3",
        "Treatment_1",
        "Treatment_2",
        "Treatment_3"
    ),
    condition = c(
        "Control",
        "Control",
        "Control",
        "Treatment",
        "Treatment",
        "Treatment"
    )
)
```

Set sample identifiers as row names:

```r
rownames(sample_metadata) <- sample_metadata$sample_id
```

Check the relationship between count columns and metadata rows:

```r
all(
    colnames(pseudobulk_counts) %in%
    rownames(sample_metadata)
)
```

Reorder metadata to match the count matrix:

```r
sample_metadata <- sample_metadata[
    colnames(pseudobulk_counts),
    ,
    drop = FALSE
]
```

Confirm exact matching:

```r
identical(
    colnames(pseudobulk_counts),
    rownames(sample_metadata)
)
```

The result should be `TRUE`.

### Important

Never assume that count-matrix columns and metadata rows are already in the same order.

Incorrect sample matching can invalidate the differential-expression analysis.

---

## 9. Differential expression using DESeq2

DESeq2 is a widely used Bioconductor package for differential expression analysis of count data.

It models count variation using a negative binomial distribution.

### Step 1: Install DESeq2

If DESeq2 is not installed:

```r
if (!requireNamespace(
    "BiocManager",
    quietly = TRUE
)) {
    install.packages("BiocManager")
}

BiocManager::install("DESeq2")
```

### Step 2: Load the package

```r
library(DESeq2)
```

### Step 3: Prepare the condition variable

```r
sample_metadata$condition <- factor(
    sample_metadata$condition,
    levels = c(
        "Control",
        "Treatment"
    )
)
```

The first level is the reference condition in this example.

### Step 4: Create the DESeq2 dataset

```r
dds <- DESeqDataSetFromMatrix(
    countData = round(pseudobulk_counts),
    colData = sample_metadata,
    design = ~ condition
)
```

For an appropriate raw-count matrix, rounding should not be needed. It is included here as a defensive step for matrices represented numerically. Do not use it to convert normalised expression values into counts.

### Step 5: Filter low-count genes

Genes with extremely low counts across all samples provide little information for differential-expression testing.

```r
keep_genes <- rowSums(
    counts(dds) >= 10
) >= 2

dds <- dds[keep_genes, ]
```

This example retains genes with at least 10 counts in at least two samples.

The filtering rule should be adapted to the study's sample size and experimental design.

### Step 6: Run differential expression

```r
dds <- DESeq(dds)
```

DESeq2 performs:

- Size-factor estimation.
- Dispersion estimation.
- Model fitting.
- Statistical testing.

### Step 7: Extract results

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

This specifies:

```text
Treatment versus Control
```

Positive log2 fold changes indicate higher estimated expression in Treatment.

Negative log2 fold changes indicate lower estimated expression in Treatment.

### Step 8: Convert results into a data frame

```r
res_df <- as.data.frame(res)
```

```r
head(res_df)
```

Common output columns:

| Column | Meaning |
|---|---|
| baseMean | Average normalised count across samples |
| log2FoldChange | Estimated log2 fold change |
| lfcSE | Standard error of the log2 fold change |
| stat | Test statistic |
| pvalue | Raw p-value |
| padj | Adjusted p-value |

### Step 9: Identify significant genes

```r
significant_genes <- subset(
    res_df,
    !is.na(padj) & padj < 0.05
)
```

### Step 10: Save the results

```r
write.csv(
    res_df,
    "fibroblast_pseudobulk_DESeq2_results.csv"
)
```

Save the significant genes separately if needed:

```r
write.csv(
    significant_genes,
    "fibroblast_pseudobulk_significant_genes.csv"
)
```

---

## 10. Adding covariates to the DESeq2 model

Biological datasets may contain additional variables that influence gene expression.

Examples include:

- Batch.
- Sex.
- Age.
- Genotype.
- Time point.
- Experimental processing group.

If a variable is relevant and the experimental design allows it to be estimated, it may be included in the model.

### Example: condition and batch

```r
design(dds) <- ~ batch + condition
```

Then run:

```r
dds <- DESeq(dds)
```

The condition effect is estimated while accounting for the batch term in the specified model.

### Important considerations

- Covariates must be present in the sample metadata.
- Their values must be matched correctly to count-matrix columns.
- The model must be supported by the experimental design.
- Perfect confounding between batch and condition prevents their independent effects from being estimated.
- Do not add unnecessary variables simply because they are available.

### Example of confounding

If all control samples were processed in Batch_1 and all treatment samples in Batch_2, batch and condition are completely confounded.

A statistical model cannot reliably distinguish the treatment effect from the batch effect using this design alone.

---

## 11. Pseudobulk analysis using Scanpy and AnnData

Scanpy provides `sc.get.aggregate()` for aggregating expression values by groups.

The example below assumes that:

- `adata` contains the annotated cells.
- `sample_id` identifies biological samples.
- `condition` identifies experimental conditions.
- `cell_type` contains cell-type annotations.
- Raw counts are stored in `adata.layers["counts"]`.

### Step 1: Inspect metadata

```python
print(adata.obs.head())
```

### Step 2: Check sample distribution

```python
print(
    adata.obs["sample_id"].value_counts()
)
```

### Step 3: Check cell types

```python
print(
    adata.obs["cell_type"].value_counts()
)
```

### Step 4: Select fibroblasts

```python
fibroblasts = adata[
    adata.obs["cell_type"] == "Fibroblasts"
].copy()
```

### Step 5: Confirm raw counts are available

```python
print(fibroblasts.layers.keys())
```

If the raw count layer is available:

```python
print(
    fibroblasts.layers["counts"].shape
)
```

If raw counts are stored in `adata.X` instead, verify that `adata.X` really contains raw counts before using it.

Do not assume that `adata.raw` automatically contains raw unnormalised counts.

### Step 6: Aggregate by biological sample

```python
import scanpy as sc

pb = sc.get.aggregate(
    fibroblasts,
    by="sample_id",
    func="sum",
    layer="counts"
)
```

The output contains aggregated expression values for each sample.

### Step 7: Inspect the result

```python
print(pb)
```

Check the aggregated matrix:

```python
print(pb.layers["sum"].shape)
```

In the returned aggregate object, the summed values are stored in the `sum` layer.

### Step 8: Prepare a pseudobulk count matrix

```python
import pandas as pd

pseudobulk_counts = pd.DataFrame(
    pb.layers["sum"],
    index=pb.var_names,
    columns=pb.obs_names
)
```

Inspect:

```python
print(pseudobulk_counts.head())
```

Rows represent genes.

Columns represent biological samples.

### Step 9: Prepare sample metadata

```python
sample_metadata = (
    fibroblasts.obs[
        ["sample_id", "condition"]
    ]
    .drop_duplicates()
    .set_index("sample_id")
)
```

Check sample identifiers:

```python
print(sample_metadata)
```

Reorder the metadata:

```python
sample_metadata = sample_metadata.loc[
    pseudobulk_counts.columns
]
```

Confirm matching:

```python
assert (
    sample_metadata.index.tolist()
    == pseudobulk_counts.columns.tolist()
)
```

### Important

The `by` argument determines the aggregation groups.

If the dataset contains multiple cell types, select the required cell type first or aggregate using both sample and cell type.

Do not combine all cell types into a single pseudobulk profile when the objective is cell-type-specific differential expression.

---

## 12. Exporting Scanpy pseudobulk data for DESeq2

A convenient approach is to export the aggregated count matrix and sample metadata for analysis in R.

### Export counts

```python
pseudobulk_counts.to_csv(
    "fibroblast_pseudobulk_counts.csv"
)
```

### Export metadata

```python
sample_metadata.to_csv(
    "fibroblast_pseudobulk_metadata.csv"
)
```

The files can then be imported into R.

### Import in R

```r
counts <- read.csv(
    "fibroblast_pseudobulk_counts.csv",
    row.names = 1,
    check.names = FALSE
)

metadata <- read.csv(
    "fibroblast_pseudobulk_metadata.csv",
    row.names = 1
)
```

Check sample matching:

```r
identical(
    colnames(counts),
    rownames(metadata)
)
```

Reorder metadata if necessary:

```r
metadata <- metadata[
    colnames(counts),
    ,
    drop = FALSE
]
```

Continue with the DESeq2 workflow described earlier.

### Important

The exported matrix must contain raw aggregated gene counts.

Do not export normalised, log-transformed or scaled values and use them as DESeq2 count input.

---

## 13. Analysing multiple cell types

Pseudobulk analysis is generally performed separately for each cell type when the objective is to identify cell-type-specific condition effects.

### Example

Suppose the dataset contains:

- Fibroblasts.
- Epithelial cells.
- Endothelial cells.
- Immune cells.

The workflow is:

```text
Annotated single-cell dataset
          |
          v
       Fibroblasts
          |
          v
 Aggregate by sample
          |
          v
 Pseudobulk DE analysis
          |
          v
 Fibroblast DE results


Annotated single-cell dataset
          |
          v
      Epithelial cells
          |
          v
 Aggregate by sample
          |
          v
 Pseudobulk DE analysis
          |
          v
 Epithelial DE results
```

Repeat the same process for the other populations.

### Organising results

| Cell type | Output file |
|---|---|
| Fibroblasts | fibroblast_DE_results.csv |
| Epithelial cells | epithelial_DE_results.csv |
| Endothelial cells | endothelial_DE_results.csv |
| Immune cells | immune_DE_results.csv |

### Important

If multiple cell types are tested separately, the analysis involves multiple sets of hypotheses.

Consider how multiple-testing correction is handled across the complete analysis.

Within each cell type, DESeq2 adjusts p-values across genes tested in that analysis. If the scientific question involves discoveries across all cell types, an additional strategy for controlling the overall false discovery rate may be needed.

---

## 14. Interpreting pseudobulk results

Pseudobulk results are interpreted similarly to bulk RNA-seq differential-expression results.

### Important columns

| Column | Interpretation |
|---|---|
| baseMean | Average normalised expression |
| log2FoldChange | Direction and magnitude of change |
| lfcSE | Uncertainty in the fold-change estimate |
| pvalue | Raw statistical p-value |
| padj | Adjusted p-value |

### Example

The following values are hypothetical:

| Gene | log2FC | Adjusted p-value | Interpretation |
|---|---:|---:|---|
| Gene_A | +2.0 | 0.001 | Higher in treatment |
| Gene_B | -1.5 | 0.003 | Lower in treatment |
| Gene_C | +0.2 | 0.75 | No strong statistical evidence |
| Gene_D | -2.2 | 0.0004 | Lower in treatment |

### Questions to consider

1. Which genes show higher expression in treatment?
2. Which genes show lower expression?
3. Which genes pass the adjusted p-value threshold?
4. Are the estimated effects large enough to be biologically interesting?
5. Are the findings consistent across biological samples?
6. Are any covariates likely to influence the results?

### Biological interpretation

For example, if fibroblasts show changes in extracellular matrix-related genes, this may suggest an altered matrix-associated transcriptional programme.

However, individual genes should be interpreted in the context of the complete dataset and relevant biological literature.

Do not assume that every significant gene represents a direct treatment target or causal mechanism.

---

## 15. Visualising pseudobulk results

### 15.1 Volcano plot

A volcano plot displays log2 fold change against statistical significance.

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
        title = "Fibroblast pseudobulk differential expression"
    )
```

### 15.2 Heatmap

A heatmap can display normalised expression patterns for selected genes across pseudobulk samples.

DESeq2 provides variance-stabilising transformation:

```r
vsd <- vst(
    dds,
    blind = FALSE
)
```

Select significant genes:

```r
top_genes <- rownames(
    significant_genes
)[1:min(20, nrow(significant_genes))]
```

Generate a heatmap:

```r
library(pheatmap)

if (length(top_genes) > 0) {
    pheatmap(
        assay(vsd)[top_genes, , drop = FALSE],
        scale = "row"
    )
}
```

The heatmap displays transformed expression values, not raw counts.

### 15.3 Sample-level expression plots

Plot normalised expression for selected genes across samples.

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
    theme_classic() +
    labs(
        x = "Condition",
        y = "Normalised count",
        title = "COL1A1 expression"
    )
```

This helps assess sample-to-sample variation rather than displaying only an average across all cells.

---

## 16. Special experimental designs

Not every experiment has a simple control-versus-treatment structure.

### 16.1 Paired samples

Example:

- The same subjects are sampled before treatment.
- The same subjects are sampled after treatment.

If the samples are paired, include subject identity in the model.

Example:

```r
design(dds) <- ~ subject + condition
```

This example assumes that the pairing is valid and that the design matrix is estimable.

### 16.2 Multiple conditions

Example:

- Control.
- Low dose.
- High dose.

A model can include all condition levels:

```r
design(dds) <- ~ condition
```

Specific contrasts can then be extracted:

```r
res_high_vs_control <- results(
    dds,
    contrast = c(
        "condition",
        "High",
        "Control"
    )
)
```

### 16.3 Multiple time points

Example:

- Day 0.
- Day 3.
- Day 7.
- Day 14.

A simple condition factor can estimate selected differences.

However, when time-course patterns or interactions are important, a more appropriate model may be needed.

### 16.4 Batch effects

If samples were processed in different batches, batch may be included as a covariate when it is not confounded with the condition.

```r
design(dds) <- ~ batch + condition
```

### Important

The experimental design determines the statistical model.

Do not copy a formula from another study without checking whether it matches the actual sample structure.

---

## 17. Limitations of pseudobulk analysis

Pseudobulk is powerful, but it has limitations.

### 17.1 Cell numbers differ between samples

Some samples may contain many more cells of a particular type than others.

This can affect the precision of aggregated measurements.

Review cell numbers for every sample and cell type.

### 17.2 Rare cell populations

A rare population may contain too few cells in some samples to produce reliable pseudobulk profiles.

Such samples may need to be excluded according to predefined quality criteria.

### 17.3 Loss of cell-level heterogeneity

Aggregation combines cells within each sample and cell type.

This reduces the ability to study variation between individual cells.

### 17.4 Small biological sample size

Pseudobulk analysis cannot create biological replication that the experiment did not collect.

A study with one sample per condition remains poorly replicated.

### 17.5 Confounding

Pseudobulk analysis cannot automatically resolve confounding between experimental conditions and technical variables.

### 17.6 Cell-type annotation errors

Incorrect cell-type annotations can lead to inappropriate aggregation.

Review annotation quality before performing pseudobulk analysis.

### 17.7 Composition changes within a cell type

A broad cell-type label may contain several subpopulations.

A change in the proportion of those subpopulations can influence the aggregated expression profile.

Consider whether more refined cell-state or subtype analysis is necessary.

---

## 18. Pseudobulk versus other differential-expression approaches

| Method | Main approach | Important consideration |
|---|---|---|
| Cell-level Wilcoxon test | Compares individual cells | Does not automatically account for sample-level correlation |
| Pseudobulk DESeq2 | Aggregates counts by sample and cell type | Uses biological samples as replicates |
| Pseudobulk edgeR | Aggregates counts and uses edgeR | Supports sample-level count modelling |
| Pseudobulk limma-voom | Aggregates counts and models transformed expression | Supports sample-level designs |
| Mixed-effects models | Models cells while accounting for sample structure | Requires appropriate model specification |

### Common tools

- DESeq2.
- edgeR.
- limma-voom.
- muscat.
- dreamlet.

Different methods have different assumptions and strengths.

The choice should reflect the study design, sample size, biological question and data structure.

---

## 19. Practical exercise

Use the annotated single-cell dataset from the previous chapters.

### Part A: Check the experimental design

Identify:

- Number of biological samples.
- Number of conditions.
- Number of cells per sample.
- Cell-type annotations.
- Available covariates.

### Part B: Select a cell type

Choose fibroblasts or another sufficiently represented population.

### Part C: Aggregate raw counts

Use Seurat `AggregateExpression()` or Scanpy `sc.get.aggregate()`.

Aggregate counts by biological sample.

### Part D: Prepare the metadata

Create a sample-level metadata table containing:

- Sample ID.
- Condition.
- Relevant covariates.

Verify that metadata rows match count-matrix columns.

### Part E: Run DESeq2

1. Create a DESeqDataSet.
2. Filter low-count genes.
3. Specify the experimental design.
4. Run `DESeq()`.
5. Extract the required contrast.
6. Apply adjusted p-value filtering.

### Part F: Visualise results

Generate:

- Volcano plot.
- Heatmap.
- Sample-level expression plot.

### Part G: Interpret results

Identify:

- Higher-expression genes.
- Lower-expression genes.
- Genes without strong statistical evidence.
- Potential biological pathways.

### Part H: Compare with cell-level results

If an exploratory cell-level analysis was performed in Chapter 07, compare the results.

Ask:

- Are the same genes identified?
- Do the p-values differ?
- Are fold-change directions consistent?
- Are some cell-level findings unsupported by the pseudobulk analysis?

Do not expect the two methods to produce identical results.

### Part I: Save outputs

```text
Pseudobulk_Analysis/
|
|-- Counts/
|   |-- fibroblast_pseudobulk_counts.csv
|
|-- Metadata/
|   |-- fibroblast_pseudobulk_metadata.csv
|
|-- Results/
|   |-- fibroblast_pseudobulk_DESeq2_results.csv
|   |-- fibroblast_significant_genes.csv
|
|-- Figures/
|   |-- fibroblast_volcano_plot.png
|   |-- fibroblast_heatmap.png
|
|-- Reports/
    |-- pseudobulk_analysis_summary.md
```

---

## 20. Recommended reporting format

For each pseudobulk analysis, report:

| Field | Description |
|---|---|
| Cell type | Population analysed |
| Biological samples | Number of independent samples |
| Conditions | Groups compared |
| Cells per sample | Number of cells contributing to aggregation |
| Aggregation method | Sum of raw gene counts |
| Statistical method | DESeq2, edgeR or another method |
| Model design | Formula used |
| Reference condition | Comparison baseline |
| Adjusted p-value threshold | Statistical criterion |
| Significant genes | Number identified |
| Limitations | Relevant experimental and technical constraints |

Also document:

- Software and package versions.
- Gene filtering criteria.
- Whether covariates were included.
- How missing or low-cell-count samples were handled.
- How multiple testing was corrected.

---

## 21. Self-assessment questions

1. What is pseudobulk analysis?
2. Why are biological replicates important in single-cell RNA-seq?
3. What is pseudoreplication?
4. How does pseudobulk aggregation work?
5. What is the difference between cell-level and sample-level expression data?
6. Why should raw counts be used for aggregation?
7. Why are sample metadata and count-matrix columns required to match?
8. What is DESeq2?
9. Which statistical distribution does DESeq2 use to model counts?
10. What does a positive log2 fold change indicate?
11. What is the purpose of filtering low-count genes?
12. Why might batch be included in a statistical model?
13. Why can perfect confounding between batch and condition be problematic?
14. What is the limitation of pseudobulk analysis for rare cell populations?
15. Why can pseudobulk analysis not replace good experimental replication?

---

## 22. Key points to remember

- Pseudobulk analysis aggregates gene counts from cells belonging to the same biological sample and cell type.
- Biological samples, not individual cells, are the replicates for sample-level condition comparisons.
- Pseudoreplication can produce misleading statistical significance.
- Raw gene counts should be used for aggregation.
- Sample metadata must match the count matrix exactly.
- DESeq2 models count data using a negative binomial distribution.
- Log2 fold change describes the direction and magnitude of expression differences.
- Adjusted p-values account for multiple testing.
- Covariates should be included only when supported by the experimental design.
- Pseudobulk aggregation reduces cell-level heterogeneity.
- Rare populations and low cell recovery can limit the analysis.
- The experimental design determines the appropriate statistical model.

---

## 23. References and further reading

1. Squair JW et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications*.
   https://doi.org/10.1038/s41467-021-25960-2

2. Zimmerman KD, Espeland MA, Langefeld CD. (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nature Communications*.
   https://doi.org/10.1038/s41467-021-21038-1

3. Crowell HL et al. (2020). Muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. *Nature Communications*.
   https://doi.org/10.1038/s41467-020-19894-4

4. DESeq2 documentation:
   https://bioconductor.org/packages/DESeq2/

5. Seurat AggregateExpression documentation:
   https://satijalab.org/seurat/reference/aggregateexpression

6. Scanpy aggregate documentation:
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.get.aggregate.html

7. edgeR documentation:
   https://bioconductor.org/packages/edgeR/

8. muscat documentation:
   https://bioconductor.org/packages/muscat/

9. dreamlet documentation:
   https://bioconductor.org/packages/dreamlet/
