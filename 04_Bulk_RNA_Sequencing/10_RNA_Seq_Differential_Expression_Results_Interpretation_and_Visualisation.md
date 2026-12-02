
# 10. RNA-seq Differential Expression Results: Interpretation and Visualisation

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the structure of a DESeq2 differential expression results table.
- Interpret log2 fold change and adjusted p-values correctly.
- Distinguish statistical significance from biological importance.
- Identify upregulated and downregulated genes.
- Examine sample-level expression patterns.
- Interpret PCA, MA plots, volcano plots and heatmaps.
- Visualise individual gene expression across samples.
- Annotate gene identifiers with gene symbols.
- Prioritise candidate genes for further investigation.
- Export publication-ready figures and result tables.
- Prepare a clear summary of RNA-seq differential expression findings.

---

## 2. From differential expression analysis to biological interpretation

In Chapter 09, we used DESeq2 to identify genes with differences in expression between experimental conditions.

The output is a differential expression results table.

However, obtaining a list of significant genes is only the beginning.

We need to investigate:

1. How many genes show differential expression?
2. Which genes are upregulated?
3. Which genes are downregulated?
4. How large are the estimated expression changes?
5. Are the results consistent across biological replicates?
6. Do the results show any unusual sample patterns?
7. Which genes are biologically relevant to the research question?
8. Can the findings be supported by independent evidence?

The objective is to move from a statistical results table towards a biologically meaningful interpretation.

### Overall workflow

```text
DESeq2 results
      |
      v
Inspect the results table
      |
      v
Summarise significant genes
      |
      v
Identify upregulated and downregulated genes
      |
      v
Examine sample-level patterns
      |
      v
Generate visualisations
      |
      v
Annotate gene identifiers
      |
      v
Prioritise candidate genes
      |
      v
Prepare figures and result tables
      |
      v
Biological interpretation
```

---

## 3. Understanding the differential expression results table

The DESeq2 results table contains the estimated expression changes and statistical results for each gene.

Example:

| Gene ID | baseMean | log2FoldChange | pvalue | padj |
|---|---:|---:|---:|---:|
| Gene_A | 450 | 2.1 | 0.00001 | 0.0003 |
| Gene_B | 300 | -1.5 | 0.0002 | 0.003 |
| Gene_C | 150 | 0.3 | 0.08 | 0.21 |
| Gene_D | 80 | -2.0 | 0.002 | 0.015 |

The values are illustrative.

### Important columns

| Column | Interpretation |
|---|---|
| `baseMean` | Average normalised expression across samples |
| `log2FoldChange` | Estimated expression change between conditions |
| `lfcSE` | Standard error of the log2 fold change |
| `stat` | Statistical test statistic |
| `pvalue` | Unadjusted p-value |
| `padj` | Adjusted p-value after multiple testing correction |

### Understanding the comparison direction

Suppose the contrast is:

```r
contrast = c("Condition", "Treated", "Control")
```

The results describe:

```text
Treated versus Control
```

Therefore:

- Positive log2 fold change = higher expression in Treated.
- Negative log2 fold change = lower expression in Treated.
- Log2 fold change near zero = little estimated difference.

Always check the comparison direction before interpreting the results.

---

## 4. Statistical significance versus biological importance

A statistically significant gene is not automatically the most biologically important gene.

These are related but different concepts.

### Statistical significance

Statistical significance describes the evidence for an expression difference under the statistical model.

A commonly used threshold is:

```text
padj < 0.05
```

### Biological importance

Biological importance considers whether the observed expression change is meaningful in the context of the biological question.

Consider two examples:

| Gene | log2FC | Adjusted p-value | Possible interpretation |
|---|---:|---:|---|
| Gene_A | 0.2 | 0.0001 | Small but statistically significant change |
| Gene_B | 2.5 | 0.03 | Large estimated change with statistical support |

Gene_A has stronger statistical evidence, while Gene_B has a larger estimated expression change.

Neither result should be interpreted without considering:

- Gene function.
- Experimental design.
- Biological variability.
- Expression level.
- Replicate consistency.
- Independent supporting evidence.

### Important

Do not select genes based only on the smallest adjusted p-values.

Consider statistical evidence, effect size and biological relevance together.

---

## 5. Summarising differential expression results

Start by loading the results from Chapter 09.

```r
res_df <- read.csv(
    "results/differential_expression/DESeq2_all_results.csv",
    row.names = 1
)
```

Inspect the table:

```r
head(res_df)
```

Check its dimensions:

```r
dim(res_df)
```

Check the column names:

```r
colnames(res_df)
```

### Count significant genes

```r
significant_genes <- subset(
    res_df,
    !is.na(padj) & padj < 0.05
)

nrow(significant_genes)
```

### Count upregulated genes

```r
upregulated_genes <- subset(
    res_df,
    !is.na(padj) &
    padj < 0.05 &
    log2FoldChange > 0
)

nrow(upregulated_genes)
```

### Count downregulated genes

```r
downregulated_genes <- subset(
    res_df,
    !is.na(padj) &
    padj < 0.05 &
    log2FoldChange < 0
)

nrow(downregulated_genes)
```

### Create a summary table

```r
dge_summary <- data.frame(
    Category = c(
        "Total genes tested",
        "Significant genes",
        "Upregulated genes",
        "Downregulated genes"
    ),

    Number = c(
        nrow(res_df),
        nrow(significant_genes),
        nrow(upregulated_genes),
        nrow(downregulated_genes)
    )
)

dge_summary
```

Save the summary:

```r
write.csv(
    dge_summary,
    "results/differential_expression/DGE_summary.csv",
    row.names = FALSE
)
```

### Important

Genes with missing adjusted p-values should not automatically be treated as statistically significant or as having a measured non-significant result.

DESeq2 can produce missing values because of zero counts, outlier handling or independent filtering.

---

## 6. Ranking genes by statistical evidence

It is often useful to rank genes according to their adjusted p-values.

```r
res_ordered <- res_df[
    order(res_df$padj, na.last = NA),
]
```

Inspect the top 10 genes:

```r
head(res_ordered, 10)
```

Extract the top 20:

```r
top20_genes <- head(res_ordered, 20)
```

Save the table:

```r
write.csv(
    top20_genes,
    "results/differential_expression/Top20_genes.csv"
)
```

### Ranking by effect size

We may also examine genes with large absolute log2 fold changes.

```r
res_ordered_lfc <- res_df[
    order(
        abs(res_df$log2FoldChange),
        decreasing = TRUE,
        na.last = NA
    ),
]
```

Inspect:

```r
head(res_ordered_lfc, 20)
```

### Important distinction

Ranking by adjusted p-value and ranking by absolute fold change answer different questions.

- Adjusted p-value ranking prioritises statistical evidence.
- Fold-change ranking prioritises estimated effect size.

A gene with a large fold change may have considerable uncertainty.

Use both measures when prioritising candidate genes.

---

## 7. Interpreting a volcano plot

A volcano plot displays the relationship between expression change and statistical significance.

The axes are generally:

- X-axis: log2 fold change.
- Y-axis: negative log10 adjusted p-value.

The plot helps identify genes that show both a substantial expression change and statistical evidence.

### Example using EnhancedVolcano

Load the package:

```r
library(EnhancedVolcano)
```

If it is not installed:

```r
BiocManager::install("EnhancedVolcano")
```

Create the plot:

```r
EnhancedVolcano(
    res_df,
    lab = rownames(res_df),
    x = "log2FoldChange",
    y = "padj",
    pCutoff = 0.05,
    FCcutoff = 1,
    title = "Treated versus Control",
    subtitle = "Differential gene expression",
    xlab = bquote(Log[2] ~ "fold change"),
    ylab = bquote(-Log[10] ~ "adjusted p-value")
)
```

### Understanding the volcano plot

| Plot position | Interpretation |
|---|---|
| Right side | Positive log2 fold change |
| Left side | Negative log2 fold change |
| Higher points | Smaller adjusted p-values |
| Near the centre | Smaller expression changes |
| Points passing selected thresholds | Meet the chosen statistical and fold-change cut-offs |

### Important

The fold-change and adjusted p-value thresholds are analysis choices.

For example:

```r
pCutoff = 0.05
FCcutoff = 1
```

means the plot highlights genes with:

- Adjusted p-value below 0.05.
- Absolute log2 fold change greater than 1.

These thresholds should be justified by the research question.

### Label selected genes

Labelling every gene can make the plot difficult to read.

Instead, label selected genes:

```r
selected_genes <- c(
    "Gene_A",
    "Gene_B",
    "Gene_C"
)
```

Use the selected identifiers as labels:

```r
EnhancedVolcano(
    res_df,
    lab = rownames(res_df),
    selectLab = selected_genes,
    x = "log2FoldChange",
    y = "padj",
    pCutoff = 0.05,
    FCcutoff = 1,
    title = "Treated versus Control"
)
```

Replace the example gene identifiers with actual identifiers from the results table.

### Save the volcano plot

```r
pdf(
    "results/differential_expression/Volcano_plot.pdf",
    width = 8,
    height = 7
)

EnhancedVolcano(
    res_df,
    lab = rownames(res_df),
    x = "log2FoldChange",
    y = "padj",
    pCutoff = 0.05,
    FCcutoff = 1,
    title = "Treated versus Control"
)

dev.off()
```

---

## 8. Interpreting an MA plot

An MA plot displays the relationship between average expression and estimated fold change.

The axes are:

- X-axis: average normalised expression.
- Y-axis: log2 fold change.

Generate the plot using the DESeq2 results object:

```r
plotMA(
    res,
    ylim = c(-5, 5)
)
```

If the results object is not available in the current R session, load the saved DESeq2 object:

```r
dds <- readRDS(
    "results/differential_expression/DESeq2_object.rds"
)

res <- results(
    dds,
    contrast = c("Condition", "Treated", "Control")
)
```

### Interpretation

- Points above zero indicate positive estimated fold changes.
- Points below zero indicate negative estimated fold changes.
- Points close to zero show smaller estimated changes.
- The horizontal position represents average expression.

The MA plot helps identify whether very low-expression genes show unusually large or variable fold changes.

### Use shrunken fold changes

For visualising more stable effect-size estimates, use shrunken log2 fold changes when appropriate.

For example:

```r
plotMA(
    res_shrunk,
    ylim = c(-5, 5)
)
```

The `res_shrunk` object should be generated using the appropriate `lfcShrink()` procedure from Chapter 09.

---

## 9. Understanding PCA and sample relationships

Principal component analysis (PCA) is an exploratory method used to examine similarities and differences between samples.

In RNA-seq analysis, PCA is commonly performed using transformed expression values.

### Why use PCA?

PCA can help identify:

- Whether samples cluster according to experimental condition.
- Whether biological replicates show similar expression patterns.
- Whether an unexpected sample is separated from the others.
- Whether batch or other variables may influence the data.

### Generate a variance-stabilised expression object

Load the saved DESeq2 object:

```r
dds <- readRDS(
    "results/differential_expression/DESeq2_object.rds"
)
```

Apply the variance-stabilising transformation:

```r
vsd <- vst(
    dds,
    blind = FALSE
)
```

Generate the PCA plot:

```r
plotPCA(
    vsd,
    intgroup = "Condition"
)
```

### Understanding the PCA plot

- Each point represents one sample.
- Samples close together have more similar expression profiles in the transformed data.
- Samples separated from each other have more distinct expression profiles.
- PC1 represents the greatest proportion of variation captured by the first principal component.
- PC2 represents the next greatest proportion of variation, subject to being orthogonal to PC1.

### What should you look for?

**Pattern 1: Biological replicates cluster together**

This may indicate consistency within experimental groups.

**Pattern 2: Control and treated samples separate**

This may indicate that the experimental condition contributes to variation in gene expression.

**Pattern 3: One sample is separated from all other samples**

Investigate sample quality, metadata, library preparation, sequencing and other possible sources of variation.

**Pattern 4: Samples cluster by batch rather than condition**

This suggests that batch may be an important source of variation.

### Important

PCA is an exploratory visualisation.

It does not prove that the treatment caused the observed differences, and it does not replace gene-level statistical testing.

---

## 10. Creating a heatmap of selected genes

A heatmap displays expression patterns across multiple genes and samples.

It is useful for examining whether selected genes show similar expression patterns across experimental conditions.

### Step 1: Load the package

```r
library(pheatmap)
```

Install it if necessary:

```r
install.packages("pheatmap")
```

### Step 2: Load the DESeq2 object

```r
dds <- readRDS(
    "results/differential_expression/DESeq2_object.rds"
)
```

### Step 3: Generate transformed expression values

```r
vsd <- vst(
    dds,
    blind = FALSE
)
```

### Step 4: Identify the top significant genes

```r
res <- results(
    dds,
    contrast = c("Condition", "Treated", "Control")
)

res_df <- as.data.frame(res)

res_ordered <- res_df[
    order(res_df$padj, na.last = NA),
]

top_genes <- rownames(res_ordered)[
    seq_len(min(30, nrow(res_ordered)))
]
```

### Step 5: Extract the expression matrix

```r
mat <- assay(vsd)[
    top_genes,
    ,
    drop = FALSE
]
```

### Step 6: Scale expression values across genes

```r
mat_scaled <- t(
    scale(
        t(mat)
    )
)
```

Row scaling converts each gene's expression values into a standardised scale.

This makes it easier to compare expression patterns across samples.

### Step 7: Create sample annotations

```r
annotation_col <- as.data.frame(
    colData(dds)[, "Condition", drop = FALSE]
)
```

### Step 8: Generate the heatmap

```r
pheatmap(
    mat_scaled,
    annotation_col = annotation_col,
    show_rownames = TRUE,
    show_colnames = TRUE,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    main = "Top Differentially Expressed Genes"
)
```

### Interpretation

The heatmap can show:

- Genes with higher relative expression in one group.
- Genes with lower relative expression in one group.
- Groups of genes with similar expression patterns.
- Similarities and differences between samples.

### Important

A row-scaled heatmap displays relative expression patterns for each gene.

It does not display absolute expression levels.

Do not use the row-scaled values as input for differential expression testing.

---

## 11. Visualising individual gene expression

A differential expression table can identify genes with statistically supported changes.

However, it is useful to inspect the expression of individual genes across all biological replicates.

This helps determine whether the observed difference is consistent across samples.

### Example: Plot one gene

First, identify a gene from the results table.

```r
head(res_ordered)
```

Select a gene identifier:

```r
gene_id <- "Gene_A"
```

Replace `Gene_A` with a real gene identifier from your dataset.

Extract transformed expression values:

```r
gene_expression <- plotCounts(
    dds,
    gene = gene_id,
    intgroup = "Condition",
    returnData = TRUE
)
```

Inspect the values:

```r
head(gene_expression)
```

Generate a plot:

```r
library(ggplot2)

ggplot(
    gene_expression,
    aes(
        x = Condition,
        y = count
    )
) +
    geom_point(
        size = 3,
        position = position_jitter(width = 0.1)
    ) +
    scale_y_log10() +
    theme_classic() +
    labs(
        title = gene_id,
        x = "Condition",
        y = "Normalised count (log scale)"
    )
```

### Why inspect individual samples?

Consider two possible patterns:

**Pattern A: Consistent response**

Most treated samples show higher expression than the control samples.

**Pattern B: Inconsistent response**

Only one treated sample shows a very high expression value, while the remaining treated samples resemble controls.

Both patterns may produce an estimated expression difference, but the biological interpretation is different.

Always inspect replicate-level patterns before prioritising a gene.

---

## 12. Annotating gene identifiers

Gene-counting tools commonly produce stable gene identifiers.

Examples include:

- Ensembl gene IDs.
- Entrez Gene IDs.
- Gene symbols.

Gene identifiers can be difficult to interpret without annotation.

### Why annotate genes?

Gene annotation helps connect the statistical results to known biological information.

It can provide:

- Gene symbols.
- Gene names.
- Entrez identifiers.
- Gene descriptions.
- Chromosomal information.
- Functional annotations.

### Important: Use the correct organism

The annotation database must match the organism used in the experiment.

Examples:

| Organism | Common annotation package |
|---|---|
| Human | `org.Hs.eg.db` |
| Mouse | `org.Mm.eg.db` |
| Rat | `org.Rn.eg.db` |

Use the appropriate package for your organism.

### Example: Human Ensembl identifiers

Install the annotation packages:

```r
BiocManager::install("AnnotationDbi")
BiocManager::install("org.Hs.eg.db")
```

Load them:

```r
library(AnnotationDbi)
library(org.Hs.eg.db)
```

Check the gene identifiers:

```r
head(rownames(res_df))
```

If they are Ensembl identifiers, remove version suffixes where present.

For example:

```text
ENSG00000141510.18
```

can be converted to:

```text
ENSG00000141510
```

Use:

```r
ensembl_ids <- sub(
    "\\.[0-9]+$",
    "",
    rownames(res_df)
)
```

Map Ensembl identifiers to gene symbols:

```r
gene_annotation <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = unique(ensembl_ids),
    keytype = "ENSEMBL",
    columns = c("SYMBOL", "GENENAME")
)
```

Inspect the annotation:

```r
head(gene_annotation)
```

### Add gene symbols to the results table

Prepare a table containing the original identifiers:

```r
res_df$ENSEMBL <- ensembl_ids
```

Merge the annotation:

```r
res_annotated <- merge(
    res_df,
    gene_annotation,
    by = "ENSEMBL",
    all.x = TRUE,
    sort = FALSE
)
```

Inspect the annotated results:

```r
head(res_annotated)
```

### Important annotation considerations

- Ensembl identifiers may contain version suffixes.
- Some identifiers may not have a current annotation.
- Multiple identifiers may map to the same gene symbol.
- Some identifiers may map to multiple annotation records.
- Gene symbols can change over time.
- Annotation databases are updated periodically.

Always retain the original stable gene identifiers in the results table.

Do not replace the original identifiers with gene symbols and discard the original information.

---

## 13. Prioritising candidate genes

After differential expression analysis and annotation, we can prioritise genes for further investigation.

A useful candidate-gene assessment considers several factors.

| Criterion | Question |
|---|---|
| Adjusted p-value | Is there statistical evidence for differential expression? |
| Log2 fold change | How large is the estimated expression change? |
| Average expression | Is the gene expressed at a measurable level? |
| Replicate consistency | Is the expression pattern consistent across samples? |
| Biological function | Is the gene relevant to the biological question? |
| Existing literature | Has the gene been associated with a related process? |
| Independent evidence | Is the finding supported by another dataset or experiment? |

### Example candidate-gene table

| Gene | log2FC | padj | Direction | Biological relevance |
|---|---:|---:|---|---|
| Gene_A | 2.1 | 0.001 | Upregulated | Requires investigation |
| Gene_B | -1.8 | 0.004 | Downregulated | Requires investigation |
| Gene_C | 0.4 | 0.02 | Upregulated | Requires investigation |

The example values are illustrative.

### Practical approach

1. Identify statistically supported genes.
2. Examine the direction and magnitude of expression change.
3. Inspect expression across biological replicates.
4. Annotate gene identifiers.
5. Review gene functions and relevant literature.
6. Prioritise genes that address the research question.
7. Record the evidence supporting each candidate.

### Important

A differential expression result indicates an association with the experimental condition.

It does not establish that a gene directly causes the observed biological phenotype.

Further experiments may be required to investigate causality.

---

## 14. Comparing multiple experimental contrasts

Some RNA-seq experiments contain more than two conditions.

For example:

```text
Control
Treatment_A
Treatment_B
```

Each comparison answers a different biological question.

Examples:

- Treatment_A versus Control.
- Treatment_B versus Control.
- Treatment_A versus Treatment_B.

Using the same DESeqDataSet, extract different contrasts:

```r
res_A_vs_Control <- results(
    dds,
    contrast = c("Condition", "Treatment_A", "Control")
)
```

```r
res_B_vs_Control <- results(
    dds,
    contrast = c("Condition", "Treatment_B", "Control")
)
```

```r
res_A_vs_B <- results(
    dds,
    contrast = c("Condition", "Treatment_A", "Treatment_B")
)
```

Each comparison produces a separate results table.

### Organise the outputs

```r
write.csv(
    as.data.frame(res_A_vs_Control),
    "results/differential_expression/Treatment_A_vs_Control.csv"
)

write.csv(
    as.data.frame(res_B_vs_Control),
    "results/differential_expression/Treatment_B_vs_Control.csv"
)

write.csv(
    as.data.frame(res_A_vs_B),
    "results/differential_expression/Treatment_A_vs_B.csv"
)
```

### Important

Do not assume that a gene significant in one comparison is significantly different in another comparison.

Each contrast tests a different hypothesis.

When analysing several contrasts, clearly document the comparisons and consider the broader multiple-testing strategy used for the study.

---

## 15. Exporting figures in suitable formats

Figures should be saved in formats appropriate for reports, presentations and publications.

Common formats include:

| Format | Typical use |
|---|---|
| PDF | Vector-based figures for reports and publications |
| PNG | General-purpose images and presentations |
| TIFF | Publication workflows that request raster images |
| SVG | Editable vector graphics in compatible software |

### Save a PCA plot

```r
pdf(
    "results/differential_expression/PCA_plot.pdf",
    width = 8,
    height = 6
)

plotPCA(
    vsd,
    intgroup = "Condition"
)

dev.off()
```

### Save a heatmap

```r
pdf(
    "results/differential_expression/Expression_heatmap.pdf",
    width = 9,
    height = 8
)

pheatmap(
    mat_scaled,
    annotation_col = annotation_col,
    main = "Top Differentially Expressed Genes"
)

dev.off()
```

### Save a plot using ggplot2

For plots created using ggplot2:

```r
p <- ggplot(
    gene_expression,
    aes(
        x = Condition,
        y = count
    )
) +
    geom_point(
        size = 3,
        position = position_jitter(width = 0.1)
    ) +
    scale_y_log10() +
    theme_classic()

ggsave(
    "results/differential_expression/Gene_expression.png",
    plot = p,
    width = 7,
    height = 5,
    dpi = 300
)
```

For publication figures, follow the journal's requirements for resolution, dimensions and file format.

---

## 16. Preparing a results table for reporting

A research report should contain a clear and traceable results table.

A useful table may include:

| Column | Description |
|---|---|
| Gene ID | Stable gene identifier |
| Gene symbol | Recognised gene symbol |
| baseMean | Average normalised expression |
| log2FoldChange | Estimated expression change |
| lfcSE | Standard error |
| pvalue | Unadjusted p-value |
| padj | Adjusted p-value |
| Direction | Upregulated or downregulated |

### Create a direction column

```r
res_annotated$Direction <- ifelse(
    is.na(res_annotated$padj),
    "Not assessed",
    ifelse(
        res_annotated$padj < 0.05 &
        res_annotated$log2FoldChange > 0,
        "Upregulated",
        ifelse(
            res_annotated$padj < 0.05 &
            res_annotated$log2FoldChange < 0,
            "Downregulated",
            "Not significant"
        )
    )
)
```

Save the annotated table:

```r
write.csv(
    res_annotated,
    "results/differential_expression/DESeq2_annotated_results.csv",
    row.names = FALSE
)
```

### Recommended reporting information

When reporting differential expression results, include:

- Organism and sample type.
- Experimental conditions.
- Number of biological replicates.
- Gene-counting method.
- Reference genome and annotation version.
- Statistical software and package version.
- Experimental design formula.
- Contrast used.
- Multiple-testing correction method.
- Adjusted p-value threshold.
- Fold-change threshold, if applied.
- Number of genes tested.
- Number of significant genes.
- Number of upregulated and downregulated genes.

This information makes the analysis easier to reproduce and evaluate.

---

## 17. Common interpretation mistakes

### Mistake 1: Treating every significant gene as biologically important

Statistical significance does not automatically establish biological importance.

Consider effect size, gene function and experimental evidence.

### Mistake 2: Ignoring the comparison direction

A positive log2 fold change means increased expression in the first condition specified in the contrast relative to the second.

Always document the contrast.

### Mistake 3: Interpreting p-values without multiple-testing correction

Thousands of genes may be tested simultaneously.

Use adjusted p-values for the usual false discovery rate-based interpretation.

### Mistake 4: Confusing fold change with log2 fold change

A log2 fold change of +2 represents a fourfold increase, not a twofold increase.

### Mistake 5: Ignoring biological replicates

A group-level difference may be influenced by one unusual sample.

Inspect individual sample expression patterns.

### Mistake 6: Assuming PCA separation proves differential expression

PCA describes overall variation between samples.

Gene-level statistical testing is still required.

### Mistake 7: Treating a heatmap as a statistical test

A heatmap displays expression patterns.

It does not independently establish statistical significance.

### Mistake 8: Assuming a gene's expression change proves causality

Differential expression identifies an association with the experimental condition.

Functional experiments are needed to investigate causal mechanisms.

### Mistake 9: Ignoring missing adjusted p-values

Investigate why values are missing before interpreting the results.

DESeq2 may assign missing values because of zero counts, outlier handling or independent filtering.

### Mistake 10: Selecting genes only because they have large fold changes

Large estimated changes may have substantial uncertainty.

Consider statistical support and replicate consistency.

---

## 18. Recommended project organisation

After completing Chapters 09 and 10, organise the results as follows:

```text
Bulk_RNA_Seq/
│
├── data/
│   └── ...
│
├── results/
│   │
│   ├── prepared_data/
│   │   ├── raw_gene_count_matrix.csv
│   │   └── sample_metadata.csv
│   │
│   └── differential_expression/
│       │
│       ├── DESeq2_all_results.csv
│       ├── DESeq2_significant_genes.csv
│       ├── DESeq2_upregulated_genes.csv
│       ├── DESeq2_downregulated_genes.csv
│       ├── DESeq2_normalized_counts.csv
│       ├── DESeq2_object.rds
│       │
│       ├── DGE_summary.csv
│       ├── Top20_genes.csv
│       ├── DESeq2_annotated_results.csv
│       │
│       ├── Volcano_plot.pdf
│       ├── PCA_plot.pdf
│       ├── Expression_heatmap.pdf
│       └── Gene_expression.png
│
└── scripts/
    ├── DESeq2_analysis.R
    └── DGE_results_visualisation.R
```

---

## 19. Complete results interpretation and visualisation script

Save this script as:

```text
scripts/DGE_results_visualisation.R
```

```r
# --------------------------------------------------
# RNA-seq Differential Expression
# Results Interpretation and Visualisation
# --------------------------------------------------


# 1. Set working directory

setwd("~/Embryo_RNAseq")


# 2. Load packages

library(DESeq2)
library(ggplot2)
library(EnhancedVolcano)
library(pheatmap)


# 3. Load DESeq2 object

dds <- readRDS(
    "results/differential_expression/DESeq2_object.rds"
)


# 4. Extract differential expression results

res <- results(
    dds,
    contrast = c("Condition", "Treated", "Control")
)


# 5. Convert results into a data frame

res_df <- as.data.frame(res)


# 6. Count significant genes

significant_genes <- subset(
    res_df,
    !is.na(padj) & padj < 0.05
)


# 7. Identify upregulated genes

upregulated_genes <- subset(
    res_df,
    !is.na(padj) &
    padj < 0.05 &
    log2FoldChange > 0
)


# 8. Identify downregulated genes

downregulated_genes <- subset(
    res_df,
    !is.na(padj) &
    padj < 0.05 &
    log2FoldChange < 0
)


# 9. Create a summary table

dge_summary <- data.frame(
    Category = c(
        "Total genes tested",
        "Significant genes",
        "Upregulated genes",
        "Downregulated genes"
    ),

    Number = c(
        nrow(res_df),
        nrow(significant_genes),
        nrow(upregulated_genes),
        nrow(downregulated_genes)
    )
)

print(dge_summary)


# 10. Rank significant genes

res_ordered <- res_df[
    order(res_df$padj, na.last = NA),
]

top20_genes <- head(
    res_ordered,
    20
)


# 11. Generate volcano plot

pdf(
    "results/differential_expression/Volcano_plot.pdf",
    width = 8,
    height = 7
)

EnhancedVolcano(
    res_df,
    lab = rownames(res_df),
    x = "log2FoldChange",
    y = "padj",
    pCutoff = 0.05,
    FCcutoff = 1,
    title = "Treated versus Control"
)

dev.off()


# 12. Generate MA plot

pdf(
    "results/differential_expression/MA_plot.pdf",
    width = 7,
    height = 6
)

plotMA(
    res,
    ylim = c(-5, 5)
)

dev.off()


# 13. Generate variance-stabilised data

vsd <- vst(
    dds,
    blind = FALSE
)


# 14. Generate PCA plot

pdf(
    "results/differential_expression/PCA_plot.pdf",
    width = 8,
    height = 6
)

plotPCA(
    vsd,
    intgroup = "Condition"
)

dev.off()


# 15. Prepare heatmap matrix

top_genes <- rownames(res_ordered)[
    seq_len(min(30, nrow(res_ordered)))
]

mat <- assay(vsd)[
    top_genes,
    ,
    drop = FALSE
]


# 16. Scale expression across genes

mat_scaled <- t(
    scale(
        t(mat)
    )
)


# 17. Prepare sample annotation

annotation_col <- as.data.frame(
    colData(dds)[, "Condition", drop = FALSE]
)


# 18. Generate heatmap

pdf(
    "results/differential_expression/Expression_heatmap.pdf",
    width = 9,
    height = 8
)

pheatmap(
    mat_scaled,
    annotation_col = annotation_col,
    show_rownames = TRUE,
    show_colnames = TRUE,
    main = "Top Differentially Expressed Genes"
)

dev.off()


# 19. Export results

write.csv(
    res_df,
    "results/differential_expression/DESeq2_all_results.csv"
)

write.csv(
    significant_genes,
    "results/differential_expression/DESeq2_significant_genes.csv"
)

write.csv(
    upregulated_genes,
    "results/differential_expression/DESeq2_upregulated_genes.csv"
)

write.csv(
    downregulated_genes,
    "results/differential_expression/DESeq2_downregulated_genes.csv"
)

write.csv(
    dge_summary,
    "results/differential_expression/DGE_summary.csv",
    row.names = FALSE
)

write.csv(
    top20_genes,
    "results/differential_expression/Top20_genes.csv"
)


# 20. Save transformed expression object

saveRDS(
    vsd,
    "results/differential_expression/DESeq2_vst_object.rds"
)


# --------------------------------------------------
# End of analysis
# --------------------------------------------------
```

### Before running the script

Confirm that:

- Chapter 09 DESeq2 analysis has been completed.
- `DESeq2_object.rds` exists.
- The condition column is named `Condition`.
- The conditions are named `Control` and `Treated`.
- The results directory exists.
- The required packages are installed.

The script assumes a two-condition comparison. Adapt the contrast for other experimental designs.

---

## 20. Chapter summary

In this chapter, we covered:

- Interpretation of DESeq2 results.
- Statistical significance and biological importance.
- Summarising significant genes.
- Ranking genes by adjusted p-value and fold change.
- Volcano plot interpretation.
- MA plot interpretation.
- PCA and sample-level relationships.
- Heatmap generation and interpretation.
- Individual gene expression plots.
- Gene identifier annotation.
- Candidate-gene prioritisation.
- Multiple experimental contrasts.
- Exporting figures and results tables.
- Common interpretation mistakes.
- Reproducible reporting.

The main outcome is a set of interpreted and visualised differential expression results that can be used for further biological investigation.

---

## 21. References and documentation

1. DESeq2 — Official Bioconductor vignette:
   https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html

2. Love, M. I., Huber, W., and Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15, 550.
   https://doi.org/10.1186/s13059-014-0550-8

3. EnhancedVolcano — Bioconductor:
   https://bioconductor.org/packages/release/bioc/html/EnhancedVolcano.html

4. ComplexHeatmap — Bioconductor:
   https://bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html

5. AnnotationDbi — Bioconductor:
   https://bioconductor.org/packages/release/bioc/html/AnnotationDbi.html

6. org.Hs.eg.db — Human gene annotation:
   https://bioconductor.org/packages/release/data/annotation/html/org.Hs.eg.db.html

---

**End of Chapter 10**
