
# 13. Interpreting and Visualising RNA-seq Differential Expression Results

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why visualisation is important after differential expression analysis.
- Understand the structure of a DESeq2 results table.
- Generate and interpret MA plots.
- Generate volcano plots using ggplot2.
- Identify upregulated and downregulated genes.
- Generate heatmaps of selected differentially expressed genes.
- Understand the purpose of PCA plots in RNA-seq analysis.
- Visualise the expression of individual genes across conditions.
- Understand the purpose of log2 fold-change shrinkage.
- Export differential expression results for downstream analysis.
- Recognise common interpretation and visualisation mistakes.

---

## 2. Why visualise differential expression results?

After differential expression analysis, statistical software produces a table containing information about every gene tested.

However, a table alone may not clearly reveal the overall expression patterns.

Visualisation helps researchers understand:

- How many genes are differentially expressed.
- Which genes show increased or decreased expression.
- Whether changes are large or small.
- Whether expression differences are associated with the experimental condition.
- Whether biological replicates show similar patterns.
- Whether unusual samples or genes require further investigation.

Common RNA-seq visualisations include:

| Plot | Main purpose |
|---|---|
| MA plot | Displays log2 fold change against average expression |
| Volcano plot | Displays log2 fold change against statistical significance |
| Heatmap | Displays expression patterns across genes and samples |
| PCA plot | Displays major sources of variation between samples |
| Sample distance heatmap | Displays similarities between samples |
| Gene expression plot | Displays expression of an individual gene across conditions |
| Dispersion plot | Displays the relationship between mean expression and estimated dispersion |

Each plot answers a different question.

No single plot is sufficient to establish the biological significance of an RNA-seq experiment.

---

## 3. Preparing differential expression results

Before creating visualisations, the differential expression analysis must be completed.

This chapter assumes that:

- Raw gene-level counts have been imported.
- Sample metadata has been checked.
- A DESeqDataSet object has been created.
- Normalisation and statistical modelling have been performed.
- Differential expression results have been generated.

### 3.1 Load the required packages

```r
library(DESeq2)
library(ggplot2)
library(pheatmap)
```

Install missing packages when required:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install("DESeq2")

install.packages(c(
  "ggplot2",
  "pheatmap"
))
```

### 3.2 Run the DESeq2 workflow

If the DESeqDataSet object has not already been processed:

```r
dds <- DESeq(dds)
```

Generate results for a comparison of Treated versus Control:

```r
res <- results(
  dds,
  contrast = c(
    "Condition",
    "Treated",
    "Control"
  )
)
```

Inspect the results:

```r
head(res)
```

### 3.3 Convert results into a data frame

```r
res_df <- as.data.frame(res)
```

Add gene identifiers as a separate column:

```r
res_df$Gene <- rownames(res_df)
```

Inspect the structure:

```r
head(res_df)

str(res_df)
```

The resulting table contains the estimated fold changes, standard errors, p-values and adjusted p-values.

### 3.4 Check missing values

```r
colSums(is.na(res_df))
```

Some genes may have missing values in the results table.

Possible reasons include:

- Very low counts.
- Independent filtering.
- Outlier-related handling.
- A test statistic or adjusted p-value that could not be calculated.

Do not automatically replace missing adjusted p-values with zero.

---

## 4. Selecting differentially expressed genes

Before creating some visualisations, it is useful to identify genes that pass a chosen statistical threshold.

A commonly used threshold is:

```text
Adjusted p-value < 0.05
```

Some studies also apply a minimum absolute log2 fold-change threshold.

For example:

```text
|log2FoldChange| > 1
```

This represents an estimated fold change greater than two-fold in either direction.

These are example thresholds, not universal requirements.

### 4.1 Filter significant genes

```r
sig_genes <- subset(
  res_df,
  !is.na(padj) &
    padj < 0.05
)
```

Count the significant genes:

```r
nrow(sig_genes)
```

### 4.2 Identify upregulated genes

For the comparison Treated versus Control:

```r
upregulated <- subset(
  res_df,
  !is.na(padj) &
    padj < 0.05 &
    log2FoldChange > 0
)
```

These genes have positive estimated log2 fold changes.

### 4.3 Identify downregulated genes

```r
downregulated <- subset(
  res_df,
  !is.na(padj) &
    padj < 0.05 &
    log2FoldChange < 0
)
```

These genes have negative estimated log2 fold changes.

### 4.4 Count upregulated and downregulated genes

```r
nrow(upregulated)

nrow(downregulated)
```

### 4.5 Apply a fold-change threshold

For example, to select genes with an absolute log2 fold change greater than one:

```r
sig_genes_fc <- subset(
  res_df,
  !is.na(padj) &
    padj < 0.05 &
    abs(log2FoldChange) > 1
)
```

This produces a more restrictive list.

**Important:** Selecting a fold-change threshold changes the biological question being asked. A gene with a statistically supported but smaller change will be excluded by this filter.

---

## 5. MA plot

An MA plot displays:

- Average expression on the x-axis.
- Log2 fold change on the y-axis.

The plot helps examine the relationship between expression abundance and estimated changes between conditions.

### 5.1 What does an MA plot show?

Each point represents one gene.

The horizontal line at zero represents no estimated expression change.

Interpretation:

- Points above zero have positive log2 fold changes.
- Points below zero have negative log2 fold changes.
- Points close to zero show smaller estimated changes.
- Points further from zero show larger estimated changes.

Genes with low expression can show greater variability in estimated fold changes.

### 5.2 Generate an MA plot using DESeq2

```r
plotMA(
  res,
  ylim = c(-5, 5),
  main = "MA Plot: Treated vs Control"
)
```

The plot displays average normalised expression against log2 fold change.

By default, DESeq2 highlights genes passing its selected adjusted p-value threshold.

### 5.3 How to interpret an MA plot

Look for:

1. Whether most genes are centred around a log2 fold change of zero.
2. Whether genes are distributed above and below zero.
3. Whether low-expression genes show greater variability.
4. Whether a large number of genes show strong changes in one direction.
5. Whether unusually large fold changes are associated with very low expression.

An MA plot can help identify patterns that may require further investigation.

### 5.4 Why use an MA plot?

It helps answer:

- Are most genes relatively unchanged?
- Are changes concentrated among low-expression genes?
- Are there many genes with positive or negative fold changes?
- Are some fold-change estimates unusually large?

---

## 6. Log2 fold-change shrinkage

Estimated log2 fold changes can be highly variable for genes with low counts or high dispersion.

DESeq2 provides methods to shrink log2 fold-change estimates.

Shrinkage reduces noisy estimates while preserving stronger, better-supported changes.

### 6.1 Why is shrinkage useful?

Consider two genes:

| Gene | Estimated log2FC | Expression |
|---|---:|---|
| Gene A | 4.5 | Low counts |
| Gene B | 2.0 | Higher counts |

Gene A has a larger estimated fold change, but the estimate may be uncertain because the gene has very low counts.

Shrinkage can reduce extreme estimates when the data provide limited information.

### 6.2 Check available coefficient names

```r
resultsNames(dds)
```

This displays the coefficients available in the fitted DESeq2 model.

For a simple two-condition comparison, one coefficient may represent the Treated versus Control effect.

### 6.3 Apply shrinkage

The `apeglm` method is one option for log2 fold-change shrinkage.

Install the package:

```r
BiocManager::install("apeglm")
```

Use the exact coefficient name returned by `resultsNames(dds)`:

```r
res_shrunk <- lfcShrink(
  dds,
  coef = "Condition_Treated_vs_Control",
  type = "apeglm"
)
```

The coefficient name above is an example. Replace it with the exact name in your fitted model.

Inspect the result:

```r
head(res_shrunk)
```

### 6.4 Plot the shrunken estimates

```r
plotMA(
  res_shrunk,
  ylim = c(-5, 5),
  main = "MA Plot with Shrunken log2 Fold Changes"
)
```

### Important points

- Shrinkage is useful for ranking and visualising effect sizes.
- It reduces unstable extreme fold-change estimates.
- It does not replace the original statistical test.
- Do not confuse shrunken fold changes with the original unshrunken estimates.
- Use the appropriate result object for the purpose of the analysis.

---

## 7. Volcano plot

A volcano plot displays the relationship between:

- Log2 fold change.
- Statistical significance.

It is commonly used to identify genes showing both substantial expression changes and strong statistical evidence.

### 7.1 What does a volcano plot show?

The x-axis represents:

```text
log2 fold change
```

The y-axis represents:

```text
-log10(adjusted p-value)
```

Each point represents one gene.

Interpretation:

- Right side: genes with positive log2 fold changes.
- Left side: genes with negative log2 fold changes.
- Higher points: genes with smaller adjusted p-values.
- Points near the centre: genes with smaller estimated fold changes.

### 7.2 Prepare the data

```r
volcano_df <- as.data.frame(res)

volcano_df$Gene <- rownames(volcano_df)
```

Remove rows with missing values required for plotting:

```r
volcano_df <- subset(
  volcano_df,
  !is.na(log2FoldChange) &
    !is.na(padj)
)
```

Calculate negative log10 adjusted p-values:

```r
volcano_df$negLog10Padj <- -log10(
  pmax(volcano_df$padj, 1e-300)
)
```

The small numerical floor prevents infinite values if an adjusted p-value is reported as zero due to numerical precision.

### 7.3 Classify genes

For this example, use:

- Adjusted p-value below 0.05.
- Absolute log2 fold change greater than one.

```r
volcano_df$Expression <- "Not significant"

volcano_df$Expression[
  volcano_df$padj < 0.05 &
    volcano_df$log2FoldChange > 1
] <- "Upregulated"

volcano_df$Expression[
  volcano_df$padj < 0.05 &
    volcano_df$log2FoldChange < -1
] <- "Downregulated"
```

Check the number of genes in each group:

```r
table(volcano_df$Expression)
```

### 7.4 Create the volcano plot

```r
ggplot(
  volcano_df,
  aes(
    x = log2FoldChange,
    y = negLog10Padj,
    colour = Expression
  )
) +
  geom_point(alpha = 0.7, size = 1.5) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  labs(
    title = "Volcano Plot",
    subtitle = "Treated vs Control",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value",
    colour = "Expression"
  ) +
  theme_classic()
```

### 7.5 How to interpret the volcano plot

**Upper right region**

Genes with positive log2 fold changes and small adjusted p-values.

These are candidate upregulated genes.

**Upper left region**

Genes with negative log2 fold changes and small adjusted p-values.

These are candidate downregulated genes.

**Lower central region**

Genes with small estimated fold changes and weaker statistical evidence.

**Far right or far left**

Genes with larger estimated fold changes.

### 7.6 Important interpretation points

- A large fold change does not guarantee statistical significance.
- A small adjusted p-value does not necessarily mean a large biological effect.
- The thresholds used to classify genes should be reported.
- The contrast direction determines which genes are called upregulated or downregulated.
- A volcano plot is a summary, not a substitute for examining the underlying results.

---

## 8. Heatmap of differentially expressed genes

A heatmap represents numerical values using a colour scale.

In RNA-seq analysis, heatmaps are commonly used to visualise expression patterns across genes and samples.

### 8.1 What does a heatmap show?

A typical RNA-seq heatmap contains:

- Rows representing genes.
- Columns representing samples.
- Colours representing expression values.

Similar expression patterns may appear as clusters.

A heatmap can help identify:

- Groups of genes with similar expression patterns.
- Differences between experimental conditions.
- Similarities among biological replicates.
- Unexpected sample patterns.

### 8.2 Why use transformed expression values?

Raw counts have a mean-dependent variance and may contain a wide range of values.

For visualisation, it is common to use transformed expression values such as:

- Variance stabilising transformation (VST).
- Regularised log transformation (rlog).

These transformations are more suitable for clustering and heatmap visualisation than raw counts.

### 8.3 Prepare VST data

```r
vsd <- vst(
  dds,
  blind = FALSE
)
```

Extract the transformed expression matrix:

```r
vst_matrix <- assay(vsd)
```

### 8.4 Select differentially expressed genes

Select significant genes:

```r
sig_gene_ids <- rownames(
  res_df[
    !is.na(res_df$padj) &
      res_df$padj < 0.05,
  ]
)
```

Limit the heatmap to a manageable number of genes:

```r
top_gene_ids <- head(
  sig_gene_ids[
    order(
      res_df[sig_gene_ids, "padj"]
    )
  ],
  50
)
```

This selects up to 50 genes with the smallest adjusted p-values.

### 8.5 Extract expression values

```r
heatmap_matrix <- vst_matrix[
  top_gene_ids,
  ,
  drop = FALSE
]
```

### 8.6 Scale expression values by gene

```r
heatmap_scaled <- t(
  scale(
    t(heatmap_matrix)
  )
)
```

This standardises the expression values for each gene across samples.

It allows the heatmap to highlight relative expression patterns rather than differences in absolute expression magnitude between genes.

### 8.7 Create sample annotations

```r
sample_annotation <- as.data.frame(
  colData(vsd)[, "Condition", drop = FALSE]
)
```

Check the annotation:

```r
sample_annotation
```

The row names must match the sample names in the expression matrix.

### 8.8 Generate the heatmap

```r
pheatmap(
  heatmap_scaled,
  annotation_col = sample_annotation,
  show_rownames = TRUE,
  show_colnames = TRUE,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  main = "Top Differentially Expressed Genes"
)
```

### 8.9 How to interpret a heatmap

Look for:

- Genes with similar expression patterns.
- Samples that cluster together.
- Differences between experimental conditions.
- Samples that do not cluster with their biological replicates.
- Groups of genes showing coordinated expression changes.

### Important limitations

- A heatmap displays relative patterns, not statistical significance by itself.
- Row scaling changes the interpretation of the values.
- The selected genes influence the clustering pattern.
- Clustering does not prove that genes share a biological function.
- A heatmap of selected significant genes should not be used as independent validation of the statistical test that selected them.

---

## 9. Principal component analysis (PCA)

PCA is a dimensionality reduction method.

It transforms a large number of variables into a smaller number of principal components.

In RNA-seq, genes are the variables and samples are the observations.

PCA is commonly used to explore the major sources of variation between samples.

### 9.1 Why use PCA?

RNA-seq datasets may contain thousands of genes.

It is difficult to visualise all genes simultaneously.

PCA summarises major patterns of variation into a smaller number of components.

The first two principal components can be plotted to examine sample relationships.

### 9.2 Prepare transformed data

```r
vsd <- vst(
  dds,
  blind = FALSE
)
```

### 9.3 Generate a PCA plot

```r
plotPCA(
  vsd,
  intgroup = "Condition"
)
```

### 9.4 Interpret PCA

- Samples close together have more similar expression profiles in the displayed dimensions.
- Samples far apart have more different expression profiles.
- Samples clustering by condition may indicate condition-associated expression patterns.
- Samples clustering by batch may indicate technical variation.
- A sample separated from its replicates may require further investigation.

### 9.5 Plot the first two principal components

The percentage of variance explained by each component is included in the PCA plot generated by DESeq2.

PCA does not prove that a treatment caused the observed differences.

It is an exploratory tool and should be interpreted with the experimental design and metadata.

---

## 10. Visualising individual gene expression

Genome-wide plots show broad patterns.

However, researchers often need to examine the expression of a particular gene.

For example, after identifying a candidate gene, it may be useful to compare its normalised counts across conditions.

### 10.1 Select a gene

For example:

```r
gene_id <- "Gene_A"
```

Replace this with an actual gene identifier from the count matrix.

Check whether the gene exists:

```r
gene_id %in% rownames(dds)
```

### 10.2 Generate a DESeq2 count plot

```r
plotCounts(
  dds,
  gene = gene_id,
  intgroup = "Condition"
)
```

The `plotCounts()` function uses normalised counts and groups the samples according to the selected metadata variable.

### 10.3 Extract the plotting data

```r
gene_data <- plotCounts(
  dds,
  gene = gene_id,
  intgroup = "Condition",
  returnData = TRUE
)
```

Inspect the result:

```r
head(gene_data)
```

### 10.4 Create a customised plot

```r
ggplot(
  gene_data,
  aes(
    x = Condition,
    y = count
  )
) +
  geom_point(
    position = position_jitter(width = 0.1),
    size = 3
  ) +
  scale_y_log10() +
  labs(
    title = paste("Expression of", gene_id),
    x = "Condition",
    y = "Normalised count (log scale)"
  ) +
  theme_classic()
```

### 10.5 Why examine individual genes?

Individual-gene plots help researchers:

- Examine expression across biological replicates.
- Check whether a difference is consistent across samples.
- Identify unusual sample values.
- Visualise the magnitude and direction of expression changes.
- Prepare figures for reports and presentations.

A gene expression plot should be interpreted alongside the statistical results.

---

## 11. Dispersion plot

Dispersion describes variability in the count data beyond the expected Poisson sampling variation.

DESeq2 estimates dispersion for genes and fits a relationship between mean expression and dispersion.

### Generate a dispersion plot

```r
plotDispEsts(dds)
```

### What does the plot show?

The plot displays:

- Mean normalised expression.
- Gene-wise dispersion estimates.
- The fitted dispersion trend.
- Final dispersion estimates used in the analysis.

The trend helps stabilise estimates across genes.

### Why is this useful?

The plot helps assess the dispersion-estimation process.

Unexpected patterns may indicate that the dataset or model requires further investigation.

Do not interpret the plot as a direct measure of differential expression.

---

## 12. Combining visualisations for interpretation

Different plots provide complementary information.

| Plot | Main question |
|---|---|
| MA plot | How do fold changes vary with average expression? |
| Volcano plot | Which genes combine large estimated changes with strong statistical evidence? |
| Heatmap | What expression patterns occur across selected genes and samples? |
| PCA | What are the major sources of variation between samples? |
| Individual-gene plot | How does a particular gene vary across biological replicates? |
| Dispersion plot | How does estimated variability relate to mean expression? |

A sensible interpretation workflow is:

1. Examine sample-level PCA and sample distances.
2. Check the dispersion-estimation plot.
3. Review the differential expression results table.
4. Examine the MA plot.
5. Generate a volcano plot.
6. Select genes for a heatmap.
7. Inspect individual candidate genes.
8. Export results and document the thresholds used.

---

## 13. Exporting differential expression results

After analysis, results should be saved in a structured format.

This allows further analysis, sharing and reproducibility.

### 13.1 Export the complete results table

```r
res_df <- as.data.frame(res)

res_df$Gene <- rownames(res_df)

write.csv(
  res_df,
  "DESeq2_all_gene_results.csv",
  row.names = FALSE
)
```

### 13.2 Export significant genes

```r
sig_genes <- subset(
  res_df,
  !is.na(padj) &
    padj < 0.05
)

write.csv(
  sig_genes,
  "DESeq2_significant_genes.csv",
  row.names = FALSE
)
```

### 13.3 Export upregulated genes

```r
upregulated <- subset(
  res_df,
  !is.na(padj) &
    padj < 0.05 &
    log2FoldChange > 0
)

write.csv(
  upregulated,
  "DESeq2_upregulated_genes.csv",
  row.names = FALSE
)
```

### 13.4 Export downregulated genes

```r
downregulated <- subset(
  res_df,
  !is.na(padj) &
    padj < 0.05 &
    log2FoldChange < 0
)

write.csv(
  downregulated,
  "DESeq2_downregulated_genes.csv",
  row.names = FALSE
)
```

### 13.5 Export normalised counts

```r
normalised_counts <- counts(
  dds,
  normalized = TRUE
)

write.csv(
  normalised_counts,
  "DESeq2_normalised_counts.csv"
)
```

### 13.6 Save a plot

For example, save a volcano plot:

```r
volcano_plot <- ggplot(
  volcano_df,
  aes(
    x = log2FoldChange,
    y = negLog10Padj,
    colour = Expression
  )
) +
  geom_point(alpha = 0.7) +
  labs(
    title = "Volcano Plot",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value"
  ) +
  theme_classic()
```

Save it:

```r
ggsave(
  "volcano_plot.png",
  plot = volcano_plot,
  width = 8,
  height = 6,
  dpi = 300
)
```

For a publication-quality figure, choose dimensions, text size, labels and resolution appropriate to the journal or presentation.

---

## 14. Labelling genes in volcano plots

Sometimes it is useful to label selected genes on a volcano plot.

The `ggrepel` package can place labels while reducing overlap.

Install:

```r
install.packages("ggrepel")
```

Load:

```r
library(ggrepel)
```

Select a small number of genes for labelling:

```r
label_genes <- head(
  sig_genes[
    order(sig_genes$padj),
  ],
  10
)
```

Add labels:

```r
ggplot(
  volcano_df,
  aes(
    x = log2FoldChange,
    y = negLog10Padj,
    colour = Expression
  )
) +
  geom_point(alpha = 0.7) +
  geom_text_repel(
    data = label_genes,
    aes(label = Gene),
    size = 3
  ) +
  labs(
    title = "Volcano Plot with Gene Labels",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value"
  ) +
  theme_classic()
```

### Best practices for gene labelling

- Label only a manageable number of genes.
- Use clear and consistent gene identifiers.
- Avoid overlapping labels.
- Explain the criteria used to select labelled genes.
- Do not label genes solely because they are familiar or biologically interesting.

---

## 15. Common mistakes and troubleshooting

### Mistake 1: Using raw counts for heatmaps

Why it is problematic:

Raw counts have a mean-dependent variance and may be dominated by sequencing depth.

Better approach:

Use transformed expression data such as VST or rlog for exploratory heatmaps.

### Mistake 2: Interpreting every volcano plot point as significant

Why it is incorrect:

A point can have a large fold change but a non-significant adjusted p-value.

Better approach:

Use the adjusted p-value and the stated fold-change threshold when classifying genes.

### Mistake 3: Confusing positive and negative log2 fold changes

Why it is incorrect:

The direction depends on the contrast.

Better approach:

Always check the numerator and denominator of the comparison.

### Mistake 4: Treating a heatmap as proof of differential expression

Why it is incorrect:

A heatmap is a visualisation, not a statistical test.

Better approach:

Use the differential expression results table and statistical model to assess significance.

### Mistake 5: Selecting only genes with the largest fold changes

Why it is incorrect:

Large fold changes can be uncertain, particularly for low-count genes.

Better approach:

Consider adjusted p-values, effect sizes, expression levels and biological context.

### Mistake 6: Ignoring biological replicates in plots

Why it is incorrect:

A group average can hide variation between biological samples.

Better approach:

Display individual sample points wherever possible.

### Mistake 7: Replacing missing adjusted p-values with zero

Why it is incorrect:

An `NA` adjusted p-value does not mean that the gene has perfect statistical significance.

Better approach:

Investigate why the value is missing and retain the missing-value information.

### Mistake 8: Using a different gene list for every plot without documenting it

Why it is problematic:

The figures may represent different selection criteria and cannot be interpreted consistently.

Better approach:

Document the gene selection method, thresholds and ranking criteria for each figure.

### Mistake 9: Assuming PCA separation proves a treatment effect

Why it is incorrect:

PCA may reflect batch, sample preparation, biological variation or other factors.

Better approach:

Interpret PCA together with sample metadata, experimental design and statistical analysis.

### Mistake 10: Using unshrunk fold changes for every purpose

Why it is problematic:

Extreme fold changes from low-count genes may be unstable.

Better approach:

Consider shrinkage for ranking and visualisation, while keeping the statistical testing results and effect estimates clearly distinguished.

---

## 16. Best practices

- Inspect the full results table before selecting genes.
- Use adjusted p-values for genome-wide significance assessment.
- Report the fold-change threshold when one is applied.
- Check the direction of the contrast before classifying genes.
- Use transformed counts for exploratory heatmaps and PCA.
- Display biological replicate measurements in individual-gene plots.
- Use shrinkage when appropriate for ranking and visualising fold changes.
- Avoid overcrowding volcano plots with gene labels.
- Keep the complete results table, not only significant genes.
- Save figures and tables in clearly named output folders.
- Record the software versions and analysis parameters.
- Interpret visualisations in the context of the experimental design.

---

## 17. Key takeaways

1. Visualisation helps interpret RNA-seq differential expression results.
2. MA plots show log2 fold change against average expression.
3. Volcano plots show log2 fold change against statistical significance.
4. Heatmaps display expression patterns across selected genes and samples.
5. PCA explores major sources of variation between samples.
6. Individual-gene plots help examine expression across biological replicates.
7. Dispersion plots help assess variability estimation.
8. Log2 fold-change shrinkage reduces unstable estimates and is useful for ranking and visualisation.
9. Adjusted p-values should be considered when identifying significant genes.
10. Visualisations complement statistical analysis but do not replace it.
11. Complete results tables and analysis settings should be retained for reproducibility.

---

## 18. Further reading and documentation

- [DESeq2 Bioconductor vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)
- [DESeq2 results and visualisation documentation](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#exploring-and-exporting-results)
- [Bioconductor RNA-seq workflow](https://bioconductor.org/packages/release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html)
- [ggplot2 documentation](https://ggplot2.tidyverse.org/)
- [pheatmap package](https://cran.r-project.org/package=pheatmap)
- [EnhancedVolcano Bioconductor package](https://bioconductor.org/packages/release/bioc/html/EnhancedVolcano.html)

---

**End of Chapter 13**
