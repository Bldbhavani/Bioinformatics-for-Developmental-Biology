
# 09. Differential Gene Expression Analysis Using DESeq2

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the purpose of differential gene expression analysis.
- Understand the statistical principles behind DESeq2.
- Explain the negative binomial distribution used for RNA-seq count data.
- Install and load DESeq2 in R.
- Import a raw gene-count matrix and sample metadata.
- Construct a DESeqDataSet object.
- Perform differential expression analysis.
- Understand size-factor and dispersion estimation.
- Extract results for specific experimental comparisons.
- Interpret log2 fold changes, p-values and adjusted p-values.
- Identify significantly upregulated and downregulated genes.
- Apply log2 fold-change shrinkage.
- Generate diagnostic plots and visualisations.
- Export differential expression results for further analysis.

---

## 2. What is differential gene expression analysis?

Differential gene expression (DGE) analysis identifies genes whose expression levels differ between experimental conditions.

For example, consider an experiment comparing:

- Control cells.
- Treated cells.

We want to identify genes whose expression changes after treatment.

Some genes may show increased expression, while others may show decreased expression.

These genes are called differentially expressed genes (DEGs).

### Example

| Gene | Control expression | Treated expression | Interpretation |
|---|---:|---:|---|
| Gene_A | 100 | 300 | Increased expression |
| Gene_B | 500 | 200 | Decreased expression |
| Gene_C | 150 | 155 | Little change |
| Gene_D | 80 | 400 | Increased expression |

These values are illustrative.

However, observing a difference in counts does not automatically mean that a gene is significantly differentially expressed.

We must account for:

- Differences in sequencing depth.
- Biological variation between samples.
- Variability in gene expression.
- Statistical uncertainty.
- Multiple hypothesis testing.

DESeq2 performs statistical modelling to identify genes with evidence of differential expression.

---

## 3. Introduction to DESeq2

**DESeq2** is an R package developed for differential expression analysis of RNA-seq count data.

It is available through Bioconductor.

DESeq2 uses statistical models based on the negative binomial distribution to analyse gene-level count data.

It estimates:

1. Size factors for normalisation.
2. Gene-specific dispersion values.
3. Model coefficients representing expression changes.
4. Statistical significance for each gene.

### Why use DESeq2?

RNA-seq data are count-based.

The number of reads assigned to a gene is influenced by sequencing depth and biological variability.

A statistical method is therefore required to distinguish genuine expression changes from variation that could occur by chance.

DESeq2 accounts for these factors using a negative binomial model.

Official documentation:

https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html

---

## 4. Input files required for DESeq2

DESeq2 requires two essential inputs:

### 4.1 Raw gene-count matrix

The count matrix contains:

- Rows representing genes.
- Columns representing samples.
- Values representing raw integer read or fragment counts.

Example:

| Gene ID | Control_1 | Control_2 | Treated_1 | Treated_2 |
|---|---:|---:|---:|---:|
| Gene_A | 120 | 135 | 250 | 265 |
| Gene_B | 450 | 420 | 380 | 395 |
| Gene_C | 80 | 95 | 170 | 185 |

The values are illustrative.

The count matrix must contain unnormalised integer counts.

Do not use TPM, FPKM, RPKM or log-transformed expression values as standard DESeq2 count input.

### 4.2 Sample metadata

The metadata describes the experimental design.

Example:

| Sample | Condition |
|---|---|
| Control_1 | Control |
| Control_2 | Control |
| Treated_1 | Treated |
| Treated_2 | Treated |

The metadata must contain information about the samples represented in the count matrix.

### Important

The sample names in the count matrix must match the sample names in the metadata.

The metadata rows must also be arranged in exactly the same order as the count matrix columns.

---

## 5. Statistical principles behind DESeq2

Understanding the basic statistical principles helps interpret the results correctly.

### 5.1 Why not compare raw counts directly?

Suppose two samples have the following counts for the same gene:

```text
Sample A: 100 reads
Sample B: 200 reads
```

At first glance, Sample B appears to have twice the expression.

However, suppose:

```text
Sample A: 10 million mapped reads
Sample B: 30 million mapped reads
```

Sample B has a much larger sequencing depth.

The difference in raw counts may partly reflect sequencing depth rather than a biological expression change.

Therefore, normalisation is required.

### 5.2 Size-factor normalisation

DESeq2 estimates a size factor for each sample.

The size factor accounts for differences in sequencing depth and library composition.

The normalised count for a gene is approximately:

\[
K_{ij}^{normalised} =
\frac{K_{ij}}{s_j}
\]

Where:

- \(K_{ij}\) = raw count for gene \(i\) in sample \(j\).
- \(s_j\) = estimated size factor for sample \(j\).

The normalised counts are useful for comparing expression levels and visualising data.

They are not a replacement for the raw count matrix used to construct the DESeqDataSet.

### 5.3 Negative binomial distribution

RNA-seq count data generally show more variability than expected under a simple Poisson distribution.

This additional variability is called overdispersion.

DESeq2 models the count data using a negative binomial distribution.

A simplified representation is:

\[
K_{ij} \sim NB(\mu_{ij}, \alpha_i)
\]

Where:

- \(K_{ij}\) = observed count for gene \(i\) in sample \(j\).
- \(\mu_{ij}\) = expected mean count.
- \(\alpha_i\) = gene-specific dispersion.

The variance is:

\[
Var(K_{ij}) =
\mu_{ij} + \alpha_i\mu_{ij}^{2}
\]

The dispersion parameter helps describe the biological and technical variability of each gene across samples.

### 5.4 Dispersion estimation

Dispersion measures how much the observed counts vary beyond their expected mean.

For example:

- Low dispersion indicates relatively consistent counts between biological replicates.
- High dispersion indicates greater variability between samples.

DESeq2 estimates gene-wise dispersion and uses information across genes to improve the estimates.

This is particularly useful when the number of biological replicates is limited.

### 5.5 Generalised linear models

DESeq2 uses negative binomial generalised linear models to estimate expression changes.

The model includes the experimental variables specified in the design formula.

For a simple treatment experiment:

```r
design = ~ Condition
```

The model estimates the effect of the treatment condition relative to the reference condition.

---

## 6. Installing DESeq2

DESeq2 is distributed through Bioconductor.

Open R or RStudio.

### Step 1: Install BiocManager

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
```

### Step 2: Install DESeq2

```r
BiocManager::install("DESeq2")
```

### Step 3: Load DESeq2

```r
library(DESeq2)
```

### Step 4: Check the installed version

```r
packageVersion("DESeq2")
```

If the package loads successfully, the installation is complete.

### Important

Bioconductor releases are associated with specific R versions.

If installation fails because of version incompatibility, check the Bioconductor installation instructions:

https://bioconductor.org/install/

---

## 7. Preparing the working directory

A practical project structure:

```text
Bulk_RNA_Seq/
│
├── data/
│   └── metadata/
│       └── sample_metadata.csv
│
├── results/
│   ├── gene_counts/
│   ├── prepared_data/
│   │   ├── raw_gene_count_matrix.csv
│   │   └── sample_metadata.csv
│   │
│   └── differential_expression/
│
└── scripts/
    └── deseq2_analysis.R
```

Create the output directory if it does not exist:

```r
dir.create(
    "results/differential_expression",
    recursive = TRUE,
    showWarnings = FALSE
)
```

Set the working directory:

```r
setwd("~/Embryo_RNAseq")
```

Check:

```r
getwd()
```

---

## 8. Importing the count matrix and metadata

Load DESeq2:

```r
library(DESeq2)
```

### Step 1: Import the raw count matrix

```r
counts <- read.csv(
    "results/prepared_data/raw_gene_count_matrix.csv",
    row.names = 1,
    check.names = FALSE
)
```

The argument `row.names = 1` uses the first column as gene identifiers.

### Step 2: Convert the data into a matrix

```r
count_matrix <- as.matrix(counts)
```

Check the matrix:

```r
head(count_matrix)
```

Check its dimensions:

```r
dim(count_matrix)
```

### Step 3: Import sample metadata

```r
metadata <- read.csv(
    "results/prepared_data/sample_metadata.csv",
    row.names = 1,
    check.names = FALSE
)
```

Inspect:

```r
head(metadata)
```

Check the sample names:

```r
rownames(metadata)
```

### Step 4: Check sample matching

```r
all(colnames(count_matrix) == rownames(metadata))
```

Expected output:

```text
TRUE
```

If the result is `FALSE`, investigate and correct the sample names or order before proceeding.

---

## 9. Checking the input data

Before creating the DESeqDataSet, verify the input.

### Check dimensions

```r
dim(count_matrix)
```

### Check sample names

```r
colnames(count_matrix)
```

### Check gene identifiers

```r
head(rownames(count_matrix))
```

### Check missing values

```r
sum(is.na(count_matrix))
```

### Check negative values

```r
any(count_matrix < 0)
```

### Check integer counts

```r
all(count_matrix %% 1 == 0)
```

### Check duplicate gene identifiers

```r
sum(duplicated(rownames(count_matrix)))
```

The count matrix should contain non-negative integer counts without missing values.

Investigate duplicate gene identifiers before analysis rather than removing them automatically.

---

## 10. Preparing the experimental condition

Convert the condition variable into a factor.

```r
metadata$Condition <- factor(metadata$Condition)
```

Check the condition levels:

```r
levels(metadata$Condition)
```

Count the number of samples in each condition:

```r
table(metadata$Condition)
```

For a control-versus-treated experiment, set Control as the reference condition.

```r
metadata$Condition <- relevel(
    metadata$Condition,
    ref = "Control"
)
```

Check again:

```r
levels(metadata$Condition)
```

Expected output:

```text
Control
Treated
```

The reference condition determines the direction of the estimated comparison.

With Control as the reference, the treatment coefficient represents Treated relative to Control.

---

## 11. Creating a DESeqDataSet object

DESeq2 stores the count matrix, metadata and experimental design in an object called `DESeqDataSet`.

Use:

```r
dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = metadata,
    design = ~ Condition
)
```

### Understanding the parameters

| Parameter | Function |
|---|---|
| `countData` | Raw gene-count matrix |
| `colData` | Sample metadata |
| `design` | Experimental design formula |

### Inspect the object

```r
dds
```

Check the design:

```r
design(dds)
```

Check the sample information:

```r
colData(dds)
```

Check the count data:

```r
counts(dds)
```

### What does the design formula mean?

```r
design = ~ Condition
```

This tells DESeq2 that the expression differences should be modelled according to the experimental condition.

The formula is important because it determines which variables are included in the statistical model.

---

## 12. Filtering genes with very low counts

Genes with extremely low counts across all samples provide little information for differential expression testing.

Removing genes with very low counts can reduce the number of statistical tests.

A simple example is:

```r
keep <- rowSums(counts(dds)) >= 10

dds <- dds[keep, ]
```

This retains genes with at least 10 total counts across all samples.

Check the dimensions before and after filtering:

```r
dim(count_matrix)

dim(dds)
```

### Important

The threshold above is an illustrative prefiltering choice, not a universal rule.

Filtering should be selected according to the experimental design and dataset.

Avoid aggressive filtering based on whether a gene appears differentially expressed.

DESeq2 also performs independent filtering when generating results, which helps improve statistical power by excluding genes with little information for testing.

---

## 13. Running the DESeq2 analysis

The main DESeq2 workflow is performed using:

```r
dds <- DESeq(dds)
```

This function performs the main statistical analysis, including:

1. Estimation of size factors.
2. Estimation of gene-wise dispersions.
3. Fitting of dispersion trends.
4. Estimation of final dispersions.
5. Fitting of negative binomial generalised linear models.
6. Statistical testing of expression differences.

The function returns an updated DESeqDataSet containing the estimated model information.

### Inspect the results of the analysis

```r
dds
```

### Check the estimated size factors

```r
sizeFactors(dds)
```

Each sample receives an estimated size factor.

These factors are used to account for differences in sequencing depth and library composition.

### Check the dispersion estimates

```r
head(dispersions(dds))
```

The dispersion estimates describe the variability of gene counts across samples.

---

## 14. Visualising dispersion estimates

Dispersion estimation is an important part of DESeq2.

Use:

```r
plotDispEsts(dds)
```

The plot displays:

- Mean normalised counts.
- Gene-wise dispersion estimates.
- Fitted dispersion trend.
- Final dispersion estimates.

### How to interpret the plot

The plot helps examine the relationship between gene expression level and dispersion.

Generally:

- Genes with low mean counts can show greater variability.
- Gene-wise estimates may vary considerably.
- The fitted trend captures the overall relationship.
- Final estimates are informed by the gene-wise values and the fitted trend.

An unusual dispersion pattern may indicate that the dataset requires further investigation.

---

## 15. Extracting differential expression results

After running DESeq(), use the `results()` function.

```r
res <- results(dds)
```

By default, for the simple design:

```r
design = ~ Condition
```

and with Control as the reference, the comparison is:

```text
Treated versus Control
```

Inspect the results:

```r
head(res)
```

Display the results as a data frame:

```r
res_df <- as.data.frame(res)
```

### Understanding the results table

DESeq2 returns several columns.

| Column | Meaning |
|---|---|
| `baseMean` | Mean of normalised counts across samples |
| `log2FoldChange` | Estimated log2 fold change |
| `lfcSE` | Standard error of the log2 fold change |
| `stat` | Wald test statistic |
| `pvalue` | Unadjusted p-value |
| `padj` | Multiple-testing-adjusted p-value |

Each row corresponds to one gene.

---

## 16. Understanding log2 fold change

The log2 fold change describes the direction and magnitude of expression change between conditions.

For a comparison of Treated versus Control:

\[
log_2FC =
\log_2\left(
\frac{Expression_{Treated}}
{Expression_{Control}}
\right)
\]

### Positive log2 fold change

A positive value indicates higher expression in the treated condition.

Example:

```text
log2FoldChange = 2
```

This corresponds to:

\[
2^2 = 4
\]

The estimated expression is four times higher in Treated than Control.

### Negative log2 fold change

A negative value indicates lower expression in the treated condition.

Example:

```text
log2FoldChange = -1
```

This corresponds to:

\[
2^{-1} = 0.5
\]

The estimated expression in Treated is half that in Control.

### Zero log2 fold change

```text
log2FoldChange = 0
```

This indicates no estimated difference between the conditions.

### Summary

| log2FC | Interpretation |
|---:|---|
| +2 | Four-fold higher expression |
| +1 | Two-fold higher expression |
| 0 | No estimated change |
| -1 | Half the expression |
| -2 | One-quarter the expression |

Always interpret the direction according to the comparison specified in the results.

---

## 17. Understanding p-values and adjusted p-values

RNA-seq experiments test thousands of genes simultaneously.

If we test many genes, some may appear significant by chance.

This is called the multiple-testing problem.

### 17.1 P-value

The p-value measures how compatible the observed data are with the null hypothesis under the statistical model.

A small p-value provides evidence against the null hypothesis.

However, the p-value does not measure the probability that the null hypothesis is true.

### 17.2 Adjusted p-value

DESeq2 adjusts p-values to account for multiple testing.

By default, DESeq2 uses the Benjamini-Hochberg procedure to control the false discovery rate (FDR).

The adjusted p-value is stored in:

```r
padj
```

A commonly used threshold is:

```text
padj < 0.05
```

This threshold is a convention, not a guarantee that every selected gene is biologically important.

### 17.3 False discovery rate

FDR is the expected proportion of false discoveries among the genes identified as significant, under the assumptions of the procedure.

For example, an FDR threshold of 0.05 aims to control the expected false discovery proportion at approximately 5% among the rejected hypotheses.

It does not mean that every individual gene has exactly a 5% probability of being false.

---

## 18. Selecting significantly differentially expressed genes

A common significance threshold is:

```r
padj < 0.05
```

Extract significant genes:

```r
sig_genes <- res_df[
    !is.na(res_df$padj) &
    res_df$padj < 0.05,
]
```

Display the first few significant genes:

```r
head(sig_genes)
```

Count the significant genes:

```r
nrow(sig_genes)
```

### Identify upregulated genes

For the comparison Treated versus Control:

```r
upregulated <- sig_genes[
    sig_genes$log2FoldChange > 0,
]
```

### Identify downregulated genes

```r
downregulated <- sig_genes[
    sig_genes$log2FoldChange < 0,
]
```

Count the genes in each group:

```r
nrow(upregulated)

nrow(downregulated)
```

### Optional fold-change threshold

Researchers may also choose to focus on genes with a minimum effect size.

For example:

```r
strong_changes <- sig_genes[
    abs(sig_genes$log2FoldChange) >= 1,
]
```

This selects genes with an absolute log2 fold change of at least 1 and adjusted p-value below 0.05.

This corresponds to at least a two-fold change in either direction.

A fold-change threshold should be justified by the biological question.

Do not assume that genes with smaller fold changes are unimportant.

---

## 19. Understanding NA values in DESeq2 results

Some genes may have `NA` values in the results table.

This does not automatically indicate an error.

Common reasons include:

### 19.1 Genes with zero counts

If a gene has zero counts across all samples, there is no information available to estimate differential expression.

Several result columns may be `NA`.

### 19.2 Independent filtering

Genes with very low mean normalised counts may be removed from statistical testing through independent filtering.

For these genes, the adjusted p-value may be `NA`.

### 19.3 Outlier detection

DESeq2 uses Cook's distance to identify influential count outliers.

Depending on the experimental design and outlier handling, p-values and adjusted p-values may be set to `NA`.

### Inspect missing values

```r
colSums(is.na(as.data.frame(res)))
```

### Important

Do not automatically replace missing adjusted p-values with zero.

An `NA` value does not mean that a gene is significantly differentially expressed.

Investigate why the value is missing before interpreting the gene.

---

## 20. Log2 fold-change shrinkage

Estimated fold changes can be unstable for genes with low counts or high variability.

DESeq2 provides a method called log2 fold-change shrinkage.

Shrinkage produces more stable effect-size estimates, particularly for genes with limited information.

It is useful for:

- Visualisation.
- Ranking genes.
- Comparing estimated effect sizes.
- Reducing noise in low-count genes.

Shrinkage is separate from the statistical testing performed by the standard DESeq2 workflow.

### Step 1: Check available coefficients

```r
resultsNames(dds)
```

Example:

```text
[1] "Intercept"
[2] "Condition_Treated_vs_Control"
```

The exact coefficient name depends on the factor and its levels.

### Step 2: Install apeglm

The `apeglm` package provides an adaptive shrinkage estimator.

```r
BiocManager::install("apeglm")
```

### Step 3: Perform shrinkage

```r
res_shrunk <- lfcShrink(
    dds,
    coef = "Condition_Treated_vs_Control",
    type = "apeglm"
)
```

Replace the coefficient name with the exact name returned by `resultsNames(dds)`.

### Step 4: Inspect the shrunken results

```r
head(res_shrunk)
```

The shrunken log2 fold changes are useful for interpreting and ranking genes.

Do not confuse shrunken effect-size estimates with a new set of independent significance tests.

For significance testing, retain the results from the appropriate DESeq2 statistical test.

---

## 21. Creating normalised counts

DESeq2 estimates size factors that can be used to obtain normalised counts.

Extract them using:

```r
normalized_counts <- counts(
    dds,
    normalized = TRUE
)
```

Inspect:

```r
head(normalized_counts)
```

Convert to a data frame:

```r
normalized_counts_df <- as.data.frame(normalized_counts)
```

### Why are normalised counts useful?

They are useful for:

- Comparing expression levels between samples.
- Generating gene expression plots.
- Exploring expression patterns.
- Visualising selected genes.

### Important distinction

| Data type | Main purpose |
|---|---|
| Raw counts | Input for DESeq2 statistical modelling |
| Normalised counts | Expression comparison and visualisation |
| VST/rlog values | Sample-level exploratory analysis and visualisation |
| TPM/FPKM | Alternative expression summaries, not standard DESeq2 count input |

Do not use normalised counts as the input to a second standard DESeq2 analysis.

---

## 22. Generating a PCA plot

Principal component analysis (PCA) is used to explore patterns of variation between samples.

It can help identify:

- Similarities between biological replicates.
- Differences between experimental conditions.
- Potential outlier samples.
- Batch-associated patterns.
- Major sources of variation.

DESeq2 provides a variance-stabilising transformation (VST) for exploratory analysis.

### Step 1: Apply VST

```r
vsd <- vst(
    dds,
    blind = FALSE
)
```

The `blind = FALSE` option uses the design information when estimating the transformation.

### Step 2: Generate PCA plot

```r
plotPCA(
    vsd,
    intgroup = "Condition"
)
```

### How to interpret the PCA plot

Samples are represented as points.

Samples that cluster together have similar overall expression patterns in the transformed dataset.

Look for:

- Control samples grouping together.
- Treated samples grouping together.
- Biological replicates showing reasonable similarity.
- Unexpected separation between samples.
- Potential batch effects.

### Important

PCA is an exploratory tool.

A separation between groups does not by itself prove that specific genes are differentially expressed.

Similarly, overlapping groups do not automatically mean that the experiment has failed.

---

## 23. Generating an MA plot

An MA plot displays the relationship between average expression and estimated fold change.

Use:

```r
plotMA(
    res,
    ylim = c(-5, 5)
)
```

### Understanding the axes

- X-axis: Mean normalised expression.
- Y-axis: Log2 fold change.

Genes with positive log2 fold changes appear above zero.

Genes with negative log2 fold changes appear below zero.

The plot helps identify the distribution of expression changes across genes.

You can also visualise shrunken fold changes:

```r
plotMA(
    res_shrunk,
    ylim = c(-5, 5)
)
```

---

## 24. Plotting the expression of an individual gene

The `plotCounts()` function displays normalised counts for a selected gene.

Example:

```r
plotCounts(
    dds,
    gene = "ENSG00000141510",
    intgroup = "Condition"
)
```

Replace the example gene identifier with an identifier present in your count matrix.

The plot helps examine the expression pattern of an individual gene across experimental conditions.

This is useful when investigating genes of particular biological interest.

---

## 25. Generating a volcano plot

A volcano plot displays the relationship between:

- Log2 fold change.
- Statistical significance.

It is commonly used to visualise differential expression results.

The X-axis represents log2 fold change.

The Y-axis represents negative log10 adjusted p-value.

### Step 1: Install ggplot2

```r
install.packages("ggplot2")
```

### Step 2: Load the package

```r
library(ggplot2)
```

### Step 3: Prepare the results table

```r
volcano_data <- as.data.frame(res)

volcano_data$Gene <- rownames(volcano_data)
```

### Step 4: Add significance categories

```r
volcano_data$Significance <- "Not significant"

volcano_data$Significance[
    !is.na(volcano_data$padj) &
    volcano_data$padj < 0.05 &
    volcano_data$log2FoldChange > 0
] <- "Upregulated"

volcano_data$Significance[
    !is.na(volcano_data$padj) &
    volcano_data$padj < 0.05 &
    volcano_data$log2FoldChange < 0
] <- "Downregulated"
```

### Step 5: Calculate negative log10 adjusted p-values

```r
volcano_data$negLog10Padj <- -log10(
    pmax(volcano_data$padj, 1e-300)
)
```

Set missing adjusted p-values to `NA` for plotting:

```r
volcano_data$negLog10Padj[
    is.na(volcano_data$padj)
] <- NA
```

### Step 6: Create the volcano plot

```r
ggplot(
    volcano_data,
    aes(
        x = log2FoldChange,
        y = negLog10Padj,
        colour = Significance
    )
) +
    geom_point(alpha = 0.6, size = 1.5) +
    geom_vline(
        xintercept = c(-1, 1),
        linetype = "dashed"
    ) +
    geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed"
    ) +
    labs(
        title = "Differential Gene Expression",
        x = "Log2 Fold Change",
        y = "-Log10 Adjusted P-value"
    ) +
    theme_classic()
```

### How to interpret the volcano plot

- Right side: Genes with positive fold changes.
- Left side: Genes with negative fold changes.
- Higher points: Smaller adjusted p-values.
- Points near the centre: Smaller estimated expression changes.

The dashed vertical lines represent an illustrative fold-change threshold of ±1.

The horizontal line represents an adjusted p-value threshold of 0.05.

These thresholds should be selected according to the research question.

---

## 26. Creating a heatmap of selected genes

A heatmap can display expression patterns for selected genes across samples.

For exploratory visualisation, use variance-stabilised data rather than raw counts.

Install pheatmap:

```r
install.packages("pheatmap")
```

Load the package:

```r
library(pheatmap)
```

### Step 1: Select significantly differentially expressed genes

```r
sig_ids <- rownames(res_df)[
    !is.na(res_df$padj) &
    res_df$padj < 0.05
]
```

### Step 2: Select a manageable number of genes

For example, select the 30 genes with the smallest adjusted p-values:

```r
top_genes <- head(
    sig_ids[
        order(res_df[sig_ids, "padj"])
    ],
    30
)
```

### Step 3: Extract transformed expression values

```r
heatmap_data <- assay(vsd)[top_genes, ]
```

### Step 4: Scale expression values by gene

```r
heatmap_scaled <- t(scale(t(heatmap_data)))
```

This standardises each gene across samples to make relative expression patterns easier to compare.

### Step 5: Add sample annotations

```r
annotation_col <- as.data.frame(
    colData(vsd)[, "Condition", drop = FALSE]
)
```

### Step 6: Generate the heatmap

```r
pheatmap(
    heatmap_scaled,
    annotation_col = annotation_col,
    show_rownames = TRUE,
    show_colnames = TRUE,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    main = "Top Differentially Expressed Genes"
)
```

### Important

A heatmap of selected significant genes is a visualisation of patterns in the data.

It does not replace the statistical differential expression analysis.

The heatmap should be interpreted alongside the experimental design and the statistical results.

If no genes pass the chosen significance threshold, do not create a misleading heatmap by pretending that significant genes were identified.

---

## 27. Extracting upregulated and downregulated genes

Prepare a results data frame:

```r
res_df <- as.data.frame(res)

res_df$Gene <- rownames(res_df)
```

### Upregulated genes

```r
upregulated <- res_df[
    !is.na(res_df$padj) &
    res_df$padj < 0.05 &
    res_df$log2FoldChange > 0,
]
```

### Downregulated genes

```r
downregulated <- res_df[
    !is.na(res_df$padj) &
    res_df$padj < 0.05 &
    res_df$log2FoldChange < 0,
]
```

### Sort by adjusted p-value

```r
upregulated <- upregulated[
    order(upregulated$padj),
]

downregulated <- downregulated[
    order(downregulated$padj),
]
```

### Count the results

```r
nrow(upregulated)

nrow(downregulated)
```

### Inspect the top genes

```r
head(upregulated)

head(downregulated)
```

The genes with the smallest adjusted p-values have the strongest statistical evidence against the null hypothesis among the tested genes.

Effect size and biological relevance should also be considered.

---

## 28. Exporting differential expression results

The results should be saved for further analysis and reporting.

Create the output directory:

```r
dir.create(
    "results/differential_expression",
    recursive = TRUE,
    showWarnings = FALSE
)
```

### Save all differential expression results

```r
write.csv(
    res_df,
    "results/differential_expression/DESeq2_all_results.csv",
    row.names = FALSE
)
```

### Save significant genes

```r
write.csv(
    sig_genes,
    "results/differential_expression/DESeq2_significant_genes.csv",
    row.names = FALSE
)
```

### Save upregulated genes

```r
write.csv(
    upregulated,
    "results/differential_expression/DESeq2_upregulated_genes.csv",
    row.names = FALSE
)
```

### Save downregulated genes

```r
write.csv(
    downregulated,
    "results/differential_expression/DESeq2_downregulated_genes.csv",
    row.names = FALSE
)
```

### Save normalised counts

```r
write.csv(
    as.data.frame(normalized_counts),
    "results/differential_expression/DESeq2_normalized_counts.csv"
)
```

### Save the DESeq2 object

```r
saveRDS(
    dds,
    "results/differential_expression/DESeq2_object.rds"
)
```

The saved RDS file allows the DESeqDataSet object to be loaded later without repeating the entire analysis.

Load it using:

```r
dds <- readRDS(
    "results/differential_expression/DESeq2_object.rds"
)
```

---

## 29. Understanding more complex experimental designs

Not every RNA-seq experiment contains only control and treated samples.

DESeq2 supports more complex designs through model formulas.

### 29.1 Simple two-condition experiment

```r
design = ~ Condition
```

Used to compare two experimental conditions.

### 29.2 Experiment with batch information

```r
design = ~ Batch + Condition
```

This includes batch and condition in the model.

The batch variable is accounted for when estimating the condition effect.

This requires an experimental design in which batch and condition can be distinguished.

### 29.3 Genotype experiment

```r
design = ~ Genotype
```

This compares expression across genotype groups.

### 29.4 Time-course experiment

```r
design = ~ Time
```

This models time as an experimental variable.

The interpretation depends on whether time is treated as a categorical or continuous variable.

### 29.5 Paired experimental design

If samples are collected from the same biological subjects under two conditions, subject identity may need to be included.

```r
design = ~ Subject + Condition
```

This accounts for subject-to-subject differences while estimating the condition effect.

### Important

The experimental design must reflect the actual study.

Do not include variables simply because they are available in the metadata.

A poorly specified design can lead to incorrect interpretation or an unestimable model.

---

## 30. Wald test and likelihood ratio test

DESeq2 supports different statistical tests.

### 30.1 Wald test

The Wald test is used by default in the standard DESeq2 workflow.

It tests whether a particular model coefficient differs from zero.

For example:

```r
dds <- DESeq(dds)
res <- results(dds)
```

This is appropriate for many standard comparisons, such as Treated versus Control.

### 30.2 Likelihood ratio test (LRT)

The likelihood ratio test compares two nested statistical models:

- A full model containing the variables of interest.
- A reduced model without the terms being tested.

Example:

```r
dds_lrt <- DESeq(
    dds,
    test = "LRT",
    reduced = ~ 1
)
```

This compares the full design against an intercept-only model.

For a design containing batch and condition:

```r
dds_lrt <- DESeq(
    dds,
    test = "LRT",
    reduced = ~ Batch
)
```

This tests whether adding Condition improves the model beyond Batch.

The LRT is useful for testing multiple coefficients together, such as an overall effect of a multi-level factor or interaction terms.

### Important

The Wald test and LRT answer different statistical questions.

Choose the test based on the research question rather than using both automatically.

---

## 31. Complete DESeq2 analysis script

The following script combines the main steps for a simple control-versus-treated bulk RNA-seq experiment.

Save it as:

```text
scripts/deseq2_analysis.R
```

```r
# --------------------------------------------------
# Bulk RNA-seq Differential Expression Analysis
# Using DESeq2
# --------------------------------------------------


# 1. Load packages

library(DESeq2)
library(ggplot2)


# 2. Set working directory

setwd("~/Embryo_RNAseq")


# 3. Create output directory

dir.create(
    "results/differential_expression",
    recursive = TRUE,
    showWarnings = FALSE
)


# 4. Import raw count matrix

counts <- read.csv(
    "results/prepared_data/raw_gene_count_matrix.csv",
    row.names = 1,
    check.names = FALSE
)


# 5. Convert to matrix

count_matrix <- as.matrix(counts)


# 6. Import sample metadata

metadata <- read.csv(
    "results/prepared_data/sample_metadata.csv",
    row.names = 1,
    check.names = FALSE
)


# 7. Check sample matching

stopifnot(
    all(colnames(count_matrix) == rownames(metadata))
)


# 8. Check count values

stopifnot(
    !anyNA(count_matrix),
    all(count_matrix >= 0),
    all(count_matrix %% 1 == 0),
    !anyDuplicated(rownames(count_matrix))
)


# 9. Convert condition to a factor

metadata$Condition <- factor(metadata$Condition)


# 10. Set reference condition

metadata$Condition <- relevel(
    metadata$Condition,
    ref = "Control"
)


# 11. Create DESeqDataSet

dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = metadata,
    design = ~ Condition
)


# 12. Filter very low-count genes

keep <- rowSums(counts(dds)) >= 10

dds <- dds[keep, ]


# 13. Run DESeq2

dds <- DESeq(dds)


# 14. Check size factors

sizeFactors(dds)


# 15. Plot dispersion estimates

pdf(
    "results/differential_expression/dispersion_plot.pdf"
)

plotDispEsts(dds)

dev.off()


# 16. Extract differential expression results

res <- results(
    dds,
    contrast = c("Condition", "Treated", "Control"),
    alpha = 0.05
)


# 17. Convert results to a data frame

res_df <- as.data.frame(res)

res_df$Gene <- rownames(res_df)


# 18. Extract significant genes

sig_genes <- res_df[
    !is.na(res_df$padj) &
    res_df$padj < 0.05,
]


# 19. Extract upregulated genes

upregulated <- sig_genes[
    sig_genes$log2FoldChange > 0,
]


# 20. Extract downregulated genes

downregulated <- sig_genes[
    sig_genes$log2FoldChange < 0,
]


# 21. Sort results by adjusted p-value

sig_genes <- sig_genes[
    order(sig_genes$padj),
]

upregulated <- upregulated[
    order(upregulated$padj),
]

downregulated <- downregulated[
    order(downregulated$padj),
]


# 22. Extract normalised counts

normalized_counts <- counts(
    dds,
    normalized = TRUE
)


# 23. Variance-stabilising transformation

vsd <- vst(
    dds,
    blind = FALSE
)


# 24. Generate PCA plot

pdf(
    "results/differential_expression/PCA_plot.pdf"
)

plotPCA(
    vsd,
    intgroup = "Condition"
)

dev.off()


# 25. Generate MA plot

pdf(
    "results/differential_expression/MA_plot.pdf"
)

plotMA(
    res,
    ylim = c(-5, 5)
)

dev.off()


# 26. Export all results

write.csv(
    res_df,
    "results/differential_expression/DESeq2_all_results.csv",
    row.names = FALSE
)


# 27. Export significant genes

write.csv(
    sig_genes,
    "results/differential_expression/DESeq2_significant_genes.csv",
    row.names = FALSE
)


# 28. Export upregulated genes

write.csv(
    upregulated,
    "results/differential_expression/DESeq2_upregulated_genes.csv",
    row.names = FALSE
)


# 29. Export downregulated genes

write.csv(
    downregulated,
    "results/differential_expression/DESeq2_downregulated_genes.csv",
    row.names = FALSE
)


# 30. Export normalised counts

write.csv(
    as.data.frame(normalized_counts),
    "results/differential_expression/DESeq2_normalized_counts.csv"
)


# 31. Save DESeq2 object

saveRDS(
    dds,
    "results/differential_expression/DESeq2_object.rds"
)


# 32. Print summary

cat("Total genes tested:", nrow(res_df), "\n")

cat("Significant genes:", nrow(sig_genes), "\n")

cat("Upregulated genes:", nrow(upregulated), "\n")

cat("Downregulated genes:", nrow(downregulated), "\n")


# --------------------------------------------------
# End of DESeq2 analysis
# --------------------------------------------------
```

### Important assumptions in this script

- The experiment contains `Control` and `Treated` samples.
- The metadata contains a column named `Condition`.
- The raw count matrix contains integer counts.
- The count matrix and metadata have matching sample names and order.
- The design is a simple two-condition comparison.
- The minimum total-count filter is an example and should be evaluated for the dataset.

For an experiment with additional variables, change the design formula and results contrast accordingly.

---

## 32. Common problems and troubleshooting

### Problem 1: DESeq2 reports that counts are not integers

Possible cause:

- TPM or FPKM values were imported.
- Normalised counts were used instead of raw counts.
- The wrong input file was selected.

Solution:

Use the original raw integer count matrix generated by featureCounts or another appropriate quantification method.

### Problem 2: Sample names do not match

Check:

```r
colnames(count_matrix)

rownames(metadata)
```

Reorder metadata only after confirming that the sample identifiers correspond correctly:

```r
metadata <- metadata[colnames(count_matrix), , drop = FALSE]
```

### Problem 3: Reference level does not exist

If this command fails:

```r
metadata$Condition <- relevel(
    metadata$Condition,
    ref = "Control"
)
```

Check the actual factor levels:

```r
levels(metadata$Condition)
```

Use the correct condition name.

### Problem 4: Model matrix is not full rank

This may happen when experimental variables are confounded.

For example, if all control samples belong to Batch1 and all treated samples belong to Batch2, treatment and batch cannot be separated.

Review the experimental design and metadata.

### Problem 5: No significant genes are identified

Possible reasons include:

- Small biological effect sizes.
- High variability between replicates.
- Insufficient biological replication.
- Low sequencing depth.
- Poor sample quality.
- A genuinely limited transcriptional response.

Do not change statistical thresholds repeatedly just to obtain significant genes.

Investigate the dataset and report the findings honestly.

### Problem 6: Many genes have NA adjusted p-values

Check:

- Genes with zero counts.
- Independent filtering.
- Cook's distance outliers.
- Low mean normalised counts.

Inspect the results table rather than automatically replacing missing values.

### Problem 7: PCA samples do not group by condition

Possible explanations include:

- Biological variability.
- Batch effects.
- Incorrect sample metadata.
- Sample swaps.
- Outlier samples.
- A weak treatment effect.

PCA should be interpreted alongside the experimental design and other quality-control results.

### Problem 8: Too few biological replicates

Differential expression analysis requires biological replication to estimate variability reliably.

Technical replicates do not replace independent biological replicates.

The number of biological replicates should be planned according to the expected variability, effect size and statistical power.

---

## 33. Best practices

- Use raw integer counts as DESeq2 input.
- Check sample names and metadata before analysis.
- Use a design formula that reflects the experiment.
- Include relevant batch or subject variables when justified.
- Ensure the experimental design is estimable.
- Use biological replicates to estimate variability.
- Inspect dispersion estimates.
- Interpret log2 fold changes in the correct comparison direction.
- Use adjusted p-values rather than relying only on unadjusted p-values.
- Report the statistical test and significance threshold.
- Do not interpret statistical significance as proof of biological importance.
- Use shrunken fold changes for effect-size visualisation and ranking.
- Preserve the original count matrix.
- Save the DESeq2 object, results and analysis script.
- Record R and package versions for reproducibility.

---

## 34. Chapter summary

In this chapter, we covered:

- Differential gene expression analysis.
- Introduction to DESeq2.
- Negative binomial statistical modelling.
- Size-factor normalisation.
- Dispersion estimation.
- Generalised linear models.
- Installing and loading DESeq2.
- Importing count matrices and sample metadata.
- Creating a DESeqDataSet.
- Filtering low-count genes.
- Running the DESeq2 workflow.
- Extracting differential expression results.
- Interpreting log2 fold changes.
- Understanding p-values and adjusted p-values.
- Selecting significant, upregulated and downregulated genes.
- Understanding missing result values.
- Log2 fold-change shrinkage.
- Normalised counts and variance-stabilising transformation.
- PCA, MA plots, volcano plots and heatmaps.
- Exporting results.
- Understanding experimental design and statistical tests.
- Common troubleshooting steps.

The main outcome of this chapter is a differential expression results table identifying genes with evidence of expression changes between experimental conditions.

These results can be used for downstream biological interpretation and pathway analysis.

---

## 35. References and documentation

1. DESeq2 — Official Bioconductor vignette:
   https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html

2. DESeq2 — Bioconductor package:
   https://bioconductor.org/packages/DESeq2/

3. Love, M. I., Huber, W., and Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology.
   https://doi.org/10.1186/s13059-014-0550-8

4. apeglm — Adaptive shrinkage estimation:
   https://bioconductor.org/packages/apeglm/

5. Bioconductor installation instructions:
   https://bioconductor.org/install/

6. ggplot2 documentation:
   https://ggplot2.tidyverse.org/

7. pheatmap documentation:
   https://cran.r-project.org/package=pheatmap

---

**End of Chapter 09**
