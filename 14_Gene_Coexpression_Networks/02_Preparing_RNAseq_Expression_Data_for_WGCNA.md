
# Chapter 02 — Preparing RNA-seq Expression Data for WGCNA

## 1. Introduction

Before constructing a gene co-expression network, RNA-seq data must be prepared carefully.

WGCNA identifies relationships between genes by calculating correlations across samples. Therefore, the quality, normalisation and organisation of the expression matrix directly influence the resulting network.

The preparation process includes:

1. Importing gene-level count data.
2. Importing sample metadata.
3. Checking sample identifiers.
4. Removing genes with very low expression.
5. Normalising and transforming RNA-seq counts.
6. Identifying low-quality genes and samples.
7. Examining sample outliers.
8. Evaluating batch effects.
9. Selecting informative genes.
10. Creating the final expression matrix for WGCNA.

The main objective is to produce a clean expression matrix containing informative genes and reliable samples.

---

## 2. Understanding the Input Data

A typical bulk RNA-seq experiment produces two important files:

- A gene expression count matrix.
- A sample metadata file.

Both files are required to prepare the data correctly.

### 2.1 Gene expression count matrix

The count matrix contains the number of sequencing reads assigned to each gene in each sample.

Example:

| Gene | Sample_1 | Sample_2 | Sample_3 | Sample_4 |
|---|---:|---:|---:|---:|
| Gene_A | 120 | 150 | 180 | 210 |
| Gene_B | 85 | 90 | 110 | 130 |
| Gene_C | 0 | 2 | 1 | 0 |
| Gene_D | 450 | 390 | 520 | 610 |
| Gene_E | 15 | 20 | 25 | 30 |

These are raw counts, not normalised expression values.

The values represent the number of reads or fragments assigned to each gene, depending on the quantification method.

### 2.2 Sample metadata

Metadata describes the biological and technical characteristics of each sample.

Example:

| Sample_ID | Condition | Developmental_Stage | Batch |
|---|---|---|---|
| Sample_1 | Control | Early | Batch_1 |
| Sample_2 | Control | Early | Batch_2 |
| Sample_3 | Treatment | Late | Batch_1 |
| Sample_4 | Treatment | Late | Batch_2 |

Metadata is important because it allows expression patterns to be compared with biological traits.

It also helps identify possible confounding variables.

### 2.3 Why are both files important?

The count matrix provides gene-expression measurements.

The metadata provides information about the samples.

Without correctly matched metadata, it may be impossible to interpret whether a module is associated with treatment, developmental stage, tissue type or another biological characteristic.

---

## 3. Understand the Matrix Orientation

This is particularly important when preparing data for WGCNA.

Many RNA-seq tools use an expression matrix arranged as:

- Rows = genes.
- Columns = samples.

However, WGCNA expects:

- Rows = samples.
- Columns = genes.

The final expression matrix must therefore be transposed when starting from a conventional gene-by-sample count matrix.

### 3.1 Example

Original RNA-seq count matrix:

| Gene | Sample_1 | Sample_2 | Sample_3 |
|---|---:|---:|---:|
| Gene_A | 100 | 120 | 150 |
| Gene_B | 50 | 65 | 80 |
| Gene_C | 200 | 180 | 220 |

WGCNA expression matrix:

| Sample | Gene_A | Gene_B | Gene_C |
|---|---:|---:|---:|
| Sample_1 | 100 | 50 | 200 |
| Sample_2 | 120 | 65 | 180 |
| Sample_3 | 150 | 80 | 220 |

Each row now represents one biological sample.

Each column represents one gene.

**Remember:** WGCNA uses samples as rows and genes as columns.

---

## 4. Create the Project Directory

Organise the analysis files before starting.

In Ubuntu:

```bash
mkdir -p ~/WGCNA_Analysis/data
mkdir -p ~/WGCNA_Analysis/results
mkdir -p ~/WGCNA_Analysis/scripts
mkdir -p ~/WGCNA_Analysis/plots
```

Navigate into the project:

```bash
cd ~/WGCNA_Analysis
```

Check the directory structure:

```bash
tree
```

If `tree` is not installed:

```bash
sudo apt update
sudo apt install tree
```

A suggested structure:

```text
WGCNA_Analysis/
|
├── data/
│   ├── gene_counts.csv
│   └── sample_metadata.csv
│
├── results/
│   ├── normalised_expression.csv
│   └── final_WGCNA_expression_matrix.csv
│
├── scripts/
│   └── prepare_WGCNA_data.R
│
└── plots/
    ├── sample_clustering.png
    └── expression_QC.png
```

Keep the original count matrix unchanged.

Store processed data separately so that the analysis can be reproduced.

---

## 5. Load the Required R Packages

The following packages are useful for preparing RNA-seq data for WGCNA.

| Package | Purpose |
|---|---|
| DESeq2 | RNA-seq normalisation and variance-stabilising transformation |
| edgeR | Expression filtering and log-count-per-million transformation |
| WGCNA | Network quality checks and co-expression analysis |
| ggplot2 | Data visualisation |
| pheatmap | Expression heatmaps |
| matrixStats | Efficient calculation of row and column statistics |

Install Bioconductor if it is not already available:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
```

Install the packages:

```r
BiocManager::install(c(
  "DESeq2",
  "edgeR"
))
```

Install CRAN packages:

```r
install.packages(c(
  "WGCNA",
  "ggplot2",
  "pheatmap",
  "matrixStats"
))
```

Load the packages:

```r
library(DESeq2)
library(edgeR)
library(WGCNA)
library(ggplot2)
library(pheatmap)
library(matrixStats)
```

Check package versions:

```r
packageVersion("DESeq2")
packageVersion("edgeR")
packageVersion("WGCNA")
```

Recording package versions helps maintain reproducibility.

---

## 6. Import the Count Matrix

Assume the raw gene-count file is named:

`gene_counts.csv`

The first column contains gene identifiers, and the remaining columns contain sample counts.

Read the file:

```r
counts <- read.csv(
  "data/gene_counts.csv",
  row.names = 1,
  check.names = FALSE
)
```

Inspect the data:

```r
head(counts)
```

Check the dimensions:

```r
dim(counts)
```

Check the first few gene identifiers:

```r
head(rownames(counts))
```

Check the sample names:

```r
colnames(counts)
```

### 6.1 Check whether the count matrix contains numeric values

```r
str(counts)
```

RNA-seq count matrices should contain numeric count values.

Check for missing values:

```r
sum(is.na(counts))
```

Check for negative values:

```r
sum(as.matrix(counts) < 0, na.rm = TRUE)
```

Check whether values are integers:

```r
all(
  as.matrix(counts) == floor(as.matrix(counts)),
  na.rm = TRUE
)
```

For conventional gene-level raw count data, counts should be non-negative integers.

If the input contains estimated transcript abundances or fractional estimated counts, use a workflow appropriate to the quantification method rather than assuming they are ordinary integer counts.

### 6.2 Convert the count matrix to a numeric matrix

```r
counts <- as.matrix(counts)

storage.mode(counts) <- "numeric"
```

Check again:

```r
class(counts)
```

Expected matrix class:

```text
matrix
```

### 6.3 Check duplicate gene identifiers

```r
sum(duplicated(rownames(counts)))
```

Duplicate identifiers can create problems during downstream analysis.

Do not automatically remove duplicate rows without understanding why they occur.

Possible reasons include:

- Multiple transcript records mapped to the same gene.
- Repeated annotation identifiers.
- Incorrect file formatting.
- Different versions of a gene annotation database.

If the data represent transcript-level quantification, decide whether and how to summarise transcripts to genes before proceeding.

For gene-level WGCNA, a consistent gene-level expression matrix is generally easier to interpret.

---

## 7. Import Sample Metadata

Read the metadata file:

```r
sample_metadata <- read.csv(
  "data/sample_metadata.csv",
  row.names = 1
)
```

Inspect the metadata:

```r
head(sample_metadata)
```

Check its structure:

```r
str(sample_metadata)
```

Check the sample identifiers:

```r
rownames(sample_metadata)
```

The metadata row names must correspond to the sample names in the count matrix.

### 7.1 Check sample identifiers

```r
all(colnames(counts) %in% rownames(sample_metadata))
```

This should return:

```text
TRUE
```

Check whether the two files contain exactly the same samples:

```r
setequal(
  colnames(counts),
  rownames(sample_metadata)
)
```

This should also return `TRUE`.

If it returns `FALSE`, investigate the differences before continuing.

Find samples missing from metadata:

```r
setdiff(
  colnames(counts),
  rownames(sample_metadata)
)
```

Find samples present in metadata but missing from the count matrix:

```r
setdiff(
  rownames(sample_metadata),
  colnames(counts)
)
```

### 7.2 Reorder metadata to match the count matrix

Even if the identifiers match, the sample order may be different.

Reorder metadata:

```r
sample_metadata <- sample_metadata[
  colnames(counts),
  ,
  drop = FALSE
]
```

Confirm the order:

```r
identical(
  colnames(counts),
  rownames(sample_metadata)
)
```

This should return:

```text
TRUE
```

**Important:** Never assume that the order of samples in two files is identical.

Incorrect sample matching can produce misleading results throughout the analysis.

---

## 8. Check Sample Information

Before normalisation, inspect the metadata.

For example:

```r
table(sample_metadata$Condition)
```

Check developmental stages:

```r
table(sample_metadata$Developmental_Stage)
```

Check sequencing batches:

```r
table(sample_metadata$Batch)
```

Check whether any metadata values are missing:

```r
colSums(is.na(sample_metadata))
```

Convert categorical variables into factors:

```r
sample_metadata$Condition <- factor(
  sample_metadata$Condition
)

sample_metadata$Developmental_Stage <- factor(
  sample_metadata$Developmental_Stage
)

sample_metadata$Batch <- factor(
  sample_metadata$Batch
)
```

Check the metadata again:

```r
str(sample_metadata)
```

This helps ensure that experimental variables are represented correctly.

---

## 9. Remove Genes with Very Low Expression

Genes with extremely low expression across nearly all samples provide little reliable information for correlation-based network analysis.

Keeping too many low-expression genes can:

- Increase computational requirements.
- Add noisy expression profiles.
- Produce unstable correlations.
- Increase the number of uninformative genes in the network.

Therefore, expression filtering is an important preparation step.

### 9.1 Why use expression filtering?

Consider this example:

| Gene | Sample_1 | Sample_2 | Sample_3 | Sample_4 |
|---|---:|---:|---:|---:|
| Gene_A | 120 | 150 | 180 | 210 |
| Gene_B | 80 | 90 | 110 | 130 |
| Gene_C | 0 | 0 | 1 | 0 |
| Gene_D | 2 | 0 | 1 | 1 |

Genes C and D have very low expression.

Their measurements may be dominated by sampling noise.

Filtering can remove genes that are unlikely to provide useful information.

### 9.2 Use edgeR filterByExpr()

The `filterByExpr()` function provides a data-driven method for identifying genes with sufficient expression.

It considers library sizes and, when supplied, the experimental group structure.

Create a DGEList object:

```r
dge <- DGEList(
  counts = counts
)
```

Define the experimental groups:

```r
group <- sample_metadata$Condition
```

Filter genes:

```r
keep_genes <- filterByExpr(
  dge,
  group = group
)
```

Check how many genes pass filtering:

```r
table(keep_genes)
```

Retain the filtered genes:

```r
counts_filtered <- counts[
  keep_genes,
  ,
  drop = FALSE
]
```

Check the new dimensions:

```r
dim(counts_filtered)
```

### 9.3 When should filtering groups be selected carefully?

If the dataset contains several developmental stages, tissues or treatment groups, filtering only by one variable may not reflect the complete experimental design.

Consider the biological groups that need to be retained.

For example, if developmental stage is important, filtering may need to account for stage-specific expression patterns.

A gene expressed only during a particular developmental stage should not be removed simply because it is absent from other stages.

Use a filtering strategy that preserves biologically relevant expression patterns.

---

## 10. Normalisation and Transformation of RNA-seq Counts

Raw RNA-seq counts should not be used directly for WGCNA.

The counts are influenced by sequencing depth and other technical factors.

WGCNA requires expression measurements that are suitable for calculating relationships across samples.

Two commonly used approaches are:

1. DESeq2 variance-stabilising transformation.
2. edgeR log-counts-per-million transformation.

### 10.1 Why transform RNA-seq counts?

RNA-seq counts typically show a mean-dependent variance.

Highly expressed genes can have greater absolute variability than lowly expressed genes.

This can influence correlation calculations.

A suitable transformation reduces the dependence of variance on the mean and produces expression values more appropriate for correlation-based analysis.

### 10.2 Method 1: DESeq2 variance-stabilising transformation

DESeq2 estimates size factors to account for differences in sequencing depth.

It then provides transformations that stabilise the variance across the expression range.

Create a DESeqDataSet:

```r
dds <- DESeqDataSetFromMatrix(
  countData = round(counts_filtered),
  colData = sample_metadata,
  design = ~ Condition
)
```

The design should reflect the experimental structure.

For a more complex experiment, the design may include additional biological variables or blocking factors, provided they are estimable from the study design.

Estimate size factors:

```r
dds <- estimateSizeFactors(dds)
```

Perform variance-stabilising transformation:

```r
vsd <- vst(
  dds,
  blind = FALSE
)
```

Extract transformed expression values:

```r
vst_expression <- assay(vsd)
```

Inspect the transformed matrix:

```r
dim(vst_expression)
head(vst_expression[, 1:4])
```

The matrix currently has:

- Genes in rows.
- Samples in columns.

This is still the conventional RNA-seq orientation.

### 10.3 What does blind = FALSE mean?

The `blind` argument controls whether the transformation estimates dispersion without using the experimental design.

With:

```r
blind = FALSE
```

the transformation uses the design information when estimating the dispersion trend.

This is often suitable when the experimental design is known and many genes are expected to differ between conditions.

It does not remove the condition effect from the expression matrix.

It also does not perform batch correction.

### 10.4 Important note about the design formula

For example:

```r
design = ~ Condition
```

is suitable only when condition is the relevant design variable.

If the experiment contains batch effects or repeated measurements, the design must be adapted to the actual experimental structure.

Do not include variables that are completely confounded.

For example, if every control sample belongs to Batch 1 and every treated sample belongs to Batch 2, condition and batch cannot be separated statistically using that design.

### 10.5 Method 2: edgeR log-counts-per-million

An alternative is to use edgeR's TMM normalisation followed by log-counts-per-million transformation.

Create a DGEList using the filtered counts:

```r
dge <- DGEList(
  counts = counts_filtered,
  group = group
)
```

Calculate normalisation factors:

```r
dge <- calcNormFactors(
  dge,
  method = "TMM"
)
```

Calculate log-CPM values:

```r
logCPM <- cpm(
  dge,
  log = TRUE,
  prior.count = 2
)
```

Inspect the output:

```r
dim(logCPM)
head(logCPM[, 1:4])
```

TMM adjusts for compositional differences between libraries.

The log transformation helps make expression values more suitable for downstream correlation analysis.

### 10.6 Which transformation should be selected?

| Method | Package | Main purpose |
|---|---|---|
| VST | DESeq2 | Stabilises variance across expression levels |
| rlog | DESeq2 | Regularised log transformation, particularly useful for smaller datasets |
| logCPM | edgeR | Log-transformed counts per million after library normalisation |

Choose one appropriate transformation for the analysis.

Do not apply VST and then apply logCPM to the same expression matrix.

They are alternative approaches, not consecutive steps.

---

## 11. Check the Expression Distribution

After transformation, inspect the expression values.

For this example, use the VST matrix:

```r
boxplot(
  vst_expression,
  las = 2,
  main = "VST Expression Distribution",
  ylab = "Transformed Expression"
)
```

The boxplots help identify whether some samples have unusually different expression distributions.

### 11.1 Compare distributions using density plots

Convert the matrix into a long-format data frame:

```r
expression_df <- as.data.frame(vst_expression)

expression_df$Gene <- rownames(expression_df)

expression_long <- reshape(
  expression_df,
  varying = colnames(vst_expression),
  v.names = "Expression",
  timevar = "Sample",
  times = colnames(vst_expression),
  direction = "long"
)
```

Plot the distributions:

```r
ggplot(
  expression_long,
  aes(
    x = Expression,
    colour = Sample
  )
) +
  geom_density() +
  theme_classic() +
  labs(
    title = "Expression Distribution Across Samples",
    x = "VST Expression",
    y = "Density"
  )
```

Check whether the samples have broadly comparable expression distributions.

Large differences may indicate technical problems or unusual biological samples.

Do not remove samples based on a single plot without investigating the reason.

---

## 12. Identify Low-Quality Genes and Samples

WGCNA provides a function called `goodSamplesGenes()`.

It checks for genes and samples with excessive missing values or zero-variance expression.

This is an important quality-control step before network construction.

### 12.1 Prepare the expression matrix

WGCNA expects samples in rows and genes in columns.

Transpose the VST expression matrix:

```r
datExpr <- t(vst_expression)
```

Inspect the dimensions:

```r
dim(datExpr)
```

The rows should now represent samples.

The columns should represent genes.

Check the first few rows:

```r
head(datExpr[, 1:5])
```

### 12.2 Run goodSamplesGenes()

```r
gsg <- goodSamplesGenes(
  datExpr,
  verbose = 3
)
```

Inspect the result:

```r
gsg$allOK
```

If this returns `TRUE`, no additional filtering is indicated by these checks.

If it returns `FALSE`, inspect the flagged genes and samples.

### 12.3 Remove flagged genes and samples

```r
if (!gsg$allOK) {
  datExpr <- datExpr[
    gsg$goodSamples,
    gsg$goodGenes
  ]
}
```

Check the dimensions again:

```r
dim(datExpr)
```

**Important:** `goodSamplesGenes()` does not replace complete sample quality control.

It does not detect every possible outlier, batch effect or biological problem.

---

## 13. Identify Sample Outliers

Outlier samples can strongly influence correlation estimates.

For example, one unusual sample may produce misleading relationships between many genes.

Sample clustering helps identify samples with expression profiles that differ substantially from the rest.

### 13.1 Calculate sample distances

```r
sample_tree <- hclust(
  dist(datExpr),
  method = "average"
)
```

Plot the dendrogram:

```r
plot(
  sample_tree,
  main = "Sample Clustering to Detect Outliers",
  xlab = "",
  sub = "",
  cex = 0.8
)
```

Samples with very different expression profiles may appear on long branches.

However, a distant sample is not automatically an error.

It may represent genuine biological variation.

### 13.2 Add sample traits to the dendrogram

Create a trait data frame:

```r
trait_data <- sample_metadata[
  rownames(datExpr),
  ,
  drop = FALSE
]
```

Check the alignment:

```r
identical(
  rownames(datExpr),
  rownames(trait_data)
)
```

This should return `TRUE`.

Convert a categorical trait into numerical values for a simple visual annotation:

```r
condition_numeric <- as.numeric(
  factor(trait_data$Condition)
)

trait_colors <- numbers2colors(
  condition_numeric,
  signed = FALSE
)
```

Plot the sample tree with the trait colours:

```r
plotDendroAndColors(
  sample_tree,
  colors = trait_colors,
  groupLabels = "Condition",
  main = "Sample Clustering with Condition"
)
```

This helps determine whether samples cluster according to the experimental condition or another factor.

### 13.3 When should an outlier be removed?

Investigate an unusual sample using:

- Sequencing quality reports.
- Library size.
- Mapping statistics.
- Sample identity.
- PCA.
- Sample metadata.
- Experimental records.
- Biological plausibility.

Remove a sample only when there is a defensible reason.

Document the decision and retain the original data.

---

## 14. Evaluate Batch Effects

Batch effects are systematic technical differences between groups of samples.

They can arise from:

- Different sequencing runs.
- Different library preparation dates.
- Different operators.
- Different reagent batches.
- Different sequencing platforms.

Batch effects can produce artificial gene correlations.

### 14.1 Why do batch effects matter for WGCNA?

Suppose samples were processed in two batches.

Genes affected by the same technical variation may show similar expression patterns.

WGCNA may group these genes into a module even if the relationship is not biologically meaningful.

### 14.2 Inspect batch distribution

```r
table(
  sample_metadata$Batch,
  sample_metadata$Condition
)
```

This table helps determine whether batches are balanced across conditions.

### 14.3 Visualise batch effects using PCA

PCA can help identify major sources of variation.

```r
pca_result <- prcomp(
  t(vst_expression),
  scale. = FALSE
)
```

Create a PCA data frame:

```r
pca_df <- data.frame(
  PC1 = pca_result$x[, 1],
  PC2 = pca_result$x[, 2],
  Sample = rownames(pca_result$x)
)

pca_df$Condition <- sample_metadata[
  pca_df$Sample,
  "Condition"
]

pca_df$Batch <- sample_metadata[
  pca_df$Sample,
  "Batch"
]
```

Plot by condition:

```r
ggplot(
  pca_df,
  aes(
    x = PC1,
    y = PC2,
    colour = Condition
  )
) +
  geom_point(size = 3) +
  theme_classic() +
  labs(
    title = "PCA of RNA-seq Samples by Condition"
  )
```

Plot by batch:

```r
ggplot(
  pca_df,
  aes(
    x = PC1,
    y = PC2,
    colour = Batch
  )
) +
  geom_point(size = 3) +
  theme_classic() +
  labs(
    title = "PCA of RNA-seq Samples by Batch"
  )
```

If samples separate strongly by batch, investigate the source of the variation.

### 14.4 Should batch effects be removed?

Batch correction may be appropriate when:

- Batch effects are present.
- Batch and biological condition are not completely confounded.
- The correction method preserves the biological variation of interest.

However, batch correction should not be applied automatically.

It can remove meaningful biological variation if the model is incorrectly specified.

For example, if developmental stage is the biological variable of interest, the correction strategy must preserve stage-associated expression patterns.

Possible approaches include:

- Including batch in the transformation or modelling design where appropriate.
- Using `limma::removeBatchEffect()` for suitable transformed expression data.
- Using other methods designed for the experimental structure.

Do not use batch correction to conceal a completely confounded experimental design.

Also, do not use batch-corrected expression values as a substitute for the statistical modelling required in differential expression analysis.

---

## 15. Select Informative Genes for Network Construction

A complete RNA-seq dataset may contain tens of thousands of genes.

Not all genes provide useful information for co-expression analysis.

After low-expression filtering, it may be useful to select genes with informative expression variability.

### 15.1 Why select variable genes?

Genes with almost identical expression values across all samples provide little information for identifying relationships.

Genes with meaningful variation may be more informative for network construction.

However, excessive filtering can remove biologically important genes.

### 15.2 Calculate gene variance

Using the WGCNA-oriented expression matrix:

```r
gene_variance <- apply(
  datExpr,
  2,
  var,
  na.rm = TRUE
)
```

Inspect the variance distribution:

```r
summary(gene_variance)
```

Plot the distribution:

```r
hist(
  gene_variance,
  breaks = 50,
  main = "Gene Expression Variance",
  xlab = "Variance"
)
```

### 15.3 Select highly variable genes

For a large dataset, selecting a defined number of the most variable genes may reduce computational requirements.

For example, select the 5,000 most variable genes:

```r
number_of_genes <- min(
  5000,
  ncol(datExpr)
)

selected_genes <- names(
  sort(
    gene_variance,
    decreasing = TRUE
  )
)[seq_len(number_of_genes)]

datExpr_filtered <- datExpr[
  ,
  selected_genes,
  drop = FALSE
]
```

The value of 5,000 is an example, not a universal recommendation.

The appropriate number depends on:

- Dataset size.
- Biological question.
- Number of samples.
- Expression variability.
- Computational resources.
- Expected network complexity.

For some datasets, retaining all adequately expressed, informative genes may be preferable.

### 15.4 Important caution

Selecting genes only because they are differentially expressed between conditions can bias the network.

Co-expression analysis should not automatically be restricted to differentially expressed genes.

A gene can show little difference between two group averages but still display informative variation across samples.

Filtering should be based on expression quality and a defensible analysis objective.

---

## 16. Prepare the Final WGCNA Expression Matrix

After filtering, transformation and quality control, create the final expression matrix.

For this example, use the selected VST expression matrix:

```r
final_expression <- datExpr_filtered
```

Check the dimensions:

```r
dim(final_expression)
```

Check the orientation:

```r
head(rownames(final_expression))
head(colnames(final_expression))
```

Confirm that:

- Rows represent samples.
- Columns represent genes.
- Expression values are numeric.
- Gene identifiers are unique.
- Sample identifiers are correct.
- Missing values have been investigated.

Check missing values:

```r
sum(is.na(final_expression))
```

Check zero-variance genes:

```r
sum(
  apply(
    final_expression,
    2,
    var
  ) == 0
)
```

Check sample metadata alignment:

```r
final_metadata <- sample_metadata[
  rownames(final_expression),
  ,
  drop = FALSE
]

identical(
  rownames(final_expression),
  rownames(final_metadata)
)
```

The result should be `TRUE`.

---

## 17. Save the Processed Data

Save the final expression matrix:

```r
write.csv(
  final_expression,
  "results/final_WGCNA_expression_matrix.csv",
  quote = FALSE
)
```

Save the corresponding metadata:

```r
write.csv(
  final_metadata,
  "results/final_WGCNA_sample_metadata.csv",
  quote = FALSE
)
```

Save an R object containing the processed data:

```r
saveRDS(
  list(
    expression = final_expression,
    metadata = final_metadata
  ),
  "results/processed_WGCNA_data.rds"
)
```

RDS files preserve R object structure and data types.

Load the saved object later:

```r
processed_data <- readRDS(
  "results/processed_WGCNA_data.rds"
)

final_expression <- processed_data$expression

final_metadata <- processed_data$metadata
```

---

## 18. Complete Data Preparation Workflow

The following code brings together the main preparation steps.

It assumes:

- `gene_counts.csv` contains raw gene-level integer counts.
- `sample_metadata.csv` contains matching sample identifiers.
- Metadata includes a column named `Condition`.
- The count matrix has genes in rows and samples in columns.

Replace the input filenames and metadata columns with those from the actual experiment.

```r
# ==========================================
# WGCNA RNA-seq Data Preparation
# ==========================================

# 1. Load packages

library(DESeq2)
library(edgeR)
library(WGCNA)

# 2. Import data

counts <- read.csv(
  "data/gene_counts.csv",
  row.names = 1,
  check.names = FALSE
)

sample_metadata <- read.csv(
  "data/sample_metadata.csv",
  row.names = 1
)

# 3. Convert count matrix to numeric matrix

counts <- as.matrix(counts)

storage.mode(counts) <- "numeric"

# 4. Basic count checks

stopifnot(
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == floor(counts)),
  !anyDuplicated(rownames(counts)),
  !anyDuplicated(colnames(counts))
)

# 5. Check sample matching

stopifnot(
  setequal(
    colnames(counts),
    rownames(sample_metadata)
  )
)

# 6. Reorder metadata

sample_metadata <- sample_metadata[
  colnames(counts),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    colnames(counts),
    rownames(sample_metadata)
  )
)

# 7. Define experimental group

sample_metadata$Condition <- factor(
  sample_metadata$Condition
)

# 8. Filter low-expression genes

dge <- DGEList(
  counts = counts
)

keep_genes <- filterByExpr(
  dge,
  group = sample_metadata$Condition
)

counts_filtered <- counts[
  keep_genes,
  ,
  drop = FALSE
]

# 9. Create DESeq2 dataset

dds <- DESeqDataSetFromMatrix(
  countData = round(counts_filtered),
  colData = sample_metadata,
  design = ~ Condition
)

# 10. Estimate size factors

dds <- estimateSizeFactors(dds)

# 11. Apply variance-stabilising transformation

vsd <- vst(
  dds,
  blind = FALSE
)

vst_expression <- assay(vsd)

# 12. Transpose for WGCNA

datExpr <- t(vst_expression)

# 13. Check genes and samples

gsg <- goodSamplesGenes(
  datExpr,
  verbose = 3
)

if (!gsg$allOK) {
  datExpr <- datExpr[
    gsg$goodSamples,
    gsg$goodGenes
  ]
}

# 14. Re-align metadata

sample_metadata <- sample_metadata[
  rownames(datExpr),
  ,
  drop = FALSE
]

# 15. Calculate gene variance

gene_variance <- apply(
  datExpr,
  2,
  var,
  na.rm = TRUE
)

# 16. Select variable genes

number_of_genes <- min(
  5000,
  ncol(datExpr)
)

selected_genes <- names(
  sort(
    gene_variance,
    decreasing = TRUE
  )
)[seq_len(number_of_genes)]

final_expression <- datExpr[
  ,
  selected_genes,
  drop = FALSE
]

# 17. Final checks

stopifnot(
  all(is.finite(final_expression)),
  !anyDuplicated(colnames(final_expression)),
  !anyDuplicated(rownames(final_expression))
)

# 18. Save outputs

write.csv(
  final_expression,
  "results/final_WGCNA_expression_matrix.csv",
  quote = FALSE
)

write.csv(
  sample_metadata,
  "results/final_WGCNA_sample_metadata.csv",
  quote = FALSE
)

saveRDS(
  list(
    expression = final_expression,
    metadata = sample_metadata
  ),
  "results/processed_WGCNA_data.rds"
)

# 19. Record software information

writeLines(
  capture.output(sessionInfo()),
  "results/sessionInfo.txt"
)
```

**Important:** The complete script is a starting template for a simple bulk RNA-seq experiment. Adapt the design formula, filtering groups, batch strategy and gene-selection approach to the actual experimental design. The example does not automatically identify or correct outlier samples or batch effects.

---

## 19. Common Errors and Troubleshooting

| Problem | Possible reason | What to check |
|---|---|---|
| Sample identifiers do not match | Different naming conventions | Compare count-matrix columns and metadata row names |
| Non-numeric values in count matrix | Incorrect file formatting | Inspect imported data using `str()` |
| Negative counts | Incorrect input file or data transformation | Confirm that the file contains raw counts |
| Duplicate gene IDs | Annotation or transcript-to-gene mapping issue | Resolve identifiers appropriately |
| DESeq2 reports invalid counts | Non-integer or invalid count values | Check the original quantification output |
| Missing metadata | Incomplete sample information | Check all metadata columns |
| `filterByExpr()` removes too many genes | Filtering groups or expression criteria are unsuitable | Inspect group sizes and count distributions |
| VST reports insufficient information | Too few genes remain or the dataset is unsuitable | Check filtering and input dimensions |
| `goodSamplesGenes()` flags samples | Missing values or zero-variance features | Inspect flagged samples and genes |
| PCA shows strong batch separation | Technical variation may influence expression | Investigate batch distribution and experimental design |
| Sample dendrogram shows an unusual branch | Possible outlier or biological difference | Check sequencing QC and sample records |
| WGCNA input has incorrect dimensions | Matrix orientation is wrong | Transpose to samples × genes |
| Too many genes for available memory | Large expression matrix | Consider justified filtering or blockwise network construction |

---

## 20. Data Preparation Checklist

Before proceeding to network construction, confirm the following:

- [ ] Raw gene-level count matrix imported successfully.
- [ ] Sample metadata imported successfully.
- [ ] Gene identifiers checked for duplicates.
- [ ] Sample identifiers checked and matched.
- [ ] Metadata reordered to match the count matrix.
- [ ] Count values checked for missing, negative and non-integer values.
- [ ] Low-expression genes filtered.
- [ ] RNA-seq counts normalised and transformed.
- [ ] Expression distributions inspected.
- [ ] Low-quality genes and samples evaluated.
- [ ] Sample outliers investigated.
- [ ] Batch effects assessed.
- [ ] Informative genes selected using a defensible strategy.
- [ ] Final matrix contains samples in rows and genes in columns.
- [ ] Metadata aligned with the final expression matrix.
- [ ] Processed data and software information saved.

---

## 21. Key Concepts to Remember

| Concept | Meaning |
|---|---|
| Raw counts | Number of reads or fragments assigned to genes |
| Sample metadata | Information describing each biological or technical sample |
| Expression filtering | Removing genes with insufficient expression |
| Size-factor normalisation | Adjusting for differences in sequencing depth |
| TMM | Trimmed Mean of M-values normalisation method |
| VST | Variance-stabilising transformation |
| logCPM | Logarithm of counts per million |
| Sample outlier | Sample with an unusual expression profile |
| Batch effect | Systematic technical variation between sample groups |
| Gene variance | Measure of expression variability across samples |
| `goodSamplesGenes()` | WGCNA function for checking problematic samples and genes |
| `datExpr` | WGCNA expression matrix with samples in rows and genes in columns |

---

## 22. Chapter Summary

Preparing RNA-seq data correctly is essential for reliable WGCNA analysis.

In this chapter, we covered:

1. Understanding raw gene-count matrices and sample metadata.
2. Organising RNA-seq data in an analysis directory.
3. Importing and checking count data in R.
4. Matching sample identifiers.
5. Filtering low-expression genes.
6. Normalising and transforming RNA-seq counts using DESeq2 and edgeR.
7. Inspecting expression distributions.
8. Identifying problematic genes and samples.
9. Detecting sample outliers.
10. Evaluating batch effects.
11. Selecting informative genes.
12. Preparing the final WGCNA expression matrix.
13. Saving processed data and recording software versions.

The most important requirement is to prepare a reliable expression matrix with samples as rows and genes as columns.

The resulting matrix will be used in the next chapter to construct a gene co-expression network.

---

## 23. References and Documentation

### Software documentation

- WGCNA package:
  https://cran.r-project.org/package=WGCNA

- WGCNA official tutorials:
  https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/

- DESeq2:
  https://bioconductor.org/packages/DESeq2/

- edgeR:
  https://bioconductor.org/packages/edgeR/

### Important publications

- Langfelder P, Horvath S. (2008). WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics*, 9, 559.
  https://doi.org/10.1186/1471-2105-9-559

- Love MI, Huber W, Anders S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15, 550.
  https://doi.org/10.1186/s13059-014-0550-8

- Robinson MD, McCarthy DJ, Smyth GK. (2010). edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics*, 26(1), 139–140.
  https://doi.org/10.1093/bioinformatics/btp616
