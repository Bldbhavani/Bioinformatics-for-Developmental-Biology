
# 11. RNA-seq Count Data Normalisation and Expression Measures

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why RNA-seq count data require normalisation.
- Understand the effects of sequencing depth and library composition.
- Distinguish raw counts, CPM, RPKM, FPKM and TPM.
- Explain the difference between gene-length normalisation and library-size normalisation.
- Understand the DESeq2 median-of-ratios method.
- Understand edgeR's TMM normalisation method.
- Calculate normalised counts using DESeq2 and edgeR.
- Apply log transformations and variance stabilising transformations.
- Prepare normalised data for visualisation and sample-level quality control.
- Select an appropriate expression measure for a particular analysis.
- Avoid common mistakes when normalising RNA-seq data.

---

## 2. What is RNA-seq normalisation?

RNA sequencing produces a count for each gene in every sample.

For example, after gene-level quantification, a count matrix may look like this:

| Gene | Control_1 | Control_2 | Treated_1 | Treated_2 |
|---|---:|---:|---:|---:|
| Gene_A | 120 | 135 | 240 | 260 |
| Gene_B | 500 | 480 | 450 | 470 |
| Gene_C | 80 | 90 | 160 | 175 |
| Gene_D | 20 | 25 | 40 | 45 |

These values represent the number of sequencing reads or fragments assigned to each gene.

However, raw counts are affected by technical differences between samples.

For example:

- One sample may have more sequencing reads than another.
- Different samples may contain different proportions of highly expressed genes.
- Library preparation and sequencing may introduce technical variation.
- Some expression measures are affected by gene length.

Therefore, two samples cannot always be compared directly using their raw counts.

**Normalisation** adjusts for relevant technical differences so that expression measurements can be compared more fairly.

### Why is normalisation important?

Consider two samples:

| Measurement | Sample A | Sample B |
|---|---:|---:|
| Total mapped reads | 10 million | 20 million |
| Reads assigned to Gene X | 100 | 200 |

Gene X has twice as many observed reads in Sample B.

However, Sample B also has twice the sequencing depth.

The higher count does not necessarily indicate higher biological expression.

Normalisation accounts for this difference in sequencing depth.

> Important: Normalisation does not automatically remove every technical or biological difference. It addresses specific sources of bias under assumptions about the data and experimental design.

---

## 3. Why do RNA-seq samples need normalisation?

Several factors can affect the observed read counts.

### 3.1 Sequencing depth

Sequencing depth refers to the number of sequencing reads or fragments generated for a sample.

A sample with more sequencing reads will generally produce higher gene counts, even when the underlying expression levels are similar.

Example:

| Gene | Sample A: 10 million reads | Sample B: 20 million reads |
|---|---:|---:|
| Gene X | 100 | 200 |
| Gene Y | 500 | 1,000 |
| Gene Z | 50 | 100 |

The counts are approximately doubled in Sample B because it has approximately twice the sequencing depth.

A normalisation method should account for this difference.

### 3.2 Library size

Library size is commonly calculated as the total number of reads or fragments represented in a sample's gene-level count matrix.

In R:

```r
library_sizes <- colSums(count_matrix)

library_sizes
```

For example:

```text
Control_1   Control_2   Treated_1   Treated_2
  15000000   16000000    22000000    21000000
```

A larger library size generally means that more sequencing fragments were counted.

However, library size alone may not describe all differences between samples.

### 3.3 Library composition bias

Library composition refers to how sequencing reads are distributed among genes within a sample.

Consider two samples:

- Sample A has reads distributed relatively evenly across many genes.
- Sample B has a very highly expressed gene that accounts for a large proportion of its reads.

Even if the total number of reads is similar, the highly expressed gene in Sample B can reduce the relative proportion of reads available for other genes.

This can make other genes appear less abundant.

This problem is called **composition bias**.

Methods such as TMM and the DESeq2 median-of-ratios method aim to account for differences in library composition under appropriate assumptions.

### 3.4 Gene length

Longer genes can generate more sequencing reads than shorter genes when their transcript abundance is similar.

This is because a longer transcript provides more sequence positions from which fragments can be generated.

Gene-length normalisation is therefore relevant when estimating and comparing transcript abundance.

However, gene-length normalisation is not generally required as a separate step in standard DESeq2 or edgeR differential expression analysis.

The reason is that the length of a particular gene is generally constant across samples. The main concern for differential expression is the sample-specific technical effect.

---

## 4. Different types of RNA-seq expression measurements

Several measurements are used to describe RNA-seq expression.

| Measurement | Full form | Main purpose |
|---|---|---|
| Raw counts | Unnormalised read/fragment counts | Input for count-based differential expression |
| CPM | Counts per million | Adjusts for library size |
| RPKM | Reads per kilobase per million mapped reads | Adjusts for gene length and library size |
| FPKM | Fragments per kilobase per million mapped fragments | Similar to RPKM, using fragments |
| TPM | Transcripts per million | Length-adjusted relative abundance within a sample |
| Normalised counts | Counts adjusted using sample-specific normalisation factors | Expression exploration and comparison |
| VST | Variance stabilising transformation | Visualisation and sample-level analysis |

These measurements are not interchangeable.

The correct measurement depends on the purpose of the analysis.

---

## 5. Raw counts

Raw counts are the number of reads or fragments assigned to each gene.

Example:

| Gene | Control_1 | Control_2 | Treated_1 | Treated_2 |
|---|---:|---:|---:|---:|
| Gene_A | 120 | 135 | 240 | 260 |
| Gene_B | 500 | 480 | 450 | 470 |
| Gene_C | 80 | 90 | 160 | 175 |

Raw counts are generally produced by tools such as:

- featureCounts
- HTSeq-count
- STAR-based counting workflows
- Other gene-level quantification pipelines

### Important characteristics

- Raw counts are non-negative integers when obtained from conventional read or fragment counting.
- They reflect the number of assigned sequencing observations.
- They depend on sequencing depth and library composition.
- They are suitable input for count-based differential expression methods such as DESeq2 and edgeR.

**Important:** Do not convert raw counts to CPM, TPM, RPKM or FPKM before supplying them to a standard DESeq2 differential expression workflow.

DESeq2 and edgeR use count information to model the data and estimate sample-specific normalisation factors internally.

---

## 6. Counts per million (CPM)

CPM stands for **Counts Per Million**.

It adjusts gene counts according to the total library size.

### Formula

```text
CPM = (Gene count / Total library size) × 1,000,000
```

### Example

Suppose:

- Gene X has 500 counts.
- The sample has 10 million total counts.

```text
CPM = (500 / 10,000,000) × 1,000,000

CPM = 50
```

The expression measurement is 50 CPM.

### What does CPM correct?

CPM accounts for differences in library size.

However, basic CPM does not correct for gene length or all library composition biases.

### CPM in R

```r
# Calculate library sizes
library_sizes <- colSums(count_matrix)

# Calculate CPM
cpm_matrix <- sweep(
  count_matrix,
  2,
  library_sizes,
  FUN = "/"
) * 1000000

head(cpm_matrix)
```

A more convenient option is to use edgeR:

```r
library(edgeR)

cpm_matrix <- cpm(count_matrix)

head(cpm_matrix)
```

### Log2 CPM

Expression values often have a wide range.

A logarithmic transformation makes the values easier to visualise.

```r
log_cpm <- cpm(
  count_matrix,
  log = TRUE,
  prior.count = 1
)

head(log_cpm)
```

The `prior.count` helps avoid taking the logarithm of zero and stabilises low-count values.

**Important:** Log2 CPM is useful for exploration and visualisation. It is not a replacement for raw counts in a standard DESeq2 or edgeR differential expression model.

---

## 7. RPKM and FPKM

RPKM and FPKM adjust for both gene length and sequencing depth.

### 7.1 RPKM

RPKM stands for:

**Reads Per Kilobase of transcript per Million mapped reads**

It is commonly used for single-end sequencing data.

### Formula

```text
RPKM = Number of reads assigned to a gene
       -----------------------------------
       Gene length in kilobases ×
       Total mapped reads in millions
```

Example:

- Reads assigned to a gene = 500
- Gene length = 2 kb
- Total mapped reads = 10 million

```text
RPKM = 500 / (2 × 10)

RPKM = 25
```

### 7.2 FPKM

FPKM stands for:

**Fragments Per Kilobase of transcript per Million mapped fragments**

It is commonly used for paired-end sequencing data.

In paired-end sequencing, two reads can originate from the same DNA or cDNA fragment.

FPKM uses the number of fragments rather than treating both reads as separate fragments.

### RPKM versus FPKM

| Feature | RPKM | FPKM |
|---|---|---|
| Full form | Reads per kilobase per million reads | Fragments per kilobase per million fragments |
| Common application | Single-end RNA-seq | Paired-end RNA-seq |
| Gene length adjustment | Yes | Yes |
| Library size adjustment | Yes | Yes |

### Limitations

RPKM and FPKM have limitations when comparing expression across samples.

In particular:

- They do not fully solve library composition bias.
- Their values are not necessarily directly comparable between samples.
- They are not the recommended input for standard DESeq2 or edgeR differential expression analysis.

---

## 8. Transcripts per million (TPM)

TPM stands for **Transcripts Per Million**.

TPM adjusts for gene or transcript length and then scales the abundance measurements so that the values within each sample sum to one million.

### Conceptual calculation

The calculation involves two main steps.

**Step 1: Divide the estimated count or abundance by transcript length.**

```text
Length-adjusted abundance = Estimated count / Transcript length
```

**Step 2: Convert the length-adjusted values into proportions per million.**

```text
TPM = (Length-adjusted abundance /
       Sum of all length-adjusted abundances) × 1,000,000
```

### Example

Suppose a sample has three transcripts:

| Transcript | Estimated count | Length (kb) |
|---|---:|---:|
| Transcript A | 100 | 1 |
| Transcript B | 200 | 2 |
| Transcript C | 300 | 3 |

Calculate length-adjusted abundance:

| Transcript | Estimated count | Length (kb) | Length-adjusted abundance |
|---|---:|---:|---:|
| A | 100 | 1 | 100 |
| B | 200 | 2 | 100 |
| C | 300 | 3 | 100 |

Total length-adjusted abundance:

```text
100 + 100 + 100 = 300
```

Calculate TPM:

```text
TPM = (100 / 300) × 1,000,000
```

Each transcript has approximately:

```text
333,333.33 TPM
```

The TPM values within the sample sum to one million.

### Important characteristics

- TPM adjusts for transcript length.
- TPM accounts for the relative abundance of transcripts within a sample.
- TPM values are commonly used for reporting and exploring transcript abundance.
- TPM values are not raw counts.
- TPM should not be supplied as input to standard DESeq2 or edgeR count-based differential expression analysis.

### TPM versus RPKM

Both measures account for length and sequencing depth.

However, TPM first adjusts for transcript length and then scales the length-adjusted values to one million.

This makes the sum of TPM values equal to one million within each sample.

RPKM does not have this same fixed-sum property.

---

## 9. Comparing CPM, RPKM, FPKM and TPM

| Method | Library size adjustment | Gene/transcript length adjustment | Values sum to one million within each sample? |
|---|---|---|---|
| Raw counts | No | No | No |
| CPM | Yes | No | Approximately, if all counted features are included |
| RPKM | Yes | Yes | No |
| FPKM | Yes | Yes | No |
| TPM | Yes, through within-sample scaling | Yes | Yes |

### Which measure should be used?

| Analysis purpose | Recommended approach |
|---|---|
| Differential expression using DESeq2 | Raw counts |
| Differential expression using edgeR | Raw counts |
| Exploring library-size-adjusted expression | CPM |
| Visualising expression with edgeR | Log2 CPM |
| Reporting transcript abundance | TPM, where appropriately quantified |
| Visualising samples in DESeq2 | VST or rlog |
| Comparing gene abundance while accounting for gene length | An appropriate length-normalised abundance measure |

> Important: TPM is useful for within-sample relative abundance, but a difference in TPM between samples does not automatically establish differential expression.

---

## 10. Normalisation methods used for differential expression

For differential expression analysis, two widely used approaches are:

1. DESeq2 median-of-ratios normalisation.
2. edgeR TMM normalisation.

Both methods estimate sample-specific scaling factors.

These factors account for differences in sequencing depth and, under their assumptions, library composition.

### 10.1 DESeq2 median-of-ratios normalisation

DESeq2 uses the median-of-ratios method to estimate size factors.

The method compares gene counts across samples.

Conceptually, it works as follows:

1. Calculate a reference value for each gene using its geometric mean across samples.
2. Calculate the ratio of each sample's gene count to the corresponding gene reference value.
3. Calculate the median ratio for each sample.
4. Use the resulting value as the sample's size factor.

The size factor is then used to scale the counts.

### Conceptual formula

```text
Normalised count = Raw count / Sample size factor
```

### Example

Suppose:

| Sample | Raw count for Gene X | Size factor |
|---|---:|---:|
| Sample A | 100 | 1.0 |
| Sample B | 200 | 2.0 |

Normalised counts:

```text
Sample A = 100 / 1.0 = 100

Sample B = 200 / 2.0 = 100
```

The raw counts differ, but after accounting for the sample-specific scaling factor, the normalised counts are equal.

This is an illustrative example, not an actual DESeq2 output.

### Important points

- DESeq2 estimates size factors from the count matrix.
- The method assumes that most genes are not changing strongly in one direction, or that up- and down-regulation are sufficiently balanced.
- It is designed for count-based differential expression analysis.
- The size factor is a sample-level scaling value, not a gene-specific expression measurement.

### 10.2 edgeR TMM normalisation

TMM stands for:

**Trimmed Mean of M-values**

It is used by edgeR to calculate normalisation factors.

The method compares the relative expression of genes between samples.

It uses log-fold changes and trims extreme values to reduce the influence of highly expressed genes and genes with unusually large differences.

The resulting normalisation factors are combined with the original library sizes to calculate effective library sizes.

### Conceptual formula

```text
Effective library size =
Original library size × TMM normalisation factor
```

TMM helps account for differences in library composition that are not adequately described by total library size alone.

### Important points

- TMM is used in edgeR workflows.
- It is particularly useful when library composition differs between samples.
- The method estimates scaling factors relative to a reference library.
- It does not convert raw counts into TPM or FPKM.

### 10.3 DESeq2 versus edgeR normalisation

| Feature | DESeq2 | edgeR |
|---|---|---|
| Normalisation method | Median of ratios | TMM |
| Main scaling value | Size factor | Normalisation factor |
| Input | Raw counts | Raw counts |
| Accounts for sequencing depth | Yes | Yes |
| Addresses composition bias | Yes, under method assumptions | Yes, under method assumptions |
| Differential expression model | Negative binomial | Negative binomial |
| Main R object | DESeqDataSet | DGEList |

Both are established approaches. The choice of package should be based on the analysis workflow and experimental requirements.

---

## 11. Important distinction: normalisation versus transformation

Normalisation and transformation are related, but they are not the same operation.

### Normalisation

Normalisation adjusts for sample-specific technical differences.

Examples:

- DESeq2 size-factor normalisation.
- edgeR TMM normalisation.
- Library-size scaling for CPM.

### Transformation

Transformation changes the numerical scale of the data.

Examples:

- Log2 transformation.
- Variance stabilising transformation (VST).
- Regularised log transformation (rlog).

### Why transform count data?

RNA-seq count data usually have a mean-dependent variance.

In simple terms, genes with larger mean counts often have larger variance.

This can make raw counts difficult to use directly for visualisation, clustering and principal component analysis.

Transformations help make the data more suitable for these exploratory analyses.

> Important: Transformation does not replace the statistical count model used for differential expression.

---

## 12. Log transformation

A simple way to transform count data is to use a logarithm.

However, RNA-seq data can contain zero counts.

The logarithm of zero is undefined.

A pseudocount can be added before applying the logarithm.

### Formula

```text
Log2 transformed value = log2(count + pseudocount)
```

For example:

```text
log2(0 + 1) = 0

log2(10 + 1) ≈ 3.46

log2(100 + 1) ≈ 6.66

log2(1000 + 1) ≈ 9.97
```

### In R

```r
log_counts <- log2(count_matrix + 1)

head(log_counts)
```

This is a simple transformation for exploration.

It does not account for sequencing depth by itself.

For RNA-seq visualisation, it is generally preferable to use a normalisation-aware transformation such as log2 CPM or DESeq2 VST.

---

## 13. Variance stabilising transformation (VST)

VST stands for **Variance Stabilising Transformation**.

It is available in DESeq2.

VST transforms normalised count data so that the relationship between the mean and variance is less pronounced.

This is useful for:

- Principal component analysis (PCA).
- Sample clustering.
- Heatmaps.
- Sample-to-sample distance calculations.
- Exploring similarities and differences between samples.

### Why use VST?

RNA-seq count data have a mean-dependent variance.

A transformation can reduce this dependence and make the data more suitable for exploratory analysis.

### VST in R

After creating and processing a DESeqDataSet object:

```r
vsd <- vst(dds, blind = TRUE)
```

Extract the transformed expression matrix:

```r
vst_matrix <- assay(vsd)

head(vst_matrix)
```

### What does `blind = TRUE` mean?

The `blind` argument controls whether the experimental design is taken into account when estimating the dispersion trend for the transformation.

- `blind = TRUE`: useful for an initial unsupervised exploration when you do not want the design to influence the transformation.
- `blind = FALSE`: useful when the design is known and there are substantial systematic differences associated with the experimental groups.

The transformation does not remove batch effects or automatically remove biological differences.

### VST for PCA

```r
plotPCA(vsd, intgroup = "condition")
```

This creates a principal component analysis plot using transformed expression data.

Samples with similar expression profiles may cluster together.

---

## 14. Regularised log transformation (rlog)

rlog stands for **Regularised Logarithm**.

It is another transformation provided by DESeq2.

It transforms count data to a log2-like scale while applying a regularisation procedure that is particularly helpful for low-count genes.

### rlog in R

```r
rld <- rlog(dds, blind = TRUE)
```

Extract the transformed matrix:

```r
rlog_matrix <- assay(rld)

head(rlog_matrix)
```

### VST versus rlog

| Feature | VST | rlog |
|---|---|---|
| Full form | Variance Stabilising Transformation | Regularised Log |
| Main purpose | Exploratory analysis | Exploratory analysis |
| Handles mean-dependent variance | Yes | Yes |
| Suitable for PCA and heatmaps | Yes | Yes |
| Computational speed | Generally faster | Can be slower with many samples |
| Recommended for large sample sets | Usually preferred | May be computationally expensive |

For many-sample datasets, VST is generally the more practical option.

Neither VST nor rlog should be used as input to the standard DESeq2 differential expression model.

---

## 15. Practical workflow: normalisation using DESeq2

This section demonstrates how to move from a raw gene-level count matrix to normalised counts and transformed expression data.

### 15.1 Required input files

You need:

1. A raw gene-level count matrix.
2. A sample metadata table.
3. Matching sample identifiers in both files.

Example count matrix:

| Gene | Control_1 | Control_2 | Treated_1 | Treated_2 |
|---|---:|---:|---:|---:|
| Gene_A | 120 | 135 | 240 | 260 |
| Gene_B | 500 | 480 | 450 | 470 |
| Gene_C | 80 | 90 | 160 | 175 |
| Gene_D | 20 | 25 | 40 | 45 |

Example metadata:

| Sample | Condition |
|---|---|
| Control_1 | Control |
| Control_2 | Control |
| Treated_1 | Treated |
| Treated_2 | Treated |

### 15.2 Install and load DESeq2

DESeq2 is available through Bioconductor.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install("DESeq2")
```

Load the package:

```r
library(DESeq2)
```

### 15.3 Import the count matrix

If you already have a clean gene-level count matrix saved as CSV:

```r
count_matrix <- read.csv(
  "gene_counts.csv",
  row.names = 1,
  check.names = FALSE
)

head(count_matrix)
```

Check the structure:

```r
str(count_matrix)
```

Check the dimensions:

```r
dim(count_matrix)
```

Check whether the count matrix contains missing values:

```r
sum(is.na(count_matrix))
```

Check whether all values are non-negative:

```r
all(count_matrix >= 0, na.rm = TRUE)
```

Convert to a numeric matrix:

```r
count_matrix <- as.matrix(count_matrix)

storage.mode(count_matrix) <- "numeric"
```

Check that the values are whole-number counts:

```r
all(
  count_matrix == round(count_matrix),
  na.rm = TRUE
)
```

For a conventional featureCounts matrix, the gene-level counts should be non-negative whole numbers.

Do not round TPM, FPKM or other abundance measurements to make them look like raw counts.

### 15.4 Importing featureCounts output

A featureCounts output file commonly contains annotation columns followed by sample count columns.

The annotation columns may include:

- Geneid
- Chr
- Start
- End
- Strand
- Length

For a standard featureCounts output file:

```r
fc <- read.delim(
  "featureCounts.txt",
  comment.char = "#",
  check.names = FALSE
)
```

Extract gene identifiers:

```r
gene_ids <- fc$Geneid
```

Identify the count columns.

For a standard featureCounts file, the first six columns are annotation columns and the remaining columns are sample counts:

```r
count_matrix <- as.matrix(
  fc[, -(1:6)]
)

rownames(count_matrix) <- gene_ids
```

Check the result:

```r
head(count_matrix)

dim(count_matrix)
```

**Important:** Confirm the column structure of your actual featureCounts output before using this code. If your output has a different number of annotation columns, adjust the extraction step. Do not include the `Length` column as a sample count.

### 15.5 Import sample metadata

```r
sample_metadata <- read.csv(
  "sample_metadata.csv",
  row.names = 1
)

sample_metadata
```

Check the sample names:

```r
colnames(count_matrix)

rownames(sample_metadata)
```

The sample identifiers must match.

Reorder metadata to match the count matrix:

```r
sample_metadata <- sample_metadata[
  colnames(count_matrix),
  ,
  drop = FALSE
]
```

Verify the alignment:

```r
all(
  colnames(count_matrix) ==
    rownames(sample_metadata)
)
```

Expected result:

```text
TRUE
```

If this returns `FALSE`, stop and investigate the sample identifiers before proceeding.

### 15.6 Check the experimental condition

```r
sample_metadata$Condition <- factor(
  sample_metadata$Condition,
  levels = c("Control", "Treated")
)
```

Check the number of samples per condition:

```r
table(sample_metadata$Condition)
```

This helps confirm that the metadata contains the expected experimental groups.

### 15.7 Create a DESeqDataSet object

```r
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_metadata,
  design = ~ Condition
)
```

Explanation:

- `countData`: raw gene-level count matrix.
- `colData`: sample metadata.
- `design`: experimental variable used in the statistical model.

The design formula `~ Condition` tells DESeq2 that the condition is the variable of interest.

### 15.8 Estimate size factors

```r
dds <- estimateSizeFactors(dds)
```

Inspect the estimated size factors:

```r
sizeFactors(dds)
```

Each sample receives a size factor.

These factors are used to account for differences in sequencing depth and library composition.

### 15.9 Extract normalised counts

Raw counts:

```r
raw_counts <- counts(
  dds,
  normalized = FALSE
)
```

Normalised counts:

```r
normalised_counts <- counts(
  dds,
  normalized = TRUE
)
```

Compare the two:

```r
head(raw_counts)

head(normalised_counts)
```

The normalised counts are adjusted using the estimated sample-specific size factors.

They may contain decimal values because normalisation involves scaling.

### 15.10 Run the DESeq2 analysis

After preparing the count matrix and metadata:

```r
dds <- DESeq(dds)
```

This runs the DESeq2 differential expression workflow, including dispersion estimation and model fitting.

Retrieve differential expression results:

```r
res <- results(
  dds,
  contrast = c(
    "Condition",
    "Treated",
    "Control"
  )
)

head(res)
```

This comparison estimates the expression change in Treated relative to Control.

**Important:** The differential expression model uses the raw count data stored in the DESeqDataSet and applies its normalisation internally. Do not replace the raw count matrix with `normalised_counts`, CPM or TPM before running `DESeq()`.

---

## 16. Practical workflow: normalisation using edgeR

edgeR provides a different approach to count-data normalisation using TMM.

### 16.1 Load edgeR

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install("edgeR")
```

Load the package:

```r
library(edgeR)
```

### 16.2 Create a DGEList object

Use the raw count matrix:

```r
y <- DGEList(
  counts = count_matrix,
  group = sample_metadata$Condition
)
```

Inspect the object:

```r
y
```

### 16.3 Calculate library sizes

```r
y$samples$lib.size
```

The library sizes represent the total counts for each sample in the count matrix.

### 16.4 Apply TMM normalisation

```r
y <- calcNormFactors(
  y,
  method = "TMM"
)
```

Inspect the normalisation factors:

```r
y$samples
```

The output includes the original library sizes and the estimated TMM normalisation factors.

### 16.5 Calculate effective library sizes

```r
effective_library_sizes <-
  y$samples$lib.size *
  y$samples$norm.factors

effective_library_sizes
```

These effective library sizes incorporate both the original library sizes and TMM scaling factors.

### 16.6 Calculate CPM

```r
cpm_matrix <- cpm(y)

head(cpm_matrix)
```

Calculate log2 CPM:

```r
log_cpm <- cpm(
  y,
  log = TRUE,
  prior.count = 1
)

head(log_cpm)
```

The log2 CPM matrix can be useful for exploratory visualisation.

### 16.7 Continue with differential expression analysis

A typical edgeR workflow also includes:

1. Filtering lowly expressed genes.
2. Recalculating library sizes where appropriate.
3. Estimating dispersions.
4. Fitting a statistical model.
5. Testing for differential expression.

Example:

```r
design <- model.matrix(
  ~ group,
  data = y$samples
)

y <- estimateDisp(
  y,
  design
)

fit <- glmQLFit(
  y,
  design
)

qlf <- glmQLFTest(
  fit,
  coef = 2
)

topTags(qlf)
```

This is an illustrative two-group workflow. For a real experiment, the design matrix must reflect the actual experimental structure, including relevant batch or pairing variables.

---

## 17. Sample-level quality control after normalisation

After normalisation, it is important to examine the relationship between samples.

This helps identify:

- Unexpected sample differences.
- Potential outliers.
- Batch-related clustering.
- Differences between experimental groups.
- Whether biological replicates show broadly similar expression profiles.

### 17.1 Principal component analysis (PCA)

PCA reduces the dimensions of a dataset while retaining major sources of variation.

For RNA-seq, PCA is commonly used to visualise similarities and differences between samples.

Using DESeq2 VST data:

```r
vsd <- vst(
  dds,
  blind = FALSE
)

plotPCA(
  vsd,
  intgroup = "Condition"
)
```

### How to interpret PCA

- Samples positioned close together have more similar expression profiles in the dimensions displayed.
- Samples positioned far apart have more different expression profiles.
- Samples clustering according to condition may indicate a biological expression difference.
- Samples clustering according to batch may indicate a technical effect.
- A sample separated from its biological replicates may require further investigation.

PCA does not prove that a sample is an outlier or that a condition causes the observed variation.

Interpret the plot together with sample metadata and experimental information.

### 17.2 Sample-to-sample distance heatmap

A distance heatmap can help identify samples with similar or dissimilar expression profiles.

```r
sample_dist <- dist(
  t(assay(vsd))
)

sample_dist_matrix <- as.matrix(
  sample_dist
)
```

Plot the heatmap:

```r
library(pheatmap)

pheatmap(
  sample_dist_matrix,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean"
)
```

Samples with smaller distances have more similar transformed expression profiles.

### 17.3 Check the distribution of normalised counts

```r
boxplot(
  normalised_counts,
  las = 2,
  main = "Distribution of normalised counts",
  ylab = "Normalised counts"
)
```

For highly skewed count data, a log-scale view can be more informative:

```r
boxplot(
  log2(normalised_counts + 1),
  las = 2,
  main = "Log2 normalised count distribution",
  ylab = "Log2 normalised counts"
)
```

This is a simple exploratory plot. It should not be used as the only evidence that normalisation was successful.

---

## 18. Important distinction: gene-length normalisation in differential expression

A common misunderstanding is that all RNA-seq differential expression analyses require TPM, RPKM or FPKM before statistical testing.

This is not correct.

For standard gene-level differential expression analysis using DESeq2 or edgeR:

- Start with raw gene-level counts.
- Estimate sample-specific normalisation factors.
- Fit the statistical model using the count data.
- Estimate changes in expression between conditions.

Gene length is generally not included as a separate correction in the standard DESeq2 or edgeR size-factor calculation because each gene's length is usually constant across samples.

For example, if Gene A is twice as long as Gene B, this can affect their observed counts.

However, when comparing Gene A across Control and Treated samples, its length does not ordinarily change between those samples.

Therefore, the primary normalisation problem for gene-level differential expression is the sample-specific technical effect, not a fixed gene-length difference.

### When can transcript length become important?

Transcript length can vary between samples when different isoforms are expressed.

This is relevant to transcript-level quantification and certain workflows using transcript abundance estimates.

Tools such as `tximport` can import transcript-level quantification and summarise it for gene-level differential expression while accounting for changes in average transcript length.

For these workflows, follow the recommended import procedure rather than manually converting TPM values into counts.

---

## 19. Common mistakes and troubleshooting

### Mistake 1: Using TPM as input for DESeq2

Incorrect:

```r
dds <- DESeqDataSetFromMatrix(
  countData = tpm_matrix,
  colData = sample_metadata,
  design = ~ Condition
)
```

Why it is incorrect:

TPM values are abundance measurements, not the raw count data expected by the standard DESeq2 count model.

Correct approach:

```r
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_metadata,
  design = ~ Condition
)
```

### Mistake 2: Comparing raw counts without considering library size

Why it is incorrect:

Samples with different sequencing depths can have different counts even when expression levels are similar.

Correct approach:

Use an appropriate normalisation method before comparing expression measurements.

### Mistake 3: Assuming CPM corrects for gene length

Why it is incorrect:

CPM adjusts for library size, not gene length.

Correct approach:

Use a suitable length-normalised abundance measure when the research question requires it.

### Mistake 4: Confusing RPKM and FPKM

Why it is incorrect:

RPKM is based on reads, whereas FPKM is based on fragments.

Correct approach:

Understand whether the quantification workflow counts reads or paired-end fragments.

### Mistake 5: Using transformed counts for differential expression

Why it is incorrect:

VST, rlog and log2 CPM are intended for exploratory analysis and visualisation, not as replacements for raw counts in standard count-based differential expression models.

Correct approach:

Use raw counts with DESeq2 or edgeR.

### Mistake 6: Sample names do not match metadata

Possible error:

```text
Error: ncol(countData) == nrow(colData) is not TRUE
```

Check:

```r
colnames(count_matrix)

rownames(sample_metadata)
```

Reorder metadata:

```r
sample_metadata <- sample_metadata[
  colnames(count_matrix),
  ,
  drop = FALSE
]
```

### Mistake 7: Non-numeric or negative count values

Check:

```r
str(count_matrix)

any(is.na(count_matrix))

any(count_matrix < 0, na.rm = TRUE)
```

For conventional read-count matrices, values should be non-negative whole numbers.

Investigate unexpected values rather than automatically rounding or replacing them.

### Mistake 8: Including annotation columns as counts

Why it is incorrect:

featureCounts output contains annotation information such as chromosome, start, end, strand and gene length.

These are not sample count columns.

Correct approach:

Inspect the file and extract only the sample count columns.

### Mistake 9: Assuming normalisation removes batch effects

Why it is incorrect:

Library-size or composition normalisation does not automatically remove batch effects.

Correct approach:

Record batch information in the sample metadata and include relevant batch variables in the experimental design when appropriate.

For example:

```r
design = ~ Batch + Condition
```

The design must be supported by the experimental structure. If batch and condition are completely confounded, their effects cannot be reliably separated by simply adding both variables to the model.

### Mistake 10: Treating normalised counts as absolute expression

Why it is incorrect:

Most RNA-seq normalisation methods estimate relative expression under assumptions about the data. They do not automatically measure absolute numbers of RNA molecules per cell.

Correct approach:

Interpret normalised counts and TPM as relative measurements unless the experiment includes an appropriate absolute quantification strategy.

---

## 20. Best practices

- Always retain the original raw count matrix.
- Check sample identifiers before creating analysis objects.
- Confirm that count columns correspond to the correct samples.
- Keep sample metadata organised and complete.
- Use raw counts for standard DESeq2 and edgeR differential expression workflows.
- Use CPM or log2 CPM for appropriate exploratory comparisons.
- Use TPM for relative transcript abundance when suitable transcript-level estimates are available.
- Use VST or rlog for exploratory analysis of DESeq2 count data.
- Do not assume normalisation removes batch effects.
- Examine PCA and sample-to-sample distances after transformation.
- Document the normalisation method used in the analysis.
- Do not compare measurements produced by different quantification methods without checking their definitions and assumptions.

---

## 21. Key takeaways

1. Raw RNA-seq counts are affected by sequencing depth and library composition.
2. Normalisation helps make expression measurements more comparable across samples.
3. CPM adjusts for library size.
4. RPKM and FPKM adjust for gene length and sequencing depth.
5. TPM adjusts for transcript length and scales abundance within each sample to one million.
6. DESeq2 uses the median-of-ratios method to estimate size factors.
7. edgeR uses TMM to calculate normalisation factors.
8. Standard DESeq2 and edgeR differential expression workflows require raw counts, not TPM, FPKM or CPM.
9. VST and rlog are useful for visualisation and exploratory analysis.
10. Normalisation does not automatically remove batch effects or measure absolute RNA abundance.

---

## 22. Further reading and documentation

- [DESeq2 Bioconductor vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)
- [edgeR Bioconductor package](https://bioconductor.org/packages/release/bioc/html/edgeR.html)
- [edgeR User's Guide](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)
- [tximport Bioconductor package](https://bioconductor.org/packages/release/bioc/html/tximport.html)
- [Bioconductor RNA-seq workflow](https://bioconductor.org/help/course-materials/2015/SeattleApr2015/B04.1_RNASeqLab.html)

---

**End of Chapter 11**
