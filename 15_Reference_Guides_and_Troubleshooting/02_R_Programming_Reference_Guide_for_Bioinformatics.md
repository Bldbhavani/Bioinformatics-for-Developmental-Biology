
# Chapter 02 — R Programming Reference Guide for Bioinformatics

## 1. Introduction

R is widely used in bioinformatics for:

- Statistical analysis.
- Data manipulation.
- Visualisation.
- Differential gene expression analysis.
- RNA-seq analysis.
- Single-cell RNA-seq analysis.
- Functional enrichment.
- Epigenomic data analysis.
- Gene co-expression network analysis.

This chapter provides a practical reference for commonly used R commands and functions.

It covers:

1. R basics and syntax.
2. Variables and data types.
3. Vectors, matrices and data frames.
4. Importing and exporting files.
5. Data manipulation.
6. Missing values and filtering.
7. Statistical calculations.
8. Data visualisation.
9. Installing and managing packages.
10. Bioinformatics-specific R functions.
11. Common errors and troubleshooting.

---

## 2. Starting an R Session

Open R or RStudio.

Check the R version:

```r
R.version.string
```

Display the current working directory:

```r
getwd()
```

Change the working directory:

```r
setwd("~/Embryo_RNAseq")
```

List files in the current directory:

```r
list.files()
```

Create a directory:

```r
dir.create("results")
```

Create nested directories:

```r
dir.create(
  "results/figures",
  recursive = TRUE
)
```

Check whether a directory exists:

```r
dir.exists("results")
```

**Tip:** In RStudio projects, it is generally preferable to use an `.Rproj` file and project-relative paths rather than repeatedly changing the working directory with `setwd()`.

---

## 3. Variables and Assignment

Variables store values or objects.

Use `<-` for assignment:

```r
gene_name <- "LAMA3"

sample_count <- 25

expression_value <- 12.5
```

Display an object:

```r
gene_name
```

Alternatively:

```r
print(gene_name)
```

Assign multiple objects:

```r
control_samples <- 25

treated_samples <- 30

total_samples <- control_samples + treated_samples
```

Check:

```r
total_samples
```

### Useful assignment operators

| Operator | Purpose |
|---|---|
| `<-` | Assign a value |
| `=` | Assign a value, commonly inside function arguments |
| `->` | Assign value to an object on the right |

Example:

```r
10 -> sample_number
```

---

## 4. Basic Data Types

R supports several basic data types.

### 4.1 Numeric

```r
gene_expression <- 15.6

class(gene_expression)
```

### 4.2 Integer

```r
sample_number <- 25L

class(sample_number)
```

The `L` suffix explicitly creates an integer.

### 4.3 Character

```r
gene_name <- "LAMA3"

class(gene_name)
```

### 4.4 Logical

```r
is_expressed <- TRUE

class(is_expressed)
```

Logical values are:

- `TRUE`
- `FALSE`

### 4.5 Factor

Factors represent categorical variables.

```r
condition <- factor(
  c(
    "Control",
    "Treatment",
    "Control",
    "Treatment"
  )
)
```

Inspect:

```r
class(condition)

levels(condition)
```

Set the reference level:

```r
condition <- relevel(
  condition,
  ref = "Control"
)
```

This is important when specifying reference groups in statistical models.

---

## 5. Vectors

A vector stores multiple values of the same basic type.

### 5.1 Create a numeric vector

```r
gene_expression <- c(
  10.5,
  12.3,
  15.8,
  9.7
)
```

### 5.2 Create a character vector

```r
genes <- c(
  "LAMA3",
  "LDHA",
  "HHEX",
  "LEFTY2"
)
```

### 5.3 Create a sequence

```r
sample_numbers <- 1:10
```

Create a sequence with a specified interval:

```r
values <- seq(
  from = 0,
  to = 20,
  by = 2
)
```

### 5.4 Repeat values

```r
conditions <- rep(
  c("Control", "Treatment"),
  times = 3
)
```

Repeat each value:

```r
groups <- rep(
  c("Control", "Treatment"),
  each = 3
)
```

### 5.5 Access vector elements

```r
gene_expression[1]
```

Access multiple elements:

```r
gene_expression[c(1, 3)]
```

Exclude an element:

```r
gene_expression[-1]
```

### 5.6 Vector calculations

```r
mean(gene_expression)

median(gene_expression)

sd(gene_expression)

min(gene_expression)

max(gene_expression)

sum(gene_expression)
```

---

## 6. Matrices

A matrix stores data in rows and columns.

All elements must have a compatible underlying data type.

### 6.1 Create a matrix

```r
expression_matrix <- matrix(
  c(
    10, 12, 15,
    8, 9, 11,
    20, 18, 22
  ),
  nrow = 3,
  ncol = 3
)
```

### 6.2 Assign row and column names

```r
rownames(expression_matrix) <- c(
  "LAMA3",
  "LDHA",
  "HHEX"
)

colnames(expression_matrix) <- c(
  "Sample_1",
  "Sample_2",
  "Sample_3"
)
```

### 6.3 Inspect dimensions

```r
dim(expression_matrix)

nrow(expression_matrix)

ncol(expression_matrix)
```

### 6.4 Access matrix elements

```r
expression_matrix[1, 2]
```

Access an entire row:

```r
expression_matrix[1, ]
```

Access an entire column:

```r
expression_matrix[, 1]
```

Access selected rows and columns:

```r
expression_matrix[
  c(1, 2),
  c(1, 3)
]
```

### 6.5 Matrix calculations

Transpose:

```r
t(expression_matrix)
```

Calculate row means:

```r
rowMeans(expression_matrix)
```

Calculate column means:

```r
colMeans(expression_matrix)
```

Calculate correlations:

```r
cor(expression_matrix)
```

The orientation of a matrix matters. For example, gene expression matrices commonly have genes in rows and samples in columns for bulk RNA-seq count-based workflows, whereas WGCNA expects samples in rows and genes in columns.

---

## 7. Data Frames

A data frame stores tabular data.

Different columns can contain different data types.

### 7.1 Create a data frame

```r
sample_data <- data.frame(
  Sample = c(
    "S1",
    "S2",
    "S3"
  ),
  Condition = c(
    "Control",
    "Treatment",
    "Control"
  ),
  Age = c(
    25,
    28,
    30
  )
)
```

### 7.2 Inspect a data frame

```r
head(sample_data)

tail(sample_data)

str(sample_data)

summary(sample_data)

dim(sample_data)
```

### 7.3 Access columns

Using `$`:

```r
sample_data$Condition
```

Using column names:

```r
sample_data[["Condition"]]
```

Using column positions:

```r
sample_data[, 2]
```

### 7.4 Access rows

```r
sample_data[1, ]
```

Select multiple rows:

```r
sample_data[c(1, 3), ]
```

### 7.5 Add a new column

```r
sample_data$Batch <- c(
  "Batch_1",
  "Batch_1",
  "Batch_2"
)
```

### 7.6 Remove a column

```r
sample_data$Batch <- NULL
```

### 7.7 Rename a column

```r
names(sample_data)[
  names(sample_data) == "Age"
] <- "Sample_Age"
```

---

## 8. Importing Data into R

Bioinformatics data are commonly stored as CSV, TSV and text files.

### 8.1 Import a CSV file

```r
data <- read.csv(
  "expression_data.csv",
  header = TRUE
)
```

### 8.2 Import a tab-separated file

```r
data <- read.delim(
  "expression_data.tsv",
  header = TRUE
)
```

### 8.3 Import a generic delimited file

```r
data <- read.table(
  "expression_data.txt",
  header = TRUE,
  sep = "\t"
)
```

### 8.4 Use readr

```r
library(readr)

data <- read_tsv(
  "expression_data.tsv"
)
```

For CSV:

```r
data <- read_csv(
  "expression_data.csv"
)
```

### 8.5 Import an Excel file

Install and load readxl:

```r
install.packages("readxl")

library(readxl)
```

Import:

```r
data <- read_excel(
  "sample_metadata.xlsx"
)
```

Select a sheet:

```r
data <- read_excel(
  "sample_metadata.xlsx",
  sheet = 2
)
```

### 8.6 Import a compressed TSV file

```r
data <- read.delim(
  gzfile("expression_data.tsv.gz"),
  header = TRUE
)
```

### Important checks after importing

```r
dim(data)

head(data)

str(data)

colnames(data)

summary(data)
```

Always confirm that the correct delimiter, header and identifier column were interpreted.

---

## 9. Exporting Data from R

### 9.1 Export a CSV file

```r
write.csv(
  data,
  "results.csv",
  row.names = FALSE
)
```

### 9.2 Export a TSV file

```r
write.table(
  data,
  "results.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
```

### 9.3 Save an R object

```r
saveRDS(
  data,
  "expression_data.rds"
)
```

### 9.4 Read an RDS file

```r
data <- readRDS(
  "expression_data.rds"
)
```

### 9.5 Save multiple objects

```r
save(
  data,
  sample_data,
  file = "analysis_objects.RData"
)
```

Load:

```r
load("analysis_objects.RData")
```

### Difference between RDS and RData

| Format | Purpose |
|---|---|
| RDS | Saves one R object |
| RData | Saves one or more named R objects |

RDS is useful when you want to load a single object into a chosen variable name.

---

## 10. Filtering and Selecting Data

### 10.1 Filter rows using a condition

```r
control_data <- subset(
  sample_data,
  Condition == "Control"
)
```

### 10.2 Filter using multiple conditions

```r
selected_data <- subset(
  sample_data,
  Condition == "Control" & Sample_Age > 25
)
```

### 10.3 Select columns

```r
selected_columns <- sample_data[
  ,
  c("Sample", "Condition")
]
```

### 10.4 Remove duplicated rows

```r
unique_data <- unique(sample_data)
```

### 10.5 Identify duplicated values

```r
duplicated(sample_data$Sample)
```

### 10.6 Remove duplicate identifiers

```r
unique_samples <- sample_data[
  !duplicated(sample_data$Sample),
]
```

Do not remove duplicate gene identifiers automatically without checking why they occur. Multiple transcript-level records or annotation mappings may be biologically meaningful.

---

## 11. Missing Values

Missing values are represented by `NA` in R.

### 11.1 Identify missing values

```r
is.na(data)
```

Count missing values:

```r
sum(is.na(data))
```

Count by column:

```r
colSums(is.na(data))
```

Count by row:

```r
rowSums(is.na(data))
```

### 11.2 Remove rows with missing values

```r
clean_data <- na.omit(data)
```

This removes every row containing at least one missing value.

Use it carefully because it may remove substantial data.

### 11.3 Remove missing values from a vector

```r
values <- c(
  10,
  15,
  NA,
  20
)

mean(values, na.rm = TRUE)
```

### 11.4 Replace missing values

For a numeric vector:

```r
values[is.na(values)] <- 0
```

Do not automatically replace missing gene expression measurements with zero. The correct treatment depends on why values are missing and the measurement process.

---

## 12. Useful Data Manipulation with dplyr

`dplyr` provides functions for manipulating tabular data.

Install and load:

```r
install.packages("dplyr")

library(dplyr)
```

### 12.1 select()

Select columns:

```r
sample_data %>%
  select(
    Sample,
    Condition
  )
```

### 12.2 filter()

Select rows:

```r
sample_data %>%
  filter(
    Condition == "Control"
  )
```

### 12.3 arrange()

Sort rows:

```r
sample_data %>%
  arrange(Sample_Age)
```

Descending order:

```r
sample_data %>%
  arrange(desc(Sample_Age))
```

### 12.4 mutate()

Create a new column:

```r
sample_data %>%
  mutate(
    Age_Group = ifelse(
      Sample_Age >= 28,
      "Older",
      "Younger"
    )
  )
```

### 12.5 group_by() and summarise()

Calculate group summaries:

```r
sample_data %>%
  group_by(Condition) %>%
  summarise(
    Mean_Age = mean(Sample_Age),
    Sample_Count = n()
  )
```

### 12.6 count()

Count observations:

```r
sample_data %>%
  count(Condition)
```

### 12.7 left_join()

Combine two tables using a common identifier:

```r
combined_data <- left_join(
  expression_data,
  sample_metadata,
  by = "Sample"
)
```

Before joining, verify that the key has the intended uniqueness and that the join will not unexpectedly multiply rows.

---

## 13. Reshaping Data with tidyr

`tidyr` helps convert data between wide and long formats.

Install and load:

```r
install.packages("tidyr")

library(tidyr)
```

### 13.1 Wide format

Example:

| Gene | Control | Treatment |
|---|---:|---:|
| LAMA3 | 10 | 15 |
| LDHA | 20 | 25 |

### 13.2 Convert wide to long format

```r
long_data <- pivot_longer(
  expression_data,
  cols = c(
    Control,
    Treatment
  ),
  names_to = "Condition",
  values_to = "Expression"
)
```

### 13.3 Convert long to wide format

```r
wide_data <- pivot_wider(
  long_data,
  names_from = Condition,
  values_from = Expression
)
```

### Why reshaping matters

Long-format data are often useful for:

- ggplot2 visualisation.
- Group-wise summaries.
- Statistical comparisons.
- Time-course analysis.

Wide-format data are common in expression matrices.

---

## 14. Basic Statistical Functions

R provides built-in statistical functions.

### 14.1 Mean

```r
mean(values)
```

### 14.2 Median

```r
median(values)
```

### 14.3 Standard deviation

```r
sd(values)
```

### 14.4 Variance

```r
var(values)
```

### 14.5 Quantiles

```r
quantile(values)
```

### 14.6 Correlation

```r
cor(
  x,
  y,
  method = "pearson"
)
```

Spearman correlation:

```r
cor(
  x,
  y,
  method = "spearman"
)
```

### 14.7 Correlation test

```r
cor.test(
  x,
  y,
  method = "pearson"
)
```

### 14.8 t-test

```r
t.test(
  control_values,
  treatment_values
)
```

### 14.9 Wilcoxon rank-sum test

```r
wilcox.test(
  control_values,
  treatment_values
)
```

### 14.10 Linear model

```r
model <- lm(
  Expression ~ Condition,
  data = sample_data
)

summary(model)
```

Statistical tests should be selected based on the experimental design, assumptions, distribution and dependence structure of the observations.

---

## 15. Multiple Testing Correction

High-throughput experiments often test thousands of genes.

Testing many hypotheses increases the chance of false-positive findings.

R provides the `p.adjust()` function.

### 15.1 Benjamini-Hochberg correction

```r
adjusted_pvalues <- p.adjust(
  pvalues,
  method = "BH"
)
```

### 15.2 Other correction methods

```r
p.adjust(
  pvalues,
  method = "bonferroni"
)
```

Other available methods include:

- `"holm"`
- `"hochberg"`
- `"hommel"`
- `"BY"`
- `"fdr"`

### 15.3 Add adjusted p-values to a results table

```r
results$padj <- p.adjust(
  results$pvalue,
  method = "BH"
)
```

### Interpretation

An adjusted p-value accounts for multiple testing under the chosen procedure.

It should not be confused with the probability that a particular gene is a false positive.

---

## 16. Data Visualisation with ggplot2

`ggplot2` is widely used to create publication-quality plots.

Install and load:

```r
install.packages("ggplot2")

library(ggplot2)
```

### 16.1 Scatter plot

```r
ggplot(
  sample_data,
  aes(
    x = Sample_Age,
    y = Sample_Age
  )
) +
  geom_point()
```

This simple example uses the same variable on both axes to demonstrate plotting syntax. Replace the axes with two meaningful measurements for an actual analysis.

### 16.2 Boxplot

```r
ggplot(
  long_data,
  aes(
    x = Condition,
    y = Expression
  )
) +
  geom_boxplot()
```

### 16.3 Histogram

```r
ggplot(
  long_data,
  aes(
    x = Expression
  )
) +
  geom_histogram(
    bins = 30
  )
```

### 16.4 Density plot

```r
ggplot(
  long_data,
  aes(
    x = Expression,
    colour = Condition
  )
) +
  geom_density()
```

### 16.5 Violin plot

```r
ggplot(
  long_data,
  aes(
    x = Condition,
    y = Expression
  )
) +
  geom_violin()
```

### 16.6 Add labels and a theme

```r
ggplot(
  long_data,
  aes(
    x = Condition,
    y = Expression
  )
) +
  geom_boxplot() +
  labs(
    title = "Expression by Condition",
    x = "Condition",
    y = "Expression"
  ) +
  theme_classic()
```

### 16.7 Save a plot

```r
ggsave(
  "expression_plot.png",
  width = 7,
  height = 5,
  dpi = 300
)
```

---

## 17. Installing and Managing R Packages

R packages provide additional functions for analysis.

### 17.1 Install a CRAN package

```r
install.packages("ggplot2")
```

### 17.2 Load a package

```r
library(ggplot2)
```

### 17.3 Check whether a package is installed

```r
"ggplot2" %in% rownames(
  installed.packages()
)
```

### 17.4 Check the installed package version

```r
packageVersion("ggplot2")
```

### 17.5 List installed packages

```r
installed.packages()
```

### 17.6 Install Bioconductor

Install the BiocManager package:

```r
install.packages("BiocManager")
```

Install a Bioconductor package:

```r
BiocManager::install("DESeq2")
```

Check Bioconductor version:

```r
BiocManager::version()
```

### 17.7 Load a Bioconductor package

```r
library(DESeq2)
```

### 17.8 Update packages

```r
update.packages()
```

For Bioconductor packages:

```r
BiocManager::install(
  update = TRUE,
  ask = FALSE
)
```

Do not update packages blindly in the middle of an important analysis. Record package versions and check compatibility before changing an established analysis environment.

---

## 18. Essential R Functions for Bulk RNA-seq

### 18.1 DESeq2

```r
library(DESeq2)
```

Create a DESeqDataSet:

```r
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_metadata,
  design = ~ Condition
)
```

Run differential expression analysis:

```r
dds <- DESeq(dds)
```

Extract results:

```r
res <- results(dds)
```

Apply an adjusted p-value threshold:

```r
significant_genes <- subset(
  as.data.frame(res),
  !is.na(padj) & padj < 0.05
)
```

Transform expression values:

```r
vsd <- vst(
  dds,
  blind = FALSE
)
```

Retrieve transformed counts:

```r
transformed_matrix <- assay(vsd)
```

### 18.2 edgeR

```r
library(edgeR)
```

Create a DGEList:

```r
y <- DGEList(
  counts = count_matrix,
  group = sample_metadata$Condition
)
```

Filter low-expression genes:

```r
keep <- filterByExpr(y)
```

Retain genes:

```r
y <- y[
  keep,
  ,
  keep.lib.sizes = FALSE
]
```

Normalise:

```r
y <- calcNormFactors(y)
```

### 18.3 limma

```r
library(limma)
```

Create a design matrix:

```r
design <- model.matrix(
  ~ Condition,
  data = sample_metadata
)
```

The exact downstream limma workflow depends on the input data type and analysis design. For RNA-seq, limma-voom is commonly used with count data after appropriate filtering and normalisation.

---

## 19. Essential R Functions for Single-Cell RNA-seq

### 19.1 Seurat

```r
library(Seurat)
```

Create a Seurat object:

```r
seurat_object <- CreateSeuratObject(
  counts = count_matrix,
  project = "SingleCell_Project"
)
```

Calculate mitochondrial percentage:

```r
seurat_object[["percent.mt"]] <- PercentageFeatureSet(
  seurat_object,
  pattern = "^MT-"
)
```

Normalise:

```r
seurat_object <- NormalizeData(
  seurat_object
)
```

Find variable features:

```r
seurat_object <- FindVariableFeatures(
  seurat_object
)
```

Scale data:

```r
seurat_object <- ScaleData(
  seurat_object
)
```

Run PCA:

```r
seurat_object <- RunPCA(
  seurat_object
)
```

Find neighbours:

```r
seurat_object <- FindNeighbors(
  seurat_object,
  dims = 1:20
)
```

Find clusters:

```r
seurat_object <- FindClusters(
  seurat_object,
  resolution = 0.5
)
```

Run UMAP:

```r
seurat_object <- RunUMAP(
  seurat_object,
  dims = 1:20
)
```

Visualise:

```r
DimPlot(
  seurat_object,
  reduction = "umap",
  label = TRUE
)
```

These are core functions, not a complete single-cell workflow. Quality control, feature selection, integration, replication and statistical design must be considered separately.

---

## 20. Essential R Functions for Functional Enrichment

### 20.1 clusterProfiler

```r
library(clusterProfiler)
```

Convert gene identifiers:

```r
gene_ids <- bitr(
  gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
```

Run Gene Ontology enrichment:

```r
ego <- enrichGO(
  gene = gene_ids$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH"
)
```

Visualise:

```r
dotplot(ego)
```

The example assumes human gene symbols and the appropriate annotation package is installed.

For another organism, use the correct annotation resource.

A defensible background gene universe should be considered, especially when only a subset of genes could have been detected or tested.

---

## 21. Essential R Functions for WGCNA

```r
library(WGCNA)
```

Check gene and sample quality:

```r
gsg <- goodSamplesGenes(
  expression_data,
  verbose = 3
)
```

Select soft-thresholding power:

```r
sft <- pickSoftThreshold(
  expression_data,
  powerVector = 1:20,
  networkType = "signed"
)
```

Construct a network:

```r
adjacency_matrix <- adjacency(
  expression_data,
  power = 8,
  type = "signed"
)
```

Calculate TOM:

```r
TOM <- TOMsimilarity(
  adjacency_matrix
)
```

Detect modules:

```r
modules <- blockwiseModules(
  expression_data,
  power = 8,
  networkType = "signed"
)
```

Calculate module eigengenes:

```r
MEs <- moduleEigengenes(
  expression_data,
  colors = modules$colors
)$eigengenes
```

The power and other network settings are illustrative. They should be selected and documented for the actual dataset.

---

## 22. Useful R Programming Shortcuts

### 22.1 Check object class

```r
class(data)
```

### 22.2 Check object structure

```r
str(data)
```

### 22.3 Check dimensions

```r
dim(data)
```

### 22.4 List object names

```r
ls()
```

### 22.5 Remove one object

```r
rm(data)
```

### 22.6 Remove all objects from the workspace

```r
rm(list = ls())
```

Use this carefully because it removes all objects from the current workspace.

### 22.7 Clear the console in RStudio

```r
cat("\014")
```

### 22.8 Display package search path

```r
search()
```

### 22.9 Get help for a function

```r
?mean
```

Or:

```r
help("mean")
```

### 22.10 Search installed documentation

```r
help.search("differential expression")
```

### 22.11 Find a function's package

```r
find("filter")
```

For a specific package:

```r
dplyr::filter
```

Using `package::function` helps avoid ambiguity when different packages contain functions with the same name.

---

## 23. Common R Errors and Troubleshooting

### Error 1: Object not found

Example:

```text
Error: object 'count_matrix' not found
```

Possible causes:

- Object was not created.
- Object name is misspelled.
- Object was removed.
- Previous code did not run successfully.

Check:

```r
ls()
```

### Error 2: Could not find function

Example:

```text
Error: could not find function "ggplot"
```

Possible cause:

The required package is not loaded.

Solution:

```r
library(ggplot2)
```

If it is not installed:

```r
install.packages("ggplot2")
```

### Error 3: Subscript out of bounds

Example:

```text
Error in data[, 5] : subscript out of bounds
```

Possible causes:

- Requested column does not exist.
- Incorrect index.
- Data frame has fewer columns than expected.

Check:

```r
dim(data)

colnames(data)
```

### Error 4: Non-numeric argument to mathematical function

Example:

```text
Error in mean(x) : argument is not numeric
```

Possible cause:

The selected column contains character or factor values.

Check:

```r
class(data$Expression)
```

If the values should be numeric:

```r
data$Expression <- as.numeric(
  as.character(data$Expression)
)
```

Check for introduced missing values:

```r
sum(is.na(data$Expression))
```

Do not convert identifiers or categorical labels into numeric values just to make a calculation run.

### Error 5: Package installation fails

Possible causes:

- Network problems.
- Incompatible R version.
- Missing system dependencies.
- Package repository problems.
- Bioconductor version mismatch.

Check:

```r
R.version.string
```

For Bioconductor:

```r
BiocManager::version()
```

Read the installation error carefully before attempting repeated installations.

### Error 6: Cannot allocate vector of size

Possible cause:

R does not have enough available memory for the requested object.

Possible solutions:

1. Reduce the number of genes or cells being processed where scientifically appropriate.
2. Avoid creating unnecessary copies of large objects.
3. Remove objects that are no longer needed.
4. Process data in blocks when supported.
5. Check available system memory.

### Error 7: Duplicate row names

Example:

```text
Error in `.rowNamesDF<-` : duplicate 'row.names' are not allowed
```

Possible cause:

The identifier column contains duplicate values.

Check:

```r
anyDuplicated(data$Gene_ID)
```

Investigate why duplicates occur before deciding how to handle them.

### Error 8: Sample names do not match

This is particularly important in RNA-seq analysis.

Check:

```r
all(
  colnames(count_matrix) ==
    rownames(sample_metadata)
)
```

If the order differs, align the metadata explicitly:

```r
sample_metadata <- sample_metadata[
  colnames(count_matrix),
  ,
  drop = FALSE
]
```

Then verify:

```r
stopifnot(
  identical(
    colnames(count_matrix),
    rownames(sample_metadata)
  )
)
```

This assumes sample identifiers are unique and every count-matrix sample has a matching metadata row.

### Error 9: Unexpected missing values after conversion

Example:

```r
data$Expression <- as.numeric(
  as.character(data$Expression)
)
```

If the original column contains text such as `"NA"`, `"unknown"` or other non-numeric entries, conversion may create missing values.

Check:

```r
unique(data$Expression)
```

before conversion and investigate unexpected values.

---

## 24. Reproducibility and R Session Management

### 24.1 Set a random seed

```r
set.seed(123)
```

This helps make random operations reproducible.

### 24.2 Record the R session

```r
sessionInfo()
```

Save the information:

```r
writeLines(
  capture.output(sessionInfo()),
  "session_info.txt"
)
```

### 24.3 Save analysis objects

```r
saveRDS(
  seurat_object,
  "seurat_object.rds"
)
```

### 24.4 Record package versions

```r
packageVersion("DESeq2")

packageVersion("Seurat")

packageVersion("ggplot2")
```

### 24.5 Use renv for project environments

Install:

```r
install.packages("renv")
```

Initialise:

```r
renv::init()
```

Save package dependencies:

```r
renv::snapshot()
```

Restore the recorded environment:

```r
renv::restore()
```

`renv` helps manage project-specific R package versions. It does not automatically guarantee that system libraries, external software or operating-system dependencies are identical.

---

## 25. Recommended R Workflow for Bioinformatics Projects

A simple project workflow can be organised as follows:

### Step 1: Set up the project

```r
dir.create(
  "results",
  showWarnings = FALSE
)

dir.create(
  "results/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "results/tables",
  recursive = TRUE,
  showWarnings = FALSE
)
```

### Step 2: Load packages

```r
library(dplyr)
library(ggplot2)
```

Load additional analysis packages only when required.

### Step 3: Import data

```r
count_matrix <- read.delim(
  "counts.tsv",
  row.names = 1,
  check.names = FALSE
)

sample_metadata <- read.delim(
  "sample_metadata.tsv",
  row.names = 1
)
```

### Step 4: Check data

```r
dim(count_matrix)

head(count_matrix)

str(sample_metadata)
```

### Step 5: Verify sample alignment

```r
stopifnot(
  identical(
    colnames(count_matrix),
    rownames(sample_metadata)
  )
)
```

### Step 6: Perform analysis

Choose the correct method for the data type and experimental design.

Examples:

- DESeq2 for bulk RNA-seq differential expression.
- Seurat for single-cell analysis.
- clusterProfiler for functional enrichment.
- WGCNA for gene co-expression networks.

### Step 7: Export results

```r
write.csv(
  results,
  "results/tables/analysis_results.csv",
  row.names = FALSE
)
```

### Step 8: Save figures

```r
ggsave(
  "results/figures/analysis_plot.png",
  width = 7,
  height = 5,
  dpi = 300
)
```

### Step 9: Record the environment

```r
writeLines(
  capture.output(sessionInfo()),
  "results/session_info.txt"
)
```

---

## 26. Chapter Summary

This chapter provides a practical reference for R programming in bioinformatics.

The main topics include:

- Variables and data types.
- Vectors, matrices and data frames.
- Importing and exporting files.
- Data filtering and manipulation.
- Missing-value handling.
- Statistical functions.
- Multiple-testing correction.
- Data visualisation.
- Package installation.
- Bulk RNA-seq functions.
- Single-cell analysis functions.
- Functional enrichment.
- WGCNA.
- Error troubleshooting.
- Reproducibility.

The most important habit is to inspect your data before analysing it.

Use:

```r
head(data)

str(data)

dim(data)

summary(data)

colnames(data)
```

These simple checks help prevent many common analysis errors.

---

## 27. Further Documentation

### R programming

- R Documentation:
  https://www.r-project.org/

- R Manuals:
  https://cran.r-project.org/manuals.html

- R for Data Science:
  https://r4ds.hadley.nz/

### Data manipulation and visualisation

- dplyr:
  https://dplyr.tidyverse.org/

- tidyr:
  https://tidyr.tidyverse.org/

- ggplot2:
  https://ggplot2.tidyverse.org/

### Bioinformatics

- Bioconductor:
  https://www.bioconductor.org/

- DESeq2:
  https://bioconductor.org/packages/DESeq2/

- edgeR:
  https://bioconductor.org/packages/edgeR/

- Seurat:
  https://satijalab.org/seurat/

- clusterProfiler:
  https://bioconductor.org/packages/clusterProfiler/

- WGCNA:
  https://cran.r-project.org/package=WGCNA

### Reproducibility

- renv:
  https://rstudio.github.io/renv/
