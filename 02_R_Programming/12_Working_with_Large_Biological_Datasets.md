
# 12. Working with Large Biological Datasets

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the challenges of working with large biological datasets.
- Recognise memory and computational limitations in R.
- Import large CSV and TSV files efficiently.
- Use `data.table` for fast data manipulation.
- Understand the difference between in-memory and on-disk data processing.
- Filter and summarise large datasets efficiently.
- Work with large gene expression matrices.
- Use efficient data storage formats.
- Identify unnecessary memory usage.
- Apply practical strategies for handling large bioinformatics datasets.

---

## 2. Introduction to large biological datasets

Modern biological research generates large amounts of data.

Examples include:

- Bulk RNA-sequencing datasets.
- Single-cell RNA-sequencing datasets.
- Whole-genome sequencing data.
- Whole-exome sequencing data.
- Spatial transcriptomics datasets.
- DNA methylation datasets.
- Proteomics datasets.
- Large genomic annotation files.

A typical gene expression dataset may contain thousands of genes and hundreds of samples.

Single-cell RNA-sequencing datasets can contain tens of thousands of genes and thousands to millions of cells.

As dataset size increases, importing, processing and analysing data can become computationally demanding.

### 2.1 Why are large datasets challenging?

Common challenges include:

1. High memory consumption.
2. Slow file importing.
3. Slow data manipulation.
4. Large intermediate objects.
5. Long processing times.
6. Difficulty storing intermediate results.
7. Limited computer resources.

### 2.2 Understanding memory usage

R generally stores objects in computer memory (RAM) while working with them.

For example:

```r
gene_expression <- rnorm(1000000)
```

This creates a numeric vector containing one million values.

Larger objects require more memory.

If several large objects are created during an analysis, memory usage can increase considerably.

---

## 3. Checking object size in R

R provides functions to inspect the size of objects.

### 3.1 Using object.size()

```r
gene_expression <- rnorm(1000000)

object.size(gene_expression)
```

This estimates the memory used by the object.

### 3.2 Displaying the size in megabytes

```r
object.size(gene_expression) / 1024^2
```

This converts the approximate size from bytes to megabytes.

### 3.3 Checking the size of multiple objects

```r
gene_data <- data.frame(

  Gene = paste0("Gene_", 1:10000),

  Expression = rnorm(10000)

)

object.size(gene_data) / 1024^2
```

### 3.4 Understanding memory units

| Unit | Approximate relationship |
|---|---|
| 1 KB | 1,024 bytes |
| 1 MB | 1,024 KB |
| 1 GB | 1,024 MB |
| 1 TB | 1,024 GB |

---

## 4. Understanding R memory management

R manages memory automatically, but large analyses can still consume substantial RAM.

### 4.1 Checking available memory

There is no single base R function that reports available system RAM consistently across all operating systems.

On Linux or WSL Ubuntu, use:

```bash
free -h
```

This displays memory information in a human-readable format.

You can also use:

```bash
top
```

or:

```bash
htop
```

`htop` may need to be installed first:

```bash
sudo apt update

sudo apt install htop
```

### 4.2 Removing unnecessary objects

Use `rm()` to remove objects that are no longer needed.

```r
rm(gene_expression)
```

Remove multiple objects:

```r
rm(gene_data, expression_matrix)
```

### 4.3 Listing objects in the environment

```r
ls()
```

### 4.4 Removing all objects

```r
rm(list = ls())
```

**Warning:** This removes all objects from the current R environment. Use it only when you are certain that you no longer need them.

### 4.5 Garbage collection

R uses garbage collection to reclaim memory occupied by objects that are no longer accessible.

```r
gc()
```

This requests garbage collection and displays memory information.

Calling `gc()` does not necessarily release all memory back to the operating system.

---

## 5. Efficient data importing using data.table

The `data.table` package provides efficient tools for importing and manipulating large datasets.

It is particularly useful when working with large tabular files.

### 5.1 Installing data.table

```r
install.packages("data.table")
```

Load the package:

```r
library(data.table)
```

### 5.2 Importing a CSV file

Base R:

```r
gene_data <- read.csv(
  "gene_expression.csv"
)
```

Using data.table:

```r
gene_data <- fread(
  "gene_expression.csv"
)
```

`fread()` is designed for fast reading of delimited text files.

### 5.3 Importing a TSV file

```r
gene_data <- fread(
  "gene_expression.tsv"
)
```

`fread()` can generally detect common delimiters automatically.

You can also specify the separator:

```r
gene_data <- fread(
  "gene_expression.tsv",
  sep = "\t"
)
```

### 5.4 Inspecting imported data

```r
head(gene_data)

dim(gene_data)

str(gene_data)

names(gene_data)
```

### 5.5 Importing only selected columns

If a large file contains many columns but only a few are needed:

```r
gene_data <- fread(
  "gene_expression.csv",
  select = c("Gene", "Control", "Treated")
)
```

Reading only required columns can reduce memory use.

---

## 6. Efficient data manipulation using data.table

A `data.table` is an extension of a data frame designed for efficient data manipulation.

### 6.1 Creating a data.table

```r
library(data.table)

gene_data <- data.table(

  Gene = c(
    "LAMA3",
    "LDHA",
    "TP53",
    "MYC"
  ),

  Control = c(
    100, 150, 200, 250
  ),

  Treated = c(
    120, 180, 190, 300
  )

)

gene_data
```

### 6.2 Selecting columns

```r
gene_data[, .(Gene, Control)]
```

This selects the `Gene` and `Control` columns.

### 6.3 Filtering rows

```r
gene_data[
  Treated > 150
]
```

This returns rows where treated expression is greater than 150.

### 6.4 Creating a new column

```r
gene_data[
  ,
  Difference := Treated - Control
]
```

The `:=` operator adds or modifies a column by reference.

### 6.5 Calculating log2 fold change

```r
gene_data[
  ,
  Log2FC := log2(Treated / Control)
]
```

### 6.6 Grouping and summarising

Create a dataset:

```r
expression_data <- data.table(

  Gene = c(
    "Gene_A",
    "Gene_A",
    "Gene_B",
    "Gene_B"
  ),

  Condition = c(
    "Control",
    "Treated",
    "Control",
    "Treated"
  ),

  Expression = c(
    100, 150, 200, 250
  )

)
```

Calculate mean expression by gene:

```r
expression_data[
  ,
  .(Mean_Expression = mean(Expression)),
  by = Gene
]
```

This calculates the mean expression separately for each gene.

---

## 7. Understanding the difference between data.frame and data.table

Both structures store tabular data, but they have different features.

| Feature | data.frame | data.table |
|---|---|---|
| Main purpose | General tabular data | Efficient tabular data manipulation |
| Row filtering | Standard indexing | Compact expression syntax |
| Grouped operations | Often uses additional functions | Built-in `by` argument |
| Adding columns | `$` or other methods | `:=` |
| Large data handling | Suitable for many datasets | Often more efficient for large tables |
| Syntax | Base R | data.table-specific syntax |

**Important:** `data.table` is not automatically the best choice for every analysis. The appropriate data structure depends on the workflow and dataset.

---

## 8. Processing large files in chunks

Sometimes a dataset is too large to load into memory all at once.

One approach is to process the file in smaller sections.

This is called chunk-wise processing.

### 8.1 Why process data in chunks?

Imagine a CSV file containing several million rows.

Instead of importing the entire file, we can:

1. Read a smaller section.
2. Perform the required operation.
3. Save or summarise the result.
4. Continue with the next section.

This can reduce peak memory requirements.

### 8.2 Example using readr

Install the package:

```r
install.packages("readr")
```

Load it:

```r
library(readr)
```

The `read_csv_chunked()` function can process a CSV file in chunks.

Example:

```r
callback <- SideEffectChunkCallback$new(

  function(x, pos) {

    print(dim(x))

  }

)

read_csv_chunked(

  "large_gene_expression.csv",

  callback = callback,

  chunk_size = 10000

)
```

This example prints the dimensions of each chunk as it is read.

### 8.3 Understanding chunk_size

```r
chunk_size = 10000
```

This requests chunks containing approximately 10,000 rows.

The appropriate chunk size depends on:

- Available RAM.
- Number of columns.
- Data types.
- Complexity of the processing operation.

**Important:** Chunk-wise processing is not always straightforward. Some operations, such as global ranking, normalisation or calculations requiring all samples together, may need information from the entire dataset.

---

## 9. Working with large gene expression matrices

Gene expression matrices are common in transcriptomics.

A typical matrix contains:

- Rows representing genes.
- Columns representing samples.
- Values representing expression measurements or counts.

Example:

```text
             Sample_1  Sample_2  Sample_3
Gene_A          100       120       110
Gene_B           50        60        55
Gene_C          200       180       220
Gene_D           75        80        90
```

### 9.1 Creating a matrix

```r
expression_matrix <- matrix(

  c(
    100, 120, 110,
    50, 60, 55,
    200, 180, 220,
    75, 80, 90
  ),

  nrow = 4,

  byrow = TRUE
)

rownames(expression_matrix) <- c(
  "Gene_A",
  "Gene_B",
  "Gene_C",
  "Gene_D"
)

colnames(expression_matrix) <- c(
  "Sample_1",
  "Sample_2",
  "Sample_3"
)

expression_matrix
```

### 9.2 Selecting specific genes

```r
expression_matrix[
  c("Gene_A", "Gene_C"),
  ,
  drop = FALSE
]
```

### 9.3 Selecting specific samples

```r
expression_matrix[
  ,
  c("Sample_1", "Sample_3"),
  drop = FALSE
]
```

### 9.4 Calculating mean expression for each gene

```r
rowMeans(expression_matrix)
```

### 9.5 Calculating mean expression for each sample

```r
colMeans(expression_matrix)
```

### 9.6 Filtering genes

For example, retain genes with a mean expression greater than 100:

```r
mean_expression <- rowMeans(
  expression_matrix
)

filtered_matrix <- expression_matrix[
  mean_expression > 100,
  ,
  drop = FALSE
]
```

**Important:** Filtering criteria depend on the data type and analysis. For RNA-seq differential expression, use the appropriate count-aware filtering strategy rather than applying arbitrary thresholds to all expression values.

---

## 10. Efficient storage formats

Large datasets should be stored in formats suitable for their structure and intended use.

### 10.1 CSV

CSV is a widely used text format.

Advantages:

- Easy to read.
- Supported by many programs.
- Human-readable.

Limitations:

- Can be large.
- Does not preserve all R object structures.
- Reading and writing can be slower than binary formats.

### 10.2 RDS

RDS stores one R object.

Save:

```r
saveRDS(
  expression_matrix,
  "expression_matrix.rds"
)
```

Read:

```r
expression_matrix <- readRDS(
  "expression_matrix.rds"
)
```

### 10.3 RData

RData can store multiple R objects.

Save:

```r
save(
  expression_matrix,
  gene_data,
  file = "analysis_data.RData"
)
```

Load:

```r
load("analysis_data.RData")
```

### 10.4 Parquet

Parquet is a column-oriented data storage format.

It can be useful for large tabular datasets and is supported by several data-analysis tools.

Install the package:

```r
install.packages("arrow")
```

Load it:

```r
library(arrow)
```

Write a Parquet file:

```r
write_parquet(
  as.data.frame(gene_data),
  "gene_expression.parquet"
)
```

Read it:

```r
gene_data <- read_parquet(
  "gene_expression.parquet"
)
```

### 10.5 Comparing storage formats

| Format | Typical use |
|---|---|
| CSV | General tabular data exchange |
| TSV | Tab-separated biological data |
| RDS | Saving a single R object |
| RData | Saving multiple R objects |
| Parquet | Efficient column-oriented tabular storage |

The best format depends on the data, the software being used and whether the file needs to be shared across different programming environments.

---

## 11. Working with sparse matrices

Many single-cell RNA-seq datasets contain a large number of zero values.

For example, a gene may not be detected in most cells.

A matrix containing many zero values is called a sparse matrix.

### 11.1 Dense versus sparse matrices

A dense matrix stores all values, including zeros.

A sparse matrix stores non-zero values and the information needed to identify their positions.

This can reduce memory usage when a dataset contains many zeros.

### 11.2 Install Matrix

The `Matrix` package is part of the recommended R package distribution and is commonly available with R installations.

Load it:

```r
library(Matrix)
```

### 11.3 Create a dense matrix

```r
dense_matrix <- matrix(

  c(
    0, 0, 5,
    0, 3, 0,
    2, 0, 0
  ),

  nrow = 3,

  byrow = TRUE
)

dense_matrix
```

### 11.4 Convert it into a sparse matrix

```r
sparse_matrix <- Matrix(
  dense_matrix,
  sparse = TRUE
)

sparse_matrix
```

### 11.5 Compare object sizes

```r
object.size(dense_matrix)

object.size(sparse_matrix)
```

For matrices containing many zeros, the sparse representation can use considerably less memory.

### 11.6 Inspect non-zero values

```r
Matrix::nnzero(sparse_matrix)
```

This counts the number of non-zero entries.

### 11.7 Why are sparse matrices useful?

Sparse matrices are important in:

- Single-cell RNA sequencing.
- Single-cell ATAC sequencing.
- Large gene expression datasets.
- Genomic feature matrices.
- Other high-dimensional biological datasets.

Packages such as Seurat and SingleCellExperiment support sparse data representations in relevant workflows.

---

## 12. Efficient coding practices

The way R code is written can influence memory usage and processing time.

### 12.1 Avoid unnecessary copies

Creating several copies of a large object can increase memory consumption.

Avoid repeatedly importing the same file when an existing object can be reused.

### 12.2 Select only required columns

Instead of importing every column:

```r
gene_data <- fread(
  "large_dataset.csv",
  select = c("Gene", "Expression")
)
```

### 12.3 Filter early when appropriate

If only a subset of observations is required, filter unnecessary rows as early as possible.

```r
filtered_data <- gene_data[
  Expression > 10
]
```

For very large files, filtering during import or chunk processing may reduce memory requirements further.

### 12.4 Avoid unnecessary loops

For suitable operations, vectorised calculations are often simpler and faster.

Instead of:

```r
values <- c(1, 2, 3, 4, 5)

result <- numeric(length(values))

for (i in seq_along(values)) {

  result[i] <- values[i] * 2

}
```

Use:

```r
result <- values * 2
```

R performs the multiplication across the vector.

### 12.5 Use appropriate data structures

Choose the data structure according to the analysis:

- Vectors for one-dimensional data.
- Matrices for homogeneous numerical data.
- Data frames for tabular data.
- Lists for collections of different objects.
- Sparse matrices for data containing many zeros.
- `data.table` for efficient tabular operations.

---

## 13. Understanding in-memory and on-disk processing

### 13.1 In-memory processing

In-memory processing means that data are loaded into RAM before analysis.

Examples:

```r
gene_data <- read.csv(
  "gene_expression.csv"
)
```

Advantages:

- Convenient for interactive analysis.
- Easy to inspect and manipulate.
- Supported by most R functions.

Limitations:

- Limited by available RAM.
- Large datasets may slow down the computer.
- Multiple copies can increase memory consumption.

### 13.2 On-disk processing

On-disk processing allows data to remain stored on disk while operations are performed without loading the entire dataset into RAM.

Examples of tools include:

- `arrow`
- `duckdb`
- `DBI`
- `DelayedArray`

These tools can be useful when datasets exceed the memory capacity available for a particular workflow.

### 13.3 Introduction to DuckDB

DuckDB is an analytical database that can query large datasets using SQL.

Install:

```r
install.packages("duckdb")
```

Load:

```r
library(duckdb)
```

Connect to an in-memory database:

```r
con <- dbConnect(
  duckdb::duckdb(),
  dbdir = ":memory:"
)
```

Query a CSV file:

```r
result <- dbGetQuery(

  con,

  "
  SELECT *
  FROM read_csv_auto('gene_expression.csv')
  LIMIT 10
  "

)
```

Disconnect when finished:

```r
dbDisconnect(
  con,
  shutdown = TRUE
)
```

DuckDB can query supported data files without first importing the entire dataset into a conventional R data frame.

**Note:** SQL is a separate query language. The example above uses SQL inside an R function.

---

## 14. Practical exercise: Efficiently process a large expression dataset

This exercise creates an artificial dataset containing 100,000 observations.

The purpose is to practise importing, filtering, summarising and saving a relatively large table.

### Step 1. Install and load data.table

```r
install.packages("data.table")

library(data.table)
```

### Step 2. Generate artificial data

```r
set.seed(123)

large_gene_data <- data.table(

  Gene_ID = paste0(
    "Gene_",
    sample(1:10000, 100000, replace = TRUE)
  ),

  Sample_ID = paste0(
    "Sample_",
    sample(1:100, 100000, replace = TRUE)
  ),

  Expression = rpois(
    100000,
    lambda = 50
  )

)
```

### Step 3. Inspect the dataset

```r
head(large_gene_data)

dim(large_gene_data)

str(large_gene_data)
```

### Step 4. Check object size

```r
object.size(
  large_gene_data
) / 1024^2
```

### Step 5. Filter observations

Retain observations with expression greater than 50:

```r
filtered_data <- large_gene_data[
  Expression > 50
]
```

### Step 6. Calculate mean expression by gene

```r
gene_summary <- filtered_data[
  ,
  .(
    Mean_Expression = mean(Expression),
    Number_Of_Observations = .N
  ),
  by = Gene_ID
]
```

Here, `.N` represents the number of rows in each group.

### Step 7. Sort the results

```r
setorder(
  gene_summary,
  -Mean_Expression
)
```

This sorts the results in descending order of mean expression.

### Step 8. Inspect the top results

```r
head(gene_summary, 10)
```

### Step 9. Save the results

```r
fwrite(
  gene_summary,
  "gene_expression_summary.csv"
)
```

### Step 10. Save the dataset in RDS format

```r
saveRDS(
  gene_summary,
  "gene_expression_summary.rds"
)
```

### Step 11. Remove unnecessary objects

```r
rm(filtered_data)

gc()
```

You have now practised:

- Creating a relatively large dataset.
- Using `data.table`.
- Filtering observations.
- Grouping and summarising data.
- Sorting results.
- Saving results.
- Removing unnecessary objects.

**Important:** This artificial dataset contains simulated observations. It is not a real RNA-seq count matrix and should not be used for biological conclusions.

---

## 15. Common mistakes and troubleshooting

| Problem | Possible reason | Solution |
|---|---|---|
| R runs out of memory | Dataset is too large for available RAM | Use filtering, chunk processing or on-disk tools |
| Importing takes too long | Large file or inefficient import method | Consider `fread()` |
| Unexpected object size | Large intermediate objects or copies | Inspect objects using `object.size()` |
| Sparse matrix uses more memory than expected | Dataset is not sufficiently sparse | Compare dense and sparse representations |
| Incorrect grouped results | Grouping column or calculation is incorrect | Inspect the data and grouping variables |
| File cannot be imported | Incorrect delimiter or file path | Check the file format and path |
| Results differ after filtering | Rows were removed unintentionally | Verify filtering conditions |
| RStudio becomes unresponsive | Memory or processing limitations | Monitor system resources and reduce the workload |

---

## 16. Best practices for large biological datasets

1. Inspect dataset dimensions before starting analysis.
2. Check available RAM.
3. Avoid importing unnecessary columns.
4. Use efficient import functions for large files.
5. Filter data carefully and as early as appropriate.
6. Use suitable data structures.
7. Use sparse matrices for highly sparse datasets.
8. Avoid creating unnecessary copies of large objects.
9. Remove objects that are no longer required.
10. Save important intermediate results.
11. Consider chunk-wise processing when appropriate.
12. Consider on-disk tools when datasets exceed available memory.
13. Record the software and package versions.
14. Validate data after importing and processing.
15. Never assume that faster processing automatically means scientifically correct analysis.

---

## 17. Key takeaways

- Large biological datasets can create memory and processing challenges.
- R generally stores objects in RAM during analysis.
- `object.size()` estimates the memory used by an object.
- `rm()` removes objects and `gc()` requests garbage collection.
- `data.table::fread()` provides efficient delimited-file importing.
- `data.table` supports fast filtering, grouping and summarising.
- Chunk-wise processing can reduce peak memory requirements.
- Sparse matrices are useful for datasets containing many zeros.
- RDS and Parquet provide alternatives to CSV for data storage.
- DuckDB and Arrow provide tools for working with larger datasets.
- Efficient data handling should preserve the scientific meaning of the analysis.

---

## 18. Useful documentation and references

- data.table: https://r-datatable.com/
- Matrix package: https://cran.r-project.org/package=Matrix
- readr: https://readr.tidyverse.org/
- Arrow: https://arrow.apache.org/docs/r/
- DuckDB: https://duckdb.org/docs/stable/clients/r
- DelayedArray: https://bioconductor.org/packages/DelayedArray/
- R documentation: https://www.r-project.org/

---
