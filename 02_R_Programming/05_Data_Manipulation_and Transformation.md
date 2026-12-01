
# 05. Data Manipulation and Transformation in R

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Understand data manipulation and transformation.
- Select specific rows and columns from datasets.
- Filter biological data using conditions.
- Sort and arrange observations.
- Create and modify columns.
- Rename and remove columns.
- Handle missing values.
- Perform calculations across datasets.
- Summarise biological measurements.
- Use base R functions for data manipulation.
- Understand the introduction to the `dplyr` package.

---

## 2. Introduction to Data Manipulation

Data manipulation is the process of organising, modifying, filtering and transforming data before analysis.

Biological datasets are not always ready for direct analysis.

They may contain:

- Unnecessary columns.
- Missing values.
- Incorrect data types.
- Duplicate observations.
- Unwanted samples.
- Inconsistent sample identifiers.
- Measurements that need transformation.

Data manipulation helps prepare datasets for downstream analysis.

### 2.1 Example in Bioinformatics

Consider a gene-expression dataset:

| Gene | Control | Treated |
|---|---:|---:|
| LAMA3 | 100 | 150 |
| POSTN | 200 | 250 |
| HHEX | 50 | 70 |
| LHX1 | 300 | 400 |
| FZD5 | 80 | 120 |

Possible operations include:

- Selecting only specific genes.
- Filtering genes based on expression values.
- Calculating differences between conditions.
- Sorting genes by expression.
- Calculating mean expression.
- Identifying genes with missing values.

These operations are commonly performed before statistical analysis.

---

## 3. Create a Practice Dataset

We will use one dataset throughout this chapter.

### 3.1 Create a Gene-Expression Data Frame

```r
gene_data <- data.frame(
    gene = c(
        "LAMA3",
        "POSTN",
        "HHEX",
        "LHX1",
        "FZD5",
        "LEFTY2",
        "WNT3A",
        "NODAL"
    ),
    control = c(
        100, 200, 50, 300,
        80, 120, 90, 150
    ),
    treated = c(
        150, 250, 70, 400,
        120, 180, 110, 200
    ),
    chromosome = c(
        "18", "13", "10", "17",
        "4", "1", "1", "10"
    )
)

print(gene_data)
```

### 3.2 Inspect the Dataset

```r
head(gene_data)

str(gene_data)

dim(gene_data)

summary(gene_data)
```

This dataset contains:

- Gene identifiers.
- Control measurements.
- Treated measurements.
- Chromosome information.

The values are artificial and are used only for practising data manipulation.

---

## 4. Selecting Rows and Columns

Selecting means extracting specific parts of a dataset.

### 4.1 Select One Column Using `$`

```r
gene_data$gene
```

This extracts the gene column.

### 4.2 Select One Column Using Double Square Brackets

```r
gene_data[["control"]]
```

This also extracts a column as a vector.

### 4.3 Select One Column Using Single Square Brackets

```r
gene_data["gene"]
```

This returns a data frame containing only the selected column.

### 4.4 Select Multiple Columns

```r
gene_data[
    c("gene", "control")
]
```

This selects the gene and control columns.

### 4.5 Select Columns by Position

```r
gene_data[, 1]
```

This selects the first column.

```r
gene_data[, 1:3]
```

This selects the first three columns.

### 4.6 Select Specific Rows

```r
gene_data[1, ]
```

This selects the first row.

```r
gene_data[1:4, ]
```

This selects the first four rows.

### 4.7 Select Specific Rows and Columns

```r
gene_data[1:4, 1:3]
```

This selects:

- Rows 1–4.
- Columns 1–3.

### 4.8 Select Rows Using Gene Names

```r
gene_data[
    gene_data$gene %in% c("LAMA3", "POSTN"),
]
```

The `%in%` operator checks whether values belong to a specified collection.

---

## 5. Filtering Data

Filtering means retaining observations that satisfy particular conditions.

### 5.1 Filter Genes with Control Expression Greater Than 100

```r
high_control <- gene_data[
    gene_data$control > 100,
]

print(high_control)
```

### 5.2 Filter Genes with Treated Expression Greater Than 150

```r
high_treated <- gene_data[
    gene_data$treated > 150,
]

print(high_treated)
```

### 5.3 Filter Using Multiple Conditions

Use `&` when both conditions must be TRUE.

```r
selected_genes <- gene_data[
    gene_data$control > 100 &
    gene_data$treated > 150,
]

print(selected_genes)
```

### 5.4 Filter Using Either Condition

Use `|` when at least one condition must be TRUE.

```r
selected_genes <- gene_data[
    gene_data$control > 200 |
    gene_data$treated > 200,
]

print(selected_genes)
```

### 5.5 Exclude Specific Genes

Use `!=` to identify values that are not equal to a specified value.

```r
filtered_genes <- gene_data[
    gene_data$gene != "HHEX",
]

print(filtered_genes)
```

### 5.6 Filter Using Multiple Gene Names

```r
selected_genes <- gene_data[
    gene_data$gene %in% c(
        "LAMA3",
        "POSTN",
        "LEFTY2"
    ),
]

print(selected_genes)
```

### 5.7 Filter Using Negative Selection

Use `!` to reverse a logical condition.

```r
filtered_genes <- gene_data[
    !gene_data$gene %in% c("HHEX", "FZD5"),
]

print(filtered_genes)
```

---

## 6. Sorting and Arranging Data

Sorting means organising observations in a particular order.

### 6.1 Sort by Control Expression

```r
gene_data[
    order(gene_data$control),
]
```

This sorts genes by control expression in ascending order.

### 6.2 Sort in Descending Order

```r
gene_data[
    order(
        gene_data$control,
        decreasing = TRUE
    ),
]
```

### 6.3 Sort by Treated Expression

```r
gene_data[
    order(
        gene_data$treated,
        decreasing = TRUE
    ),
]
```

### 6.4 Sort by Multiple Columns

```r
gene_data[
    order(
        gene_data$chromosome,
        gene_data$gene
    ),
]
```

This sorts first by chromosome and then by gene identifier.

**Note:** Chromosome values stored as characters are sorted lexicographically, not necessarily in biological chromosome order. Use an appropriate numeric or chromosome-aware representation when biological ordering is required.

---

## 7. Creating and Modifying Columns

Data manipulation often involves creating new variables from existing measurements.

### 7.1 Create a New Column

Calculate the difference between treated and control measurements.

```r
gene_data$expression_difference <-
    gene_data$treated - gene_data$control

print(gene_data)
```

### 7.2 Calculate the Average Expression

```r
gene_data$mean_expression <-
    rowMeans(
        gene_data[, c("control", "treated")]
    )

print(gene_data)
```

### 7.3 Calculate the Percentage Change

```r
gene_data$percentage_change <-
    (
        gene_data$treated - gene_data$control
    ) / gene_data$control * 100

print(gene_data)
```

The formula is:

\[
\text{Percentage change} =
\frac{\text{Treated} - \text{Control}}
{\text{Control}} \times 100
\]

This calculates the percentage change relative to the control measurement.

### 7.4 Create a Logical Column

Identify genes with treated measurements greater than 150.

```r
gene_data$high_treated_expression <-
    gene_data$treated > 150

print(gene_data)
```

The new column contains `TRUE` or `FALSE`.

### 7.5 Modify an Existing Column

```r
gene_data$gene <- toupper(gene_data$gene)
```

The `toupper()` function converts text to uppercase.

### 7.6 Rename a Column

```r
colnames(gene_data)[
    colnames(gene_data) == "control"
] <- "control_expression"
```

Check:

```r
colnames(gene_data)
```

### 7.7 Remove a Column

```r
gene_data$high_treated_expression <- NULL
```

This removes the selected column.

---

## 8. Applying Functions Across Data

R provides functions to perform calculations across rows and columns.

### 8.1 Calculate Column Means

```r
colMeans(
    gene_data[, c(
        "control_expression",
        "treated"
    )]
)
```

### 8.2 Calculate Row Means

```r
rowMeans(
    gene_data[, c(
        "control_expression",
        "treated"
    )]
)
```

### 8.3 Calculate Row Sums

```r
rowSums(
    gene_data[, c(
        "control_expression",
        "treated"
    )]
)
```

### 8.4 Calculate Column Sums

```r
colSums(
    gene_data[, c(
        "control_expression",
        "treated"
    )]
)
```

### 8.5 Use `apply()`

The `apply()` function performs a function across rows or columns of a matrix or array.

Syntax:

```r
apply(X, MARGIN, FUN)
```

Where:

- `X` represents the matrix or array.
- `MARGIN = 1` applies the function across rows.
- `MARGIN = 2` applies the function across columns.
- `FUN` specifies the function to apply.

Example:

```r
expression_matrix <- as.matrix(
    gene_data[, c(
        "control_expression",
        "treated"
    )]
)

apply(
    expression_matrix,
    MARGIN = 1,
    FUN = mean
)
```

Calculate column means:

```r
apply(
    expression_matrix,
    MARGIN = 2,
    FUN = mean
)
```

For simple row and column means, `rowMeans()` and `colMeans()` are generally more direct.

---

## 9. Handling Missing Values

Missing values are represented by `NA` in R.

Biological datasets may contain missing measurements because of:

- Experimental limitations.
- Failed measurements.
- Missing sample metadata.
- Data processing issues.
- Incomplete annotations.

### 9.1 Create a Dataset with Missing Values

```r
gene_data_missing <- data.frame(
    gene = c("LAMA3", "POSTN", "HHEX", "LHX1"),
    control = c(100, 200, NA, 300),
    treated = c(150, NA, 70, 400)
)

print(gene_data_missing)
```

### 9.2 Identify Missing Values

```r
is.na(gene_data_missing)
```

### 9.3 Count Missing Values

```r
sum(is.na(gene_data_missing))
```

### 9.4 Count Missing Values by Column

```r
colSums(is.na(gene_data_missing))
```

### 9.5 Remove Rows with Missing Values

```r
clean_data <- na.omit(gene_data_missing)

print(clean_data)
```

### 9.6 Calculate Means While Ignoring Missing Values

```r
mean(
    gene_data_missing$control,
    na.rm = TRUE
)
```

The argument `na.rm = TRUE` tells R to ignore missing values during the calculation.

**Important:** Removing missing values is not always appropriate. Investigate their cause before deciding how to handle them in a real biological analysis.

---

## 10. Removing Duplicate Observations

Sometimes datasets contain repeated rows.

The `duplicated()` function identifies duplicate observations.

### 10.1 Create a Dataset with Duplicate Genes

```r
gene_duplicates <- data.frame(
    gene = c(
        "LAMA3",
        "POSTN",
        "HHEX",
        "LAMA3"
    ),
    expression = c(100, 200, 50, 100)
)

print(gene_duplicates)
```

### 10.2 Identify Duplicate Rows

```r
duplicated(gene_duplicates)
```

### 10.3 Remove Duplicate Rows

```r
unique_gene_data <- unique(gene_duplicates)

print(unique_gene_data)
```

### 10.4 Check Duplicate Gene Identifiers

```r
duplicated(gene_duplicates$gene)
```

To retain the first occurrence of each gene:

```r
unique_genes <- gene_duplicates[
    !duplicated(gene_duplicates$gene),
]

print(unique_genes)
```

**Important:** Repeated gene identifiers are not always errors. They may represent different transcripts, probes or genomic features. Understand the biological meaning before removing duplicates.

---

## 11. Combining Datasets

Combining datasets is common when working with multiple experimental groups or metadata tables.

### 11.1 Combine Rows Using `rbind()`

```r
control_data <- data.frame(
    gene = c("LAMA3", "POSTN"),
    expression = c(100, 200)
)

treated_data <- data.frame(
    gene = c("LAMA3", "POSTN"),
    expression = c(150, 250)
)

combined_data <- rbind(
    control_data,
    treated_data
)

print(combined_data)
```

The columns must be compatible.

### 11.2 Combine Columns Using `cbind()`

```r
gene_names <- c("LAMA3", "POSTN", "HHEX")

control <- c(100, 200, 50)

treated <- c(150, 250, 70)

expression_data <- data.frame(
    gene_names,
    control,
    treated
)

print(expression_data)
```

Ensure that the values correspond to the same genes and are in the correct order.

### 11.3 Merge Datasets Using a Common Identifier

The `merge()` function combines data frames based on a shared column.

Create two datasets:

```r
expression_data <- data.frame(
    gene = c("LAMA3", "POSTN", "HHEX"),
    expression = c(100, 200, 50)
)

gene_annotation <- data.frame(
    gene = c("LAMA3", "POSTN", "HHEX"),
    chromosome = c("18", "13", "10")
)
```

Merge the datasets:

```r
merged_data <- merge(
    expression_data,
    gene_annotation,
    by = "gene"
)

print(merged_data)
```

The `gene` column is used as the common identifier.

### 11.4 Understand Merge Types

The `merge()` function supports different types of joins.

| Join type | Argument | Description |
|---|---|---|
| Inner join | Default | Keeps matching identifiers |
| Left join | `all.x = TRUE` | Keeps all rows from the first dataset |
| Right join | `all.y = TRUE` | Keeps all rows from the second dataset |
| Full join | `all = TRUE` | Keeps all identifiers from both datasets |

Example:

```r
merge(
    expression_data,
    gene_annotation,
    by = "gene",
    all.x = TRUE
)
```

This retains every gene from `expression_data`, even if an annotation is unavailable.

**Important:** Check whether identifiers are unique before merging. Duplicate identifiers can produce multiple matching rows and unexpectedly increase the number of observations.

---

## 12. Introduction to the `dplyr` Package

Base R provides many functions for data manipulation.

The `dplyr` package provides an alternative approach with functions designed for common data manipulation tasks.

It is part of the tidyverse collection of R packages.

### 12.1 Install `dplyr`

```r
install.packages("dplyr")
```

### 12.2 Load the Package

```r
library(dplyr)
```

### 12.3 Create a Practice Dataset

```r
gene_data <- data.frame(
    gene = c(
        "LAMA3",
        "POSTN",
        "HHEX",
        "LHX1",
        "FZD5"
    ),
    control = c(100, 200, 50, 300, 80),
    treated = c(150, 250, 70, 400, 120)
)
```

### 12.4 Select Columns Using `select()`

```r
select(
    gene_data,
    gene,
    control
)
```

This selects the gene and control columns.

### 12.5 Filter Rows Using `filter()`

```r
filter(
    gene_data,
    treated > 150
)
```

This retains genes with treated measurements greater than 150.

### 12.6 Arrange Rows Using `arrange()`

Ascending order:

```r
arrange(
    gene_data,
    control
)
```

Descending order:

```r
arrange(
    gene_data,
    desc(control)
)
```

### 12.7 Create New Columns Using `mutate()`

```r
gene_data <- mutate(
    gene_data,
    difference = treated - control
)

print(gene_data)
```

### 12.8 Summarise Data Using `summarise()`

```r
summarise(
    gene_data,
    mean_control = mean(control),
    mean_treated = mean(treated)
)
```

### 12.9 Group Data Using `group_by()`

Create an experimental condition column:

```r
sample_data <- data.frame(
    sample = c("S01", "S02", "S03", "S04"),
    condition = c(
        "Control",
        "Control",
        "Treated",
        "Treated"
    ),
    expression = c(100, 120, 180, 200)
)
```

Calculate mean expression for each condition:

```r
sample_data %>%
    group_by(condition) %>%
    summarise(
        mean_expression = mean(expression)
    )
```

The pipe operator `%>%` passes the result of one operation to the next.

### 12.10 Common `dplyr` Functions

| Function | Purpose |
|---|---|
| `select()` | Select columns |
| `filter()` | Select rows based on conditions |
| `arrange()` | Sort rows |
| `mutate()` | Create or modify columns |
| `summarise()` | Calculate summary statistics |
| `group_by()` | Group observations |
| `rename()` | Rename columns |
| `distinct()` | Remove duplicate rows |
| `left_join()` | Join datasets while retaining all rows from the left dataset |

These functions are widely used in biological data processing.

---

## 13. Understanding the Pipe Operator

The pipe operator sends the output of one operation into the next operation.

The native R pipe is `|>`.

The `dplyr` package also supports `%>%`.

### 13.1 Without a Pipe

```r
filtered_data <- filter(
    gene_data,
    treated > 150
)

sorted_data <- arrange(
    filtered_data,
    desc(treated)
)

print(sorted_data)
```

### 13.2 With a Pipe

```r
gene_data %>%
    filter(treated > 150) %>%
    arrange(desc(treated))
```

This performs the operations in sequence:

1. Start with `gene_data`.
2. Retain rows where treated expression is greater than 150.
3. Sort the remaining rows in descending order of treated expression.

### 13.3 Using the Native R Pipe

```r
gene_data |>
    subset(treated > 150) |>
    transform(
        difference = treated - control
    )
```

The native pipe `|>` is available in modern versions of R.

---

## 14. Practical Exercise: Manipulating Gene-Expression Data

This exercise combines the main data manipulation techniques from the chapter.

### 14.1 Create the Dataset

```r
gene_expression <- data.frame(
    gene = c(
        "LAMA3",
        "POSTN",
        "HHEX",
        "LHX1",
        "FZD5",
        "LEFTY2",
        "WNT3A",
        "NODAL"
    ),
    control = c(
        100, 200, 50, 300,
        80, 120, 90, 150
    ),
    treated = c(
        150, 250, 70, 400,
        120, 180, 110, 200
    )
)
```

### 14.2 Inspect the Dataset

```r
head(gene_expression)

str(gene_expression)

dim(gene_expression)
```

### 14.3 Calculate Expression Differences

```r
gene_expression$difference <-
    gene_expression$treated -
    gene_expression$control
```

### 14.4 Calculate Mean Expression

```r
gene_expression$mean_expression <-
    rowMeans(
        gene_expression[, c("control", "treated")]
    )
```

### 14.5 Calculate Percentage Change

```r
gene_expression$percentage_change <-
    (
        gene_expression$treated -
        gene_expression$control
    ) / gene_expression$control * 100
```

### 14.6 Filter Genes with Treated Expression Greater Than 150

```r
high_expression <- gene_expression[
    gene_expression$treated > 150,
]

print(high_expression)
```

### 14.7 Sort Genes by Treated Expression

```r
sorted_expression <- gene_expression[
    order(
        gene_expression$treated,
        decreasing = TRUE
    ),
]

print(sorted_expression)
```

### 14.8 Calculate the Average Expression Across All Genes

```r
mean(gene_expression$control)

mean(gene_expression$treated)
```

### 14.9 Export the Processed Dataset

```r
write.csv(
    gene_expression,
    "processed_gene_expression.csv",
    row.names = FALSE
)
```

### 14.10 Import the Processed Dataset

```r
final_data <- read.csv(
    "processed_gene_expression.csv"
)

print(final_data)
```

### 14.11 Inspect the Final Dataset

```r
str(final_data)

summary(final_data)

dim(final_data)
```

The dataset now contains the original measurements and the calculated variables.

---

## 15. Common Errors and Troubleshooting

### 15.1 Incorrect Column Name

Example:

```r
gene_data$Control
```

If the actual column is named `control`, R will not find the intended column.

Check:

```r
colnames(gene_data)
```

R is case-sensitive.

### 15.2 Missing Values Affect Calculations

Example:

```r
mean(c(10, 20, NA, 40))
```

The result is `NA`.

Use:

```r
mean(
    c(10, 20, NA, 40),
    na.rm = TRUE
)
```

### 15.3 Incorrect Data Frame Dimensions When Combining

Example:

```r
control <- c(100, 200, 300)

treated <- c(150, 250)
```

Combining vectors of different lengths into a data frame produces an error.

Check:

```r
length(control)

length(treated)
```

Ensure that corresponding variables have compatible lengths.

### 15.4 Unexpected Number of Rows After Merging

Possible causes:

- Duplicate identifiers.
- Incorrect matching columns.
- Multiple matches for the same identifier.

Check:

```r
anyDuplicated(expression_data$gene)

anyDuplicated(gene_annotation$gene)
```

Investigate duplicate identifiers before merging.

### 15.5 Function Not Found

Example:

```text
Error: could not find function "filter"
```

Possible cause: the required package has not been loaded.

Use:

```r
library(dplyr)
```

### 15.6 Conflicting Function Names

Some packages provide functions with names that overlap with base R or other packages.

For clarity, specify the package:

```r
dplyr::filter(gene_data, treated > 150)
```

This explicitly uses the `filter()` function from `dplyr`.

---

## 16. Best Practices

1. Inspect datasets before manipulating them.
2. Check column names and data types.
3. Use meaningful names for newly created variables.
4. Preserve original measurements when creating transformed variables.
5. Check for missing values before calculations.
6. Understand the biological meaning of duplicate identifiers.
7. Verify sample and gene identifiers before merging datasets.
8. Check dataset dimensions after filtering and combining.
9. Avoid changing the order of samples without updating associated metadata.
10. Keep raw data separate from processed data.
11. Use clear and reproducible data manipulation steps.
12. Use base R or `dplyr` consistently within a workflow where practical.
13. Document important filtering criteria.
14. Do not interpret a difference in expression as statistically significant without appropriate statistical testing.

---

## 17. Key Takeaways

- Data manipulation prepares datasets for analysis.
- `[]` selects rows and columns.
- `$` accesses a named column.
- `%in%` checks membership in a set of values.
- `&` and `|` combine logical conditions.
- `order()` sorts observations.
- `rowMeans()` and `colMeans()` calculate means.
- `apply()` applies functions across matrix dimensions.
- `is.na()` identifies missing values.
- `na.omit()` removes observations containing missing values.
- `duplicated()` identifies repeated values.
- `unique()` removes duplicate rows or values.
- `rbind()` combines rows.
- `cbind()` combines columns.
- `merge()` joins datasets using common identifiers.
- `dplyr` provides useful functions for data manipulation.
- The pipe operator connects multiple operations into a workflow.

---

## 18. References and Further Reading

1. R Introduction Manual: https://cran.r-project.org/doc/manuals/r-release/R-intro.html
2. R Data Manipulation Documentation: https://www.rdocumentation.org/
3. dplyr Documentation: https://dplyr.tidyverse.org/
4. Tidyverse Documentation: https://www.tidyverse.org/
5. R for Data Science: https://r4ds.hadley.nz/
6. Bioconductor: https://bioconductor.org/
