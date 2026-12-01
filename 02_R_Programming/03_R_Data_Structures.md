
# 03. R Data Structures

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Understand the main data structures available in R.
- Create and manipulate vectors.
- Create and access matrices.
- Understand multidimensional arrays.
- Create and manipulate lists.
- Create and inspect data frames.
- Understand factors and categorical variables.
- Access rows, columns and individual elements.
- Understand the differences between data structures.
- Identify suitable data structures for biological datasets.

---

## 2. Introduction to R Data Structures

A data structure is a way of organising and storing information so that it can be accessed and analysed efficiently.

In bioinformatics, biological information is stored in different forms.

For example:

- Gene identifiers are stored as character data.
- Gene-expression measurements are stored as numerical data.
- Sample conditions are stored as categorical data.
- Expression matrices contain measurements for multiple genes across multiple samples.
- Single-cell datasets contain large matrices and associated cell and gene metadata.

R provides different data structures to represent these types of information.

### 2.1 Main Data Structures in R

| Data structure | Dimensions | Data types | Example application |
|---|---|---|---|
| Vector | One-dimensional | One basic type | Gene-expression values |
| Matrix | Two-dimensional | One basic type | Gene-expression matrix |
| Array | Multiple dimensions | One basic type | Multidimensional measurements |
| List | Flexible | Different types allowed | Complex analysis results |
| Data frame | Two-dimensional | Different types across columns | Sample metadata |
| Factor | One-dimensional categorical variable | Defined categories | Control and treated groups |

### 2.2 Understanding Homogeneous and Heterogeneous Structures

**Homogeneous data structures**

All elements generally have the same basic data type.

Examples:

- Vector.
- Matrix.
- Array.

**Heterogeneous data structures**

Different elements or columns can contain different data types.

Examples:

- List.
- Data frame.

This distinction helps determine which structure is appropriate for a particular dataset.

---

## 3. Vectors

A vector is a one-dimensional data structure containing elements of the same basic type.

Vectors are among the most frequently used structures in R.

### 3.1 Creating a Numerical Vector

```r
gene_expression <- c(10, 20, 30, 40, 50)

print(gene_expression)
```

Output:

```text
[1] 10 20 30 40 50
```

### 3.2 Creating a Character Vector

```r
gene_names <- c("LAMA3", "POSTN", "HHEX", "LHX1")

print(gene_names)
```

### 3.3 Creating a Logical Vector

```r
gene_detected <- c(TRUE, TRUE, FALSE, TRUE)

print(gene_detected)
```

### 3.4 Inspecting a Vector

Use:

```r
class(gene_expression)

typeof(gene_expression)

length(gene_expression)

str(gene_expression)
```

| Function | Purpose |
|---|---|
| `class()` | Identifies the object's class |
| `typeof()` | Identifies the underlying storage type |
| `length()` | Returns the number of elements |
| `str()` | Displays the object's structure |

### 3.5 Naming Vector Elements

```r
gene_expression <- c(10, 20, 30)

names(gene_expression) <- c("LAMA3", "POSTN", "HHEX")

print(gene_expression)
```

Access an element by name:

```r
gene_expression["POSTN"]
```

### 3.6 Selecting Vector Elements

```r
gene_expression[1]

gene_expression[2:3]

gene_expression[c(1, 3)]
```

### 3.7 Biological Application

A vector can store gene-expression measurements for a single sample.

```r
sample_01_expression <- c(120, 250, 80, 300)

names(sample_01_expression) <- c(
    "LAMA3",
    "POSTN",
    "HHEX",
    "LHX1"
)

print(sample_01_expression)
```

This represents four example gene measurements from one sample.

---

## 4. Matrices

A matrix is a two-dimensional data structure containing rows and columns.

All elements in a matrix must have the same basic data type.

Matrices are particularly important in gene-expression analysis.

For example, a gene-expression matrix can contain:

- Genes as rows.
- Samples as columns.
- Expression measurements as values.

### 4.1 Creating a Matrix

Use the `matrix()` function.

Syntax:

```r
matrix(data, nrow, ncol)
```

Example:

```r
expression_matrix <- matrix(
    data = 1:12,
    nrow = 3,
    ncol = 4
)

print(expression_matrix)
```

Output:

```text
     [,1] [,2] [,3] [,4]
[1,]    1    4    7   10
[2,]    2    5    8   11
[3,]    3    6    9   12
```

By default, R fills matrices column by column.

### 4.2 Fill a Matrix Row by Row

Use `byrow = TRUE`.

```r
expression_matrix <- matrix(
    data = 1:12,
    nrow = 3,
    ncol = 4,
    byrow = TRUE
)

print(expression_matrix)
```

Output:

```text
     [,1] [,2] [,3] [,4]
[1,]    1    2    3    4
[2,]    5    6    7    8
[3,]    9   10   11   12
```

### 4.3 Assign Row and Column Names

Biological matrices should have meaningful row and column names.

```r
expression_matrix <- matrix(
    data = c(
        10, 20, 30,
        15, 25, 35,
        12, 22, 32
    ),
    nrow = 3,
    ncol = 3
)

rownames(expression_matrix) <- c(
    "LAMA3",
    "POSTN",
    "HHEX"
)

colnames(expression_matrix) <- c(
    "Control_01",
    "Control_02",
    "Treated_01"
)

print(expression_matrix)
```

Here:

- Rows represent genes.
- Columns represent samples.
- Values represent example expression measurements.

### 4.4 Inspect Matrix Dimensions

Use:

```r
dim(expression_matrix)
```

Output:

```text
[1] 3 3
```

The first number represents rows.

The second number represents columns.

Other useful functions:

```r
nrow(expression_matrix)

ncol(expression_matrix)

length(expression_matrix)
```

Remember:

- `nrow()` returns the number of rows.
- `ncol()` returns the number of columns.
- `length()` returns the total number of elements.

### 4.5 Access Matrix Elements

Use square brackets with row and column positions.

Syntax:

```r
matrix[row, column]
```

Access the first row and first column:

```r
expression_matrix[1, 1]
```

Access the second row:

```r
expression_matrix[2, ]
```

Access the third column:

```r
expression_matrix[, 3]
```

Access multiple rows and columns:

```r
expression_matrix[1:2, 1:2]
```

### 4.6 Access Elements Using Names

```r
expression_matrix["POSTN", "Control_02"]
```

This is often easier to interpret than using numerical positions.

### 4.7 Calculate Row and Column Sums

Calculate the sum for each gene:

```r
rowSums(expression_matrix)
```

Calculate the sum for each sample:

```r
colSums(expression_matrix)
```

### 4.8 Calculate Row and Column Means

```r
rowMeans(expression_matrix)

colMeans(expression_matrix)
```

These functions are useful for summarising numerical matrices.

**Important:** The biological meaning of a row mean or column mean depends on how the matrix was generated. Do not interpret these values without considering the measurement type and normalisation method.

### 4.9 Transpose a Matrix

The `t()` function switches rows and columns.

```r
t(expression_matrix)
```

This is called matrix transposition.

It can be useful when a downstream tool expects samples as rows rather than columns, or vice versa.

### 4.10 Biological Application: Gene-Expression Matrix

A simplified gene-expression matrix:

```r
gene_expression <- matrix(
    c(
        100, 120, 150,
        200, 180, 220,
        50, 60, 75,
        300, 280, 350
    ),
    nrow = 4,
    byrow = TRUE
)

rownames(gene_expression) <- c(
    "LAMA3",
    "POSTN",
    "HHEX",
    "LHX1"
)

colnames(gene_expression) <- c(
    "Control_01",
    "Control_02",
    "Treated_01"
)

print(gene_expression)
```

This is a simplified example of how gene-expression measurements can be arranged.

---

## 5. Arrays

An array is a data structure that can store values across more than two dimensions.

A matrix has two dimensions.

An array can have three or more dimensions.

All elements in an array must have the same basic data type.

### 5.1 Creating a Three-Dimensional Array

Use the `array()` function.

```r
expression_array <- array(
    data = 1:24,
    dim = c(3, 4, 2)
)

print(expression_array)
```

The dimensions represent:

- 3 rows.
- 4 columns.
- 2 matrices or layers.

### 5.2 Inspect Array Dimensions

```r
dim(expression_array)
```

Output:

```text
[1] 3 4 2
```

### 5.3 Access Array Elements

```r
expression_array[1, 2, 1]
```

The three indices represent:

1. Row.
2. Column.
3. Third dimension.

### 5.4 Access an Entire Layer

```r
expression_array[, , 1]
```

This extracts the first matrix.

```r
expression_array[, , 2]
```

This extracts the second matrix.

### 5.5 Biological Application

An array can represent measurements organised across multiple dimensions.

For example, a hypothetical dataset might contain:

- Genes.
- Developmental stages.
- Experimental conditions.

The dimensions would need to be defined according to the biological experiment.

**Important:** Arrays are useful for multidimensional numerical data, but many common bioinformatics workflows use matrices, data frames or specialised Bioconductor objects instead.

---

## 6. Lists

A list is a flexible data structure that can contain elements of different types.

Unlike vectors and matrices, lists can contain:

- Numbers.
- Character vectors.
- Logical values.
- Matrices.
- Data frames.
- Other lists.
- Functions.

Lists are useful when multiple types of information need to be stored together.

### 6.1 Creating a List

Use the `list()` function.

```r
sample_information <- list(
    sample_id = "Sample_01",
    condition = "Control",
    age = 12,
    gene_expression = c(10, 20, 30)
)

print(sample_information)
```

### 6.2 Inspect a List

```r
class(sample_information)

length(sample_information)

str(sample_information)
```

### 6.3 Access List Elements Using `$`

```r
sample_information$sample_id

sample_information$condition

sample_information$age

sample_information$gene_expression
```

### 6.4 Access List Elements Using Double Square Brackets

```r
sample_information[["sample_id"]]
```

Double square brackets extract the element itself.

### 6.5 Difference Between `[]` and `[[]]`

Consider:

```r
sample_information["sample_id"]
```

This returns a smaller list containing the selected element.

Now:

```r
sample_information[["sample_id"]]
```

This returns the element itself.

Remember:

- `[]` selects a portion of the list.
- `[[]]` extracts one element from the list.
- `$` accesses a named element.

### 6.6 Add a New Element

```r
sample_information$platform <- "Illumina"

print(sample_information)
```

### 6.7 Remove an Element

```r
sample_information$platform <- NULL
```

This removes the named element.

### 6.8 Biological Application

A list can store multiple types of information associated with one sample.

```r
sample_01 <- list(
    sample_id = "Sample_01",
    organism = "Mouse",
    condition = "Control",
    genes = c("LAMA3", "POSTN", "HHEX"),
    expression = c(100, 200, 50)
)

str(sample_01)
```

This keeps related information together.

---

## 7. Data Frames

A data frame is a two-dimensional tabular structure.

It is one of the most important data structures in R.

A data frame contains:

- Rows representing observations or samples.
- Columns representing variables.
- Columns that can contain different data types.

For example, a sample metadata table may contain:

- Sample identifiers.
- Experimental conditions.
- Organisms.
- Age.
- Sequencing platforms.

### 7.1 Creating a Data Frame

Use the `data.frame()` function.

```r
sample_metadata <- data.frame(
    sample_id = c("S01", "S02", "S03", "S04"),
    condition = c("Control", "Control", "Treated", "Treated"),
    age = c(10, 12, 11, 13),
    expression = c(100, 120, 180, 200)
)

print(sample_metadata)
```

Output:

```text
  sample_id condition age expression
1       S01   Control  10        100
2       S02   Control  12        120
3       S03   Treated  11        180
4       S04   Treated  13        200
```

### 7.2 Inspect a Data Frame

Use:

```r
class(sample_metadata)

str(sample_metadata)

summary(sample_metadata)
```

### 7.3 Check the Number of Rows and Columns

```r
dim(sample_metadata)

nrow(sample_metadata)

ncol(sample_metadata)
```

### 7.4 Display Column Names

```r
colnames(sample_metadata)
```

### 7.5 Display Row Names

```r
rownames(sample_metadata)
```

### 7.6 Access a Column Using `$`

```r
sample_metadata$sample_id

sample_metadata$condition

sample_metadata$expression
```

### 7.7 Access a Column Using Double Square Brackets

```r
sample_metadata[["condition"]]
```

### 7.8 Access a Column Using Single Square Brackets

```r
sample_metadata["condition"]
```

This returns a data frame containing the selected column.

### 7.9 Access a Specific Row

```r
sample_metadata[1, ]
```

This returns the first row.

### 7.10 Access a Specific Column

```r
sample_metadata[, "condition"]
```

This extracts the condition column as a vector by default.

### 7.11 Access a Specific Cell

```r
sample_metadata[2, 3]
```

This extracts the value in row 2 and column 3.

### 7.12 Select Multiple Rows and Columns

```r
sample_metadata[1:2, 1:3]
```

This selects:

- Rows 1 and 2.
- Columns 1, 2 and 3.

### 7.13 Add a New Column

```r
sample_metadata$batch <- c("Batch_1", "Batch_1", "Batch_2", "Batch_2")

print(sample_metadata)
```

### 7.14 Add a New Row

```r
new_sample <- data.frame(
    sample_id = "S05",
    condition = "Treated",
    age = 14,
    expression = 220,
    batch = "Batch_2"
)

sample_metadata <- rbind(sample_metadata, new_sample)

print(sample_metadata)
```

The new row must have compatible columns and values.

### 7.15 Remove a Column

```r
sample_metadata$batch <- NULL
```

### 7.16 Filter Rows Using a Condition

Select only treated samples:

```r
treated_samples <- sample_metadata[
    sample_metadata$condition == "Treated",
]

print(treated_samples)
```

Select samples with expression greater than 150:

```r
high_expression_samples <- sample_metadata[
    sample_metadata$expression > 150,
]

print(high_expression_samples)
```

### 7.17 Sort a Data Frame

Sort by expression in ascending order:

```r
sample_metadata[
    order(sample_metadata$expression),
]
```

Sort by expression in descending order:

```r
sample_metadata[
    order(sample_metadata$expression, decreasing = TRUE),
]
```

### 7.18 Biological Application

Data frames are commonly used to store sample metadata.

For example:

| sample_id | condition | organism | batch |
|---|---|---|---|
| S01 | Control | Mouse | Batch_1 |
| S02 | Control | Mouse | Batch_1 |
| S03 | Treated | Mouse | Batch_2 |
| S04 | Treated | Mouse | Batch_2 |

This information can later be used to organise and interpret sequencing experiments.

---

## 8. Factors

A factor is a data structure used to represent categorical variables.

Examples of categorical biological variables include:

- Control and treated.
- Male and female.
- Healthy and diseased.
- Different developmental stages.
- Different experimental batches.

Factors store categorical values using defined levels.

### 8.1 Create a Factor

Use:

```r
condition <- factor(
    c("Control", "Control", "Treated", "Treated")
)

print(condition)
```

### 8.2 Inspect Factor Levels

```r
levels(condition)
```

Output:

```text
[1] "Control" "Treated"
```

### 8.3 Count Factor Categories

```r
table(condition)
```

Output:

```text
condition
Control Treated
      2       2
```

### 8.4 Define the Order of Factor Levels

By default, R generally orders character levels alphabetically.

However, biological experiments may require a meaningful order.

For example, developmental stages may have a natural progression.

```r
developmental_stage <- factor(
    c("Blastocyst", "Zygote", "Morula", "Blastocyst"),
    levels = c("Zygote", "Morula", "Blastocyst"),
    ordered = TRUE
)

print(developmental_stage)
```

Inspect:

```r
levels(developmental_stage)
```

### 8.5 Why Are Factors Important?

Factors are important when:

- Defining experimental groups.
- Performing statistical modelling.
- Comparing conditions.
- Organising developmental stages.
- Setting reference categories in models.

**Important:** The choice of reference level can affect the interpretation of statistical model coefficients. Factor levels should be set deliberately before modelling.

---

## 9. Comparing Matrices and Data Frames

Matrices and data frames both contain rows and columns, but they have different properties.

| Feature | Matrix | Data frame |
|---|---|---|
| Dimensions | Two-dimensional | Two-dimensional |
| Data types | One basic type | Different types across columns |
| Rows | Yes | Yes |
| Columns | Yes | Yes |
| Row and column names | Supported | Supported |
| Common application | Numerical expression measurements | Sample metadata and mixed-variable tables |

### 9.1 Example: Matrix

```r
expression_matrix <- matrix(
    c(100, 120, 150, 200),
    nrow = 2
)

print(expression_matrix)
```

All values are numerical.

### 9.2 Example: Data Frame

```r
sample_data <- data.frame(
    sample_id = c("S01", "S02"),
    condition = c("Control", "Treated"),
    expression = c(100, 200)
)

print(sample_data)
```

The columns contain different data types.

### 9.3 What Happens When Different Data Types Are Combined in a Matrix?

```r
mixed_matrix <- matrix(
    c(1, 2, "Control", "Treated"),
    nrow = 2
)

print(mixed_matrix)

class(mixed_matrix)
```

The values are coerced to a common type, in this case character.

This is why a data frame is generally more suitable for tabular data containing mixed variable types.

---

## 10. Combining Data Structures

R allows different data structures to be combined.

### 10.1 Combine Vectors into a Matrix

Use `cbind()` to combine vectors as columns.

```r
control <- c(100, 120, 150)

treated <- c(180, 200, 220)

expression_matrix <- cbind(control, treated)

print(expression_matrix)
```

Use `rbind()` to combine vectors as rows.

```r
expression_matrix <- rbind(control, treated)

print(expression_matrix)
```

### 10.2 Combine Data Frames Using `rbind()`

`rbind()` combines data frames by adding rows.

```r
control_data <- data.frame(
    sample_id = c("C01", "C02"),
    condition = c("Control", "Control")
)

treated_data <- data.frame(
    sample_id = c("T01", "T02"),
    condition = c("Treated", "Treated")
)

combined_data <- rbind(control_data, treated_data)

print(combined_data)
```

The data frames must have compatible columns.

### 10.3 Combine Data Frames Using `cbind()`

`cbind()` combines objects by adding columns.

```r
sample_id <- c("S01", "S02", "S03")

condition <- c("Control", "Treated", "Control")

sample_data <- cbind(sample_id, condition)

print(sample_data)
```

When combining data by columns, make sure the rows correspond to the same observations and are in the correct order.

---

## 11. Importing and Exporting Data Frames

Bioinformatics analyses frequently use external data files.

R can read and write common file formats.

### 11.1 Create a Data Frame

```r
gene_data <- data.frame(
    gene = c("LAMA3", "POSTN", "HHEX"),
    expression = c(100, 200, 150)
)
```

### 11.2 Export a CSV File

Use:

```r
write.csv(
    gene_data,
    file = "gene_expression.csv",
    row.names = FALSE
)
```

This saves the data frame as a CSV file in the working directory.

The argument `row.names = FALSE` prevents R from writing row names as an additional column.

### 11.3 Import a CSV File

Use:

```r
imported_data <- read.csv("gene_expression.csv")
```

### 11.4 Inspect Imported Data

```r
head(imported_data)

str(imported_data)

dim(imported_data)

summary(imported_data)
```

### 11.5 Read a Tab-Separated File

A tab-separated file commonly uses the `.tsv` extension.

```r
gene_data_tsv <- read.delim("gene_expression.tsv")
```

### 11.6 Export a Tab-Separated File

```r
write.table(
    gene_data,
    file = "gene_expression.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
```

**Important:** File paths must point to the correct location. For large biological datasets, inspect the imported object before starting downstream analysis.

---

## 12. Practical Exercise: Create a Biological Dataset

This exercise combines vectors, matrices, data frames and factors.

### 12.1 Create Gene Names

```r
gene_names <- c(
    "LAMA3",
    "POSTN",
    "HHEX",
    "LHX1",
    "FZD5"
)
```

### 12.2 Create Expression Measurements

```r
control_01 <- c(100, 200, 50, 300, 80)

control_02 <- c(110, 190, 55, 310, 85)

treated_01 <- c(150, 250, 70, 400, 120)

treated_02 <- c(160, 260, 75, 420, 130)
```

### 12.3 Create an Expression Matrix

```r
expression_matrix <- cbind(
    control_01,
    control_02,
    treated_01,
    treated_02
)

rownames(expression_matrix) <- gene_names

print(expression_matrix)
```

### 12.4 Inspect the Matrix

```r
dim(expression_matrix)

rownames(expression_matrix)

colnames(expression_matrix)

str(expression_matrix)
```

### 12.5 Calculate Mean Expression for Each Gene

```r
gene_mean <- rowMeans(expression_matrix)

print(gene_mean)
```

### 12.6 Create Sample Metadata

```r
sample_metadata <- data.frame(
    sample_id = c(
        "Control_01",
        "Control_02",
        "Treated_01",
        "Treated_02"
    ),
    condition = c(
        "Control",
        "Control",
        "Treated",
        "Treated"
    ),
    batch = c(
        "Batch_1",
        "Batch_1",
        "Batch_2",
        "Batch_2"
    )
)

print(sample_metadata)
```

### 12.7 Convert Conditions into Factors

```r
sample_metadata$condition <- factor(
    sample_metadata$condition,
    levels = c("Control", "Treated")
)

print(sample_metadata$condition)
```

### 12.8 Count Samples in Each Condition

```r
table(sample_metadata$condition)
```

### 12.9 Create a Gene Summary Data Frame

```r
gene_summary <- data.frame(
    gene = rownames(expression_matrix),
    mean_expression = rowMeans(expression_matrix)
)

print(gene_summary)
```

### 12.10 Export the Results

```r
write.csv(
    gene_summary,
    file = "gene_summary.csv",
    row.names = FALSE
)
```

### 12.11 Import the Results

```r
imported_gene_summary <- read.csv("gene_summary.csv")

print(imported_gene_summary)
```

These are artificial example measurements created to practise R data structures. They are not biological experimental results.

---

## 13. Common Errors and Troubleshooting

### 13.1 Different Vector Lengths

Example:

```r
gene_names <- c("LAMA3", "POSTN", "HHEX")

expression <- c(100, 200)
```

Combining these directly into a data frame will produce an error because the columns have different lengths.

Check:

```r
length(gene_names)

length(expression)
```

Ensure that corresponding columns have compatible lengths.

### 13.2 Unexpected Character Conversion in a Matrix

Example:

```r
matrix(
    c(10, 20, "Control", "Treated"),
    nrow = 2
)
```

R converts all elements to character because a matrix requires a common basic data type.

Use a data frame when columns contain different types.

### 13.3 Incorrect Matrix Dimensions

Example:

```r
matrix(1:10, nrow = 3, ncol = 4)
```

This produces a warning because the requested dimensions require 12 elements, but only 10 are supplied.

Check:

```r
length(1:10)

3 * 4
```

Ensure that the supplied data and intended dimensions are compatible.

### 13.4 Incorrect Row or Column Names

The number of row names must match the number of rows.

The number of column names must match the number of columns.

Check:

```r
dim(expression_matrix)
```

### 13.5 Incorrect Data Frame Column Name

Example:

```r
sample_metadata$condition
```

If the column does not exist, the result may be `NULL`.

Inspect:

```r
colnames(sample_metadata)
```

### 13.6 Incorrect List Extraction

Remember the difference:

```r
sample_information["sample_id"]

sample_information[["sample_id"]]
```

The first returns a list containing the selected element.

The second extracts the element itself.

### 13.7 Missing File During Import

Example:

```text
Error: cannot open file
```

Check:

```r
getwd()

list.files()
```

Confirm that the file exists and the path is correct.

---

## 14. Best Practices

1. Choose the data structure that matches the information being stored.
2. Use vectors for collections of values of the same basic type.
3. Use matrices for two-dimensional homogeneous numerical data.
4. Use arrays for multidimensional homogeneous data.
5. Use lists to store related objects of different types.
6. Use data frames for tabular data containing different variable types.
7. Use factors for categorical variables.
8. Assign meaningful row and column names to biological matrices.
9. Check dimensions before combining datasets.
10. Check column names and data types after importing files.
11. Ensure that sample identifiers match between expression matrices and metadata.
12. Avoid mixing gene identifiers and numerical measurements in a matrix.
13. Preserve the correct order of samples when combining datasets.
14. Inspect imported and exported files before downstream analysis.

---

## 15. Key Takeaways

- R provides several data structures for organising information.
- Vectors store one-dimensional collections of values of a common basic type.
- Matrices store two-dimensional homogeneous data.
- Arrays store multidimensional homogeneous data.
- Lists can contain objects of different types.
- Data frames organise tabular data with different data types across columns.
- Factors represent categorical variables.
- `matrix()` creates matrices.
- `array()` creates arrays.
- `list()` creates lists.
- `data.frame()` creates data frames.
- `dim()` returns dimensions.
- `rbind()` combines rows.
- `cbind()` combines columns.
- `read.csv()` imports CSV files.
- `write.csv()` exports data frames to CSV files.
- Data structure selection is important for accurate biological data analysis.

---

## 16. References and Further Reading

1. R Introduction Manual: https://cran.r-project.org/doc/manuals/r-release/R-intro.html
2. R Data Structures Documentation: https://cran.r-project.org/doc/manuals/r-release/R-lang.html
3. R Documentation: https://www.rdocumentation.org/
4. R Project: https://www.r-project.org/
5. Bioconductor: https://bioconductor.org/
