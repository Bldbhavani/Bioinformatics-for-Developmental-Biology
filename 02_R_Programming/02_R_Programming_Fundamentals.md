
# 02. R Programming Fundamentals

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Create and manipulate variables in R.
- Understand arithmetic, relational and logical operators.
- Work with different types of data.
- Create and manipulate vectors.
- Generate sequences and repeated values.
- Access individual elements using indexing.
- Perform calculations on vectors.
- Apply logical conditions to biological data.
- Identify and handle missing values.
- Understand basic type conversion.
- Write simple R commands for biological datasets.

---

## 2. Variables and Assignment

A variable is a named object used to store information in R.

Variables allow us to store values and reuse them throughout an analysis.

### 2.1 Creating Variables

Use the assignment operator `<-` to assign a value.

```r
gene_name <- "LAMA3"

gene_expression <- 25.6

sample_count <- 10
```

Here:

- `gene_name` stores a character value.
- `gene_expression` stores a numerical value.
- `sample_count` stores an integer-like numerical value.

### 2.2 Displaying Variables

Enter the variable name:

```r
gene_name

gene_expression

sample_count
```

Alternatively, use:

```r
print(gene_name)
```

### 2.3 Updating Variables

Variables can be reassigned.

```r
gene_expression <- 25.6

gene_expression <- 30.2

print(gene_expression)
```

Output:

```text
[1] 30.2
```

The new assignment replaces the previous value.

### 2.4 Using Variables in Calculations

```r
control_samples <- 25

treated_samples <- 30

total_samples <- control_samples + treated_samples

print(total_samples)
```

Output:

```text
[1] 55
```

### 2.5 Assigning the Result of a Calculation

```r
control_expression <- 15

treated_expression <- 25

expression_difference <- treated_expression - control_expression

print(expression_difference)
```

Output:

```text
[1] 10
```

### 2.6 Naming Rules for Variables

R variable names should follow these conventions:

- Names can contain letters, numbers, periods and underscores.
- Names must begin with a letter or a period.
- If a name begins with a period, the next character should not be a digit.
- Spaces are not allowed in ordinary variable names.
- R is case-sensitive.

Valid names:

```r
gene_name <- "LAMA3"

sample_01 <- 10

mean_expression <- 25.5

control.group <- "Control"
```

Invalid or problematic examples:

```r
# 1sample <- 10
# gene name <- "LAMA3"
# gene-name <- "LAMA3"
```

### 2.7 R Is Case-Sensitive

```r
Gene_name <- "LAMA3"

gene_name <- "POSTN"
```

These are two separate objects.

Check:

```r
Gene_name

gene_name
```

---

## 3. Arithmetic Operators

Arithmetic operators perform mathematical calculations.

| Operator | Meaning | Example |
|---|---|---|
| `+` | Addition | `10 + 5` |
| `-` | Subtraction | `10 - 5` |
| `*` | Multiplication | `10 * 5` |
| `/` | Division | `10 / 5` |
| `^` | Exponentiation | `2^3` |
| `%%` | Modulus (remainder) | `10 %% 3` |
| `%/%` | Integer division | `10 %/% 3` |

### 3.1 Examples

```r
10 + 5

10 - 5

10 * 5

10 / 5

2^3

10 %% 3

10 %/% 3
```

Expected output:

```text
[1] 15
[1] 5
[1] 50
[1] 2
[1] 8
[1] 1
[1] 3
```

### 3.2 Using Arithmetic with Biological Measurements

Suppose we have the following expression measurements:

```r
control_expression <- 120

treated_expression <- 180
```

Calculate the difference:

```r
expression_difference <- treated_expression - control_expression

print(expression_difference)
```

Calculate the fold change:

```r
fold_change <- treated_expression / control_expression

print(fold_change)
```

Output:

```text
[1] 60
[1] 1.5
```

The treated measurement is 1.5 times the control measurement.

**Important:** This is a simple ratio calculated from example values. It is not a complete differential-expression analysis. Biological replication, normalisation and statistical testing are required for appropriate RNA-seq interpretation.

---

## 4. Relational Operators

Relational operators compare two values.

The result is a logical value:

- `TRUE`
- `FALSE`

| Operator | Meaning | Example |
|---|---|---|
| `==` | Equal to | `10 == 10` |
| `!=` | Not equal to | `10 != 5` |
| `>` | Greater than | `10 > 5` |
| `<` | Less than | `5 < 10` |
| `>=` | Greater than or equal to | `10 >= 10` |
| `<=` | Less than or equal to | `5 <= 10` |

### 4.1 Examples

```r
10 == 10

10 != 5

10 > 5

5 < 10

10 >= 10

5 <= 10
```

Expected output:

```text
[1] TRUE
[1] TRUE
[1] TRUE
[1] TRUE
[1] TRUE
[1] TRUE
```

### 4.2 Compare Biological Measurements

```r
control_expression <- 100

treated_expression <- 150

treated_expression > control_expression
```

Output:

```text
[1] TRUE
```

This indicates that the treated measurement is greater than the control measurement.

### 4.3 Compare Text Values

```r
gene_name <- "LAMA3"

gene_name == "LAMA3"

gene_name == "POSTN"
```

Output:

```text
[1] TRUE
[1] FALSE
```

Text comparisons are case-sensitive.

---

## 5. Logical Operators

Logical operators combine or modify logical conditions.

| Operator | Meaning |
|---|---|
| `&` | Element-wise AND |
| `|` | Element-wise OR |
| `!` | NOT |
| `&&` | AND using the first element |
| `||` | OR using the first element |

### 5.1 AND Operator

The `&` operator returns TRUE when both conditions are TRUE.

```r
gene_expression <- 150

gene_expression > 100 & gene_expression < 200
```

Output:

```text
[1] TRUE
```

Both conditions are satisfied.

### 5.2 OR Operator

The `|` operator returns TRUE when at least one condition is TRUE.

```r
gene_expression <- 80

gene_expression < 50 | gene_expression > 70
```

Output:

```text
[1] TRUE
```

The second condition is satisfied.

### 5.3 NOT Operator

The `!` operator reverses a logical value.

```r
is_control <- TRUE

!is_control
```

Output:

```text
[1] FALSE
```

### 5.4 Difference Between `&` and `&&`

- `&` evaluates corresponding elements of vectors.
- `&&` evaluates only the first element of each operand.

Example:

```r
x <- c(TRUE, FALSE, TRUE)

y <- c(TRUE, TRUE, FALSE)

x & y
```

Output:

```text
[1]  TRUE FALSE FALSE
```

Now:

```r
x && y
```

Output:

```text
[1] TRUE
```

**Important:** Use `&` and `|` for element-wise comparisons across vectors. Use `&&` and `||` when a single logical decision is required, such as in an `if` condition.

---

## 6. Understanding Data Structures in R

R provides several data structures for storing information.

Common data structures include:

| Data structure | Description |
|---|---|
| Vector | Stores elements of one basic type |
| Matrix | Two-dimensional structure with one data type |
| Array | Multidimensional structure with one data type |
| List | Stores elements that may have different types |
| Data frame | Stores tabular data with columns that can have different types |
| Factor | Represents categorical data |

This chapter focuses mainly on vectors. Other structures will be covered in later chapters.

---

## 7. Understanding Vectors

A vector is a one-dimensional data structure that stores multiple elements of the same basic type.

Vectors are among the most commonly used structures in R.

For example, a vector can store:

- Gene-expression measurements.
- Sample identifiers.
- Read counts.
- Gene names.
- Experimental conditions.
- Protein concentrations.

### 7.1 Creating a Vector Using `c()`

The `c()` function combines values into a vector.

Example:

```r
gene_expression <- c(10, 20, 30, 40, 50)

print(gene_expression)
```

Output:

```text
[1] 10 20 30 40 50
```

### 7.2 Creating a Character Vector

```r
gene_names <- c("LAMA3", "POSTN", "HHEX", "LHX1")

print(gene_names)
```

Output:

```text
[1] "LAMA3" "POSTN" "HHEX"  "LHX1"
```

### 7.3 Creating a Logical Vector

```r
gene_detected <- c(TRUE, TRUE, FALSE, TRUE)

print(gene_detected)
```

Output:

```text
[1]  TRUE  TRUE FALSE  TRUE
```

### 7.4 Checking the Length of a Vector

The `length()` function returns the number of elements.

```r
gene_names <- c("LAMA3", "POSTN", "HHEX", "LHX1")

length(gene_names)
```

Output:

```text
[1] 4
```

### 7.5 Checking the Class of a Vector

```r
class(gene_names)

class(gene_expression)
```

### 7.6 Checking the Structure of a Vector

```r
str(gene_expression)
```

The `str()` function provides a compact description of the object.

---

## 8. Generating Sequences Using `:`, `seq()` and `rep()`

R provides convenient functions for generating numerical sequences and repeated values.

### 8.1 Colon Operator `:`

The colon operator generates a sequence of consecutive integers.

```r
numbers <- 1:10

print(numbers)
```

Output:

```text
[1] 1 2 3 4 5 6 7 8 9 10
```

It can also generate a decreasing sequence:

```r
10:1
```

Output:

```text
[1] 10 9 8 7 6 5 4 3 2 1
```

### 8.2 Using `seq()`

The `seq()` function creates sequences with more control.

Syntax:

```r
seq(from, to, by)
```

Example:

```r
seq(from = 1, to = 10, by = 2)
```

Output:

```text
[1] 1 3 5 7 9
```

Another example:

```r
seq(from = 0, to = 1, length.out = 5)
```

Output:

```text
[1] 0.00 0.25 0.50 0.75 1.00
```

### 8.3 Using `rep()`

The `rep()` function repeats values.

Example:

```r
rep(5, times = 4)
```

Output:

```text
[1] 5 5 5 5
```

Repeat a vector:

```r
rep(c("Control", "Treated"), times = 3)
```

Output:

```text
[1] "Control" "Treated" "Control" "Treated" "Control" "Treated"
```

Repeat each element:

```r
rep(c("Control", "Treated"), each = 3)
```

Output:

```text
[1] "Control" "Control" "Control" "Treated" "Treated" "Treated"
```

### 8.4 Biological Application

Create sample labels:

```r
sample_ids <- paste0("Sample_", 1:5)

print(sample_ids)
```

Output:

```text
[1] "Sample_1" "Sample_2" "Sample_3" "Sample_4" "Sample_5"
```

Create experimental groups:

```r
condition <- rep(c("Control", "Treated"), each = 3)

print(condition)
```

Output:

```text
[1] "Control" "Control" "Control" "Treated" "Treated" "Treated"
```

These functions are useful when creating example datasets and organising sample information.

---

## 9. Indexing and Accessing Vector Elements

Indexing means selecting particular elements from a data structure.

R uses square brackets `[]` to access vector elements.

### 9.1 Access the First Element

```r
gene_expression <- c(10, 20, 30, 40, 50)

gene_expression[1]
```

Output:

```text
[1] 10
```

### 9.2 Access the Third Element

```r
gene_expression[3]
```

Output:

```text
[1] 30
```

### 9.3 Access Multiple Elements

```r
gene_expression[c(1, 3, 5)]
```

Output:

```text
[1] 10 30 50
```

### 9.4 Exclude an Element

Use a negative index to exclude an element.

```r
gene_expression[-1]
```

Output:

```text
[1] 20 30 40 50
```

This excludes the first element.

### 9.5 Select a Range of Elements

```r
gene_expression[2:4]
```

Output:

```text
[1] 20 30 40
```

### 9.6 Important: R Uses One-Based Indexing

In R:

- First element: index 1.
- Second element: index 2.
- Third element: index 3.

This differs from programming languages that use zero-based indexing.

For example, Python uses index 0 for the first element, whereas R uses index 1.

---

## 10. Naming Vector Elements

Vector elements can be assigned names.

Example:

```r
gene_expression <- c(10, 20, 30)

names(gene_expression) <- c("LAMA3", "POSTN", "HHEX")

print(gene_expression)
```

Output:

```text
LAMA3 POSTN  HHEX
   10    20    30
```

### 10.1 Access an Element by Name

```r
gene_expression["LAMA3"]
```

Output:

```text
LAMA3
   10
```

### 10.2 Display Vector Names

```r
names(gene_expression)
```

Output:

```text
[1] "LAMA3" "POSTN" "HHEX"
```

### 10.3 Biological Application

Named vectors can help associate measurements with biological identifiers.

For example:

```r
gene_counts <- c(150, 230, 90, 310)

names(gene_counts) <- c("LAMA3", "POSTN", "HHEX", "LHX1")

print(gene_counts)
```

This creates a named vector of example gene counts.

---

## 11. Performing Calculations on Vectors

R supports vectorised operations.

This means mathematical operations can be applied to every element of a vector without writing an individual command for each value.

### 11.1 Addition

```r
control <- c(10, 20, 30, 40)

treated <- c(15, 25, 35, 45)

control + treated
```

Output:

```text
[1] 25 45 65 85
```

### 11.2 Subtraction

```r
treated - control
```

Output:

```text
[1] 5 5 5 5
```

### 11.3 Multiplication

```r
control * 2
```

Output:

```text
[1] 20 40 60 80
```

### 11.4 Division

```r
treated / control
```

Output:

```text
[1] 1.5 1.25 1.166667 1.125
```

### 11.5 Calculate the Mean

```r
mean(control)
```

### 11.6 Calculate the Sum

```r
sum(control)
```

### 11.7 Calculate the Standard Deviation

```r
sd(control)
```

### 11.8 Calculate the Median

```r
median(control)
```

**Important:** R performs vectorised operations element by element. If vectors have different lengths, R may recycle the shorter vector. This can produce warnings or unintended results, so check vector lengths before calculations.

---

## 12. Logical Indexing

Logical indexing selects elements based on TRUE or FALSE conditions.

This is especially useful when filtering biological measurements.

### 12.1 Create an Expression Vector

```r
gene_expression <- c(10, 25, 50, 75, 100)
```

### 12.2 Identify Values Greater Than 50

```r
gene_expression > 50
```

Output:

```text
[1] FALSE FALSE FALSE TRUE TRUE
```

The result is a logical vector.

### 12.3 Extract Values Greater Than 50

```r
gene_expression[gene_expression > 50]
```

Output:

```text
[1] 75 100
```

### 12.4 Extract Values Less Than or Equal to 50

```r
gene_expression[gene_expression <= 50]
```

Output:

```text
[1] 10 25 50
```

### 12.5 Apply Multiple Conditions

```r
gene_expression[gene_expression > 20 & gene_expression < 100]
```

Output:

```text
[1] 25 50 75
```

### 12.6 Biological Application

Suppose we want to identify genes with expression measurements above a chosen threshold.

```r
gene_names <- c("LAMA3", "POSTN", "HHEX", "LHX1")

expression_values <- c(10, 80, 35, 120)

high_expression_genes <- gene_names[expression_values > 50]

print(high_expression_genes)
```

Output:

```text
[1] "POSTN" "LHX1"
```

This selects gene names corresponding to measurements greater than 50.

**Important:** This is an example of numerical filtering, not a statistical definition of differential expression.

---

## 13. Missing Values in R

Missing values are represented by `NA`.

Biological datasets may contain missing measurements because of:

- Failed measurements.
- Incomplete sample records.
- Missing metadata.
- Filtering or preprocessing.
- Technical limitations.

### 13.1 Create a Vector Containing Missing Values

```r
expression_values <- c(10, 20, NA, 40, 50)

print(expression_values)
```

### 13.2 Identify Missing Values

Use `is.na()`:

```r
is.na(expression_values)
```

Output:

```text
[1] FALSE FALSE TRUE FALSE FALSE
```

### 13.3 Count Missing Values

```r
sum(is.na(expression_values))
```

Output:

```text
[1] 1
```

### 13.4 Calculate the Mean When Missing Values Are Present

```r
mean(expression_values)
```

Output:

```text
[1] NA
```

By default, the mean returns `NA` if missing values are present.

Use:

```r
mean(expression_values, na.rm = TRUE)
```

Output:

```text
[1] 30
```

The argument `na.rm = TRUE` removes missing values from the calculation.

### 13.5 Remove Missing Values

```r
complete_values <- na.omit(expression_values)

print(complete_values)
```

Output:

```text
[1] 10 20 40 50
```

**Important:** Removing missing values is not always the correct analytical decision. First investigate why values are missing and whether their absence is related to the experiment or measurement process.

---

## 14. Type Conversion in R

Type conversion changes an object's data type.

R provides functions such as:

| Function | Purpose |
|---|---|
| `as.numeric()` | Converts to numeric when possible |
| `as.integer()` | Converts to integer |
| `as.character()` | Converts to character |
| `as.logical()` | Converts to logical |
| `as.factor()` | Converts to factor |

### 14.1 Convert Character to Numeric

```r
expression_text <- c("10", "20", "30")

expression_numeric <- as.numeric(expression_text)

print(expression_numeric)
```

### 14.2 Convert Numeric to Character

```r
sample_count <- 25

sample_text <- as.character(sample_count)

print(sample_text)
```

### 14.3 Convert Numeric to Integer

```r
measurement <- 25.8

measurement_integer <- as.integer(measurement)

print(measurement_integer)
```

Output:

```text
[1] 25
```

`as.integer()` removes the fractional part; it does not round to the nearest integer.

### 14.4 Check the Resulting Data Type

```r
class(expression_numeric)

class(sample_text)

class(measurement_integer)
```

### 14.5 Important: Failed Conversion

```r
values <- c("10", "20", "unknown")

as.numeric(values)
```

R will convert the valid numerical strings and produce `NA` for `"unknown"`, usually with a warning.

Always inspect the result after converting data.

---

## 15. Practical Exercise: Filtering Gene-Expression Measurements

In this exercise, we will create a small example dataset and perform basic calculations and filtering.

### 15.1 Create the Dataset

```r
# Gene identifiers

gene_names <- c("LAMA3", "POSTN", "HHEX", "LHX1", "FZD5")

# Example expression measurements

expression_values <- c(25, 80, 15, 120, 45)
```

### 15.2 Display the Data

```r
gene_names

expression_values
```

### 15.3 Calculate Summary Statistics

```r
mean(expression_values)

median(expression_values)

min(expression_values)

max(expression_values)

sd(expression_values)
```

### 15.4 Identify Genes with Expression Above 40

```r
high_expression <- expression_values > 40

print(high_expression)
```

### 15.5 Extract the Corresponding Gene Names

```r
selected_genes <- gene_names[high_expression]

print(selected_genes)
```

Expected output:

```text
[1] "POSTN" "LHX1" "FZD5"
```

### 15.6 Create a Named Expression Vector

```r
names(expression_values) <- gene_names

print(expression_values)
```

### 15.7 Select the Expression Value for POSTN

```r
expression_values["POSTN"]
```

Expected output:

```text
POSTN
   80
```

### 15.8 Identify Missing Values

```r
expression_values_with_NA <- c(25, 80, NA, 120, 45)

sum(is.na(expression_values_with_NA))
```

Expected output:

```text
[1] 1
```

### 15.9 Calculate the Mean Without Missing Values

```r
mean(expression_values_with_NA, na.rm = TRUE)
```

Expected output:

```text
[1] 67.5
```

These values are artificial examples for learning R syntax. They are not experimental gene-expression results.

---

## 16. Common Errors and Troubleshooting

### 16.1 Object Not Found

Example:

```text
Error: object 'gene_expression' not found
```

Check whether the object has been created and whether its name is correct.

```r
ls()
```

### 16.2 Incorrect Object Name

R is case-sensitive.

```r
Gene_name <- "LAMA3"

gene_name
```

The second command will fail because `gene_name` and `Gene_name` are different objects.

### 16.3 Mixing Data Types

Example:

```r
values <- c(10, 20, "LAMA3")
```

R converts the vector to character because a basic vector stores elements of a common type.

Check:

```r
class(values)
```

### 16.4 Missing Values Affect Calculations

Example:

```r
values <- c(10, 20, NA, 40)

mean(values)
```

Use `na.rm = TRUE` only when it is appropriate to exclude missing values.

```r
mean(values, na.rm = TRUE)
```

### 16.5 Incorrect Indexing

Example:

```r
gene_expression <- c(10, 20, 30)

gene_expression[4]
```

The fourth element does not exist, so R returns `NA`.

Check:

```r
length(gene_expression)
```

### 16.6 Unexpected Vector Recycling

Example:

```r
c(10, 20, 30, 40) + c(1, 2)
```

R recycles the shorter vector to perform the operation.

Although this is valid R behaviour, it may not be appropriate for the intended analysis.

Check vector lengths:

```r
length(c(10, 20, 30, 40))

length(c(1, 2))
```

### 16.7 Unexpected Numeric Conversion

Example:

```r
as.numeric(c("10", "20", "unknown"))
```

R cannot convert `"unknown"` into a number and returns `NA` for that element.

Inspect the original values before conversion.

---

## 17. Best Practices

1. Use descriptive variable names.
2. Use `<-` consistently for assignment.
3. Remember that R is case-sensitive.
4. Check object classes before performing calculations.
5. Use vectors for collections of values of the same basic type.
6. Use meaningful names for vector elements when useful.
7. Check vector lengths before performing element-wise calculations.
8. Use logical indexing to filter data.
9. Identify missing values before calculating summary statistics.
10. Do not remove missing values without understanding their cause.
11. Check the results of type conversions.
12. Avoid interpreting simple expression ratios as statistically significant differential expression.
13. Use comments to explain important operations.
14. Save practical exercises in reusable `.R` scripts.

---

## 18. Key Takeaways

- Variables store information in R objects.
- The `<-` operator assigns values.
- Arithmetic operators perform mathematical calculations.
- Relational operators compare values and return logical results.
- Logical operators combine conditions.
- Vectors store multiple elements of a common basic type.
- `c()` creates vectors.
- `seq()` generates sequences.
- `rep()` repeats values.
- Square brackets `[]` select vector elements.
- R uses one-based indexing.
- Vectorised operations apply calculations to multiple values.
- Logical indexing filters elements based on conditions.
- `NA` represents missing data.
- `is.na()` identifies missing values.
- `na.rm = TRUE` excludes missing values from supported calculations.
- Type-conversion functions change the representation of data.

---

## 19. References and Further Reading

1. R Introduction Manual: https://cran.r-project.org/doc/manuals/r-release/R-intro.html
2. R Language Definition: https://cran.r-project.org/doc/manuals/r-release/R-lang.html
3. R Documentation: https://www.rdocumentation.org/
4. R Project: https://www.r-project.org/
5. Posit RStudio Documentation: https://docs.posit.co/
