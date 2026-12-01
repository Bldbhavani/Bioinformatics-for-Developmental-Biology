
# 01. Introduction to R and RStudio

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Explain what R is and why it is used in bioinformatics.
- Understand the difference between R and RStudio.
- Explain how R executes commands.
- Understand the main components of the RStudio interface.
- Create and execute R scripts.
- Understand the difference between the Console and Source Editor.
- Navigate directories and manage files using R.
- Understand R packages and their role in bioinformatics.
- Create an organised R project for reproducible analysis.

---

## 2. What Is R?

R is a programming language and software environment designed primarily for statistical computing, data analysis and graphical visualisation.

It is widely used in:

- Bioinformatics.
- Computational biology.
- Genomics.
- Transcriptomics.
- Single-cell genomics.
- Statistical analysis.
- Data visualisation.
- Machine learning.
- Biological research.

R allows researchers to process, analyse, interpret and visualise biological datasets.

### 2.1 Why Is R Important in Bioinformatics?

Modern biological research generates large amounts of data.

For example:

- RNA sequencing generates gene-expression measurements.
- Single-cell RNA sequencing generates gene-expression profiles for individual cells.
- DNA methylation studies generate methylation measurements across genomic regions.
- Microarray experiments generate expression measurements for thousands of genes.
- Proteomics experiments generate protein-abundance measurements.

R provides tools to analyse these datasets statistically and generate meaningful visualisations.

### 2.2 Examples of Bioinformatics Applications in R

| Application | Common R packages |
|---|---|
| Bulk RNA-seq analysis | DESeq2, edgeR, limma |
| Single-cell RNA-seq | Seurat, SingleCellExperiment |
| Data visualisation | ggplot2 |
| Data manipulation | dplyr, tidyr |
| Gene annotation | AnnotationDbi, biomaRt |
| Functional enrichment | clusterProfiler |
| DNA methylation | minfi |
| Weighted gene co-expression network analysis | WGCNA |
| Alternative splicing | DEXSeq, IsoformSwitchAnalyzeR |

These packages provide specialised functions for analysing different types of biological data.

**Important:** R itself is the programming environment. Packages extend its capabilities by providing additional functions and workflows.

---

## 3. What Is RStudio?

RStudio is an Integrated Development Environment (IDE) that provides an interface for writing, executing, organising and debugging R code.

RStudio makes working with R easier by bringing several useful tools together in one application.

### 3.1 Difference Between R and RStudio

| Feature | R | RStudio |
|---|---|---|
| Type | Programming language and software environment | Integrated Development Environment |
| Main purpose | Executes R commands | Provides an interface for working with R |
| Code execution | Yes | Executes code through R |
| Script editing | Basic editors can be used | Built-in Source Editor |
| Data visualisation | Supported | Displays plots and graphics |
| Package management | Supported | Provides package-management interface |
| Requirement | Can run independently | Requires an R installation |

**Remember:**

- R is the engine that executes the code.
- RStudio is the working environment that makes writing and managing R code easier.

RStudio does not replace R. It uses an installed R environment to execute commands.

### 3.2 RStudio Desktop

RStudio Desktop provides a graphical interface for working with R.

Official website:

https://posit.co/download/rstudio-desktop/

---

## 4. Understanding the RStudio Interface

When RStudio opens, its interface is generally divided into four main panes.

```text
+----------------------------------+----------------------------------+
|                                  |                                  |
|         Source Editor            |             Environment           |
|                                  |                                  |
|         Write R scripts          |         View stored objects      |
|                                  |                                  |
+----------------------------------+----------------------------------+
|                                  |                                  |
|             Console              |       Files / Plots / Packages   |
|                                  |       Help / Viewer               |
|                                  |                                  |
|         Execute R commands       |       Manage files and plots      |
|                                  |                                  |
+----------------------------------+----------------------------------+
```

The exact arrangement can vary depending on the RStudio version and user settings.

### 4.1 Source Editor

The Source Editor is where R scripts are written and edited.

A script is a file containing R commands.

Example:

```r
# My first R script

x <- 10
y <- 20

total <- x + y

print(total)
```

The script can be saved and reused.

Common shortcut:

- `Ctrl + Enter`: Run the current line or selected code.

### 4.2 Console

The Console is where R commands are executed.

For example:

```r
10 + 20
```

Output:

```text
[1] 30
```

The Console can be used to:

- Execute individual R commands.
- Test functions.
- View output.
- Inspect errors and warnings.
- Interact with R directly.

### 4.3 Environment

The Environment pane displays objects created during the current R session.

For example:

```r
gene_name <- "LAMA3"
gene_count <- 150
```

These objects will appear in the Environment pane.

The Environment helps researchers inspect variables, datasets, functions and other objects stored in memory.

### 4.4 Files Pane

The Files pane displays files and directories in the current working directory.

It can be used to:

- Browse directories.
- Open files.
- Create folders.
- Rename files.
- Delete files.
- Navigate project directories.

### 4.5 Plots Pane

The Plots pane displays graphical outputs generated using R.

For example:

```r
plot(1:10)
```

This creates a simple plot of values from 1 to 10.

### 4.6 Packages Pane

The Packages pane displays installed R packages.

Packages can be loaded, installed and updated through R commands or the graphical interface.

### 4.7 Help Pane

The Help pane displays documentation for R functions and packages.

For example:

```r
?mean
```

This opens the documentation for the `mean()` function.

---

## 5. Understanding R Commands

R executes instructions written using its programming syntax.

A command can perform calculations, create objects, manipulate data or generate visualisations.

### 5.1 Your First R Command

Open RStudio and enter:

```r
print("Hello, Bioinformatics!")
```

Output:

```text
[1] "Hello, Bioinformatics!"
```

The `print()` function displays an object in the Console.

### 5.2 Performing Calculations

R can perform mathematical operations.

```r
10 + 5
10 - 5
10 * 5
10 / 5
```

Expected output:

```text
[1] 15
[1] 5
[1] 50
[1] 2
```

### 5.3 Understanding Common Mathematical Operators

| Operator | Meaning | Example |
|---|---|---|
| `+` | Addition | `10 + 5` |
| `-` | Subtraction | `10 - 5` |
| `*` | Multiplication | `10 * 5` |
| `/` | Division | `10 / 5` |
| `^` | Exponentiation | `2^3` |
| `%%` | Remainder | `10 %% 3` |
| `%/%` | Integer division | `10 %/% 3` |

Examples:

```r
2^3
10 %% 3
10 %/% 3
```

Output:

```text
[1] 8
[1] 1
[1] 3
```

---

## 6. Understanding Objects and Assignment

In R, an object is a named structure that stores data.

Objects can contain:

- Numbers.
- Text.
- Logical values.
- Vectors.
- Matrices.
- Data frames.
- Lists.
- Functions.

### 6.1 Assigning Values to Objects

The assignment operator in R is:

```r
<-
```

Example:

```r
gene_name <- "LAMA3"
gene_count <- 150
```

Here:

- `gene_name` stores the text `"LAMA3"`.
- `gene_count` stores the number `150`.

### 6.2 Displaying Objects

```r
gene_name
gene_count
```

Alternatively:

```r
print(gene_name)
print(gene_count)
```

### 6.3 Updating an Object

An object can be reassigned.

```r
gene_count <- 150

gene_count <- 200

print(gene_count)
```

Output:

```text
[1] 200
```

The latest assignment replaces the previous value.

### 6.4 Naming Objects

Use meaningful object names.

Good examples:

```r
gene_expression
sample_metadata
control_samples
treated_samples
total_reads
```

Avoid unclear names:

```r
x
a1
data2
temp
```

Short names are acceptable for temporary calculations, but meaningful names make analysis scripts easier to understand.

---

## 7. Comments in R

Comments are notes written inside an R script.

They explain what the code does but are not executed by R.

A comment begins with:

```r
#
```

Example:

```r
# Store the gene name

gene_name <- "LAMA3"

# Store the expression value

gene_expression <- 150

# Display the expression value

print(gene_expression)
```

Comments are useful for:

- Explaining analytical steps.
- Documenting biological questions.
- Describing input files.
- Recording important parameters.
- Making scripts easier to maintain.

**Best practice:** Write comments that explain the purpose of a step rather than simply repeating the code.

---

## 8. Understanding Functions in R

A function is a reusable set of instructions that performs a particular task.

R has many built-in functions.

Examples:

| Function | Purpose |
|---|---|
| `print()` | Displays an object |
| `mean()` | Calculates the arithmetic mean |
| `sum()` | Calculates the sum |
| `length()` | Returns the number of elements |
| `max()` | Returns the maximum value |
| `min()` | Returns the minimum value |
| `class()` | Identifies an object's class |
| `typeof()` | Identifies the underlying storage type |
| `str()` | Displays an object's structure |
| `summary()` | Provides a summary of an object |

Example:

```r
expression_values <- c(10, 20, 30, 40, 50)

mean(expression_values)
sum(expression_values)
length(expression_values)
max(expression_values)
min(expression_values)
```

The `c()` function combines values into a vector.

---

## 9. Understanding the Working Directory

The working directory is the location where R looks for files and saves files when relative paths are used.

Understanding the working directory is important when working with biological datasets.

### 9.1 Check the Current Working Directory

```r
getwd()
```

This displays the current working directory.

### 9.2 Set the Working Directory

Use:

```r
setwd("/home/bhavani/Embryo_RNAseq")
```

This changes the working directory to the specified location.

The path must exist.

### 9.3 Check the Working Directory Again

```r
getwd()
```

### 9.4 List Files in the Working Directory

```r
list.files()
```

To include files in subdirectories:

```r
list.files(recursive = TRUE)
```

### 9.5 Create a Directory Using R

```r
dir.create("results")
```

To create nested directories:

```r
dir.create("results/Figures", recursive = TRUE)
```

### 9.6 Important: RStudio Projects

For larger analyses, RStudio Projects are generally preferable to repeatedly changing the working directory using `setwd()`.

An RStudio Project helps organise:

- Scripts.
- Input data.
- Output files.
- Project-specific settings.

It also makes it easier to reopen an analysis in the correct project context.

We will cover project organisation and reproducible file paths in more detail in a later chapter.

---

## 10. Understanding R Packages

An R package is a collection of functions, datasets, documentation and other resources that extends the capabilities of R.

Packages are essential in bioinformatics because specialised analyses often require dedicated tools.

### 10.1 Examples of Bioinformatics Packages

| Package | Application |
|---|---|
| DESeq2 | Bulk RNA-seq differential expression |
| edgeR | RNA-seq differential expression |
| limma | Differential expression and microarray analysis |
| Seurat | Single-cell genomics |
| SingleCellExperiment | Single-cell data representation |
| ggplot2 | Data visualisation |
| dplyr | Data manipulation |
| tidyr | Data organisation |
| clusterProfiler | Functional enrichment analysis |
| WGCNA | Gene co-expression network analysis |

### 10.2 Installing a Package

A package generally needs to be installed before it can be used.

For example:

```r
install.packages("ggplot2")
```

This installs `ggplot2` from CRAN, the Comprehensive R Archive Network.

### 10.3 Loading an Installed Package

Use:

```r
library(ggplot2)
```

Installation and loading are different operations.

- `install.packages()` downloads and installs a package.
- `library()` loads an installed package into the current R session.

A package generally needs to be loaded again when starting a new R session unless its functions are accessed using a namespace.

### 10.4 Check Installed Packages

```r
installed.packages()
```

To check whether a particular package is installed:

```r
"ggplot2" %in% rownames(installed.packages())
```

### 10.5 Understand CRAN and Bioconductor

R packages are available through different repositories.

**CRAN**

CRAN hosts a large collection of general-purpose R packages.

Website:

https://cran.r-project.org/

**Bioconductor**

Bioconductor provides packages specifically developed for biological data analysis.

Examples include:

- DESeq2.
- edgeR.
- limma.
- GenomicRanges.
- SingleCellExperiment.
- AnnotationDbi.

Website:

https://bioconductor.org/

Not all bioinformatics packages are available through the same repository. Always follow the installation instructions provided by the package developers.

---

## 11. Saving and Executing R Scripts

An R script is a text file containing R code.

R scripts usually use the `.R` extension.

### 11.1 Create a New R Script

In RStudio:

1. Select `File`.
2. Select `New File`.
3. Select `R Script`.

A new Source Editor tab will open.

### 11.2 Enter R Code

```r
# Introduction to R

gene_name <- "LAMA3"

control_samples <- 25

treated_samples <- 30

total_samples <- control_samples + treated_samples

print(gene_name)
print(total_samples)
```

### 11.3 Save the Script

Select:

`File → Save As`

Save the file as:

```text
01_introduction_to_R.R
```

Use a descriptive filename that identifies the purpose of the script.

### 11.4 Execute the Script

There are two common approaches.

**Method 1: Run selected lines**

Select the required code and press:

`Ctrl + Enter`

**Method 2: Run the complete script**

Use the Source button in RStudio.

Alternatively, execute:

```r
source("01_introduction_to_R.R")
```

The script will run from top to bottom.

---

## 12. Understanding R Data Types

R supports several basic data types.

| Data type | Description | Example |
|---|---|---|
| Numeric | Numbers that may contain decimal values | `10.5` |
| Integer | Whole numbers stored as integers | `10L` |
| Character | Text values | `"LAMA3"` |
| Logical | TRUE or FALSE values | `TRUE` |
| Complex | Complex numbers | `2 + 3i` |

Examples:

```r
gene_expression <- 10.5

sample_count <- 10L

gene_name <- "LAMA3"

is_expressed <- TRUE

complex_value <- 2 + 3i
```

### 12.1 Identify an Object's Class

```r
class(gene_expression)
class(sample_count)
class(gene_name)
class(is_expressed)
class(complex_value)
```

### 12.2 Identify an Object's Storage Type

```r
typeof(gene_expression)
typeof(sample_count)
typeof(gene_name)
typeof(is_expressed)
typeof(complex_value)
```

**Important:** `class()` and `typeof()` are related but not identical.

- `class()` describes how R treats an object.
- `typeof()` describes its underlying storage type.

Understanding data types is important because biological datasets may contain numerical measurements, gene identifiers, sample labels and logical annotations.

---

## 13. Understanding R's Help System

R provides built-in documentation for functions and packages.

### 13.1 Open Function Documentation

```r
?mean
```

This opens the help page for the `mean()` function.

### 13.2 Alternative Syntax

```r
help(mean)
```

### 13.3 Search for a Function

```r
??mean
```

This searches available documentation for the term.

### 13.4 Explore an Installed Package

```r
help(package = "ggplot2")
```

This opens package documentation when the package is installed.

**Best practice:** Consult official documentation when using unfamiliar functions, especially when analysing biological data.

---

## 14. Practical Exercise: Your First R Analysis

This exercise combines the concepts introduced in this chapter.

We will create a small example dataset containing gene-expression measurements.

### 14.1 Create a New R Script

Create:

```text
01_introduction_to_R.R
```

### 14.2 Enter the Following Code

```r
# ==========================================
# Introduction to R - Practical Exercise
# ==========================================

# 1. Store gene information

gene_name <- "LAMA3"

# 2. Store sample information

control_samples <- 25

treated_samples <- 30

# 3. Calculate the total number of samples

total_samples <- control_samples + treated_samples

# 4. Create example gene-expression values

expression_values <- c(10, 15, 20, 25, 30)

# 5. Calculate the mean expression

mean_expression <- mean(expression_values)

# 6. Calculate the total expression

total_expression <- sum(expression_values)

# 7. Calculate the number of observations

number_of_observations <- length(expression_values)

# 8. Display the results

print(gene_name)

print(total_samples)

print(mean_expression)

print(total_expression)

print(number_of_observations)
```

### 14.3 Understand the Code

| Object | Purpose |
|---|---|
| `gene_name` | Stores the gene identifier |
| `control_samples` | Stores the number of control samples |
| `treated_samples` | Stores the number of treated samples |
| `total_samples` | Stores the combined sample count |
| `expression_values` | Stores example numerical values |
| `mean_expression` | Stores the calculated mean |
| `total_expression` | Stores the sum |
| `number_of_observations` | Stores the number of values |

### 14.4 Expected Output

```text
[1] "LAMA3"
[1] 55
[1] 20
[1] 100
[1] 5
```

These are illustrative values generated from the example code, not experimental measurements.

### 14.5 Inspect the Objects

Run:

```r
ls()
```

This lists objects in the current R environment.

Inspect the structure of the expression vector:

```r
str(expression_values)
```

Obtain a summary:

```r
summary(expression_values)
```

---

## 15. Common Errors and Troubleshooting

### 15.1 Object Not Found

Example:

```text
Error: object 'gene_name' not found
```

Possible reasons:

- The object was not created.
- The assignment command was not executed.
- The object name was typed incorrectly.
- The object was removed from the environment.

Check:

```r
ls()
```

### 15.2 Incorrect Assignment

Incorrect:

```r
gene_name = "LAMA3"
```

This is valid R syntax, but the recommended assignment style for this handbook is:

```r
gene_name <- "LAMA3"
```

Use `<-` consistently for assignment.

### 15.3 Missing Quotation Marks

Incorrect:

```r
gene_name <- LAMA3
```

R interprets `LAMA3` as an object name.

Correct:

```r
gene_name <- "LAMA3"
```

Text values must be enclosed in quotation marks.

### 15.4 Incorrect File Path

Example:

```text
Error: cannot open file
```

Check the current working directory:

```r
getwd()
```

Check available files:

```r
list.files()
```

Use the correct file path.

### 15.5 Package Not Installed

Example:

```text
Error in library(ggplot2): there is no package called 'ggplot2'
```

Install the package:

```r
install.packages("ggplot2")
```

Then load it:

```r
library(ggplot2)
```

### 15.6 RStudio Cannot Find R

Possible reasons:

- R is not installed.
- RStudio is configured to use an unavailable R installation.
- The R installation path is incorrect.

Check whether R works in the terminal:

```bash
R --version
```

If R is available, check the R installation configuration in RStudio.

---

## 16. Best Practices for Working with R

1. Use meaningful object names.
2. Use `<-` consistently for assignment.
3. Add comments to explain important analytical steps.
4. Save code in `.R` scripts instead of relying only on the Console.
5. Organise scripts into project directories.
6. Use RStudio Projects for larger analyses.
7. Keep input data separate from generated results.
8. Install packages only when required.
9. Record package versions for reproducibility.
10. Read function and package documentation.
11. Check object classes and structures before analysis.
12. Avoid using unexplained or overly complicated code.
13. Save scripts regularly.
14. Keep biological metadata organised alongside analytical data.

---

## 17. Key Takeaways

- R is a programming language and environment for statistical computing and data analysis.
- R is widely used in bioinformatics and computational biology.
- RStudio is an IDE that provides an interface for working with R.
- The RStudio interface includes the Source Editor, Console, Environment and other useful panes.
- R commands perform calculations and analytical operations.
- Objects store data in the R environment.
- The `<-` operator assigns values to objects.
- Functions perform specific tasks.
- Comments begin with `#`.
- The working directory determines where R looks for and saves files when relative paths are used.
- R packages extend the functionality of R.
- CRAN and Bioconductor are important package repositories.
- R scripts allow code to be saved, reused and shared.
- Understanding data types is essential for biological data analysis.

---

## 18. References and Further Reading

1. R Project for Statistical Computing: https://www.r-project.org/
2. R Introduction Manual: https://cran.r-project.org/doc/manuals/r-release/R-intro.html
3. R Documentation: https://www.rdocumentation.org/
4. Posit RStudio Desktop: https://posit.co/download/rstudio-desktop/
5. Posit Documentation: https://docs.posit.co/
6. CRAN: https://cran.r-project.org/
7. Bioconductor: https://bioconductor.org/
