
# 10. Reproducible Research and R Project Organisation

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the importance of reproducibility in bioinformatics.
- Organise an R project using a clear folder structure.
- Create and work with RStudio Projects.
- Use project-relative file paths.
- Follow consistent file-naming conventions.
- Organise R scripts into a logical analysis workflow.
- Record data sources, software versions and analysis parameters.
- Use `set.seed()` to make random operations reproducible.
- Manage R package environments using `renv`.
- Use Git and GitHub to track changes in analysis scripts.
- Generate reproducible reports using R Markdown.
- Save analysis outputs in appropriate formats.

---

## 2. What is reproducible research?

Reproducible research means organising and documenting an analysis so that the same data, methods, software environment and analysis settings can be used to reproduce the results.

In bioinformatics, an analysis may involve:

1. Downloading sequencing data.
2. Performing quality control.
3. Filtering or preprocessing the data.
4. Normalising gene expression values.
5. Performing statistical analysis.
6. Generating plots.
7. Identifying differentially expressed genes.

If these steps are not properly documented, it may become difficult to understand how the final results were generated.

### 2.1 Why is reproducibility important?

Reproducibility helps researchers:

- Verify previously generated results.
- Identify errors in an analysis.
- Repeat an experiment's computational workflow.
- Share analysis methods with collaborators.
- Compare results between studies.
- Maintain consistency when updating an analysis.
- Build confidence in scientific conclusions.

### 2.2 Important concepts

**Reproducibility**

The ability to obtain consistent results when the same data and computational methods are used under sufficiently equivalent conditions.

**Repeatability**

The ability to obtain consistent results when the same person repeats an analysis using the same equipment, methods and conditions.

**Data provenance**

Information describing where data originated, how they were collected and how they were processed.

**Traceability**

The ability to follow the steps that transformed the original data into the final results.

---

## 3. Organising an R project

A well-organised project separates raw data, processed data, scripts and results.

This makes it easier to locate files and understand the analysis workflow.

### 3.1 Example project structure

A typical bioinformatics project can be organised as follows:

```text
Gene_Expression_Analysis/
│
├── Gene_Expression_Analysis.Rproj
│
├── README.md
│
├── data/
│   ├── raw/
│   ├── processed/
│   └── metadata/
│
├── scripts/
│   ├── 00_setup.R
│   ├── 01_import_data.R
│   ├── 02_quality_control.R
│   ├── 03_data_processing.R
│   ├── 04_statistical_analysis.R
│   └── 05_visualisation.R
│
├── results/
│   ├── tables/
│   ├── figures/
│   └── reports/
│
├── references/
│
├── renv.lock
│
└── .gitignore
```

### 3.2 Purpose of each folder

| Folder or file | Purpose |
|---|---|
| `data/raw/` | Original data downloaded or received |
| `data/processed/` | Cleaned or transformed data |
| `data/metadata/` | Sample information and experimental details |
| `scripts/` | R scripts used for analysis |
| `results/tables/` | Statistical results and summary tables |
| `results/figures/` | Generated plots and visualisations |
| `results/reports/` | Analysis reports |
| `references/` | Relevant publications and supporting documents |
| `README.md` | Project description and instructions |
| `.gitignore` | Files Git should not track |
| `renv.lock` | Records package versions used in the project |
| `.Rproj` | RStudio project configuration file |

**Important:** Do not modify the original files in `data/raw/`. Save cleaned and processed versions separately.

This allows you to return to the original data whenever necessary.

---

## 4. Working with RStudio Projects

An RStudio Project provides a dedicated working environment for an analysis.

When an RStudio Project is opened, RStudio automatically uses the project directory as the working directory.

### 4.1 Creating an RStudio Project

1. Open RStudio.
2. Select `File`.
3. Select `New Project`.
4. Choose `New Directory`.
5. Select `New Project`.
6. Enter the project name.
7. Select the location where the project should be saved.
8. Click `Create Project`.

RStudio creates a project file with the `.Rproj` extension.

### 4.2 Checking the working directory

Use:

```r
getwd()
```

This displays the current working directory.

### 4.3 Listing files in the working directory

```r
list.files()
```

This displays the files and folders in the current working directory.

### 4.4 Changing the working directory

The `setwd()` function changes the working directory.

```r
setwd("/home/bhavani/Gene_Expression_Analysis")
```

However, avoid using hard-coded working-directory paths throughout your analysis scripts.

A project should ideally work when opened on another computer without manually changing paths in every script.

**Best practice:** Open the `.Rproj` file and use paths relative to the project directory.

---

## 5. Using project-relative file paths

A relative path identifies a file based on the current project directory rather than its complete location on the computer.

For example:

```r
data/raw/gene_expression.csv
```

This is a relative path if the project root is `Gene_Expression_Analysis/`.

### 5.1 Absolute path versus relative path

**Absolute path:**

```r
/home/bhavani/Gene_Expression_Analysis/data/raw/gene_expression.csv
```

**Relative path:**

```r
data/raw/gene_expression.csv
```

Relative paths are generally more portable because they do not depend on a particular user's computer directory.

### 5.2 Using the `here` package

The `here` package helps construct paths relative to the project root.

Install it:

```r
install.packages("here")
```

Load it:

```r
library(here)
```

Check the project root:

```r
here()
```

Read a file:

```r
gene_data <- read.csv(
  here("data", "raw", "gene_expression.csv")
)
```

Save a processed file:

```r
write.csv(
  gene_data,
  here("data", "processed", "gene_expression_processed.csv"),
  row.names = FALSE
)
```

The `here()` function helps avoid repeatedly writing absolute file paths.

---

## 6. File-naming conventions

Consistent file names make projects easier to navigate.

### 6.1 Recommended practices

- Use descriptive file names.
- Use underscores instead of spaces.
- Avoid special characters.
- Include meaningful sample identifiers.
- Use dates in the ISO format `YYYY-MM-DD`.
- Include analysis stages when appropriate.
- Avoid vague names such as `final`, `new`, `test2` or `latest`.

### 6.2 Examples

**Avoid:**

```text
data final.csv
results_new.csv
analysis_final2.R
```

**Prefer:**

```text
gene_expression_raw.csv
gene_expression_normalised.csv
differential_expression_analysis.R
DEG_results_2026-12-01.csv
```

### 6.3 Why use ISO date format?

The format:

```text
YYYY-MM-DD
```

keeps files in chronological order when sorted alphabetically.

For example:

```text
2026-11-28
2026-11-29
2026-12-01
```

---

## 7. Organising R scripts

A good analysis should be divided into logical steps rather than written as one very long script.

For example:

```text
scripts/
│
├── 00_setup.R
├── 01_import_data.R
├── 02_quality_control.R
├── 03_data_processing.R
├── 04_statistical_analysis.R
└── 05_visualisation.R
```

### 7.1 What each script does

| Script | Purpose |
|---|---|
| `00_setup.R` | Load packages and define project settings |
| `01_import_data.R` | Import raw data and metadata |
| `02_quality_control.R` | Check data quality |
| `03_data_processing.R` | Filter, transform or normalise data |
| `04_statistical_analysis.R` | Perform statistical analysis |
| `05_visualisation.R` | Generate plots and figures |

### 7.2 Example script structure

A well-organised R script can contain the following sections:

```r
# ==========================================
# Project: Gene Expression Analysis
# Script: 01_import_data.R
# Purpose: Import gene expression data
# ==========================================


# 1. Load required packages

library(dplyr)


# 2. Define input and output files

input_file <- "data/raw/gene_expression.csv"


# 3. Import data

gene_data <- read.csv(input_file)


# 4. Inspect the imported data

head(gene_data)

str(gene_data)

dim(gene_data)


# 5. Save processed data

write.csv(
  gene_data,
  "data/processed/gene_expression_imported.csv",
  row.names = FALSE
)
```

This structure makes the script easier to understand and maintain.

---

## 8. Reproducible random numbers using set.seed()

Some statistical and computational procedures involve random numbers.

Examples include:

- Random sampling.
- Bootstrapping.
- Simulations.
- Random train-test splitting.
- Certain clustering and machine-learning procedures.

Because these procedures use random numbers, results may differ between runs.

The `set.seed()` function helps reproduce random operations.

### 8.1 Example without set.seed()

```r
sample(1:100, 10)
```

Running this command multiple times may produce different samples.

### 8.2 Example with set.seed()

```r
set.seed(123)

sample(1:100, 10)
```

Run the same code again:

```r
set.seed(123)

sample(1:100, 10)
```

The same sample will be generated under the same R random-number generation settings.

### 8.3 Why is this important?

Imagine selecting 80% of samples for training a machine-learning model.

Without a recorded random seed, a later run may select different samples.

Using `set.seed()` makes it possible to reproduce the same random selection.

**Important:** A random seed does not guarantee identical results across every software version, algorithm implementation or computational environment.

---

## 9. Data provenance and metadata

Data provenance describes the origin and processing history of a dataset.

In biological research, recording metadata is particularly important because samples may differ in several experimental characteristics.

### 9.1 Example of sample metadata

| Sample_ID | Condition | Tissue | Replicate |
|---|---|---|---|
| S01 | Control | Embryo | 1 |
| S02 | Control | Embryo | 2 |
| S03 | Treated | Embryo | 1 |
| S04 | Treated | Embryo | 2 |

Metadata may include:

- Sample identifiers.
- Experimental condition.
- Tissue or cell type.
- Biological replicate number.
- Treatment information.
- Collection date.
- Sequencing platform.
- Data accession number.
- Reference genome.
- Batch information.

### 9.2 Why is metadata important?

Consider an RNA-seq experiment comparing control and treated samples.

If the sample identities are not recorded correctly, the expression data may be assigned to the wrong experimental groups.

This can lead to incorrect statistical comparisons.

### 9.3 Keeping raw and processed data separate

Use separate folders:

```text
data/
│
├── raw/
│   └── gene_expression.csv
│
├── processed/
│   └── gene_expression_filtered.csv
│
└── metadata/
    └── sample_metadata.csv
```

Never overwrite original raw data during processing.

### 9.4 Recording file checksums

A checksum can help identify whether a file has changed.

R provides the `tools::md5sum()` function.

```r
tools::md5sum("data/raw/gene_expression.csv")
```

The function returns an MD5 checksum for the file.

If the file content changes, its checksum will generally change as well.

---

## 10. Managing analysis parameters

Important analysis settings should be recorded clearly.

For example, an RNA-seq workflow may use:

- Minimum gene expression threshold.
- Normalisation method.
- Statistical test.
- Significance threshold.
- Fold-change threshold.
- Reference genome.
- Annotation version.

Instead of scattering these values throughout several scripts, define them together.

### 10.1 Example configuration section

```r
# Analysis parameters

min_expression <- 10

p_value_threshold <- 0.05

log2fc_threshold <- 1

random_seed <- 123
```

Use the parameters in the analysis:

```r
set.seed(random_seed)
```

For example, when filtering a table containing a `p_value` column:

```r
significant_results <- results[
  results$p_value < p_value_threshold,
]
```

**Important:** These are illustrative settings. Appropriate thresholds depend on the experiment, statistical method and research question.

---

## 11. Saving analysis outputs

Different types of analysis outputs should be saved in appropriate formats.

### 11.1 Saving a CSV file

```r
write.csv(
  gene_data,
  "results/tables/gene_expression_results.csv",
  row.names = FALSE
)
```

### 11.2 Saving a tab-separated file

```r
write.table(
  gene_data,
  "results/tables/gene_expression_results.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
```

### 11.3 Saving an R object

Use `saveRDS()` to save a single R object.

```r
saveRDS(
  gene_data,
  "data/processed/gene_expression.rds"
)
```

Read it again:

```r
gene_data <- readRDS(
  "data/processed/gene_expression.rds"
)
```

RDS files preserve R object structures and data types.

### 11.4 Saving multiple R objects

Use `save()`:

```r
save(
  gene_data,
  sample_metadata,
  file = "data/processed/analysis_objects.RData"
)
```

Load the objects:

```r
load("data/processed/analysis_objects.RData")
```

### 11.5 Saving figures using ggplot2

```r
library(ggplot2)

plot <- ggplot(
  gene_data,
  aes(x = Condition, y = Expression)
) +
  geom_boxplot()

ggsave(
  filename = "results/figures/expression_boxplot.png",
  plot = plot,
  width = 7,
  height = 5,
  units = "in",
  dpi = 300
)
```

Specify figure dimensions and resolution so that figures can be regenerated consistently.

---

## 12. Managing R package environments using renv

An R analysis may depend on several packages.

For example:

- `dplyr`
- `ggplot2`
- `DESeq2`
- `Seurat`
- `SingleCellExperiment`

Package versions can change over time.

An updated package may introduce changes that affect an existing workflow.

The `renv` package helps manage project-specific R package environments.

### 12.1 Install renv

```r
install.packages("renv")
```

Load it:

```r
library(renv)
```

### 12.2 Initialise renv in a project

```r
renv::init()
```

This initialises package management for the current project.

### 12.3 Create or update the lockfile

```r
renv::snapshot()
```

This records the project's package environment in:

```text
renv.lock
```

The lockfile records package information, including versions.

### 12.4 Restore a project environment

When opening the project on another computer:

```r
renv::restore()
```

This attempts to restore the package environment recorded in the lockfile.

### 12.5 Why is renv useful?

Imagine completing an RNA-seq analysis using a particular version of DESeq2.

Several months later, you want to repeat the analysis.

The package versions may have changed.

The `renv.lock` file helps identify and restore the package versions used by the original project.

**Important:** A lockfile does not preserve the original raw data, operating system, external software or every system dependency. Record those separately when they matter.

---

## 13. Version control using Git and GitHub

Git is a version-control system that records changes to files over time.

GitHub is an online platform for hosting Git repositories and collaborating on projects.

In bioinformatics, version control is useful for tracking:

- R scripts.
- Analysis workflows.
- Documentation.
- Configuration files.
- Project instructions.
- Changes to code.

### 13.1 Important Git terminology

| Term | Meaning |
|---|---|
| Repository | A project tracked by Git |
| Commit | A recorded set of changes |
| Commit message | A short description of a change |
| Branch | An independent line of development |
| Push | Send local commits to a remote repository |
| Pull | Retrieve changes from a remote repository |
| Clone | Copy a remote repository to a local computer |

### 13.2 Example Git commands

Check repository status:

```bash
git status
```

Stage a file:

```bash
git add scripts/01_import_data.R
```

Commit changes:

```bash
git commit -m "Add data import script"
```

Push changes:

```bash
git push
```

These commands are run in the terminal from the Git repository directory.

### 13.3 Writing useful commit messages

Avoid vague messages:

```text
updated
changes
new version
```

Prefer descriptive messages:

```text
Add RNA-seq quality control workflow
Update differential expression analysis
Fix sample metadata import
Add gene expression visualisation
```

### 13.4 What should not be committed?

Avoid committing:

- Large raw sequencing files unless the repository is specifically designed to store them.
- Private or confidential research data.
- Passwords and API tokens.
- Personal credentials.
- Temporary files.
- Unnecessary intermediate files.
- Machine-specific configuration files.

For public datasets, record the database accession number and download instructions where possible.

Always check the data provider's access and sharing conditions before uploading data.

---

## 14. Using a .gitignore file

The `.gitignore` file tells Git which files or folders should not be tracked.

Example:

```text
# R temporary files

.Rhistory
.RData
.Rproj.user/

# Temporary files

*.tmp
*.log

# Local package library

renv/library/

# Large or private raw data
# Uncomment only if these data should not be tracked.

# data/raw/
```

### Important points

- Keep `renv.lock` in version control.
- Do not automatically ignore all data files.
- Decide which data are appropriate to share.
- Keep files required to understand or reproduce the project.
- Never rely on `.gitignore` to protect a secret that has already been committed.

---

## 15. Writing a README.md file

The README file introduces the project and explains how to use it.

A good README should answer:

1. What is the project about?
2. What data are used?
3. Which software and packages are required?
4. How are the files organised?
5. How can the analysis be run?
6. Where can the results be found?

### 15.1 Example README template

```markdown
# Gene Expression Analysis

## Project description

This project analyses gene expression data
to compare control and treated samples.

## Data source

Describe the original data source here.

Include database accession numbers or links
when applicable.

## Requirements

- R
- RStudio
- dplyr
- ggplot2

## Project structure

- data/: Input and processed data
- scripts/: R analysis scripts
- results/: Generated tables and figures
- references/: Supporting publications

## Analysis workflow

1. Import the expression data.
2. Perform quality control.
3. Process the data.
4. Perform statistical analysis.
5. Generate visualisations.

## Running the analysis

Open the RStudio Project file.

Run the scripts in numerical order.

## Reproducibility

Record the R version and package environment.

Use renv.lock to help restore package versions.

## References

List relevant publications and software documentation.
```

---

## 16. Reproducible reports using R Markdown

R Markdown allows you to combine written explanations, R code and analysis outputs in a single document.

This is useful for creating reports that can be regenerated when the data or analysis changes.

An R Markdown document uses the `.Rmd` extension.

### 16.1 Install R Markdown

```r
install.packages("rmarkdown")
```

Load the package:

```r
library(rmarkdown)
```

### 16.2 Basic R Markdown structure

An R Markdown document contains:

1. YAML header.
2. Written explanations.
3. R code chunks.
4. Generated output.

Example:

````markdown
---
title: "Gene Expression Analysis"
author: "Researcher"
output: html_document
---

# Introduction

This report examines gene expression
in control and treated samples.

# Load data

```{r}
gene_data <- read.csv(
  "data/raw/gene_expression.csv"
)

head(gene_data)
```

# Data summary

```{r}
summary(gene_data)
```
````

### 16.3 Rendering an R Markdown document

Use:

```r
rmarkdown::render("analysis_report.Rmd")
```

This generates an HTML report using the R Markdown document.

### 16.4 Why is R Markdown useful?

- Combines code and explanations.
- Records the analysis steps.
- Displays generated tables and figures.
- Allows reports to be regenerated.
- Makes analysis easier to share.

### 16.5 Understanding code chunk options

For example:

````markdown
```{r, echo=TRUE, warning=FALSE}
summary(gene_data)
```
````

| Option | Purpose |
|---|---|
| `echo=TRUE` | Display the R code |
| `echo=FALSE` | Hide the R code |
| `warning=FALSE` | Hide warnings in the rendered report |
| `message=FALSE` | Hide messages |
| `eval=FALSE` | Display code without running it |

Do not hide warnings simply to make a report look cleaner. Investigate warnings first.

**Note:** Quarto is another tool for creating reproducible scientific reports. It supports R and several other programming languages.

---

## 17. Recording software information

A reproducible project should record the software environment used for the analysis.

### 17.1 Check the R version

```r
R.version.string
```

### 17.2 Record package information

```r
sessionInfo()
```

This reports:

- R version.
- Operating system information.
- Loaded packages.
- Package versions.
- Locale information.

### 17.3 Save session information

```r
writeLines(
  capture.output(sessionInfo()),
  "results/session_info.txt"
)
```

This creates a text file containing the session information.

Keep this information with the analysis results.

---

## 18. Practical exercise: Create a reproducible R project

In this exercise, create a small gene expression analysis project using artificial data.

The aim is to practise project organisation, data import, analysis and output saving.

### Step 1. Create a project directory

```r
project_dir <- "Gene_Expression_Practice"

dir.create(
  project_dir,
  showWarnings = FALSE
)
```

### Step 2. Create project subdirectories

```r
folders <- c(
  "data/raw",
  "data/processed",
  "data/metadata",
  "scripts",
  "results/tables",
  "results/figures",
  "results/reports"
)

for (folder in folders) {

  dir.create(
    file.path(project_dir, folder),
    recursive = TRUE,
    showWarnings = FALSE
  )

}
```

### Step 3. Create artificial gene expression data

```r
set.seed(123)

gene_data <- data.frame(

  Gene = paste0("Gene_", 1:10),

  Control = rnorm(
    10,
    mean = 100,
    sd = 15
  ),

  Treated = rnorm(
    10,
    mean = 150,
    sd = 20
  )

)

head(gene_data)
```

### Step 4. Create sample metadata

```r
sample_metadata <- data.frame(

  Sample_ID = c(
    "C1", "C2", "T1", "T2"
  ),

  Condition = c(
    "Control",
    "Control",
    "Treated",
    "Treated"
  )

)

sample_metadata
```

### Step 5. Save the raw input files

```r
write.csv(
  gene_data,
  file.path(
    project_dir,
    "data/raw/gene_expression.csv"
  ),
  row.names = FALSE
)

write.csv(
  sample_metadata,
  file.path(
    project_dir,
    "data/metadata/sample_metadata.csv"
  ),
  row.names = FALSE
)
```

### Step 6. Import the data

```r
gene_data_imported <- read.csv(
  file.path(
    project_dir,
    "data/raw/gene_expression.csv"
  )
)

metadata_imported <- read.csv(
  file.path(
    project_dir,
    "data/metadata/sample_metadata.csv"
  )
)
```

### Step 7. Inspect the imported data

```r
head(gene_data_imported)

str(gene_data_imported)

head(metadata_imported)
```

### Step 8. Calculate the mean expression

```r
gene_data_imported$Mean_Expression <- rowMeans(
  gene_data_imported[, c("Control", "Treated")]
)

head(gene_data_imported)
```

### Step 9. Save the processed data

```r
write.csv(
  gene_data_imported,
  file.path(
    project_dir,
    "data/processed/gene_expression_processed.csv"
  ),
  row.names = FALSE
)
```

### Step 10. Generate a visualisation

```r
library(ggplot2)

plot <- ggplot(
  gene_data_imported,
  aes(
    x = Gene,
    y = Mean_Expression
  )
) +

  geom_col() +

  theme_minimal() +

  labs(
    title = "Mean Gene Expression",
    x = "Gene",
    y = "Mean Expression"
  )

plot
```

### Step 11. Save the figure

```r
ggsave(
  filename = file.path(
    project_dir,
    "results/figures/mean_gene_expression.png"
  ),
  plot = plot,
  width = 8,
  height = 5,
  dpi = 300
)
```

### Step 12. Save the R session information

```r
writeLines(
  capture.output(sessionInfo()),
  file.path(
    project_dir,
    "results/session_info.txt"
  )
)
```

### Step 13. Check the project structure

```r
list.files(
  project_dir,
  recursive = TRUE
)
```

You should now have a project containing:

- Original artificial gene expression data.
- Sample metadata.
- Processed gene expression data.
- A saved visualisation.
- R session information.

**Important:** This is a basic project-organisation exercise. The artificial expression values are not biological measurements and the exercise does not perform differential expression analysis.

---

## 19. Common mistakes and troubleshooting

| Problem | Possible reason | Solution |
|---|---|---|
| File not found | Incorrect file path | Check the project directory and relative path |
| Working directory is incorrect | Project was not opened | Open the `.Rproj` file |
| Package not found | Package is not installed | Install the required package |
| Different random results | Random seed not set | Use `set.seed()` |
| Processed data overwrites raw data | Same output and input path | Keep raw and processed folders separate |
| Git tracks temporary files | Missing `.gitignore` entries | Update `.gitignore` |
| Report does not render | Missing package or incorrect code chunk | Check the error message and package installation |
| Different results on another computer | Different package or software versions | Record versions and use `renv` |
| Figure is missing | Output folder does not exist | Create the directory before saving |

---

## 20. Best practices for reproducible bioinformatics

1. Use one organised project for each analysis.
2. Keep raw data unchanged.
3. Separate raw data, processed data and results.
4. Use meaningful file and folder names.
5. Use project-relative file paths.
6. Divide long workflows into smaller scripts.
7. Record analysis parameters.
8. Set random seeds where random operations are involved.
9. Record R and package versions.
10. Use `renv` for project-specific package management.
11. Track code changes using Git.
12. Write a README file with clear instructions.
13. Save figures and tables in organised output folders.
14. Record data sources and accession numbers.
15. Investigate warnings and errors rather than ignoring them.
16. Check data-sharing permissions before uploading files.
17. Test the workflow from the beginning using the documented instructions.

---

## 21. Key takeaways

- Reproducible research makes computational results easier to verify and repeat.
- RStudio Projects provide a consistent working environment.
- Relative paths make projects more portable.
- Separating raw data, processed data and results protects the original inputs.
- Clear scripts make analysis workflows easier to follow.
- `set.seed()` helps reproduce random operations.
- Metadata and provenance provide essential information about biological samples.
- `renv` records project-specific package versions.
- Git and GitHub help track and share code.
- R Markdown combines explanations, code and results into reproducible reports.
- `sessionInfo()` records important details about the R environment.

---

## 22. Useful documentation and references

- RStudio Projects: https://docs.posit.co/ide/user/ide/guide/code/projects.html
- here package: https://here.r-lib.org/
- renv documentation: https://rstudio.github.io/renv/
- Git documentation: https://git-scm.com/doc
- R Markdown documentation: https://rmarkdown.rstudio.com/
- Quarto documentation: https://quarto.org/docs/
- R documentation: https://www.r-project.org/

---
