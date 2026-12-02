
# Chapter 04 — Common Bioinformatics Errors, Debugging and Troubleshooting

## 1. Introduction

Bioinformatics workflows involve multiple tools, programming languages, file formats, dependencies and computational resources.

Errors can occur at any stage of an analysis.

Examples include:

- A command is not recognised by Ubuntu.
- A software package cannot be installed.
- An input file cannot be found.
- A FASTQ file is corrupted.
- An alignment program runs out of memory.
- An R package cannot load.
- Sample names do not match.
- A count matrix contains unexpected values.
- A sequencing analysis produces an empty output file.
- A downstream statistical analysis fails because of an incorrect input structure.

Troubleshooting is the process of identifying the cause of an error and correcting it systematically.

This chapter explains how to:

1. Read error messages.
2. Identify common Linux and Ubuntu errors.
3. Troubleshoot software installation problems.
4. Debug R scripts.
5. Troubleshoot sequencing workflows.
6. Identify file-format problems.
7. Resolve memory and storage issues.
8. Diagnose common analysis errors.
9. Record and prevent recurring problems.

---

# PART I — A SYSTEMATIC APPROACH TO TROUBLESHOOTING

## 2. How to Approach an Error

When an error occurs, avoid immediately changing multiple commands or reinstalling software.

Instead, follow a structured process.

### Step 1: Identify the exact command that failed

Look at the command immediately before the error message.

For example:

```bash
fastqc sample.fastq.gz
```

### Step 2: Read the complete error message

Do not focus only on the final line.

The earlier lines may identify the actual cause.

### Step 3: Check whether the input exists

```bash
ls -lh sample.fastq.gz
```

### Step 4: Check whether the required software is installed

```bash
which fastqc
```

### Step 5: Check file permissions

```bash
ls -l sample.fastq.gz
```

### Step 6: Check available system resources

```bash
free -h
df -h
```

### Step 7: Test a small example

If possible, run the command on a small test file before processing the complete dataset.

### Step 8: Change one thing at a time

This helps identify which correction resolved the problem.

### Step 9: Confirm that the output is valid

Do not assume that a command succeeded simply because the terminal returned to the prompt.

Check the output file and inspect its contents.

---

## 3. Understanding Error Messages

Error messages often contain clues about the problem.

| Error message or phrase | Possible meaning |
|---|---|
| `command not found` | Software is not installed or not in PATH |
| `No such file or directory` | Incorrect file path or missing file |
| `Permission denied` | Insufficient permissions |
| `No space left on device` | Storage is full |
| `Killed` | Process may have been terminated because of memory or resource limits |
| `Out of memory` | Insufficient available memory |
| `Package not found` | Package unavailable in the selected repository or environment |
| `object not found` | R object does not exist |
| `could not find function` | Package not loaded or function unavailable |
| `subscript out of bounds` | Invalid row, column or index |
| `non-numeric argument` | An operation received an incompatible data type |
| `NA/NaN/Inf` | Missing or non-finite values affected a calculation |
| `Error in read...` | Input file or import settings may be incorrect |

These are diagnostic clues, not definitive explanations. Always inspect the command, environment and input data.

---

# PART II — LINUX AND UBUNTU TROUBLESHOOTING

## 4. Command Not Found

### Example

```bash
fastqc sample.fastq.gz
```

Error:

```text
fastqc: command not found
```

### Possible causes

- FastQC is not installed.
- FastQC is installed but not available in PATH.
- The executable has a different name.
- The current environment does not contain the software.

### Step 1: Check installation

```bash
which fastqc
```

### Step 2: Check common installation locations

```bash
ls /usr/bin/fastqc
```

### Step 3: Check version

```bash
fastqc --version
```

### Step 4: Install FastQC if it is missing

```bash
sudo apt update
sudo apt install fastqc
```

### Step 5: Verify installation

```bash
fastqc --version
```

If the software was installed manually, locate its executable and configure PATH using the appropriate installation instructions.

---

## 5. No Such File or Directory

### Example

```bash
fastqc sample.fastq.gz
```

Error:

```text
Failed to open sample.fastq.gz
```

### Possible causes

- The file is not in the current directory.
- The filename is incorrect.
- The extension is different.
- The path contains a spelling error.
- The file has not been downloaded or extracted.

### Step 1: Check current directory

```bash
pwd
```

### Step 2: List files

```bash
ls -lh
```

### Step 3: Search for the file

```bash
find . -name "sample.fastq.gz"
```

### Step 4: Use the correct path

For example:

```bash
fastqc ~/Embryo_RNAseq/data/sample.fastq.gz
```

### Important tip

Linux filenames are case-sensitive.

These are different filenames:

```text
Sample.fastq.gz
sample.fastq.gz
SAMPLE.fastq.gz
```

---

## 6. Permission Denied

### Example

```bash
./analysis_script.sh
```

Error:

```text
Permission denied
```

### Possible causes

- The file does not have execute permission.
- The user does not have permission to access the directory.
- The file is located in a restricted location.

### Step 1: Inspect permissions

```bash
ls -l analysis_script.sh
```

### Step 2: Add execute permission if appropriate

```bash
chmod u+x analysis_script.sh
```

### Step 3: Run the script

```bash
./analysis_script.sh
```

### Alternative

A shell script can often be run explicitly through Bash without changing its executable permission:

```bash
bash analysis_script.sh
```

### Important considerations

Do not use broad permissions such as `chmod 777` as a routine solution.

Change only the permissions needed for the task.

---

## 7. No Space Left on Device

### Example

```text
No space left on device
```

### Possible causes

- Large FASTQ files.
- Multiple intermediate BAM files.
- Large temporary files.
- Old analysis outputs.
- Insufficient WSL disk capacity.

### Step 1: Check available disk space

```bash
df -h
```

### Step 2: Check directory sizes

```bash
du -sh *
```

### Step 3: Identify large files

```bash
find . -type f -size +1G -ls
```

### Step 4: Remove only unnecessary files

For example, if an intermediate file has been checked and is no longer required:

```bash
rm intermediate_file.tmp
```

Never delete original sequencing data or important results simply to free space.

### Step 5: Check again

```bash
df -h
```

### Important considerations

Compressed FASTQ files can expand considerably when decompressed.

BAM files, temporary files and intermediate datasets can also require substantial storage.

Plan storage before running large workflows.

---

## 8. Process Is Killed or Runs Out of Memory

### Example

A command starts processing a large RNA-seq dataset but terminates unexpectedly.

Possible terminal message:

```text
Killed
```

### Possible causes

- Insufficient RAM.
- Excessive thread allocation.
- Large intermediate objects.
- WSL memory limits.
- Another process consuming resources.

### Step 1: Check memory

```bash
free -h
```

### Step 2: Check running processes

```bash
top
```

### Step 3: Check WSL resource availability

From PowerShell:

```powershell
wsl --status
```

### Step 4: Reduce resource usage

For tools that support thread control, use fewer threads.

Example:

```bash
STAR \
  --runThreadN 2 \
  --genomeDir genome_index \
  --readFilesIn sample_R1.fastq.gz sample_R2.fastq.gz
```

This is an illustrative command; the complete STAR command requires appropriate input and output options.

### Step 5: Process smaller datasets if appropriate

For testing, use a subset of reads.

Do not assume that reducing threads will always solve a memory problem. Some tools require a minimum amount of memory regardless of thread count.

---

# PART III — SOFTWARE INSTALLATION AND DEPENDENCY ERRORS

## 9. APT Installation Problems

Ubuntu software can be installed using APT.

### Common error

```text
Unable to locate package package_name
```

### Possible causes

- Package name is incorrect.
- Package repositories have not been updated.
- The package is unavailable for the installed Ubuntu release.
- A required repository is not enabled.

### Step 1: Update package information

```bash
sudo apt update
```

### Step 2: Search for the package

```bash
apt search fastqc
```

### Step 3: Check Ubuntu version

```bash
lsb_release -a
```

### Step 4: Install the correct package

```bash
sudo apt install fastqc
```

### Common APT dependency error

```text
The following packages have unmet dependencies
```

Possible causes include incompatible package versions or incomplete package configuration.

Try:

```bash
sudo apt update
sudo apt --fix-broken install
```

Review the proposed changes before confirming.

Avoid repeatedly forcing package installations without understanding the dependency conflict.

---

## 10. PATH Problems

PATH tells the shell where to search for executable programs.

### Inspect PATH

```bash
echo $PATH
```

### Locate an executable

```bash
which fastqc
```

### Temporarily add a directory

```bash
export PATH="$PATH:$HOME/tools/bin"
```

This change applies to the current shell session.

### Make a PATH change persistent

For Bash, an appropriate configuration can be added to `~/.bashrc`.

Example:

```bash
echo 'export PATH="$PATH:$HOME/tools/bin"' >> ~/.bashrc
```

Reload:

```bash
source ~/.bashrc
```

Only add directories containing software you trust.

---

## 11. Conda Environment Problems

Conda environments allow different software tools and dependencies to be isolated.

### Common problems

- Package version conflicts.
- Wrong environment activated.
- Package installed in a different environment.
- Software executable unavailable.

### Check environments

```bash
conda env list
```

### Activate an environment

```bash
conda activate rnaseq
```

### Check installed packages

```bash
conda list
```

### Check software location

```bash
which fastqc
```

### Install a package

```bash
conda install -c bioconda fastqc
```

For many bioinformatics packages, Bioconda is a useful software channel.

Use the package documentation to confirm supported installation channels and dependencies.

### Create a separate environment

```bash
conda create -n rnaseq python=3.11
```

Activate:

```bash
conda activate rnaseq
```

A separate environment helps avoid unnecessary conflicts between unrelated projects.

---

# PART IV — R PROGRAMMING TROUBLESHOOTING

## 12. Object Not Found

### Example

```r
summary(count_matrix)
```

Error:

```text
Error: object 'count_matrix' not found
```

### Possible causes

- The object was never created.
- The import command failed.
- The object name is misspelled.
- The R session was restarted.
- The object was removed.

### Step 1: List available objects

```r
ls()
```

### Step 2: Check the object name

```r
exists("count_matrix")
```

### Step 3: Import the file if necessary

```r
count_matrix <- read.delim(
  "gene_counts.tsv",
  row.names = 1,
  check.names = FALSE
)
```

### Step 4: Confirm

```r
head(count_matrix)
```

### Important tip

R is case-sensitive.

These are different objects:

```r
count_matrix
Count_Matrix
COUNT_MATRIX
```

---

## 13. Could Not Find Function

### Example

```r
select(data, gene_id)
```

Error:

```text
could not find function "select"
```

### Possible causes

- The package containing the function is not loaded.
- The package is not installed.
- A function name is incorrect.

### Step 1: Check whether the package is installed

```r
requireNamespace("dplyr", quietly = TRUE)
```

### Step 2: Install if required

```r
install.packages("dplyr")
```

### Step 3: Load the package

```r
library(dplyr)
```

### Step 4: Run the function

```r
dplyr::select(data, gene_id)
```

Using `package::function()` explicitly can help avoid function-name conflicts.

---

## 14. Package Installation Errors in R

### Example

```r
install.packages("ggplot2")
```

Possible errors:

- Unable to access repository.
- Package is not available.
- Dependency installation failed.
- Compilation failed.

### Step 1: Check R version

```r
R.version.string
```

### Step 2: Check repositories

```r
getOption("repos")
```

### Step 3: Select a CRAN repository

```r
chooseCRANmirror()
```

### Step 4: Install again

```r
install.packages("ggplot2")
```

### Step 5: Load and verify

```r
library(ggplot2)

packageVersion("ggplot2")
```

### Bioconductor packages

For packages such as DESeq2 and edgeR, use Bioconductor.

Install BiocManager if needed:

```r
install.packages("BiocManager")
```

Install DESeq2:

```r
BiocManager::install("DESeq2")
```

Verify:

```r
library(DESeq2)

packageVersion("DESeq2")
```

### Important considerations

- Check whether the package supports your R version.
- Avoid installing packages from unrelated repositories without checking compatibility.
- Record package versions.
- Do not update all packages unnecessarily in the middle of an analysis.

---

## 15. Subscript Out of Bounds

### Example

```r
data[, 5]
```

Error:

```text
subscript out of bounds
```

### Possible causes

- The requested column does not exist.
- The matrix has fewer columns than expected.
- The data were imported incorrectly.
- A filtering operation removed columns.

### Step 1: Check dimensions

```r
dim(data)
```

### Step 2: Check column names

```r
colnames(data)
```

### Step 3: Select an existing column

```r
data[, 1, drop = FALSE]
```

Use meaningful column names when possible:

```r
data[, "Sample_1", drop = FALSE]
```

---

## 16. Non-Numeric Argument Error

### Example

```r
mean(data$expression)
```

Error:

```text
argument is not numeric or logical
```

### Possible causes

- The column was imported as character.
- The values contain text.
- The column contains formatting symbols.
- A factor was supplied instead of numeric data.

### Step 1: Check data type

```r
class(data$expression)
```

### Step 2: Inspect values

```r
head(data$expression)
```

### Step 3: Convert when appropriate

```r
data$expression <- as.numeric(
  as.character(data$expression)
)
```

### Step 4: Check conversion

```r
sum(is.na(data$expression))
```

Conversion can introduce missing values if the original column contains non-numeric entries.

Inspect these entries before continuing.

---

## 17. Missing Values and NA Errors

### Example

```r
mean(data$expression)
```

The result may be `NA` if missing values are present.

### Inspect missing values

```r
sum(is.na(data$expression))
```

### Check missing values by column

```r
colSums(is.na(data))
```

### Calculate a mean excluding missing values

```r
mean(data$expression, na.rm = TRUE)
```

### Important considerations

Do not automatically remove missing values without understanding why they are missing.

Missingness may reflect:

- Failed measurements.
- Incomplete metadata.
- Filtering.
- Data-import problems.
- Genuine absence of a measurement.

The correct approach depends on the biological question and analysis method.

---

## 18. Dimension Mismatch

### Example

An analysis fails because the count matrix and metadata have different numbers of samples.

### Check dimensions

```r
dim(count_matrix)

dim(sample_metadata)
```

### Check sample names

```r
colnames(count_matrix)

rownames(sample_metadata)
```

### Reorder metadata

```r
sample_metadata <- sample_metadata[
  colnames(count_matrix),
  ,
  drop = FALSE
]
```

### Verify

```r
stopifnot(
  identical(
    colnames(count_matrix),
    rownames(sample_metadata)
  )
)
```

Do not continue with a differential expression analysis until sample alignment has been verified.

---

## 19. Unexpected Data Types in a Count Matrix

DESeq2 expects a count matrix containing non-negative integer counts.

Check:

```r
str(count_matrix)
```

Check whether values are non-negative:

```r
all(count_matrix >= 0, na.rm = TRUE)
```

Check whether values are integer-like:

```r
all(
  abs(count_matrix - round(count_matrix)) < 1e-8,
  na.rm = TRUE
)
```

Check missing values:

```r
anyNA(count_matrix)
```

If the matrix contains TPM, FPKM or other transformed expression values, do not simply round them and use them as raw counts.

Return to the appropriate quantification output if raw counts are required.

---

# PART V — SEQUENCING WORKFLOW TROUBLESHOOTING

## 20. FASTQ File Problems

### Problem: FASTQ file cannot be opened

Check:

```bash
file sample.fastq.gz
```

Test gzip integrity:

```bash
gzip -t sample.fastq.gz
```

Inspect the file:

```bash
zcat sample.fastq.gz | head -n 8
```

### Problem: File appears empty

Check:

```bash
ls -lh sample.fastq.gz
```

A very small or zero-byte file may indicate an incomplete download or failed transfer.

### Problem: Paired-end files do not match

Check filenames:

```bash
ls *R1*
ls *R2*
```

Confirm that every R1 file has its corresponding R2 file.

Also check read identifiers, not only filenames.

### Problem: Unexpected FASTQ record count

Possible causes:

- Incomplete download.
- Truncated file.
- Invalid FASTQ structure.
- Wrapped FASTQ records.

Use a FASTQ-aware validation tool where possible.

---

## 21. FastQC Problems

### Problem: FastQC command is not recognised

Check:

```bash
which fastqc
```

Check version:

```bash
fastqc --version
```

### Problem: FastQC cannot read a file

Check:

```bash
file sample.fastq.gz
gzip -t sample.fastq.gz
```

### Problem: Output directory does not exist

Create it:

```bash
mkdir -p qc_results
```

Run:

```bash
fastqc sample.fastq.gz \
  --outdir qc_results
```

### Problem: Multiple files are not processed

Check that the filename pattern matches existing files:

```bash
ls *.fastq.gz
```

Use:

```bash
fastqc *.fastq.gz \
  --outdir qc_results
```

This example assumes that the current directory contains matching FASTQ files.

---

## 22. Read Trimming Problems

Tools such as Trim Galore and Cutadapt may fail because of:

- Incorrect input paths.
- Missing paired-end files.
- Incorrect adapter configuration.
- Insufficient storage.
- Incompatible software versions.

### Check input files

```bash
ls -lh sample_R1.fastq.gz sample_R2.fastq.gz
```

### Check installed software

```bash
trim_galore --version
```

```bash
cutadapt --version
```

### Check output directory

```bash
mkdir -p trimmed_reads
```

### Important considerations

Do not judge trimming success only by the creation of output files.

Check:

- Trimming reports.
- Number of reads retained.
- Read lengths.
- Adapter content.
- Post-trimming FastQC results.

---

## 23. Alignment Problems

Alignment tools such as STAR, HISAT2 and BWA require compatible reference files and input data.

### Common problems

- Reference index is missing.
- Incorrect reference path.
- Read files are incompatible.
- Wrong paired-end input order.
- Insufficient memory.
- Incorrect genome assembly.

### Check index directory

```bash
ls -lh genome_index/
```

### Check input files

```bash
ls -lh sample_R1.fastq.gz sample_R2.fastq.gz
```

### Check software version

```bash
STAR --version
```

### Check alignment output

For BAM files:

```bash
samtools flagstat alignment.sorted.bam
```

Also inspect the aligner log.

### Important considerations

A completed alignment command does not automatically mean that alignment quality is acceptable.

Review:

- Percentage of uniquely mapped reads.
- Multimapping.
- Unmapped reads.
- Paired-read concordance.
- Coverage distribution.
- Reference compatibility.

Use metrics appropriate to the aligner and experiment.

---

## 24. BAM File Problems

### Problem: BAM file is not coordinate sorted

Sort:

```bash
samtools sort \
  -o alignment.sorted.bam \
  alignment.bam
```

### Problem: Index file is missing

Create:

```bash
samtools index alignment.sorted.bam
```

### Problem: BAM file is corrupted

Check:

```bash
samtools quickcheck -v alignment.sorted.bam
```

This is a quick structural check, not a complete validation of every alignment record.

### Problem: No alignments are returned for a region

Check:

- Chromosome naming.
- Reference assembly.
- Coordinate range.
- Whether the BAM contains reads from that region.
- Whether the index is up to date.

---

# PART VI — ANALYSIS-SPECIFIC TROUBLESHOOTING

## 25. DESeq2 Problems

### Problem: Count matrix and metadata dimensions do not match

Check:

```r
dim(count_matrix)

dim(sample_metadata)
```

Verify:

```r
identical(
  colnames(count_matrix),
  rownames(sample_metadata)
)
```

### Problem: Counts are not integers

DESeq2 requires appropriate raw count input.

Check whether the supplied matrix contains:

- Raw gene counts.
- TPM.
- FPKM.
- Normalised values.
- Transformed values.

Do not substitute normalised expression for raw counts.

### Problem: Design formula fails

Example:

```r
design = ~ Condition
```

Check:

```r
table(sample_metadata$Condition)
```

Check factor levels:

```r
levels(sample_metadata$Condition)
```

Set the reference level when appropriate:

```r
sample_metadata$Condition <- relevel(
  factor(sample_metadata$Condition),
  ref = "Control"
)
```

### Problem: Model matrix is not full rank

Possible causes:

- Confounded variables.
- Redundant predictors.
- Empty factor levels.
- Insufficient variation in a variable.

Inspect the experimental design before changing the formula.

A perfectly confounded batch and condition effect cannot be separated statistically from that dataset alone.

---

## 26. Single-Cell RNA-seq Problems

### Problem: Seurat object creation fails

Check the input matrix:

```r
dim(counts)

class(counts)
```

Check feature and barcode identifiers.

### Problem: Too many cells are removed during QC

Review:

- Number of detected genes.
- Total UMI counts.
- Mitochondrial percentage.
- Doublet predictions.
- Sample-specific distributions.

Do not apply universal QC thresholds without considering the tissue, cell type and experimental protocol.

### Problem: Unexpected clusters

Check:

- Normalisation.
- Variable feature selection.
- Number of principal components.
- Neighbourhood graph settings.
- Clustering resolution.
- Batch effects.
- Doublets and low-quality cells.

### Problem: Cell types are difficult to identify

Use multiple marker genes and supporting evidence.

Do not assign cell identities based on one marker alone.

Also consider:

- Tissue-specific expression.
- Developmental stage.
- Cell state.
- Doublets.
- Ambient RNA contamination.

---

## 27. WGCNA Problems

### Problem: WGCNA reports too many missing values

Check:

```r
sum(is.na(expression_matrix))
```

Investigate the source of missing values.

### Problem: Incorrect matrix orientation

WGCNA generally expects:

- Rows: samples.
- Columns: genes.

Check:

```r
dim(expression_matrix)
```

### Problem: Too few genes or samples

WGCNA is sensitive to dataset size and network structure.

Review:

- Number of independent biological samples.
- Number of genes.
- Expression variability.
- Outlier samples.
- Missing values.

A small dataset may be useful for learning syntax but may not support robust network inference.

### Problem: No meaningful modules are detected

Review:

- Soft-thresholding power.
- Gene filtering.
- Sample quality.
- Network type.
- Minimum module size.
- Module merging settings.

Do not change parameters only to obtain a desired number of modules.

---

## 28. DNA Methylation Analysis Problems

### Problem: Bismark cannot align reads

Check:

- Reference genome index.
- Library preparation protocol.
- Correct alignment options.
- Input FASTQ integrity.
- Reference compatibility.

### Problem: Methylation extraction returns unexpected output

Check:

- Correct alignment file.
- Methylation extraction options.
- Cytosine context.
- Strand-specific reporting.
- Coverage thresholds.

### Problem: Differential methylation analysis fails

Check:

- Sample metadata.
- Methylated and unmethylated counts.
- Coverage distribution.
- Number of biological replicates.
- Genome annotation compatibility.

Do not interpret low-coverage methylation estimates as reliable measurements without appropriate filtering and statistical consideration.

---

# PART VII — DEBUGGING TECHNIQUES

## 29. Debugging Linux Commands

### Run commands individually

Instead of immediately executing a long pipeline, test each stage separately.

Example:

```bash
zcat sample.fastq.gz | head -n 8
```

Then:

```bash
zcat sample.fastq.gz | wc -l
```

Then run the downstream tool.

### Use command tracing

For a Bash script:

```bash
bash -x analysis.sh
```

This displays commands as the script executes.

### Check exit status

Immediately after a command:

```bash
echo $?
```

A zero exit status generally indicates success.

A non-zero status indicates that the command reported a failure.

For pipelines, use:

```bash
set -o pipefail
```

This helps prevent a pipeline from appearing successful when an earlier command fails.

### Save terminal output

```bash
command_name 2>&1 | tee command.log
```

This displays output and writes it to a log file.

---

## 30. Debugging R Scripts

### Check object structure

```r
str(data)
```

### Check dimensions

```r
dim(data)
```

### Check column names

```r
colnames(data)
```

### Check row names

```r
rownames(data)
```

### Check data types

```r
sapply(data, class)
```

### Check missing values

```r
colSums(is.na(data))
```

### Check duplicate identifiers

```r
anyDuplicated(rownames(data))
```

### Check the current working directory

```r
getwd()
```

### Check available files

```r
list.files()
```

### Use traceback after an error

```r
traceback()
```

This can help identify the function calls that led to an error.

### Use browser for interactive debugging

Inside a function, temporarily add:

```r
browser()
```

R will pause at that point and allow inspection of objects and execution state.

Continue execution with:

```r
c
```

Exit the browser from the current function with:

```r
Q
```

---

## 31. Validate Inputs Before Running an Analysis

Input validation prevents avoidable downstream errors.

Example in R:

```r
# Check whether the file exists
file.exists("gene_counts.tsv")

# Import data
count_matrix <- read.delim(
  "gene_counts.tsv",
  row.names = 1,
  check.names = FALSE
)

# Check dimensions
dim(count_matrix)

# Check data type
str(count_matrix)

# Check missing values
anyNA(count_matrix)

# Check duplicated gene IDs
anyDuplicated(rownames(count_matrix))

# Check sample identifiers
colnames(count_matrix)
```

For a count matrix intended for DESeq2, also check non-negative integer-like values.

```r
all(count_matrix >= 0, na.rm = TRUE)

all(
  abs(count_matrix - round(count_matrix)) < 1e-8,
  na.rm = TRUE
)
```

These checks are necessary but do not establish that the count matrix is biologically appropriate.

---

# PART VIII — LOGGING AND REPRODUCIBILITY

## 32. Why Logging Matters

Logs record what happened during an analysis.

They are useful for:

- Identifying failed commands.
- Reviewing tool warnings.
- Recording software versions.
- Repeating workflows.
- Reporting methods.
- Collaborating with other researchers.

### Save command output

```bash
fastqc sample.fastq.gz \
  --outdir qc_results \
  2>&1 | tee fastqc.log
```

### Save a software version

```bash
fastqc --version > fastqc_version.txt
```

### Record R session information

```r
sessionInfo()
```

Save it:

```r
writeLines(
  capture.output(sessionInfo()),
  "R_session_info.txt"
)
```

### Record the current date and time

```bash
date
```

### Suggested project structure

```text
Project/
│
├── data/
│   ├── raw/
│   └── processed/
│
├── scripts/
│
├── results/
│
├── logs/
│
├── reports/
│
└── reference/
```

Keep original data separate from intermediate and final results.

---

## 33. Common Troubleshooting Commands Reference

### Linux

| Command | Purpose |
|---|---|
| `pwd` | Show current directory |
| `ls -lh` | Inspect files and sizes |
| `find` | Search for files |
| `file` | Identify file type |
| `which` | Locate an executable |
| `df -h` | Check disk space |
| `du -sh` | Check directory size |
| `free -h` | Check memory |
| `top` | Monitor processes |
| `ps aux` | List processes |
| `chmod` | Change permissions |
| `gzip -t` | Test gzip integrity |
| `echo $?` | Check previous command status |
| `tee` | Display and save output |

### R

| Function | Purpose |
|---|---|
| `ls()` | List objects |
| `exists()` | Check whether an object exists |
| `str()` | Inspect object structure |
| `dim()` | Check dimensions |
| `head()` | Inspect first rows |
| `tail()` | Inspect last rows |
| `class()` | Check object class |
| `sapply()` | Apply a function across elements |
| `is.na()` | Identify missing values |
| `sum()` | Count logical TRUE values |
| `table()` | Count categories |
| `getwd()` | Show working directory |
| `list.files()` | List files |
| `traceback()` | Inspect recent error call stack |
| `sessionInfo()` | Record R session details |

---

## 34. Practical Troubleshooting Workflow

Use this general workflow whenever a bioinformatics command or script fails.

### Step 1: Record the error

Copy the complete error message.

### Step 2: Identify the failing stage

Determine whether the problem involves:

- Input files.
- Software installation.
- File permissions.
- Data structure.
- Dependencies.
- Memory.
- Storage.
- Statistical assumptions.

### Step 3: Inspect the input

Check the file path, size, type and contents.

### Step 4: Check the environment

Check software versions, package versions and environment settings.

### Step 5: Test the smallest useful example

Use a small subset where possible.

### Step 6: Correct one problem at a time

Avoid changing multiple unrelated settings.

### Step 7: Rerun the failed step

Do not automatically rerun the entire workflow if only one stage needs correction.

### Step 8: Validate the output

Check whether the output exists, is non-empty and has the expected structure.

### Step 9: Record the solution

Document recurring or important problems so that the same issue can be resolved faster next time.

---

## 35. Final Troubleshooting Checklist

Before asking for help or restarting a workflow, check:

- [ ] Did I copy the command correctly?
- [ ] Am I in the correct directory?
- [ ] Does the input file exist?
- [ ] Is the filename correct, including capitalisation?
- [ ] Is the file readable and non-empty?
- [ ] Is the software installed?
- [ ] Is the correct environment activated?
- [ ] Are the required packages installed?
- [ ] Are file permissions appropriate?
- [ ] Is enough disk space available?
- [ ] Is enough memory available?
- [ ] Are input formats compatible?
- [ ] Do sample names and metadata match?
- [ ] Are genome assemblies and annotations compatible?
- [ ] Did I inspect the complete error message?
- [ ] Did I verify the output after execution?

---

## 36. Chapter Summary

Troubleshooting is an essential part of bioinformatics.

The most effective approach is systematic:

1. Read the complete error message.
2. Identify the command or analysis stage that failed.
3. Inspect the input files.
4. Check the software and computational environment.
5. Validate data structures and metadata.
6. Correct one issue at a time.
7. Verify the output.
8. Record important solutions.

A failed command is not necessarily a failed analysis. It is an opportunity to identify an issue in the workflow and improve its reliability.

The goal is not simply to make a command run, but to ensure that it produces valid and interpretable results.

---

## 37. Further Documentation

### Linux and Ubuntu

- Ubuntu documentation:
  https://help.ubuntu.com/

- GNU Bash manual:
  https://www.gnu.org/software/bash/manual/

### R programming

- R documentation:
  https://www.r-project.org/

- R troubleshooting:
  https://stat.ethz.ch/R-manual/R-devel/library/base/html/conditions.html

### Bioinformatics tools

- FastQC:
  https://www.bioinformatics.babraham.ac.uk/projects/fastqc/

- SAMtools:
  https://www.htslib.org/

- STAR:
  https://github.com/alexdobin/STAR

- DESeq2:
  https://bioconductor.org/packages/DESeq2/

- Seurat:
  https://satijalab.org/seurat/

- WGCNA:
  https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/
