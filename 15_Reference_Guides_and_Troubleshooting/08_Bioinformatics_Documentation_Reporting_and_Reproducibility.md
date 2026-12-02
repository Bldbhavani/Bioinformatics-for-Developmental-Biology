
# Chapter 08 — Bioinformatics Documentation, Reporting and Reproducibility

## 1. Introduction

Bioinformatics analysis involves multiple datasets, software tools, scripts, parameters and intermediate files.

Without proper documentation, it can become difficult to understand:

- Which input files were analysed.
- Which software versions were used.
- Which parameters were selected.
- How data were processed.
- Why particular samples were excluded.
- How statistical results were generated.
- Whether another researcher can reproduce the analysis.

Documentation and reproducibility are therefore essential parts of bioinformatics research.

This chapter explains how to organise analysis projects, record computational procedures, document decisions, create reports and preserve the information required to repeat an analysis.

---

# PART I — DOCUMENTING BIOINFORMATICS PROJECTS

## 2. What Is Bioinformatics Documentation?

Bioinformatics documentation is the systematic recording of information about an analysis.

It includes:

1. Project information.
2. Dataset descriptions.
3. Sample metadata.
4. Software and package versions.
5. Reference genome information.
6. Analysis parameters.
7. Computational scripts.
8. Quality-control reports.
9. Intermediate and final outputs.
10. Interpretation and limitations.

### Why documentation matters

Imagine performing an RNA-seq analysis today and returning to it six months later.

Without documentation, you may not remember:

- Which genome assembly was used.
- Which samples were included.
- Whether reads were trimmed.
- Which alignment parameters were selected.
- Which differential expression contrast was tested.
- How significant genes were defined.

Good documentation reduces this uncertainty.

---

## 3. Types of Bioinformatics Documentation

| Documentation type | Purpose |
|---|---|
| README | Introduces the project and explains how to use it |
| Sample metadata | Describes biological samples |
| Workflow documentation | Explains analysis steps |
| Software inventory | Records software and versions |
| Parameter records | Documents analysis settings |
| QC reports | Summarises data quality |
| Analysis reports | Presents results and interpretation |
| Logs | Records computational execution |
| Environment files | Describe software dependencies |
| Data dictionary | Explains variables and columns |

Each document serves a different purpose.

A README should not replace detailed workflow documentation, and a software environment file should not replace a record of the analysis parameters.

---

# PART II — PROJECT ORGANISATION

## 4. Recommended Project Directory Structure

A well-organised directory structure makes files easier to locate and reduces the risk of overwriting data.

Example:

```text
RNAseq_Project/
│
├── README.md
│
├── data/
│   ├── raw/
│   ├── metadata/
│   └── reference/
│
├── scripts/
│   ├── 01_quality_control.sh
│   ├── 02_trimming.sh
│   ├── 03_alignment.sh
│   ├── 04_quantification.sh
│   └── 05_differential_expression.R
│
├── results/
│   ├── fastqc/
│   ├── multiqc/
│   ├── trimmed/
│   ├── alignment/
│   ├── counts/
│   ├── differential_expression/
│   └── figures/
│
├── logs/
│
├── reports/
│
├── config/
│
├── environment/
│
└── docs/
```

### Purpose of each directory

| Directory | Contents |
|---|---|
| `data/raw/` | Original sequencing data |
| `data/metadata/` | Sample information |
| `data/reference/` | Genome and annotation files |
| `scripts/` | Analysis scripts |
| `results/` | Generated analysis outputs |
| `logs/` | Execution records |
| `reports/` | Final reports |
| `config/` | Workflow configuration |
| `environment/` | Software environment files |
| `docs/` | Additional documentation |

### Important principles

- Keep raw data separate from processed data.
- Do not overwrite original input files.
- Use consistent filenames.
- Keep scripts separate from results.
- Store important parameters in configuration files.
- Avoid placing large sequencing files directly in Git repositories.

---

## 5. File Naming Conventions

Consistent file naming makes analysis easier to follow.

### Recommended practices

Use filenames that describe:

- Sample identity.
- Analysis stage.
- Data type.
- Experimental condition where appropriate.
- File format.

Example:

```text
Sample01_R1.fastq.gz
Sample01_R2.fastq.gz

Sample01_R1_trimmed.fastq.gz
Sample01_R2_trimmed.fastq.gz

Sample01.sorted.bam
Sample01.sorted.bam.bai

gene_counts.tsv
differential_expression_results.tsv
```

### Avoid ambiguous names

Examples of poor naming:

```text
final.txt
final2.txt
new_final.txt
results_latest.txt
```

Prefer descriptive names:

```text
DESeq2_Treated_vs_Control_results.tsv
```

### Versioned outputs

For important analysis versions, use a structured naming convention.

Example:

```text
results_v01/
results_v02/
```

However, do not create many unnecessary copies of large files.

For reproducible workflows, version-control the scripts and configuration files rather than relying entirely on manually renamed result directories.

---

# PART III — README DOCUMENTATION

## 6. What Is a README File?

A README file introduces a project and explains its organisation and usage.

It is commonly written in Markdown and saved as:

```text
README.md
```

It is often the first file a researcher reads when opening a GitHub repository.

### Recommended README sections

1. Project title.
2. Project description.
3. Research or analysis objective.
4. Dataset information.
5. Directory structure.
6. Software requirements.
7. Installation instructions.
8. Analysis workflow.
9. Commands to run scripts.
10. Output descriptions.
11. References.
12. Limitations.

### Example README template

```markdown
# RNA-seq Analysis Project

## 1. Project Description

This project contains the computational workflow
used to analyse bulk RNA-seq sequencing data.

## 2. Analysis Objectives

- Evaluate sequencing quality.
- Process sequencing reads.
- Align reads to a reference genome.
- Generate gene-level count matrices.
- Perform differential expression analysis.

## 3. Dataset

Organism:
Genome assembly:
Sequencing platform:
Library preparation:
Number of biological samples:

## 4. Directory Structure

- data/: Input data
- scripts/: Analysis scripts
- results/: Analysis outputs
- logs/: Execution logs
- reports/: Final reports

## 5. Software Requirements

- FastQC
- Cutadapt
- STAR
- SAMtools
- R
- DESeq2

## 6. Workflow

1. Input data validation.
2. Raw sequencing QC.
3. Read trimming.
4. Post-trimming QC.
5. Read alignment.
6. Gene quantification.
7. Differential expression analysis.

## 7. Running the Analysis

Commands and instructions for executing
the individual workflow stages are provided
in the scripts directory.

## 8. Results

Describe the generated QC reports,
count matrices and differential expression outputs.

## 9. References

Include relevant software documentation
and scientific publications.

## 10. Limitations

Document important assumptions,
limitations and analysis constraints.
```

### Important considerations

A README should describe the actual project.

Do not include software, datasets or analysis steps that were not used.

---

## 7. Writing a Data Dictionary

A data dictionary explains the variables contained in a dataset.

It is particularly useful for sample metadata and analysis tables.

### Example

| Variable | Description | Example |
|---|---|---|
| Sample_ID | Unique sample identifier | Sample01 |
| Condition | Experimental group | Control |
| Batch | Processing batch | Batch1 |
| Sex | Recorded biological sex variable | Female |
| Age | Sample age | 12 weeks |
| Tissue | Tissue source | Liver |

### Why use a data dictionary?

It helps researchers understand:

- What each column represents.
- Which values are permitted.
- Whether variables are categorical or numerical.
- How missing values are represented.
- Which units are used.

### Example metadata file

```text
Sample_ID	Condition	Batch	Tissue
Sample01	Control	Batch1	Liver
Sample02	Control	Batch1	Liver
Sample03	Treated	Batch2	Liver
Sample04	Treated	Batch2	Liver
```

This is a structural example, not experimental data.

### Important considerations

- Use unique sample identifiers.
- Document units.
- Explain abbreviations.
- Use consistent category names.
- Record how missing values are represented.
- Avoid including unnecessary personal or identifying information.

---

# PART IV — SOFTWARE AND PARAMETER RECORDING

## 8. Recording Software Versions

Software versions can influence analysis outputs.

Different versions may:

- Change default parameters.
- Introduce new functions.
- Remove older functions.
- Fix bugs.
- Change output formats.
- Produce different results.

Therefore, software versions should be recorded.

### Check common software versions

```bash
fastqc --version

samtools --version

STAR --version

cutadapt --version

multiqc --version
```

### Save version information

```bash
mkdir -p results/software_information

fastqc --version \
    > results/software_information/software_versions.txt

samtools --version \
    >> results/software_information/software_versions.txt

STAR --version \
    >> results/software_information/software_versions.txt
```

The commands above assume that the corresponding software is installed and available in the active environment.

### Record R package versions

```r
packageVersion("DESeq2")

packageVersion("ggplot2")

packageVersion("Seurat")
```

### Save complete R session information

```r
writeLines(
  capture.output(sessionInfo()),
  "results/software_information/R_sessionInfo.txt"
)
```

### Why sessionInfo() is useful

It records:

- R version.
- Operating system information.
- Loaded package versions.
- Other session details.

This helps identify software differences when reproducing an R analysis.

---

## 9. Recording Analysis Parameters

Software versions alone are insufficient.

The parameters used during analysis must also be documented.

### Example: Read trimming

| Parameter | Value | Purpose |
|---|---|---|
| Quality threshold | Q20 | Quality trimming |
| Minimum length | 30 | Minimum retained read length |
| Adapter sequence | Protocol-specific | Remove adapter contamination |

### Example: Alignment

| Parameter | Value | Purpose |
|---|---|---|
| Reference genome | GRCh38 | Genome used for alignment |
| Annotation | Documented release | Gene annotation |
| Alignment software | STAR | RNA-seq alignment |
| Multimapping settings | Recorded | Handling multiple alignments |

These are illustrative examples. The actual values must come from the experiment and executed commands.

### Why parameter recording matters

Suppose two researchers use the same software but different trimming parameters.

Their outputs may differ.

Documenting the parameters makes it possible to understand why.

### Recommended parameter record

```text
Analysis stage:
Software:
Software version:
Input files:
Output files:
Parameters:
Reference genome:
Annotation version:
Date:
Notes:
```

---

## 10. Using Configuration Files

Configuration files separate analysis parameters from computational scripts.

This makes workflows easier to maintain and reproduce.

### Example YAML configuration

Create:

```text
config/config.yaml
```

Example contents:

```yaml
project:
  name: RNAseq_Project

reference:
  genome: GRCh38
  annotation: gencode_release

quality_control:
  tool: FastQC

trimming:
  tool: Cutadapt
  quality_threshold: 20
  minimum_length: 30

alignment:
  tool: STAR
  threads: 4
```

The values are illustrative and must be replaced with the actual reference release and settings.

### Benefits

- Parameters are stored in one location.
- Scripts become easier to reuse.
- Changes can be documented.
- Different analysis configurations can be maintained.
- Workflow managers can read configuration values.

### Important consideration

A configuration file does not prove that the workflow used those settings.

The executed workflow and configuration must be linked and preserved.

---

# PART V — LOGGING AND EXECUTION RECORDS

## 11. What Are Log Files?

Log files record information about software execution.

They can contain:

- Command execution details.
- Progress messages.
- Warnings.
- Errors.
- Runtime information.
- Summary statistics.

Logs are useful for troubleshooting and reproducibility.

### Capture terminal output

```bash
command > output.log 2>&1
```

This redirects standard output and standard error to the same log file.

### Append output to an existing log

```bash
command >> output.log 2>&1
```

### Use tee

```bash
fastqc sample_R1.fastq.gz 2>&1 | tee fastqc.log
```

This displays command output in the terminal while saving it to a file.

### Preserve pipeline errors

```bash
set -o pipefail

fastqc sample_R1.fastq.gz 2>&1 | tee fastqc.log
```

`pipefail` ensures that a pipeline can return a failure status when an earlier command fails.

### Important consideration

Use `set -o pipefail` in the shell executing the pipeline.

Putting it inside a separate child script does not automatically change the parent shell's pipeline behaviour.

---

## 12. Creating Timestamped Log Files

Timestamped logs help distinguish separate workflow executions.

### Example

```bash
mkdir -p logs

LOG_FILE="logs/analysis_$(date +%Y%m%d_%H%M%S).log"

echo "Analysis started: $(date)" | tee "$LOG_FILE"

fastqc data/raw/*.fastq.gz \
    --outdir results/fastqc/ \
    2>&1 | tee -a "$LOG_FILE"

echo "Analysis finished: $(date)" | tee -a "$LOG_FILE"
```

### Important improvement

For reliable pipeline failure detection, use:

```bash
set -o pipefail
```

near the beginning of the shell script.

For example:

```bash
#!/usr/bin/env bash

set -euo pipefail

mkdir -p logs results/fastqc

LOG_FILE="logs/analysis_$(date +%Y%m%d_%H%M%S).log"

echo "Analysis started: $(date)" | tee "$LOG_FILE"

fastqc data/raw/*.fastq.gz \
    --outdir results/fastqc/ \
    2>&1 | tee -a "$LOG_FILE"

echo "Analysis completed: $(date)" | tee -a "$LOG_FILE"
```

### Important considerations

- `set -euo pipefail` improves error detection but does not replace explicit validation.
- Check that input files exist before running the command.
- Ensure the output directory is writable.
- Confirm that the log contains a completion message.
- A completion message should only be written after the preceding command succeeds.

---

# PART VI — VERSION CONTROL AND REPRODUCIBILITY

## 13. What Is Version Control?

Version control tracks changes to files over time.

Git is widely used for managing bioinformatics scripts and documentation.

GitHub provides an online platform for storing and sharing Git repositories.

### Why use Git?

- Track changes.
- Restore earlier versions.
- Collaborate with other researchers.
- Document analysis development.
- Maintain project history.
- Share reproducible workflows.

### Basic Git commands

Check repository status:

```bash
git status
```

Stage changes:

```bash
git add scripts/
```

Commit changes:

```bash
git commit -m "Add RNA-seq analysis scripts"
```

Push changes:

```bash
git push
```

### View commit history

```bash
git log --oneline
```

### View changes

```bash
git diff
```

### Important considerations

- Commit meaningful changes.
- Use descriptive commit messages.
- Do not commit passwords or access tokens.
- Avoid uploading large raw sequencing files unless the repository is specifically designed to store them.
- Use `.gitignore` to exclude unnecessary files.

---

## 14. Using .gitignore

A `.gitignore` file specifies files and directories that Git should ignore.

### Example

Create:

```text
.gitignore
```

Example contents:

```text
# Large sequencing files
*.fastq
*.fastq.gz
*.fq.gz

# Alignment files
*.bam
*.bai
*.cram
*.crai

# Temporary files
*.tmp
*.log

# R session files
.Rhistory
.RData

# Local environment files
.env

# Generated output directories
results/
```

### Important considerations

- Do not ignore files that are required to reproduce the analysis.
- Keep scripts, configuration files and important reports under version control.
- Use a README to explain how excluded data can be obtained.
- Check the repository before pushing changes.

### Check ignored files

```bash
git status --ignored
```

### Important Git limitation

Adding a file to `.gitignore` does not remove it from Git tracking if it was already committed.

To stop tracking an already committed file while keeping it locally:

```bash
git rm --cached filename
```

Review the change before committing it.

---

# PART VII — ENVIRONMENT MANAGEMENT

## 15. Why Environment Files Matter

A computational environment contains software, packages and dependencies required for analysis.

Two computers may have different software versions even when they run the same analysis script.

Environment files help record and recreate dependencies.

### Conda environment

Export the active environment:

```bash
conda env export > environment.yml
```

Recreate the environment:

```bash
conda env create -f environment.yml
```

Update an existing environment:

```bash
conda env update -f environment.yml --prune
```

### Export explicitly requested packages

```bash
conda env export --from-history > environment_history.yml
```

This records explicitly requested packages rather than the entire resolved dependency list.

### Important considerations

- Full Conda exports may contain platform-specific details.
- `--from-history` may not capture every dependency required to reproduce an environment exactly.
- Conda does not automatically record every external system dependency.
- Test recreated environments before using them for important analyses.

---

## 16. Reproducible R Environments with renv

`renv` helps manage R package dependencies for individual projects.

### Install renv

```r
install.packages("renv")
```

### Initialise a project

```r
renv::init()
```

### Save package information

```r
renv::snapshot()
```

### Restore package versions

```r
renv::restore()
```

### Check project status

```r
renv::status()
```

### Important files

A project using renv commonly contains:

```text
renv.lock
renv/
.Rprofile
```

The lockfile records package information.

### Important considerations

- R and Bioconductor versions must be compatible.
- System libraries may still need separate installation.
- External software such as FastQC and STAR is not automatically managed by renv.
- Test restoration in a clean environment.

Documentation:

https://rstudio.github.io/renv/

---

# PART VIII — REPORTING BIOINFORMATICS RESULTS

## 17. What Is a Bioinformatics Analysis Report?

A bioinformatics report communicates the methods, quality-control findings, results and interpretation of an analysis.

It should allow readers to understand:

- What was analysed.
- Why the analysis was performed.
- How the data were processed.
- Which methods were used.
- What the results show.
- What limitations apply.

### Recommended report structure

1. Title.
2. Abstract or summary.
3. Introduction.
4. Dataset description.
5. Methods.
6. Quality-control results.
7. Main analysis results.
8. Figures and tables.
9. Interpretation.
10. Limitations.
11. Conclusions.
12. References.
13. Supplementary information.

---

## 18. Reporting Sequencing Quality Control

A sequencing QC section should describe:

- Number of samples.
- Number of raw reads.
- Read length.
- Sequencing quality.
- Adapter contamination.
- Trimming procedure.
- Number of retained reads.
- Post-trimming QC.

### Example reporting template

```text
Sequencing quality control

The raw sequencing files were evaluated using FastQC.

MultiQC was used to summarise quality-control
metrics across samples.

The following metrics were examined:

- Per-base sequence quality
- GC content
- Adapter content
- Sequence duplication
- Read length distribution

Read trimming was performed using the documented
software and parameters.

Post-trimming quality was evaluated using FastQC.
```

This is a reporting template, not a claim that any particular analysis has been performed.

---

## 19. Reporting Alignment Results

Alignment reports should describe:

- Reference genome.
- Genome assembly.
- Alignment software.
- Software version.
- Alignment parameters.
- Number of input reads.
- Mapping percentage.
- Uniquely mapped reads.
- Multimapped reads.
- Unmapped reads.

### Example reporting template

```text
Read alignment

Sequencing reads were aligned to the selected
reference genome using the documented alignment tool.

The genome assembly and annotation release were recorded.

Alignment statistics were examined to evaluate
mapping efficiency and identify potential technical issues.

The complete alignment reports are provided
in the supplementary analysis files.
```

Never invent mapping percentages or alignment results.

Use actual software output when preparing the final report.

---

## 20. Reporting Differential Expression Analysis

A differential expression report should describe:

- Count quantification method.
- Normalisation method.
- Statistical software.
- Software version.
- Experimental design.
- Tested contrast.
- Multiple-testing correction.
- Significance criteria.
- Number of significant genes.

### Example reporting template

```text
Differential expression analysis

Gene-level count data were analysed using DESeq2.

The experimental design included the documented
biological condition and any estimable covariates.

Differential expression was evaluated using the
specified treatment-versus-control contrast.

Multiple testing was addressed using the
Benjamini-Hochberg procedure.

Significant genes were identified using the
predefined adjusted p-value and effect-size criteria.
```

### Important considerations

- Report the exact design formula.
- Explain which group was the reference.
- Report the tested contrast.
- State the adjusted p-value threshold.
- Explain any fold-change filtering.
- Include the number of biological replicates.
- Distinguish statistical significance from biological relevance.

---

# PART IX — FIGURES AND TABLES

## 21. Choosing Appropriate Figures

Figures should communicate the analysis clearly.

Common bioinformatics figures include:

| Figure | Purpose |
|---|---|
| FastQC plots | Sequencing quality |
| PCA plot | Sample relationships |
| Sample correlation heatmap | Similarity between samples |
| Volcano plot | Differential expression |
| MA plot | Fold change versus expression |
| Heatmap | Expression patterns |
| UMAP | Single-cell visualisation |
| Dot plot | Marker expression |
| Coverage plot | Genomic coverage |
| Network plot | Gene relationships |

### Figure documentation

Every figure should include:

- Figure number.
- Descriptive title.
- Axis labels.
- Legend.
- Relevant analysis method.
- Sample information.
- Statistical information where applicable.

### Example caption

```text
Figure 1. Principal component analysis of RNA-seq samples.

The plot represents sample relationships based on
variance-stabilised gene expression values.

Samples are coloured according to experimental condition.
```

This is an example caption format.

### Important considerations

- Do not alter figures in ways that misrepresent the data.
- Use consistent scales when comparisons require them.
- Clearly identify normalised or transformed values.
- Explain colour coding.
- Do not interpret visual separation as proof of statistical significance.

---

## 22. Reporting Tables

Tables are useful for presenting numerical results.

Examples include:

- Sample information.
- QC summaries.
- Alignment statistics.
- Differential expression results.
- Enrichment results.
- Software versions.

### Example differential expression table structure

| Gene_ID | log2FoldChange | pvalue | padj |
|---|---:|---:|---:|
| Gene_A | 1.5 | 0.001 | 0.01 |
| Gene_B | -1.2 | 0.005 | 0.03 |

The values are illustrative only.

### Good reporting practices

- Use clear column names.
- Include units where appropriate.
- Define abbreviations.
- Explain missing values.
- State whether values are raw or adjusted.
- Preserve gene identifiers.
- Avoid unnecessary decimal places.

---

# PART X — AUTOMATED REPORTING

## 23. Automated Reports

Automated reporting generates reports from analysis outputs.

It can reduce repetitive work and improve consistency.

Common tools include:

- R Markdown.
- Quarto.
- Jupyter Notebook.
- MultiQC.
- Workflow-generated HTML reports.

### Benefits

- Reproducible figures and tables.
- Documented analysis code.
- Consistent report structure.
- Easier updates when data change.
- Combined methods and results.

---

## 24. R Markdown

R Markdown combines text, R code and analysis outputs in one document.

### Install

```r
install.packages("rmarkdown")
```

### Create a new file

Save as:

```text
analysis_report.Rmd
```

### Example R Markdown document

````markdown
---
title: "RNA-seq Analysis Report"
author: "Researcher"
output: html_document
---

# Introduction

This report summarises the RNA-seq analysis.

# Load Packages

```{r}
library(DESeq2)
library(ggplot2)
```

# Load Data

```{r}
counts <- read.delim(
  "gene_counts.tsv",
  row.names = 1,
  check.names = FALSE
)
```

# Inspect Data

```{r}
dim(counts)
head(counts)
```

# Results

Insert validated analysis results and figures here.

# Conclusion

Summarise the findings and limitations.
````

### Render the report

```r
rmarkdown::render("analysis_report.Rmd")
```

### Output

The rendered report may contain:

- Written explanations.
- Executed R code.
- Tables.
- Figures.
- Analysis outputs.

### Important considerations

- The code must execute successfully.
- Input files must be accessible.
- Package dependencies must be installed.
- Do not hide important errors.
- Record the environment used to render the report.

Documentation:

https://rmarkdown.rstudio.com/

---

## 25. Quarto

Quarto is a scientific and technical publishing system.

It supports documents containing:

- Markdown.
- R code.
- Python code.
- Executable computational content.
- Figures and tables.

### Install information

https://quarto.org/docs/get-started/

### Example Quarto document

Save as:

```text
analysis_report.qmd
```

Example:

````markdown
---
title: "RNA-seq Analysis Report"
format: html
---

# Introduction

This report summarises the analysis.

# Data Inspection

```{r}
dim(counts)
head(counts)
```

# Results

Present the validated results here.
````

### Render

```bash
quarto render analysis_report.qmd
```

### Important consideration

R Markdown and Quarto are related but distinct reporting systems.

Choose the tool that fits the project and available software environment.

---

# PART XI — DATA SHARING AND RESEARCH TRANSPARENCY

## 26. Sharing Bioinformatics Data

Sharing data can help other researchers reproduce and independently examine results.

Before sharing, consider:

- Data ownership.
- Consent and ethical approvals.
- Patient privacy.
- Data access restrictions.
- File size.
- Metadata completeness.
- Reference and software requirements.

### Common public repositories

| Repository | Main use |
|---|---|
| NCBI Sequence Read Archive (SRA) | Raw sequencing data |
| Gene Expression Omnibus (GEO) | Functional genomics datasets |
| European Nucleotide Archive (ENA) | Sequencing data |
| ArrayExpress | Functional genomics data |
| Zenodo | Research data and software releases |

### Important considerations

- Human genomic data may require controlled access.
- Do not upload identifiable or restricted data without authorisation.
- Confirm repository requirements before submission.
- Include sufficient sample metadata.
- Preserve links or accession numbers in the project documentation.

Useful links:

- SRA: https://www.ncbi.nlm.nih.gov/sra
- GEO: https://www.ncbi.nlm.nih.gov/geo/
- ENA: https://www.ebi.ac.uk/ena/
- Zenodo: https://zenodo.org/

---

## 27. Data Availability and Code Availability Statements

Scientific reports often include statements describing where data and analysis code can be accessed.

### Data availability template

```text
Data availability

The datasets analysed in this study are available
through the specified public repository under
the reported accession number.

Any access restrictions are described in the
associated repository record.
```

### Code availability template

```text
Code availability

The analysis scripts and workflow documentation
are available in the associated version-controlled
repository.

Software versions and analysis parameters are
documented with the project files.
```

These templates must be adapted to the actual data and repository.

Do not claim that data or code are publicly available unless they genuinely are.

---

# PART XII — REPRODUCIBILITY BEST PRACTICES

## 28. What Makes an Analysis Reproducible?

A reproducible analysis should preserve enough information for another researcher to repeat the computational process.

Important components include:

1. Original input data or access information.
2. Sample metadata.
3. Reference genome and annotation details.
4. Analysis scripts.
5. Software versions.
6. Package dependencies.
7. Parameters and configuration.
8. Execution logs.
9. Output descriptions.
10. Statistical methods.
11. Documented quality-control decisions.

### Reproducibility versus repeatability

These terms are sometimes used differently across scientific disciplines.

A useful distinction is:

- Repeatability: obtaining consistent results when repeating an analysis under the same conditions.
- Reproducibility: obtaining consistent results through an independently repeated computational process using documented inputs and methods.

Always state what was repeated and under which conditions.

---

## 29. Common Reproducibility Problems

| Problem | Possible consequence |
|---|---|
| Missing software versions | Difficult to recreate environment |
| Missing parameters | Different analysis outputs |
| Incorrect metadata | Incorrect biological comparisons |
| Unrecorded reference assembly | Incompatible genomic results |
| Missing scripts | Analysis cannot be repeated |
| Manual file modifications | Untraceable changes |
| Missing logs | Difficult troubleshooting |
| Overwritten raw files | Loss of original data |
| Undocumented exclusions | Biased interpretation |
| Unrecorded package updates | Software compatibility problems |

### Recommended approach

Keep the original data unchanged and record every important processing step.

When a decision is made to remove a sample, change a threshold or modify a workflow, document the reason.

---

# PART XIII — PRACTICAL DOCUMENTATION WORKFLOW

## 30. Step-by-Step Project Documentation

### Step 1: Create project directories

```bash
mkdir -p RNAseq_Project/{data/raw,data/metadata,data/reference,scripts,results,logs,reports,config,environment,docs}
```

### Step 2: Create a README

```bash
touch RNAseq_Project/README.md
```

### Step 3: Create a sample metadata file

```bash
touch RNAseq_Project/data/metadata/sample_metadata.tsv
```

### Step 4: Create a software inventory

```bash
touch RNAseq_Project/environment/software_versions.txt
```

### Step 5: Create a configuration file

```bash
touch RNAseq_Project/config/config.yaml
```

### Step 6: Record the analysis workflow

Create:

```bash
touch RNAseq_Project/docs/workflow.md
```

### Step 7: Store analysis scripts

Keep individual scripts in the scripts directory.

Use meaningful filenames and comments.

### Step 8: Save execution logs

Save command output and error messages in the logs directory.

### Step 9: Save QC reports

Store FastQC and MultiQC reports in the results directory.

### Step 10: Prepare the final report

Use R Markdown or Quarto to combine methods, results, figures and interpretation.

### Step 11: Review reproducibility

Confirm that the required inputs, software, scripts and parameters are documented.

### Step 12: Version-control the project

Use Git to track scripts and documentation changes.

---

# PART XIV — FINAL CHECKLIST

## 31. Bioinformatics Documentation Checklist

### Project organisation

- [ ] Project directories are organised.
- [ ] Raw and processed data are separated.
- [ ] Filenames are descriptive.
- [ ] Scripts are stored separately from results.
- [ ] Important files are backed up.

### Dataset documentation

- [ ] Sample metadata are available.
- [ ] Sample identifiers are unique.
- [ ] A data dictionary is provided.
- [ ] Organism and tissue information are recorded.
- [ ] Data source or accession number is documented.

### Software documentation

- [ ] Software versions are recorded.
- [ ] R package versions are recorded.
- [ ] Environment files are preserved.
- [ ] External software dependencies are documented.

### Workflow documentation

- [ ] Analysis steps are described.
- [ ] Parameters are recorded.
- [ ] Reference genome is identified.
- [ ] Annotation release is identified.
- [ ] Logs are preserved.
- [ ] QC decisions are explained.

### Reporting

- [ ] Methods are described.
- [ ] QC results are summarised.
- [ ] Figures contain captions.
- [ ] Tables have clear headings.
- [ ] Statistical methods are documented.
- [ ] Limitations are discussed.
- [ ] Conclusions are supported by results.

### Reproducibility

- [ ] Scripts are version-controlled.
- [ ] Configuration files are preserved.
- [ ] Required inputs are accessible.
- [ ] Data availability is accurately described.
- [ ] Code availability is accurately described.
- [ ] Analysis can be rerun using documented instructions.

---

# PART XV — FINAL SUMMARY

## 32. Key Concepts

| Tool or file | Main purpose |
|---|---|
| README.md | Introduce and explain a project |
| Data dictionary | Describe metadata variables |
| YAML | Store structured configuration |
| Git | Track file changes |
| GitHub | Host version-controlled projects |
| `.gitignore` | Exclude selected files from Git |
| Conda environment | Record software dependencies |
| `renv.lock` | Record R package dependencies |
| Log files | Record execution information |
| R Markdown | Create reproducible reports |
| Quarto | Create scientific and technical reports |
| Checksums | Verify file integrity |

## 33. Final Takeaways

A good bioinformatics project should not contain only analysis scripts and result files.

It should also explain how those results were produced.

The most important practices are:

1. Organise project directories consistently.
2. Document input datasets and sample metadata.
3. Record software versions.
4. Preserve analysis parameters.
5. Maintain execution logs.
6. Use version control.
7. Manage software dependencies.
8. Create clear scientific reports.
9. Preserve data and code availability information.
10. Document limitations and analysis decisions.

**A reproducible bioinformatics analysis is one in which the data, computational methods, software environment and important decisions are sufficiently documented for another researcher to understand and repeat the work.**

---

## 34. Further Documentation

### Version control

- Git documentation:
  https://git-scm.com/doc

- GitHub documentation:
  https://docs.github.com/

### Environment management

- Conda:
  https://docs.conda.io/

- renv:
  https://rstudio.github.io/renv/

### Scientific reporting

- R Markdown:
  https://rmarkdown.rstudio.com/

- Quarto:
  https://quarto.org/

### Data repositories

- NCBI SRA:
  https://www.ncbi.nlm.nih.gov/sra

- GEO:
  https://www.ncbi.nlm.nih.gov/geo/

- European Nucleotide Archive:
  https://www.ebi.ac.uk/ena/

- Zenodo:
  https://zenodo.org/
