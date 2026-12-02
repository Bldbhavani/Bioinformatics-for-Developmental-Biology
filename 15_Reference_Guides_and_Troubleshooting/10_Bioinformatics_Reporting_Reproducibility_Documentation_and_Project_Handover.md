
# Chapter 10 — Bioinformatics Reporting, Reproducibility, Documentation and Project Handover

## 1. Introduction

A bioinformatics analysis is not complete simply because the software has finished running.

A reliable analysis should also be:

- Reproducible.
- Properly documented.
- Organised.
- Scientifically interpretable.
- Traceable to its input data.
- Supported by software and parameter information.
- Easy for another researcher to review.

For example, a differential expression analysis may produce a table of significant genes. However, the table alone does not explain:

- Which samples were analysed.
- Which genome reference was used.
- How the reads were processed.
- Which software versions were used.
- Which statistical model was applied.
- Which comparison was performed.
- How the results were interpreted.

These details are necessary to understand and reproduce the analysis.

This chapter explains how to document, report, organise and hand over bioinformatics projects.

## 2. Learning Objectives

By the end of this chapter, you should understand how to:

1. Organise a bioinformatics project.
2. Record input data and sample metadata.
3. Document software versions and parameters.
4. Maintain reproducible analysis scripts.
5. Use Git for version control.
6. Record workflow execution and QC results.
7. Prepare figures and result tables.
8. Write a bioinformatics methods section.
9. Prepare a final analysis report.
10. Hand over a project to another researcher.

---

# PART I — ORGANISING A BIOINFORMATICS PROJECT

## 3. Why Project Organisation Matters

Bioinformatics projects often generate many files:

- Raw sequencing data.
- Reference genomes.
- Annotation files.
- Intermediate files.
- Alignment files.
- Count matrices.
- Statistical results.
- Figures.
- Logs.
- Scripts.
- Reports.

Without a consistent directory structure, it becomes difficult to identify which files are original, which were generated during analysis and which represent final results.

A well-organised directory structure improves:

- Data traceability.
- Workflow management.
- Collaboration.
- Reproducibility.
- Troubleshooting.
- Long-term storage.

## 4. Recommended Project Directory Structure

Example:

```text
RNAseq_Project/
|
|-- README.md
|
|-- data/
|   |-- raw/
|   |-- metadata/
|   |-- reference/
|   |
|   |-- processed/
|
|-- scripts/
|   |-- 01_quality_control.sh
|   |-- 02_trimming.sh
|   |-- 03_alignment.sh
|   |-- 04_quantification.sh
|   |-- 05_differential_expression.R
|
|-- config/
|   |-- config.yaml
|
|-- results/
|   |-- fastqc/
|   |-- multiqc/
|   |-- trimmed/
|   |-- alignment/
|   |-- counts/
|   |-- differential_expression/
|   |
|   |-- figures/
|
|-- logs/
|
|-- reports/
|
|-- environment/
|
|-- docs/
|
|-- .gitignore
```

### Directory descriptions

| Directory | Purpose |
|---|---|
| `data/raw/` | Original sequencing files |
| `data/metadata/` | Sample information |
| `data/reference/` | Reference genome and annotation |
| `data/processed/` | Prepared input data |
| `scripts/` | Analysis scripts |
| `config/` | Workflow configuration |
| `results/` | Generated analysis outputs |
| `logs/` | Software and workflow logs |
| `reports/` | Final reports |
| `environment/` | Software environment records |
| `docs/` | Project documentation |

### Important principles

1. Keep original data unchanged.
2. Separate raw and processed data.
3. Keep scripts separate from results.
4. Store logs for important workflow stages.
5. Use descriptive filenames.
6. Avoid unnecessary duplication.
7. Document the reference genome and annotation versions.

The exact structure can be adapted to the project and the analysis tools being used.

---

## 5. File Naming Conventions

Consistent filenames make it easier to identify files.

### Recommended naming style

Use:

- Descriptive names.
- Consistent sample identifiers.
- Consistent separators.
- Meaningful stage numbers.
- File extensions that identify file formats.

Example:

```text
sample01_R1.fastq.gz
sample01_R2.fastq.gz

sample01_R1_trimmed.fastq.gz
sample01_R2_trimmed.fastq.gz

sample01_aligned.bam
sample01_aligned.bam.bai

gene_counts.tsv
differential_expression_results.tsv
```

### Avoid ambiguous filenames

```text
final.tsv
final2.tsv
final_latest.tsv
new_results.tsv
test_final_revised.tsv
```

These names do not clearly describe the content or analysis stage.

### Better alternatives

```text
DESeq2_Control_vs_Treatment_results.tsv
DESeq2_Control_vs_Treatment_significant_genes.tsv
RNAseq_sample_QC_summary.tsv
```

### File naming with dates

For reports and analysis summaries, dates can be useful.

Example:

```text
RNAseq_analysis_report_2026-12-02.md
```

Use ISO date format:

```text
YYYY-MM-DD
```

This keeps files in chronological order.

---

# PART II — SAMPLE METADATA AND DATA TRACEABILITY

## 6. What Is Sample Metadata?

Sample metadata contains information describing the biological samples used in an experiment.

For bulk RNA-seq, metadata may include:

- Sample identifier.
- Biological condition.
- Treatment group.
- Tissue.
- Organism.
- Biological replicate.
- Batch.
- Sequencing run.
- Library preparation information.

Example:

| Sample_ID | Condition | Tissue | Replicate | Batch |
|---|---|---|---|---|
| S01 | Control | Tissue_A | 1 | B1 |
| S02 | Control | Tissue_A | 2 | B1 |
| S03 | Treatment | Tissue_A | 1 | B2 |
| S04 | Treatment | Tissue_A | 2 | B2 |

This table is illustrative. Actual metadata should reflect the experimental design.

## 7. Preparing a Metadata File

Create a tab-separated file:

```text
Sample_ID	Condition	Tissue	Replicate	Batch
S01	Control	Tissue_A	1	B1
S02	Control	Tissue_A	2	B1
S03	Treatment	Tissue_A	1	B2
S04	Treatment	Tissue_A	2	B2
```

Save it as:

```text
sample_metadata.tsv
```

### Import metadata into R

```r
metadata <- read.delim(
  "data/metadata/sample_metadata.tsv",
  stringsAsFactors = FALSE
)
```

### Inspect metadata

```r
head(metadata)

str(metadata)

dim(metadata)

colnames(metadata)
```

### Check duplicate sample identifiers

```r
anyDuplicated(metadata$Sample_ID)
```

A result of `0` indicates no duplicated sample identifiers.

### Check missing values

```r
colSums(is.na(metadata))
```

### Check sample groups

```r
table(metadata$Condition)
```

### Check sample identifiers

```r
metadata$Sample_ID
```

## 8. Matching Metadata to an Expression Matrix

Sample metadata must match the expression matrix.

Suppose the count matrix contains:

```text
Gene_ID    S01    S02    S03    S04
Gene_001    20     25     80     75
Gene_002    50     45     30     28
Gene_003    10     12     40     42
```

The metadata should contain the same sample identifiers.

### Check sample matching in R

```r
sample_ids <- colnames(counts)

metadata_ids <- metadata$Sample_ID

all(sample_ids %in% metadata_ids)
```

### Reorder metadata

```r
metadata <- metadata[
  match(sample_ids, metadata$Sample_ID),
]
```

### Confirm the order

```r
identical(
  colnames(counts),
  metadata$Sample_ID
)
```

The result should be `TRUE`.

### Important consideration

Matching sample identifiers is not enough if the sample labels themselves are incorrect.

Always compare metadata against the original sample sheet or experimental records.

---

# PART III — RECORDING SOFTWARE AND PARAMETERS

## 9. Why Software Versions Matter

Bioinformatics software changes over time.

Different versions may contain:

- Different algorithms.
- Different default parameters.
- Bug fixes.
- New features.
- Changes in file formats.
- Changes in command syntax.

For reproducibility, record the software versions used in an analysis.

## 10. Checking Software Versions in Linux

Examples:

```bash
fastqc --version

multiqc --version

samtools --version

STAR --version

cutadapt --version
```

For Conda:

```bash
conda --version
```

For R:

```bash
R --version
```

## 11. Recording R Package Versions

In R:

```r
packageVersion("DESeq2")

packageVersion("ggplot2")

packageVersion("Seurat")
```

Record the complete session information:

```r
sessionInfo()
```

Save it to a text file:

```r
writeLines(
  capture.output(sessionInfo()),
  "reports/R_session_info.txt"
)
```

This records information about:

- R version.
- Operating system.
- Loaded packages.
- Package versions.
- Locale settings.

### Important consideration

`sessionInfo()` records the current R session.

It does not record every external executable, reference file or command-line parameter used in the complete project.

---

## 12. Recording Command-Line Parameters

Software versions alone are not sufficient.

Record the parameters used for important analysis stages.

For example, an alignment command might include:

```bash
STAR \
  --runThreadN 4 \
  --genomeDir reference/STAR_index \
  --readFilesIn sample_R1.fastq.gz sample_R2.fastq.gz \
  --readFilesCommand zcat \
  --outFileNamePrefix results/alignment/sample_
```

The analysis record should include:

- Aligner name.
- Aligner version.
- Genome assembly.
- Genome index version.
- Number of threads.
- Read input files.
- Alignment parameters.
- Output files.

### Create a parameter record

```text
Analysis stage: Alignment

Software: STAR

Software version: Record actual installed version

Reference genome: Record organism and assembly

Genome index: Record source and version

Input:
sample_R1.fastq.gz
sample_R2.fastq.gz

Threads: 4

Command: Record complete command

Output:
sample_Aligned.sortedByCoord.out.bam
```

Do not use an illustrative software version as though it were the version actually installed.

---

# PART IV — REPRODUCIBLE ANALYSIS SCRIPTS

## 13. What Is Reproducibility?

A reproducible analysis is one in which another researcher can follow the documented workflow using the required inputs, software and settings to reproduce the analysis, within the expected computational and statistical limitations.

Reproducibility requires more than saving the final result.

Important components include:

- Input data.
- Sample metadata.
- Analysis scripts.
- Software versions.
- Parameters.
- Reference files.
- Workflow order.
- Random seeds where relevant.
- Logs.
- Output descriptions.

## 14. Writing Reusable Scripts

Avoid relying on manually executed commands that are not recorded.

Instead, save commands in scripts.

Example:

```bash
#!/bin/bash

set -euo pipefail

PROJECT_DIR="$HOME/Embryo_RNAseq"

INPUT_DIR="$PROJECT_DIR/data/raw"

OUTPUT_DIR="$PROJECT_DIR/results/fastqc"

mkdir -p "$OUTPUT_DIR"

fastqc \
    "$INPUT_DIR"/*.fastq.gz \
    --outdir "$OUTPUT_DIR"
```

Save as:

```text
scripts/01_quality_control.sh
```

Execute:

```bash
bash scripts/01_quality_control.sh
```

### Important consideration

The script assumes that the input directory contains matching FASTQ files and that FastQC is installed and available in the active environment.

For more complex workflows, explicitly validate inputs before processing them.

## 15. Using a Configuration File

Configuration files separate analysis settings from the main script.

Example:

```yaml
project_name: RNAseq_Project

threads: 4

input_directory: data/raw

reference_directory: data/reference

output_directory: results

organism: human

genome_assembly: GRCh38
```

Save as:

```text
config/config.yaml
```

The values are illustrative. Replace them with the actual project settings.

A workflow manager such as Snakemake can read configuration files and use their values when executing analysis rules.

### Benefits

- Settings are easier to inspect.
- Parameters can be changed without rewriting scripts.
- Analysis configurations can be shared.
- Different datasets can use different configuration files.

---

## 16. Setting Random Seeds

Some computational methods involve random sampling or stochastic optimisation.

Examples include:

- UMAP.
- t-SNE.
- Clustering.
- Random sampling.
- Machine-learning algorithms.

In R:

```r
set.seed(123)
```

In Python:

```python
import random
import numpy as np

random.seed(123)

np.random.seed(123)
```

### Important consideration

Setting a random seed improves repeatability for operations that use that random-number generator.

It does not guarantee identical results across different software versions, hardware configurations or parallel computing environments.

Some algorithms use additional random-number generators that must be configured separately.

---

# PART V — VERSION CONTROL USING GIT

## 17. What Is Version Control?

Version control records changes made to files over time.

Git is commonly used to manage:

- Analysis scripts.
- Documentation.
- Configuration files.
- Workflow definitions.
- Project notes.

Git makes it possible to:

- Track changes.
- Compare versions.
- Restore previous versions.
- Collaborate with others.
- Document project development.

## 18. Checking Git Installation

```bash
git --version
```

## 19. Initialising a Repository

Navigate to the project directory:

```bash
cd ~/Embryo_RNAseq
```

Initialise Git:

```bash
git init
```

Check repository status:

```bash
git status
```

## 20. Adding Files

Add a specific script:

```bash
git add scripts/01_quality_control.sh
```

Add documentation:

```bash
git add README.md
```

Check staged changes:

```bash
git status
```

## 21. Creating a Commit

```bash
git commit -m "Add initial RNA-seq quality control workflow"
```

A commit records the staged changes.

### Good commit messages

```text
Add RNA-seq quality control script

Update sample metadata validation

Add differential expression analysis

Document reference genome version

Fix alignment output directory

Add project reproducibility documentation
```

Avoid vague commit messages such as:

```text
Update

Changes

Final

New files
```

## 22. Inspecting Previous Changes

View commit history:

```bash
git log --oneline
```

Inspect modified files:

```bash
git status
```

Compare changes:

```bash
git diff
```

Compare staged changes:

```bash
git diff --cached
```

## 23. Creating a `.gitignore` File

Large sequencing datasets and intermediate files generally should not be committed to a standard Git repository.

Create:

```text
.gitignore
```

Example:

```gitignore
# Raw sequencing data
*.fastq
*.fastq.gz
*.fq
*.fq.gz

# Large alignment files
*.bam
*.bai
*.cram
*.crai

# Temporary files
*.tmp
*.log

# R temporary files
.Rhistory
.RData

# RStudio project-specific state
.Rproj.user/

# System files
.DS_Store
```

### Important consideration

A `.gitignore` file does not remove files that have already been committed.

It also does not replace a backup system.

For large datasets, use appropriate institutional storage or a dedicated data repository.

Never upload identifiable or restricted research data to a public repository without appropriate authorisation.

---

# PART VI — CONDA AND R ENVIRONMENT REPRODUCIBILITY

## 24. Recording a Conda Environment

Activate the environment:

```bash
conda activate bioinfo
```

Export the environment:

```bash
conda env export > environment/environment.yml
```

This records the resolved environment, including package information.

### Export only explicitly requested packages

```bash
conda env export --from-history \
  > environment/environment-from-history.yml
```

This produces a simpler environment description.

### List installed packages

```bash
conda list
```

### Recreate an environment

```bash
conda env create \
  -f environment/environment.yml
```

### Important consideration

A full environment export can contain platform-specific package builds and dependencies.

For long-term reproducibility, record the operating system and architecture as well.

Some workflows also require system libraries or external executables that are not fully captured by a Conda environment file.

## 25. Recording R Dependencies with renv

`renv` records R package dependencies for a project.

### Install renv

```r
install.packages("renv")
```

### Initialise a project environment

```r
renv::init()
```

### Save the current package state

```r
renv::snapshot()
```

This creates or updates:

```text
renv.lock
```

### Restore the recorded environment

```r
renv::restore()
```

### Inspect package status

```r
renv::status()
```

### Important consideration

The lockfile records R package information.

It does not necessarily capture external command-line tools, reference genomes, system libraries or every environmental dependency.

---

# PART VII — QUALITY CONTROL REPORTING

## 26. Why QC Reporting Is Important

Quality control should be documented rather than treated as a step that is performed and then forgotten.

A QC report helps establish:

- Whether the raw data were suitable for analysis.
- Whether preprocessing was appropriate.
- Whether alignment was successful.
- Whether samples showed unusual technical characteristics.
- Whether any samples required further investigation.

## 27. Reporting FastQC and MultiQC Results

A typical workflow:

```bash
mkdir -p results/fastqc

fastqc data/raw/*.fastq.gz \
  --outdir results/fastqc
```

Generate a combined report:

```bash
multiqc results/fastqc \
  --outdir results/multiqc
```

The MultiQC report can help compare samples across several QC modules.

### Suggested QC reporting table

| QC metric | What to document |
|---|---|
| Per-base quality | Overall pattern and unusual regions |
| Adapter content | Presence and extent of adapter signal |
| GC content | Sample distribution and unusual deviations |
| Sequence duplication | Duplication pattern and library context |
| Read length | Expected and observed read lengths |
| Overrepresented sequences | Identified sequences and investigation |
| Read count | Number of reads per sample |

Do not classify a sample as failed solely because one FastQC module reports a warning.

Interpret the complete QC profile in the context of the experiment.

## 28. Reporting Alignment QC

For BAM files:

```bash
samtools flagstat sample.bam
```

Generate additional statistics:

```bash
samtools stats sample.bam > sample_stats.txt
```

Check file integrity:

```bash
samtools quickcheck sample.bam
```

### Suggested alignment report

| Metric | Description |
|---|---|
| Total reads | Number of reads processed |
| Mapped reads | Reads aligned to the reference |
| Unmapped reads | Reads not aligned |
| Uniquely mapped reads | Reads aligned to one genomic location |
| Multimapped reads | Reads aligned to multiple locations |
| Properly paired reads | Paired reads satisfying the aligner's criteria |
| Insert size | Distribution of paired-end fragment sizes |

Not every aligner reports all metrics in the same way.

Use the aligner's documentation when interpreting its summary statistics.

## 29. Reporting RNA-seq QC

Important RNA-seq reporting components include:

- Library size.
- Number of detected genes.
- Count distributions.
- Sample correlation.
- PCA.
- Outlier investigation.
- Batch information.
- Sample metadata consistency.

Example in R:

```r
library(DESeq2)

vsd <- vst(dds, blind = FALSE)

plotPCA(
  vsd,
  intgroup = "Condition"
)
```

Save the plot:

```r
p <- plotPCA(
  vsd,
  intgroup = "Condition"
)

ggsave(
  "results/figures/RNAseq_PCA.png",
  plot = p,
  width = 7,
  height = 5,
  dpi = 300
)
```

### Important consideration

PCA is a diagnostic visualisation.

It does not independently establish sample quality or identify the biological cause of sample separation.

---

# PART VIII — REPORTING DIFFERENTIAL EXPRESSION RESULTS

## 30. Essential Differential Expression Information

A differential expression report should explain:

1. Experimental conditions.
2. Number of biological replicates.
3. Count quantification method.
4. Normalisation method.
5. Statistical method.
6. Model design.
7. Comparison performed.
8. Fold-change interpretation.
9. Multiple-testing correction.
10. Significance criteria.

## 31. Exporting DESeq2 Results

Example:

```r
res <- results(
  dds,
  contrast = c(
    "Condition",
    "Treatment",
    "Control"
  )
)
```

Convert results to a data frame:

```r
res_df <- as.data.frame(res)
```

Add gene identifiers:

```r
res_df$Gene_ID <- rownames(res_df)
```

Export:

```r
write.table(
  res_df,
  file = "results/differential_expression/DESeq2_results.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
```

### Important result columns

| Column | Meaning |
|---|---|
| `baseMean` | Mean normalised count across samples |
| `log2FoldChange` | Estimated log2 fold change |
| `lfcSE` | Standard error of the log2 fold change |
| `stat` | Test statistic |
| `pvalue` | Raw p-value |
| `padj` | Adjusted p-value |

### Important consideration

The direction of the fold change depends on the contrast.

For Treatment versus Control:

- Positive log2 fold change indicates higher estimated expression in Treatment.
- Negative log2 fold change indicates lower estimated expression in Treatment.

Always state the comparison explicitly.

## 32. Creating a Significant Gene Table

Example threshold:

```r
significant_genes <- subset(
  res_df,
  !is.na(padj) & padj < 0.05
)
```

Export:

```r
write.table(
  significant_genes,
  file = "results/differential_expression/significant_genes.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
```

The adjusted p-value threshold is a reporting choice that should be specified before interpretation.

Do not report only significant genes. Retain the complete results table so that non-significant genes and effect estimates remain available.

---

# PART IX — FIGURE AND TABLE PREPARATION

## 33. Principles of Good Scientific Figures

Scientific figures should be:

- Clear.
- Readable.
- Properly labelled.
- Reproducible.
- Scientifically accurate.
- Consistent in formatting.

A figure should communicate the result without requiring the reader to guess what the axes or colours represent.

## 34. Common Bioinformatics Figures

| Analysis | Common visualisation |
|---|---|
| Sequencing QC | Quality plots |
| RNA-seq | PCA plot |
| Differential expression | Volcano plot |
| Expression patterns | Heatmap |
| Gene expression | Boxplot or violin plot |
| Single-cell analysis | UMAP or t-SNE |
| Clustering | Cluster visualisation |
| scATAC-seq | Coverage and accessibility plots |
| DNA methylation | Methylation distribution plots |
| WGCNA | Module-trait heatmap |

## 35. Saving Figures in R

Example:

```r
library(ggplot2)

p <- ggplot(
  data,
  aes(x = Group, y = Expression)
) +
  geom_boxplot() +
  theme_classic() +
  labs(
    title = "Gene Expression by Group",
    x = "Experimental group",
    y = "Expression"
  )
```

Save as PNG:

```r
ggsave(
  "results/figures/gene_expression.png",
  plot = p,
  width = 7,
  height = 5,
  dpi = 300
)
```

Save as PDF:

```r
ggsave(
  "results/figures/gene_expression.pdf",
  plot = p,
  width = 7,
  height = 5
)
```

PDF output is useful for vector graphics when the plotting device and figure contents support vector rendering.

## 36. Figure Legends

Every figure should have a descriptive legend.

A useful legend should explain:

- What is being shown.
- Which samples or groups are included.
- What the axes represent.
- What colours or symbols indicate.
- Which statistical method was used, if applicable.
- What error bars represent, if present.
- The sample size where relevant.

Example structure:

```text
Figure 1. Principal component analysis of RNA-seq samples.

Each point represents one sample. Samples are coloured
according to experimental condition. Principal components
represent major sources of variation in the transformed
expression data.
```

This is a template, not a description of an actual result.

Do not write a legend that claims a pattern or difference that has not been established by the figure.

---

# PART X — WRITING A BIOINFORMATICS METHODS SECTION

## 37. What Is a Methods Section?

A methods section describes how the computational analysis was performed.

It should contain enough information for another researcher to understand the analysis and reproduce its essential steps.

A methods section should not simply list software names.

It should describe how the software was used.

## 38. Common Methods Section Structure

### 38.1 Data acquisition

Record:

- Data source.
- Accession number, where applicable.
- Organism.
- Tissue or cell type.
- Experimental conditions.
- Number of samples.

### 38.2 Quality control

Record:

- FastQC version.
- MultiQC version.
- QC parameters, if customised.
- Criteria used to investigate sample quality.

### 38.3 Read preprocessing

Record:

- Trimming software.
- Software version.
- Adapter information.
- Quality settings.
- Minimum read length.
- Paired-end handling.

### 38.4 Alignment

Record:

- Aligner.
- Version.
- Reference genome.
- Genome assembly.
- Index source.
- Important alignment parameters.

### 38.5 Quantification

Record:

- Counting or quantification software.
- Annotation source.
- Annotation version.
- Gene or transcript quantification level.
- Strand-specific settings.

### 38.6 Statistical analysis

Record:

- Statistical software.
- Package versions.
- Experimental design.
- Normalisation.
- Statistical tests.
- Multiple-testing correction.
- Significance criteria.

### 38.7 Visualisation

Record:

- Software and packages.
- Plotting methods.
- Important parameters.
- Figure output format.

## 39. Example Methods Template

```text
RNA-seq data were subjected to quality control using
FastQC (version: [record version]). Sequencing quality
reports were summarised using MultiQC (version: [record
version]).

Where required, adapter contamination and low-quality
sequence regions were addressed using [software and
version]. Trimming parameters were selected based on
the sequencing protocol and QC findings.

Processed reads were aligned to [organism and genome
assembly] using [aligner and version]. Gene-level
quantification was performed using [software and
version] with the corresponding genome annotation
[annotation source and version].

Differential expression analysis was performed using
[software and version]. The statistical design included
[describe relevant experimental factors and covariates].

P-values were adjusted for multiple testing using
[method]. The criteria used to define significant
differential expression were [state criteria].
```

Replace every bracketed field with verified project information.

Do not leave unverified details in a submitted methods section.

---

# PART XI — PREPARING A FINAL BIOINFORMATICS REPORT

## 40. Recommended Report Structure

A complete bioinformatics report can contain:

1. Title.
2. Abstract or executive summary.
3. Introduction.
4. Objectives.
5. Data description.
6. Materials and software.
7. Methods.
8. Quality control results.
9. Analysis results.
10. Figures and tables.
11. Biological interpretation.
12. Limitations.
13. Conclusion.
14. References.
15. Supplementary information.

## 41. What to Include in Each Section

### Title

Describe the analysis clearly.

Example:

```text
Bulk RNA-seq Analysis of Control and Treatment Samples
```

### Abstract

Summarise:

- Research question.
- Data analysed.
- Main methods.
- Principal findings.
- Main conclusion.

Do not introduce results that are not supported by the analysis.

### Introduction

Explain:

- Biological background.
- Research question.
- Reason for performing the analysis.

### Objectives

State the computational questions.

Example:

- Evaluate sequencing quality.
- Quantify gene expression.
- Identify differentially expressed genes.
- Investigate enriched biological processes.

### Data description

Describe:

- Data source.
- Number of samples.
- Experimental groups.
- Sequencing type.
- Organism.
- Tissue or cell type.

### Methods

Describe the complete computational workflow.

### Results

Present:

- QC findings.
- Alignment statistics.
- Quantification results.
- Statistical results.
- Figures and tables.

### Biological interpretation

Explain what the results may suggest in the context of the research question.

Distinguish association from causation.

### Limitations

Report limitations such as:

- Small sample size.
- Limited biological replication.
- Missing metadata.
- Batch effects.
- Incomplete reference annotation.
- Computational assumptions.
- Limited validation.

### Conclusion

Summarise what the analysis supports without overstating the findings.

---

# PART XII — REPRODUCIBLE REPORTING WITH R MARKDOWN AND QUARTO

## 42. What Are Reproducible Reports?

A reproducible report combines:

- Written explanations.
- Analysis code.
- Tables.
- Figures.
- Computational outputs.

Instead of manually copying figures and results into a document, the report can be generated from the analysis code.

Two common tools are:

- R Markdown.
- Quarto.

## 43. R Markdown

An R Markdown file uses the `.Rmd` extension.

It can contain:

- Markdown text.
- R code chunks.
- R output.
- Figures.
- Tables.

Example:

````markdown
---
title: "RNA-seq Analysis Report"
output: html_document
---

# Introduction

This report describes the RNA-seq analysis workflow.

# Sample Information

```{r}
dim(counts)

head(metadata)
```

# Differential Expression

```{r}
head(res_df)
```
````

Save the file as:

```text
RNAseq_Report.Rmd
```

### Render the report in R

```r
rmarkdown::render("RNAseq_Report.Rmd")
```

The required packages and rendering dependencies must be installed.

## 44. Quarto

Quarto supports reproducible scientific and technical documents.

Example file:

```text
RNAseq_Report.qmd
```

Example content:

````markdown
---
title: "RNA-seq Analysis Report"
format: html
---

# Introduction

This report summarises the RNA-seq analysis.

# Sample Information

```{r}
dim(counts)
```

# Results

```{r}
summary(res_df)
```
````

Render:

```bash
quarto render RNAseq_Report.qmd
```

Documentation:

https://quarto.org/docs/

### Important consideration

A report is reproducible only when its required inputs, dependencies and execution instructions are available.

Saving an R Markdown or Quarto file does not automatically make every external dependency reproducible.

---

# PART XIII — PROJECT README AND HANDOVER

## 45. What Is a README File?

A README file introduces a project and explains how to understand and use it.

It is commonly named:

```text
README.md
```

A README should help another researcher understand:

- What the project does.
- What data it uses.
- How the directories are organised.
- Which software is required.
- How the analysis can be run.
- Where results are stored.
- What limitations apply.

## 46. Example README Structure

```markdown
# RNA-seq Analysis Project

## 1. Project Overview

Briefly describe the research question and analysis.

## 2. Data

Describe the input data and sample metadata.

## 3. Project Structure

Explain the main directories.

## 4. Software Requirements

List software and package versions.

## 5. Workflow

Describe the analysis stages.

## 6. Running the Analysis

Provide the commands needed to execute the workflow.

## 7. Results

Explain where the output files are stored.

## 8. Quality Control

Describe the QC procedures.

## 9. Reproducibility

Explain how software versions and parameters are recorded.

## 10. Limitations

Describe important limitations and assumptions.

## 11. References

List software documentation and relevant publications.
```

## 47. Preparing a Project Handover

A project handover transfers the information required for another researcher to understand and continue the work.

### Handover checklist

- [ ] Project overview prepared.
- [ ] Research question documented.
- [ ] Sample metadata included.
- [ ] Input files identified.
- [ ] Raw data locations documented.
- [ ] Reference genome and annotation versions recorded.
- [ ] Analysis scripts organised.
- [ ] Configuration files included.
- [ ] Software versions recorded.
- [ ] Environment files prepared.
- [ ] Important parameters documented.
- [ ] QC reports saved.
- [ ] Final result tables saved.
- [ ] Figures and legends included.
- [ ] Logs retained.
- [ ] Limitations documented.
- [ ] README updated.
- [ ] Data access permissions checked.

### Important consideration

A handover does not require copying every large intermediate file into a shared folder.

Instead, provide a clear inventory, verified storage locations and instructions for accessing or regenerating the required outputs.

---

# PART XIV — DATA MANAGEMENT AND RESPONSIBLE SHARING

## 48. Protecting Research Data

Bioinformatics projects may contain sensitive or restricted data.

Before sharing files, check:

- Institutional data policies.
- Participant consent conditions.
- Data-use agreements.
- Repository access requirements.
- Personal or identifying information.
- Funding and publication requirements.

Do not upload restricted human sequencing data to a public GitHub repository.

Use approved repositories and access-controlled storage where required.

## 49. Data Integrity and Checksums

Checksums can help verify whether files have changed during transfer or storage.

### Generate an MD5 checksum

```bash
md5sum sample_R1.fastq.gz
```

### Generate a SHA-256 checksum

```bash
sha256sum sample_R1.fastq.gz
```

### Save checksums

```bash
sha256sum data/raw/*.fastq.gz \
  > data/raw/SHA256SUMS.txt
```

### Verify checksums

```bash
sha256sum -c data/raw/SHA256SUMS.txt
```

A successful checksum comparison indicates that the file matches the checksum record.

### Important consideration

Checksums verify file integrity, not biological quality.

A corrupted or poor-quality file can still have a valid checksum if the checksum was generated after the problem occurred.

---

# PART XV — COMMON REPORTING AND REPRODUCIBILITY MISTAKES

## 50. Mistakes to Avoid

### Mistake 1: Reporting software names without versions

Incorrect:

```text
Reads were aligned using STAR.
```

Better:

```text
Reads were aligned using STAR, with the software version
and reference genome assembly recorded.
```

The final report should state the actual verified version.

### Mistake 2: Omitting the reference genome

A genome assembly affects alignment and downstream genomic interpretation.

Always report the organism and assembly.

### Mistake 3: Reporting only significant genes

Keep and provide the complete results table alongside any filtered significant-gene table.

### Mistake 4: Not documenting sample exclusions

If a sample is excluded, record:

- Sample identifier.
- Reason.
- Evidence.
- Stage of exclusion.
- Effect on the analysis.

### Mistake 5: Confusing technical and biological variation

A technical batch effect and a genuine biological difference are not interchangeable.

Investigate both before interpreting sample separation.

### Mistake 6: Overwriting original data

Preserve original inputs and create separate processed outputs.

### Mistake 7: Saving figures without legends

A figure without sufficient explanation may be difficult to interpret independently.

### Mistake 8: Using undocumented manual changes

Record important manual filtering, annotation and parameter decisions.

### Mistake 9: Treating a successful command as proof of correctness

Check output structure, QC and biological plausibility.

### Mistake 10: Claiming complete reproducibility without testing

A workflow should ideally be tested from documented inputs in a clean or recreated environment.

---

# PART XVI — PRACTICAL EXERCISES

## 51. Exercise 1: Build a Project Directory

Create a project directory:

```bash
mkdir -p ~/RNAseq_Project/{data/raw,data/metadata,data/reference,data/processed,scripts,config,results,logs,reports,environment,docs}
```

Inspect the structure:

```bash
find ~/RNAseq_Project -maxdepth 3 -type d
```

Objective:

Understand how to organise a bioinformatics project into logical stages.

## 52. Exercise 2: Create a Sample Metadata File

Create a file:

```bash
nano ~/RNAseq_Project/data/metadata/sample_metadata.tsv
```

Add:

```text
Sample_ID	Condition	Replicate
S01	Control	1
S02	Control	2
S03	Treatment	1
S04	Treatment	2
```

Save the file and inspect it:

```bash
cat ~/RNAseq_Project/data/metadata/sample_metadata.tsv
```

Objective:

Understand how sample metadata are stored and documented.

## 53. Exercise 3: Record Software Versions

Create a version record:

```bash
mkdir -p ~/RNAseq_Project/environment
```

Run:

```bash
{
    echo "FastQC"
    fastqc --version

    echo "MultiQC"
    multiqc --version

    echo "SAMtools"
    samtools --version | head -n 1

    echo "R"
    R --version | head -n 1
} > ~/RNAseq_Project/environment/software_versions.txt
```

This command assumes that these programs are installed and accessible.

Inspect:

```bash
cat ~/RNAseq_Project/environment/software_versions.txt
```

Objective:

Understand how to create a basic software inventory.

## 54. Exercise 4: Create a Git Repository

Navigate to the project:

```bash
cd ~/RNAseq_Project
```

Initialise Git:

```bash
git init
```

Create a README:

```bash
nano README.md
```

Add the project description.

Then:

```bash
git add README.md

git commit -m "Add initial project documentation"
```

Objective:

Understand how project documentation can be tracked using Git.

## 55. Exercise 5: Record R Session Information

Open R and execute:

```r
writeLines(
  capture.output(sessionInfo()),
  "environment/R_session_info.txt"
)
```

Inspect the generated file:

```bash
cat environment/R_session_info.txt
```

Objective:

Understand how to record the R environment used for analysis.

## 56. Exercise 6: Prepare a Project Handover

Prepare a short document containing:

1. Project overview.
2. Research question.
3. Input data description.
4. Sample metadata.
5. Software versions.
6. Workflow description.
7. Important parameters.
8. QC findings.
9. Output locations.
10. Limitations.

Objective:

Practise preparing a project that another researcher can understand and continue.

---

# PART XVII — FINAL SUMMARY

## 57. Key Concepts

| Area | Essential practice |
|---|---|
| Project organisation | Use a consistent directory structure |
| File naming | Use descriptive filenames |
| Metadata | Maintain accurate sample identifiers |
| Software | Record versions |
| Parameters | Preserve complete commands and settings |
| Scripts | Save reusable analysis code |
| Version control | Track changes with Git |
| Environments | Record Conda and R dependencies |
| QC reporting | Preserve QC summaries |
| Statistical reporting | Explain models and thresholds |
| Figures | Use clear labels and legends |
| Methods | Document computational procedures |
| Reproducibility | Preserve inputs, code and settings |
| Handover | Prepare README and project inventory |
| Data management | Respect data access and sharing policies |

## 58. Final Takeaways

A complete bioinformatics project should not depend on the original analyst remembering every command and decision.

It should contain enough documentation for another researcher to understand:

- What was analysed.
- Why the analysis was performed.
- Which data were used.
- How the data were processed.
- Which software and parameters were applied.
- What the results mean.
- What limitations remain.
- How the workflow can be repeated.

**A successful bioinformatics project produces not only results, but also a clear and reproducible record of how those results were obtained.**

---

## 59. Further Documentation

### Project documentation and version control

- Git documentation:
  https://git-scm.com/doc

- GitHub documentation:
  https://docs.github.com/

- GitHub Markdown:
  https://docs.github.com/en/get-started/writing-on-github

### Reproducible R environments

- renv:
  https://rstudio.github.io/renv/

- Bioconductor:
  https://www.bioconductor.org/

### Workflow management

- Snakemake:
  https://snakemake.readthedocs.io/

- Nextflow:
  https://www.nextflow.io/docs/latest/

### Reproducible reports

- R Markdown:
  https://rmarkdown.rstudio.com/

- Quarto:
  https://quarto.org/docs/

### Data management

- NCBI Sequence Read Archive:
  https://www.ncbi.nlm.nih.gov/sra

- European Nucleotide Archive:
  https://www.ebi.ac.uk/ena

- FAIR principles:
  https://www.go-fair.org/fair-principles/
