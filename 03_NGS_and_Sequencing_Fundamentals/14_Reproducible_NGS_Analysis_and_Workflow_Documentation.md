
# 14. Reproducible NGS Analysis, Workflow Documentation and Reporting

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain reproducibility in bioinformatics.
- Understand why software versions, input data, reference genomes and analysis parameters must be recorded.
- Organise an NGS project using a structured directory system.
- Maintain sample metadata and analysis records.
- Record software versions and command-line parameters.
- Understand the purpose of workflow management systems.
- Recognise the importance of quality-control checkpoints.
- Document an NGS workflow so that another researcher can understand and repeat it.
- Prepare a basic analysis report.

---

## 2. What is reproducible bioinformatics?

Bioinformatics analysis involves multiple computational steps, software tools, reference datasets and statistical methods.

For example, a bulk RNA-seq analysis may involve:

1. Downloading sequencing data.
2. Checking raw read quality.
3. Trimming low-quality reads.
4. Aligning reads to a reference genome.
5. Processing alignment files.
6. Quantifying gene expression.
7. Normalising count data.
8. Identifying differentially expressed genes.
9. Visualising and interpreting the results.

If these steps are not documented, repeating the analysis later can become difficult.

**Reproducible bioinformatics** means that an analysis is documented sufficiently well that the same workflow can be repeated using the same input data, software versions, parameters and computational environment.

The objective is not simply to obtain a result. It is to preserve the information needed to understand how that result was generated.

### 2.1 Why reproducibility matters

Reproducibility is important because:

- Software updates can change analytical behaviour.
- Different parameter settings can produce different results.
- Reference genome and annotation versions can affect read alignment and gene quantification.
- Sample metadata errors can lead to incorrect biological comparisons.
- Randomised algorithms may produce different results if random seeds are not controlled.
- Poor documentation makes troubleshooting and collaboration difficult.

For example, two researchers may analyse the same FASTQ files but obtain different gene counts because they used different genome assemblies or gene annotations.

Therefore, the complete analysis history must be recorded.

---

## 3. The main components of a reproducible NGS analysis

A reproducible analysis should preserve five important components.

| Component | Information to record |
|---|---|
| Input data | FASTQ files, sample identifiers, accession numbers and metadata |
| Reference resources | Genome assembly, annotation release and index versions |
| Software environment | Software names, versions, packages and dependencies |
| Analysis parameters | Commands, thresholds, options and statistical settings |
| Results and provenance | Output files, QC reports, logs and workflow records |

### 3.1 Input data

Record the origin and identity of the sequencing data.

Examples:

- FASTQ file names.
- Sample identifiers.
- SRA accession numbers.
- GEO accession numbers.
- ENA study or sample identifiers.
- Sequencing platform.
- Single-end or paired-end sequencing.
- Experimental conditions.
- Biological replicate information.

Example:

| Sample ID | Condition | Replicate | Read type |
|---|---|---|---|
| Control_1 | Control | 1 | Paired-end |
| Control_2 | Control | 2 | Paired-end |
| Control_3 | Control | 3 | Paired-end |
| Treated_1 | Treatment | 1 | Paired-end |
| Treated_2 | Treatment | 2 | Paired-end |
| Treated_3 | Treatment | 3 | Paired-end |

The sample identifiers must be consistent across the FASTQ files, metadata, count matrix and downstream analysis.

### 3.2 Reference resources

Reference resources are essential for many NGS workflows.

For example, RNA-seq alignment and gene quantification may require:

- Reference genome in FASTA format.
- Gene annotation in GTF or GFF format.
- Alignment index.
- Transcriptome reference, when required by the selected method.

Record:

- Organism and species.
- Genome assembly.
- Reference source.
- Annotation release.
- Index-generation software and version.
- Download date or release identifier.

Example:

```text
Organism: Homo sapiens
Genome assembly: GRCh38
Reference source: Ensembl
Annotation format: GTF
Annotation release: Record the exact release used
```

**Important:** The genome FASTA and gene annotation must be compatible. Do not combine reference files from incompatible assemblies or sources without checking their compatibility.

For example, chromosome naming conventions may differ between reference resources:

```text
1
2
3
```

and:

```text
chr1
chr2
chr3
```

These naming differences can cause problems during alignment or gene quantification.

---

## 4. Organising an NGS project directory

A clear directory structure makes large sequencing projects easier to manage.

One possible project structure is:

```text
RNAseq_Project/
│
├── README.md
│
├── metadata/
│   └── sample_metadata.csv
│
├── raw_data/
│   ├── Control_1_R1.fastq.gz
│   ├── Control_1_R2.fastq.gz
│   ├── Control_2_R1.fastq.gz
│   └── Control_2_R2.fastq.gz
│
├── reference/
│   ├── genome.fa
│   ├── annotation.gtf
│   └── genome_index/
│
├── results/
│   ├── fastqc/
│   ├── trimmed_reads/
│   ├── alignment/
│   ├── quantification/
│   ├── differential_expression/
│   └── figures/
│
├── scripts/
│   ├── 01_quality_control.sh
│   ├── 02_trimming.sh
│   ├── 03_alignment.sh
│   ├── 04_quantification.sh
│   └── 05_differential_expression.R
│
├── logs/
│
└── reports/
```

The directory structure can be modified according to the experiment and analysis tools.

### 4.1 Purpose of each directory

| Directory | Purpose |
|---|---|
| `metadata/` | Sample information and experimental design |
| `raw_data/` | Original sequencing files |
| `reference/` | Genome, annotation and reference indices |
| `results/` | Generated analysis outputs |
| `scripts/` | Commands and analysis scripts |
| `logs/` | Execution records and error messages |
| `reports/` | QC summaries and final reports |

### 4.2 Create the directory structure in Ubuntu

Navigate to the location where you want to create the project.

```bash
mkdir -p RNAseq_Project
cd RNAseq_Project
```

Create the required directories:

```bash
mkdir -p metadata
mkdir -p raw_data
mkdir -p reference
mkdir -p results/fastqc
mkdir -p results/trimmed_reads
mkdir -p results/alignment
mkdir -p results/quantification
mkdir -p results/differential_expression
mkdir -p results/figures
mkdir -p scripts
mkdir -p logs
mkdir -p reports
```

Check the directory structure:

```bash
find . -maxdepth 3 -type d
```

The `-maxdepth 3` option limits how many directory levels are displayed.

---

## 5. Sample metadata management

Sample metadata describes the biological and technical characteristics of each sequencing sample.

It is usually stored in a CSV or TSV file.

Example: `sample_metadata.csv`

```csv
sample_id,condition,replicate,read_type
Control_1,Control,1,Paired-end
Control_2,Control,2,Paired-end
Control_3,Control,3,Paired-end
Treated_1,Treatment,1,Paired-end
Treated_2,Treatment,2,Paired-end
Treated_3,Treatment,3,Paired-end
```

### 5.1 Why is metadata important?

Metadata helps to:

- Identify each sample.
- Distinguish experimental groups.
- Identify biological replicates.
- Record technical characteristics.
- Build the statistical design for differential expression.
- Detect possible batch effects.
- Connect sequencing files with biological information.

For example, a differential expression analysis requires the researcher to know which samples belong to the control and treatment groups.

Incorrect sample labels can lead to incorrect biological conclusions even if the computational steps are technically correct.

### 5.2 Metadata quality checks

Before analysis, check that:

- Every sample has a unique identifier.
- All required samples are included.
- Sample names match the sequencing files.
- Condition labels are consistent.
- Replicate information is correct.
- Missing values are identified.
- Batch information is recorded when applicable.

Example:

```text
Control
control
CONTROL
```

These may represent the same biological condition, but inconsistent labels can create unnecessary problems in analysis scripts.

Use a consistent naming convention:

```text
Control
Treatment
```

### 5.3 Import metadata in R

```r
metadata <- read.csv(
  "metadata/sample_metadata.csv",
  stringsAsFactors = FALSE
)

head(metadata)
```

Check the dimensions:

```r
dim(metadata)
```

Check the column names:

```r
colnames(metadata)
```

Check the number of samples in each condition:

```r
table(metadata$condition)
```

Check whether sample identifiers are duplicated:

```r
anyDuplicated(metadata$sample_id)
```

A result of `0` means there are no duplicated sample identifiers.

---

## 6. Recording software versions

Bioinformatics tools are regularly updated.

Different versions of the same software may contain changes in algorithms, default parameters, bug fixes or output formats.

Therefore, record the software versions used in an analysis.

Examples of NGS tools include:

| Tool | Purpose |
|---|---|
| FastQC | Raw sequencing quality control |
| Cutadapt | Adapter and quality trimming |
| Trimmomatic | Read trimming |
| STAR | Read alignment |
| HISAT2 | Read alignment |
| SAMtools | Alignment file processing |
| featureCounts | Gene-level quantification |
| DESeq2 | Differential expression analysis |
| edgeR | Differential expression analysis |
| MultiQC | Aggregated quality-control reporting |

### 6.1 Check software versions in Ubuntu

Examples:

```bash
fastqc --version
```

```bash
cutadapt --version
```

```bash
STAR --version
```

```bash
samtools --version
```

```bash
featureCounts -v
```

Some tools use different commands to display their version. Check the tool's documentation if the example command does not work.

### 6.2 Record R and package versions

Open R or RStudio.

Check the R version:

```r
R.version.string
```

Check the DESeq2 version:

```r
packageVersion("DESeq2")
```

Check the ggplot2 version:

```r
packageVersion("ggplot2")
```

Check installed Bioconductor version:

```r
BiocManager::version()
```

### 6.3 Save the R session information

At the end of an R analysis, use:

```r
sessionInfo()
```

This records:

- R version.
- Operating system information.
- Attached packages.
- Loaded packages.
- Package versions.

Save the information to a text file:

```r
writeLines(
  capture.output(sessionInfo()),
  "reports/session_info.txt"
)
```

This is useful when sharing an analysis or troubleshooting differences between computational environments.

---

## 7. Recording commands and parameters

Recording software versions alone is not sufficient.

The parameters used during analysis must also be documented.

For example, read trimming may depend on:

- Adapter sequences.
- Quality thresholds.
- Minimum read length.
- Paired-end or single-end settings.

Alignment may depend on:

- Reference genome.
- Number of threads.
- Mapping options.
- Multimapping settings.
- Alignment mode.

Differential expression may depend on:

- Experimental design.
- Reference level.
- Contrast.
- Low-count filtering.
- Statistical method.
- Significance threshold.

### 7.1 Save commands in scripts

Instead of manually typing every command without keeping a record, store commands in script files.

Example:

`01_quality_control.sh`

```bash
#!/bin/bash

# Quality control of raw sequencing reads

fastqc \
  raw_data/Control_1_R1.fastq.gz \
  raw_data/Control_1_R2.fastq.gz \
  --outdir results/fastqc/
```

The script can be executed using:

```bash
bash scripts/01_quality_control.sh
```

This makes it easier to review and repeat the command.

### 7.2 Record command-line output

For commands that generate useful terminal output, you can save the output using redirection.

Example:

```bash
fastqc --version > logs/fastqc_version.txt
```

To save both standard output and error messages from a command:

```bash
some_command > logs/command_output.log 2>&1
```

Replace `some_command` with the actual command being executed.

The `2>&1` part sends error output to the same log file as standard output.

### 7.3 Keep original commands and parameters

Do not record only the final command if it was modified several times during troubleshooting.

Keep the final successful command and document any important parameter changes.

For example:

```text
Tool: Cutadapt
Purpose: Adapter trimming
Input: Paired-end FASTQ files
Output: Trimmed paired-end FASTQ files
Adapter sequence: Record the exact sequence
Quality threshold: Record the value used
Minimum length: Record the value used
Software version: Record the installed version
```

---

## 8. Quality-control checkpoints throughout an NGS workflow

Quality control should not be performed only at the beginning of an analysis.

Different stages require different checks.

| Workflow stage | Quality-control check |
|---|---|
| Raw FASTQ files | Read quality, adapter content, sequence duplication |
| After trimming | Remaining read quality and read retention |
| Alignment | Mapping rate, uniquely mapped reads and alignment statistics |
| BAM processing | File integrity, sorting and indexing |
| Gene quantification | Assigned reads and unassigned reads |
| Count matrix | Sample consistency, missing values and low-count genes |
| Normalisation | Library size and sample distribution |
| Differential expression | Design, dispersion, adjusted p-values and diagnostic plots |
| Final reporting | Consistency of results, figures and conclusions |

### 8.1 Raw read quality

FastQC can identify potential sequencing quality problems.

Important modules include:

- Per base sequence quality.
- Per sequence quality scores.
- Per base sequence content.
- GC content.
- Sequence duplication levels.
- Adapter content.
- Overrepresented sequences.

A warning or failure in a FastQC module does not automatically mean that the data must be discarded.

Interpret the results in the context of the sequencing experiment.

### 8.2 Alignment quality

After alignment, examine:

- Total reads.
- Mapped reads.
- Uniquely mapped reads.
- Multimapped reads.
- Unmapped reads.
- Mapping quality.
- Potential contamination.

Low mapping rates may indicate:

- Poor read quality.
- Incorrect reference genome.
- Incorrect species reference.
- Contamination.
- Sample or library preparation problems.
- Incompatible reference files.

### 8.3 Quantification quality

After gene-level quantification, inspect:

- Total assigned reads.
- Unassigned reads.
- Number of detected genes.
- Sample library sizes.
- Differences between samples.

A large difference in assigned reads between samples should be investigated before downstream analysis.

### 8.4 Differential expression quality

Before interpreting differential expression results, check:

- Whether the experimental design is correct.
- Whether biological replicates are represented properly.
- Whether samples cluster according to expected biological patterns.
- Whether outlier samples are present.
- Whether dispersion estimates are reasonable.
- Whether multiple testing correction was applied.

A statistically significant result does not automatically establish biological importance.

---

## 9. Workflow management systems

An NGS analysis may involve dozens or hundreds of commands.

Running each command manually can become difficult when:

- Many samples are involved.
- The same analysis must be repeated.
- Several tools depend on previous outputs.
- The workflow needs to run on different computers.
- Errors must be traced to a particular step.

Workflow management systems help organise and automate these computational steps.

Common workflow management systems include:

| Workflow manager | Description |
|---|---|
| Nextflow | Builds portable and scalable computational workflows |
| Snakemake | Defines workflows using rules and input-output dependencies |
| WDL | Workflow Description Language used to describe computational pipelines |
| CWL | Common Workflow Language for describing portable workflows |

### 9.1 What does a workflow manager do?

A workflow manager can:

- Define the order of analysis steps.
- Identify dependencies between tasks.
- Execute tasks when their inputs are available.
- Manage computational resources.
- Support parallel processing.
- Record execution information.
- Help restart workflows after failures.
- Support execution across different computing environments.

### 9.2 Example of a simple NGS workflow

```text
FASTQ files
     |
     v
Raw read QC
     |
     v
Read trimming
     |
     v
Post-trimming QC
     |
     v
Read alignment
     |
     v
BAM processing
     |
     v
Gene quantification
     |
     v
Count matrix
     |
     v
Normalisation
     |
     v
Differential expression
     |
     v
Visualisation and reporting
```

Each step depends on the output of the previous step.

For example, read alignment requires the FASTQ files and a suitable reference genome.

Gene quantification requires an appropriate alignment or transcript quantification output, depending on the selected method.

### 9.3 Example: Nextflow

Nextflow is a workflow management system commonly used for bioinformatics pipelines.

It supports portable workflows and can work with different execution environments.

A simplified example of running an established RNA-seq workflow is:

```bash
nextflow run nf-core/rnaseq \
  -profile docker \
  -r <pipeline_version> \
  --input samplesheet.csv \
  --outdir results/
```

This is an illustrative command, not a complete ready-to-run analysis.

Before executing it:

1. Install Nextflow.
2. Configure a supported container runtime.
3. Prepare the required sample sheet.
4. Obtain compatible reference resources.
5. Read the documentation for the selected pipeline version.
6. Check all required parameters.
7. Test the workflow on a small dataset.

The `-r` option specifies a pipeline release. Recording the release helps identify exactly which pipeline version was used.

Do not copy a pipeline command without checking the current documentation and required inputs.

---

## 10. Computational environments and dependency management

A computational environment contains the software and libraries required to run an analysis.

For example, an R-based bioinformatics workflow may require:

- R.
- Bioconductor.
- DESeq2.
- edgeR.
- ggplot2.
- pheatmap.

A command-line NGS workflow may require:

- FastQC.
- Cutadapt.
- STAR.
- SAMtools.
- featureCounts.

Installing or updating packages can sometimes change the computational environment.

### 10.1 Why environment management matters

Suppose an analysis was performed using one version of DESeq2.

Several months later, the package is updated.

If the analysis is repeated using the new version, the results or behaviour may differ.

Recording the environment helps identify the software used during the original analysis.

### 10.2 Common environment management approaches

**Conda**

Conda manages software packages and environments.

Example:

```bash
conda create -n rnaseq_env python=3.11
```

Activate the environment:

```bash
conda activate rnaseq_env
```

List installed packages:

```bash
conda list
```

Export the environment:

```bash
conda env export > environment.yml
```

The exported file records the environment configuration. For long-term reproducibility, consider using an environment lock file or explicitly pinned package versions.

**Containers**

Docker and Apptainer can package software and dependencies into a controlled computational environment.

This helps reduce differences between systems.

Containers do not automatically guarantee complete reproducibility: input data, reference resources, parameters and pipeline versions must still be recorded.

### 10.3 Avoid unnecessary software updates during an analysis

Before updating an environment:

1. Record the current software versions.
2. Preserve the original scripts.
3. Save the current environment configuration.
4. Test updates separately.
5. Document any changes that affect the analysis.

---

## 11. Data provenance

**Data provenance** is the record of where data came from and how it was processed.

It describes the history of a dataset from its original source to its final output.

For example:

```text
SRA accession
      |
      v
FASTQ files
      |
      v
FastQC report
      |
      v
Trimmed FASTQ files
      |
      v
Aligned BAM files
      |
      v
Gene count matrix
      |
      v
Differential expression results
      |
      v
Final figures and report
```

At each stage, record:

- Input file names.
- Output file names.
- Software used.
- Software version.
- Parameters.
- Date of execution.
- Relevant QC results.
- Any errors or deviations from the planned workflow.

### 11.1 File checksums

A checksum is a value calculated from a file's contents.

It can be used to check whether a file has changed or whether a downloaded file matches an expected checksum.

For example, calculate a SHA-256 checksum:

```bash
sha256sum raw_data/Control_1_R1.fastq.gz
```

Save checksums for multiple files:

```bash
sha256sum raw_data/*.fastq.gz > logs/raw_data_checksums.txt
```

Verify the files later:

```bash
sha256sum -c logs/raw_data_checksums.txt
```

A successful verification indicates that the file contents match the recorded checksums.

Checksums do not replace data backups. They help detect changes or file corruption.

---

## 12. Version control with Git

Git is a version control system used to track changes in files.

It is particularly useful for:

- Analysis scripts.
- Workflow definitions.
- Documentation.
- Configuration files.
- Sample sheets containing non-sensitive metadata.
- README files.

Git allows researchers to identify what changed, when it changed and which version of a script was used.

### 12.1 Initialise a Git repository

Inside the project directory:

```bash
git init
```

Check the repository status:

```bash
git status
```

Add selected files:

```bash
git add scripts/
git add README.md
```

Commit the changes:

```bash
git commit -m "Add initial RNA-seq workflow documentation"
```

### 12.2 Check commit history

```bash
git log --oneline
```

This displays the recorded commits.

### 12.3 What should not be committed?

Avoid committing large raw sequencing files or confidential data to a public GitHub repository.

Do not upload:

- Human genomic data that is not authorised for public release.
- Personally identifiable information.
- Patient metadata that could reveal identities.
- Large raw FASTQ or BAM files unless there is a suitable approved data repository.
- Passwords, access tokens or private credentials.

Instead, document public accession numbers and provide instructions for obtaining authorised data.

For sensitive human genomic datasets, follow the relevant consent, institutional and controlled-access requirements.

---

## 13. Preparing an NGS analysis report

A scientific report should explain what was analysed, how it was analysed and what was found.

A useful report structure is:

### 13.1 Project title

Give the analysis a clear and descriptive title.

Example:

```text
Bulk RNA-seq Analysis of Control and Treatment Samples
```

### 13.2 Research question

State the biological question being investigated.

Example:

```text
Which genes show altered expression between the control
and treatment groups?
```

### 13.3 Dataset information

Record:

- Organism.
- Number of samples.
- Experimental groups.
- Biological replicates.
- Sequencing platform.
- Read type.
- Data accession numbers, if applicable.

### 13.4 Methods

Describe the analysis steps.

Example:

```text
1. Raw sequencing quality was assessed using FastQC.
2. Adapter and low-quality sequences were removed.
3. Reads were aligned to the selected reference genome.
4. Gene-level read counts were generated.
5. Count data were analysed using DESeq2.
6. Differential expression results were visualised.
```

Include the exact software versions, parameters and reference resources in the full methods record.

### 13.5 Quality-control results

Include relevant QC information, such as:

- Raw read quality.
- Post-trimming quality.
- Mapping rates.
- Assigned read percentages.
- Sample-level library sizes.
- PCA or other sample-level diagnostic plots.

### 13.6 Statistical analysis

Document:

- Statistical software.
- Experimental design.
- Model formula.
- Reference condition.
- Contrast.
- Fold-change threshold, if used.
- Multiple testing correction.
- Significance threshold.

For example:

```text
Differential expression was analysed using DESeq2.

The comparison was Treatment versus Control.

Adjusted p-values were used to account for multiple testing.
```

### 13.7 Results

Present the main findings using appropriate tables and figures.

Examples:

- PCA plot.
- MA plot.
- Volcano plot.
- Heatmap.
- Table of differentially expressed genes.
- Table of enriched pathways, if pathway analysis was performed.

### 13.8 Interpretation

Explain what the results mean biologically.

Do not simply list significant genes.

Consider:

- Which genes increased or decreased?
- Are the changes biologically plausible?
- Are the findings consistent with the experimental design?
- Are there possible technical or biological confounders?
- What are the limitations of the analysis?

### 13.9 Limitations

Examples of limitations include:

- Small sample size.
- Limited biological replication.
- Batch effects.
- Low sequencing depth.
- Incomplete reference annotation.
- Potential contamination.
- Limited ability to infer causality from expression differences alone.

---

## 14. Practical example: documenting an RNA-seq analysis

Consider a hypothetical experiment with three control samples and three treatment samples.

The objective is to identify genes that are differentially expressed between the two conditions.

### Step 1. Record the dataset

```text
Project: RNA-seq treatment comparison
Organism: Homo sapiens
Samples: 6
Control samples: 3
Treatment samples: 3
Sequencing: Paired-end
Data source: Record accession or file source
```

### Step 2. Record the reference

```text
Genome assembly: Record the exact assembly
Reference source: Record Ensembl or GENCODE
Annotation: Record the exact GTF release
Index: Record the index-generation tool and version
```

### Step 3. Record software versions

Example record:

```text
FastQC: Record installed version
Cutadapt: Record installed version
STAR: Record installed version
SAMtools: Record installed version
featureCounts: Record installed version
R: Record installed version
DESeq2: Record installed version
```

Replace each entry with the actual version used in the analysis.

### Step 4. Preserve the analysis scripts

Keep the scripts in the `scripts/` directory.

Example:

```text
scripts/
├── 01_quality_control.sh
├── 02_trimming.sh
├── 03_alignment.sh
├── 04_quantification.sh
└── 05_differential_expression.R
```

### Step 5. Save quality-control reports

Store the FastQC reports in:

```text
results/fastqc/
```

Store alignment statistics in:

```text
results/alignment/
```

Store quantification summaries in:

```text
results/quantification/
```

### Step 6. Save differential expression results

Store the DESeq2 result tables and figures in:

```text
results/differential_expression/
results/figures/
```

### Step 7. Save the computational environment

For an R-based analysis:

```r
writeLines(
  capture.output(sessionInfo()),
  "reports/session_info.txt"
)
```

For a Conda-based environment:

```bash
conda env export > environment.yml
```

### Step 8. Prepare the final report

Create a report containing:

- Research question.
- Dataset description.
- Sample metadata.
- Reference genome and annotation.
- Software versions.
- Analysis parameters.
- QC results.
- Differential expression results.
- Figures.
- Biological interpretation.
- Limitations.

This creates a documented record of the analysis rather than a collection of unexplained output files.

---

## 15. Common reproducibility mistakes

| Mistake | Why it is a problem | Better practice |
|---|---|---|
| Not recording software versions | Results may be difficult to reproduce | Save version information |
| Using incompatible genome and annotation files | Can cause alignment or counting errors | Check reference compatibility |
| Overwriting raw data | Original input cannot be recovered easily | Preserve original files |
| Not maintaining sample metadata | Samples may be assigned to incorrect groups | Maintain a verified metadata file |
| Not recording parameters | The exact analysis cannot be reconstructed | Save scripts and configuration files |
| Ignoring QC reports | Technical problems may remain undetected | Inspect QC at each relevant stage |
| Saving only final figures | Intermediate processing cannot be reviewed | Preserve important intermediate outputs |
| Uploading confidential data to public GitHub | Can expose sensitive information | Use approved controlled-access storage |
| Updating software without recording changes | Later results may differ | Version and document the environment |
| Treating a significant p-value as biological proof | Statistical significance does not establish causality | Interpret results in biological context |

---

## 16. Best practices for reproducible NGS analysis

1. Preserve original sequencing data.
2. Maintain a consistent project directory structure.
3. Use unique sample identifiers.
4. Keep sample metadata accurate and complete.
5. Record the genome assembly and annotation release.
6. Record software versions and important parameters.
7. Store commands in scripts rather than relying only on terminal history.
8. Keep logs and quality-control reports.
9. Check intermediate outputs before proceeding.
10. Use Git to track changes in scripts and documentation.
11. Use environment management or containers when appropriate.
12. Record random seeds for stochastic methods where supported.
13. Keep confidential data out of public repositories.
14. Document deviations from the original workflow.
15. Make the final report understandable to another researcher.

---

## 17. Key takeaways

- Reproducibility is an essential part of computational biology.
- An NGS result depends on the input data, reference resources, software, parameters and computational environment.
- A structured project directory makes analysis easier to manage.
- Sample metadata must be accurate and consistent.
- Software versions and analysis parameters should be recorded.
- Quality control is necessary at multiple stages of the workflow.
- Workflow managers such as Nextflow and Snakemake help automate complex analyses.
- Git provides a record of changes to scripts and documentation.
- Data provenance helps trace how raw sequencing data became the final results.
- A complete scientific report should describe both the computational methods and biological interpretation.

---

## 18. Further reading and documentation

1. [Nextflow documentation](https://www.nextflow.io/docs/latest/index.html)
2. [Snakemake documentation](https://snakemake.readthedocs.io/)
3. [nf-core RNA-seq pipeline](https://nf-co.re/rnaseq/)
4. [Git documentation](https://git-scm.com/doc)
5. [Conda documentation](https://docs.conda.io/)
6. [MultiQC documentation](https://docs.seqera.io/multiqc/)
7. [Reproducible, scalable, and shareable analysis pipelines with bioinformatics workflow managers](https://doi.org/10.1038/s41592-021-01254-9)

---

**End of Chapter 14**
