
# 13. End-to-End Bulk RNA-seq Workflow and Reproducible Analysis

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the complete bulk RNA-seq analysis workflow.
- Identify the inputs and outputs required at each stage.
- Organise a bulk RNA-seq project using a consistent directory structure.
- Understand how quality control, trimming, alignment, quantification and differential expression fit together.
- Track software versions, parameters and reference files.
- Create a reproducible analysis record.
- Identify common workflow failures and troubleshoot them systematically.

---

## 2. Introduction

Bulk RNA-seq analysis involves several connected computational steps.

Each step produces files that become inputs for the next step. An error or inconsistency early in the workflow can affect all downstream results.

A typical bulk RNA-seq workflow includes:

1. Raw sequencing data acquisition.
2. Raw read quality control.
3. Adapter and quality trimming.
4. Post-trimming quality control.
5. Reference genome alignment.
6. Alignment quality control.
7. Gene-level read quantification.
8. Count matrix preparation.
9. Differential gene expression analysis.
10. Biological interpretation and reporting.

The purpose of this chapter is to understand how these steps work together as one complete analysis.

---

## 3. Overview of the complete workflow

```text
Raw sequencing data
        |
        v
FASTQ files
        |
        v
Raw read quality control
(FastQC)
        |
        v
Quality control report
(MultiQC)
        |
        v
Adapter and quality trimming
(Cutadapt / Trimmomatic)
        |
        v
Post-trimming quality control
(FastQC / MultiQC)
        |
        v
Reference genome alignment
(STAR)
        |
        v
Aligned reads
(SAM / BAM)
        |
        v
Alignment processing and QC
(Samtools)
        |
        v
Gene-level read quantification
(featureCounts / HTSeq)
        |
        v
Raw count matrix
        |
        v
Differential expression analysis
(DESeq2)
        |
        v
Differential expression results
        |
        v
Visualisation and biological interpretation
        |
        v
Final report
```

### Important distinction

Different tools perform different functions.

| Tool | Main purpose |
|---|---|
| SRA Toolkit | Download sequencing data from SRA |
| FastQC | Examine raw sequencing read quality |
| MultiQC | Combine quality control reports |
| Cutadapt | Remove adapters and unwanted sequences |
| Trimmomatic | Trim adapters and low-quality bases |
| STAR | Align reads to a reference genome |
| Samtools | Process and examine alignment files |
| featureCounts | Count reads assigned to genomic features |
| HTSeq | Assign reads to genomic features |
| DESeq2 | Perform differential gene expression analysis |

These tools are not interchangeable. Each has a specific role.

---

## 4. Project directory organisation

A well-organised project makes it easier to locate files, reproduce analyses and identify errors.

Create a project directory with separate folders for raw data, processed data, reference files, results and scripts.

### 4.1 Recommended directory structure

```text
Bulk_RNAseq_Project/
│
├── data/
│   ├── raw/
│   │   ├── sample1_R1.fastq.gz
│   │   ├── sample1_R2.fastq.gz
│   │   ├── sample2_R1.fastq.gz
│   │   └── sample2_R2.fastq.gz
│   │
│   └── metadata/
│       └── sample_metadata.csv
│
├── reference/
│   ├── genome.fa
│   ├── annotation.gtf
│   └── STAR_index/
│
├── results/
│   ├── 01_raw_qc/
│   ├── 02_trimmed_reads/
│   ├── 03_trimmed_qc/
│   ├── 04_alignment/
│   ├── 05_alignment_qc/
│   ├── 06_counts/
│   ├── 07_differential_expression/
│   └── 08_visualisation/
│
├── scripts/
│   ├── 01_download_data.sh
│   ├── 02_raw_qc.sh
│   ├── 03_trimming.sh
│   ├── 04_alignment.sh
│   ├── 05_alignment_qc.sh
│   ├── 06_quantification.sh
│   └── 07_deseq2_analysis.R
│
├── logs/
│
├── reports/
│
└── README.md
```

### 4.2 Create the directory structure in Ubuntu

Navigate to the location where you want to store the project.

```bash
mkdir -p ~/Bulk_RNAseq_Project
cd ~/Bulk_RNAseq_Project
```

Create the subdirectories:

```bash
mkdir -p data/raw
mkdir -p data/metadata
mkdir -p reference/STAR_index

mkdir -p results/01_raw_qc
mkdir -p results/02_trimmed_reads
mkdir -p results/03_trimmed_qc
mkdir -p results/04_alignment
mkdir -p results/05_alignment_qc
mkdir -p results/06_counts
mkdir -p results/07_differential_expression
mkdir -p results/08_visualisation

mkdir -p scripts
mkdir -p logs
mkdir -p reports
```

Check the structure:

```bash
tree -L 3
```

If `tree` is not installed:

```bash
sudo apt update
sudo apt install tree
```

Alternatively:

```bash
find . -maxdepth 3 -type d
```

### Why separate raw and processed data?

Raw sequencing data should be preserved.

Never overwrite original FASTQ files during trimming or other processing steps.

Keeping raw data unchanged allows you to:

- Repeat quality control.
- Change trimming parameters.
- Compare alternative analysis methods.
- Investigate unexpected results.
- Reproduce the original analysis.

---

## 5. Sample metadata

Sample metadata describes the biological samples used in the experiment.

It is essential for differential expression analysis.

For example:

| Sample | Condition | Replicate |
|---|---|---|
| Control_1 | Control | 1 |
| Control_2 | Control | 2 |
| Control_3 | Control | 3 |
| Treated_1 | Treated | 1 |
| Treated_2 | Treated | 2 |
| Treated_3 | Treated | 3 |

Create a metadata file:

```bash
nano data/metadata/sample_metadata.csv
```

Enter:

```csv
sample,condition,replicate
Control_1,Control,1
Control_2,Control,2
Control_3,Control,3
Treated_1,Treated,1
Treated_2,Treated,2
Treated_3,Treated,3
```

Save the file.

### Important metadata considerations

- Sample names must match the corresponding count matrix columns.
- Each sample must have the correct biological condition.
- Biological replicates must be identified correctly.
- Batch information should be recorded when applicable.
- Do not confuse technical replicates with biological replicates.

Metadata errors can lead to incorrect differential expression comparisons.

---

## 6. Stage 1: Raw sequencing data acquisition

Raw sequencing reads are commonly stored in FASTQ files.

FASTQ files contain:

- Read identifiers.
- Nucleotide sequences.
- Separator lines.
- Per-base quality scores.

For paired-end sequencing, each sample usually has two FASTQ files:

```text
Sample1_R1.fastq.gz
Sample1_R2.fastq.gz
```

R1 contains forward reads and R2 contains reverse reads.

### Downloading data from SRA

The SRA Toolkit can be used to retrieve public sequencing data.

Example:

```bash
prefetch SRR390728
```

Convert the downloaded SRA file into FASTQ format:

```bash
fasterq-dump SRR390728 \
    --split-files \
    --outdir data/raw
```

Compress the resulting FASTQ files:

```bash
gzip data/raw/*.fastq
```

Check downloaded files:

```bash
ls -lh data/raw/
```

**Note:** `SRR390728` is an example accession. Before using it for a biological comparison, verify its experimental design, organism, sequencing layout and sample information.

---

## 7. Stage 2: Raw read quality control

FastQC examines the quality of sequencing reads.

Run FastQC:

```bash
fastqc data/raw/*.fastq.gz \
    --outdir results/01_raw_qc/
```

Generate a combined report:

```bash
multiqc results/01_raw_qc/ \
    --outdir results/01_raw_qc/
```

### Parameters and modules to examine

| FastQC module | What it examines |
|---|---|
| Basic Statistics | Number of reads and sequence information |
| Per Base Sequence Quality | Quality across read positions |
| Per Sequence Quality Scores | Distribution of read quality |
| Per Base Sequence Content | Nucleotide composition |
| Per Sequence GC Content | GC distribution |
| Per Base N Content | Frequency of undetermined bases |
| Sequence Length Distribution | Read length distribution |
| Sequence Duplication Levels | Duplicate sequence frequency |
| Adapter Content | Presence of adapter sequences |

### Interpretation

A warning or failure does not automatically mean the data must be discarded.

For example:

- High duplication can occur in highly expressed transcripts.
- GC distribution can be influenced by organism and library preparation.
- Per-base sequence content can show biases near the beginning of reads.
- Adapter content may indicate that trimming is needed.

Interpret quality control results in the context of the experiment.

---

## 8. Stage 3: Read trimming

Trimming removes unwanted sequences, including adapters and low-quality bases.

Cutadapt is one commonly used tool.

Example for paired-end reads:

```bash
cutadapt \
    -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
    -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
    -q 20 \
    -m 30 \
    -o results/02_trimmed_reads/sample1_R1_trimmed.fastq.gz \
    -p results/02_trimmed_reads/sample1_R2_trimmed.fastq.gz \
    data/raw/sample1_R1.fastq.gz \
    data/raw/sample1_R2.fastq.gz
```

### Understanding the parameters

| Parameter | Meaning |
|---|---|
| `-a` | Adapter sequence for R1 |
| `-A` | Adapter sequence for R2 |
| `-q 20` | Trim low-quality bases using a Phred quality threshold |
| `-m 30` | Discard reads shorter than 30 bases |
| `-o` | Output file for R1 |
| `-p` | Output file for R2 |

**Important:** Adapter sequences must match the library preparation protocol. Do not copy adapter sequences blindly.

### Preserve trimming reports

Cutadapt provides a summary of:

- Total reads processed.
- Reads with adapters.
- Bases removed.
- Reads retained.
- Reads discarded.

These statistics help assess whether trimming was appropriate.

---

## 9. Stage 4: Post-trimming quality control

After trimming, repeat quality control.

```bash
fastqc results/02_trimmed_reads/*.fastq.gz \
    --outdir results/03_trimmed_qc/
```

Combine reports:

```bash
multiqc results/03_trimmed_qc/ \
    --outdir results/03_trimmed_qc/
```

Compare the raw and trimmed quality reports.

Questions to consider:

1. Has adapter content decreased?
2. Has per-base quality improved?
3. Have reads become excessively short?
4. Were too many reads discarded?
5. Is the remaining data suitable for alignment?

Trimming should improve read quality without unnecessarily removing useful biological information.

---

## 10. Stage 5: Reference genome alignment

Alignment identifies where sequencing reads originate in the reference genome.

STAR is a splice-aware aligner commonly used for RNA-seq.

### Required inputs

- Paired-end or single-end FASTQ files.
- Reference genome.
- STAR genome index.
- Appropriate annotation and genome build information.

### Generate a STAR genome index

```bash
STAR \
    --runMode genomeGenerate \
    --runThreadN 8 \
    --genomeDir reference/STAR_index \
    --genomeFastaFiles reference/genome.fa \
    --sjdbGTFfile reference/annotation.gtf \
    --sjdbOverhang 99
```

The `sjdbOverhang` parameter is generally based on read length minus one.

### Align paired-end reads

```bash
STAR \
    --runThreadN 8 \
    --genomeDir reference/STAR_index \
    --readFilesIn \
        results/02_trimmed_reads/sample1_R1_trimmed.fastq.gz \
        results/02_trimmed_reads/sample1_R2_trimmed.fastq.gz \
    --readFilesCommand zcat \
    --outFileNamePrefix results/04_alignment/sample1_ \
    --outSAMtype BAM SortedByCoordinate
```

### Important STAR outputs

- `Aligned.sortedByCoord.out.bam`
- `Log.final.out`
- `Log.out`
- `SJ.out.tab`

The final log contains alignment statistics.

### Important alignment metrics

| Metric | Interpretation |
|---|---|
| Number of input reads | Total reads supplied to STAR |
| Uniquely mapped reads | Reads mapped to one genomic location |
| Multi-mapped reads | Reads mapped to multiple locations |
| Unmapped reads | Reads that could not be aligned |
| Splice junctions | Junctions detected across introns |

A low mapping rate may indicate problems with:

- Reference genome selection.
- Genome build compatibility.
- Adapter contamination.
- Poor read quality.
- Incorrect organism identification.
- Contamination or sample quality.

---

## 11. Stage 6: Alignment quality control

Samtools is used to examine and process alignment files.

Check BAM file information:

```bash
samtools quickcheck \
    results/04_alignment/sample1_Aligned.sortedByCoord.out.bam
```

View alignment statistics:

```bash
samtools flagstat \
    results/04_alignment/sample1_Aligned.sortedByCoord.out.bam
```

Generate general alignment statistics:

```bash
samtools stats \
    results/04_alignment/sample1_Aligned.sortedByCoord.out.bam \
    > results/05_alignment_qc/sample1_stats.txt
```

Index the BAM file:

```bash
samtools index \
    results/04_alignment/sample1_Aligned.sortedByCoord.out.bam
```

### Why is BAM indexing necessary?

A BAM index allows software to retrieve alignments from specific genomic regions without reading the entire file.

The index is usually stored as:

```text
sample1_Aligned.sortedByCoord.out.bam.bai
```

### Additional checks

- Is the BAM file readable?
- Is the file coordinate-sorted?
- Is the index available?
- Are mapping rates consistent across samples?
- Are there major differences between biological replicates?

---

## 12. Stage 7: Gene-level read quantification

Quantification determines how many sequencing reads are assigned to each gene or genomic feature.

featureCounts is commonly used for this purpose.

Example:

```bash
featureCounts \
    -T 8 \
    -p \
    -t exon \
    -g gene_id \
    -a reference/annotation.gtf \
    -o results/06_counts/gene_counts.txt \
    results/04_alignment/*.bam
```

### Understanding the parameters

| Parameter | Meaning |
|---|---|
| `-T 8` | Use eight threads |
| `-p` | Treat input as paired-end fragments in compatible featureCounts versions |
| `-t exon` | Count reads assigned to exon features |
| `-g gene_id` | Group exon features by gene ID |
| `-a` | Annotation GTF file |
| `-o` | Output count file |

**Important:** featureCounts options for paired-end data can differ between versions. Check the installed version's help documentation and confirm whether fragment counting is enabled correctly. In current versions, options such as `--countReadPairs` may be required for counting fragments rather than individual reads.

### Check the output

The output typically contains:

- Gene identifiers.
- Feature lengths and genomic information.
- Counts for each sample.
- Assignment summary statistics.

The assignment summary helps identify reads that were:

- Assigned successfully.
- Unassigned because of ambiguity.
- Unassigned because they overlapped multiple features.
- Unassigned because they did not overlap annotated features.

---

## 13. Stage 8: Count matrix preparation

Differential expression analysis requires a raw count matrix.

Example:

| Gene | Control_1 | Control_2 | Control_3 | Treated_1 | Treated_2 | Treated_3 |
|---|---:|---:|---:|---:|---:|---:|
| Gene_A | 120 | 135 | 110 | 250 | 270 | 240 |
| Gene_B | 45 | 50 | 42 | 20 | 18 | 25 |
| Gene_C | 0 | 2 | 1 | 4 | 3 | 2 |

These values are illustrative only.

### Important considerations

- Use raw integer counts for DESeq2.
- Do not use TPM or FPKM as input to DESeq2.
- Ensure sample names match metadata.
- Remove annotation columns that are not part of the count matrix.
- Check for missing or duplicated gene identifiers.

### Import the count matrix into R

```r
counts <- read.table(
    "results/06_counts/gene_counts.txt",
    header = TRUE,
    sep = "\t",
    comment.char = "#",
    check.names = FALSE
)

head(counts)
```

The exact columns depend on the quantification tool and its output format. Select only the gene identifier and sample count columns before constructing the count matrix.

---

## 14. Stage 9: Differential gene expression analysis

DESeq2 identifies genes whose expression differs between experimental conditions.

### Load the package

```r
library(DESeq2)
```

### Read count data and metadata

```r
count_data <- read.csv(
    "results/06_counts/count_matrix.csv",
    row.names = 1,
    check.names = FALSE
)

metadata <- read.csv(
    "data/metadata/sample_metadata.csv",
    row.names = 1
)
```

### Check sample matching

```r
all(colnames(count_data) == rownames(metadata))
```

If the result is `FALSE`, inspect sample names and reorder metadata to match the count matrix.

```r
metadata <- metadata[colnames(count_data), , drop = FALSE]

all(colnames(count_data) == rownames(metadata))
```

### Set the reference condition

```r
metadata$condition <- factor(
    metadata$condition,
    levels = c("Control", "Treated")
)
```

### Create the DESeq2 dataset

```r
dds <- DESeqDataSetFromMatrix(
    countData = count_data,
    colData = metadata,
    design = ~ condition
)
```

### Prefilter low-count genes

```r
keep <- rowSums(counts(dds)) >= 10

dds <- dds[keep, ]
```

### Run differential expression analysis

```r
dds <- DESeq(dds)
```

### Extract results

```r
res <- results(
    dds,
    contrast = c("condition", "Treated", "Control")
)
```

### Save the results

```r
res_df <- as.data.frame(res)

write.csv(
    res_df,
    "results/07_differential_expression/DESeq2_results.csv"
)
```

### Important result columns

| Column | Meaning |
|---|---|
| `baseMean` | Mean of normalised counts across samples |
| `log2FoldChange` | Estimated log2 fold change |
| `lfcSE` | Standard error of the log2 fold change |
| `stat` | Wald test statistic |
| `pvalue` | Unadjusted p-value |
| `padj` | Multiple-testing-adjusted p-value |

A commonly used threshold is:

```r
padj < 0.05
```

However, statistical significance should be interpreted together with effect size, biological relevance and experimental design.

---

## 15. Stage 10: Visualisation and interpretation

Visualisation helps assess sample relationships and interpret differential expression results.

Common plots include:

| Plot | Main purpose |
|---|---|
| PCA | Examine overall sample variation |
| Sample distance heatmap | Compare sample similarity |
| MA plot | Examine fold changes across expression levels |
| Volcano plot | Compare statistical significance and effect size |
| Gene expression plot | Examine individual genes |
| Heatmap | Display expression patterns across selected genes |

### Example: PCA plot

```r
vsd <- vst(dds, blind = FALSE)

plotPCA(
    vsd,
    intgroup = "condition"
)
```

### Example: MA plot

```r
plotMA(
    res,
    ylim = c(-5, 5)
)
```

### Example: Identify significant genes

```r
sig_genes <- subset(
    res_df,
    !is.na(padj) & padj < 0.05
)

head(sig_genes)
```

### Interpretation questions

- Do biological replicates cluster together?
- Are there unexpected outlier samples?
- Which genes show the largest expression changes?
- Are the changes statistically significant?
- Do significant genes belong to related biological pathways?
- Are the findings consistent with existing biological knowledge?

Do not interpret a single plot in isolation.

---

## 16. Reproducibility in RNA-seq analysis

Reproducibility means that another researcher can understand and repeat the analysis using the recorded inputs, tools, parameters and workflow.

Important information to record includes:

1. Dataset accession numbers.
2. Sample identifiers.
3. Organism and reference genome build.
4. Genome annotation release.
5. Software names and versions.
6. Analysis parameters.
7. Sample metadata.
8. Scripts used.
9. Output files.
10. Any exclusions or deviations from the planned workflow.

### 16.1 Record software versions

In Ubuntu:

```bash
fastqc --version
multiqc --version
cutadapt --version
STAR --version
samtools --version
featureCounts -v
```

For R:

```r
R.version.string

packageVersion("DESeq2")
packageVersion("ggplot2")
```

### 16.2 Record the computational environment

Save the installed R package information:

```r
write.csv(
    as.data.frame(installed.packages()[, c("Package", "Version")]),
    "reports/R_package_versions.csv",
    row.names = FALSE
)
```

For more complete R project reproducibility, consider using `renv` to record package dependencies.

### 16.3 Record command-line parameters

Do not rely on remembering commands.

Save commands in scripts rather than repeatedly entering them manually.

For example:

```bash
STAR \
    --runThreadN 8 \
    --genomeDir reference/STAR_index \
    --readFilesIn sample_R1.fastq.gz sample_R2.fastq.gz \
    --readFilesCommand zcat \
    --outFileNamePrefix results/sample_
```

This makes the analysis easier to repeat and inspect.

---

## 17. Logging and error tracking

Logs contain information about what happened during an analysis.

They are useful when a command fails or produces unexpected output.

### Save command output and errors

Example:

```bash
fastqc data/raw/*.fastq.gz \
    --outdir results/01_raw_qc/ \
    > logs/fastqc.log 2>&1
```

The `2>&1` redirects error messages into the same log file.

### Save exit status

Immediately after running a command:

```bash
echo $?
```

Interpretation:

- `0` usually indicates successful execution.
- A non-zero value indicates that an error occurred.

### Use `set -euo pipefail` in Bash scripts

At the beginning of a Bash script:

```bash
#!/usr/bin/env bash

set -euo pipefail
```

These settings help scripts stop when commands fail, unset variables are used or a pipeline contains an error.

They do not replace checking output files and logs.

---

## 18. Common workflow problems and troubleshooting

| Problem | Possible cause | What to check |
|---|---|---|
| FastQC cannot open FASTQ | Incorrect file path | Check `ls` and file names |
| Cutadapt produces very few reads | Incorrect adapter or strict trimming | Inspect adapter sequence and trimming report |
| STAR mapping rate is low | Wrong genome build or poor-quality reads | Check reference and QC reports |
| STAR cannot find genome index | Incorrect index path | Check `reference/STAR_index` |
| BAM file cannot be indexed | BAM is not coordinate-sorted or is damaged | Check STAR output and run `samtools quickcheck` |
| featureCounts assigns few reads | Annotation mismatch or incorrect feature settings | Check GTF genome build and summary |
| DESeq2 reports sample mismatch | Count columns and metadata rows differ | Compare and reorder sample names |
| DESeq2 produces many NA values | Low counts, outliers or independent filtering | Examine result columns and diagnostic information |
| PCA separates samples unexpectedly | Batch effects, outliers or sample mix-up | Review metadata and sample QC |
| Analysis runs out of memory | Large data or insufficient resources | Check memory use and computational requirements |

### A useful troubleshooting approach

When an error occurs:

1. Identify the exact command that failed.
2. Read the complete error message.
3. Check whether the input files exist.
4. Check whether the input files are readable.
5. Verify the command syntax.
6. Check software versions and required parameters.
7. Inspect the relevant log.
8. Correct the problem and rerun the affected stage.

Avoid restarting the entire analysis when only one stage needs to be corrected.

---

## 19. Workflow checkpoints

Before moving to the next stage, confirm that the previous stage produced valid outputs.

| Stage | Checkpoint |
|---|---|
| Data acquisition | FASTQ files exist and are readable |
| Raw QC | FastQC reports are generated |
| Trimming | Trimmed FASTQ files exist |
| Post-trimming QC | Quality reports have been reviewed |
| Alignment | STAR BAM and log files exist |
| Alignment QC | BAM passes integrity checks |
| Quantification | Count matrix and assignment summary exist |
| Metadata | Sample identifiers match count columns |
| DESeq2 | Differential expression results are generated |
| Interpretation | Statistical and biological evidence are reviewed |
| Reporting | Methods, parameters and outputs are documented |

A successful command does not automatically mean that the biological result is correct. Each output must be examined.

---

## 20. Final RNA-seq analysis report

A complete bulk RNA-seq report should include the following sections.

### 20.1 Study overview

- Biological question.
- Organism.
- Experimental conditions.
- Number of samples.
- Number of biological replicates.
- Sequencing strategy.

### 20.2 Data acquisition

- Repository or sequencing facility.
- Accession numbers.
- FASTQ file information.
- Paired-end or single-end layout.

### 20.3 Quality control

- Raw read quality.
- Trimming method.
- Post-trimming quality.
- Relevant QC observations.

### 20.4 Alignment

- Reference genome.
- Genome build.
- Annotation version.
- Alignment software and version.
- Mapping statistics.

### 20.5 Quantification

- Counting software.
- Feature type.
- Annotation attributes.
- Read or fragment counting strategy.
- Count matrix information.

### 20.6 Differential expression

- Statistical method.
- Experimental design.
- Contrast.
- Filtering strategy.
- Multiple-testing correction.
- Significance criteria.

### 20.7 Biological interpretation

- Major differentially expressed genes.
- Relevant enriched pathways.
- Candidate gene prioritisation.
- Comparison with previous studies.
- Limitations and validation requirements.

### 20.8 Reproducibility

- Software versions.
- Scripts.
- Parameters.
- Input and output files.
- Reference files.

---

## 21. Important principles to remember

1. Preserve raw sequencing data.
2. Keep sample names consistent throughout the workflow.
3. Use the correct reference genome and annotation.
4. Perform quality control before and after trimming.
5. Do not assume that a high mapping rate guarantees good biological data.
6. Use raw integer counts for standard DESeq2 analysis.
7. Include relevant experimental design variables in the statistical model.
8. Examine biological replicates and potential batch effects.
9. Interpret statistical significance alongside biological relevance.
10. Record software versions and parameters.
11. Keep scripts and results organised.
12. Do not make biological conclusions from computational outputs alone.

---

## 22. Chapter summary

Bulk RNA-seq analysis is a connected workflow that transforms raw sequencing reads into biologically interpretable gene expression results.

The major stages are:

- Data acquisition.
- Raw read quality control.
- Adapter and quality trimming.
- Reference genome alignment.
- Alignment quality control.
- Gene-level quantification.
- Count matrix preparation.
- Differential expression analysis.
- Visualisation.
- Biological interpretation.
- Reproducible reporting.

A reliable RNA-seq analysis depends not only on selecting appropriate tools but also on maintaining consistent sample information, using compatible reference files, checking intermediate outputs and documenting every important analytical decision.

The objective is to produce results that are statistically sound, biologically meaningful and reproducible.

---

## 23. Further reading and documentation

- [FastQC documentation](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [MultiQC documentation](https://multiqc.info/)
- [Cutadapt documentation](https://cutadapt.readthedocs.io/)
- [STAR GitHub repository](https://github.com/alexdobin/STAR)
- [Samtools documentation](https://www.htslib.org/doc/samtools.html)
- [Subread and featureCounts documentation](https://subread.sourceforge.net/)
- [DESeq2 Bioconductor documentation](https://bioconductor.org/packages/DESeq2/)
- [Bioconductor workflow guidelines](https://www.bioconductor.org/help/workflows/)

---

## 24. Completion checklist

- [ ] Understand the complete bulk RNA-seq workflow.
- [ ] Create a structured project directory.
- [ ] Understand the role of sample metadata.
- [ ] Identify the inputs and outputs of each analysis stage.
- [ ] Understand how QC, trimming, alignment and quantification connect.
- [ ] Understand how the count matrix is prepared.
- [ ] Understand how DESeq2 fits into the workflow.
- [ ] Record software versions and parameters.
- [ ] Understand basic logging and troubleshooting.
- [ ] Know what information belongs in a final RNA-seq report.
