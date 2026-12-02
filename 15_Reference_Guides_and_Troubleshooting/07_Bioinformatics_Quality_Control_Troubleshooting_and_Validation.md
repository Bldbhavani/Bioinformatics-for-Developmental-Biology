
# Chapter 07 — Bioinformatics Quality Control, Troubleshooting and Validation

## 1. Introduction

Bioinformatics analysis involves multiple computational steps, and errors can occur at any stage.

Examples include:

- Poor sequencing quality.
- Adapter contamination.
- Incorrect sample identification.
- Incomplete reference genome files.
- Alignment failures.
- Incorrect sample metadata.
- Software compatibility problems.
- Unexpected gene expression results.
- Incorrect interpretation of statistical outputs.

Quality control (QC), troubleshooting and validation help identify these problems before they affect downstream analysis.

This chapter introduces practical approaches for:

1. Checking input data.
2. Evaluating sequencing quality.
3. Inspecting intermediate files.
4. Identifying computational errors.
5. Validating analysis outputs.
6. Checking sample consistency.
7. Investigating unexpected biological results.
8. Documenting quality-control decisions.

---

# PART I — QUALITY CONTROL FUNDAMENTALS

## 2. What Is Quality Control?

Quality control is the process of evaluating whether data and computational outputs meet predefined quality requirements.

In bioinformatics, QC can be performed at several stages.

| Stage | Example QC activity |
|---|---|
| Raw data | Check FASTQ integrity |
| Sequencing | Examine read quality |
| Preprocessing | Evaluate trimming results |
| Alignment | Check mapping statistics |
| Quantification | Inspect gene counts |
| Differential expression | Check sample relationships |
| Single-cell analysis | Evaluate cell-level metrics |
| Final analysis | Validate results and reproducibility |

QC should be performed throughout the analysis rather than only at the beginning.

### Why QC matters

Poor-quality data can produce misleading results.

For example:

- Adapter contamination can affect read alignment.
- Low-quality bases can reduce mapping accuracy.
- Incorrect sample labels can reverse biological comparisons.
- Low sequencing depth can reduce statistical power.
- Incorrect annotation files can produce misleading gene counts.

QC helps identify these issues before biological interpretation.

---

## 3. QC, Troubleshooting and Validation

These terms are related but have different purposes.

| Term | Purpose | Example |
|---|---|---|
| Quality control | Assess data quality | FastQC |
| Troubleshooting | Identify and resolve problems | Investigating failed alignment |
| Validation | Check whether results are reliable | Comparing independent datasets |
| Verification | Confirm that a specific operation was performed correctly | Checking that a BAM index exists |

### Example

Suppose an RNA-seq sample has a very low mapping percentage.

- QC identifies the unusual mapping statistic.
- Troubleshooting investigates possible causes.
- Validation checks whether the corrected workflow produces technically consistent results.

A technically successful command does not automatically mean that the resulting data are biologically valid.

---

# PART II — INPUT DATA QUALITY CONTROL

## 4. Checking Input Files

Before starting an analysis, confirm that the input files exist and are readable.

### List input files

```bash
ls -lh data/raw/
```

### Check file sizes

```bash
du -sh data/raw/
```

### Count files

```bash
find data/raw/ -maxdepth 1 -type f | wc -l
```

### Check file types

```bash
file data/raw/sample_R1.fastq.gz
```

### Check compressed file integrity

For gzip-compressed FASTQ files:

```bash
gzip -t data/raw/sample_R1.fastq.gz
```

No error message generally indicates that the gzip stream passed the integrity test.

### Check exit status

```bash
echo $?
```

A status of `0` indicates success for the previous command.

A non-zero status indicates failure.

### Important considerations

- A file can be compressed correctly but contain biologically incorrect data.
- A valid FASTQ file can still contain poor-quality reads.
- File size alone cannot establish sequencing quality.
- Confirm sample identity and filename conventions before processing.

---

## 5. FASTQ File Structure Validation

FASTQ files store sequencing reads and their quality scores.

A standard four-line FASTQ record contains:

```text
@READ_ID
ACGTACGTACGT
+
FFFFFFFFFFFF
```

The four lines represent:

1. Read identifier.
2. Nucleotide sequence.
3. Separator.
4. Per-base quality characters.

### Check the beginning of a compressed FASTQ file

```bash
zcat data/raw/sample_R1.fastq.gz | head -n 8
```

### Count records in a standard four-line FASTQ file

```bash
zcat data/raw/sample_R1.fastq.gz | awk 'END {print NR/4}'
```

### Important limitation

The simple record-counting command assumes standard four-line FASTQ records.

FASTQ files can also contain wrapped sequence and quality lines. For those files, use a FASTQ-aware parser or validation tool instead.

### Check the number of records using seqkit

If SeqKit is installed:

```bash
seqkit stats data/raw/sample_R1.fastq.gz
```

SeqKit is designed to inspect biological sequence files.

Documentation:

https://bioinf.shenwei.me/seqkit/

### Paired-end consistency

For paired-end sequencing, R1 and R2 files should contain corresponding read pairs.

Check:

- Matching sample identifiers.
- Matching read counts.
- Correct read pairing.
- Consistent naming conventions.

Equal read counts alone do not prove that reads are correctly paired.

---

# PART III — SEQUENCING QUALITY CONTROL

## 6. FastQC

FastQC is a widely used tool for evaluating sequencing read quality.

It provides several quality-control modules.

### Common FastQC modules

| Module | What it examines |
|---|---|
| Basic Statistics | General sequencing information |
| Per Base Sequence Quality | Quality across read positions |
| Per Sequence Quality Scores | Distribution of average read quality |
| Per Base Sequence Content | Base composition across positions |
| Per Sequence GC Content | GC distribution across reads |
| Per Base N Content | Frequency of undetermined bases |
| Sequence Length Distribution | Read-length distribution |
| Sequence Duplication Levels | Duplicate sequence frequency |
| Overrepresented Sequences | Frequently occurring sequences |
| Adapter Content | Adapter contamination |

### Run FastQC

```bash
fastqc sample_R1.fastq.gz --outdir results/fastqc/
```

### Run FastQC on multiple files

```bash
fastqc data/raw/*.fastq.gz --outdir results/fastqc/
```

### Inspect the HTML report

Open the generated HTML report in a web browser.

Review each module rather than relying only on the overall status.

### Important interpretation

FastQC uses warning and failure thresholds as screening indicators.

A warning or failure does not automatically mean that the dataset is unusable.

Some patterns may be expected because of:

- Library preparation.
- Sequencing technology.
- Transcript composition.
- Read length.
- Biological sample type.

Documentation:

https://www.bioinformatics.babraham.ac.uk/projects/fastqc/

---

## 7. Understanding Phred Quality Scores

Sequencing quality scores estimate the probability that a base call is incorrect.

The Phred score is calculated as:

\[
Q=-10\log_{10}(P)
\]

Where:

- \(Q\) = Phred quality score.
- \(P\) = Probability that the base call is incorrect.

### Common Phred scores

| Phred score | Error probability | Approximate accuracy |
|---|---:|---:|
| Q10 | 0.1 | 90% |
| Q20 | 0.01 | 99% |
| Q30 | 0.001 | 99.9% |
| Q40 | 0.0001 | 99.99% |

### Example

A base with Q30 has an estimated error probability of 0.001.

This means approximately one incorrect base call per 1,000 base calls, under the Phred quality model.

### Important considerations

- Quality scores are estimates, not guarantees.
- High-quality reads can still contain contamination.
- Quality profiles should be examined across the entire read.
- Different sequencing platforms and workflows may produce different quality patterns.

---

## 8. MultiQC

MultiQC combines results from multiple bioinformatics tools into a single report.

It can summarise outputs from:

- FastQC.
- STAR.
- HISAT2.
- SAMtools.
- Cutadapt.
- Fastp.
- Other supported tools.

### Why use MultiQC?

When analysing many samples, inspecting each report individually becomes inefficient.

MultiQC helps compare quality metrics across samples.

### Install MultiQC

Using Conda:

```bash
conda install -c conda-forge -c bioconda multiqc
```

### Run MultiQC

```bash
multiqc results/fastqc/ -o results/multiqc/
```

### Inspect the report

The output normally includes an HTML report.

Open it in a browser.

### What to compare

- Read counts.
- Mean quality scores.
- Adapter content.
- GC content.
- Sequence duplication.
- Mapping statistics, if alignment reports are included.

### Important consideration

MultiQC summarises available tool outputs.

It does not independently verify that the input data or analysis parameters are correct.

Documentation:

https://multiqc.info/

---

# PART IV — QUALITY CONTROL AFTER PREPROCESSING

## 9. Checking Read Trimming Results

Read trimming removes unwanted sequences or low-quality bases according to selected parameters.

Common tools include:

- Cutadapt.
- fastp.
- Trimmomatic.

### What should be checked?

After trimming, evaluate:

1. Number of reads before trimming.
2. Number of reads retained.
3. Number of reads removed.
4. Read-length distribution.
5. Adapter content.
6. Quality-score distribution.
7. Paired-end read consistency.

### Example using Cutadapt

```bash
cutadapt \
    -q 20 \
    -m 30 \
    -o sample_R1_trimmed.fastq.gz \
    -p sample_R2_trimmed.fastq.gz \
    sample_R1.fastq.gz \
    sample_R2.fastq.gz
```

This is an illustrative paired-end trimming command.

- `-q 20` specifies a quality-trimming threshold.
- `-m 30` specifies a minimum retained read length of 30 bases.
- `-o` specifies the R1 output.
- `-p` specifies the R2 output.

Adapter sequences are not explicitly supplied in this example.

Choose trimming parameters based on the library preparation, sequencing protocol and QC evidence.

### Re-run FastQC

```bash
fastqc \
    sample_R1_trimmed.fastq.gz \
    sample_R2_trimmed.fastq.gz \
    --outdir results/fastqc_trimmed/
```

### Compare before and after trimming

Compare:

- Read counts.
- Read lengths.
- Per-base quality.
- Adapter content.
- Overrepresented sequences.

Trimming should improve relevant technical quality metrics without unnecessarily discarding useful biological information.

---

# PART V — ALIGNMENT QUALITY CONTROL

## 10. Checking Alignment Statistics

After alignment, mapping statistics help assess whether sequencing reads were successfully assigned to the reference genome.

Common alignment tools include:

- STAR.
- HISAT2.
- BWA.
- Bowtie2.

### Important alignment metrics

| Metric | Meaning |
|---|---|
| Total reads | Number of input reads or read pairs |
| Uniquely mapped reads | Reads assigned to one genomic location |
| Multimapped reads | Reads matching multiple genomic locations |
| Unmapped reads | Reads not aligned |
| Mapping percentage | Fraction of reads that mapped |
| Properly paired reads | Paired-end reads meeting aligner's pairing criteria |
| Mismatch rate | Frequency of mismatches between reads and reference |
| Chimeric reads | Reads involving unusual or split alignments |

### Important considerations

Mapping statistics depend on:

- Organism.
- Reference genome.
- Genome completeness.
- Sequencing technology.
- Library preparation.
- Read length.
- Alignment parameters.
- Biological sample composition.

There is no universal mapping-percentage threshold that is appropriate for every experiment.

---

## 11. Using SAMtools to Inspect BAM Files

SAMtools is used to process and inspect SAM, BAM and CRAM alignment files.

### Check SAMtools version

```bash
samtools --version
```

### Check BAM file integrity

```bash
samtools quickcheck sample.bam
```

This performs a quick structural check of the BAM file.

It does not replace complete validation or confirm biological correctness.

### Generate alignment statistics

```bash
samtools flagstat sample.bam
```

### Generate detailed statistics

```bash
samtools stats sample.bam > sample_stats.txt
```

### Check alignment header

```bash
samtools view -H sample.bam
```

### Check number of mapped reads

```bash
samtools view -c -F 4 sample.bam
```

This counts records that do not have the unmapped flag.

### Check number of unmapped reads

```bash
samtools view -c -f 4 sample.bam
```

### Important distinction

Alignment records are not always equivalent to biological reads or read pairs.

For paired-end sequencing, counts may differ depending on whether the analysis counts:

- Alignment records.
- Read pairs.
- Fragments.
- Primary alignments.
- Secondary or supplementary alignments.

Always identify what a reported statistic represents.

Documentation:

https://www.htslib.org/doc/samtools.html

---

## 12. Checking BAM Sorting and Indexing

Many downstream tools require coordinate-sorted BAM files.

### Sort a BAM file

```bash
samtools sort \
    -o sample.sorted.bam \
    sample.bam
```

### Create an index

```bash
samtools index sample.sorted.bam
```

### Check the files

```bash
ls -lh sample.sorted.bam*
```

Expected files include:

```text
sample.sorted.bam
sample.sorted.bam.bai
```

The index may use a different extension depending on the indexing method.

### Check BAM file statistics

```bash
samtools flagstat sample.sorted.bam
```

### Important considerations

- Coordinate sorting is different from query-name sorting.
- Indexing generally requires coordinate-sorted alignment files.
- The BAM index must correspond to the exact BAM file.
- Replacing a BAM file requires regenerating its index.

---

# PART VI — QUANTIFICATION QUALITY CONTROL

## 13. Checking Gene Count Matrices

Gene count matrices contain read or fragment counts assigned to genes.

Example structure:

| Gene_ID | Sample_01 | Sample_02 | Sample_03 |
|---|---:|---:|---:|
| Gene_A | 100 | 120 | 95 |
| Gene_B | 50 | 45 | 60 |
| Gene_C | 0 | 2 | 1 |

The actual gene identifiers and values depend on the dataset.

### Important checks

1. Confirm that the file contains the expected samples.
2. Confirm that gene identifiers are valid.
3. Check whether sample names match metadata.
4. Check for missing values.
5. Check for duplicate gene identifiers.
6. Confirm that counts are numeric.
7. Confirm that counts are non-negative integers when required.
8. Check whether the matrix contains raw counts or transformed expression.

### Inspect in R

```r
counts <- read.delim(
  "gene_counts.tsv",
  row.names = 1,
  check.names = FALSE
)

dim(counts)

head(counts)

summary(counts)
```

### Check missing values

```r
sum(is.na(counts))
```

### Check negative values

```r
any(as.matrix(counts) < 0, na.rm = TRUE)
```

### Check duplicated gene identifiers

```r
sum(duplicated(rownames(counts)))
```

### Check sample names

```r
colnames(counts)
```

### Check data types

```r
str(counts)
```

### Check whether values are integers

```r
all(
  as.matrix(counts) ==
    round(as.matrix(counts)),
  na.rm = TRUE
)
```

### Important considerations

DESeq2 expects unnormalised gene-level count data represented as non-negative integers.

Normalised expression values, TPM, FPKM and transformed values should not be supplied as raw counts to the standard DESeq2 count model.

Also verify that the quantification method and count definition are appropriate for the downstream analysis.

---

## 14. Checking Sample Metadata

Sample metadata describe the biological and experimental characteristics of each sample.

Example:

| Sample_ID | Condition | Batch |
|---|---|---|
| Sample_01 | Control | Batch_1 |
| Sample_02 | Control | Batch_1 |
| Sample_03 | Treated | Batch_2 |
| Sample_04 | Treated | Batch_2 |

### Why metadata validation matters

Incorrect metadata can produce incorrect statistical comparisons.

For example:

- A control sample labelled as treated.
- Incorrect sample-to-file mapping.
- Missing biological replicate information.
- Incorrect batch assignments.
- Sample names that do not match count matrix columns.

### Import metadata

```r
metadata <- read.delim(
  "sample_metadata.tsv",
  stringsAsFactors = FALSE
)
```

### Check sample identifiers

```r
metadata$Sample_ID
```

### Check duplicate identifiers

```r
anyDuplicated(metadata$Sample_ID)
```

### Check missing values

```r
colSums(is.na(metadata))
```

### Check condition distribution

```r
table(metadata$Condition)
```

### Check matching sample names

```r
all(colnames(counts) %in% metadata$Sample_ID)
```

### Reorder metadata to match counts

```r
metadata <- metadata[
  match(colnames(counts), metadata$Sample_ID),
  ,
  drop = FALSE
]
```

### Confirm exact alignment

```r
stopifnot(
  identical(
    colnames(counts),
    metadata$Sample_ID
  )
)
```

### Important considerations

- Metadata should contain one appropriate row per biological sample.
- Technical replicates should not automatically be treated as independent biological replicates.
- Batch and condition should be checked for confounding.
- Sample ordering must be verified before statistical analysis.

---

# PART VII — DIFFERENTIAL EXPRESSION QC

## 15. Checking RNA-seq Sample Relationships

Before differential expression analysis, examine whether samples show expected relationships.

Common methods include:

- Principal component analysis (PCA).
- Sample correlation.
- Hierarchical clustering.
- Library-size comparison.
- Expression distribution plots.

These methods help identify unusual samples and potential batch effects.

### Example using DESeq2

```r
library(DESeq2)

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = metadata,
  design = ~ Condition
)
```

### Estimate size factors

```r
dds <- estimateSizeFactors(dds)
```

### Transform counts for visualisation

```r
vsd <- vst(dds, blind = FALSE)
```

### Plot PCA

```r
plotPCA(
  vsd,
  intgroup = "Condition"
)
```

### Important considerations

- PCA is a visualisation tool, not a formal test of batch effects.
- The first principal component does not necessarily represent the most biologically important factor.
- A sample appearing far from other samples should be investigated, not automatically removed.
- `vst(blind = FALSE)` does not remove batch effects.
- For a design with batch effects, include appropriate covariates when they are estimable and not confounded.

---

## 16. Investigating Outlier Samples

An outlier sample is a sample that differs substantially from the expected pattern.

Possible causes include:

- Sample contamination.
- Incorrect sample labelling.
- Poor sequencing quality.
- Low library complexity.
- Technical processing problems.
- Genuine biological variation.

### Recommended investigation

1. Check raw sequencing QC.
2. Examine mapping statistics.
3. Review library size.
4. Check sample metadata.
5. Examine PCA and correlation.
6. Investigate experimental records.
7. Determine whether the difference has a biological explanation.

### Important principle

Do not remove samples only because they weaken statistical significance or differ from the expected result.

Any sample exclusion should be justified using documented technical or scientific criteria.

---

## 17. Multiple Testing and Differential Expression Results

Differential expression analysis tests thousands of genes simultaneously.

Multiple testing correction is required to control false discoveries.

### Example using DESeq2

```r
dds <- DESeq(dds)

results_table <- results(
  dds,
  contrast = c(
    "Condition",
    "Treated",
    "Control"
  )
)
```

### Check the result table

```r
head(results_table)
```

### Count significant genes

```r
sum(
  results_table$padj < 0.05,
  na.rm = TRUE
)
```

### Important interpretation

- `log2FoldChange` indicates the estimated expression difference on a log2 scale.
- `pvalue` is the unadjusted statistical p-value.
- `padj` is the multiple-testing-adjusted p-value.
- A missing adjusted p-value does not mean that a gene is biologically unimportant.
- Statistical significance does not automatically imply biological importance.

Use effect sizes, uncertainty, biological context and experimental design when interpreting results.

---

# PART VIII — SINGLE-CELL QUALITY CONTROL

## 18. Single-Cell QC Metrics

Single-cell RNA-seq data require cell-level quality assessment.

Common metrics include:

| Metric | Description |
|---|---|
| nFeature_RNA | Number of detected genes per cell |
| nCount_RNA | Total RNA counts per cell |
| percent.mt | Percentage of mitochondrial counts |
| Doublet score | Estimated likelihood of a cell barcode representing multiple cells |
| Ribosomal percentage | Fraction of counts assigned to ribosomal genes |

### Example using Seurat

```r
library(Seurat)

seurat_obj[["percent.mt"]] <- PercentageFeatureSet(
  seurat_obj,
  pattern = "^MT-"
)
```

The pattern shown is commonly used for human gene symbols.

Mouse gene symbols and other annotation systems may use different naming conventions.

### Visualise QC metrics

```r
VlnPlot(
  seurat_obj,
  features = c(
    "nFeature_RNA",
    "nCount_RNA",
    "percent.mt"
  ),
  ncol = 3
)
```

### Scatter plot

```r
FeatureScatter(
  seurat_obj,
  feature1 = "nCount_RNA",
  feature2 = "nFeature_RNA"
)
```

### Important considerations

- Thresholds should be selected based on the dataset.
- Different cell types naturally contain different RNA quantities.
- High mitochondrial percentage can indicate damaged cells but may also occur in particular biological cell populations.
- Doublet detection should be considered separately from low-quality cell filtering.
- QC should not remove biologically important populations without investigation.

---

## 19. Single-Cell Sample-Level QC

Single-cell experiments often contain multiple biological samples.

QC should therefore be evaluated at both:

1. Cell level.
2. Biological sample level.

### Example checks

- Number of cells recovered per sample.
- Number of genes detected per cell.
- Total counts per cell.
- Mitochondrial percentage.
- Doublet frequency.
- Cell-type distribution.
- Sample-specific technical differences.

### Why sample-level QC matters

A dataset may contain many cells overall but very few cells from one biological replicate.

This can create an imbalance in downstream analysis.

For differential expression between conditions, independent biological replicates are essential.

Treating thousands of cells from a small number of individuals as thousands of independent biological replicates produces pseudoreplication.

---

# PART IX — DNA METHYLATION AND scATAC QC

## 20. DNA Methylation QC

DNA methylation sequencing requires additional quality-control checks.

Common checks include:

- Sequencing quality.
- Mapping percentage.
- Bisulfite conversion efficiency.
- Coverage distribution.
- Duplicate reads.
- Methylation coverage.
- Cytosine coverage.
- Sample consistency.

### Important concept: Bisulfite conversion

Bisulfite treatment converts unmethylated cytosines to uracils, which are read as thymines after sequencing.

Methylated cytosines are generally protected from conversion.

Incomplete conversion can produce inaccurate methylation estimates.

### Example checks

For Bismark workflows, review:

- Alignment reports.
- Deduplication reports.
- Methylation extraction output.
- Conversion-related quality metrics.

### Important considerations

- QC metrics depend on the bisulfite sequencing protocol.
- Conversion controls should be interpreted according to the experimental design.
- Coverage differences affect methylation estimates.
- Low coverage should not automatically be interpreted as low methylation.

Documentation:

https://www.bioinformatics.babraham.ac.uk/projects/bismark/

---

## 21. scATAC-seq QC

Single-cell ATAC-seq measures chromatin accessibility.

Common quality metrics include:

| Metric | Description |
|---|---|
| Total fragments | Number of fragments associated with a cell |
| TSS enrichment | Enrichment of insertions near transcription start sites |
| Nucleosome signal | Pattern of fragment lengths associated with nucleosome positioning |
| FRiP | Fraction of reads or fragments in called peaks |
| Duplicate percentage | Fraction of duplicated sequencing observations |
| Mitochondrial fraction | Fraction of mitochondrial reads or fragments |

### Example using Signac

```r
library(Signac)

FragmentHistogram(
  object = atac_obj,
  group.by = "sample"
)
```

### Important considerations

- QC thresholds depend on the protocol and cell type.
- FRiP depends on the peak set used.
- TSS enrichment is influenced by the reference annotation.
- Fragment counts should be compared carefully across samples.
- QC should be assessed before and after filtering.

Documentation:

https://stuartlab.org/signac/

---

# PART X — REFERENCE GENOME AND ANNOTATION VALIDATION

## 22. Checking Reference Genome Compatibility

Many bioinformatics tools depend on reference genome files.

Examples include:

- FASTA genome sequences.
- GTF gene annotations.
- BED genomic regions.
- STAR genome indexes.
- BWA indexes.
- Bismark genome indexes.

### Important checks

1. Confirm the organism.
2. Confirm the genome assembly.
3. Confirm the annotation release.
4. Check chromosome naming conventions.
5. Check sequence identifiers.
6. Confirm coordinate conventions.
7. Confirm reference and annotation compatibility.

### Example: Check FASTA headers

```bash
grep "^>" reference/genome.fa | head
```

### Example: Check GTF records

```bash
head reference/annotation.gtf
```

### Example: Compare chromosome names

```bash
cut -f1 reference/annotation.gtf | sort -u | head
```

For GTF files, skip comment lines when performing a full comparison.

### Common chromosome naming differences

```text
chr1
1
Chr1
```

These may refer to the same chromosome, but software tools often require consistent naming.

### Important considerations

Do not assume that two files are compatible because they use the same organism.

For example, a genome FASTA from one assembly and a GTF from another assembly can produce incorrect results.

---

## 23. Checking Genome Coordinate Conventions

Different genomic formats use different coordinate systems.

| Format | Common coordinate convention |
|---|---|
| BED | 0-based, half-open |
| GTF | 1-based, inclusive |
| GFF3 | 1-based, inclusive |
| VCF | 1-based position |
| SAM/BAM | Alignment positions are represented using 1-based reference coordinates in the SAM format |

### Example

A genomic interval covering bases 101 to 200 in a 1-based inclusive system is represented as:

```text
101 200
```

In BED's 0-based half-open system, the same interval is:

```text
100 200
```

### Why this matters

Incorrect coordinate conversion can lead to:

- Incorrect gene overlap.
- Incorrect peak annotation.
- Incorrect variant annotation.
- Incorrect promoter identification.
- Incorrect genomic interval analysis.

Always check the format specification before converting coordinates.

---

# PART XI — TROUBLESHOOTING COMPUTATIONAL ERRORS

## 24. Common Linux Errors

### Permission denied

Possible causes:

- Insufficient file permissions.
- Missing execute permission.
- Restricted directory access.

Check:

```bash
ls -l filename
```

Add user execute permission if appropriate:

```bash
chmod u+x script.sh
```

Do not solve permission problems by applying unrestricted permissions to entire directories.

### No such file or directory

Check:

```bash
pwd
ls
```

Use the correct path and filename.

### Command not found

Check whether the software is installed:

```bash
which fastqc
```

Check the active environment:

```bash
conda info --envs
```

### Disk space problems

Check:

```bash
df -h
```

Check directory sizes:

```bash
du -sh *
```

---

## 25. Common R Errors

### Package not installed

Error:

```text
there is no package called 'DESeq2'
```

Install:

```r
BiocManager::install("DESeq2")
```

### Object not found

Error:

```text
object 'counts' not found
```

Check:

```r
ls()
```

Confirm that the object was created and that the script ran in the expected order.

### Non-numeric argument

Check:

```r
str(counts)
```

A count matrix may have been imported as character data because of formatting or unexpected values.

### Dimension mismatch

Check:

```r
dim(counts)

dim(metadata)
```

For DESeq2, the number and order of metadata rows must match the count matrix columns.

### Missing values

Check:

```r
sum(is.na(counts))
```

Investigate the source of missing values before deciding how to handle them.

---

## 26. Common Python Errors

### ModuleNotFoundError

Example:

```text
ModuleNotFoundError: No module named 'pandas'
```

Check:

```bash
python -m pip show pandas
```

Install if required:

```bash
python -m pip install pandas
```

### Wrong Python environment

Check:

```bash
which python

python --version
```

Activate the intended environment before installing or running packages.

### FileNotFoundError

Check the working directory:

```python
import os

print(os.getcwd())
```

Check whether the file exists:

```python
print(os.path.exists("data/sample.csv"))
```

### Data type problems

Check:

```python
print(data.dtypes)
```

Inspect missing values:

```python
print(data.isna().sum())
```

---

## 27. Common Workflow Errors

### Missing input files

Check whether the expected files exist.

```bash
find data/ -type f
```

### Missing output directories

Create them:

```bash
mkdir -p results logs
```

### Pipeline stops unexpectedly

Inspect the latest log:

```bash
tail -n 50 logs/workflow.log
```

### Insufficient memory

Check available memory:

```bash
free -h
```

### High CPU usage

Check processes:

```bash
top
```

### Full storage

Check:

```bash
df -h
```

Remove only files that have been verified as unnecessary.

Do not delete raw data or intermediate results before confirming that they are safely backed up or reproducible.

---

# PART XII — VALIDATING BIOINFORMATICS RESULTS

## 28. What Is Result Validation?

Result validation checks whether an analysis output is technically and scientifically credible.

It can involve:

- Confirming output file integrity.
- Comparing expected and observed metrics.
- Checking biological consistency.
- Repeating analysis with appropriate settings.
- Comparing results with independent evidence.
- Testing whether conclusions are robust.

### Example

Suppose a differential expression analysis identifies a set of significant genes.

Validation may include:

1. Checking sample metadata.
2. Reviewing raw count distributions.
3. Examining PCA and sample relationships.
4. Checking fold changes.
5. Correcting for multiple testing.
6. Comparing findings with relevant literature.
7. Testing selected genes using an independent method where appropriate.

A gene appearing in a published study does not automatically validate a result. The experimental context and biological conditions must be comparable.

---

## 29. Technical Validation vs Biological Validation

### Technical validation

Checks whether the computational process produced valid outputs.

Examples:

- Confirming BAM integrity.
- Checking whether all samples were processed.
- Verifying software versions.
- Checking output file completeness.
- Confirming correct sample order.

### Biological validation

Checks whether the results are consistent with biological evidence.

Examples:

- Comparing findings with established marker genes.
- Checking expected tissue-specific expression.
- Comparing with independent datasets.
- Confirming selected findings using qPCR.
- Investigating whether the observed pathway changes are biologically plausible.

### Important distinction

Computational validation does not establish biological causality.

For example, an enrichment result involving Wnt signalling does not prove that Wnt signalling caused the observed phenotype.

---

## 30. Reproducibility Checks

A reproducible analysis should contain sufficient information to understand and repeat the workflow.

### Important records

- Input data descriptions.
- Sample metadata.
- Reference genome version.
- Annotation version.
- Software versions.
- Package versions.
- Analysis scripts.
- Workflow configuration.
- Parameters.
- Logs.
- Output files.

### Example: Save R session information

```r
writeLines(
  capture.output(sessionInfo()),
  "results/sessionInfo.txt"
)
```

### Example: Save Conda environment

```bash
conda env export > environment.yml
```

### Example: Record command-line versions

```bash
fastqc --version > results/software_versions.txt

samtools --version >> results/software_versions.txt
```

### Example: Record file checksums

```bash
sha256sum data/raw/sample_R1.fastq.gz
```

To save checksums for all compressed FASTQ files:

```bash
sha256sum data/raw/*.fastq.gz > results/checksums.txt
```

Checksums help verify that files have not changed.

They do not establish that the original files were biologically correct.

---

# PART XIII — A PRACTICAL QC CHECKLIST

## 31. Bulk RNA-seq QC Checklist

### Before analysis

- [ ] Confirm FASTQ files exist.
- [ ] Check file integrity.
- [ ] Verify sample identifiers.
- [ ] Verify paired-end matching.
- [ ] Run FastQC.
- [ ] Review MultiQC.
- [ ] Check reference genome and annotation compatibility.

### After trimming

- [ ] Check retained read counts.
- [ ] Review trimming reports.
- [ ] Re-run FastQC.
- [ ] Compare read quality before and after trimming.

### After alignment

- [ ] Check BAM integrity.
- [ ] Review mapping statistics.
- [ ] Review uniquely and multiply mapped reads.
- [ ] Check BAM sorting.
- [ ] Create and verify BAM indexes.

### After quantification

- [ ] Check count matrix dimensions.
- [ ] Verify gene identifiers.
- [ ] Check missing values.
- [ ] Check duplicate identifiers.
- [ ] Verify sample order.
- [ ] Confirm count type is appropriate for downstream analysis.

### Before differential expression

- [ ] Check biological replicate numbers.
- [ ] Confirm sample metadata.
- [ ] Inspect sample relationships.
- [ ] Examine possible batch effects.
- [ ] Confirm the statistical design.
- [ ] Check for outlier samples.

### After differential expression

- [ ] Review fold changes.
- [ ] Review adjusted p-values.
- [ ] Apply multiple-testing correction.
- [ ] Examine expression patterns.
- [ ] Assess biological plausibility.
- [ ] Record analysis parameters and versions.

---

# PART XIV — FINAL SUMMARY

## 32. Key Concepts

| Tool or concept | Main purpose |
|---|---|
| `gzip -t` | Check gzip integrity |
| FastQC | Evaluate sequencing read quality |
| MultiQC | Summarise multiple QC reports |
| Phred score | Represent base-call quality |
| SAMtools | Inspect and process alignment files |
| Count matrix QC | Check gene quantification data |
| Metadata validation | Confirm sample information |
| PCA | Examine sample relationships |
| Seurat QC | Evaluate single-cell quality |
| Bismark reports | Evaluate bisulfite sequencing |
| scATAC QC | Assess chromatin accessibility data |
| SHA-256 checksum | Verify file integrity |
| `sessionInfo()` | Record R environment information |

## 33. Final Takeaways

Quality control, troubleshooting and validation are essential throughout bioinformatics analysis.

A reliable analysis should:

1. Start with valid input files.
2. Evaluate sequencing quality.
3. Check preprocessing results.
4. Examine alignment statistics.
5. Validate count matrices and metadata.
6. Inspect sample relationships.
7. Investigate unexpected results.
8. Record software versions and parameters.
9. Preserve logs and checksums.
10. Distinguish technical correctness from biological validity.

The most important principle is:

**Never assume that an analysis is correct simply because the software completed without an error.**

Every important stage should be checked before proceeding to the next stage.

---

## 34. Further Documentation

### Sequencing QC

- FastQC:
  https://www.bioinformatics.babraham.ac.uk/projects/fastqc/

- MultiQC:
  https://multiqc.info/

- Cutadapt:
  https://cutadapt.readthedocs.io/

### Alignment and sequencing data

- SAMtools:
  https://www.htslib.org/

- SAM/BAM format specification:
  https://samtools.github.io/hts-specs/

- SeqKit:
  https://bioinf.shenwei.me/seqkit/

### RNA-seq

- DESeq2:
  https://bioconductor.org/packages/DESeq2/

- edgeR:
  https://bioconductor.org/packages/edgeR/

### Single-cell analysis

- Seurat:
  https://satijalab.org/seurat/

- Signac:
  https://stuartlab.org/signac/

### DNA methylation

- Bismark:
  https://www.bioinformatics.babraham.ac.uk/projects/bismark/

### Reproducibility

- Conda:
  https://docs.conda.io/

- renv:
  https://rstudio.github.io/renv/
