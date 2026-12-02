
# Chapter 10 — Complete DNA Methylation Analysis Workflow and Reproducibility

## 1. Introduction

DNA methylation analysis involves several computational steps, beginning with sequencing data and ending with biological interpretation.

A complete analysis workflow generally includes:

1. Experimental design and sample metadata.
2. Raw sequencing data preparation.
3. Sequencing quality control.
4. Adapter trimming and read filtering.
5. Bisulfite-aware read alignment or modification calling.
6. Methylation extraction.
7. Cytosine-level methylation analysis.
8. Differential methylation analysis.
9. Differentially methylated region identification.
10. Genomic annotation.
11. Functional enrichment.
12. Integration with other molecular datasets.
13. Visualisation and reporting.

This chapter combines the methods covered in the previous chapters into a practical, reproducible workflow.

The examples focus primarily on conventional bisulfite sequencing data. Direct DNA modification detection technologies, such as nanopore sequencing, require different alignment and modification-calling workflows.

---

## 2. Overview of the Complete Workflow

```text
Experimental Design
        |
        v
Sample Collection and Metadata
        |
        v
Raw FASTQ Files
        |
        v
Quality Control
        |
        v
Adapter and Quality Trimming
        |
        v
Bisulfite-Aware Alignment
        |
        v
Methylation Extraction
        |
        v
Coverage Filtering
        |
        v
Cytosine-Level Methylation Analysis
        |
        v
Differential Methylation Analysis
        |
        v
DMR Identification
        |
        v
Genomic Annotation
        |
        v
Functional Enrichment
        |
        v
Multi-Omics Integration
        |
        v
Visualisation and Reporting
```

Each stage produces files or data objects required by the next stage.

Keeping the workflow organised prevents confusion between raw sequencing data, intermediate files and final results.

---

## 3. Experimental Design and Sample Metadata

Experimental design determines the quality and interpretability of the downstream analysis.

### 3.1 Define the biological question

Examples include:

- Which genomic regions change methylation during embryonic development?
- Are promoter-associated methylation patterns different between stem cells and differentiated cells?
- Are specific DMRs associated with pregnancy complications?
- Do developmental stages show different methylation profiles?

The biological question determines the sample type, sequencing method and statistical approach.

### 3.2 Identify biological replicates

Biological replicates represent independent biological units.

Examples:

- Independent animal samples.
- Independent cell cultures.
- Different biological donors.
- Independent embryo collections.

Technical replicates are repeated measurements of the same biological material. They do not replace biological replicates.

### 3.3 Prepare a sample metadata file

Create a tab-separated metadata file.

Example:

```text
sample_id    condition    replicate    batch
Control_1    Control      1            Batch_1
Control_2    Control      2            Batch_2
Control_3    Control      3            Batch_1
Treatment_1  Treatment    1            Batch_2
Treatment_2  Treatment    2            Batch_1
Treatment_3  Treatment    3            Batch_2
```

Save the file as:

```text
sample_metadata.tsv
```

The example contains three biological replicates per condition. It is an illustrative structure, not a universal minimum sample size.

### 3.4 Read metadata into R

```r
sample_metadata <- read.delim(
  "sample_metadata.tsv",
  stringsAsFactors = FALSE
)

head(sample_metadata)
```

Inspect the structure:

```r
str(sample_metadata)
```

Check sample counts:

```r
table(sample_metadata$condition)
```

Check batch distribution:

```r
table(
  sample_metadata$condition,
  sample_metadata$batch
)
```

The condition and batch should not be completely confounded.

---

## 4. Organising the Project Directory

A consistent directory structure makes the workflow easier to reproduce.

Example:

```text
DNA_Methylation_Project/
|
|-- 00_metadata/
|   |-- sample_metadata.tsv
|
|-- 01_raw_data/
|   |-- Control_1_R1.fastq.gz
|   |-- Control_1_R2.fastq.gz
|   |-- Control_2_R1.fastq.gz
|   |-- Treatment_1_R1.fastq.gz
|
|-- 02_quality_control/
|
|-- 03_trimmed_data/
|
|-- 04_alignment/
|
|-- 05_methylation_extraction/
|
|-- 06_methylation_matrices/
|
|-- 07_differential_analysis/
|
|-- 08_DMRs/
|
|-- 09_annotation/
|
|-- 10_enrichment/
|
|-- 11_visualisation/
|
|-- 12_reports/
|
|-- scripts/
|
|-- environment/
|
|-- README.md
```

### 4.1 Create the folders in Ubuntu

```bash
mkdir -p DNA_Methylation_Project/{00_metadata,01_raw_data,02_quality_control,03_trimmed_data,04_alignment,05_methylation_extraction,06_methylation_matrices,07_differential_analysis,08_DMRs,09_annotation,10_enrichment,11_visualisation,12_reports,scripts,environment}
```

Move into the project:

```bash
cd DNA_Methylation_Project
```

Inspect the directory:

```bash
find . -maxdepth 2 -type d
```

### 4.2 Why separate folders?

Each directory represents a different stage of analysis.

For example:

- `01_raw_data`: original sequencing files.
- `02_quality_control`: raw and processed QC reports.
- `03_trimmed_data`: cleaned sequencing reads.
- `04_alignment`: aligned sequencing files.
- `05_methylation_extraction`: methylation extraction outputs.
- `07_differential_analysis`: statistical results.
- `08_DMRs`: differentially methylated region files.

Keep raw sequencing data unchanged.

---

## 5. Raw Sequencing Data and Quality Control

The first computational step is to inspect the quality of raw sequencing reads.

FASTQ files contain:

- Read identifiers.
- Nucleotide sequences.
- Quality scores.

### 5.1 Inspect FASTQ files

```bash
ls -lh 01_raw_data/
```

For compressed FASTQ files:

```bash
zcat 01_raw_data/Control_1_R1.fastq.gz | head -n 8
```

This displays the first two sequencing records.

### 5.2 Run FastQC

FastQC provides quality information for sequencing reads.

Check whether FastQC is installed:

```bash
fastqc --version
```

Run FastQC:

```bash
mkdir -p 02_quality_control/raw

fastqc \
  01_raw_data/*.fastq.gz \
  --outdir 02_quality_control/raw
```

### 5.3 Review FastQC reports

Important metrics include:

| Metric | What it evaluates |
|---|---|
| Per-base sequence quality | Quality scores across read positions |
| Per-sequence quality | Distribution of read quality |
| Per-base sequence content | Nucleotide composition |
| GC content | GC distribution |
| Sequence duplication | Repeated sequence levels |
| Adapter content | Presence of adapter sequences |
| Overrepresented sequences | Frequently occurring sequences |
| Sequence length distribution | Read length distribution |

Bisulfite-treated reads may show unusual nucleotide composition because unmethylated cytosines are converted to uracils and read as thymines.

Therefore, some FastQC warnings may reflect the sequencing chemistry rather than a technical failure.

Interpret QC results in the context of the library preparation method.

### 5.4 Generate a MultiQC report

MultiQC combines reports from multiple samples.

Install it in an appropriate environment if it is not already available.

```bash
multiqc \
  02_quality_control/raw \
  --outdir 02_quality_control/raw
```

The resulting report provides a combined overview of sequencing quality.

---

## 6. Adapter Trimming and Read Filtering

Adapter sequences may remain in sequencing reads after library preparation.

Low-quality bases can also affect alignment.

For bisulfite sequencing, trimming should be performed using a workflow compatible with the library preparation protocol.

### 6.1 Understand trimming requirements

Consider:

- Sequencing read length.
- Adapter sequences.
- Library preparation method.
- Paired-end or single-end data.
- Bisulfite conversion protocol.
- Whether methylation-specific trimming is required.

Do not assume that every conventional RNA-seq trimming workflow is suitable for bisulfite sequencing.

### 6.2 Example using Trim Galore

Trim Galore supports bisulfite sequencing workflows and can perform adapter and quality trimming.

For paired-end data:

```bash
trim_galore \
  --paired \
  --fastqc \
  --output_dir 03_trimmed_data \
  01_raw_data/Control_1_R1.fastq.gz \
  01_raw_data/Control_1_R2.fastq.gz
```

The exact options should be selected according to the library preparation protocol and the installed Trim Galore version.

For a complete study, repeat the operation for each sample using a sample sheet or workflow script.

### 6.3 Inspect trimmed reads

Run FastQC on the trimmed files:

```bash
mkdir -p 02_quality_control/trimmed

fastqc \
  03_trimmed_data/*.fq.gz \
  --outdir 02_quality_control/trimmed
```

Generate a combined report:

```bash
multiqc \
  02_quality_control/trimmed \
  --outdir 02_quality_control/trimmed
```

Compare raw and trimmed quality reports.

Trimming should improve relevant quality issues without unnecessarily removing large amounts of useful sequencing data.

---

## 7. Bisulfite-Aware Read Alignment

Conventional bisulfite sequencing requires specialised alignment because unmethylated cytosines are converted into uracils and subsequently read as thymines.

A conventional DNA alignment algorithm does not automatically account for these conversion patterns.

### 7.1 Bismark

Bismark is a widely used tool for bisulfite sequencing alignment and methylation extraction.

It supports common bisulfite sequencing library types.

Documentation:

https://www.bioinformatics.babraham.ac.uk/projects/bismark/

### 7.2 Prepare the reference genome

Download the appropriate reference genome and prepare a Bismark genome directory.

Example:

```bash
mkdir -p reference_genome
```

The reference FASTA file must correspond to the species and genome assembly used in the study.

Example preparation command:

```bash
bismark_genome_preparation \
  --bowtie2 \
  reference_genome/
```

This builds the converted reference indexes required by Bismark.

The preparation step is generally performed once for each reference genome.

### 7.3 Align paired-end reads

Example:

```bash
bismark \
  --genome reference_genome/ \
  -1 03_trimmed_data/Control_1_R1_val_1.fq.gz \
  -2 03_trimmed_data/Control_1_R2_val_2.fq.gz \
  -o 04_alignment/
```

The output includes alignment files and reports.

The actual input filenames depend on the trimming software and its output naming convention.

### 7.4 Important alignment considerations

Confirm:

- Correct genome assembly.
- Correct species.
- Correct paired-end or single-end mode.
- Correct library type.
- Appropriate sequencing orientation.
- Adapter and trimming settings.
- Alignment quality.
- Mapping rate.
- Duplicate levels.

A high alignment percentage does not automatically demonstrate good methylation data quality.

---

## 8. Methylation Extraction

After alignment, methylation extraction identifies methylated and unmethylated cytosine counts.

Bismark provides a methylation extractor for this purpose.

### 8.1 Run the methylation extractor

Example:

```bash
bismark_methylation_extractor \
  --paired-end \
  --bedGraph \
  --gzip \
  -o 05_methylation_extraction/ \
  04_alignment/Control_1_bismark_bt2_pe.bam
```

The input BAM filename must match the actual alignment output.

Options depend on the sequencing library type.

For example, deduplication, strand-specific reporting and overlap handling should be selected according to the experimental protocol.

### 8.2 Common output files

Methylation extraction may produce:

- Cytosine methylation reports.
- BedGraph files.
- Coverage files.
- Strand-specific methylation information.

Inspect the files:

```bash
ls -lh 05_methylation_extraction/
```

### 8.3 Understand methylation percentage

Methylation percentage is generally calculated as:

\[
\text{Methylation percentage}
=
\frac{\text{Methylated reads}}
{\text{Methylated reads}+\text{Unmethylated reads}}
\times 100
\]

Example:

```text
Methylated reads:   30
Unmethylated reads: 70

Methylation = 30 / 100 × 100
             = 30%
```

A methylation percentage without coverage information is incomplete.

For example, 100% methylation based on one read is much less reliable than 100% methylation supported by high coverage.

---

## 9. Preparing Methylation Data for R Analysis

After extraction, methylation data can be imported into R for downstream analysis.

The appropriate input format depends on the analysis package.

Common data representations include:

- Methylated read counts.
- Unmethylated read counts.
- Total coverage.
- Genomic coordinates.
- Methylation proportions.

### 9.1 Example of a methylation count table

A generic count table may contain:

```text
chromosome    position    sample    methylated    unmethylated
chr1          10000       Control_1  20            80
chr1          10000       Control_2  25            75
chr1          10000       Treat_1    70            30
chr1          10000       Treat_2    75            25
```

This is an illustrative structure.

The actual Bismark extraction output must be converted into the format required by the selected R package.

### 9.2 Import a tab-separated file

```r
methylation_data <- read.delim(
  "methylation_counts.tsv",
  stringsAsFactors = FALSE
)

head(methylation_data)
```

Inspect:

```r
str(methylation_data)
```

Check missing values:

```r
colSums(is.na(methylation_data))
```

Check coverage:

```r
methylation_data$total_coverage <-
  methylation_data$methylated +
  methylation_data$unmethylated

summary(methylation_data$total_coverage)
```

This example assumes the imported table contains `methylated` and `unmethylated` columns.

---

## 10. Cytosine-Level Methylation Analysis

Before identifying differential methylation, inspect methylation patterns at individual cytosine positions.

### 10.1 Calculate methylation proportion

```r
methylation_data$methylation_proportion <-
  with(
    methylation_data,
    methylated /
      (methylated + unmethylated)
  )
```

Avoid dividing by zero.

A safer version is:

```r
coverage <- with(
  methylation_data,
  methylated + unmethylated
)

methylation_data$methylation_proportion <-
  ifelse(
    coverage > 0,
    methylation_data$methylated / coverage,
    NA_real_
  )
```

### 10.2 Calculate methylation percentage

```r
methylation_data$methylation_percentage <-
  methylation_data$methylation_proportion * 100
```

### 10.3 Inspect the distribution

```r
summary(
  methylation_data$methylation_percentage
)
```

Visualise the distribution:

```r
hist(
  methylation_data$methylation_percentage,
  breaks = 30,
  main = "Distribution of DNA Methylation",
  xlab = "Methylation percentage"
)
```

This is a descriptive analysis.

It does not identify statistically significant differential methylation.

---

## 11. Differential Methylation Analysis

Differential methylation analysis compares methylation between biological conditions.

The statistical method should account for sequencing coverage and biological variation.

### 11.1 DSS

DSS uses statistical modelling of methylated and total read counts.

It supports differential methylation analysis for bisulfite sequencing data.

Documentation:

https://bioconductor.org/packages/DSS/

### 11.2 Install DSS

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install("DSS")
```

### 11.3 Prepare data in the expected format

DSS workflows use a `BSseq` object.

The input data must contain chromosome, genomic position, methylated count and total coverage for each sample.

For example, a sample-level data frame should contain:

```r
sample_data <- data.frame(
  chr = c("chr1", "chr1", "chr1"),
  pos = c(10000, 10100, 10200),
  N = c(100, 120, 110),
  X = c(20, 25, 30)
)
```

Where:

- `chr` represents chromosome.
- `pos` represents genomic position.
- `N` represents total coverage.
- `X` represents methylated read count.

The following is a schematic example of preparing sample data from a compatible count table:

```r
library(DSS)

sample_data <- data.frame(
  chr = methylation_data$chromosome,
  pos = methylation_data$position,
  N = methylation_data$total_coverage,
  X = methylation_data$methylated
)
```

The example assumes the imported data contains one row per genomic position for one sample.

Do not pass a multi-sample long-format table directly as though it were a single sample.

### 11.4 Create a BSseq object

For multiple samples, prepare one compatible data frame per sample.

```r
BSobj <- makeBSseqData(
  list(
    sample_control_1,
    sample_control_2,
    sample_treatment_1,
    sample_treatment_2
  ),
  sampleNames = c(
    "Control_1",
    "Control_2",
    "Treatment_1",
    "Treatment_2"
  )
)
```

Each sample data frame must contain the required DSS columns:

- `chr`
- `pos`
- `N`
- `X`

The data frames must be prepared according to the installed DSS version and should represent the correct sample-level counts.

### 11.5 Identify differentially methylated loci

```r
dml_results <- DMLtest(
  BSobj,
  group1 = c("Control_1", "Control_2"),
  group2 = c("Treatment_1", "Treatment_2"),
  smoothing = TRUE
)
```

The comparison order defines the direction of the reported difference.

Check the installed DSS documentation for supported options and assumptions.

### 11.6 Call differentially methylated positions

```r
dml_significant <- callDML(
  dml_results,
  p.threshold = 0.05
)
```

For formal reporting, use the appropriate multiple-testing-adjusted significance information and document the threshold.

### 11.7 Call differentially methylated regions

```r
dmr_results <- callDMR(
  dml_results,
  p.threshold = 0.05
)
```

Region-calling parameters should be selected according to the data and biological question.

Inspect the returned object before downstream annotation:

```r
head(as.data.frame(dmr_results))
```

The exact output fields can vary with the package version.

### 11.8 Important statistical limitation

The example demonstrates the workflow structure.

For real data:

- Use adequate biological replication.
- Inspect the experimental design.
- Account for batch and other covariates where supported.
- Check the package's model assumptions.
- Evaluate coverage and methylation effect size.
- Use appropriate multiple-testing correction.
- Avoid treating technical replicates as independent biological samples.

---

## 12. Alternative Differential Methylation Analysis with methylKit

methylKit provides another framework for analysing bisulfite sequencing data.

It supports differential methylation analysis at individual CpG sites and across tiled genomic regions.

Documentation:

https://bioconductor.org/packages/methylKit/

### 12.1 Install and load methylKit

```r
BiocManager::install("methylKit")

library(methylKit)
```

### 12.2 Import Bismark coverage files

For a Bismark coverage-format workflow:

```r
file_list <- c(
  "Control_1.bismark.cov.gz",
  "Control_2.bismark.cov.gz",
  "Treatment_1.bismark.cov.gz",
  "Treatment_2.bismark.cov.gz"
)

sample_ids <- c(
  "Control_1",
  "Control_2",
  "Treatment_1",
  "Treatment_2"
)

treatment <- c(0, 0, 1, 1)
```

The coverage files must use the expected Bismark coverage format.

A common six-column format contains:

```text
chromosome
start
end
methylated_count
unmethylated_count
methylation_percentage
```

Do not assume a generic five-column file is compatible with this import mode.

### 12.3 Read the coverage files

```r
myobj <- methRead(
  location = file_list,
  sample.id = sample_ids,
  assembly = "hg38",
  treatment = treatment,
  context = "CpG",
  pipeline = "bismarkCoverage"
)
```

Replace `hg38` with the correct reference assembly.

The treatment vector describes the biological group coding used by the analysis.

### 12.4 Filter low-coverage sites

```r
filtered_data <- filterByCoverage(
  myobj,
  lo.count = 10,
  hi.perc = 99.9
)
```

The filtering thresholds should be selected based on coverage distributions and sequencing depth.

### 12.5 Normalise coverage

```r
normalised_data <- normalizeCoverage(
  filtered_data
)
```

Coverage normalisation helps address differences in sequencing coverage.

It does not replace statistical modelling or appropriate experimental design.

### 12.6 Combine samples

```r
meth_data <- unite(
  normalised_data,
  destrand = FALSE
)
```

The `destrand` option should reflect the assay and analysis requirements.

### 12.7 Differential methylation testing

```r
diff_results <- calculateDiffMeth(
  meth_data
)
```

Inspect the output:

```r
head(getData(diff_results))
```

Identify significant methylation differences:

```r
significant_results <- getMethylDiff(
  diff_results,
  difference = 25,
  qvalue = 0.05
)
```

The `difference` parameter is expressed in percentage points.

A threshold of 25 selects sites with a methylation difference of at least 25 percentage points, subject to the other filtering criteria.

---

## 13. DMR Identification and Genomic Annotation

Differential methylation analysis produces statistically supported positions or regions.

The next step is to determine their genomic context.

### 13.1 Prepare genomic ranges

```r
library(GenomicRanges)

dmr_gr <- GRanges(
  seqnames = dmr_data$chromosome,
  ranges = IRanges(
    start = dmr_data$start,
    end = dmr_data$end
  )
)
```

The example assumes that `dmr_data` contains genomic coordinates.

Confirm the coordinate convention before constructing genomic ranges.

### 13.2 Prepare gene annotations

```r
library(GenomicFeatures)

txdb <- makeTxDbFromGFF(
  "reference_annotation.gtf",
  format = "gtf"
)
```

The GTF file must match the genome assembly used for the methylation data.

### 13.3 Annotate DMRs

```r
library(ChIPseeker)

dmr_annotation <- annotatePeak(
  dmr_gr,
  TxDb = txdb,
  tssRegion = c(-3000, 3000)
)
```

Convert the result into a table:

```r
dmr_annotation_table <- as.data.frame(
  dmr_annotation
)
```

Inspect:

```r
head(dmr_annotation_table)
```

### 13.4 Identify overlapping genes

```r
gene_ranges <- genes(txdb)

overlaps <- findOverlaps(
  dmr_gr,
  gene_ranges,
  ignore.strand = TRUE
)
```

Extract the overlapping gene identifiers:

```r
overlapping_gene_ids <- unique(
  names(gene_ranges)[subjectHits(overlaps)]
)
```

These identifiers represent overlapping genes, not necessarily every gene regulated by the DMRs.

### 13.5 Important annotation checks

Before interpreting annotation:

- Confirm the reference assembly.
- Confirm chromosome naming.
- Confirm coordinate conventions.
- Inspect annotation output columns.
- Distinguish promoter overlap from nearest-gene assignment.
- Consider alternative transcripts.
- Use appropriate regulatory-element annotations.

---

## 14. Functional Enrichment Analysis

After obtaining a suitable gene list, functional enrichment can identify biological processes and pathways represented by those genes.

### 14.1 Install packages

```r
BiocManager::install(c(
  "clusterProfiler",
  "org.Hs.eg.db"
))
```

Use an organism-specific annotation database.

### 14.2 Prepare gene identifiers

The following example assumes valid human Entrez Gene IDs.

```r
gene_ids <- unique(
  na.omit(overlapping_gene_ids)
)
```

If necessary, convert identifiers using `AnnotationDbi`.

### 14.3 Perform GO enrichment

```r
library(clusterProfiler)
library(org.Hs.eg.db)

go_results <- enrichGO(
  gene = gene_ids,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)
```

### 14.4 Visualise the results

```r
dotplot(
  go_results,
  showCategory = 15
)
```

### 14.5 Interpret enrichment carefully

Consider:

- Adjusted P-values.
- Gene ratio.
- Number of genes supporting each term.
- Biological relevance.
- Background gene universe.
- CpG density and region-size bias.
- The DMR-to-gene mapping strategy.

A significant GO term does not establish that DNA methylation directly regulates the corresponding biological process.

---

## 15. Integrating DNA Methylation with RNA-seq

Integrating methylation with gene expression can help identify candidate regulatory relationships.

### 15.1 Prepare matching gene-level results

A combined table may contain:

```text
gene_id
methylation_difference
methylation_adjusted_pvalue
log2FoldChange
expression_adjusted_pvalue
```

Each methylation measurement must be mapped to a gene using a documented strategy.

### 15.2 Compare methylation and expression

For promoter-associated DMRs, researchers may examine whether increased methylation accompanies reduced gene expression.

However, relationships differ according to genomic location.

For example:

- Promoter methylation may be associated with reduced transcription.
- Gene-body methylation may have more complex relationships.
- Enhancer methylation may be associated with altered regulatory activity.

### 15.3 Correlation analysis

For matched samples:

```r
cor.test(
  methylation_values,
  expression_values,
  method = "spearman"
)
```

The vectors must represent corresponding observations from matched biological samples.

A correlation calculated from unrelated samples or mismatched genes is not meaningful.

### 15.4 Multi-omics interpretation

Additional data can strengthen regulatory interpretation:

- ATAC-seq.
- Histone modification profiling.
- Chromatin interaction data.
- Single-cell RNA-seq.
- Single-cell chromatin accessibility.

A relationship supported by several independent molecular measurements is more convincing than one based on methylation annotation alone.

---

## 16. Visualisation and Quality Assessment

Visualisation should be used throughout the workflow rather than only at the end.

### 16.1 Sequencing QC

Use:

- FastQC.
- MultiQC.

Inspect read quality, adapter content, sequence composition and alignment statistics.

### 16.2 Methylation distributions

Plot methylation distributions across samples.

```r
boxplot(
  methylation_percentage ~ sample,
  data = methylation_data,
  las = 2,
  ylab = "Methylation percentage",
  main = "Methylation Distribution Across Samples"
)
```

The example assumes that the data contain a `sample` column and a methylation percentage column.

### 16.3 DMR heatmaps

Create a methylation matrix containing selected DMRs and samples.

```r
library(pheatmap)

pheatmap(
  methylation_matrix,
  scale = "none",
  cluster_rows = TRUE,
  cluster_cols = TRUE
)
```

Retain original methylation values when the purpose is to display absolute methylation levels.

### 16.4 Genome browser visualisation

Use IGV or another genome browser to inspect:

- DMR coordinates.
- Methylation coverage.
- Gene annotations.
- Promoter regions.
- Enhancers.
- RNA-seq signal.
- Chromatin accessibility.

Visual inspection can help identify unusual coverage or annotation patterns.

It does not replace statistical testing.

---

## 17. Reproducibility and Software Management

Reproducibility means that the analysis can be repeated using the same inputs, software and parameters.

### 17.1 Record software versions

In R:

```r
sessionInfo()
```

Save the output:

```r
writeLines(
  capture.output(sessionInfo()),
  "12_reports/R_sessionInfo.txt"
)
```

In Ubuntu:

```bash
fastqc --version
bismark --version
bowtie2 --version
```

Record the versions of all major tools.

### 17.2 Record package versions

```r
packageVersion("DSS")
packageVersion("methylKit")
packageVersion("GenomicRanges")
packageVersion("ChIPseeker")
```

This helps identify changes in function arguments and output formats.

### 17.3 Use a consistent software environment

Bioconductor packages are linked to specific R versions.

Use a compatible R and Bioconductor combination.

Avoid updating packages in the middle of an analysis without recording the change.

For larger projects, consider:

- `renv` for R package environments.
- Conda or Mamba for command-line tools.
- Containers such as Docker or Apptainer.
- Workflow managers such as Snakemake or Nextflow.

### 17.4 Save analysis parameters

Record:

- Genome assembly.
- Adapter sequences.
- Trimming options.
- Alignment parameters.
- Duplicate-handling method.
- Coverage thresholds.
- Statistical model.
- DMR-calling parameters.
- Significance thresholds.
- Annotation database version.

These details are necessary for reproducing the results.

---

## 18. Workflow Automation

Running each sample manually can become repetitive.

A script can automate the same operations across multiple samples.

### 18.1 Example Bash loop for FastQC

```bash
#!/usr/bin/env bash

set -euo pipefail

INPUT_DIR="01_raw_data"
OUTPUT_DIR="02_quality_control/raw"

mkdir -p "$OUTPUT_DIR"

for file in "$INPUT_DIR"/*.fastq.gz
do
    fastqc "$file" --outdir "$OUTPUT_DIR"
done
```

Save the script as:

```text
scripts/run_fastqc.sh
```

Run:

```bash
bash scripts/run_fastqc.sh
```

### 18.2 Example R analysis script

Create an R script containing the analysis steps.

```r
# Load required libraries

library(GenomicRanges)
library(GenomicFeatures)
library(ChIPseeker)

# Import methylation data

methylation_data <- read.delim(
  "methylation_counts.tsv"
)

# Calculate coverage

methylation_data$total_coverage <-
  methylation_data$methylated +
  methylation_data$unmethylated

# Calculate methylation proportion

methylation_data$methylation_proportion <-
  with(
    methylation_data,
    ifelse(
      total_coverage > 0,
      methylated / total_coverage,
      NA_real_
    )
  )

# Save processed data

write.table(
  methylation_data,
  file = "06_methylation_matrices/processed_methylation.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
```

Save as:

```text
scripts/process_methylation.R
```

Run from Ubuntu:

```bash
Rscript scripts/process_methylation.R
```

The example assumes the input file contains the required columns.

---

## 19. Common Problems Across the Complete Workflow

### Problem 1: Poor sequencing quality

Possible causes:

- Degraded DNA.
- Library preparation problems.
- Sequencing errors.
- Adapter contamination.
- Low-complexity libraries.

Actions:

- Inspect FastQC reports.
- Review library preparation records.
- Check adapter content.
- Compare samples.
- Investigate whether poor quality is isolated or widespread.

### Problem 2: Low alignment rate

Possible causes:

- Incorrect reference genome.
- Incorrect library type.
- Poor-quality reads.
- Incomplete reference preparation.
- Incorrect trimming.
- Sample contamination.

Actions:

- Confirm the reference assembly.
- Check Bismark parameters.
- Review trimming reports.
- Inspect alignment reports.
- Verify sample identity.

### Problem 3: Low methylation coverage

Possible causes:

- Low sequencing depth.
- Poor DNA quality.
- Library preparation inefficiency.
- Low mapping rate.
- Highly uneven coverage.

Actions:

- Inspect coverage distributions.
- Compare samples.
- Review sequencing depth.
- Apply justified coverage filters.
- Consider whether additional sequencing is necessary.

### Problem 4: Very few significant DMRs

Possible causes:

- Small biological effect sizes.
- High biological variability.
- Insufficient biological replication.
- Low sequencing coverage.
- Strict statistical thresholds.
- Incorrect experimental design.

Do not simply relax statistical thresholds to obtain more significant regions.

### Problem 5: Unexpected DMR locations

Possible causes:

- Incorrect genome assembly.
- Coordinate conversion errors.
- Chromosome naming mismatches.
- Annotation database mismatch.
- Genuine intergenic methylation differences.

Check genomic coordinates before changing the biological interpretation.

### Problem 6: Different results between tools

Different tools use different statistical models, filtering procedures and region-calling strategies.

Differences may arise from:

- Coverage thresholds.
- Smoothing parameters.
- Statistical assumptions.
- Region-merging rules.
- Multiple-testing correction.

Compare methods using consistent input data and document their assumptions.

---

## 20. Final Results and Reporting

A complete DNA methylation report should present the workflow and the evidence supporting the conclusions.

### 20.1 Experimental design

Report:

- Biological question.
- Sample source.
- Species.
- Developmental stage.
- Number of biological replicates.
- Experimental conditions.
- Relevant covariates.

### 20.2 Sequencing and processing

Report:

- Methylation assay.
- Sequencing platform.
- Read layout.
- Quality-control method.
- Trimming software.
- Alignment software.
- Reference genome.
- Methylation extraction method.

### 20.3 Statistical analysis

Report:

- Coverage filtering.
- Statistical package.
- Model and covariates.
- DMP and DMR definitions.
- Effect-size thresholds.
- Multiple-testing correction.
- Significance criteria.

### 20.4 Annotation and interpretation

Report:

- Genome annotation source.
- Promoter definition.
- DMR-to-gene mapping method.
- CpG island annotation.
- Functional enrichment method.
- Background gene universe.
- Multi-omics integration approach.

### 20.5 Results files

A project may produce:

```text
results/
|
|-- QC_reports/
|-- alignment_reports/
|-- methylation_counts/
|-- methylation_matrices/
|-- differential_methylation/
|-- DMR_results/
|-- genomic_annotation/
|-- enrichment_results/
|-- figures/
|-- final_report/
```

Keep intermediate files where they are required to reproduce the analysis.

Large temporary files can be archived or removed only after confirming that they are no longer needed.

---

## 21. Complete Workflow Checklist

### Experimental design

- [ ] Biological question defined.
- [ ] Sample metadata prepared.
- [ ] Biological replicates identified.
- [ ] Relevant covariates recorded.
- [ ] Experimental batches balanced where possible.
- [ ] Reference genome selected.

### Sequencing processing

- [ ] Raw FASTQ files organised.
- [ ] FastQC completed.
- [ ] MultiQC report generated.
- [ ] Trimming performed.
- [ ] Trimmed reads checked.
- [ ] Bisulfite-aware alignment completed.
- [ ] Alignment reports inspected.
- [ ] Methylation extraction completed.

### Statistical analysis

- [ ] Methylated and unmethylated counts prepared.
- [ ] Coverage distributions inspected.
- [ ] Low-coverage sites filtered.
- [ ] Differential methylation tested.
- [ ] Multiple-testing correction applied.
- [ ] DMRs identified.
- [ ] Effect sizes reviewed.

### Biological interpretation

- [ ] DMRs annotated.
- [ ] Overlapping genes identified.
- [ ] CpG island annotation performed.
- [ ] Functional enrichment performed.
- [ ] Results visualised.
- [ ] RNA-seq integration considered.
- [ ] Cell composition evaluated.
- [ ] Important findings selected for validation.

### Reproducibility

- [ ] Scripts saved.
- [ ] Software versions recorded.
- [ ] Analysis parameters documented.
- [ ] Genome assembly documented.
- [ ] Input and output files organised.
- [ ] Final report prepared.

---

## 22. Key Concepts to Remember

| Concept | Main purpose |
|---|---|
| FASTQ | Stores sequencing reads and quality scores |
| FastQC | Evaluates sequencing quality |
| MultiQC | Combines quality-control reports |
| Trim Galore | Performs adapter and quality trimming |
| Bismark | Bisulfite-aware alignment and methylation analysis |
| Methylation extraction | Obtains methylated and unmethylated counts |
| DSS | Statistical analysis of bisulfite sequencing data |
| methylKit | Differential methylation analysis |
| BSseq | Represents bisulfite sequencing data in R |
| GenomicRanges | Represents genomic intervals |
| ChIPseeker | Annotates genomic regions |
| clusterProfiler | Performs functional enrichment analysis |
| Multi-omics integration | Combines different molecular measurements |
| Reproducibility | Makes the analysis traceable and repeatable |

---

## 23. Chapter Summary

This chapter combined the main stages of a DNA methylation analysis workflow.

We covered:

1. Experimental design and metadata preparation.
2. Project directory organisation.
3. FASTQ quality control.
4. Adapter trimming.
5. Bisulfite-aware alignment using Bismark.
6. Methylation extraction.
7. Preparation of methylation count data.
8. Cytosine-level methylation summaries.
9. Differential methylation analysis using DSS and methylKit.
10. DMR identification and genomic annotation.
11. Functional enrichment.
12. Integration with RNA-seq.
13. Visualisation and quality assessment.
14. Reproducibility and workflow automation.
15. Final reporting and troubleshooting.

The most important principle is that every stage must be appropriate for the sequencing assay and experimental design.

A reliable methylation analysis is not simply a list of significant regions. It is a traceable workflow in which the sequencing data, statistical evidence, genomic annotation and biological interpretation are connected.

---

## 24. References and Documentation

### Sequencing quality control

- FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
- MultiQC: https://multiqc.info/
- Trim Galore: https://www.bioinformatics.babraham.ac.uk/projects/trim_galore/

### Alignment and methylation extraction

- Bismark: https://www.bioinformatics.babraham.ac.uk/projects/bismark/
- Bowtie 2: https://bowtie-bio.sourceforge.net/bowtie2/index.shtml

### Differential methylation analysis

- DSS: https://bioconductor.org/packages/DSS/
- methylKit: https://bioconductor.org/packages/methylKit/
- bsseq: https://bioconductor.org/packages/bsseq/

### Genomic annotation and enrichment

- GenomicRanges: https://bioconductor.org/packages/GenomicRanges/
- GenomicFeatures: https://bioconductor.org/packages/GenomicFeatures/
- ChIPseeker: https://bioconductor.org/packages/ChIPseeker/
- clusterProfiler: https://bioconductor.org/packages/clusterProfiler/

### Visualisation and reference resources

- IGV: https://igv.org/
- UCSC Genome Browser: https://genome.ucsc.edu/
- NCBI: https://www.ncbi.nlm.nih.gov/
- Bioconductor: https://bioconductor.org/
