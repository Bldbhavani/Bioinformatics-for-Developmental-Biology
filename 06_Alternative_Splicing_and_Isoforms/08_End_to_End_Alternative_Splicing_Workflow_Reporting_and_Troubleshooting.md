
# 08. End-to-End Alternative Splicing Workflow, Reporting and Troubleshooting

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Describe a complete alternative splicing analysis workflow.
- Prepare RNA-seq data for splicing analysis.
- Perform quality control and read alignment.
- Understand the requirements of exon-level, event-level and transcript-level analysis.
- Select suitable tools for different research questions.
- Run an integrated analysis using DEXSeq, rMATS and IsoformSwitchAnalyzeR.
- Organise input files, metadata and output directories.
- Interpret alternative splicing results.
- Compare findings from different tools.
- Identify candidate splicing events for further investigation.
- Understand common errors and troubleshooting strategies.
- Prepare figures, result tables and a reproducible report.
- Understand the limitations of computational alternative splicing analysis.

---

## 2. Introduction

Alternative splicing analysis investigates how RNA transcripts are processed to produce different transcript isoforms.

RNA-seq data can be used to identify changes in:

- Exon usage.
- Exon inclusion and exclusion.
- Intron retention.
- Alternative splice-site selection.
- Transcript isoform abundance.
- Predicted protein structure and function.

A complete alternative splicing workflow involves several stages.

```text
Raw RNA-seq data
       |
       v
Quality control
       |
       v
Read trimming, if required
       |
       v
Read alignment
       |
       v
Reference annotation checking
       |
       +-----------------------------+
       |              |              |
       v              v              v
    DEXSeq          rMATS      Transcript quantification
       |              |              |
       v              v              v
Differential     Differential    IsoformSwitchAnalyzeR
exon usage       splicing events       |
       |              |               v
       |              |         Isoform switching
       |              |               |
       +--------------+---------------+
                      |
                      v
             Result integration
                      |
                      v
          Functional interpretation
                      |
                      v
             Candidate selection
                      |
                      v
          Experimental validation
                      |
                      v
                Final report
```

Each analysis method provides a different level of information.

The complete workflow should be selected according to the biological question, experimental design and available data.

---

## 3. Define the research question

Before beginning the analysis, clearly define what you want to investigate.

Examples:

### Question 1: Does exon usage change between conditions?

Suitable approach:

- DEXSeq.

### Question 2: Are alternative splicing events different between conditions?

Suitable approach:

- rMATS.

### Question 3: Does the relative abundance of transcript isoforms change?

Suitable approach:

- IsoformSwitchAnalyzeR.

### Question 4: Could the transcript changes affect protein structure?

Suitable approach:

- IsoformSwitchAnalyzeR with suitable functional annotation.

### Question 5: Does a candidate splicing event affect a developmental process?

Possible workflow:

- RNA-seq alternative splicing analysis.
- Transcript structure investigation.
- Functional annotation.
- Experimental validation.

The research question determines which methods and outputs are relevant.

Do not use every tool simply because it is available.

---

## 4. Understand the experimental design

A reliable alternative splicing analysis requires an appropriate experimental design.

Consider a hypothetical experiment comparing two conditions:

```text
CONTROL

Control_1
Control_2
Control_3


TREATED

Treated_1
Treated_2
Treated_3
```

Each sample represents an independent biological replicate.

### 4.1 Why biological replicates matter

Biological replicates capture variation between independent biological samples.

They are necessary for estimating variability and performing statistical comparisons.

Technical replicates are not independent biological samples.

### 4.2 Record sample information

Prepare a metadata table.

Example:

```csv
sampleID,condition,batch
Control_1,Control,Batch1
Control_2,Control,Batch1
Control_3,Control,Batch2
Treated_1,Treated,Batch1
Treated_2,Treated,Batch2
Treated_3,Treated,Batch2
```

The metadata should accurately reflect the experimental design.

Record additional information when relevant:

- Biological sample identifier.
- Condition.
- Batch.
- Tissue or cell type.
- Treatment duration.
- Sex.
- Age.
- Sequencing library type.

Avoid including unnecessary variables in the statistical model.

If batch and condition are completely confounded, statistical adjustment cannot reliably separate their effects.

---

## 5. Organise the project directory

A structured directory helps keep raw data, intermediate files and results separate.

Create the project:

```bash
mkdir -p ~/Alternative_Splicing_Project
cd ~/Alternative_Splicing_Project
```

Create the required directories:

```bash
mkdir -p raw_data
mkdir -p trimmed_data
mkdir -p qc
mkdir -p reference
mkdir -p alignment
mkdir -p counts
mkdir -p quantification
mkdir -p metadata
mkdir -p scripts
mkdir -p results
mkdir -p plots
mkdir -p logs
```

Suggested structure:

```text
Alternative_Splicing_Project/
|
|-- raw_data/
|   |-- Control_1_R1.fastq.gz
|   |-- Control_1_R2.fastq.gz
|   |-- Control_2_R1.fastq.gz
|   |-- Control_2_R2.fastq.gz
|   |-- Treated_1_R1.fastq.gz
|   |-- Treated_1_R2.fastq.gz
|
|-- trimmed_data/
|
|-- qc/
|
|-- reference/
|   |-- genome.fa
|   |-- annotation.gtf
|   |-- transcripts.fa
|
|-- alignment/
|   |-- Control_1.bam
|   |-- Control_2.bam
|   |-- Treated_1.bam
|
|-- counts/
|
|-- quantification/
|   |-- Control_1/
|   |-- Control_2/
|   |-- Treated_1/
|
|-- metadata/
|   |-- sample_design.csv
|
|-- scripts/
|
|-- results/
|   |-- DEXSeq/
|   |-- rMATS/
|   |-- IsoformSwitchAnalyzeR/
|
|-- plots/
|
|-- logs/
```

The filenames are examples.

Use the actual sample identifiers from the experiment.

---

## 6. Prepare RNA-seq data

The input data for alternative splicing analysis are generally RNA-seq reads.

Common formats include:

| Format | Description |
|---|---|
| FASTQ | Raw sequencing reads with quality scores |
| FASTA | Nucleotide sequences |
| SAM | Sequence Alignment/Map format |
| BAM | Binary alignment format |
| GTF | Gene and transcript annotation |
| BED | Genomic intervals |
| TSV | Tab-separated result tables |
| CSV | Comma-separated metadata or results |

### 6.1 Check FASTQ files

List the raw data:

```bash
ls raw_data/
```

Check file sizes:

```bash
du -h raw_data/*
```

Check compressed FASTQ integrity:

```bash
gzip -t raw_data/Control_1_R1.fastq.gz
```

A successful command produces no error output.

### 6.2 Run FastQC

FastQC evaluates sequencing read quality.

Example:

```bash
fastqc raw_data/Control_1_R1.fastq.gz \
       raw_data/Control_1_R2.fastq.gz \
       -o qc/
```

For all FASTQ files:

```bash
fastqc raw_data/*.fastq.gz -o qc/
```

### 6.3 Run MultiQC

MultiQC combines quality-control reports from multiple samples.

Install it if necessary:

```bash
pip install multiqc
```

Run:

```bash
multiqc qc/ -o qc/multiqc_report/
```

### 6.4 Review quality-control metrics

Important metrics include:

- Per-base sequence quality.
- Per-sequence quality.
- Adapter content.
- Sequence duplication.
- GC content.
- Read length distribution.

Poor-quality reads can affect alignment and downstream splicing analysis.

---

## 7. Read trimming

Trimming may be required when reads contain adapter sequences or low-quality bases.

Common tools include:

- Cutadapt.
- Trim Galore.
- fastp.
- Trimmomatic.

Example using fastp:

```bash
fastp \
-i raw_data/Control_1_R1.fastq.gz \
-I raw_data/Control_1_R2.fastq.gz \
-o trimmed_data/Control_1_R1.fastq.gz \
-O trimmed_data/Control_1_R2.fastq.gz \
-h qc/Control_1_fastp.html \
-j qc/Control_1_fastp.json
```

Repeat the process for each sample.

### Important considerations

- Apply the same documented trimming strategy to comparable samples.
- Avoid unnecessary aggressive trimming.
- Check read lengths after trimming.
- Preserve the original FASTQ files.
- Re-run FastQC on trimmed reads.

For rMATS, record the read length used by the analysis.

If read lengths vary across samples, use the appropriate variable-read-length settings supported by the installed version.

---

## 8. Reference genome and annotation preparation

Alternative splicing analysis depends heavily on reference annotation.

Common reference resources include:

- Ensembl.
- GENCODE.
- NCBI RefSeq.

Required files depend on the selected tool.

Typical reference files include:

```text
genome.fa
annotation.gtf
transcripts.fa
```

### 8.1 Genome FASTA

The genome FASTA contains genomic nucleotide sequences.

It is used for read alignment.

### 8.2 GTF annotation

The GTF file contains gene, transcript and exon coordinates.

It provides information about:

- Gene identifiers.
- Transcript identifiers.
- Exon coordinates.
- Chromosomes.
- Strand orientation.

### 8.3 Transcript FASTA

The transcript FASTA contains transcript sequences.

It is used for transcript-level quantification and downstream sequence analysis.

### 8.4 Reference compatibility

Use compatible genome, annotation and transcript sequences.

Check:

- Reference genome assembly.
- Annotation release.
- Chromosome naming.
- Transcript identifiers.
- Gene identifiers.
- Reference sequence versions.

For example, do not mix hg19 alignment coordinates with an unrelated hg38 annotation.

---

## 9. Align RNA-seq reads

RNA-seq reads span exon-exon junctions.

A splice-aware aligner is therefore required.

Common aligners include:

- STAR.
- HISAT2.

STAR is frequently used in RNA-seq splicing workflows.

### 9.1 Generate a STAR genome index

Example:

```bash
STAR \
--runMode genomeGenerate \
--runThreadN 8 \
--genomeDir reference/STAR_index \
--genomeFastaFiles reference/genome.fa \
--sjdbGTFfile reference/annotation.gtf \
--sjdbOverhang 99
```

The value of `sjdbOverhang` should generally be based on the read length, commonly maximum read length minus one.

### 9.2 Align paired-end reads

```bash
STAR \
--runThreadN 8 \
--genomeDir reference/STAR_index \
--readFilesIn trimmed_data/Control_1_R1.fastq.gz \
trimmed_data/Control_1_R2.fastq.gz \
--readFilesCommand zcat \
--outFileNamePrefix alignment/Control_1_ \
--outSAMtype BAM SortedByCoordinate
```

Repeat for each sample.

### 9.3 Index BAM files

```bash
samtools index alignment/Control_1_Aligned.sortedByCoord.out.bam
```

### 9.4 Check alignment statistics

```bash
samtools flagstat alignment/Control_1_Aligned.sortedByCoord.out.bam
```

Check:

- Total reads.
- Mapped reads.
- Properly paired reads.
- Mapping rate.

Also inspect STAR's alignment summary.

### Important

The BAM files used for downstream splicing analysis should be generated with appropriate splice-aware alignment settings.

Check that the alignment and annotation references are compatible.

---

## 10. Differential exon usage using DEXSeq

DEXSeq identifies exons with differential usage between conditions.

### 10.1 Main workflow

```text
RNA-seq BAM files
       |
       v
Exon counting
       |
       v
DEXSeq count matrix
       |
       v
Experimental design
       |
       v
Differential exon usage testing
       |
       v
Result tables
       |
       v
Significant exon identification
```

### 10.2 Prepare exon counting annotation

DEXSeq uses flattened exon annotation.

The `dexseq_prepare_annotation.py` script supplied with DEXSeq can prepare the annotation.

Example:

```bash
python dexseq_prepare_annotation.py \
reference/annotation.gtf \
reference/dexseq_annotation.gff
```

The script location depends on the DEXSeq installation.

Check the package documentation for the correct script path and version.

### 10.3 Count reads

DEXSeq provides `dexseq_count.py`.

Example:

```bash
python dexseq_count.py \
-p yes \
-s no \
-r pos \
reference/dexseq_annotation.gff \
alignment/Control_1_Aligned.sortedByCoord.out.bam \
counts/Control_1.txt
```

Important options:

| Option | Meaning |
|---|---|
| `-p yes` | Paired-end reads |
| `-s no` | Unstranded library |
| `-r pos` | Position-sorted BAM input |

The strandedness and paired-end settings must match the experiment.

### 10.4 Differential exon usage in R

Install and load DEXSeq:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("DEXSeq")

library(DEXSeq)
```

Create a sample table:

```r
sample_table <- data.frame(
    sample = c(
        "Control_1",
        "Control_2",
        "Control_3",
        "Treated_1",
        "Treated_2",
        "Treated_3"
    ),
    condition = c(
        "Control",
        "Control",
        "Control",
        "Treated",
        "Treated",
        "Treated"
    )
)
```

Prepare count files and exon annotation according to the DEXSeq workflow.

Create a `DEXSeqDataSet` using the count files and sample information.

Example structure:

```r
flattened_annotation <- "reference/dexseq_annotation.gff"

count_files <- file.path(
    "counts",
    paste0(sample_table$sample, ".txt")
)

dxd <- DEXSeqDataSetFromHTSeq(
    countFiles = count_files,
    sampleData = sample_table,
    design = ~ sample + exon + condition:exon,
    flattenedfile = flattened_annotation
)
```

The sample and feature identifiers must match the prepared count files.

Estimate size factors and dispersion:

```r
dxd <- estimateSizeFactors(dxd)

dxd <- estimateDispersions(dxd)
```

Perform differential exon usage testing:

```r
dxd <- testForDEU(dxd)
```

Obtain results:

```r
dxr <- DEXSeqResults(dxd)

head(dxr)
```

Export results:

```r
write.csv(
    as.data.frame(dxr),
    "results/DEXSeq/dexseq_results.csv",
    row.names = FALSE
)
```

### 10.5 Interpret DEXSeq output

Important information includes:

- Gene identifier.
- Exon or counting-bin identifier.
- Exon usage statistics.
- Fold-change-related estimates.
- p-value.
- Adjusted p-value.

DEXSeq identifies differential usage of exonic counting bins.

A significant result does not automatically identify a complete transcript isoform or a single specific splicing event.

---

## 11. Alternative splicing event detection using rMATS

rMATS identifies differential alternative splicing events.

It analyses five major event categories:

| Event | Description |
|---|---|
| SE | Skipped exon |
| A5SS | Alternative 5' splice site |
| A3SS | Alternative 3' splice site |
| MXE | Mutually exclusive exons |
| RI | Retained intron |

### 11.1 Main workflow

```text
RNA-seq BAM files
       |
       v
Sample replicate lists
       |
       v
GTF annotation
       |
       v
rMATS analysis
       |
       v
Event-specific output files
       |
       v
PSI and ΔPSI interpretation
       |
       v
FDR filtering
```

### 11.2 Prepare sample lists

Create:

```text
metadata/control_bams.txt
```

Example:

```text
/path/to/Control_1.bam,/path/to/Control_2.bam,/path/to/Control_3.bam
```

Create:

```text
metadata/treated_bams.txt
```

Example:

```text
/path/to/Treated_1.bam,/path/to/Treated_2.bam,/path/to/Treated_3.bam
```

Use the actual sorted BAM file paths.

### 11.3 Run rMATS

Example:

```bash
python rmats.py \
--b1 metadata/control_bams.txt \
--b2 metadata/treated_bams.txt \
--gtf reference/annotation.gtf \
--od results/rMATS \
--tmp logs/rmats_tmp \
--readLength 100 \
--nthread 8 \
--libType fr-unstranded \
-t paired
```

The read length, library type and paired-end settings must match the experiment.

Use the command syntax supported by the installed rMATS version.

### 11.4 Inspect output files

Common output files include:

```text
SE.MATS.JC.txt
SE.MATS.JCEC.txt

A5SS.MATS.JC.txt
A5SS.MATS.JCEC.txt

A3SS.MATS.JC.txt
A3SS.MATS.JCEC.txt

MXE.MATS.JC.txt
MXE.MATS.JCEC.txt

RI.MATS.JC.txt
RI.MATS.JCEC.txt
```

JC represents junction-count-based analysis.

JCEC incorporates junction counts and exon-body counts.

### 11.5 Interpret PSI and ΔPSI

Example:

```text
Control PSI = 0.75
Treated PSI = 0.25

ΔPSI = -0.50
```

This indicates reduced inclusion in the treated condition under the reported contrast convention.

### 11.6 Filter significant events

Example using Python:

```python
import pandas as pd

results = pd.read_csv(
    "results/rMATS/SE.MATS.JC.txt",
    sep="\t"
)

significant = results[
    (results["FDR"] < 0.05) &
    (results["IncLevelDifference"].abs() > 0.10)
]

significant.to_csv(
    "results/rMATS/significant_SE.csv",
    index=False
)
```

The FDR and effect-size thresholds are illustrative.

Apply appropriate thresholds based on the research question and study design.

Repeat the analysis for the other event categories.

---

## 12. Transcript quantification using Salmon

Transcript quantification estimates the abundance of individual transcript isoforms.

Salmon is one option for generating transcript-level abundance estimates.

### 12.1 Build a transcriptome index

```bash
salmon index \
-t reference/transcripts.fa \
-i reference/salmon_index
```

### 12.2 Quantify a sample

```bash
salmon quant \
-i reference/salmon_index \
-l A \
-1 trimmed_data/Control_1_R1.fastq.gz \
-2 trimmed_data/Control_1_R2.fastq.gz \
-p 8 \
--validateMappings \
-o quantification/Control_1
```

Repeat for every sample.

### 12.3 Inspect quantification

```bash
head quantification/Control_1/quant.sf
```

Important columns:

- Name.
- Length.
- EffectiveLength.
- TPM.
- NumReads.

Keep each biological replicate separate.

### 12.4 Check transcript identifiers

Confirm that the transcript identifiers in the quantification results match the transcript annotation and transcript FASTA.

Inconsistent identifiers can affect downstream analysis.

---

## 13. Isoform switching using IsoformSwitchAnalyzeR

IsoformSwitchAnalyzeR analyses changes in relative transcript usage and investigates predicted functional consequences.

### 13.1 Install the package

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("IsoformSwitchAnalyzeR")
```

Load:

```r
library(IsoformSwitchAnalyzeR)
```

### 13.2 Prepare the sample design

```r
design_matrix <- read.csv(
    "metadata/sample_design.csv",
    stringsAsFactors = FALSE
)
```

### 13.3 Import transcript quantification

```r
salmon_quant <- importIsoformExpression(
    parentDir = "quantification"
)
```

Inspect:

```r
names(salmon_quant)

str(salmon_quant)
```

### 13.4 Create the switchAnalyzeRlist

Use the imported count and abundance matrices with the matching annotation and transcript sequences.

```r
mySwitchList <- importRdata(
    isoformCountMatrix = salmon_quant$counts,
    isoformRepExpression = salmon_quant$abundance,
    designMatrix = design_matrix,
    isoformExonAnnoation = "reference/annotation.gtf",
    isoformNtFasta = "reference/transcripts.fa"
)
```

Check the actual returned object components before using them.

The required data structures and function arguments should be confirmed against the installed package version.

### 13.5 Filter low-expression isoforms

```r
mySwitchList <- preFilter(
    mySwitchList
)
```

### 13.6 Perform differential isoform usage testing

DEXSeq-based approach:

```r
mySwitchList <- isoformSwitchTestDEXSeq(
    mySwitchList
)
```

Alternatively, use satuRn:

```r
mySwitchList <- isoformSwitchTestSatuRn(
    mySwitchList
)
```

Choose and document the method appropriate for the analysis.

### 13.7 Analyse ORFs and consequences

```r
mySwitchList <- analyzeORF(
    mySwitchList
)
```

After providing the required annotation, analyse alternative splicing:

```r
mySwitchList <- analyzeAlternativeSplicing(
    mySwitchList
)
```

Analyse predicted consequences:

```r
mySwitchList <- analyzeSwitchConsequences(
    mySwitchList
)
```

### 13.8 Extract summaries

```r
switch_summary <- extractSwitchSummary(
    mySwitchList
)

consequence_summary <- extractConsequenceSummary(
    mySwitchList
)
```

Inspect the summaries:

```r
switch_summary

consequence_summary
```

### 13.9 Visualise switches

```r
switchPlotTopSwitches(
    mySwitchList
)
```

The availability and exact arguments of plotting and annotation functions depend on the installed package version.

---

## 14. Integrate the analysis results

The three tools provide different levels of information.

### 14.1 DEXSeq results

Identify exons or exon counting bins with differential usage.

### 14.2 rMATS results

Identify defined alternative splicing events and estimate their inclusion changes.

### 14.3 IsoformSwitchAnalyzeR results

Identify transcript-level usage changes and investigate predicted functional consequences.

### 14.4 Compare candidate genes

Create a summary table.

Example:

| Gene | DEXSeq | rMATS | IsoformSwitchAnalyzeR |
|---|---|---|---|
| Gene A | Differential exon usage | SE detected | Isoform switch |
| Gene B | Differential exon usage | No event detected | No significant switch |
| Gene C | No significant exon | A3SS detected | Isoform switch |

The table is illustrative.

The presence of a result in the same gene does not prove that the tools identified the same molecular event.

Check transcript structures and genomic coordinates before matching findings.

### 14.5 Prepare a candidate event table

A useful integrated table can include:

| Column | Description |
|---|---|
| Gene ID | Gene identifier |
| Gene name | Gene symbol |
| Event type | SE, RI, A5SS, A3SS or MXE |
| Chromosome | Genomic chromosome |
| Coordinates | Event location |
| ΔPSI | Change in inclusion |
| FDR | Adjusted statistical significance |
| Transcript IDs | Associated transcript isoforms |
| dIF | Change in isoform fraction |
| ORF consequence | Predicted coding effect |
| Domain consequence | Predicted protein-domain effect |
| Validation status | Whether experimentally validated |

This table provides a useful starting point for candidate prioritisation.

---

## 15. Prioritise candidate splicing events

Not all significant splicing events are equally important.

Prioritise candidates using multiple criteria.

### 15.1 Statistical evidence

Consider:

- FDR.
- p-value.
- Effect size.
- Consistency across biological replicates.

### 15.2 Transcript evidence

Consider:

- Transcript expression.
- Exon-junction support.
- Transcript annotation.
- Isoform abundance.
- Alternative transcript structures.

### 15.3 Functional evidence

Consider:

- Coding sequence changes.
- Reading-frame changes.
- Premature stop codons.
- Predicted NMD susceptibility.
- Protein-domain changes.
- UTR changes.

### 15.4 Biological relevance

Consider whether the affected gene is relevant to the biological process under investigation.

For developmental biology, possible areas include:

- Embryonic development.
- Cell differentiation.
- Stem-cell maintenance.
- Cell-fate decisions.
- Implantation.
- Placental development.
- Tissue regeneration.

Do not prioritise genes only because their names are associated with a particular biological pathway.

Investigate the actual evidence.

---

## 16. Functional interpretation

Alternative splicing can influence the structure and properties of RNA and protein products.

### 16.1 Exon inclusion and exclusion

An exon may be included in one transcript isoform and excluded from another.

Possible consequences:

- Different protein lengths.
- Loss of amino acid sequences.
- Changes in protein domains.
- Changes in reading frame.

### 16.2 Intron retention

Retained introns may influence:

- Transcript processing.
- Nuclear export.
- Translation.
- RNA stability.
- NMD susceptibility.

### 16.3 Alternative splice sites

Alternative 5' or 3' splice sites can change exon boundaries.

This may alter coding sequences or regulatory regions.

### 16.4 Protein-domain changes

Changes in transcript structure may alter predicted protein domains.

However, computational domain prediction does not confirm protein activity or loss of function.

### 16.5 UTR changes

Changes in untranslated regions may affect RNA regulation.

Possible consequences include changes in:

- mRNA stability.
- Translation.
- RNA localisation.
- Regulatory binding sites.

These effects require further evidence.

---

## 17. Experimental validation

Computational analysis identifies candidate splicing changes.

Experimental validation is needed to confirm important findings.

### 17.1 RT-PCR

RT-PCR can investigate exon inclusion and skipping.

Primers can be designed around the candidate alternative exon.

The resulting products may differ in size depending on the splicing pattern.

### 17.2 RT-qPCR

Isoform-specific RT-qPCR can quantify selected transcript isoforms.

Primer design should distinguish the intended transcript from related isoforms.

### 17.3 Sanger sequencing

Sequencing the RT-PCR product can confirm the exon junction structure.

### 17.4 Long-read RNA sequencing

Long-read sequencing can provide evidence for complete transcript structures.

This is particularly useful when multiple alternative splicing events occur within the same gene.

### 17.5 Protein-level validation

When the predicted consequence concerns protein structure or abundance, consider:

- Western blotting.
- Mass spectrometry.
- Targeted proteomics.
- Functional assays.

Select the validation method according to the biological hypothesis.

---

## 18. Visualisation and reporting

Visualisation makes alternative splicing results easier to interpret.

### 18.1 Useful plots

| Plot | Purpose |
|---|---|
| Volcano plot | Show statistical significance and effect size |
| PSI comparison plot | Compare exon inclusion between conditions |
| Transcript structure plot | Show alternative transcript structures |
| Isoform usage plot | Show relative transcript abundance |
| Heatmap | Show patterns across samples |
| Protein-domain diagram | Show predicted structural differences |

### 18.2 Suggested figure organisation

```text
Figure 1: RNA-seq quality-control summary

Figure 2: Differential exon usage results

Figure 3: Distribution of rMATS event categories

Figure 4: PSI changes in selected alternative splicing events

Figure 5: Differential isoform usage

Figure 6: Predicted functional consequences

Figure 7: Selected transcript structure and protein-domain diagrams
```

Only include figures that answer a clear biological question.

### 18.3 Result tables

Save separate result tables for each method.

Suggested filenames:

```text
results/DEXSeq/dexseq_results.csv

results/rMATS/significant_SE.csv

results/rMATS/significant_RI.csv

results/rMATS/significant_A5SS.csv

results/rMATS/significant_A3SS.csv

results/rMATS/significant_MXE.csv

results/IsoformSwitchAnalyzeR/switch_summary.csv
```

Also save the integrated candidate table.

---

## 19. Troubleshooting

### Problem 1: Low RNA-seq alignment rate

Possible causes:

- Poor sequencing quality.
- Contamination.
- Incorrect reference genome.
- Incorrect read format.
- Adapter contamination.
- Incorrect paired-end input order.

Actions:

1. Review FastQC reports.
2. Check trimming results.
3. Confirm reference genome compatibility.
4. Check sample read files.
5. Inspect STAR alignment summaries.

### Problem 2: rMATS produces few events

Possible causes:

- Low sequencing depth.
- Limited biological replication.
- Poor alignment quality.
- Incorrect annotation.
- Low expression of affected genes.
- Strict event filtering.

Actions:

1. Check BAM files.
2. Review alignment statistics.
3. Confirm GTF compatibility.
4. Check library type.
5. Review read length.
6. Inspect event-level read support.

### Problem 3: DEXSeq identifies many differential exons

Possible causes:

- Broad differences in exon usage.
- Incorrect count annotation.
- Incorrect experimental design.
- Strong batch effects.
- Inconsistent sample information.

Actions:

1. Check the flattened annotation.
2. Verify count files.
3. Review the design formula.
4. Check sample identifiers.
5. Inspect biological replicates.

### Problem 4: Salmon transcript estimates are uncertain

Possible causes:

- Similar transcript sequences.
- Low read depth.
- Incomplete transcriptome annotation.
- Low transcript abundance.
- Ambiguous read assignments.

Actions:

1. Check transcriptome reference.
2. Review mapping and quantification statistics.
3. Inspect transcript expression.
4. Compare candidate transcript structures.
5. Consider additional sequencing evidence.

### Problem 5: IsoformSwitchAnalyzeR import fails

Possible causes:

- Inconsistent transcript identifiers.
- Missing quantification files.
- Incorrect sample directory structure.
- Incompatible GTF and FASTA.
- Incorrect sample design.
- Unsupported input format.

Actions:

1. Inspect `quant.sf`.
2. Check sample identifiers.
3. Inspect the design matrix.
4. Confirm annotation compatibility.
5. Review the installed package documentation.

### Problem 6: Functional consequence analysis is incomplete

Possible causes:

- Missing ORF information.
- Missing protein sequences.
- External annotation not supplied.
- Incorrect transcript identifiers.
- Incomplete transcript annotation.

Actions:

1. Confirm transcript sequence availability.
2. Review ORF prediction.
3. Check external annotation files.
4. Verify transcript-to-protein relationships.
5. Document unavailable consequences.

### Problem 7: Results differ between tools

Possible causes:

- Different statistical models.
- Different analysis levels.
- Different event definitions.
- Different input requirements.
- Different transcript annotations.
- Different filtering thresholds.

Actions:

1. Compare the biological question addressed by each tool.
2. Check the gene identifiers.
3. Compare genomic coordinates.
4. Check transcript structures.
5. Review read evidence.
6. Avoid treating all results as equivalent.

### Problem 8: No significant results

Possible causes:

- No strong splicing differences.
- Low sequencing depth.
- High biological variability.
- Limited statistical power.
- Strict filtering.
- Inadequate annotation.

A result with no significant events is still a valid outcome if the analysis was performed correctly.

Do not change thresholds repeatedly just to obtain significant results.

---

## 20. Reproducibility

A reproducible analysis should preserve the information required to repeat the workflow.

### 20.1 Record software versions

In the Linux terminal:

```bash
fastqc --version

STAR --version

samtools --version

salmon --version
```

Check the Python version:

```bash
python --version
```

In R:

```r
R.version.string

packageVersion("DEXSeq")

packageVersion("IsoformSwitchAnalyzeR")
```

For rMATS, check the installed version using its supported command-line option or installation documentation.

### 20.2 Save package information

In R:

```r
writeLines(
    capture.output(sessionInfo()),
    "results/R_sessionInfo.txt"
)
```

### 20.3 Save command logs

Use log files to preserve tool output.

Example:

```bash
salmon quant \
-i reference/salmon_index \
-l A \
-1 trimmed_data/Control_1_R1.fastq.gz \
-2 trimmed_data/Control_1_R2.fastq.gz \
-p 8 \
--validateMappings \
-o quantification/Control_1 \
> logs/Control_1_salmon.log 2>&1
```

### 20.4 Preserve original data

Keep:

- Original FASTQ files.
- Trimmed FASTQ files.
- Reference genome.
- GTF annotation.
- Transcript FASTA.
- BAM files.
- Quantification files.
- Count matrices.
- Analysis scripts.
- Final result tables.
- Plots.
- Software version information.

Avoid overwriting original inputs.

---

## 21. Suggested final project structure

```text
Alternative_Splicing_Project/
|
|-- raw_data/
|
|-- trimmed_data/
|
|-- qc/
|   |-- fastqc/
|   |-- multiqc_report/
|
|-- reference/
|   |-- genome.fa
|   |-- annotation.gtf
|   |-- transcripts.fa
|   |-- STAR_index/
|   |-- salmon_index/
|
|-- alignment/
|   |-- BAM_files/
|   |-- BAM_indexes/
|
|-- counts/
|   |-- DEXSeq/
|
|-- quantification/
|   |-- Control_1/
|   |-- Control_2/
|   |-- Control_3/
|   |-- Treated_1/
|   |-- Treated_2/
|   |-- Treated_3/
|
|-- metadata/
|   |-- sample_design.csv
|   |-- control_bams.txt
|   |-- treated_bams.txt
|
|-- scripts/
|   |-- quality_control.sh
|   |-- trimming.sh
|   |-- alignment.sh
|   |-- dexseq_analysis.R
|   |-- rmats_analysis.sh
|   |-- salmon_quantification.sh
|   |-- isoform_switch_analysis.R
|   |-- integrate_results.R
|
|-- results/
|   |-- DEXSeq/
|   |-- rMATS/
|   |-- IsoformSwitchAnalyzeR/
|   |-- integrated_results/
|
|-- plots/
|
|-- logs/
|
|-- report/
|
|-- README.md
```

The exact structure can be modified according to the project size and computational environment.

---

## 22. Final reporting checklist

### Experimental design

- [ ] Research question defined.
- [ ] Conditions identified.
- [ ] Biological replicates documented.
- [ ] Sample metadata checked.

### Data preparation

- [ ] FASTQ files checked.
- [ ] FastQC completed.
- [ ] MultiQC report generated.
- [ ] Trimming performed where necessary.
- [ ] Reference genome selected.
- [ ] GTF annotation selected.
- [ ] Transcript FASTA selected.

### Alignment and quantification

- [ ] RNA-seq reads aligned.
- [ ] BAM files sorted and indexed.
- [ ] Alignment statistics checked.
- [ ] DEXSeq count files prepared.
- [ ] rMATS sample lists prepared.
- [ ] Transcript quantification completed.

### Statistical analysis

- [ ] DEXSeq analysis completed where required.
- [ ] rMATS analysis completed where required.
- [ ] IsoformSwitchAnalyzeR analysis completed where required.
- [ ] Filtering criteria documented.
- [ ] Statistical thresholds documented.
- [ ] Multiple-testing correction considered.

### Functional interpretation

- [ ] Candidate events reviewed.
- [ ] Transcript structures examined.
- [ ] ORF consequences investigated.
- [ ] Protein-domain consequences reviewed.
- [ ] Biological relevance assessed.
- [ ] Limitations documented.

### Reporting

- [ ] Final result tables saved.
- [ ] Figures generated.
- [ ] Software versions recorded.
- [ ] Commands and parameters documented.
- [ ] Reproducibility information saved.
- [ ] Experimental validation requirements described.

---

## 23. Chapter summary

This chapter brought together the complete alternative splicing analysis workflow.

The main stages were:

1. Define the biological research question.
2. Prepare the experimental design and metadata.
3. Organise the project directory.
4. Perform RNA-seq quality control.
5. Trim reads where necessary.
6. Prepare reference genome and annotation files.
7. Align reads using a splice-aware aligner.
8. Analyse differential exon usage using DEXSeq.
9. Detect alternative splicing events using rMATS.
10. Quantify transcript abundance using Salmon.
11. Analyse transcript isoform switching using IsoformSwitchAnalyzeR.
12. Integrate results from different tools.
13. Investigate predicted functional consequences.
14. Prioritise candidate events.
15. Validate important findings experimentally.
16. Prepare a reproducible report.

The central principle is that alternative splicing can be investigated at several levels.

DEXSeq focuses on exon usage, rMATS focuses on defined splicing events, and IsoformSwitchAnalyzeR focuses on transcript isoform usage and predicted functional consequences.

Together, these methods provide complementary information about transcript regulation.

---

## 24. Folder 06 completion

Folder 06: Alternative Splicing and Isoforms is now complete.

The folder contains eight chapters:

1. Introduction to Alternative Splicing and Isoforms.
2. Alternative Splicing Mechanisms and Event Types.
3. RNA-seq Data Preparation for Splicing Analysis.
4. Differential Exon Usage Using DEXSeq.
5. Alternative Splicing Event Detection Using rMATS.
6. Transcript Quantification and Isoform Switching Using IsoformSwitchAnalyzeR.
7. Comparing Splicing Tools and Interpreting Functional Consequences.
8. End-to-End Alternative Splicing Workflow, Reporting and Troubleshooting.

The folder progresses from the biological principles of alternative splicing to practical analysis, interpretation and reporting.

---

## 25. References and documentation

- DEXSeq: https://bioconductor.org/packages/DEXSeq/
- rMATS: https://github.com/Xinglab/rmats-turbo
- IsoformSwitchAnalyzeR: https://bioconductor.org/packages/IsoformSwitchAnalyzeR/
- Salmon: https://salmon.readthedocs.io/
- STAR: https://github.com/alexdobin/STAR
- HISAT2: https://daehwankimlab.github.io/hisat2/
- SAMtools: https://www.htslib.org/
- FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
- MultiQC: https://multiqc.info/
- Cutadapt: https://cutadapt.readthedocs.io/
- fastp: https://github.com/OpenGene/fastp
- Bioconductor: https://bioconductor.org/
- Ensembl: https://www.ensembl.org/
- GENCODE: https://www.gencodegenes.org/
