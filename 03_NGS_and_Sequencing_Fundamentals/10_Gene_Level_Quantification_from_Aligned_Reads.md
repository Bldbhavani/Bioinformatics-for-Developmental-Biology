
# 10. Gene-Level Quantification from Aligned Reads

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why aligned RNA-seq reads need to be quantified.
- Understand the difference between read alignment and read quantification.
- Explain how sequencing reads are assigned to genes.
- Understand the relationship between genes, exons and transcripts in a GTF annotation file.
- Identify the main inputs required for gene-level quantification.
- Use featureCounts to generate gene-level read counts.
- Understand the basic workflow of HTSeq-count.
- Distinguish single-end and paired-end counting.
- Understand stranded and unstranded RNA-seq libraries.
- Interpret read-assignment statistics.
- Generate a gene-level count matrix for multiple samples.
- Understand why raw counts are used for differential expression analysis.
- Identify common quantification errors and troubleshooting steps.

---

## 2. What is gene-level quantification?

After RNA-seq reads have been aligned to a reference genome, the next step is to determine how many reads are associated with each gene.

This process is called **gene-level quantification** or **read summarisation**.

During RNA-seq:

1. RNA is extracted from biological samples.
2. RNA is converted into cDNA.
3. Sequencing produces millions of reads.
4. Reads are aligned to a reference genome.
5. Aligned reads are assigned to genomic features.
6. The number of reads assigned to each gene is calculated.

The result is a **gene-level count table**.

This table contains the number of sequencing reads or fragments assigned to each gene in each sample.

### 2.1 Why is gene-level quantification necessary?

Alignment tells us where sequencing reads originate.

However, alignment alone does not provide a simple table describing how many reads are associated with each gene.

Gene-level quantification summarises the aligned reads into gene-level measurements.

For example:

| Gene | Sample A | Sample B | Sample C |
|---|---:|---:|---:|
| ACTB | 1500 | 1650 | 1580 |
| GAPDH | 1200 | 1300 | 1250 |
| LAMA3 | 250 | 480 | 520 |
| MKI67 | 80 | 300 | 450 |
| SOX2 | 100 | 120 | 110 |

The values above are illustrative raw counts.

This count matrix can be used for downstream analyses such as:

- Differential gene expression.
- Gene expression comparisons.
- Pathway enrichment.
- Gene set enrichment analysis.
- Biological interpretation of experimental conditions.

### 2.2 Where does quantification fit in the RNA-seq workflow?

```text
Biological samples
        |
        v
RNA extraction
        |
        v
Library preparation
        |
        v
Sequencing
        |
        v
FASTQ files
        |
        v
Read quality control
        |
        v
Read trimming (if required)
        |
        v
Read alignment
        |
        v
SAM/BAM files
        |
        v
Gene-level quantification
        |
        v
Raw gene count matrix
        |
        v
Differential expression analysis
        |
        v
Pathway and functional analysis
```

Gene-level quantification connects the alignment stage with downstream gene expression analysis.

---

## 3. How are reads assigned to genes?

To understand gene-level quantification, it is important to understand how genes are represented in a reference genome annotation.

A gene may contain several exons separated by introns.

During RNA processing, introns are usually removed from mature messenger RNA.

RNA-seq reads derived from mature RNA therefore commonly align to exonic regions.

A gene annotation file provides the genomic positions of these features.

### 3.1 Understanding genes and exons

Consider a simplified gene structure:

```text
Gene A

|----------- Gene region -----------|

       Exon 1       Exon 2       Exon 3
      |------|     |------|     |------|

------|------|-----|------|-----|------|------
      |      |     |      |     |      |
      |      |     |      |     |      |
```

The gene consists of several exons.

For gene-level quantification, reads overlapping the exons belonging to the same gene are generally combined into one gene-level count.

### 3.2 Feature and meta-feature

These terms are important when using featureCounts.

**Feature:**

A genomic interval that is counted individually.

For RNA-seq, an exon is commonly treated as a feature.

**Meta-feature:**

A collection of related features grouped together.

For gene-level quantification, all exons belonging to the same gene can be grouped into one meta-feature.

Example:

| Gene ID | Exon ID |
|---|---|
| Gene A | Exon 1 |
| Gene A | Exon 2 |
| Gene A | Exon 3 |
| Gene B | Exon 1 |
| Gene B | Exon 2 |

For gene-level quantification:

- Exons 1, 2 and 3 of Gene A are grouped together.
- Exons 1 and 2 of Gene B are grouped together.

The reads assigned to the exons of each gene are summarised into a gene-level count.

### 3.3 Gene-level versus exon-level quantification

| Quantification level | What is counted? | Common application |
|---|---|---|
| Gene-level | Reads assigned to genes | Differential gene expression |
| Exon-level | Reads assigned to individual exons | Differential exon usage |
| Transcript-level | Reads or fragments assigned to transcripts | Transcript abundance and isoform analysis |

These approaches answer different biological questions.

For example:

- Gene-level analysis asks whether the overall expression of a gene changes.
- Exon-level analysis asks whether particular exons show changes in usage.
- Transcript-level analysis investigates the abundance of individual transcript isoforms.

**Important:** Gene-level counts do not provide a complete description of alternative splicing or transcript isoform abundance.

---

## 4. Required input files

Gene-level quantification generally requires two major inputs.

### 4.1 Input 1: Aligned reads

The aligned reads are usually supplied as BAM files.

Example:

```text
SampleA.sorted.bam
SampleB.sorted.bam
SampleC.sorted.bam
```

These files contain the genomic positions of aligned sequencing reads.

For routine gene-level counting, use suitable alignment files generated with an appropriate RNA-seq aligner.

STAR and HISAT2 are commonly used for genomic RNA-seq alignment.

### 4.2 Input 2: Gene annotation

Gene annotation provides information about the locations and identities of genes and their genomic features.

Common annotation formats include:

- GTF: Gene Transfer Format.
- GFF3: General Feature Format version 3.

Example:

```text
annotation.gtf
```

The annotation file contains information such as:

- Chromosome or reference sequence.
- Feature type.
- Genomic start position.
- Genomic end position.
- Strand.
- Gene identifier.
- Transcript identifier.
- Gene name.

### 4.3 Example GTF structure

A simplified GTF record looks like this:

```text
chr1    annotation    exon    1000    1200    .    +    .    gene_id "GeneA"; transcript_id "TranscriptA";
```

The nine GTF columns are:

| Column | Information |
|---|---|
| 1 | Reference sequence or chromosome |
| 2 | Source |
| 3 | Feature type |
| 4 | Start position |
| 5 | End position |
| 6 | Score |
| 7 | Strand |
| 8 | Frame |
| 9 | Attributes |

For RNA-seq gene-level counting, the feature type is commonly `exon`.

The gene identifier is commonly stored in the `gene_id` attribute.

### 4.4 Why must the annotation match the reference genome?

The BAM file contains alignments against a particular reference genome.

The annotation file describes genomic coordinates for a particular reference assembly.

They must be compatible.

For example, if reads were aligned to GRCh38, use an annotation compatible with GRCh38.

Do not combine:

- BAM aligned to GRCh37.
- GTF annotation from GRCh38.

This can result in incorrect or missing read assignments.

### 4.5 Check chromosome naming conventions

Different annotation sources may use different chromosome naming conventions.

Example:

```text
chr1
chr2
chr3
```

Another file may use:

```text
1
2
3
```

Although these may refer to the same chromosomes, the names do not match exactly.

Check chromosome names in both files before quantification.

---

## 5. Common gene-level quantification tools

Several tools can assign aligned reads to genomic features.

Commonly used tools include:

1. featureCounts.
2. HTSeq-count.
3. Rsubread.

### 5.1 featureCounts

featureCounts is a read summarisation program included in the Subread package.

It can assign aligned reads to genomic features such as:

- Genes.
- Exons.
- Promoters.
- Genomic regions.
- Other annotated intervals.

For RNA-seq, it is commonly used to calculate gene-level counts.

Important characteristics:

- Accepts SAM and BAM alignment files.
- Supports GTF and SAF annotation formats.
- Supports single-end and paired-end data.
- Supports strand-specific counting.
- Can count at feature or meta-feature level.
- Produces read-assignment statistics.
- Can process multiple samples in one command.

### 5.2 HTSeq-count

HTSeq-count is another tool used to assign aligned reads to genomic features.

It commonly uses:

- BAM or SAM alignment files.
- GTF annotation files.

Important characteristics:

- Supports gene-level counting.
- Supports exon-level counting.
- Provides different modes for resolving overlapping features.
- Reports reads that could not be assigned.
- Supports stranded and unstranded RNA-seq libraries.

### 5.3 Rsubread

Rsubread is a Bioconductor package for working with sequencing data.

It provides access to featureCounts functionality within R.

It is useful when building an RNA-seq workflow directly in R.

### 5.4 Comparison

| Tool | Main purpose | Input | Output |
|---|---|---|---|
| featureCounts | Read summarisation | BAM + GTF | Gene count table |
| HTSeq-count | Read counting | BAM + GTF | Gene count table |
| Rsubread | Alignment and read summarisation in R | FASTQ/BAM + annotation | Alignment/count results |

For the practical command-line workflow in this chapter, we will use featureCounts.

---

## 6. Preparing the working directory

Example project structure:

```text
NGS_Project/
│
├── reference/
│   ├── reference.fa
│   └── annotation.gtf
│
├── raw_data/
│
├── trimmed_data/
│
├── alignment/
│   ├── SampleA.sorted.bam
│   ├── SampleA.sorted.bam.bai
│   ├── SampleB.sorted.bam
│   ├── SampleB.sorted.bam.bai
│   ├── SampleC.sorted.bam
│   └── SampleC.sorted.bam.bai
│
├── quantification/
│
├── qc/
│
├── logs/
│
└── results/
```

Move to the project directory:

```bash
cd ~/NGS_Project
```

Create the quantification directory:

```bash
mkdir -p quantification
```

Check the BAM files:

```bash
ls -lh alignment/
```

Check the annotation file:

```bash
ls -lh reference/annotation.gtf
```

Confirm that the annotation corresponds to the same genome assembly used for alignment.

---

## 7. Installing featureCounts

featureCounts is distributed as part of the Subread package.

On Ubuntu, try:

```bash
sudo apt update
sudo apt install subread
```

Check whether featureCounts is available:

```bash
featureCounts -v
```

To display the available options:

```bash
featureCounts -h
```

If the package is unavailable or the installed version is unsuitable, use the official Subread installation instructions:

https://subread.sourceforge.net/

Record the software version used for the analysis.

---

## 8. Understanding important featureCounts parameters

Before running featureCounts, it is important to understand its main parameters.

| Parameter | Purpose |
|---|---|
| `-T` | Number of threads |
| `-a` | Annotation file |
| `-o` | Output count file |
| `-t` | Feature type to count |
| `-g` | Attribute used to group features |
| `-s` | Strandedness setting |
| `-p` | Indicates paired-end input |
| `--countReadPairs` | Counts read pairs as fragments |
| `-B` | Requires both ends of a pair to be successfully aligned |
| `-C` | Excludes chimeric fragments |
| `-Q` | Minimum mapping quality |
| `-O` | Allows assignment to multiple overlapping features |

The correct parameter settings depend on the sequencing library and analysis objective.

### 8.1 Feature type: `-t exon`

For RNA-seq gene-level counting, exon features are commonly used.

```bash
-t exon
```

This tells featureCounts to use records labelled `exon` in the annotation file.

### 8.2 Grouping attribute: `-g gene_id`

```bash
-g gene_id
```

This tells featureCounts to group the exon features according to their gene identifier.

All exons associated with the same gene are summarised into a gene-level count.

### 8.3 Annotation file: `-a`

```bash
-a reference/annotation.gtf
```

This specifies the GTF annotation file.

### 8.4 Output file: `-o`

```bash
-o quantification/gene_counts.txt
```

This specifies where the count table will be written.

### 8.5 Threads: `-T`

```bash
-T 8
```

This requests eight threads.

Choose a suitable number according to available system resources.

---

## 9. Understanding strandedness

Strandedness is one of the most important settings in RNA-seq quantification.

RNA-seq libraries can be:

- Unstranded.
- Forward-stranded.
- Reverse-stranded.

The correct setting depends on the library preparation protocol.

### 9.1 What is a stranded RNA-seq library?

During RNA-seq library preparation, some protocols preserve information about the original RNA strand.

This allows the analysis to distinguish reads originating from opposite strands.

Other protocols do not preserve this information.

### 9.2 Unstranded libraries

In unstranded libraries, the original RNA strand cannot reliably be determined from the read orientation.

featureCounts uses:

```bash
-s 0
```

### 9.3 Forward-stranded libraries

For forward-stranded data:

```bash
-s 1
```

### 9.4 Reverse-stranded libraries

For reverse-stranded data:

```bash
-s 2
```

### 9.5 Comparison

| featureCounts option | Meaning |
|---|---|
| `-s 0` | Unstranded |
| `-s 1` | Forward-stranded |
| `-s 2` | Reverse-stranded |

**Important:** Do not guess the strandedness setting.

Check the library preparation documentation or experimental protocol.

An incorrect strandedness setting can result in many reads being assigned to the wrong features or not being assigned at all.

---

## 10. Practical workflow 1: Single-end RNA-seq quantification

This example demonstrates gene-level counting for single-end RNA-seq data.

### 10.1 Required input files

- `SampleA.sorted.bam`
- `annotation.gtf`

### 10.2 Run featureCounts

```bash
featureCounts \
-T 8 \
-s 0 \
-t exon \
-g gene_id \
-a reference/annotation.gtf \
-o quantification/SampleA_counts.txt \
alignment/SampleA.sorted.bam
```

Explanation:

- `-T 8`: Uses eight threads.
- `-s 0`: Assumes an unstranded library.
- `-t exon`: Uses exon features.
- `-g gene_id`: Groups exons by gene identifier.
- `-a`: Specifies the annotation file.
- `-o`: Specifies the output file.

The command assumes an unstranded library.

If the experiment is forward-stranded or reverse-stranded, change `-s` accordingly.

### 10.3 Check the output

```bash
ls -lh quantification/
```

Two important outputs are generated:

```text
SampleA_counts.txt
SampleA_counts.txt.summary
```

The main file contains gene-level counts.

The summary file contains read-assignment statistics.

---

## 11. Practical workflow 2: Paired-end RNA-seq quantification

Paired-end sequencing produces two reads from each original DNA fragment.

The two files are commonly named:

- R1: Forward read.
- R2: Reverse read.

For gene-level expression quantification, the read pair generally represents one sequenced fragment.

Therefore, paired-end RNA-seq should usually count fragments rather than counting both mates as independent observations.

### 11.1 Required input

```text
SampleA.sorted.bam
annotation.gtf
```

The BAM file contains both mates and their alignment information.

### 11.2 Run featureCounts

```bash
featureCounts \
-T 8 \
-p \
--countReadPairs \
-s 0 \
-t exon \
-g gene_id \
-a reference/annotation.gtf \
-o quantification/SampleA_paired_counts.txt \
alignment/SampleA.sorted.bam
```

Explanation:

| Parameter | Meaning |
|---|---|
| `-p` | Indicates paired-end data |
| `--countReadPairs` | Counts read pairs as fragments |
| `-s 0` | Unstranded library |
| `-t exon` | Counts exon features |
| `-g gene_id` | Summarises at gene level |

**Important:** The exact paired-end options depend on the featureCounts version. Check `featureCounts -h` and the documentation for the installed version.

### 11.3 Require both ends to be aligned

The `-B` option can be used when the analysis requires both ends of a fragment to be successfully aligned.

Example:

```bash
featureCounts \
-T 8 \
-p \
--countReadPairs \
-B \
-s 0 \
-t exon \
-g gene_id \
-a reference/annotation.gtf \
-o quantification/SampleA_both_ends_counts.txt \
alignment/SampleA.sorted.bam
```

This is a stricter counting choice.

Use it only when it matches the intended analysis.

---

## 12. Practical workflow 3: Quantifying multiple samples together

In a real RNA-seq experiment, several biological samples are usually analysed.

Instead of running featureCounts separately for every sample, multiple BAM files can be supplied in a single command.

### 12.1 Example input files

```text
SampleA.sorted.bam
SampleB.sorted.bam
SampleC.sorted.bam
SampleD.sorted.bam
```

### 12.2 Run featureCounts

For paired-end data:

```bash
featureCounts \
-T 8 \
-p \
--countReadPairs \
-s 0 \
-t exon \
-g gene_id \
-a reference/annotation.gtf \
-o quantification/all_samples_counts.txt \
alignment/SampleA.sorted.bam \
alignment/SampleB.sorted.bam \
alignment/SampleC.sorted.bam \
alignment/SampleD.sorted.bam
```

The command produces one combined count table.

Each sample contributes a separate count column.

### 12.3 Example count matrix

| Gene ID | Sample A | Sample B | Sample C | Sample D |
|---|---:|---:|---:|---:|
| GeneA | 150 | 180 | 300 | 320 |
| GeneB | 500 | 450 | 600 | 590 |
| GeneC | 80 | 100 | 200 | 220 |
| GeneD | 1200 | 1150 | 900 | 950 |

The values are illustrative.

This matrix is the starting point for many bulk RNA-seq differential expression workflows.

### 12.4 Why process samples together?

Processing multiple samples using the same annotation and counting settings helps maintain consistency.

It also makes it easier to create a combined gene count matrix.

---

## 13. Understanding the featureCounts output

featureCounts produces a count table and a summary file.

### 13.1 Main count table

The output usually includes columns such as:

- Gene identifier.
- Chromosome.
- Start position.
- End position.
- Strand.
- Length.
- Sample count columns.

Example:

```text
Geneid    Chr    Start    End    Strand    Length    SampleA
GeneA     chr1   1000     2500   +         1500      250
GeneB     chr1   4000     6000   -         2000      500
GeneC     chr2   7000     9000   +         2000      120
```

The example is simplified.

The count column contains the number of reads or fragments assigned to the corresponding gene.

### 13.2 Summary file

The summary file reports how the input reads or fragments were assigned.

Common categories include:

| Category | Meaning |
|---|---|
| Assigned | Reads/fragments assigned to features |
| Unassigned_Unmapped | Unmapped reads |
| Unassigned_Read_Type | Input read type did not match the counting setup |
| Unassigned_Singleton | One mate mapped while the other did not, under relevant paired-end settings |
| Unassigned_MappingQuality | Reads below the selected mapping-quality threshold |
| Unassigned_Chimera | Chimeric fragments excluded under the selected settings |
| Unassigned_FragmentLength | Fragments outside selected length constraints |
| Unassigned_Duplicate | Duplicate records excluded under relevant settings |
| Unassigned_MultiMapping | Reads with multiple reported alignments |
| Unassigned_Secondary | Secondary alignments |
| Unassigned_NonSplit | Relevant to split-read handling |
| Unassigned_NoFeatures | Reads did not overlap an annotated feature |
| Unassigned_Overlapping_Length | Reads did not meet the required overlap length |
| Unassigned_Ambiguity | Reads overlapped multiple features or genes ambiguously |

The exact categories depend on the featureCounts version and command options.

### 13.3 Check the summary

```bash
cat quantification/all_samples_counts.txt.summary
```

### 13.4 Why is the assigned percentage important?

The assigned percentage indicates how much of the alignment data could be assigned to the selected genomic features.

A low assigned percentage may indicate:

- Incorrect annotation.
- Incorrect genome assembly.
- Incompatible chromosome names.
- Incorrect strandedness.
- Reads mapping outside annotated genes.
- Poor alignment quality.
- Incorrect paired-end settings.
- High levels of ambiguous mapping.

A high assignment percentage does not automatically guarantee a good experiment.

Interpret the result alongside alignment QC and experimental information.

---

## 14. Understanding overlapping reads

A read can overlap more than one genomic feature.

This can happen when:

- Two genes overlap.
- Genes are located on opposite strands.
- Exons from different genes overlap.
- A read spans a region shared by multiple annotated features.

Quantification tools need rules to decide how these reads should be assigned.

### 14.1 Unique assignment

A read that overlaps only one gene can generally be assigned to that gene.

### 14.2 Ambiguous assignment

A read that overlaps multiple genes may be considered ambiguous.

By default, featureCounts does not assign such reads to multiple genes.

### 14.3 Multi-overlap option

The `-O` option allows reads to be assigned to all overlapping features or meta-features.

Example:

```bash
featureCounts \
-T 8 \
-O \
-t exon \
-g gene_id \
-a reference/annotation.gtf \
-o quantification/counts_overlap.txt \
alignment/SampleA.sorted.bam
```

This changes the counting strategy.

A read can contribute to more than one gene count, so the sum of counts may exceed the number of unique fragments.

Do not use this option without understanding its effect on the downstream analysis.

### 14.4 Multi-mapping reads

Multi-mapping reads align to more than one genomic location.

They may arise from:

- Repetitive sequences.
- Gene families.
- Duplicated genomic regions.
- Similar transcript sequences.

Counting tools have different options for handling these reads.

The default behaviour generally avoids assigning a read multiple times without an explicit setting.

---

## 15. HTSeq-count workflow

HTSeq-count is an alternative to featureCounts.

It can assign aligned reads to genes using a GTF annotation file.

### 15.1 Installation

HTSeq can be installed in a suitable Python environment.

One approach is to use a Conda environment:

```bash
conda create -n htseq_env python=3.11 -y
```

Activate the environment:

```bash
conda activate htseq_env
```

Install HTSeq:

```bash
conda install -c bioconda htseq -y
```

Check the version:

```bash
htseq-count --version
```

If Conda is not installed, follow the official HTSeq installation instructions.

Documentation:

https://htseq.readthedocs.io/

### 15.2 Single-end counting

Example:

```bash
htseq-count \
-f bam \
-r pos \
-s no \
-t exon \
-i gene_id \
alignment/SampleA.sorted.bam \
reference/annotation.gtf \
> quantification/SampleA_htseq_counts.txt
```

Explanation:

| Parameter | Meaning |
|---|---|
| `-f bam` | Input is BAM format |
| `-r pos` | Input is position-sorted |
| `-s no` | Unstranded library |
| `-t exon` | Uses exon features |
| `-i gene_id` | Groups exons by gene identifier |

The `-s no` setting is appropriate only for an unstranded library.

For stranded libraries, use the correct `yes` or `reverse` setting according to the protocol.

### 15.3 Paired-end counting

For paired-end data, HTSeq-count must know that the two reads belong to the same fragment.

A paired-end command for a coordinate-sorted BAM is:

```bash
htseq-count \
-f bam \
-r pos \
-s no \
-t exon \
-i gene_id \
alignment/SampleA.sorted.bam \
reference/annotation.gtf \
> quantification/SampleA_htseq_counts.txt
```

HTSeq-count recognises paired-end information from the alignment records.

For paired-end position-sorted input, HTSeq uses a buffer to bring read mates together. If memory use or mate pairing becomes problematic, a name-sorted BAM can be used.

For example:

```bash
samtools sort -n \
alignment/SampleA.sorted.bam \
-o alignment/SampleA.name_sorted.bam
```

Then run:

```bash
htseq-count \
-f bam \
-r name \
-s no \
-t exon \
-i gene_id \
alignment/SampleA.name_sorted.bam \
reference/annotation.gtf \
> quantification/SampleA_htseq_counts.txt
```

Do not confuse name sorting with coordinate sorting. They serve different purposes.

### 15.4 Understanding HTSeq-count special categories

HTSeq-count produces special summary rows beginning with double underscores.

Examples:

| Category | Meaning |
|---|---|
| `__no_feature` | Reads that did not overlap a suitable feature |
| `__ambiguous` | Reads that could be assigned to multiple features |
| `__too_low_aQual` | Reads below the minimum mapping-quality threshold |
| `__not_aligned` | Unmapped reads |
| `__alignment_not_unique` | Reads with multiple reported alignments |

These categories help identify why reads were not assigned to genes.

### 15.5 Overlap modes

HTSeq-count provides different modes for resolving reads that overlap multiple features.

Common modes include:

- `union`
- `intersection-strict`
- `intersection-nonempty`

The default `union` mode is commonly used for RNA-seq gene counting.

Example:

```bash
htseq-count \
-f bam \
-r pos \
-s no \
-t exon \
-i gene_id \
-m union \
alignment/SampleA.sorted.bam \
reference/annotation.gtf \
> quantification/SampleA_htseq_union.txt
```

Choose the overlap mode according to the annotation and analysis requirements.

---

## 16. Understanding raw gene counts

The gene count matrix contains the number of reads or fragments assigned to each gene.

These values are called **raw counts**.

Raw counts are not the same as normalised expression values.

### 16.1 Why are raw counts important?

Raw counts retain information about the observed sequencing counts.

Many statistical differential expression methods use raw counts as input and model differences in library size and biological variability during normalisation and statistical analysis.

Common tools include:

- DESeq2.
- edgeR.
- limma-voom.

### 16.2 Raw counts versus TPM, FPKM and RPKM

| Measurement | Description | Common use |
|---|---|---|
| Raw counts | Number of reads/fragments assigned to a gene | Statistical differential expression input |
| CPM | Counts per million | Library-size-scaled expression |
| RPKM | Reads per kilobase per million mapped reads | Length- and library-size-adjusted expression |
| FPKM | Fragments per kilobase per million mapped fragments | Length- and library-size-adjusted expression for paired-end data |
| TPM | Transcripts per million | Relative transcript abundance estimates |

These measurements are not interchangeable.

### 16.3 Which values should be supplied to DESeq2?

For standard gene-level differential expression analysis with DESeq2, provide the raw, unnormalised count matrix.

Do not provide:

- TPM values.
- FPKM values.
- RPKM values.
- Log-transformed counts.
- Counts already normalised by library size.

DESeq2 performs its own normalisation and statistical modelling.

---

## 17. Preparing the count matrix for R

After quantification, the count table can be imported into R.

Example file:

```text
all_samples_counts.txt
```

The featureCounts output contains annotation columns in addition to sample count columns.

For differential expression analysis, the count matrix should contain:

- Gene identifiers as row names.
- Samples as columns.
- Raw integer counts as values.

### 17.1 Create a sample metadata file

Example:

```text
sample_id    condition
SampleA      Control
SampleB      Control
SampleC      Treated
SampleD      Treated
```

Save this as:

`sample_metadata.csv`

The sample names must match the count matrix columns.

### 17.2 Import the count matrix in R

```r
# Read featureCounts output
counts_data <- read.delim(
  "quantification/all_samples_counts.txt",
  comment.char = "#",
  check.names = FALSE
)

# Inspect the data
head(counts_data)
```

### 17.3 Extract the gene count columns

The first several columns contain gene annotation information.

For a typical featureCounts output, the count columns begin after the annotation columns.

```r
# Extract gene identifiers
gene_ids <- counts_data$Geneid

# Extract sample count columns
count_matrix <- counts_data[, 7:ncol(counts_data)]

# Assign gene identifiers as row names
rownames(count_matrix) <- gene_ids

# Convert to a matrix
count_matrix <- as.matrix(count_matrix)

# Inspect the matrix
head(count_matrix)
```

Check the structure:

```r
dim(count_matrix)
str(count_matrix)
```

**Important:** The example assumes the standard featureCounts output layout, with six annotation columns before the sample columns. Check your actual file before selecting columns.

### 17.4 Check the count matrix

```r
# Check dimensions
dim(count_matrix)

# Check sample names
colnames(count_matrix)

# Check gene identifiers
head(rownames(count_matrix))

# Check for missing values
sum(is.na(count_matrix))
```

### 17.5 Check whether counts are integers

```r
all(count_matrix == round(count_matrix))
```

For a conventional raw gene-level count matrix, this should return `TRUE`.

If fractional counts have been generated by a special assignment method, check whether the downstream statistical method supports that input.

---

## 18. Quality checks after quantification

After generating a gene count matrix, assess whether the counting results are reasonable.

Important checks include:

### 18.1 Number of genes detected

A gene is detected when its count is greater than zero in a sample.

In R:

```r
# Count detected genes in each sample
colSums(count_matrix > 0)
```

This reports the number of genes with non-zero counts in each sample.

### 18.2 Total counts per sample

```r
# Calculate total counts per sample
colSums(count_matrix)
```

Large differences in total counts may reflect differences in sequencing depth or read assignment.

### 18.3 Counts per gene

```r
# Calculate total counts across samples for each gene
rowSums(count_matrix)
```

This helps identify genes with very low or very high total counts.

### 18.4 Compare samples

```r
# Display sample count totals
data.frame(
  Sample = colnames(count_matrix),
  Total_Counts = colSums(count_matrix),
  Detected_Genes = colSums(count_matrix > 0)
)
```

Use these values alongside alignment QC statistics.

A low count total may be related to:

- Low sequencing depth.
- Poor alignment.
- Low read-assignment rate.
- Incorrect strandedness.
- Annotation incompatibility.

---

## 19. Common quantification errors and troubleshooting

### Error 1: Very few reads assigned to genes

Possible causes:

- Incorrect GTF annotation.
- Wrong reference genome assembly.
- Different chromosome naming conventions.
- Incorrect strandedness.
- Poor alignment.
- Reads mapping mainly outside annotated genes.

Solution:

1. Check the genome assembly.
2. Check the annotation file.
3. Compare chromosome names.
4. Confirm the library strandedness.
5. Review alignment QC.
6. Inspect the featureCounts summary file.

### Error 2: Incorrect strandedness

Possible cause:

The wrong `-s` parameter was selected.

Solution:

Check the library preparation protocol.

Compare the assignment rate under the scientifically appropriate strandedness settings if the protocol information is uncertain.

Do not select a setting simply because it produces the highest assignment percentage.

### Error 3: Annotation file does not match BAM file

Possible causes:

- Different genome assemblies.
- Incompatible chromosome names.
- Incorrect annotation version.

Solution:

Use a compatible reference FASTA and GTF annotation.

### Error 4: Paired-end fragments are counted incorrectly

Possible cause:

The counting command treats each read mate as an independent read rather than counting the pair as one fragment.

Solution:

Check the installed featureCounts version and use the appropriate paired-end options, including `-p` and `--countReadPairs` when supported.

### Error 5: Count matrix contains unexpected columns

Possible cause:

The annotation columns in the featureCounts output were included as expression values.

Solution:

Separate the gene annotation columns from the sample count columns before downstream analysis.

### Error 6: Gene identifiers are duplicated

Possible causes:

- Transcript-level rather than gene-level summarisation.
- Incorrect grouping attribute.
- Annotation file contains inconsistent gene identifiers.

Solution:

Check the GTF attributes and ensure that the appropriate gene-level identifier is used.

### Error 7: Sample names do not match metadata

Possible cause:

The count matrix and sample metadata were created independently.

Solution:

Check that the sample identifiers are identical and in the correct order before differential expression analysis.

### Error 8: Count values are fractional

Possible causes:

- Fractional assignment of multi-mapping or overlapping reads.
- A quantification method that produces estimated rather than integer counts.

Solution:

Check the counting parameters and the requirements of the downstream statistical method.

---

## 20. Important best practices

1. Use a compatible reference genome and gene annotation.
2. Confirm chromosome naming conventions.
3. Use the correct feature type, commonly `exon` for gene-level RNA-seq counting.
4. Group exon features using the appropriate gene identifier.
5. Confirm the library strandedness.
6. Count paired-end fragments correctly.
7. Avoid counting ambiguous or multi-mapping reads multiple times unless justified.
8. Inspect the featureCounts or HTSeq summary.
9. Compare assignment rates across samples.
10. Preserve the original raw count matrix.
11. Do not replace raw counts with TPM or FPKM before DESeq2 analysis.
12. Keep sample identifiers consistent with metadata.
13. Record the annotation source, version and genome assembly.
14. Record the quantification software version and command parameters.
15. Distinguish gene-level quantification from transcript-level abundance estimation.

---

## 21. Complete gene-level quantification workflow

```text
RNA-seq FASTQ files
        |
        v
Read quality control
        |
        v
Read trimming (if required)
        |
        v
Splice-aware alignment
        |
        v
Coordinate-sorted BAM files
        |
        v
Alignment quality control
        |
        v
Reference genome annotation (GTF)
        |
        v
Gene-level read quantification
        |
        v
featureCounts / HTSeq-count
        |
        v
Read-assignment summary
        |
        v
Gene-level raw count matrix
        |
        v
Sample metadata
        |
        v
Import into R
        |
        v
Differential expression analysis
        |
        v
Biological interpretation
```

---

## 22. Key takeaways

- Gene-level quantification converts aligned RNA-seq reads into gene-associated counts.
- A BAM file and a compatible gene annotation are required.
- GTF and GFF3 files describe genomic features.
- Exons are commonly used as features for gene-level RNA-seq counting.
- Exons belonging to the same gene are grouped using a gene identifier.
- featureCounts and HTSeq-count are commonly used read summarisation tools.
- Paired-end reads should generally be counted as fragments for gene-level expression analysis.
- Strandedness must match the RNA-seq library preparation protocol.
- Ambiguous and multi-mapping reads require appropriate handling.
- Quantification produces a gene-level count matrix.
- Raw counts are commonly used as input for DESeq2 and edgeR.
- TPM, FPKM and RPKM are not substitutes for raw counts in standard DESeq2 workflows.
- The count matrix must be matched carefully with sample metadata.

---

## 23. Useful documentation and resources

### featureCounts and Subread

- featureCounts: https://subread.sourceforge.net/featureCounts.html
- Subread documentation: https://subread.sourceforge.net/
- Rsubread: https://bioconductor.org/packages/Rsubread/

### HTSeq

- HTSeq documentation: https://htseq.readthedocs.io/
- HTSeq-count guide: https://htseq.readthedocs.io/en/latest/htseqcount.html

### Differential expression analysis

- DESeq2: https://bioconductor.org/packages/DESeq2/
- edgeR: https://bioconductor.org/packages/edgeR/

### Genome annotation

- Ensembl: https://www.ensembl.org/
- GENCODE: https://www.gencodegenes.org/

---

**End of Chapter 10**
