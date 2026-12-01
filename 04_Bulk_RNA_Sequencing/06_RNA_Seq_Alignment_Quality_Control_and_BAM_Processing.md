
# 06. RNA-seq Alignment Quality Control and BAM File Processing

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why alignment quality control is necessary after STAR alignment.
- Understand the structure and purpose of BAM files.
- Inspect BAM headers and alignment records.
- Use SAMtools to calculate alignment statistics.
- Understand mapping rate, properly paired reads and mapping quality.
- Identify potential problems using RNA-seq-specific QC metrics.
- Use RSeQC to examine read distribution, library strandedness and transcript coverage.
- Understand splice-junction quality assessment.
- Understand the purpose of Picard CollectRnaSeqMetrics.
- Sort, index and validate BAM files.
- Understand when BAM filtering is appropriate.
- Generate MultiQC reports.
- Prepare aligned reads for gene-level quantification.

---

## 2. Introduction to alignment quality control

After STAR alignment, sequencing reads are stored in SAM or BAM files.

However, successful alignment does not automatically mean that the data are suitable for downstream analysis.

For example:

- A sample may have a low mapping percentage.
- Reads may map to multiple genomic locations.
- A paired-end library may contain an unexpectedly low proportion of properly paired reads.
- Reads may be concentrated near the 3' ends of transcripts.
- The library may have an unexpected strand orientation.
- Reads may map predominantly to intronic or intergenic regions.
- The reference genome or annotation may be incorrect.

These problems can influence gene expression quantification and differential expression analysis.

**Alignment quality control (alignment QC)** is the process of evaluating the reliability and characteristics of aligned sequencing reads.

### Where does alignment QC fit into the workflow?

```text
Raw FASTQ files
       |
       v
Raw read QC
       |
       v
Adapter trimming and filtering
       |
       v
Trimmed FASTQ files
       |
       v
STAR alignment
       |
       v
BAM files
       |
       v
Alignment quality control
       |
       v
BAM processing
       |
       v
Gene-level quantification
       |
       v
Count matrix
       |
       v
Differential expression analysis
```

The objective is to identify potential problems before counting reads assigned to genes.

---

## 3. What is a BAM file?

BAM stands for **Binary Alignment/Map**.

It is the compressed binary representation of the SAM alignment format.

A BAM file contains information about sequencing reads and their alignment to a reference genome.

It includes:

- Read identifiers.
- Alignment positions.
- Reference chromosome names.
- Mapping quality.
- Alignment flags.
- CIGAR strings.
- Read sequences.
- Base quality scores.
- Optional alignment tags.

### 3.1 SAM versus BAM

| Feature | SAM | BAM |
|---|---|---|
| Full form | Sequence Alignment/Map | Binary Alignment/Map |
| Format | Text | Binary |
| Readability | Human-readable | Requires software |
| File size | Usually larger | Usually smaller |
| Common use | Inspecting individual records | Storing and processing alignments |

### 3.2 What is a BAM index?

A BAM index allows software to retrieve reads from specific genomic regions without scanning the entire BAM file.

For example, a genome browser can retrieve reads from:

```text
chr1:100000-200000
```

The index is generally stored as:

```text
Sample1.bam.bai
```

or:

```text
Sample1.bai
```

A coordinate-sorted BAM file is normally required before indexing.

### 3.3 Why are BAM files important?

BAM files are used for:

- Alignment QC.
- Gene expression quantification.
- Visualisation in IGV.
- Splice-junction analysis.
- Coverage analysis.
- Variant analysis in suitable workflows.
- Additional downstream processing.

---

## 4. Introduction to SAMtools

SAMtools is a command-line software package for working with SAM, BAM and CRAM files.

It provides tools for:

- Viewing alignment records.
- Sorting BAM files.
- Indexing BAM files.
- Calculating alignment statistics.
- Filtering alignments.
- Extracting reads from genomic regions.
- Converting between alignment formats.

Official documentation:

https://www.htslib.org/doc/samtools.html

### 4.1 Important SAMtools commands

| Command | Purpose |
|---|---|
| `samtools view` | View or filter alignment records |
| `samtools sort` | Sort alignment files |
| `samtools index` | Generate BAM or CRAM index |
| `samtools flagstat` | Generate alignment statistics |
| `samtools idxstats` | Report mapped and unmapped reads by reference |
| `samtools stats` | Generate detailed alignment statistics |
| `samtools quickcheck` | Perform a quick file integrity check |
| `samtools depth` | Calculate read depth across genomic positions |
| `samtools coverage` | Summarise coverage across reference sequences |

---

## 5. Installing SAMtools

If SAMtools was already installed in the Conda environment created in Chapter 05, there is no need to reinstall it.

Activate the environment:

```bash
conda activate rnaseq
```

Check the version:

```bash
samtools --version
```

If SAMtools is not installed and you are using Conda:

```bash
conda install -c bioconda samtools
```

Alternatively, Ubuntu provides a system package:

```bash
sudo apt update
sudo apt install samtools
```

Check the installation:

```bash
samtools --version
```

---

## 6. Organising the working directory

Continue using the project directory created in the previous chapters.

```text
04_Bulk_RNA_Sequencing/
|
|-- data/
|   |-- raw/
|   |-- trimmed/
|   |-- reference/
|
|-- results/
|   |
|   |-- alignment/
|   |   |
|   |   |-- STAR_index/
|   |   |
|   |   |-- Sample1/
|   |   |   |-- Sample1_Aligned.sortedByCoord.out.bam
|   |   |   |-- Sample1_Log.final.out
|   |   |
|   |   |-- Sample2/
|   |
|   |-- alignment_qc/
|   |   |-- flagstat/
|   |   |-- idxstats/
|   |   |-- stats/
|   |   |-- rseqc/
|   |   |-- picard/
|   |
|   |-- multiqc_alignment/
|
|-- logs/
```

Create the additional directories:

```bash
cd ~/Embryo_RNAseq/04_Bulk_RNA_Sequencing
```

```bash
mkdir -p results/alignment_qc/flagstat
mkdir -p results/alignment_qc/idxstats
mkdir -p results/alignment_qc/stats
mkdir -p results/alignment_qc/rseqc
mkdir -p results/alignment_qc/picard

mkdir -p results/multiqc_alignment
```

---

## 7. Inspecting BAM files

Before performing QC, check that the expected BAM files exist.

```bash
ls -lh results/alignment/Sample1/
```

Define the BAM file:

```bash
BAM="results/alignment/Sample1/Sample1_Aligned.sortedByCoord.out.bam"
```

### 7.1 Check the BAM file type

```bash
file "$BAM"
```

This helps confirm that the file is recognised as a BAM file.

### 7.2 Inspect the BAM header

```bash
samtools view -H "$BAM"
```

The header contains information about:

- Reference sequences.
- Chromosome names and lengths.
- Alignment program.
- Sorting order.
- Read groups, if present.

A header may contain records beginning with:

```text
@HD
@SQ
@RG
@PG
```

| Header record | Meaning |
|---|---|
| `@HD` | Header information, including sorting order |
| `@SQ` | Reference sequence information |
| `@RG` | Read group information |
| `@PG` | Program information |

### 7.3 Check the sorting information

```bash
samtools view -H "$BAM" | grep "^@HD"
```

A coordinate-sorted BAM commonly contains:

```text
SO:coordinate
```

This indicates that the records are sorted by genomic coordinate.

### 7.4 View the first alignment records

```bash
samtools view "$BAM" | head
```

This displays the first few alignment records.

### 7.5 Count alignment records

```bash
samtools view -c "$BAM"
```

This returns the number of alignment records.

**Important:** Alignment records are not necessarily equivalent to original sequencing reads.

For example, a read that maps to multiple genomic locations may generate multiple alignment records.

For paired-end data, the two mates are represented as separate alignment records.

---

## 8. Check BAM file integrity

Before downstream processing, check whether the BAM file is structurally readable.

### 8.1 Use SAMtools quickcheck

```bash
samtools quickcheck -v "$BAM"
```

If the command produces no output, the file has passed this quick check.

If a problem is detected, SAMtools reports the affected file.

**Important:** `quickcheck` checks the file header and end-of-file structure. It does not read every alignment record and does not guarantee that every part of the file is valid.

### 8.2 Check file size

```bash
ls -lh "$BAM"
```

A zero-byte file or an unexpectedly small file may indicate that alignment did not complete correctly.

### 8.3 Check disk space

```bash
df -h
```

Insufficient disk space can interrupt alignment and BAM processing.

---

## 9. Understanding SAM flags

Each SAM/BAM alignment record contains a FLAG value.

The FLAG is a numerical value representing different alignment properties.

For example, it indicates whether:

- The read is paired.
- The read is mapped.
- The mate is mapped.
- The read is the first or second mate.
- The read is a secondary alignment.
- The read is supplementary.
- The read is marked as duplicate.
- The read failed vendor quality control.

### 9.1 Common SAM flags

| Flag | Meaning |
|---|---|
| 1 | Read is paired |
| 2 | Read and mate are properly paired |
| 4 | Read is unmapped |
| 8 | Mate is unmapped |
| 16 | Read is mapped to the reverse strand |
| 32 | Mate is mapped to the reverse strand |
| 64 | First read in a pair |
| 128 | Second read in a pair |
| 256 | Secondary alignment |
| 512 | Read failed platform/vendor QC |
| 1024 | Duplicate-marked read |
| 2048 | Supplementary alignment |

A record can have more than one flag.

For example, a flag value may represent a paired, properly paired, first-in-pair alignment.

### 9.2 Why are flags important?

SAM flags allow us to select specific alignment records.

For example:

- Exclude unmapped reads.
- Select properly paired reads.
- Exclude secondary alignments.
- Exclude supplementary alignments.
- Exclude duplicate-marked reads.

However, filtering should be performed only when the downstream analysis requires it.

Do not remove records simply because they have a particular flag without understanding what that flag represents.

---

## 10. Using SAMtools flagstat

`samtools flagstat` generates alignment statistics by examining SAM flags.

Run:

```bash
samtools flagstat "$BAM"
```

Example output:

```text
10000000 + 0 in total
9500000 + 0 primary
500000 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
9000000 + 0 mapped
9500000 + 0 paired in sequencing
4750000 + 0 read1
4750000 + 0 read2
8500000 + 0 properly paired
```

These values are illustrative.

### 10.1 Important flagstat metrics

| Metric | Meaning |
|---|---|
| Total records | Total number of alignment records |
| Primary records | Primary alignment records |
| Secondary | Secondary alignment records |
| Supplementary | Supplementary alignment records |
| Duplicates | Records marked as duplicates |
| Mapped | Records aligned to a reference |
| Paired in sequencing | Records identified as paired-end |
| Read1 | First mates |
| Read2 | Second mates |
| Properly paired | Records marked as properly paired |
| Singletons | Mapped reads whose mates are unmapped |

### 10.2 Save flagstat output

```bash
samtools flagstat "$BAM" \
> results/alignment_qc/flagstat/Sample1_flagstat.txt
```

Read the report:

```bash
cat results/alignment_qc/flagstat/Sample1_flagstat.txt
```

### 10.3 Run flagstat for multiple samples

```bash
for BAM in results/alignment/*/*Aligned.sortedByCoord.out.bam
do

    SAMPLE=$(basename "$BAM" _Aligned.sortedByCoord.out.bam)

    samtools flagstat "$BAM" \
    > "results/alignment_qc/flagstat/${SAMPLE}_flagstat.txt"

done
```

This processes all matching BAM files in the alignment directory structure.

---

## 11. Using SAMtools idxstats

`samtools idxstats` reports the number of mapped and unmapped reads for each reference sequence.

The BAM file should be indexed before running this command for efficient access.

Run:

```bash
samtools idxstats "$BAM"
```

Example:

```text
chr1    248956422    500000    10000
chr2    242193529    400000    8000
chr3    198295559    350000    7000
```

The columns represent:

1. Reference sequence name.
2. Reference sequence length.
3. Number of mapped alignment records.
4. Number of unmapped records associated with that reference.

### Save the output

```bash
samtools idxstats "$BAM" \
> results/alignment_qc/idxstats/Sample1_idxstats.txt
```

### Why is idxstats useful?

It helps identify:

- How reads are distributed across chromosomes.
- Whether reads map to unexpected reference sequences.
- Whether some chromosomes have unusually high or low alignment counts.

It can also help identify unexpected contamination or reference sequence issues.

**Important:** `idxstats` reports alignment records, not necessarily unique original sequencing fragments. Multi-mapping reads can contribute to more than one reference sequence.

---

## 12. Using SAMtools stats

`samtools stats` provides more detailed alignment statistics.

Run:

```bash
samtools stats "$BAM" \
> results/alignment_qc/stats/Sample1_stats.txt
```

Inspect the report:

```bash
less results/alignment_qc/stats/Sample1_stats.txt
```

The output contains several categories of statistics, including:

- Raw and filtered alignment counts.
- Read length information.
- Mapping quality distribution.
- Error and mismatch statistics.
- Insert-size information.
- Coverage-related summaries.
- Alignment composition.

### Useful output sections

Some records begin with:

```text
SN
```

These are summary statistics.

Other records include:

```text
FFQ
LFQ
GCF
IC
```

These represent different detailed statistics and histograms.

The exact sections depend on the SAMtools version and input file.

### Why use stats in addition to flagstat?

`flagstat` provides a convenient summary based on alignment flags.

`stats` provides a more detailed view of alignment characteristics.

Both can be useful when investigating unusual samples.

---

## 13. Understanding mapping quality (MAPQ)

Mapping quality is represented by the MAPQ field in SAM/BAM records.

It indicates the aligner's confidence in the placement of a read.

A simplified interpretation is:

| MAPQ | General interpretation |
|---|---|
| 0 | No confidence under the aligner's scoring convention, or mapping quality unavailable |
| 10 | Relatively low mapping confidence |
| 20 | Higher mapping confidence |
| 30 | High mapping confidence |
| 40 | Very high mapping confidence |

The exact meaning depends on the aligner and its implementation.

For STAR, MAPQ values should be interpreted using STAR's alignment behaviour and parameters.

### 13.1 Why is MAPQ important?

Reads with low mapping quality may align to multiple genomic locations or have uncertain placement.

For some downstream analyses, low-confidence alignments may need to be excluded.

However, MAPQ filtering should be selected according to the analysis.

For example:

- Gene-level counting may use the aligner's mapping information and a defined multi-mapping policy.
- Variant analysis may require more stringent alignment filters.
- Transcript or splice-junction analysis may need different criteria.

Do not assume that one MAPQ threshold is appropriate for every RNA-seq workflow.

---

## 14. Understanding RNA-seq-specific quality control

General alignment statistics do not provide the complete picture of RNA-seq data quality.

RNA-seq-specific QC examines how reads are distributed across genes and transcripts.

Important features include:

1. Library strandedness.
2. Read distribution across genomic features.
3. Transcript coverage.
4. 5' to 3' coverage bias.
5. Splice-junction support.
6. Read duplication and library complexity.
7. Inner distance between paired reads.

Two useful tools are:

- RSeQC.
- Picard CollectRnaSeqMetrics.

---

## 15. Introduction to RSeQC

RSeQC is a collection of tools designed for RNA-seq quality assessment.

It can evaluate:

- Alignment statistics.
- Library strandedness.
- Read distribution.
- Gene-body coverage.
- Splice-junction annotation.
- Junction saturation.
- Read duplication.
- Inner distance between paired-end reads.

Official documentation:

https://rseqc.sourceforge.net/

### 15.1 Install RSeQC

RSeQC can be installed using Conda:

```bash
conda install -c bioconda rseqc
```

Check the installation:

```bash
bam_stat.py --version
```

If the command is not recognised, check that the correct environment is active:

```bash
conda activate rnaseq
```

Check the tool help:

```bash
infer_experiment.py --help
```

### 15.2 Why use RSeQC?

STAR reports how reads align to the genome.

RSeQC examines additional features of the aligned reads, especially their relationship to gene annotations.

This helps identify problems that may not be obvious from the overall mapping percentage.

---

## 16. Understanding library strandedness

RNA-seq libraries may be:

- Unstranded.
- Forward-stranded.
- Reverse-stranded.

Strandedness describes whether the sequencing reads retain information about the original RNA strand.

### 16.1 Unstranded libraries

In an unstranded library, the original RNA strand information is not reliably preserved.

Reads may align to either strand relative to annotated genes.

### 16.2 Forward-stranded libraries

In a forward-stranded library, reads follow the orientation of the original transcript according to the library protocol.

### 16.3 Reverse-stranded libraries

In a reverse-stranded library, reads map in the opposite orientation relative to the original transcript.

The exact interpretation of forward and reverse depends on the library preparation protocol and read orientation.

### 16.4 Why is strandedness important?

Strandedness matters when assigning reads to genes.

Two genes can overlap on opposite DNA strands.

If the library strandedness is incorrectly specified, reads may be assigned to the wrong gene or excluded during counting.

This can affect gene expression estimates.

### 16.5 Use RSeQC infer_experiment.py

RSeQC can estimate library strandedness using a BAM file and a BED file containing gene annotations.

The annotation BED file should represent the same reference assembly as the BAM file.

Example:

```bash
infer_experiment.py \
-r data/reference/genes.bed \
-i "$BAM"
```

The BED file must be prepared in a format supported by RSeQC.

A GTF file should not simply be renamed to `.bed`. Convert it using an appropriate annotation conversion tool and verify the resulting coordinates and strand information.

Example output may look like:

```text
Fraction of reads explained by "1++,1--,2+-,2-+": 0.95

Fraction of reads explained by "1+-,1-+,2++,2--": 0.03

Fraction of reads explained by "failed to determine": 0.02
```

These values are illustrative.

The first orientation group dominates in this example.

The interpretation of the two groups depends on the tool's convention and paired-end orientation.

Consult the RSeQC documentation and the library preparation protocol before assigning a final strandedness label.

**Important:** Do not guess whether a library is forward or reverse stranded based only on its name or sequencing platform.

---

## 17. Read distribution across genomic features

RNA-seq reads can map to different genomic regions.

These include:

- Exons.
- Introns.
- Intergenic regions.
- Untranslated regions (UTRs).
- Ribosomal RNA regions.

The distribution provides information about the characteristics of the RNA library.

### 17.1 Why examine read distribution?

For a typical poly(A)-selected mRNA library, a substantial proportion of reads may map to annotated exonic regions.

However, the expected distribution depends on:

- Library preparation.
- RNA selection method.
- Ribosomal RNA depletion.
- RNA degradation.
- Organism.
- Tissue type.
- Annotation quality.

A high intronic read fraction may be associated with:

- Pre-mRNA contamination.
- Nuclear RNA.
- Incomplete RNA processing.
- Intronic transcription.
- Differences in library preparation.

A high intergenic fraction may indicate:

- Incomplete annotation.
- Genomic contamination.
- Unannotated transcription.
- Incorrect reference or annotation.

### 17.2 Use RSeQC read_distribution.py

Run:

```bash
read_distribution.py \
-i "$BAM" \
-r data/reference/genes.bed
```

The BED annotation must be compatible with the reference genome.

The output summarises how reads are distributed across genomic features.

Save the output:

```bash
read_distribution.py \
-i "$BAM" \
-r data/reference/genes.bed \
> results/alignment_qc/rseqc/Sample1_read_distribution.txt
```

### 17.3 Interpret the output

Look for the proportions of reads associated with:

- CDS.
- UTR.
- Introns.
- Intergenic regions.

Do not apply one universal percentage threshold to all library types.

Compare samples prepared using the same protocol and investigate unexpected differences.

---

## 18. Gene-body coverage

Gene-body coverage describes how sequencing reads are distributed along the length of transcripts.

A transcript can be divided into regions:

```text
5' end ---------------- Middle ---------------- 3' end
```

For an idealised unbiased library, coverage may be relatively uniform across the transcript.

However, coverage can be uneven.

### 18.1 What is 3' bias?

3' bias occurs when reads are disproportionately concentrated near the 3' ends of transcripts.

Possible causes include:

- RNA degradation.
- Certain library preparation methods.
- Poly(A)-based selection.
- Reverse transcription bias.

### 18.2 What is 5' bias?

5' bias occurs when reads are disproportionately concentrated near the 5' ends of transcripts.

It may be associated with library preparation or transcript representation.

### 18.3 Why is gene-body coverage important?

Strong coverage bias can affect:

- Transcript reconstruction.
- Isoform analysis.
- Expression quantification.
- Interpretation of RNA integrity.

### 18.4 Use RSeQC geneBody_coverage.py

Run:

```bash
geneBody_coverage.py \
-i "$BAM" \
-r data/reference/genes.bed \
-o results/alignment_qc/rseqc/Sample1_geneBody
```

This generates gene-body coverage output and a plot.

The reference BED file should contain suitable transcript models.

### 18.5 Interpreting the gene-body coverage plot

A relatively even curve across the gene body suggests more uniform transcript coverage.

A curve with much higher coverage near one end suggests positional bias.

For example:

```text
Relative coverage

High |                         ______
     |                       /
     |                     /
     |                   /
     |_________________/
Low  |
     +--------------------------------
       5'       Middle        3'
```

This is a simplified illustration of increasing coverage towards the 3' end.

Interpret the plot in the context of the library preparation and biological sample.

---

## 19. Splice-junction quality assessment

RNA-seq reads can span exon-exon junctions.

STAR identifies splice junctions and reports them in:

```text
SJ.out.tab
```

This file contains information about the detected junctions.

### 19.1 Why examine splice junctions?

Splice-junction information can help assess:

- Whether reads support annotated exon boundaries.
- Whether novel junctions are detected.
- Whether junctions have sufficient read support.
- Whether alignment patterns are consistent with RNA splicing.

### 19.2 STAR splice-junction output

Example:

```text
chr1    1000    1500    1    1    1    25    0    100
```

The columns include:

1. Chromosome.
2. First base of intron.
3. Last base of intron.
4. Strand.
5. Intron motif.
6. Annotation status.
7. Number of uniquely mapping reads supporting the junction.
8. Number of multi-mapping reads supporting the junction.
9. Maximum spliced alignment overhang.

The example values are illustrative.

### 19.3 RSeQC junction_annotation.py

RSeQC can assess splice-junction annotation using a BAM file and BED gene annotation.

```bash
junction_annotation.py \
-i "$BAM" \
-r data/reference/genes.bed \
-o results/alignment_qc/rseqc/Sample1_junctions
```

This produces information about junctions and their relationship to the supplied annotation.

### 19.4 Junction saturation

Junction saturation examines how the number of detected splice junctions changes as more reads are sampled.

It can help evaluate whether sequencing depth is sufficient to detect additional junctions.

Run:

```bash
junction_saturation.py \
-i "$BAM" \
-r data/reference/genes.bed \
-o results/alignment_qc/rseqc/Sample1_saturation
```

Interpretation depends on the biological sample and the intended splicing analysis.

A saturation curve approaching a plateau suggests that additional sequencing may identify fewer new junctions.

It does not guarantee that every transcript or rare splice event has been detected.

---

## 20. Paired-end insert distance

For paired-end sequencing, the two reads originate from opposite ends of the same DNA fragment.

The distance between paired reads provides information about fragment size and library characteristics.

RSeQC provides:

```bash
inner_distance.py \
-i "$BAM" \
-r data/reference/genes.bed \
-o results/alignment_qc/rseqc/Sample1_inner_distance
```

The tool examines the inner distance between paired reads in relation to annotated genes.

This can help identify:

- Fragment-size distribution.
- Unexpected insert-size patterns.
- Differences between samples.

The result should be interpreted with knowledge of the library preparation and sequencing design.

---

## 21. Read duplication and library complexity

Read duplication refers to repeated sequencing of identical or highly similar fragments.

It can be associated with:

- PCR amplification.
- Low library complexity.
- Highly expressed transcripts.
- Highly abundant biological sequences.

### 21.1 Why is duplication different in RNA-seq?

In genomic DNA sequencing, high duplicate levels may indicate PCR amplification of a limited number of original DNA fragments.

In RNA-seq, highly expressed transcripts naturally generate many reads from the same transcript regions.

Therefore, duplicate reads may reflect biological expression rather than technical amplification alone.

**Important:** Do not automatically remove duplicate reads from bulk RNA-seq data simply because duplication levels are high.

Duplicate marking and removal must be justified by the library preparation and downstream analysis.

### 21.2 RSeQC read duplication assessment

Run:

```bash
read_duplication.py \
-i "$BAM" \
-o results/alignment_qc/rseqc/Sample1_duplication
```

The output helps assess duplication patterns.

Interpret the results alongside:

- FastQC duplication results.
- Library preparation method.
- Sequencing depth.
- Gene expression distribution.

---

## 22. Picard CollectRnaSeqMetrics

Picard is a collection of tools for processing and analysing sequencing alignment data.

`CollectRnaSeqMetrics` evaluates RNA-seq alignment characteristics using a SAM or BAM file and transcript annotation.

It can report:

- Coding-region bases.
- UTR bases.
- Intronic bases.
- Intergenic bases.
- Ribosomal bases, when ribosomal intervals are supplied.
- Strand-related metrics.
- 5' and 3' coverage bias.
- Transcript coverage statistics.

Official documentation:

https://gatk.broadinstitute.org/hc/en-us/articles/360040509431-CollectRnaSeqMetrics-Picard

### 22.1 Install Picard

Picard can be installed through Conda:

```bash
conda install -c bioconda picard
```

Check the installation:

```bash
picard --version
```

Depending on the installation, Picard may also be run using a JAR file:

```bash
java -jar picard.jar
```

### 22.2 Prepare the required annotation

`CollectRnaSeqMetrics` requires a gene annotation file in refFlat format.

A GTF file is not automatically interchangeable with refFlat.

The annotation must be converted to the required format using a suitable annotation conversion workflow.

The refFlat file should match the reference assembly used for alignment.

### 22.3 Run CollectRnaSeqMetrics

Example:

```bash
picard CollectRnaSeqMetrics \
I="$BAM" \
O=results/alignment_qc/picard/Sample1_RNA_metrics.txt \
REF_FLAT=data/reference/refFlat.txt \
STRAND=SECOND_READ_TRANSCRIPTION_STRAND
```

The strand setting is an example only.

Choose the correct setting according to the library preparation and strand-specificity assessment.

For an unstranded library, use the appropriate unstranded setting supported by the installed Picard version.

### 22.4 Important output metrics

| Metric | Meaning |
|---|---|
| PF_BASES | Total bases passing the relevant quality filters |
| PF_ALIGNED_BASES | Aligned bases passing the relevant filters |
| RIBOSOMAL_BASES | Bases aligned to ribosomal sequences, when supplied |
| CODING_BASES | Bases aligned to coding regions |
| UTR_BASES | Bases aligned to untranslated regions |
| INTRONIC_BASES | Bases aligned to intronic regions |
| INTERGENIC_BASES | Bases outside annotated genes |
| CORRECT_STRAND_READS | Reads matching the expected strand |
| INCORRECT_STRAND_READS | Reads inconsistent with the expected strand |
| MEDIAN_5PRIME_BIAS | Measure of 5' coverage bias |
| MEDIAN_3PRIME_BIAS | Measure of 3' coverage bias |

These metrics provide additional information about RNA-seq library quality.

---

## 23. Sorting BAM files

A BAM file may be sorted according to:

- Genomic coordinate.
- Read name.

Coordinate sorting is commonly used for indexing and genome-browser visualisation.

### 23.1 Check whether the BAM is already coordinate-sorted

```bash
samtools view -H "$BAM" | grep "^@HD"
```

Look for:

```text
SO:coordinate
```

STAR already produced a coordinate-sorted BAM in the workflow used in Chapter 05.

Therefore, you do not need to sort it again unless necessary.

### 23.2 Sort a BAM file

If a BAM file is not coordinate-sorted:

```bash
samtools sort \
input.bam \
-o output.sorted.bam
```

### 23.3 Use multiple threads

```bash
samtools sort \
-@ 4 \
input.bam \
-o output.sorted.bam
```

The `-@` option specifies additional threads.

### 23.4 Save a log

```bash
samtools sort \
-@ 4 \
input.bam \
-o output.sorted.bam \
2> sort.log
```

---

## 24. Indexing BAM files

After coordinate sorting, create a BAM index.

```bash
samtools index "$BAM"
```

This generates:

```text
Sample1_Aligned.sortedByCoord.out.bam.bai
```

### Check the index

```bash
ls -lh "$BAM"*
```

### Why is BAM indexing important?

Indexing allows software to access genomic regions efficiently.

It is useful for:

- IGV visualisation.
- Regional alignment queries.
- Coverage analysis.
- Some downstream processing tools.

### Index a specific output file

```bash
samtools index \
results/alignment/Sample1/Sample1_Aligned.sortedByCoord.out.bam
```

---

## 25. Filtering BAM files

SAMtools can filter alignment records based on flags and mapping quality.

However, filtering must be guided by the downstream analysis.

### 25.1 Exclude unmapped reads

```bash
samtools view \
-b \
-F 4 \
"$BAM" \
-o Sample1_mapped.bam
```

Explanation:

- `-b` produces BAM output.
- `-F 4` excludes records with the unmapped flag.
- `-o` specifies the output file.

### 25.2 Exclude secondary and supplementary alignments

```bash
samtools view \
-b \
-F 2304 \
"$BAM" \
-o Sample1_primary.bam
```

Here:

```text
2304 = 256 + 2048
```

This excludes:

- Secondary alignments.
- Supplementary alignments.

It does not automatically exclude unmapped records.

### 25.3 Filter using mapping quality

Example: retain alignments with MAPQ of at least 20.

```bash
samtools view \
-b \
-q 20 \
"$BAM" \
-o Sample1_MAPQ20.bam
```

This applies a minimum mapping-quality threshold.

The threshold should be chosen according to the analysis.

### 25.4 Coordinate-sort and index filtered BAM files

```bash
samtools sort \
Sample1_MAPQ20.bam \
-o Sample1_MAPQ20.sorted.bam
```

```bash
samtools index Sample1_MAPQ20.sorted.bam
```

### Important caution about BAM filtering

Do not create multiple filtered BAM versions without a clear analytical reason.

For standard bulk RNA-seq gene counting, it is often preferable to provide the coordinate-sorted alignment file to the counting tool and specify its handling of:

- Multi-mapping reads.
- Secondary alignments.
- Supplementary alignments.
- Low mapping-quality reads.
- Overlapping paired-end reads.

The counting strategy should be consistent across samples.

Do not remove all duplicate-marked reads by default in RNA-seq.

---

## 26. Understanding coverage

Coverage describes how many sequencing reads overlap a genomic position or region.

For example:

```text
Reference position:
100 101 102 103 104 105 106 107 108 109

Read 1:
     X   X   X   X   X

Read 2:
             X   X   X   X   X

Read 3:
         X   X   X   X
```

Positions covered by multiple reads have higher sequencing depth.

### 26.1 Read depth

Read depth is the number of reads covering a genomic position.

Higher depth may improve confidence in some measurements, but high depth alone does not guarantee high-quality data.

### 26.2 Calculate coverage using SAMtools

```bash
samtools coverage "$BAM"
```

This provides coverage summaries by reference sequence.

### 26.3 Calculate per-position depth

```bash
samtools depth "$BAM" | head
```

The output contains:

1. Reference sequence.
2. Position.
3. Read depth.

### 26.4 Coverage of a specific region

```bash
samtools depth \
-r chr1:100000-200000 \
"$BAM"
```

Replace the chromosome and coordinates with the region of interest.

The chromosome naming must match the BAM reference.

### 26.5 Why examine coverage?

Coverage can help identify:

- Uneven sequencing depth.
- Poorly covered regions.
- Highly expressed regions.
- Differences between samples.
- Possible coverage bias.

For RNA-seq, coverage varies naturally because genes have different expression levels.

---

## 27. Generating MultiQC alignment reports

MultiQC can combine supported QC reports into one summary report.

It can collect results from tools such as:

- STAR.
- SAMtools.
- RSeQC.
- Picard.

The modules included depend on the software versions and available output files.

### 27.1 Install MultiQC

If MultiQC is already installed:

```bash
multiqc --version
```

Otherwise:

```bash
conda install -c bioconda multiqc
```

### 27.2 Generate a report

```bash
multiqc results/alignment \
-o results/multiqc_alignment
```

### 27.3 Include additional QC reports

```bash
multiqc results/alignment \
results/alignment_qc \
-o results/multiqc_alignment
```

### 27.4 Open the report

The report is usually generated as:

```text
multiqc_report.html
```

Open it in a browser.

The report can help compare:

- STAR mapping percentages.
- Unique and multi-mapping reads.
- Unmapped reads.
- SAMtools statistics.
- RSeQC metrics.
- Picard RNA-seq metrics.

### 27.5 Why use MultiQC?

MultiQC is particularly useful when analysing multiple samples.

Instead of opening separate reports for every sample, it provides a consolidated overview.

This makes it easier to identify:

- Samples with unusually low mapping rates.
- Differences in library strandedness.
- Samples with strong coverage bias.
- Unexpected read distributions.
- Outliers that require investigation.

---

## 28. Comparing alignment QC across samples

Alignment QC should not be performed only on individual samples.

Compare samples from the same experiment.

Example:

| Metric | Sample 1 | Sample 2 | Sample 3 |
|---|---:|---:|---:|
| Input reads | 10,000,000 | 12,000,000 | 11,000,000 |
| Unique mapping (%) | 85 | 87 | 83 |
| Multi-mapping (%) | 7 | 6 | 8 |
| Unmapped (%) | 8 | 7 | 9 |
| Properly paired (%) | 90 | 92 | 89 |

The values are illustrative.

### What should be investigated?

- A sample with a much lower mapping percentage.
- Unexpectedly high multi-mapping.
- A sample with a high proportion of unmapped reads.
- Unexpectedly low properly paired reads.
- Strong differences in read distribution.
- A sample with pronounced 3' bias.
- Unexpected differences in strandedness.

Do not remove a sample solely because one metric is different.

Investigate the underlying reason and consider the experimental design.

---

## 29. Common errors and troubleshooting

### Problem 1: BAM indexing fails

Possible causes:

- BAM file is not coordinate-sorted.
- BAM file is incomplete.
- File is corrupted.
- Insufficient disk space.

Solutions:

Check the sorting information:

```bash
samtools view -H "$BAM" | grep "^@HD"
```

If necessary, sort:

```bash
samtools sort "$BAM" -o Sample1.sorted.bam
```

Then index:

```bash
samtools index Sample1.sorted.bam
```

### Problem 2: SAMtools cannot read the BAM file

Check:

```bash
samtools quickcheck -v "$BAM"
```

Also check the file path and size.

### Problem 3: RSeQC reports a reference annotation error

Possible causes:

- Incorrect BED file.
- Incompatible chromosome names.
- Different genome assemblies.
- Incorrect annotation format.

Solutions:

- Confirm that the annotation matches the BAM reference.
- Check chromosome naming.
- Validate the BED file.
- Convert the GTF properly rather than renaming its extension.

### Problem 4: RSeQC cannot determine library strandedness

Possible causes:

- The library is unstranded.
- Too few informative reads.
- Incorrect gene annotation.
- Poor alignment quality.
- Incompatible reference and annotation.

Solutions:

- Check the library preparation protocol.
- Confirm the BED annotation.
- Review the alignment statistics.
- Avoid assigning strandedness from an ambiguous result.

### Problem 5: High 3' bias

Possible causes:

- RNA degradation.
- Library preparation effects.
- Poly(A)-selection characteristics.
- Transcript representation differences.

Solutions:

- Review RNA integrity information if available.
- Compare samples prepared using the same protocol.
- Investigate whether one sample is an outlier.
- Consider the implications for transcript-level analysis.

### Problem 6: Unexpectedly high intronic reads

Possible causes:

- Nuclear RNA.
- Pre-mRNA.
- Library preparation differences.
- Incomplete RNA processing.
- Annotation or reference differences.

Do not automatically treat all intronic reads as contamination.

### Problem 7: MultiQC does not display expected results

Possible causes:

- Missing tool output files.
- Unsupported file format.
- Incorrect directory supplied.
- Tool output files stored in an unexpected location.

Solutions:

- Check the output files exist.
- Run MultiQC on the relevant parent directory.
- Check the MultiQC log.
- Consult the supported module documentation.

---

## 30. Best practices for alignment QC and BAM processing

1. Keep the original STAR BAM file unchanged.
2. Check BAM file integrity before processing.
3. Confirm the BAM sorting order.
4. Index coordinate-sorted BAM files.
5. Use SAMtools to generate alignment statistics.
6. Review STAR alignment logs.
7. Examine library strandedness.
8. Check read distribution across genomic features.
9. Examine gene-body coverage.
10. Investigate splice-junction support when relevant.
11. Compare alignment metrics across samples.
12. Do not automatically remove duplicate reads in RNA-seq.
13. Do not apply arbitrary MAPQ thresholds.
14. Use compatible reference genome and annotation files.
15. Save all QC reports and logs.
16. Record software versions and analysis parameters.
17. Investigate outliers before excluding samples.
18. Keep BAM filtering consistent across comparable samples.

---

## 31. Important concepts to remember

| Term | Meaning |
|---|---|
| BAM | Binary alignment format |
| BAM index | File allowing rapid access to genomic regions |
| SAMtools | Software for manipulating alignment files |
| FLAG | Numerical representation of alignment properties |
| MAPQ | Mapping quality |
| `flagstat` | Alignment statistics based on SAM flags |
| `idxstats` | Mapped and unmapped alignment records by reference |
| `stats` | Detailed alignment statistics |
| `quickcheck` | Quick BAM/CRAM file integrity check |
| RSeQC | RNA-seq-specific QC software |
| Library strandedness | Orientation information retained by the RNA-seq library |
| Read distribution | Distribution of reads across genomic features |
| Gene-body coverage | Read coverage along transcript length |
| 3' bias | Increased read coverage near transcript 3' ends |
| Splice junction | Boundary between exons in a spliced transcript |
| Picard | Toolkit for sequencing data processing and QC |
| CollectRnaSeqMetrics | Picard tool for RNA-seq alignment metrics |
| Read depth | Number of reads covering a genomic position |
| MultiQC | Tool for combining QC reports |

---

## 32. Summary of the workflow

```text
STAR alignment
       |
       v
Coordinate-sorted BAM
       |
       v
BAM integrity check
       |
       v
SAMtools
       |
       +--------------------+
       |                    |
       v                    v
    flagstat             idxstats
       |                    |
       +---------+----------+
                 |
                 v
             samtools stats
                 |
                 v
             RSeQC analysis
                 |
       +---------+----------+
       |         |          |
       v         v          v
Strandedness  Read      Gene-body
              distribution coverage
       |         |          |
       +---------+----------+
                 |
                 v
          Picard metrics
                 |
                 v
             MultiQC
                 |
                 v
       Compare samples and
       investigate outliers
                 |
                 v
       Prepare BAM files for
       gene-level quantification
```

**The main objective of alignment QC is to establish whether the aligned sequencing data are reliable and sufficiently consistent for downstream gene expression analysis.**

---

## 33. References and documentation

1. SAMtools documentation: https://www.htslib.org/doc/samtools.html
2. SAMtools manual: https://www.htslib.org/doc/samtools-flagstat.html
3. RSeQC documentation: https://rseqc.sourceforge.net/
4. RSeQC GitHub repository: https://github.com/MonashBioinformaticsPlatform/RSeQC
5. Picard CollectRnaSeqMetrics: https://gatk.broadinstitute.org/hc/en-us/articles/360040509431-CollectRnaSeqMetrics-Picard
6. Picard metric definitions: https://broadinstitute.github.io/picard/picard-metric-definitions.html
7. MultiQC documentation: https://docs.seqera.io/multiqc/
8. STAR repository: https://github.com/alexdobin/STAR

---

## 34. Chapter completion checklist

- [ ] Understand BAM files and BAM indexes.
- [ ] Inspect BAM headers.
- [ ] Check BAM integrity.
- [ ] Understand SAM flags.
- [ ] Run SAMtools flagstat.
- [ ] Run SAMtools idxstats.
- [ ] Run SAMtools stats.
- [ ] Understand MAPQ.
- [ ] Understand RNA-seq-specific alignment QC.
- [ ] Install and use RSeQC.
- [ ] Assess library strandedness.
- [ ] Examine read distribution.
- [ ] Examine gene-body coverage.
- [ ] Understand splice-junction QC.
- [ ] Understand paired-end inner distance.
- [ ] Understand RNA-seq read duplication.
- [ ] Understand Picard CollectRnaSeqMetrics.
- [ ] Sort and index BAM files.
- [ ] Understand BAM filtering.
- [ ] Generate MultiQC alignment reports.
- [ ] Compare alignment QC across samples.
- [ ] Prepare aligned reads for gene-level quantification.

**Next chapter:** Chapter 07 — Gene-Level Read Quantification Using featureCounts and HTSeq.
