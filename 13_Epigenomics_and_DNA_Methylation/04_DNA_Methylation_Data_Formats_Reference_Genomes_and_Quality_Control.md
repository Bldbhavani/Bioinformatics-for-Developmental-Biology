
# Chapter 04: DNA Methylation Data Formats, Reference Genomes and Quality Control

## 1. Introduction

DNA methylation sequencing produces several types of files during data generation and analysis.

These files contain information about:

- Raw sequencing reads.
- Sequencing quality.
- Reference genome alignment.
- Methylated and unmethylated cytosine counts.
- Genomic coordinates.
- Methylation percentages.
- Differentially methylated regions.

Understanding these formats is essential before performing methylation analysis.

This chapter covers:

1. Raw sequencing data.
2. FASTQ files.
3. Reference genome files.
4. SAM and BAM alignment files.
5. Bismark alignment outputs.
6. Coverage files.
7. BedGraph and BED files.
8. BigWig files.
9. Methylation count tables.
10. Reference genome selection.
11. Quality control of methylation sequencing data.
12. Practical file inspection using Linux and R.

---

## 2. Overview of a DNA Methylation Analysis Workflow

A typical bisulfite sequencing workflow produces several intermediate and final files.

```text
Raw sequencing data
       |
       v
FASTQ files
       |
       v
Raw read quality control
       |
       v
Read trimming
       |
       v
Bisulfite-aware alignment
       |
       v
SAM/BAM alignment files
       |
       v
Alignment quality control
       |
       v
Methylation extraction
       |
       v
Methylation count files
       |
       v
Methylation percentage calculation
       |
       v
Downstream analysis
```

The exact files depend on the sequencing platform, library preparation method and analysis pipeline.

For example, a standard bisulfite sequencing workflow may use Bismark, whereas a long-read methylation workflow may use a different alignment and modification-calling pipeline.

---

## 3. FASTQ Files

FASTQ is a common format used to store raw sequencing reads.

It contains:

- Read identifiers.
- Nucleotide sequences.
- Quality-score identifiers.
- Per-base sequencing quality scores.

### 3.1 FASTQ structure

A FASTQ record contains four lines.

```text
@READ_ID
ACGTGATCGTAGCTAG
+
IIIIIIIIIIIIIIII
```

| Line | Information |
|---|---|
| 1 | Read identifier |
| 2 | Nucleotide sequence |
| 3 | Separator |
| 4 | Base quality scores |

### 3.2 Paired-end sequencing

Paired-end sequencing produces two reads from opposite ends of the same DNA fragment.

Files commonly appear as:

```text
sample_R1.fastq.gz
sample_R2.fastq.gz
```

Where:

- R1 represents read 1.
- R2 represents read 2.

The files contain paired sequencing reads and must be handled consistently during alignment.

### 3.3 Compressed FASTQ files

FASTQ files are commonly compressed using gzip.

Example:

```text
sample_R1.fastq.gz
sample_R2.fastq.gz
```

Inspect a compressed FASTQ file:

```bash
zcat sample_R1.fastq.gz | head
```

Count reads:

```bash
zcat sample_R1.fastq.gz | wc -l
```

Each FASTQ record has four lines.

Therefore:

```bash
zcat sample_R1.fastq.gz | wc -l
```

returns the number of lines, not the number of reads.

To calculate the read count:

```bash
zcat sample_R1.fastq.gz | wc -l | awk '{print $1/4}'
```

For large files, this command reads the entire compressed file and may take time.

### 3.4 Check whether the file is valid gzip

```bash
gzip -t sample_R1.fastq.gz
```

No error message generally indicates that the gzip stream passed its integrity check.

---

## 4. Reference Genome Files

A reference genome provides the genomic sequence used to align sequencing reads.

Common reference genome formats include FASTA and related annotation formats.

### 4.1 FASTA format

FASTA stores nucleotide or protein sequences.

Example:

```text
>chr1
ACGTAGCTAGCTAGCTAGCTAGCTAGCT
>chr2
TTGCAAGCTAGCTAGCTAGCTAGCTAGC
```

Each sequence begins with a header line starting with `>`.

### 4.2 Genome annotation files

Genome annotations provide information about genomic features.

Common formats include:

- GTF.
- GFF3.
- BED.

These files can describe:

- Genes.
- Transcripts.
- Exons.
- Introns.
- Regulatory regions.
- Genomic intervals.

### 4.3 Why do methylation studies need annotations?

Methylation results initially identify genomic positions.

Annotations help determine whether those positions overlap:

- Promoters.
- Gene bodies.
- CpG islands.
- Enhancers.
- Repetitive elements.
- Other regulatory regions.

Annotation is therefore necessary for biological interpretation.

---

## 5. Choosing the Correct Reference Genome

The reference genome must be compatible with the biological samples and the analysis pipeline.

Common human reference assemblies include:

- GRCh37 / hg19.
- GRCh38 / hg38.

For mouse:

- GRCm38 / mm10.
- GRCm39 / mm39.

### 5.1 Why does genome assembly matter?

Different assemblies can have different:

- Chromosome sequences.
- Genomic coordinates.
- Insertions and deletions.
- Reference annotations.
- Gene positions.

A genomic coordinate from GRCh37 may not identify the same genomic location in GRCh38.

### 5.2 Genome assembly consistency

Use compatible versions of:

1. Reference genome FASTA.
2. Gene annotation.
3. CpG island annotation.
4. Chromosome naming conventions.
5. Downstream genomic databases.

### 5.3 Chromosome naming conventions

Different files may use different chromosome names.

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

These names may represent the same chromosomes, but software tools may not recognise them as equivalent automatically.

Check chromosome names before combining genomic datasets.

### 5.4 Check chromosome names in R

```r
library(GenomicRanges)

example_gr <- GRanges(
  seqnames = c("chr1", "chr2"),
  ranges = IRanges(
    start = c(100, 500),
    end = c(200, 600)
  )
)

seqlevels(example_gr)
```

This returns the chromosome names represented in the object.

---

## 6. SAM and BAM Files

SAM and BAM files store sequencing alignment information.

### 6.1 SAM format

SAM stands for Sequence Alignment/Map.

It is a text-based format containing:

- Read identifiers.
- Alignment flags.
- Reference chromosome.
- Alignment position.
- Mapping quality.
- CIGAR string.
- Read sequence.
- Quality scores.
- Optional alignment tags.

### 6.2 BAM format

BAM is the compressed binary version of SAM.

It is commonly used because it is more storage-efficient and can be indexed for rapid genomic access.

### 6.3 SAM versus BAM

| Feature | SAM | BAM |
|---|---|---|
| Format | Text | Binary |
| Human-readable | Yes | No, not directly |
| Compression | Usually larger | Compressed |
| Indexing | Not normally indexed | Can be indexed |
| Common use | Inspection and exchange | Routine analysis |

### 6.4 Inspect a BAM file

Using SAMtools:

```bash
samtools view sample.bam | head
```

Display the BAM header:

```bash
samtools view -H sample.bam
```

Count alignment records:

```bash
samtools view -c sample.bam
```

This counts alignment records, not necessarily unique biological DNA fragments.

### 6.5 Sort a BAM file

```bash
samtools sort \
  -o sample.sorted.bam \
  sample.bam
```

### 6.6 Index a sorted BAM file

```bash
samtools index sample.sorted.bam
```

The index allows software to retrieve alignments from specific genomic regions efficiently.

### 6.7 Check the BAM file

```bash
samtools quickcheck -v sample.sorted.bam
```

This performs a basic structural check. It does not replace comprehensive alignment quality control.

---

## 7. Bisulfite-Aware Alignment Files

Bisulfite sequencing changes the sequence representation of unmethylated cytosines.

Therefore, ordinary DNA alignment methods may not be appropriate for standard bisulfite-converted reads.

Bisulfite-aware aligners account for the conversion-related sequence changes.

One commonly used tool is Bismark.

### 7.1 Bismark

Bismark is designed for the alignment of bisulfite-treated sequencing reads and methylation extraction.

Documentation:

https://www.bioinformatics.babraham.ac.uk/projects/bismark/

GitHub:

https://github.com/FelixKrueger/Bismark

### 7.2 Common Bismark outputs

Depending on the command and version, outputs may include:

```text
sample_bismark_bt2.bam
sample_bismark_bt2_SE_report.txt
sample_splitting_report.txt
sample.deduplicated.bam
```

The exact filenames depend on the workflow.

### 7.3 Alignment report

A Bismark alignment report can include:

- Total number of reads.
- Number of successfully aligned reads.
- Alignment efficiency.
- Unmapped reads.
- Mapping information by read category.

These metrics help assess alignment performance.

### 7.4 Important distinction

Alignment efficiency is not the same as methylation quality.

A sample may have a high alignment rate but poor bisulfite conversion efficiency.

Always evaluate multiple quality metrics.

---

## 8. Bismark Methylation Extraction Outputs

After alignment, methylation extraction identifies methylated and unmethylated cytosines.

Bismark provides methylation extraction functionality.

Example command:

```bash
bismark_methylation_extractor \
  --gzip \
  --bedGraph \
  sample.deduplicated.bam
```

The actual command should be adapted to the library type and the intended output.

### 8.1 Common output types

Bismark methylation extraction can produce different files, including:

- Cytosine report files.
- BedGraph files.
- Genome-wide coverage files.
- Strand-specific methylation context files.

The output depends on the selected options.

### 8.2 Cytosine report

A cytosine report provides information about methylation at individual cytosine positions.

A typical report contains fields representing:

1. Chromosome.
2. Position.
3. Strand.
4. Methylated cytosine count.
5. Unmethylated cytosine count.
6. Sequence context.
7. Additional context-dependent information, depending on output format.

Check the exact file specification before parsing it.

### 8.3 Methylation contexts

Common sequence contexts include:

- CpG.
- CHG.
- CHH.

Where H represents A, C or T.

These contexts are useful because methylation patterns can differ between organisms and cell types.

For example, non-CpG methylation can be relevant in certain stem cell and developmental contexts.

---

## 9. Coverage Files

Coverage files store methylation information at genomic positions.

They commonly include:

- Chromosome.
- Position.
- Strand or region information.
- Methylated read count.
- Unmethylated read count.
- Methylation percentage.

The exact structure depends on the software and output option.

### 9.1 Example coverage table

The following is an illustrative example, not an actual sequencing result.

```text
chr1  100  +  8  2  80.0
chr1  200  +  3  7  30.0
chr1  300  -  9  1  90.0
```

For this example:

| Column | Meaning |
|---|---|
| 1 | Chromosome |
| 2 | Position |
| 3 | Strand |
| 4 | Methylated reads |
| 5 | Unmethylated reads |
| 6 | Methylation percentage |

Always verify the actual column order for the specific software output.

### 9.2 Calculate methylation percentage

\[
\text{Methylation percentage}
=
\frac{M}{M+U}\times100
\]

For the first row:

\[
\frac{8}{8+2}\times100=80\%
\]

### 9.3 Coverage depth

Coverage depth is:

\[
\text{Coverage}=M+U
\]

For the first row:

\[
8+2=10
\]

The CpG position has coverage of 10 reads.

---

## 10. BedGraph Files

BedGraph is a text-based format used to represent quantitative values across genomic intervals.

It is commonly used to visualise methylation percentages in genome browsers.

### 10.1 Structure

A standard BedGraph file contains four columns:

```text
chromosome
start
end
value
```

Example:

```text
chr1  99  100  80
chr1 199  200  30
chr1 299  300  90
```

The values in this illustrative example represent methylation percentages.

### 10.2 Coordinate convention

BedGraph uses zero-based, half-open coordinates.

For example:

```text
chr1  99  100  80
```

represents a one-base interval corresponding to position 100 in a one-based coordinate system.

This distinction is essential when combining BedGraph files with other genomic data.

### 10.3 Why use BedGraph?

BedGraph files can be used for:

- Genome browser visualisation.
- Comparing methylation tracks.
- Identifying regional methylation patterns.
- Creating continuous genomic signal tracks.

---

## 11. BED Files

BED stands for Browser Extensible Data.

It represents genomic intervals.

A basic BED file contains:

```text
chromosome
start
end
```

Additional columns can contain:

- Feature name.
- Score.
- Strand.
- Colour.
- Other annotation information.

### 11.1 Example

```text
chr1  100  200  Region_1
chr1  300  400  Region_2
```

These intervals may represent:

- Promoters.
- CpG islands.
- Differentially methylated regions.
- Enhancers.
- Other genomic features.

### 11.2 BED coordinate system

BED uses zero-based, half-open coordinates.

This means:

- Start is included.
- End is excluded.

A BED interval from 100 to 200 represents 100 bases.

### 11.3 Why is BED useful?

BED files are widely supported by:

- Genome browsers.
- BEDTools.
- bedGraphToBigWig.
- GenomicRanges workflows.
- Genomic annotation tools.

---

## 12. BigWig Files

BigWig is a compressed binary format for storing quantitative genomic signals.

It is commonly used for genome browser visualisation.

### 12.1 Features

BigWig files support:

- Efficient access to genomic regions.
- Quantitative signal visualisation.
- Large genomic datasets.
- Continuous signal tracks.

### 12.2 Common applications

DNA methylation signal tracks can be displayed alongside:

- Gene annotations.
- RNA-seq expression.
- ATAC-seq accessibility.
- Histone modification tracks.
- Other genomic signals.

### 12.3 BED versus BigWig

| Feature | BED | BigWig |
|---|---|---|
| Main purpose | Genomic intervals | Quantitative genomic signal |
| Format | Text | Binary |
| Human-readable | Yes | No, not directly |
| Typical use | Region annotation | Signal visualisation |
| Efficient regional access | Depends on indexing | Yes |

---

## 13. Methylation Count Tables

Methylation count tables contain the information required for many downstream statistical analyses.

They may include counts for individual cytosines or aggregated genomic regions.

### 13.1 Example

The following table is illustrative.

| CpG_ID | Chromosome | Position | Sample | Methylated | Unmethylated |
|---|---|---:|---|---:|---:|
| CpG_001 | chr1 | 100 | Control_01 | 8 | 2 |
| CpG_001 | chr1 | 100 | Control_02 | 7 | 3 |
| CpG_001 | chr1 | 100 | Treatment_01 | 3 | 7 |
| CpG_002 | chr1 | 200 | Control_01 | 4 | 6 |
| CpG_002 | chr1 | 200 | Treatment_01 | 9 | 1 |

### 13.2 Why retain raw counts?

Raw methylated and unmethylated counts allow statistical models to account for the number of observations supporting each methylation estimate.

A methylation percentage alone loses coverage information.

For example:

```text
Sample A:
80% methylation
10 reads

Sample B:
80% methylation
1000 reads
```

The percentages are identical, but the underlying evidence differs.

### 13.3 Important principle

Keep raw methylated and unmethylated counts whenever possible.

Do not retain only percentage values if the original count data are available.

---

## 14. Initial Quality Control of Methylation Sequencing Data

Quality control should be performed at multiple stages.

### 14.1 Raw read quality control

Common metrics include:

- Per-base sequence quality.
- Per-sequence quality scores.
- Sequence length distribution.
- GC content.
- Adapter contamination.
- Overrepresented sequences.

Tools:

- FastQC.
- MultiQC.

### 14.2 Alignment quality control

Common metrics include:

- Alignment efficiency.
- Unmapped reads.
- Mapping quality.
- Duplicate reads.
- Properly paired reads, where applicable.
- Coverage distribution.

Tools:

- Bismark reports.
- SAMtools.
- Qualimap, where appropriate.
- MultiQC.

### 14.3 Methylation-specific quality control

Additional metrics include:

- Bisulfite conversion efficiency.
- Methylation context distribution.
- Coverage per CpG site.
- Percentage of CpG sites covered.
- Duplicate levels.
- Methylation distribution.
- Strand-specific patterns.

### 14.4 Why use multiple QC tools?

No single tool evaluates every aspect of methylation sequencing quality.

FastQC assesses read-level quality, while methylation-specific reports help assess conversion and methylation-related properties.

---

## 15. Bisulfite Conversion Efficiency

Conversion efficiency measures how successfully unmethylated cytosines were converted.

Incomplete conversion can cause unmethylated cytosines to appear methylated.

### 15.1 Basic calculation

A simplified conversion efficiency calculation is:

\[
\text{Conversion efficiency}
=
\frac{\text{Converted unmethylated cytosines}}
{\text{Total unmethylated control cytosines}}
\times100
\]

For example:

```text
Converted cytosines: 990
Total unmethylated control cytosines: 1000
```

\[
\frac{990}{1000}\times100=99\%
\]

The estimated conversion efficiency is 99%.

This is an illustrative calculation.

### 15.2 Important distinction

Conversion efficiency should be assessed using an appropriate unmethylated control or validated assay-specific method.

Do not automatically treat all non-CpG cytosines in a biological sample as unmethylated.

Non-CpG methylation can occur in some biological contexts.

---

## 16. Coverage Distribution

Coverage distribution describes how many sequencing reads support each methylation measurement.

### 16.1 Example

```text
CpG_001: 10 reads
CpG_002: 25 reads
CpG_003: 100 reads
CpG_004: 5 reads
CpG_005: 80 reads
```

A coverage distribution can reveal whether most CpG sites have adequate support.

### 16.2 Why inspect coverage?

Low coverage may produce unstable estimates.

Very high coverage can also be unevenly distributed, with some regions receiving far more reads than others.

### 16.3 Coverage filtering

A minimum coverage threshold is often applied before downstream analysis.

However, the threshold should depend on:

- Experimental design.
- Assay.
- Sequencing depth.
- Statistical method.
- Biological question.

Do not select an arbitrary threshold without considering the dataset.

---

## 17. Practical: Inspect Methylation Files in Linux

The following commands demonstrate basic file inspection.

### 17.1 Create a project directory

```bash
mkdir -p ~/Methylation_Analysis/{raw_data,reference,qc,alignment,methylation,results}
```

### 17.2 Navigate to the directory

```bash
cd ~/Methylation_Analysis
```

### 17.3 Check the directory structure

```bash
tree
```

If `tree` is unavailable:

```bash
sudo apt update
sudo apt install tree
```

### 17.4 List files

```bash
ls -lh
```

### 17.5 Inspect FASTQ records

```bash
zcat sample_R1.fastq.gz | head -n 8
```

This displays the first two FASTQ records.

### 17.6 Inspect BAM headers

```bash
samtools view -H sample.sorted.bam
```

### 17.7 Count BAM alignment records

```bash
samtools view -c sample.sorted.bam
```

### 17.8 Inspect a BED file

```bash
head regions.bed
```

### 17.9 Inspect a BedGraph file

```bash
head methylation.bedGraph
```

### 17.10 Check file sizes

```bash
du -h *
```

These commands inspect files. They do not perform methylation calling or biological interpretation.

---

## 18. Practical: Read a Methylation Count Table in R

This exercise uses an illustrative table created directly in R.

It does not represent actual sequencing data.

### 18.1 Create an example table

```r
methylation_data <- data.frame(
  CpG_ID = c(
    "CpG_001",
    "CpG_002",
    "CpG_003",
    "CpG_004"
  ),

  Chromosome = c(
    "chr1",
    "chr1",
    "chr2",
    "chr2"
  ),

  Position = c(
    100,
    200,
    300,
    400
  ),

  Methylated = c(
    80,
    30,
    90,
    50
  ),

  Unmethylated = c(
    20,
    70,
    10,
    50
  )
)
```

### 18.2 Inspect the table

```r
head(methylation_data)
```

### 18.3 Calculate coverage

```r
methylation_data$Coverage <-
  methylation_data$Methylated +
  methylation_data$Unmethylated
```

### 18.4 Calculate methylation percentage

```r
methylation_data$Methylation_Percentage <-
  with(
    methylation_data,
    100 * Methylated /
      (Methylated + Unmethylated)
  )
```

### 18.5 View the result

```r
methylation_data
```

### 18.6 Calculate mean methylation percentage

```r
mean(
  methylation_data$Methylation_Percentage,
  na.rm = TRUE
)
```

This calculates the unweighted mean of the four CpG percentages.

It is not equivalent to calculating the overall methylation percentage from pooled read counts.

### 18.7 Calculate pooled methylation percentage

```r
total_methylated <- sum(
  methylation_data$Methylated
)

total_unmethylated <- sum(
  methylation_data$Unmethylated
)

pooled_methylation <-
  100 * total_methylated /
  (total_methylated + total_unmethylated)

pooled_methylation
```

The pooled value weights each CpG position by its read coverage.

This may answer a different question from the unweighted mean.

### 18.8 Export the table

```r
write.csv(
  methylation_data,
  "methylation_summary.csv",
  row.names = FALSE
)
```

---

## 19. Practical: Create a GenomicRanges Object in R

GenomicRanges is a Bioconductor package for representing genomic intervals.

It is useful when combining methylation positions with genomic annotations.

### 19.1 Install and load the package

```r
if (!requireNamespace(
  "BiocManager",
  quietly = TRUE
)) {
  install.packages("BiocManager")
}

BiocManager::install("GenomicRanges")
```

Load the package:

```r
library(GenomicRanges)
library(IRanges)
```

### 19.2 Create a genomic ranges object

```r
methylation_gr <- GRanges(
  seqnames = methylation_data$Chromosome,

  ranges = IRanges(
    start = methylation_data$Position,
    end = methylation_data$Position
  ),

  Methylated = methylation_data$Methylated,

  Unmethylated = methylation_data$Unmethylated
)
```

This represents each CpG position as a one-base genomic range.

The example assumes that `Position` contains one-based genomic coordinates.

### 19.3 Inspect the object

```r
methylation_gr
```

### 19.4 Extract chromosome names

```r
seqnames(methylation_gr)
```

### 19.5 Extract genomic positions

```r
start(methylation_gr)
```

### 19.6 Calculate coverage

```r
coverage <-
  mcols(methylation_gr)$Methylated +
  mcols(methylation_gr)$Unmethylated

coverage
```

### 19.7 Important coordinate consideration

GenomicRanges uses one-based closed coordinates.

BED and BedGraph use zero-based, half-open coordinates.

Convert coordinates carefully when moving between these formats.

---

## 20. MultiQC for Summarising Quality Control

MultiQC collects quality-control reports from multiple samples and tools into one report.

It is useful for comparing sequencing quality across a complete experiment.

### 20.1 Install MultiQC

One option is to use a dedicated Python environment.

```bash
python3 -m venv ~/multiqc_env
```

Activate it:

```bash
source ~/multiqc_env/bin/activate
```

Install MultiQC:

```bash
pip install multiqc
```

Check the installation:

```bash
multiqc --version
```

### 20.2 Run MultiQC

Navigate to the directory containing the QC reports.

```bash
cd ~/Methylation_Analysis/qc
```

Run:

```bash
multiqc .
```

### 20.3 Output

MultiQC generally produces:

```text
multiqc_report.html
multiqc_data/
```

Open the HTML report in a browser.

### 20.4 What can MultiQC summarise?

Depending on the installed version and supported input reports, MultiQC can summarise:

- FastQC results.
- Bismark reports.
- Alignment statistics.
- Other supported sequencing QC reports.

MultiQC does not replace the underlying tools. It collects and summarises their outputs.

---

## 21. Common File and Quality Control Mistakes

### Mistake 1: Mixing genome assemblies

Using GRCh37 coordinates with GRCh38 annotations can produce incorrect overlaps.

### Mistake 2: Ignoring chromosome naming differences

`chr1` and `1` may not be recognised as matching sequence names.

### Mistake 3: Treating all methylation percentages as equally reliable

A value supported by five reads is not equivalent in evidence to a value supported by hundreds of reads.

### Mistake 4: Using ordinary alignment for bisulfite reads

Bisulfite conversion changes sequence composition. Use an appropriate bisulfite-aware alignment workflow.

### Mistake 5: Ignoring conversion efficiency

Incomplete conversion can inflate apparent methylation.

### Mistake 6: Discarding raw methylation counts

Methylated and unmethylated counts are valuable for downstream statistical modelling.

### Mistake 7: Confusing BED and GenomicRanges coordinates

BED uses zero-based, half-open coordinates. GenomicRanges uses one-based, closed coordinates.

### Mistake 8: Assuming MultiQC performs quality correction

MultiQC summarises reports. It does not automatically repair poor-quality sequencing data.

### Mistake 9: Treating alignment rate as the only quality measure

Alignment, conversion efficiency, coverage, duplication and methylation context should all be considered.

---

## 22. Best Practices Checklist

Before downstream methylation analysis:

- [ ] Confirm the reference genome assembly.
- [ ] Confirm chromosome naming conventions.
- [ ] Check FASTQ file integrity.
- [ ] Inspect raw read quality.
- [ ] Confirm that the appropriate bisulfite-aware aligner was used.
- [ ] Inspect alignment reports.
- [ ] Check duplicate levels.
- [ ] Evaluate bisulfite conversion efficiency.
- [ ] Inspect methylation context distributions.
- [ ] Examine coverage distribution.
- [ ] Retain methylated and unmethylated read counts.
- [ ] Confirm genomic coordinate conventions.
- [ ] Check sample metadata.
- [ ] Summarise QC reports across samples.

---

## 23. Key Takeaways

1. FASTQ files contain raw sequencing reads and base quality scores.
2. FASTA files contain reference genome sequences.
3. GTF and GFF3 files contain genomic annotations.
4. SAM and BAM files store sequencing alignments.
5. Bisulfite-aware aligners are required for standard bisulfite sequencing data.
6. Bismark can align bisulfite reads and extract methylation information.
7. Coverage files contain methylated and unmethylated read counts.
8. BedGraph represents quantitative genomic signals.
9. BED represents genomic intervals.
10. BigWig is useful for efficient genome browser visualisation.
11. Raw methylation counts should be retained for statistical analysis.
12. Reference genome consistency is essential.
13. Bisulfite conversion efficiency is an important methylation-specific QC metric.
14. Sequencing coverage influences the reliability of methylation estimates.
15. MultiQC can summarise QC reports from multiple samples and tools.

---

## 24. References and Documentation

1. Bismark documentation: https://www.bioinformatics.babraham.ac.uk/projects/bismark/
2. Bismark GitHub: https://github.com/FelixKrueger/Bismark
3. SAMtools documentation: https://www.htslib.org/
4. FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
5. MultiQC: https://multiqc.info/
6. BEDTools: https://bedtools.readthedocs.io/
7. UCSC Genome Browser: https://genome.ucsc.edu/
8. Bioconductor GenomicRanges: https://bioconductor.org/packages/GenomicRanges/
9. Bioconductor documentation: https://www.bioconductor.org/
10. Ensembl genome browser: https://www.ensembl.org/
