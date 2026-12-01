
# 09. Alignment Quality Control and BAM File Processing

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why alignment quality control is necessary.
- Understand the main quality metrics used to evaluate aligned sequencing reads.
- Explore BAM files using SAMtools.
- Interpret alignment flags and mapping quality.
- Identify unmapped, secondary, supplementary and duplicate reads.
- Calculate mapping and coverage statistics.
- Understand PCR and optical duplicates.
- Mark duplicate reads when appropriate.
- Filter BAM files using alignment criteria.
- Generate coverage and depth information.
- Understand how to inspect alignments using a genome browser.
- Prepare quality-controlled BAM files for downstream analysis.
- Recognise why DNA-seq and RNA-seq require different quality-control considerations.

---

## 2. What is alignment quality control?

After sequencing reads have been aligned to a reference genome, the resulting alignment files must be evaluated.

This process is called **alignment quality control (alignment QC)**.

Alignment QC helps determine whether the reads have been mapped appropriately and whether the resulting data are suitable for downstream analysis.

For example:

- In DNA-seq, poor alignment may affect variant calling.
- In RNA-seq, incorrect alignment may affect gene expression estimates.
- In ATAC-seq, poor alignment may affect the identification of accessible chromatin regions.
- In ChIP-seq, alignment problems may affect the identification of protein-binding regions.

Alignment QC is therefore an important part of an NGS workflow.

### 2.1 Why is alignment QC necessary?

A sequencing experiment can generate millions of reads, but not every read will align correctly.

Possible problems include:

- Poor-quality reads.
- Incorrect reference genome.
- Contamination.
- Incorrect sample identification.
- Unexpected read-pair orientation.
- High duplication.
- Low mapping quality.
- Poor coverage.
- Incorrect alignment parameters.

Without quality control, these problems may affect downstream biological conclusions.

### 2.2 Alignment QC workflow

```text
Sequencing FASTQ files
          |
          v
Read quality control
          |
          v
Read trimming and filtering
          |
          v
Read alignment
          |
          v
SAM/BAM generation
          |
          v
Coordinate sorting
          |
          v
BAM indexing
          |
          v
Alignment quality control
          |
          v
Duplicate assessment
          |
          v
Filtering (when appropriate)
          |
          v
Coverage and visual inspection
          |
          v
Downstream analysis
```

---

## 3. Understanding the BAM file

BAM stands for **Binary Alignment/Map**.

It is a compressed binary format used to store information about sequencing reads and their alignment to a reference sequence.

A BAM file contains information such as:

- Read name.
- Alignment flag.
- Reference chromosome or contig.
- Alignment position.
- Mapping quality.
- CIGAR string.
- Read sequence.
- Base quality scores.
- Optional alignment tags.

BAM files are commonly used in:

- Variant calling.
- RNA-seq analysis.
- ChIP-seq.
- ATAC-seq.
- Genome-browser visualisation.
- Coverage analysis.

### 3.1 Why is BAM preferred over SAM?

| Feature | SAM | BAM |
|---|---|---|
| Format | Text | Binary |
| Human-readable | Yes | No |
| File size | Usually larger | Usually smaller |
| Compression | Not inherent to the text format | Binary compressed representation |
| Genomic indexing | Not normally used for routine regional access | Commonly indexed |
| Downstream compatibility | Supported | Widely used |

BAM is generally more practical for storing and processing large alignment datasets.

### 3.2 Why are sorting and indexing important?

A BAM file is often coordinate-sorted before downstream analysis.

**Sorting** organises alignment records according to their genomic positions.

**Indexing** creates an additional file that allows software to retrieve reads from particular genomic regions efficiently.

Example:

```bash
samtools sort input.bam -o input.sorted.bam
samtools index input.sorted.bam
```

The resulting files are:

```text
input.sorted.bam
input.sorted.bam.bai
```

---

## 4. Setting up the project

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
│   └── SampleA.sorted.bam.bai
│
├── qc/
│
├── filtered/
│
├── logs/
│
└── results/
```

Move into the project directory:

```bash
cd ~/NGS_Project
```

Create the required directories if they do not already exist:

```bash
mkdir -p qc filtered logs results
```

Check the alignment files:

```bash
ls -lh alignment/
```

Check that the BAM index is present:

```bash
ls -lh alignment/*.bai
```

**Important:** The commands in this chapter use `SampleA.sorted.bam` as an example. Replace this with the actual filename in your project.

---

## 5. Checking BAM file integrity

Before interpreting alignment statistics, check whether the BAM file is structurally readable.

### 5.1 Use SAMtools quickcheck

```bash
samtools quickcheck -v alignment/SampleA.sorted.bam
```

This performs a quick check for common file-format and truncation problems.

If the command produces no output, it has not detected the problems checked by this command.

However, this does not prove that every alignment record is biologically correct.

### 5.2 Check the BAM header

```bash
samtools view -H alignment/SampleA.sorted.bam
```

The header contains information about the alignment file.

Important header records include:

| Header | Information |
|---|---|
| `@HD` | File format and sorting information |
| `@SQ` | Reference sequence information |
| `@RG` | Read-group information |
| `@PG` | Program information |

Example:

```text
@HD VN:1.6 SO:coordinate
@SQ SN:chr1 LN:248956422
@RG ID:SampleA SM:SampleA PL:ILLUMINA
```

Explanation:

- `VN`: SAM format version.
- `SO`: Sorting order.
- `SN`: Reference sequence name.
- `LN`: Reference sequence length.
- `ID`: Read-group identifier.
- `SM`: Sample identifier.
- `PL`: Sequencing platform.

The chromosome names and reference lengths should be compatible with the reference genome used for alignment.

### 5.3 Save the header

```bash
samtools view -H alignment/SampleA.sorted.bam \
> qc/SampleA_header.txt
```

This creates a text file containing the BAM header.

---

## 6. Understanding SAM/BAM alignment flags

Each alignment record contains a numerical field called the **FLAG**.

The FLAG field stores information about the alignment using a set of bitwise values.

It describes properties such as:

- Whether the read is paired.
- Whether the read is mapped.
- Whether its mate is mapped.
- Whether the alignment is primary or secondary.
- Whether the read is supplementary.
- Whether the read is marked as a duplicate.
- Whether the read failed quality control.

### 6.1 Important alignment flags

| Flag | Meaning |
|---|---|
| 1 | Read is paired |
| 2 | Read is properly paired |
| 4 | Read is unmapped |
| 8 | Mate is unmapped |
| 16 | Read is reverse-strand aligned |
| 32 | Mate is reverse-strand aligned |
| 64 | First read in a pair |
| 128 | Second read in a pair |
| 256 | Secondary alignment |
| 512 | Read failed platform/vendor quality checks |
| 1024 | Duplicate read |
| 2048 | Supplementary alignment |

A single alignment record can contain multiple flags simultaneously.

For example, a paired read can be properly paired and aligned to the reverse strand.

### 6.2 Why are alignment flags important?

Flags help identify different types of alignment records.

For example:

- Unmapped reads may need separate investigation.
- Secondary alignments can indicate alternative mapping locations.
- Supplementary alignments can represent split or chimeric alignments.
- Duplicate flags identify reads marked as duplicates.
- Failed QC flags identify reads that did not pass the sequencing platform's quality checks.

These flags should be interpreted according to the analysis objective.

### 6.3 View alignment records

```bash
samtools view alignment/SampleA.sorted.bam | head
```

This displays the first few alignment records.

To display only the first ten records:

```bash
samtools view alignment/SampleA.sorted.bam | head -n 10
```

To display the header and the first records:

```bash
samtools view -h alignment/SampleA.sorted.bam | head
```

---

## 7. Generating alignment statistics

SAMtools provides several commands for assessing alignment files.

### 7.1 SAMtools flagstat

Run:

```bash
samtools flagstat alignment/SampleA.sorted.bam
```

This command reports alignment statistics based primarily on the FLAG field.

Common output categories include:

- Total records.
- Primary alignments.
- Secondary alignments.
- Supplementary alignments.
- Duplicate records.
- Mapped records.
- Properly paired records.
- Singletons.
- Records with mates mapped to different reference sequences.

Save the output:

```bash
samtools flagstat alignment/SampleA.sorted.bam \
> qc/SampleA_flagstat.txt
```

### 7.2 SAMtools stats

Run:

```bash
samtools stats alignment/SampleA.sorted.bam \
> qc/SampleA_stats.txt
```

This generates more detailed alignment statistics.

The report may contain:

- Total sequences.
- Mapped reads.
- Unmapped reads.
- Error rates.
- Insert-size information.
- Base composition.
- Alignment quality information.
- Read-length statistics.

### 7.3 SAMtools idxstats

Run:

```bash
samtools idxstats alignment/SampleA.sorted.bam \
> qc/SampleA_idxstats.txt
```

This reports information for each reference sequence.

The output contains four columns:

| Column | Meaning |
|---|---|
| 1 | Reference sequence name |
| 2 | Reference sequence length |
| 3 | Number of mapped reads |
| 4 | Number of unmapped reads |

For example, the output may contain:

```text
chr1    248956422    1250000    120
chr2    242193529    980000     95
```

These values are illustrative only.

### 7.4 Compare the statistics

The three commands provide different types of information.

| Command | Main purpose |
|---|---|
| `samtools flagstat` | Summary of alignment categories |
| `samtools stats` | Detailed alignment statistics |
| `samtools idxstats` | Mapping information by reference sequence |

Using more than one report gives a broader understanding of alignment quality.

---

## 8. Mapping quality (MAPQ)

Mapping quality describes the confidence assigned by an aligner to the placement of a read.

It is different from base quality.

### 8.1 Base quality versus mapping quality

**Base quality:**

Describes the confidence in an individual sequenced nucleotide.

**Mapping quality:**

Describes the confidence in the genomic placement of an aligned read.

| Feature | Base quality | Mapping quality |
|---|---|---|
| Describes | Confidence in a nucleotide | Confidence in read placement |
| Associated with | Individual bases | Alignment record |
| Stored in | FASTQ and SAM/BAM records | SAM/BAM MAPQ field |
| Influenced by | Sequencing error probability | Ambiguity of alignment |

A read can have high base quality but low mapping quality if it matches several genomic regions.

### 8.2 What does a high MAPQ indicate?

A higher mapping quality generally indicates greater confidence in the placement of a read.

However, MAPQ values are aligner-dependent.

Different alignment programs may calculate or report mapping quality differently.

Therefore, MAPQ values should not automatically be treated as directly comparable across different aligners.

### 8.3 Inspect MAPQ values

The MAPQ value is the fifth column in a SAM alignment record.

For example:

```bash
samtools view alignment/SampleA.sorted.bam | head
```

The fifth column contains MAPQ.

To display only the first few MAPQ values:

```bash
samtools view alignment/SampleA.sorted.bam \
| awk '{print $5}' \
| head
```

---

## 9. Duplicate reads

Duplicate reads are sequencing reads that appear to originate from the same original DNA fragment.

Duplicates can arise during:

- PCR amplification during library preparation.
- Optical duplication during sequencing.
- Other technical processes.

High duplication can reduce the effective amount of independent sequencing information.

However, not every repeated sequence represents an unwanted technical duplicate.

### 9.1 PCR duplicates

During library preparation, DNA fragments may be amplified using PCR.

If the same original DNA fragment is amplified multiple times, multiple sequencing reads may originate from that fragment.

These are called PCR duplicates.

### 9.2 Optical duplicates

Optical duplicates can arise when a sequencing instrument incorrectly identifies a single cluster as multiple clusters.

These represent a sequencing-related technical artefact.

### 9.3 Biological duplicates versus technical duplicates

It is important to distinguish:

- Biological replicates: Independent biological samples.
- Technical replicates: Repeated measurements or processing of the same biological material.
- PCR duplicates: Repeated sequencing observations derived from the same original library fragment.

Biological replicates should not be treated as duplicate reads.

### 9.4 Are duplicates always removed?

No.

Duplicate handling depends on the experiment and downstream analysis.

For example:

| Experiment | Duplicate handling |
|---|---|
| WGS | Duplicate marking is commonly performed |
| WES | Duplicate marking is commonly performed |
| Targeted DNA sequencing | Duplicate handling is important |
| Bulk RNA-seq | Repeated reads may represent genuine transcript abundance |
| scRNA-seq | UMI-based deduplication is generally used in appropriate workflows |
| ATAC-seq | Duplicate handling is important, but protocol and analysis matter |
| ChIP-seq | Duplicate handling depends on library complexity and experimental design |

**Important:** Do not automatically remove all duplicates from every BAM file.

In RNA-seq, highly expressed genes can naturally generate many reads with similar or identical alignments.

In UMI-based sequencing, molecular barcodes help distinguish original molecules from amplification copies.

---

## 10. Marking duplicates using Picard

Picard is a collection of tools for working with high-throughput sequencing data.

Its `MarkDuplicates` tool identifies reads that are likely to originate from the same original DNA fragment.

It marks duplicate records in the BAM file rather than necessarily removing them.

### 10.1 Install or obtain Picard

Picard is distributed as a Java-based tool.

Follow the official installation instructions:

https://broadinstitute.github.io/picard/

The following example assumes that a Picard JAR file is available.

### 10.2 Run MarkDuplicates

Input:

`SampleA.sorted.bam`

Command:

```bash
java -jar picard.jar MarkDuplicates \
I=alignment/SampleA.sorted.bam \
O=alignment/SampleA.marked.bam \
M=qc/SampleA_duplicate_metrics.txt
```

Explanation:

| Parameter | Meaning |
|---|---|
| `I` | Input BAM file |
| `O` | Output BAM file |
| `M` | Duplicate metrics output |

The input BAM should be coordinate-sorted.

### 10.3 What does MarkDuplicates produce?

The command produces:

```text
SampleA.marked.bam
SampleA_duplicate_metrics.txt
```

The output BAM contains duplicate flags.

The metrics file reports information about duplicate reads and library complexity.

### 10.4 What happens to duplicate reads?

By default, duplicate reads are marked rather than removed.

The duplicate flag is:

`1024`

This allows downstream tools to recognise duplicate records.

To count records marked as duplicates:

```bash
samtools view -c -f 1024 alignment/SampleA.marked.bam
```

To count records that are not marked as duplicates:

```bash
samtools view -c -F 1024 alignment/SampleA.marked.bam
```

These counts are alignment-record counts. For paired-end data, one fragment may contribute two records.

### 10.5 Why is marking preferable to immediate removal?

Marking preserves the original alignment records while identifying potential duplicates.

This allows downstream software to decide how duplicate reads should be handled.

It also makes it possible to compare results with and without duplicate filtering.

---

## 11. Marking duplicates using SAMtools

SAMtools also provides a `markdup` command.

This command requires a specific preparation workflow.

### 11.1 Step 1: Collate the BAM file

```bash
samtools collate \
-o alignment/SampleA.collated.bam \
alignment/SampleA.sorted.bam
```

Collating groups records from the same read pair together.

### 11.2 Step 2: Run fixmate

```bash
samtools fixmate -m \
alignment/SampleA.collated.bam \
alignment/SampleA.fixmate.bam
```

This adds mate-related information required by `markdup`.

The `-m` option adds the mate score tag used during duplicate marking.

### 11.3 Step 3: Coordinate-sort the BAM file

```bash
samtools sort \
-o alignment/SampleA.fixmate.sorted.bam \
alignment/SampleA.fixmate.bam
```

### 11.4 Step 4: Mark duplicates

```bash
samtools markdup -s \
alignment/SampleA.fixmate.sorted.bam \
alignment/SampleA.marked.samtools.bam
```

The `-s` option requests duplicate statistics.

### 11.5 Step 5: Index the marked BAM file

```bash
samtools index alignment/SampleA.marked.samtools.bam
```

The resulting BAM file contains duplicate flags.

**Important:** Do not run Picard MarkDuplicates and SAMtools markdup unnecessarily one after another on the same data. Choose an appropriate duplicate-marking method for the workflow.

---

## 12. Filtering alignment records

Filtering allows selected alignment records to be retained or excluded according to defined criteria.

Filtering can be based on:

- Mapping quality.
- Alignment flags.
- Reference sequence.
- Genomic coordinates.
- Duplicate status.

Filtering must be performed according to the downstream analysis.

### 12.1 Filter using mapping quality

For example, retain alignments with MAPQ of at least 20:

```bash
samtools view -b -q 20 \
alignment/SampleA.sorted.bam \
-o filtered/SampleA.mapq20.bam
```

Explanation:

- `-b`: Output BAM format.
- `-q 20`: Retain alignments with mapping quality at least 20.
- `-o`: Specify the output filename.

A MAPQ threshold of 20 is only an example. The appropriate threshold depends on the aligner and the analysis.

### 12.2 Exclude unmapped, secondary and supplementary records

```bash
samtools view -b -F 0x904 \
alignment/SampleA.sorted.bam \
-o filtered/SampleA.primary_mapped.bam
```

The combined flag `0x904` excludes:

- `0x4`: Unmapped.
- `0x100`: Secondary alignment.
- `0x800`: Supplementary alignment.

This retains primary mapped records, including records marked as duplicates or failed QC unless additional filters are applied.

### 12.3 Exclude duplicate records

If duplicate marking has already been performed:

```bash
samtools view -b -F 1024 \
alignment/SampleA.marked.bam \
-o filtered/SampleA.no_duplicates.bam
```

This excludes records carrying the duplicate flag.

Do not apply this filter automatically to RNA-seq data or other experiments where repeated alignments may represent genuine biological signal.

### 12.4 Combine filtering criteria

For example, retain primary mapped records with MAPQ of at least 20 and exclude duplicates:

```bash
samtools view -b \
-q 20 \
-F 0xD04 \
alignment/SampleA.marked.bam \
-o filtered/SampleA.filtered.bam
```

The combined flag `0xD04` excludes:

- Unmapped records.
- Secondary alignments.
- Duplicate records.
- Supplementary alignments.

This is an illustrative filtering choice, not a universal recommendation.

### 12.5 Sort and index filtered BAM files

After filtering:

```bash
samtools sort \
filtered/SampleA.filtered.bam \
-o filtered/SampleA.filtered.sorted.bam
```

Index:

```bash
samtools index filtered/SampleA.filtered.sorted.bam
```

Check the resulting files:

```bash
ls -lh filtered/
```

---

## 13. Coverage and sequencing depth

Coverage and sequencing depth are important measurements in NGS.

They describe how much sequencing information is available across the reference genome or specific genomic regions.

### 13.1 What is sequencing depth?

Sequencing depth describes how many sequencing reads cover a particular genomic position.

For example:

- 1× depth means approximately one read covers a position.
- 10× depth means approximately ten reads cover a position.
- 30× depth means approximately thirty reads cover a position.

Actual depth varies across the genome.

### 13.2 What is coverage?

Coverage can refer to the proportion of a reference region that has been covered by at least a specified number of reads.

For example:

- 90% of a target region covered at 10×.
- 95% of a genome covered at 20×.

Coverage should always be reported with the threshold used.

### 13.3 Difference between depth and coverage

| Measurement | Meaning |
|---|---|
| Depth | Number of reads covering a position |
| Coverage percentage | Proportion of a region reaching a specified depth |

A dataset can have high average depth but still contain genomic regions with poor coverage.

### 13.4 Calculate per-position depth

Use:

```bash
samtools depth alignment/SampleA.sorted.bam \
> qc/SampleA_depth.txt
```

This produces per-position depth information.

The output contains:

1. Reference sequence.
2. Genomic position.
3. Read depth.

### 13.5 Include positions with zero coverage

```bash
samtools depth -a alignment/SampleA.sorted.bam \
> qc/SampleA_depth_all_positions.txt
```

The `-a` option includes positions with zero depth under the command's reporting rules.

### 13.6 Calculate depth in a specific region

For example:

```bash
samtools depth \
-r chr1:100000-200000 \
alignment/SampleA.sorted.bam
```

This reports depth across the specified region.

Replace the chromosome and coordinates with the region of interest.

### 13.7 Calculate coverage statistics

```bash
samtools coverage alignment/SampleA.sorted.bam \
> qc/SampleA_coverage.txt
```

This reports coverage statistics by reference sequence.

The output includes information such as:

- Reference sequence.
- Length.
- Number of reads.
- Covered bases.
- Coverage percentage.
- Mean depth.

Coverage results depend on the selected command options and the alignment records included.

---

## 14. Insert-size distribution

For paired-end sequencing, insert size refers to the length of the original DNA fragment represented by a read pair.

The insert size is not necessarily equal to the read length.

For example:

- Read 1 length: 150 bases.
- Read 2 length: 150 bases.
- Original DNA fragment: approximately 350 bases.

The sequenced ends overlap only if the insert is sufficiently short.

### 14.1 Why is insert size important?

Insert-size information can help identify:

- Library preparation problems.
- Unexpected fragment-size distributions.
- Abnormal paired-end alignments.
- Potential contamination.
- Differences between sequencing libraries.

### 14.2 Collect insert-size metrics using Picard

Picard provides `CollectInsertSizeMetrics`.

Example:

```bash
java -jar picard.jar CollectInsertSizeMetrics \
I=alignment/SampleA.sorted.bam \
O=qc/SampleA_insert_size_metrics.txt \
H=qc/SampleA_insert_size_histogram.pdf
```

This generates:

- A metrics text file.
- An insert-size histogram.

### 14.3 Interpreting the histogram

A typical insert-size histogram displays:

- X-axis: Insert size.
- Y-axis: Number of read pairs.

A relatively concentrated distribution may indicate a consistent library fragment size.

A broad or unusual distribution may require further investigation.

The expected distribution depends on the library preparation protocol.

---

## 15. RNA-seq-specific alignment QC

RNA-seq alignment QC requires additional checks because RNA-derived reads may span exon–exon junctions.

Useful RNA-seq metrics include:

- Uniquely mapped reads.
- Multi-mapped reads.
- Reads spanning splice junctions.
- Exonic, intronic and intergenic read distribution.
- Gene-body coverage.
- Strand specificity.
- Ribosomal RNA contamination.
- Insert-size distribution.

### 15.1 STAR alignment summary

STAR produces a file called:

`Log.final.out`

This file contains useful RNA-seq alignment statistics.

It reports metrics such as:

- Number of input reads.
- Uniquely mapped reads.
- Multi-mapped reads.
- Mismatch rate.
- Reads mapped to too many loci.
- Chimeric reads.

Example:

```bash
cat alignment/SampleA_STAR_Log.final.out
```

Review this file for each sample.

### 15.2 HISAT2 alignment summary

HISAT2 reports an alignment summary in its diagnostic output.

If the summary was redirected to a log:

```bash
cat logs/SampleA_hisat2.log
```

The report includes information about:

- Overall alignment rate.
- Concordant paired-end alignment.
- Discordant paired-end alignment.
- Unpaired alignment results.

### 15.3 RSeQC

RSeQC is a collection of tools for RNA-seq quality control.

It can assess:

- Read distribution.
- Gene-body coverage.
- Junction saturation.
- Strand specificity.
- Inferential experiment design and alignment characteristics.

Official documentation:

https://rseqc.sourceforge.net/

Some RSeQC analyses require a compatible gene annotation BED file.

Do not assume that a GTF file can be supplied directly to every RSeQC command.

### 15.4 Why is RNA-seq duplicate handling different?

RNA-seq read abundance reflects transcript abundance.

Highly expressed genes can naturally produce many reads from the same transcript regions.

Therefore, identical or overlapping alignments do not necessarily represent PCR duplicates.

UMI-based workflows use molecular identifiers to distinguish original molecules from amplification copies.

Duplicate handling should follow the library preparation protocol and the downstream RNA-seq analysis.

---

## 16. DNA-seq-specific alignment QC

DNA-seq alignment QC often focuses on:

- Mapping percentage.
- Properly paired reads.
- Duplicate rate.
- Mapping quality.
- Insert-size distribution.
- Coverage uniformity.
- Target-region coverage for WES.
- Contamination.
- Reference compatibility.

### 16.1 Why is duplicate assessment important in DNA-seq?

PCR amplification can generate multiple reads from the same original DNA fragment.

This may cause some genomic positions to appear more deeply sequenced than they really are in terms of independent molecules.

Duplicate marking helps downstream tools account for this.

### 16.2 Coverage uniformity

Coverage uniformity describes how consistently sequencing reads are distributed across genomic regions.

For example, in whole-exome sequencing, some targeted exons may have high coverage while others have very low coverage.

Uneven coverage can affect variant detection.

### 16.3 Targeted-region coverage

For WES or targeted sequencing, coverage should be evaluated over the intended target regions.

Whole-genome coverage statistics alone may not adequately describe whether the required exons or target intervals were sequenced sufficiently.

---

## 17. Visualising alignments using IGV

IGV stands for **Integrative Genomics Viewer**.

It is a genome browser used to visually inspect sequencing alignments and genomic features.

IGV can display:

- Reference genome.
- BAM alignment tracks.
- Gene annotations.
- Coverage tracks.
- Variant calls.
- Genomic coordinates.

### 17.1 Why use IGV?

Alignment statistics provide numerical summaries, but visual inspection helps investigate specific genomic regions.

For example, IGV can help assess:

- Whether reads align consistently around a variant.
- Whether reads support an insertion or deletion.
- Whether reads span exon–exon junctions.
- Whether coverage is uneven.
- Whether alignments appear suspicious.
- Whether a candidate gene region has adequate read support.

### 17.2 Files required for IGV

Common inputs include:

- Reference genome.
- Coordinate-sorted BAM file.
- BAM index file.
- Gene annotation track.

Example:

```text
SampleA.sorted.bam
SampleA.sorted.bam.bai
```

The BAM index is needed for efficient regional access.

### 17.3 Basic inspection workflow

1. Open IGV.
2. Select the appropriate reference genome.
3. Load the BAM file.
4. Load the corresponding annotation track.
5. Search for a chromosome, gene or genomic coordinate.
6. Examine the read alignments and coverage.
7. Investigate unusual alignment patterns.

### 17.4 What should be checked?

| Feature | What to examine |
|---|---|
| Read alignment | Whether reads align consistently |
| Coverage | Whether the region has sufficient depth |
| Mismatches | Whether unusual mismatch patterns occur |
| Insertions/deletions | Whether reads support the event |
| Paired reads | Whether read pairs have expected orientation and spacing |
| Splice junctions | Whether RNA-seq reads support exon junctions |

Visual inspection is useful for investigating specific regions, but it does not replace systematic QC.

---

## 18. Comparing samples using alignment QC metrics

For experiments involving multiple samples, alignment metrics should be compared across all samples.

Example:

| Sample | Total reads | Mapping rate | Properly paired | Duplicate rate |
|---|---:|---:|---:|---:|
| SampleA | 20 million | 95% | 91% | 12% |
| SampleB | 22 million | 93% | 89% | 15% |
| SampleC | 18 million | 72% | 65% | 38% |

The values are illustrative, not experimental results.

SampleC has a lower mapping rate and higher duplicate rate than the other samples.

This may indicate a technical problem that requires investigation.

Possible explanations include:

- Poor library complexity.
- Contamination.
- Incorrect reference.
- Low-quality reads.
- Library preparation differences.

### 18.1 Why compare samples?

Comparing QC metrics can identify:

- Outlier samples.
- Batch effects.
- Poor sequencing libraries.
- Sample mix-ups.
- Differences in sequencing depth.
- Unexpected mapping patterns.

A sample should not be removed solely because one metric differs from the others.

Investigate the cause and document any exclusion decisions.

---

## 19. Common errors and troubleshooting

### Error 1: BAM index not found

Possible causes:

- BAM file has not been indexed.
- Index file has a different name.
- BAM file was modified after indexing.

Solution:

```bash
samtools index alignment/SampleA.sorted.bam
```

### Error 2: BAM file is not coordinate-sorted

Possible cause:

- BAM was not sorted after alignment or filtering.

Solution:

```bash
samtools sort input.bam -o input.sorted.bam
samtools index input.sorted.bam
```

### Error 3: Duplicate marking fails

Possible causes:

- Incorrect input sort order.
- Missing mate information for SAMtools markdup.
- Incomplete BAM file.
- Insufficient memory or disk space.

Solution:

Check the required preparation workflow and inspect the error log.

### Error 4: Very high duplicate rate

Possible causes:

- Low library complexity.
- Excessive PCR amplification.
- Low input DNA.
- High sequencing depth relative to library complexity.
- Biological or technical characteristics of the experiment.

Solution:

Review library preparation, sequencing depth and experimental design before deciding whether the sample is unsuitable.

### Error 5: Low coverage in specific genomic regions

Possible causes:

- GC-content bias.
- Uneven capture efficiency.
- Repetitive regions.
- Poor library representation.
- Reference-related problems.

Solution:

Investigate coverage by region and compare it with the target design and experimental requirements.

### Error 6: Unexpected chromosome names

Possible causes:

- Different reference genome naming conventions.
- Incompatible annotation.
- Different genome assembly.

For example:

```text
chr1
```

and

```text
1
```

may refer to the same chromosome but use different naming conventions.

Solution:

Confirm that the FASTA, annotation and BAM use compatible reference sequence names.

### Error 7: Unexpected RNA-seq splice-junction statistics

Possible causes:

- Incorrect reference genome.
- Incompatible annotation.
- Poor RNA quality.
- Incorrect aligner choice.
- Inadequate read length.
- Incorrect library preparation information.

Solution:

Review the RNA-seq library, reference and alignment settings.

---

## 20. Important best practices

1. Check BAM integrity before downstream analysis.
2. Confirm the reference genome and chromosome naming convention.
3. Use coordinate-sorted BAM files for routine regional access.
4. Index BAM files after sorting.
5. Review `flagstat`, `stats` and `idxstats`.
6. Examine mapping quality and alignment flags.
7. Assess duplicates according to the sequencing experiment.
8. Do not automatically remove duplicates from RNA-seq data.
9. Use UMI-aware methods when appropriate for UMI-based sequencing.
10. Evaluate coverage across relevant genomic regions.
11. Compare QC metrics across samples.
12. Use IGV to investigate suspicious genomic regions.
13. Preserve original alignment files before applying filters.
14. Record filtering thresholds and software versions.
15. Do not discard samples based on a single QC statistic without investigation.

---

## 21. Complete alignment QC workflow

```text
Coordinate-sorted BAM
          |
          v
Check BAM integrity
          |
          v
Inspect BAM header
          |
          v
Generate alignment statistics
          |
          +----------------------+
          |                      |
          v                      v
     flagstat                 stats
          |                      |
          +----------+-----------+
                     |
                     v
             Evaluate MAPQ
                     |
                     v
           Assess duplicate reads
                     |
                     v
          Evaluate coverage/depth
                     |
                     v
        RNA-seq or DNA-seq specific QC
                     |
                     v
             Visualise in IGV
                     |
                     v
        Apply justified filtering
                     |
                     v
        Prepare downstream BAM file
```

---

## 22. Key takeaways

- Alignment QC evaluates the reliability of mapped sequencing reads.
- BAM files contain alignment records in a compressed binary format.
- SAMtools provides commands for inspecting and processing BAM files.
- `samtools quickcheck` performs a basic file-integrity check.
- `samtools flagstat` reports alignment categories based on alignment flags.
- `samtools stats` provides detailed alignment statistics.
- `samtools idxstats` reports mapped and unmapped reads by reference sequence.
- Mapping quality describes confidence in read placement.
- PCR and optical duplicates can affect the number of independent sequencing fragments.
- Picard MarkDuplicates and SAMtools markdup can identify and mark duplicates.
- Duplicate handling depends on the sequencing experiment.
- Coverage describes how sequencing reads represent genomic regions.
- Insert-size metrics help assess paired-end library characteristics.
- RNA-seq requires additional checks related to splice junctions and transcript coverage.
- IGV enables visual inspection of alignments and genomic regions.
- Filtering should be justified by the requirements of the downstream analysis.

---

## 23. Useful documentation and resources

### SAMtools

- SAMtools documentation: https://www.htslib.org/doc/samtools.html
- SAM/BAM format specifications: https://samtools.github.io/hts-specs/

### Picard

- Picard documentation: https://broadinstitute.github.io/picard/
- MarkDuplicates: https://gatk.broadinstitute.org/hc/en-us/articles/360042477492-MarkDuplicates-Picard

### RNA-seq quality control

- RSeQC documentation: https://rseqc.sourceforge.net/
- STAR: https://github.com/alexdobin/STAR
- HISAT2: https://daehwankimlab.github.io/hisat2/

### Genome visualisation

- IGV: https://igv.org/

---

**End of Chapter 09**
