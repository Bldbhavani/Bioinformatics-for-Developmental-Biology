
# 08. Sequence Alignment Tools and Practical Read Alignment

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the purpose of sequence alignment in next-generation sequencing (NGS).
- Understand how sequencing reads are aligned against a reference genome.
- Explain why reference genome indexing is required.
- Distinguish between DNA-seq and RNA-seq alignment.
- Identify commonly used alignment tools, including BWA-MEM, Bowtie2, HISAT2 and STAR.
- Perform basic read alignment using command-line tools.
- Understand single-end and paired-end alignment.
- Convert SAM files into BAM files.
- Sort and index BAM files using SAMtools.
- Generate basic alignment statistics.
- Interpret mapping percentage and identify potential alignment problems.
- Organise alignment outputs for downstream analysis.

---

## 2. What is sequence alignment?

Sequence alignment is the process of identifying where sequencing reads originate within a reference DNA or RNA sequence.

During NGS, a sequencing instrument generates millions of short DNA sequences called **reads**.

These reads must be compared with a reference genome or transcriptome to determine their likely biological origin.

For example:

- A DNA-seq read may originate from chromosome 1.
- An RNA-seq read may originate from an exon of a gene.
- A read may overlap a genetic variant.
- An RNA-seq read may span an exon–exon junction.

The alignment software searches for regions in the reference sequence that resemble each sequencing read.

### 2.1 Why is alignment important?

Alignment provides information about where sequencing reads originate.

It is an important step in several bioinformatics workflows.

| Analysis | Purpose of alignment |
|---|---|
| Whole-genome sequencing (WGS) | Locate reads across the genome |
| Whole-exome sequencing (WES) | Align reads to genomic regions containing exons |
| Bulk RNA-seq | Map RNA-derived reads to a reference genome or transcriptome |
| ChIP-seq | Locate DNA fragments associated with protein-binding regions |
| ATAC-seq | Locate accessible chromatin fragments |
| Variant calling | Identify differences between reads and the reference genome |
| Gene fusion analysis | Identify reads supporting fusion events |

Alignment is not the final analysis. It produces mapped reads that can be used for downstream analysis.

---

## 3. How does read alignment work?

A simplified alignment workflow contains the following steps:

1. Obtain sequencing reads in FASTQ format.
2. Obtain the appropriate reference genome.
3. Prepare an index of the reference genome.
4. Select an alignment tool.
5. Align sequencing reads to the reference.
6. Generate an alignment file.
7. Convert the alignment file into BAM format when necessary.
8. Sort and index the BAM file.
9. Evaluate alignment statistics.

### 3.1 Understanding the basic concept

Imagine that the reference genome is a very large book.

The sequencing reads are small pieces of text taken from that book.

Alignment software attempts to identify where each piece belongs.

However, reads may contain:

- Sequencing errors.
- Missing or additional bases.
- Genuine biological differences.
- Repeated sequences.
- Sequences that occur in multiple genomic locations.

Therefore, alignment does not always require an exact match.

Most alignment tools allow a degree of mismatch and, depending on the algorithm, insertions or deletions.

### 3.2 Reference genome and sequencing reads

The alignment process requires two major inputs:

**Input 1: Reference genome**

Usually supplied as a FASTA file.

Example:

`reference_genome.fa`

**Input 2: Sequencing reads**

Usually supplied as FASTQ files.

For paired-end sequencing:

- `SampleA_R1.fastq.gz`
- `SampleA_R2.fastq.gz`

For single-end sequencing:

- `SampleA.fastq.gz`

The reference and sequencing data must be biologically compatible.

For example, human reads should normally be aligned against an appropriate human reference assembly.

---

## 4. Reference genome indexing

Before alignment, most short-read aligners require the reference genome to be indexed.

### 4.1 What is an index?

An index is a data structure created from a reference genome to make sequence searching faster.

Without an index, an alignment tool would need to search through the reference sequence much less efficiently.

An index helps the software locate possible matching regions without repeatedly examining the entire reference genome.

### 4.2 Why is indexing necessary?

A reference genome may contain billions of nucleotide bases.

Searching the complete sequence independently for every read would be computationally expensive.

Indexing improves the efficiency of read alignment.

### 4.3 Is indexing performed for every sample?

No.

The reference index can generally be reused for multiple samples as long as the following remain unchanged:

- Reference genome sequence.
- Index-building software and compatible version.
- Relevant index parameters.

You normally prepare the index once and reuse it for all samples aligned against that reference.

### 4.4 Different tools require different indexes

Each aligner has its own indexing procedure.

| Alignment tool | Indexing command |
|---|---|
| BWA-MEM | `bwa index` |
| Bowtie2 | `bowtie2-build` |
| HISAT2 | `hisat2-build` |
| STAR | `STAR --runMode genomeGenerate` |

An index created for one aligner cannot automatically be used by another aligner.

---

## 5. DNA-seq and RNA-seq alignment: an important difference

DNA-seq and RNA-seq reads are generated from different biological material.

This affects the alignment strategy.

### 5.1 DNA sequencing alignment

DNA sequencing reads originate from genomic DNA.

The DNA sequence generally represents continuous genomic regions.

For short-read DNA sequencing, commonly used aligners include:

- BWA-MEM.
- Bowtie2.

**Example applications:**

- Whole-genome sequencing.
- Whole-exome sequencing.
- Variant calling.
- ATAC-seq.
- ChIP-seq.

### 5.2 RNA sequencing alignment

RNA sequencing reads originate from RNA molecules, usually after RNA has been converted into complementary DNA (cDNA).

During RNA processing, introns are removed from mature messenger RNA.

Consequently, a read originating from mature RNA may span two exons that are separated by a large intronic region in the reference genome.

An ordinary genomic aligner may not correctly represent this relationship.

RNA-seq therefore commonly uses **splice-aware aligners**.

Examples:

- HISAT2.
- STAR.

These tools can identify alignments that span exon–exon junctions.

### 5.3 Comparison

| Feature | DNA-seq | RNA-seq |
|---|---|---|
| Starting material | Genomic DNA | RNA-derived cDNA |
| Introns | Present in genomic DNA | Usually removed from mature mRNA |
| Splice-aware alignment | Generally not required | Important for genome alignment |
| Common aligners | BWA-MEM, Bowtie2 | HISAT2, STAR |
| Common downstream analysis | Variant calling, peak analysis | Gene expression, splicing analysis |

**Important:** Do not select an aligner simply because it is widely used. Select it according to the sequencing experiment and downstream analysis.

---

## 6. Common sequence alignment tools

### 6.1 BWA-MEM

**BWA** stands for Burrows-Wheeler Aligner.

BWA-MEM is commonly used for aligning short-read DNA sequencing data against large reference genomes.

Typical applications:

- Whole-genome sequencing.
- Whole-exome sequencing.
- DNA variant analysis.

Important characteristics:

- Supports single-end and paired-end reads.
- Supports alignment of reads with mismatches and gaps.
- Can identify split alignments.
- Produces SAM output.

The commonly used command is:

`bwa mem`

### 6.2 Bowtie2

Bowtie2 is a short-read alignment tool designed for efficient alignment against relatively large reference sequences.

Typical applications:

- DNA-seq alignment.
- ChIP-seq.
- ATAC-seq.
- Other short-read mapping workflows.

Important characteristics:

- Supports single-end and paired-end reads.
- Supports local and end-to-end alignment modes.
- Uses a pre-built reference index.
- Produces SAM output.

Bowtie2 is not a splice-aware genomic RNA-seq aligner. It should not be substituted for STAR or HISAT2 when intron-spanning genomic alignment is required.

### 6.3 HISAT2

HISAT2 is a splice-aware alignment tool commonly used for RNA-seq.

Important characteristics:

- Supports spliced alignment.
- Supports paired-end and single-end reads.
- Uses an indexed reference genome.
- Can identify exon–exon junctions.
- Produces SAM output.

HISAT2 is often useful when a splice-aware workflow with relatively modest memory requirements is desired.

### 6.4 STAR

STAR stands for Spliced Transcripts Alignment to a Reference.

STAR is a splice-aware aligner widely used for RNA-seq analysis.

Important characteristics:

- Designed for RNA-seq read alignment.
- Detects exon–exon junctions.
- Supports paired-end and single-end reads.
- Can generate sorted BAM output directly.
- Can report information useful for downstream gene expression and fusion analysis.

STAR uses a genome index that can incorporate a gene annotation file during index generation.

### 6.5 Tool comparison

| Tool | Main application | Splice-aware | Typical output |
|---|---|---|---|
| BWA-MEM | DNA-seq | No | SAM |
| Bowtie2 | DNA-seq, ChIP-seq, ATAC-seq | No | SAM |
| HISAT2 | RNA-seq | Yes | SAM |
| STAR | RNA-seq | Yes | SAM or BAM |

The table describes typical applications, not every possible use of each program.

Other aligners, including minimap2, are important for long-read sequencing. The best tool depends on the read technology, reference and analysis objective.

---

## 7. Preparing the working directory

Before performing alignment, organise the project files.

Example directory structure:

```text
NGS_Project/
│
├── reference/
│   ├── reference.fa
│   ├── annotation.gtf
│   └── index/
│
├── raw_data/
│   ├── SampleA_R1.fastq.gz
│   └── SampleA_R2.fastq.gz
│
├── trimmed_data/
│   ├── SampleA_R1.trimmed.fastq.gz
│   └── SampleA_R2.trimmed.fastq.gz
│
├── alignment/
│   ├── SampleA.sam
│   ├── SampleA.bam
│   ├── SampleA.sorted.bam
│   └── SampleA.sorted.bam.bai
│
├── logs/
│
└── results/
```

The example uses one sample.

For multiple samples, maintain consistent sample names and separate output files.

### 7.1 Move into the project directory

```bash
cd ~/NGS_Project
```

### 7.2 Check the directory

```bash
pwd
ls -lh
```

### 7.3 Check the input files

```bash
ls -lh raw_data/
ls -lh reference/
```

Confirm that the expected FASTQ and reference files are present.

### 7.4 Check file formats

```bash
file reference/reference.fa
file raw_data/SampleA_R1.fastq.gz
```

A `.gz` extension indicates gzip compression, but the `file` command helps verify the actual file type.

---

## 8. Installing alignment tools

The following commands use Ubuntu's package manager.

Update the package list:

```bash
sudo apt update
```

Install BWA:

```bash
sudo apt install bwa
```

Install Bowtie2:

```bash
sudo apt install bowtie2
```

Install HISAT2:

```bash
sudo apt install hisat2
```

Install SAMtools:

```bash
sudo apt install samtools
```

STAR may be available through the Ubuntu package repositories:

```bash
sudo apt install rna-star
```

If the package is unavailable for your Ubuntu release, use the official STAR installation instructions.

### 8.1 Check installation

```bash
bwa
bowtie2 --version
hisat2 --version
samtools --version
STAR --version
```

Some programs display their help or usage information when run without the required arguments.

If a command is not found, check whether the program is installed and available in your PATH.

**Note:** Software versions and package names can vary across Ubuntu releases. Record the versions used in a real analysis.

---

## 9. Practical workflow 1: DNA-seq alignment using BWA-MEM

This example demonstrates paired-end DNA-seq alignment.

### 9.1 Required input files

- Reference genome: `reference.fa`
- Forward reads: `SampleA_R1.fastq.gz`
- Reverse reads: `SampleA_R2.fastq.gz`

The two FASTQ files must represent the matching read pairs from the same sequencing library.

### 9.2 Step 1: Create the reference index

Move to the reference directory:

```bash
cd ~/NGS_Project/reference
```

Run:

```bash
bwa index reference.fa
```

BWA generates several index files associated with the reference.

Check the directory:

```bash
ls -lh
```

These index files are required for subsequent BWA alignment.

Do not rebuild the index for every sample if the same reference and compatible settings are being used.

### 9.3 Step 2: Align paired-end reads

Move to the project directory:

```bash
cd ~/NGS_Project
```

Run:

```bash
bwa mem -t 8 \
-R '@RG\tID:SampleA\tSM:SampleA\tPL:ILLUMINA' \
reference/reference.fa \
trimmed_data/SampleA_R1.trimmed.fastq.gz \
trimmed_data/SampleA_R2.trimmed.fastq.gz \
> alignment/SampleA.sam \
2> logs/SampleA_bwa.log
```

Explanation:

| Parameter | Meaning |
|---|---|
| `bwa mem` | Runs the BWA-MEM alignment algorithm |
| `-t 8` | Uses 8 threads |
| `-R` | Adds read-group information |
| `ID` | Read-group identifier |
| `SM` | Sample identifier |
| `PL` | Sequencing platform |
| Reference FASTA | Genome used for alignment |
| R1 | Forward reads |
| R2 | Reverse reads |
| `>` | Writes SAM output to a file |
| `2>` | Writes error messages and diagnostic output to a log |

The number of threads should be adjusted according to available CPU resources.

**Read groups:** Read-group information is important in many downstream workflows, particularly variant analysis. Use appropriate identifiers for each sequencing library or read group. Do not copy the same read-group ID indiscriminately across unrelated libraries.

### 9.4 Step 3: Check generated files

```bash
ls -lh alignment/
ls -lh logs/
```

Expected outputs include:

```text
SampleA.sam
SampleA_bwa.log
```

The SAM file contains alignment records.

The log file contains diagnostic information from the alignment run.

---

## 10. Practical workflow 2: DNA-seq alignment using Bowtie2

Bowtie2 is another option for short-read DNA alignment.

### 10.1 Step 1: Build the reference index

Move to the reference directory:

```bash
cd ~/NGS_Project/reference
```

Run:

```bash
bowtie2-build reference.fa reference_index
```

The command creates index files using the prefix `reference_index`.

### 10.2 Step 2: Align paired-end reads

Move back to the project directory:

```bash
cd ~/NGS_Project
```

Run:

```bash
bowtie2 -p 8 \
-x reference/reference_index \
-1 trimmed_data/SampleA_R1.trimmed.fastq.gz \
-2 trimmed_data/SampleA_R2.trimmed.fastq.gz \
-S alignment/SampleA_bowtie2.sam \
2> logs/SampleA_bowtie2.log
```

Explanation:

| Parameter | Meaning |
|---|---|
| `-p 8` | Uses 8 threads |
| `-x` | Specifies the reference index prefix |
| `-1` | Forward reads |
| `-2` | Reverse reads |
| `-S` | Output SAM file |
| `2>` | Saves diagnostic output in a log |

### 10.3 Step 3: Check output

```bash
ls -lh alignment/
```

The alignment output is:

`SampleA_bowtie2.sam`

Bowtie2 also reports alignment summary information in its diagnostic output.

---

## 11. Practical workflow 3: RNA-seq alignment using HISAT2

HISAT2 is a splice-aware aligner suitable for RNA-seq genomic alignment.

### 11.1 Required input files

- Reference genome: `reference.fa`
- Forward reads: `SampleA_R1.trimmed.fastq.gz`
- Reverse reads: `SampleA_R2.trimmed.fastq.gz`

An annotation GTF file may also be used when building an index with known splice-site information.

### 11.2 Step 1: Build the HISAT2 index

Move to the reference directory:

```bash
cd ~/NGS_Project/reference
```

Run:

```bash
hisat2-build reference.fa genome_index
```

This generates the HISAT2 index files using the prefix `genome_index`.

### 11.3 Step 2: Align paired-end RNA-seq reads

```bash
cd ~/NGS_Project
```

Run:

```bash
hisat2 -p 8 \
-x reference/genome_index \
-1 trimmed_data/SampleA_R1.trimmed.fastq.gz \
-2 trimmed_data/SampleA_R2.trimmed.fastq.gz \
-S alignment/SampleA_hisat2.sam \
2> logs/SampleA_hisat2.log
```

Explanation:

| Parameter | Meaning |
|---|---|
| `hisat2` | Runs the HISAT2 aligner |
| `-p 8` | Uses 8 threads |
| `-x` | Specifies the genome index |
| `-1` | Forward reads |
| `-2` | Reverse reads |
| `-S` | Writes SAM output |
| `2>` | Saves alignment summary and diagnostic output |

### 11.4 Optional: Use known splice sites

HISAT2 can incorporate known splice sites and exons from a compatible annotation.

For example, a splice-site file can be extracted from a GTF:

```bash
hisat2_extract_splice_sites.py annotation.gtf > splice_sites.txt
```

An exon file can also be extracted:

```bash
hisat2_extract_exons.py annotation.gtf > exons.txt
```

These files can be used when building the index:

```bash
hisat2-build \
--ss splice_sites.txt \
--exon exons.txt \
reference.fa \
genome_index_annotated
```

The annotation must correspond to the same reference genome assembly and chromosome naming convention.

Known splice sites can improve alignment of reads spanning annotated exon junctions. HISAT2 can also identify novel splice junctions.

---

## 12. Practical workflow 4: RNA-seq alignment using STAR

STAR is another widely used splice-aware RNA-seq aligner.

Unlike the previous examples, STAR can generate coordinate-sorted BAM output directly.

### 12.1 Required input files

- Reference genome FASTA.
- Annotation GTF, when using annotated splice junctions.
- Forward FASTQ file.
- Reverse FASTQ file.

The annotation is optional for STAR genome indexing, but using a compatible annotation can improve alignment around known splice junctions.

### 12.2 Step 1: Create a directory for the STAR index

```bash
cd ~/NGS_Project/reference
mkdir -p STAR_index
```

### 12.3 Step 2: Generate the STAR genome index

```bash
STAR \
--runThreadN 8 \
--runMode genomeGenerate \
--genomeDir STAR_index \
--genomeFastaFiles reference.fa \
--sjdbGTFfile annotation.gtf \
--sjdbOverhang 99
```

Explanation:

| Parameter | Meaning |
|---|---|
| `--runThreadN 8` | Uses 8 threads |
| `--runMode genomeGenerate` | Creates a genome index |
| `--genomeDir` | Directory where the index is stored |
| `--genomeFastaFiles` | Reference genome FASTA |
| `--sjdbGTFfile` | Gene annotation GTF |
| `--sjdbOverhang` | Read-length-related parameter used for splice-junction database generation |

The example uses `99` for reads that are 100 bases long.

A common starting point is read length minus one. Adjust this parameter to match the actual sequencing data and STAR recommendations.

The FASTA and GTF must refer to the same reference assembly.

### 12.4 Step 3: Align paired-end RNA-seq reads

Move to the project directory:

```bash
cd ~/NGS_Project
```

Run:

```bash
STAR \
--runThreadN 8 \
--genomeDir reference/STAR_index \
--readFilesIn \
trimmed_data/SampleA_R1.trimmed.fastq.gz \
trimmed_data/SampleA_R2.trimmed.fastq.gz \
--readFilesCommand zcat \
--outFileNamePrefix alignment/SampleA_STAR_ \
--outSAMtype BAM SortedByCoordinate
```

Explanation:

| Parameter | Meaning |
|---|---|
| `--runThreadN` | Number of threads |
| `--genomeDir` | STAR genome index directory |
| `--readFilesIn` | Input FASTQ files |
| `--readFilesCommand zcat` | Decompresses gzipped FASTQ files while reading |
| `--outFileNamePrefix` | Prefix for generated output files |
| `--outSAMtype BAM SortedByCoordinate` | Generates coordinate-sorted BAM output |

Because the input files are compressed FASTQ files, `--readFilesCommand zcat` is required in this example.

If the input FASTQ files are not compressed, this option should be omitted.

### 12.5 Step 4: Check STAR output

```bash
ls -lh alignment/
```

Important outputs include:

- `SampleA_STAR_Aligned.sortedByCoord.out.bam`
- `SampleA_STAR_Log.final.out`
- `SampleA_STAR_Log.out`
- `SampleA_STAR_Log.progress.out`
- `SampleA_STAR_SJ.out.tab`

The final log contains useful alignment statistics.

STAR has already produced a coordinate-sorted BAM file in this workflow. You do not need to repeat SAM-to-BAM conversion or sorting.

You will still need to index the BAM file for many downstream applications.

---

## 13. Understanding SAM and BAM files

Alignment software commonly generates SAM or BAM files.

### 13.1 SAM format

SAM stands for **Sequence Alignment/Map**.

It is a text-based format that stores information about sequencing reads and their alignments.

A SAM file contains:

- Read identifiers.
- Alignment flags.
- Reference sequence names.
- Alignment positions.
- Mapping quality.
- CIGAR strings.
- Read sequences.
- Base quality scores.
- Optional alignment tags.

SAM files can be large because they are stored as readable text.

### 13.2 BAM format

BAM is the binary version of SAM.

It stores the same general alignment information in a compressed binary representation.

Advantages:

- More storage-efficient than SAM.
- Suitable for large sequencing datasets.
- Supported by many bioinformatics tools.
- Can be sorted and indexed efficiently.

### 13.3 SAM versus BAM

| Feature | SAM | BAM |
|---|---|---|
| Format | Text | Binary |
| Human-readable | Yes | No |
| Storage | Usually larger | Usually smaller |
| Sorting | Supported through tools | Supported through tools |
| Indexing | Not normally indexed for routine genomic access | Commonly indexed |
| Common use | Inspection and intermediate output | Downstream analysis |

---

## 14. Converting SAM to BAM using SAMtools

SAMtools is a collection of tools for working with SAM, BAM and CRAM alignment files.

It is commonly used after read alignment.

### 14.1 Convert SAM to BAM

For the BWA example:

```bash
samtools view -b \
alignment/SampleA.sam \
-o alignment/SampleA.bam
```

Explanation:

- `samtools view` reads and converts alignment files.
- `-b` requests BAM output.
- `-o` specifies the output filename.

### 14.2 Sort the BAM file

```bash
samtools sort \
alignment/SampleA.bam \
-o alignment/SampleA.sorted.bam
```

Sorting arranges alignment records by genomic coordinates.

Coordinate sorting is required for many downstream tasks, including routine BAM indexing and genome-browser visualisation.

### 14.3 Index the sorted BAM file

```bash
samtools index alignment/SampleA.sorted.bam
```

This generates an index file, commonly:

`SampleA.sorted.bam.bai`

The BAM index allows tools to retrieve alignments from specific genomic regions without reading the entire BAM file.

### 14.4 Check the generated files

```bash
ls -lh alignment/
```

Expected files include:

```text
SampleA.sam
SampleA.bam
SampleA.sorted.bam
SampleA.sorted.bam.bai
```

You can remove intermediate SAM or unsorted BAM files only after confirming that the sorted BAM is complete and that you no longer need those intermediates.

Keep the original FASTQ files and the final alignment outputs in your project storage according to your data-retention plan.

---

## 15. Processing BAM files efficiently

For larger datasets, it is often more efficient to stream alignment output directly into SAMtools instead of saving an intermediate SAM file.

### 15.1 BWA-MEM to sorted BAM

```bash
bwa mem -t 8 \
-R '@RG\tID:SampleA\tSM:SampleA\tPL:ILLUMINA' \
reference/reference.fa \
trimmed_data/SampleA_R1.trimmed.fastq.gz \
trimmed_data/SampleA_R2.trimmed.fastq.gz \
2> logs/SampleA_bwa.log \
| samtools sort -@ 4 \
-o alignment/SampleA.sorted.bam
```

This workflow:

1. Aligns the reads using BWA-MEM.
2. Sends SAM output through a pipe.
3. Passes the alignment records to SAMtools.
4. Produces a coordinate-sorted BAM file.

The `-@ 4` option specifies additional threads for SAMtools sorting.

### 15.2 Index the BAM file

```bash
samtools index alignment/SampleA.sorted.bam
```

### 15.3 Why use a pipe?

A pipe (`|`) sends the output of one command directly to another command.

This can reduce the need to store large intermediate files.

**Important:** If a command in a pipeline fails, the final output may be incomplete. For robust Bash workflows, consider enabling pipeline error handling with:

```bash
set -o pipefail
```

Check the exit status and output files before using the results.

---

## 16. Understanding BAM sorting and indexing

Sorting and indexing are different operations.

### 16.1 Sorting

Sorting arranges reads according to their genomic coordinates.

For example:

```bash
samtools sort input.bam -o sorted.bam
```

A coordinate-sorted BAM file makes it easier to retrieve reads from a particular genomic region.

### 16.2 Indexing

Indexing creates an additional file that allows fast access to specific genomic positions.

```bash
samtools index sorted.bam
```

The resulting index is commonly a `.bai` file.

### 16.3 Why are both required?

| Operation | Main purpose |
|---|---|
| Sorting | Organises alignment records by genomic coordinates |
| Indexing | Allows rapid access to genomic regions |

A BAM file should normally be coordinate-sorted before standard indexing.

---

## 17. Alignment quality control

After alignment, it is important to assess how well the sequencing reads mapped to the reference.

A successful software run does not automatically mean that the alignment is biologically reliable.

Alignment quality control helps identify:

- Poor-quality sequencing libraries.
- Incorrect reference genome selection.
- Contamination.
- Sample mix-ups.
- Unexpected sequencing errors.
- Problems with library preparation.
- Incorrect pairing of FASTQ files.

### 17.1 Generate alignment statistics using SAMtools

Run:

```bash
samtools flagstat alignment/SampleA.sorted.bam
```

This command reports several alignment statistics.

Examples include:

- Total alignment records.
- Number of mapped records.
- Percentage mapped.
- Number of paired reads.
- Properly paired records.
- Singleton records.
- Records with mates mapped to different reference sequences.

Save the statistics:

```bash
samtools flagstat \
alignment/SampleA.sorted.bam \
> results/SampleA_flagstat.txt
```

### 17.2 Check BAM file integrity

Run:

```bash
samtools quickcheck -v alignment/SampleA.sorted.bam
```

This performs a quick check for common file-format and truncation problems.

If the command produces no output, it has not detected the problems checked by this command.

However, this is not a complete validation of alignment correctness.

### 17.3 Generate reference sequence statistics

Run:

```bash
samtools idxstats alignment/SampleA.sorted.bam
```

This reports information for each reference sequence, including:

- Reference sequence name.
- Reference sequence length.
- Number of mapped reads.
- Number of unmapped reads.

The BAM should be indexed for efficient use of this command.

### 17.4 Generate more detailed statistics

```bash
samtools stats alignment/SampleA.sorted.bam \
> results/SampleA_stats.txt
```

SAMtools `stats` reports additional information about alignment characteristics.

---

## 18. Interpreting alignment statistics

### 18.1 Mapping percentage

Mapping percentage indicates the proportion of sequencing reads or alignment records that have been mapped to the reference, according to the reported statistic.

A high mapping percentage may indicate that:

- The reference genome is appropriate.
- The sequencing library has good quality.
- The reads originate from the expected organism or sample.

However, a high mapping percentage does not guarantee that the alignment is biologically correct.

### 18.2 Low mapping percentage

A low mapping percentage may indicate:

- Poor sequencing quality.
- Contamination.
- Incorrect reference genome.
- Inappropriate reference assembly.
- Incorrect read preprocessing.
- Adapter contamination.
- Poor library preparation.
- Differences between the sample and reference sequence.

### 18.3 Properly paired reads

For paired-end sequencing, both reads from a pair are expected to align in a way that is consistent with the library preparation and alignment settings.

The percentage of properly paired reads can provide useful information about the sequencing library and alignment.

A lower-than-expected value may indicate:

- Incorrect read pairing.
- Abnormal insert-size distribution.
- Structural variation.
- Contamination.
- Poor-quality reads.
- Unexpected genomic structure.

### 18.4 Is there a universal mapping percentage threshold?

No.

The expected mapping percentage depends on:

- Organism.
- Sequencing platform.
- Sample type.
- Library preparation.
- Reference genome quality.
- Sequencing depth.
- Alignment software.
- Biological characteristics of the sample.

For example, mapping expectations for a human RNA-seq library may differ from those for a microbial genome or a highly degraded sample.

Always interpret alignment statistics in the context of the experiment.

---

## 19. Understanding important alignment concepts

### 19.1 Mapping quality (MAPQ)

Mapping quality describes the confidence assigned by an aligner to the placement of a read.

A higher MAPQ generally indicates greater confidence that the read has been placed at the correct genomic location.

However:

- MAPQ is not a sequencing base-quality score.
- Different aligners may calculate MAPQ differently.
- MAPQ values should not be assumed to be directly comparable across tools.

### 19.2 Mapped and unmapped reads

A mapped read has been assigned an alignment to a reference sequence.

An unmapped read has not been assigned a usable alignment.

Unmapped reads may result from:

- Low-quality sequencing.
- Contamination.
- Missing reference sequence.
- Highly divergent sequences.
- Adapter contamination.
- Other technical or biological factors.

Unmapped reads should not automatically be discarded without considering the experiment.

### 19.3 Multi-mapping reads

Some reads can align to more than one genomic location.

This commonly occurs in:

- Repetitive genomic regions.
- Gene families with similar sequences.
- Duplicated regions.
- Repetitive elements.

Different aligners handle multiple possible alignments differently.

Multi-mapping can affect gene expression estimates and other downstream analyses.

### 19.4 CIGAR strings

CIGAR describes how a read aligns to the reference.

Common CIGAR operations include:

| Symbol | Meaning |
|---|---|
| M | Alignment match or mismatch |
| I | Insertion relative to reference |
| D | Deletion relative to reference |
| N | Skipped region from the reference, commonly an intron in RNA-seq |
| S | Soft clipping |
| H | Hard clipping |
| = | Sequence match |
| X | Sequence mismatch |

For example:

`50M`

This indicates 50 bases aligned using the `M` operation.

An RNA-seq alignment may contain:

`50M1000N50M`

This represents two aligned blocks separated by a 1,000-base skipped region in the reference, consistent with an intron-spanning alignment.

---

## 20. Read groups and sample identification

Read groups describe the sequencing data associated with an alignment.

They are particularly important when multiple sequencing libraries, sequencing runs or samples are processed together.

A SAM/BAM header may contain a read-group line similar to:

```text
@RG ID:SampleA SM:SampleA PL:ILLUMINA
```

Important fields include:

| Field | Meaning |
|---|---|
| ID | Read-group identifier |
| SM | Sample identifier |
| PL | Sequencing platform |
| LB | Library identifier |
| PU | Platform unit |

For example, two libraries from the same biological sample may have different read-group IDs but share the same sample identifier.

Correct read-group information helps downstream software distinguish sequencing libraries and samples.

---

## 21. Common alignment errors and troubleshooting

### Error 1: Reference index not found

Possible cause:

- Index was not generated.
- Incorrect index prefix.
- Wrong reference directory.

Solution:

Check the index files and the path supplied to the aligner.

### Error 2: FASTQ file not found

Possible cause:

- Incorrect file path.
- Incorrect filename.
- File stored in another directory.

Solution:

```bash
ls -lh trimmed_data/
```

Confirm the exact filenames before running alignment.

### Error 3: Paired-end files contain different numbers of reads

Possible cause:

- One FASTQ file was processed incorrectly.
- Reads were removed independently rather than in a paired-end-aware manner.
- Input files do not belong to the same sample.

Solution:

Check the preprocessing workflow and confirm that read pairs were maintained correctly.

### Error 4: Low mapping percentage

Possible causes:

- Wrong reference genome.
- Contamination.
- Poor sequencing quality.
- Incorrect trimming.
- Inappropriate aligner.
- Incorrect sample data.

Solution:

1. Recheck the reference genome.
2. Examine FastQC reports.
3. Review trimming reports.
4. Confirm the sample identity.
5. Review alignment logs.
6. Compare mapping statistics across samples.

### Error 5: STAR cannot load the genome index

Possible causes:

- Incorrect genome directory.
- Incomplete index generation.
- Index created with incompatible settings.
- Insufficient memory.

Solution:

Check the STAR index directory and the index-generation log.

### Error 6: BAM indexing fails

Possible causes:

- BAM file is not coordinate-sorted.
- BAM file is incomplete or corrupted.
- Incorrect file path.

Solution:

```bash
samtools sort input.bam -o input.sorted.bam
samtools index input.sorted.bam
```

### Error 7: Not enough memory

Possible causes:

- Reference genome is large.
- STAR index requires more memory than available.
- Too many processes are running simultaneously.

Solution:

- Check available system memory.
- Reduce the number of concurrent jobs.
- Use appropriate computing resources.
- Consider an aligner with lower memory requirements when scientifically suitable.

### Error 8: Annotation and reference genome do not match

Possible causes:

- FASTA and GTF come from different genome assemblies.
- Chromosome naming conventions differ.
- Annotation version is incompatible.

Solution:

Confirm the reference assembly and annotation source before building the index.

---

## 22. Important best practices

1. Select an aligner appropriate for the sequencing experiment.
2. Use the correct reference genome assembly.
3. Confirm FASTA and GTF compatibility.
4. Build the reference index before alignment.
5. Use paired-end files from the same sequencing library.
6. Maintain consistent sample names.
7. Include appropriate read-group information where required.
8. Save alignment logs.
9. Convert SAM to BAM when needed.
10. Coordinate-sort BAM files.
11. Index sorted BAM files.
12. Run alignment quality control.
13. Record software versions and important parameters.
14. Do not assume a high mapping percentage guarantees correct alignment.
15. Do not remove unmapped or multi-mapping reads without considering the downstream analysis.

---

## 23. Complete workflow summary

### DNA-seq alignment

```text
Raw FASTQ files
       |
       v
Read quality control
       |
       v
Read trimming and filtering
       |
       v
Reference genome FASTA
       |
       v
Reference indexing
       |
       v
BWA-MEM or Bowtie2
       |
       v
SAM alignment file
       |
       v
SAM to BAM conversion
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
Downstream analysis
(Variant calling, etc.)
```

### RNA-seq alignment

```text
Raw FASTQ files
       |
       v
Read quality control
       |
       v
Read trimming and filtering
       |
       v
Reference genome FASTA
       |
       v
Optional compatible GTF annotation
       |
       v
Genome indexing
       |
       v
HISAT2 or STAR
       |
       v
SAM or BAM alignment file
       |
       v
BAM sorting (if required)
       |
       v
BAM indexing
       |
       v
Alignment quality control
       |
       v
Downstream analysis
(Gene expression, splicing, etc.)
```

---

## 24. Key takeaways

- Sequence alignment identifies the likely genomic or transcriptomic origin of sequencing reads.
- Alignment requires sequencing reads and an appropriate reference.
- Reference indexing improves alignment efficiency.
- BWA-MEM is commonly used for DNA-seq alignment.
- Bowtie2 is commonly used for short-read DNA alignment and applications such as ChIP-seq and ATAC-seq.
- HISAT2 and STAR are splice-aware aligners commonly used for RNA-seq.
- RNA-seq reads can span exon–exon junctions, which is why splice-aware alignment is important for genomic RNA-seq alignment.
- SAM is a text-based alignment format.
- BAM is its compressed binary equivalent.
- Coordinate sorting organises alignment records.
- BAM indexing enables rapid access to genomic regions.
- SAMtools provides important alignment-processing and quality-control functions.
- Mapping percentage, MAPQ and proper pairing are useful metrics, but must be interpreted in the context of the experiment.

---

## 25. Useful documentation and resources

### Alignment tools

- BWA: https://github.com/lh3/bwa
- Bowtie2 manual: https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml
- HISAT2 manual: https://daehwankimlab.github.io/hisat2/manual/
- STAR: https://github.com/alexdobin/STAR

### SAM/BAM processing

- SAMtools documentation: https://www.htslib.org/doc/samtools.html
- SAM/BAM format specifications: https://samtools.github.io/hts-specs/

### General NGS resources

- GATK documentation: https://gatk.broadinstitute.org/
- ENA: https://www.ebi.ac.uk/ena/browser/home
- NCBI SRA: https://www.ncbi.nlm.nih.gov/sra

---

**End of Chapter 08**
