
# 05. RNA-seq Read Alignment to a Reference Genome Using STAR

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why RNA-seq reads are aligned to a reference genome.
- Understand why RNA-seq requires a splice-aware aligner.
- Distinguish a reference genome FASTA file from a gene annotation GTF file.
- Understand the purpose of a STAR genome index.
- Install and check STAR and SAMtools.
- Generate a STAR genome index.
- Align single-end and paired-end RNA-seq reads.
- Understand STAR alignment parameters.
- Generate coordinate-sorted BAM files.
- Interpret STAR alignment summary statistics.
- Understand STAR output files.
- Use SAMtools to inspect and index BAM files.
- Evaluate alignment quality before gene-level quantification.

---

## 2. Introduction to RNA-seq read alignment

After sequencing and quality control, RNA-seq reads must be assigned to their corresponding locations in a reference genome or transcriptome.

This process is called **read alignment** or **read mapping**.

During alignment, a computational tool compares each sequencing read with a reference sequence and identifies the most likely genomic location from which that read originated.

For example:

```text
RNA-seq read:
ATGCGTACGATCGTAGCTAG

Reference genome:
...ATGCGTACGATCGTAGCTAG...

Alignment:
        ATGCGTACGATCGTAGCTAG
        ||||||||||||||||||||
        ATGCGTACGATCGTAGCTAG
```

The aligned reads can subsequently be used to:

- Identify expressed genes.
- Quantify gene expression.
- Identify alternative splicing.
- Detect exon usage.
- Study transcript expression.
- Investigate RNA processing.
- Identify certain types of gene fusions.

### Where does alignment fit into the RNA-seq workflow?

```text
RNA extraction
      |
      v
Library preparation
      |
      v
Sequencing
      |
      v
Raw FASTQ files
      |
      v
Raw read quality control
      |
      v
FastQC and MultiQC
      |
      v
Adapter trimming and filtering
      |
      v
Trimmed FASTQ files
      |
      v
Reference genome alignment
      |
      v
SAM/BAM files
      |
      v
Alignment quality control
      |
      v
Gene-level quantification
      |
      v
Count matrix
      |
      v
Differential gene expression analysis
```

**Important:** Alignment and gene expression quantification are separate analytical steps.

Alignment identifies where reads originate. Quantification determines how many reads are assigned to genes or other features.

---

## 3. Why is RNA-seq alignment different from ordinary DNA alignment?

RNA-seq reads are generated from RNA molecules, which are usually processed into mature transcripts before sequencing.

During RNA processing, introns are removed and exons are joined together through splicing.

Therefore, a mature RNA transcript may contain sequences from two exons that are separated by a large intronic region in the reference genome.

### 3.1 Understanding exons and introns

Consider a simplified gene:

```text
Reference genome:

--- Exon 1 --- Intron --- Exon 2 --- Intron --- Exon 3 ---
```

After RNA splicing:

```text
Mature RNA:

--- Exon 1 --- Exon 2 --- Exon 3 ---
```

The introns have been removed.

An RNA-seq read generated from the mature transcript may contain sequence from two different exons.

Example:

```text
Reference genome:

Exon 1: ATGCGTAC
Intron: GGTTAACCGGTT
Exon 2: CAGTACGA

RNA-seq read:

ATGCGTACCAGTACGA
```

The read contains:

- The end of Exon 1.
- The beginning of Exon 2.

These sequences are not adjacent in the reference genome because an intron lies between them.

A conventional aligner that does not account for splice junctions may fail to align this read correctly.

### 3.2 What is splice-aware alignment?

A splice-aware aligner can recognise that a sequencing read may span an exon-exon junction.

Instead of requiring the entire read to align continuously to one genomic region, it can align different sections of the read to separate exons.

This is essential for accurate RNA-seq alignment.

### 3.3 Common RNA-seq alignment tools

| Tool | Main use |
|---|---|
| STAR | Fast, splice-aware RNA-seq alignment |
| HISAT2 | Splice-aware RNA-seq alignment |
| TopHat2 | Older splice-aware aligner; largely superseded |
| Bowtie2 | General-purpose short-read alignment, not a splice-aware RNA-seq aligner by itself |

In this chapter, we focus on STAR.

---

## 4. Introduction to STAR

STAR stands for **Spliced Transcripts Alignment to a Reference**.

It is a splice-aware aligner designed for RNA-seq data.

STAR uses a sequential maximum mappable seed search strategy to identify where sequencing reads align within a reference genome.

It can identify:

- Reads aligning continuously within an exon.
- Reads spanning exon-exon junctions.
- Reads mapping to multiple genomic locations.
- Reads that do not align to the reference.

### 4.1 Why use STAR?

STAR is widely used for bulk RNA-seq analysis because it:

1. Supports splice-aware alignment.
2. Handles single-end and paired-end reads.
3. Supports compressed FASTQ input.
4. Produces SAM or BAM alignment files.
5. Can generate coordinate-sorted BAM files.
6. Can report splice junction information.
7. Can optionally generate gene-level count summaries.

### 4.2 STAR alignment workflow

STAR involves two major stages:

**Stage 1: Genome index generation**

The reference genome and optional gene annotation are processed to create an index.

**Stage 2: Read alignment**

Trimmed RNA-seq reads are aligned against the generated genome index.

```text
Reference genome FASTA
          |
          |
Gene annotation GTF
          |
          v
STAR genomeGenerate
          |
          v
STAR genome index
          |
          |
Trimmed FASTQ files
          |
          v
STAR alignReads
          |
          v
Aligned SAM/BAM files
          |
          v
Alignment statistics
```

The genome index can be reused for multiple samples as long as the reference genome, annotation and relevant indexing settings are compatible.

---

## 5. Understanding the reference files

Before generating the STAR index, obtain the correct reference genome and gene annotation.

Two important file types are required.

### 5.1 Reference genome FASTA

The reference genome contains nucleotide sequences for chromosomes or other reference sequences.

Common file extensions include:

```text
.fa
.fasta
.fa.gz
.fasta.gz
```

Example:

```text
reference_genome.fa
```

A simplified FASTA file looks like:

```text
>chr1
ATGCGTACGTAGCTAGCTAGCTAG
GCTAGCTAGCTAGCTAGCTAGCTA

>chr2
GCTAGCTAGCTAGCTAGCTAGCTA
ATCGATCGATCGATCGATCGATCG
```

Each sequence begins with a header line starting with `>`.

The remaining lines contain nucleotide sequences.

### 5.2 Gene annotation GTF

A GTF file contains information about genomic features, including:

- Genes.
- Transcripts.
- Exons.
- Gene identifiers.
- Transcript identifiers.
- Genomic coordinates.
- Strand information.

Common file extensions include:

```text
.gtf
.gtf.gz
```

Example:

```text
genes.gtf
```

A simplified GTF record looks like:

```text
chr1  HAVANA  exon  1000  1200  .  +  .  gene_id "GENE001"; transcript_id "TRANSCRIPT001";
chr1  HAVANA  exon  1500  1700  .  +  .  gene_id "GENE001"; transcript_id "TRANSCRIPT001";
```

The GTF describes where genes and their features are located in the reference genome.

### 5.3 Difference between FASTA and GTF

| Feature | FASTA | GTF |
|---|---|---|
| Contains | Nucleotide sequences | Gene and transcript annotations |
| Main purpose | Reference sequence | Biological feature coordinates |
| Typical extension | `.fa`, `.fasta` | `.gtf` |
| Used by STAR | Yes | Optional during index generation, but strongly useful for RNA-seq |

### 5.4 Why must the reference genome and annotation match?

The FASTA and GTF should correspond to the same genome assembly.

For example:

```text
Reference genome: GRCh38
Gene annotation: GRCh38
```

Avoid combining:

```text
Reference genome: GRCh38
Gene annotation: GRCh37
```

Inconsistent genome assemblies can cause incorrect genomic coordinates and annotation problems.

Also check chromosome naming conventions.

For example:

```text
FASTA:
chr1
chr2
chr3
```

```text
GTF:
1
2
3
```

These naming conventions may not match directly.

Use compatible reference files or resolve naming differences carefully.

### 5.5 Common reference genome sources

Reference genome and annotation files can be obtained from:

1. Ensembl: https://www.ensembl.org/
2. GENCODE: https://www.gencodegenes.org/
3. NCBI Genome: https://www.ncbi.nlm.nih.gov/datasets/genome/

Select the appropriate organism and genome assembly.

For human RNA-seq, common assemblies include:

- GRCh37 / hg19.
- GRCh38 / hg38.

For mouse RNA-seq, common assemblies include:

- GRCm38 / mm10.
- GRCm39 / mm39.

**Important:** Do not select an assembly simply because it is commonly used. Check the assembly used by the study or analysis pipeline.

---

## 6. Understanding STAR genome indexing

### 6.1 What is a genome index?

A genome index is a collection of data structures that allow an aligner to search a reference genome efficiently.

Instead of repeatedly scanning the complete reference genome for every sequencing read, STAR uses its precomputed index to accelerate alignment.

The STAR index is generated once for a particular reference genome and annotation combination.

It can then be reused across samples.

### 6.2 Why include gene annotation during indexing?

RNA-seq reads frequently span exon-exon junctions.

Including the GTF annotation allows STAR to incorporate known splice junctions into the genome index.

This helps STAR align reads that span known exon boundaries.

### 6.3 What is `sjdbOverhang`?

`sjdbOverhang` specifies the length of the genomic sequence overhang used when incorporating annotated splice junctions.

A commonly used value is:

```text
Read length - 1
```

For example:

| Read length | Example `sjdbOverhang` |
|---|---|
| 50 bp | 49 |
| 75 bp | 74 |
| 100 bp | 99 |
| 150 bp | 149 |

For paired-end data, use the relevant read length.

If read lengths vary, select a value appropriate for the maximum read length.

The value is a parameter for index generation; it is not a command to trim reads.

---

## 7. Installing STAR

STAR can be installed using Conda.

### 7.1 Create a Conda environment

If Conda is installed:

```bash
conda create -n rnaseq star samtools fastqc multiqc -c conda-forge -c bioconda
```

Activate the environment:

```bash
conda activate rnaseq
```

This environment contains:

- STAR.
- SAMtools.
- FastQC.
- MultiQC.

### 7.2 Check the STAR installation

```bash
STAR --version
```

Check SAMtools:

```bash
samtools --version
```

Check FastQC:

```bash
fastqc --version
```

Check MultiQC:

```bash
multiqc --version
```

### 7.3 Check available CPU resources

STAR can use multiple CPU threads.

Check the available processors:

```bash
nproc
```

For more detailed information:

```bash
lscpu
```

**Note:** More threads do not always make the analysis faster. The available RAM and disk speed also affect performance.

### 7.4 Memory requirements

STAR can require substantial memory, particularly when indexing and aligning large mammalian genomes.

A human or mouse genome index can require tens of gigabytes of RAM, depending on the STAR version, genome and settings.

Check available memory:

```bash
free -h
```

If your computer does not have sufficient memory, consider:

- Using a suitable high-memory workstation or server.
- Using a university or institutional HPC system.
- Using an appropriate prebuilt STAR index.
- Using an alternative aligner with lower memory requirements, if suitable.

Do not assume that a standard desktop or WSL installation can build a full mammalian STAR index.

---

## 8. Organising the working directory

For this chapter, extend the existing project structure.

```text
04_Bulk_RNA_Sequencing/
|
|-- data/
|   |-- raw/
|   |
|   |-- trimmed/
|   |
|   |-- reference/
|       |-- genome.fa
|       |-- genes.gtf
|
|-- results/
|   |-- fastqc_raw/
|   |
|   |-- fastqc_trimmed/
|   |
|   |-- multiqc_raw/
|   |
|   |-- multiqc_trimmed/
|   |
|   |-- alignment/
|       |-- STAR_index/
|       |-- Sample1/
|       |-- Sample2/
|
|-- logs/
|
|-- 05_RNA_Seq_Read_Alignment_Using_STAR.md
```

Create the directories:

```bash
cd ~/Embryo_RNAseq/04_Bulk_RNA_Sequencing
```

```bash
mkdir -p data/reference

mkdir -p results/alignment/STAR_index
mkdir -p results/alignment/Sample1
mkdir -p results/alignment/Sample2

mkdir -p logs
```

Check the directory structure:

```bash
tree -L 4
```

---

## 9. Downloading reference genome and annotation files

Download the appropriate reference genome FASTA and GTF annotation from the same source and assembly.

For example, Ensembl provides reference genome and annotation downloads:

https://www.ensembl.org/info/data/ftp/index.html

GENCODE also provides genome and annotation downloads:

https://www.gencodegenes.org/

Place the downloaded files in:

```text
data/reference/
```

For example:

```text
data/reference/genome.fa
data/reference/genes.gtf
```

The filenames above are illustrative. Use the actual filenames from the downloaded files.

### Check the downloaded files

```bash
ls -lh data/reference/
```

Check file types:

```bash
file data/reference/*
```

If the genome is compressed:

```text
genome.fa.gz
```

STAR can read compressed FASTA input in supported configurations, but for a straightforward indexing workflow you can decompress it:

```bash
gunzip -k data/reference/genome.fa.gz
```

The `-k` option keeps the original compressed file.

If the GTF is compressed:

```bash
gunzip -k data/reference/genes.gtf.gz
```

### Check FASTA headers

```bash
grep "^>" data/reference/genome.fa | head
```

### Check the GTF content

```bash
head data/reference/genes.gtf
```

Check the number of GTF records:

```bash
wc -l data/reference/genes.gtf
```

**Important:** Confirm that the chromosome names in the FASTA and GTF are compatible before generating the index.

---

## 10. Generating the STAR genome index

This is the first major STAR operation.

The command uses:

- Reference genome FASTA.
- Gene annotation GTF.
- STAR index output directory.
- Number of CPU threads.
- Splice-junction overhang.

### 10.1 Basic command structure

```bash
STAR \
--runMode genomeGenerate \
--runThreadN 8 \
--genomeDir STAR_index \
--genomeFastaFiles genome.fa \
--sjdbGTFfile genes.gtf \
--sjdbOverhang 99
```

### 10.2 Understand the parameters

| Parameter | Meaning |
|---|---|
| `--runMode genomeGenerate` | Generates the genome index |
| `--runThreadN 8` | Uses eight CPU threads |
| `--genomeDir` | Directory where the STAR index is stored |
| `--genomeFastaFiles` | Reference genome FASTA file |
| `--sjdbGTFfile` | Gene annotation GTF file |
| `--sjdbOverhang 99` | Splice-junction overhang parameter |

### 10.3 Practical genome indexing command

Move to the project directory:

```bash
cd ~/Embryo_RNAseq/04_Bulk_RNA_Sequencing
```

Define the paths:

```bash
REFERENCE_DIR="data/reference"
INDEX_DIR="results/alignment/STAR_index"
LOG_DIR="logs"
```

Run STAR:

```bash
STAR \
--runMode genomeGenerate \
--runThreadN 8 \
--genomeDir "$INDEX_DIR" \
--genomeFastaFiles "$REFERENCE_DIR/genome.fa" \
--sjdbGTFfile "$REFERENCE_DIR/genes.gtf" \
--sjdbOverhang 99 \
> "$LOG_DIR/STAR_index.log" 2>&1
```

The `99` value is an example for reads of approximately 100 bases.

Adjust it to the read length and indexing strategy.

### 10.4 Check the index directory

```bash
ls -lh "$INDEX_DIR"
```

A STAR genome index normally contains files such as:

```text
Genome
SA
SAindex
chrLength.txt
chrName.txt
chrStart.txt
genomeParameters.txt
sjdbInfo.txt
sjdbList.fromGTF.out.tab
sjdbList.out.tab
```

The exact contents depend on the STAR version and index-generation settings.

### 10.5 Inspect the index-generation log

```bash
less logs/STAR_index.log
```

Check whether genome generation completed successfully.

**Important:** The STAR index is not a BAM file. It is a set of reference data structures used during alignment.

You normally generate the index once and reuse it for samples that use the same compatible reference and annotation.

---

## 11. Understanding the STAR alignment command

Once the genome index is ready, trimmed FASTQ reads can be aligned.

### 11.1 Basic command structure

For single-end reads:

```bash
STAR \
--runMode alignReads \
--runThreadN 8 \
--genomeDir STAR_index \
--readFilesIn Sample1.fastq.gz \
--readFilesCommand zcat \
--outSAMtype BAM SortedByCoordinate \
--outFileNamePrefix Sample1_
```

For paired-end reads:

```bash
STAR \
--runMode alignReads \
--runThreadN 8 \
--genomeDir STAR_index \
--readFilesIn Sample1_R1.fastq.gz Sample1_R2.fastq.gz \
--readFilesCommand zcat \
--outSAMtype BAM SortedByCoordinate \
--outFileNamePrefix Sample1_
```

### 11.2 Important STAR parameters

| Parameter | Meaning |
|---|---|
| `--runMode alignReads` | Performs read alignment |
| `--runThreadN` | Number of CPU threads |
| `--genomeDir` | STAR genome index directory |
| `--readFilesIn` | Input FASTQ file or files |
| `--readFilesCommand zcat` | Decompresses gzipped FASTQ files during reading |
| `--outSAMtype` | Specifies SAM/BAM output format |
| `--outFileNamePrefix` | Prefix for STAR output files |
| `--quantMode GeneCounts` | Optionally generates gene-level count summaries |
| `--outFilterMultimapNmax` | Maximum number of allowed mapping locations for a read |

### 11.3 Why use `zcat`?

Many sequencing files are compressed to reduce storage requirements.

For example:

```text
Sample1_R1.fastq.gz
```

STAR can read compressed FASTQ files by using:

```bash
--readFilesCommand zcat
```

This decompresses the file while STAR reads it.

There is no need to manually extract all compressed FASTQ files before alignment.

For uncompressed FASTQ files, omit `--readFilesCommand zcat`.

---

## 12. Practical STAR alignment: paired-end reads

This section demonstrates a complete paired-end alignment workflow.

Assume that trimming has already produced:

```text
Sample1_R1_trimmed.fastq.gz
Sample1_R2_trimmed.fastq.gz
```

### 12.1 Define the directories

```bash
cd ~/Embryo_RNAseq/04_Bulk_RNA_Sequencing
```

```bash
TRIM_DIR="data/trimmed"
INDEX_DIR="results/alignment/STAR_index"
OUTPUT_DIR="results/alignment/Sample1"
LOG_DIR="logs"
```

### 12.2 Run STAR

```bash
STAR \
--runMode alignReads \
--runThreadN 8 \
--genomeDir "$INDEX_DIR" \
--readFilesIn \
"$TRIM_DIR/Sample1_R1_trimmed.fastq.gz" \
"$TRIM_DIR/Sample1_R2_trimmed.fastq.gz" \
--readFilesCommand zcat \
--outSAMtype BAM SortedByCoordinate \
--outFileNamePrefix "$OUTPUT_DIR/Sample1_" \
2> "$LOG_DIR/Sample1_STAR.log"
```

This command:

1. Loads the STAR genome index.
2. Reads the trimmed R1 and R2 FASTQ files.
3. Decompresses the input files using `zcat`.
4. Aligns the paired-end reads to the reference genome.
5. Produces a coordinate-sorted BAM file.
6. Saves STAR output files using the specified prefix.
7. Saves standard error messages in a log file.

### 12.3 Check the output files

```bash
ls -lh "$OUTPUT_DIR"
```

You should find files similar to:

```text
Sample1_Aligned.sortedByCoord.out.bam
Sample1_Log.out
Sample1_Log.progress.out
Sample1_Log.final.out
Sample1_SJ.out.tab
```

The exact output files depend on the STAR options used.

---

## 13. Practical STAR alignment: single-end reads

For single-end sequencing, only one trimmed FASTQ file is provided.

Example:

```bash
STAR \
--runMode alignReads \
--runThreadN 8 \
--genomeDir "$INDEX_DIR" \
--readFilesIn "$TRIM_DIR/Sample1_trimmed.fastq.gz" \
--readFilesCommand zcat \
--outSAMtype BAM SortedByCoordinate \
--outFileNamePrefix "$OUTPUT_DIR/Sample1_" \
2> "$LOG_DIR/Sample1_STAR.log"
```

The main difference is that only one input FASTQ file is supplied.

Do not provide an R2 file for single-end sequencing.

---

## 14. Understanding STAR output files

STAR generates several files during alignment.

### 14.1 Aligned.sortedByCoord.out.bam

This is the coordinate-sorted BAM alignment file.

It contains sequencing reads aligned to genomic positions.

BAM is the binary, compressed version of SAM.

The BAM file is commonly used for:

- Alignment quality assessment.
- Gene-level quantification.
- Visualisation in genome browsers.
- Further downstream analysis.

### 14.2 Log.out

This file contains general information about the STAR run.

It includes details about:

- STAR version.
- Command-line parameters.
- Genome index information.
- Alignment settings.

### 14.3 Log.progress.out

This file contains alignment progress information.

It can be useful for monitoring longer alignment jobs.

### 14.4 Log.final.out

This is one of the most important STAR output files.

It summarises the alignment statistics.

It contains information about:

- Number of input reads.
- Uniquely mapped reads.
- Reads mapped to multiple locations.
- Reads that did not map.
- Mismatch rates.
- Mapping percentages.

Example:

```text
                          FINAL ALIGNMENT SUMMARY

Number of input reads                 10000000
Uniquely mapped reads                 8500000
Uniquely mapped reads %               85.00%
Multi-mapping reads                   700000
Multi-mapping reads %                 7.00%
Unmapped reads                        800000
Unmapped reads %                      8.00%
```

These numbers are illustrative, not expected results for every RNA-seq experiment.

### 14.5 SJ.out.tab

This file contains splice-junction information identified during alignment.

It includes information such as:

- Chromosome.
- Junction start.
- Junction end.
- Strand.
- Intron motif.
- Annotation status.
- Number of uniquely mapping reads supporting the junction.
- Number of multimapping reads supporting the junction.
- Maximum overhang.

This file can be useful for alternative splicing and splice-junction analysis.

---

## 15. Understanding STAR alignment statistics

The STAR `Log.final.out` file provides important information about alignment performance.

### 15.1 Number of input reads

The total number of reads processed by STAR.

This should be consistent with the input FASTQ data.

For paired-end sequencing, STAR reports read pairs as input reads.

### 15.2 Uniquely mapped reads

These are reads that STAR assigns to one genomic location.

Example:

```text
Uniquely mapped reads % = 85%
```

A high unique-mapping percentage may indicate that many reads can be assigned confidently to a single genomic location.

However, the expected percentage depends on the organism, reference quality, sample type, library preparation and sequencing characteristics.

### 15.3 Multi-mapping reads

These reads align to more than one genomic location.

Multi-mapping may occur because:

- Genes belong to related gene families.
- Repetitive genomic regions are present.
- Similar sequences occur at multiple loci.
- Reads originate from duplicated genes.

Multi-mapping is not automatically an indication of poor data quality.

### 15.4 Unmapped reads

These are reads that STAR cannot align successfully to the reference under the selected alignment settings.

Possible reasons include:

- Poor-quality reads.
- Adapter contamination.
- Incorrect reference genome.
- Incorrect organism.
- Sequence contamination.
- Reads originating from regions absent from the reference.
- Incorrect alignment parameters.

Investigate unusually high unmapped percentages.

### 15.5 Mismatch rate

The mismatch rate indicates the proportion of aligned bases that differ from the reference sequence.

A high mismatch rate may be associated with:

- Poor sequencing quality.
- An incorrect reference assembly.
- Genetic variation.
- Contamination.
- Incorrect sequence processing.

### 15.6 Is there a universal good mapping percentage?

No single mapping percentage is appropriate for every RNA-seq dataset.

A mapping rate above 70% is sometimes used as a rough reference for conventional bulk RNA-seq, but it should not be treated as a universal pass/fail threshold.

Consider:

- Organism.
- Tissue type.
- Reference genome completeness.
- Sequencing quality.
- Library preparation.
- RNA degradation.
- Contamination.
- Experimental design.

Compare samples within the same experiment and investigate unexpected outliers.

---

## 16. Understanding BAM files

### 16.1 What is a SAM file?

SAM stands for Sequence Alignment/Map.

It is a text-based format containing information about aligned sequencing reads.

A simplified SAM record looks like:

```text
Read001  0  chr1  1000  60  100M  *  0  0  ATGCGTAC...  IIIIIII...
```

Important fields include:

| Field | Meaning |
|---|---|
| QNAME | Read identifier |
| FLAG | Bitwise alignment information |
| RNAME | Reference sequence |
| POS | Alignment position |
| MAPQ | Mapping quality |
| CIGAR | Alignment structure |
| SEQ | Read sequence |
| QUAL | Base quality scores |

### 16.2 What is a BAM file?

BAM is the binary version of SAM.

It stores alignment information in a compressed format.

BAM files are more storage-efficient and are commonly used in bioinformatics pipelines.

### 16.3 What does coordinate sorting mean?

A coordinate-sorted BAM file arranges alignments according to their genomic positions.

Example:

```text
chr1: 1000
chr1: 1500
chr1: 2000
chr2:  500
chr2: 1000
```

Coordinate sorting makes it easier to:

- Retrieve alignments from specific genomic regions.
- Index BAM files.
- Visualise reads in genome browsers.
- Perform downstream analysis.

STAR can generate a coordinate-sorted BAM directly using:

```bash
--outSAMtype BAM SortedByCoordinate
```

---

## 17. Using SAMtools to inspect BAM files

SAMtools is a collection of tools for manipulating SAM, BAM and CRAM alignment files.

Official documentation:

https://www.htslib.org/doc/samtools.html

### 17.1 Check the SAMtools installation

```bash
samtools --version
```

### 17.2 View BAM file information

```bash
samtools view -H Sample1_Aligned.sortedByCoord.out.bam
```

The `-H` option displays the BAM header.

The header contains information about:

- Reference sequences.
- Alignment program.
- Sorting information.
- Read groups, when present.

### 17.3 Count alignment records

```bash
samtools view -c Sample1_Aligned.sortedByCoord.out.bam
```

This reports the number of alignment records.

**Important:** This is not necessarily the number of original input reads or read pairs. Reads that map to multiple locations can contribute more than one alignment record.

### 17.4 View the first few alignment records

```bash
samtools view Sample1_Aligned.sortedByCoord.out.bam | head
```

This displays the first few alignment records in text format.

### 17.5 Check BAM file statistics

```bash
samtools flagstat Sample1_Aligned.sortedByCoord.out.bam
```

This provides summary statistics, including:

- Total records.
- Mapped records.
- Properly paired reads.
- Singletons.
- Duplicate-marked records, if present.
- Secondary and supplementary alignments.

### 17.6 Generate a BAM index

A coordinate-sorted BAM file can be indexed using:

```bash
samtools index Sample1_Aligned.sortedByCoord.out.bam
```

This generates an index file:

```text
Sample1_Aligned.sortedByCoord.out.bam.bai
```

The index allows efficient access to alignments from specific genomic regions.

### 17.7 Check the BAM index

```bash
ls -lh Sample1_Aligned.sortedByCoord.out.bam*
```

You should see:

```text
Sample1_Aligned.sortedByCoord.out.bam
Sample1_Aligned.sortedByCoord.out.bam.bai
```

---

## 18. STAR optional gene-level counts

STAR can optionally generate gene-level read counts during alignment.

Use:

```bash
--quantMode GeneCounts
```

Example:

```bash
STAR \
--runThreadN 8 \
--genomeDir "$INDEX_DIR" \
--readFilesIn \
"$TRIM_DIR/Sample1_R1_trimmed.fastq.gz" \
"$TRIM_DIR/Sample1_R2_trimmed.fastq.gz" \
--readFilesCommand zcat \
--outSAMtype BAM SortedByCoord \
--quantMode GeneCounts \
--outFileNamePrefix "$OUTPUT_DIR/Sample1_"
```

This generates an additional file:

```text
Sample1_ReadsPerGene.out.tab
```

### 18.1 What does ReadsPerGene.out.tab contain?

It contains gene-level read counts generated by STAR.

The file has four columns:

1. Gene identifier.
2. Unstranded count.
3. Count for one stranded orientation.
4. Count for the opposite stranded orientation.

The stranded columns correspond to the library's strand orientation and must be interpreted correctly.

### 18.2 Why is library strandedness important?

RNA-seq libraries can be:

- Unstranded.
- Forward-stranded.
- Reverse-stranded.

Strandedness determines whether sequencing reads retain information about the original RNA strand.

If the wrong stranded count column is selected, gene-level counts may be incorrect.

Check the library preparation protocol or use an appropriate strandedness assessment tool before selecting a count column.

### 18.3 Are STAR gene counts sufficient for differential expression analysis?

STAR gene counts can be useful for initial gene-level quantification.

However, the `ReadsPerGene.out.tab` file is not a complete substitute for a carefully configured gene-counting workflow.

For a conventional bulk RNA-seq differential expression workflow, common approaches include:

- featureCounts.
- HTSeq-count.

These tools assign aligned reads to annotated genomic features using a specified annotation file and counting strategy.

The next quantification chapter will cover gene-level counting in more detail.

---

## 19. Understanding two-pass STAR alignment

STAR supports a two-pass alignment strategy.

This can be useful when identifying novel splice junctions.

### First pass

STAR aligns reads and identifies splice junctions supported by the sequencing data.

### Second pass

STAR uses the splice junctions identified during the first pass to improve alignment in the second pass.

The simplified workflow is:

```text
Trimmed FASTQ files
        |
        v
STAR first-pass alignment
        |
        v
Identify splice junctions
        |
        v
Use detected junction information
        |
        v
STAR second-pass alignment
        |
        v
Final alignment files
```

STAR provides a per-sample two-pass mode:

```bash
--twopassMode Basic
```

This can be added to the STAR alignment command.

For multi-sample analyses, a coordinated two-pass strategy can also use junctions collected across samples.

Two-pass alignment is not automatically required for every RNA-seq dataset.

Select the strategy according to the research question and analysis pipeline.

---

## 20. Running STAR for multiple samples

Once the STAR index has been generated, it can be reused for multiple samples.

Example input files:

```text
Sample1_R1_trimmed.fastq.gz
Sample1_R2_trimmed.fastq.gz

Sample2_R1_trimmed.fastq.gz
Sample2_R2_trimmed.fastq.gz

Sample3_R1_trimmed.fastq.gz
Sample3_R2_trimmed.fastq.gz
```

A simple Bash loop can process all samples.

```bash
#!/bin/bash

set -euo pipefail

TRIM_DIR="data/trimmed"
INDEX_DIR="results/alignment/STAR_index"
OUTPUT_BASE="results/alignment"

for SAMPLE in Sample1 Sample2 Sample3
do

    mkdir -p "$OUTPUT_BASE/$SAMPLE"

    STAR \
    --runThreadN 8 \
    --genomeDir "$INDEX_DIR" \
    --readFilesIn \
    "$TRIM_DIR/${SAMPLE}_R1_trimmed.fastq.gz" \
    "$TRIM_DIR/${SAMPLE}_R2_trimmed.fastq.gz" \
    --readFilesCommand zcat \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix "$OUTPUT_BASE/$SAMPLE/${SAMPLE}_"

done
```

### Explanation

- `for SAMPLE in ...` defines the samples to process.
- `mkdir -p` creates an output directory for each sample.
- STAR aligns each sample independently.
- Each sample receives its own BAM file and alignment logs.

Save the script as:

```text
run_STAR_alignment.sh
```

Run it using:

```bash
bash run_STAR_alignment.sh
```

**Important:** This is a simple example for a small number of samples. For a large study, use a sample metadata table and a more flexible workflow. Also select thread counts according to the available CPU and memory resources.

---

## 21. Alignment quality control

After alignment, assess the quality of the generated BAM files.

Important information includes:

- Total reads or read pairs processed.
- Uniquely mapped reads.
- Multi-mapping reads.
- Unmapped reads.
- Mismatch rate.
- Properly paired reads.
- Splice junctions.
- Mapping differences between samples.

### 21.1 STAR alignment logs

The most important file for a quick STAR summary is:

```text
Log.final.out
```

Read it using:

```bash
cat results/alignment/Sample1/Sample1_Log.final.out
```

### 21.2 SAMtools flagstat

Run:

```bash
samtools flagstat \
results/alignment/Sample1/Sample1_Aligned.sortedByCoord.out.bam
```

This provides an additional alignment summary.

### 21.3 MultiQC

MultiQC can combine STAR alignment summaries and other supported analysis reports.

Run:

```bash
multiqc results/alignment \
-o results/multiqc_alignment
```

The report may include:

- STAR alignment statistics.
- Read mapping percentages.
- Uniquely mapped reads.
- Multi-mapping reads.
- Unmapped reads.

The exact information depends on the available output files and MultiQC version.

### 21.4 Compare samples

For multiple samples, compare:

| Metric | Why it matters |
|---|---|
| Input reads | Confirms sequencing depth |
| Unique mapping % | Evaluates unique alignment |
| Multi-mapping % | Indicates repetitive or similar genomic sequences |
| Unmapped % | Helps identify possible reference or quality problems |
| Mismatch rate | Evaluates sequence agreement with the reference |
| Properly paired % | Assesses paired-end alignment consistency |

Large differences between samples should be investigated before differential expression analysis.

---

## 22. Common errors and troubleshooting

### Problem 1: STAR reports that the genome directory does not exist

Possible causes:

- Incorrect `--genomeDir` path.
- Genome index was not generated.
- Directory name was misspelled.

Check:

```bash
ls -lh results/alignment/STAR_index
```

Use the correct index directory in the alignment command.

### Problem 2: STAR cannot find the reference FASTA file

Check:

```bash
ls -lh data/reference/
```

Confirm that the filename and path are correct.

### Problem 3: STAR reports insufficient memory

Possible causes:

- Insufficient available RAM.
- Too many simultaneous processes.
- A large mammalian genome index.
- Excessive BAM sorting memory requirements.

Solutions:

- Check available RAM using `free -h`.
- Avoid running several STAR jobs simultaneously.
- Use an appropriate high-memory workstation or HPC system.
- Review STAR's memory-related parameters and documentation.

Do not assume that increasing the number of CPU threads will solve a memory problem.

### Problem 4: Very low mapping percentage

Possible causes:

- Wrong reference genome.
- Wrong organism.
- Incorrect genome assembly.
- Poor-quality sequencing reads.
- Contamination.
- Incorrect adapter trimming.
- Incompatible reference and annotation files.

Solutions:

1. Check the organism.
2. Confirm the genome assembly.
3. Review raw and trimmed FastQC reports.
4. Check the reference FASTA and GTF.
5. Investigate contamination.
6. Review STAR alignment parameters.

### Problem 5: High multi-mapping percentage

Possible causes:

- Repetitive sequences.
- Gene families with similar sequences.
- Highly duplicated genomic regions.
- Short reads.

Review the reference and sequencing characteristics.

High multi-mapping is not automatically a sign of poor-quality data.

### Problem 6: STAR cannot read compressed FASTQ files

If the files end in `.fastq.gz`, include:

```bash
--readFilesCommand zcat
```

For uncompressed FASTQ files, omit this parameter.

### Problem 7: BAM file is missing

Check the STAR log:

```bash
less logs/Sample1_STAR.log
```

Also inspect:

```text
Sample1_Log.final.out
```

Possible causes include:

- STAR stopped before alignment completed.
- Output directory did not exist.
- Insufficient disk space.
- Incorrect input FASTQ paths.
- Insufficient memory.

### Problem 8: BAM indexing fails

SAMtools indexing generally requires coordinate-sorted BAM files.

Check the BAM header:

```bash
samtools view -H Sample1_Aligned.sortedByCoord.out.bam
```

If necessary, sort the BAM file:

```bash
samtools sort \
Sample1_Aligned.bam \
-o Sample1_Aligned.sorted.bam
```

Then index it:

```bash
samtools index Sample1_Aligned.sorted.bam
```

### Problem 9: GTF and FASTA chromosome names do not match

For example:

```text
FASTA: chr1
GTF:   1
```

This may cause annotation-related problems.

Use reference files with compatible chromosome naming conventions.

Do not rename chromosome identifiers without understanding the implications for the reference assembly and annotation.

---

## 23. Best practices for RNA-seq alignment

1. Use the correct reference genome for the organism.
2. Use a compatible genome assembly and annotation.
3. Keep the reference FASTA and GTF together.
4. Generate the STAR index only once for a compatible reference configuration.
5. Use trimmed FASTQ files when trimming was justified by QC.
6. Process paired-end reads using both R1 and R2 files together.
7. Use `zcat` for gzipped FASTQ input.
8. Save STAR logs for every sample.
9. Generate coordinate-sorted BAM files when required downstream.
10. Index BAM files using SAMtools.
11. Review `Log.final.out` for every sample.
12. Compare mapping statistics across samples.
13. Investigate unexpected mapping differences.
14. Record STAR and SAMtools versions.
15. Preserve the exact reference genome and annotation versions.
16. Keep raw FASTQ files unchanged.
17. Avoid changing alignment parameters without documenting the reason.
18. Do not treat a high mapping percentage as the only measure of data quality.

---

## 24. Important concepts to remember

| Term | Meaning |
|---|---|
| Read alignment | Assigning sequencing reads to reference genomic locations |
| Splice-aware alignment | Alignment that accounts for exon-exon junctions |
| STAR | Splice-aware RNA-seq aligner |
| Reference genome | Reference nucleotide sequence |
| FASTA | File format containing nucleotide sequences |
| GTF | File format containing gene and transcript annotations |
| Genome index | Precomputed reference data structures used for efficient alignment |
| `sjdbOverhang` | Splice-junction overhang parameter used during STAR indexing |
| SAM | Text-based sequence alignment format |
| BAM | Binary version of SAM |
| Coordinate sorting | Ordering alignments by genomic position |
| MAPQ | Mapping quality score |
| Multi-mapping | Alignment to multiple genomic locations |
| Splice junction | Genomic boundary between exons in a spliced transcript |
| SAMtools | Software for manipulating and inspecting SAM/BAM/CRAM files |
| `Log.final.out` | STAR alignment summary |
| `SJ.out.tab` | STAR splice-junction output |
| `ReadsPerGene.out.tab` | Optional STAR gene-level count output |

---

## 25. Summary of the workflow

```text
Reference genome FASTA
          |
          +
Gene annotation GTF
          |
          v
STAR genomeGenerate
          |
          v
STAR genome index
          |
          |
Trimmed FASTQ files
          |
          v
STAR alignReads
          |
          v
Coordinate-sorted BAM
          |
          v
STAR alignment logs
          |
          v
SAMtools flagstat
          |
          v
SAMtools index
          |
          v
MultiQC alignment report
          |
          v
Evaluate alignment quality
          |
          v
Gene-level quantification
          |
          v
Count matrix
```

**The main objective of alignment is to identify the genomic origin of sequencing reads accurately while accounting for RNA splicing.**

The resulting BAM files and alignment statistics provide the foundation for downstream gene-level quantification.

---

## 26. References and documentation

1. STAR official GitHub repository: https://github.com/alexdobin/STAR
2. STAR manual: https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf
3. STAR default parameters: https://github.com/alexdobin/STAR/blob/master/source/parametersDefault
4. SAMtools documentation: https://www.htslib.org/doc/samtools.html
5. Ensembl reference genome and annotation downloads: https://www.ensembl.org/info/data/ftp/index.html
6. GENCODE genome annotation: https://www.gencodegenes.org/
7. Dobin, A. et al. (2013). STAR: ultrafast universal RNA-seq aligner. *Bioinformatics*, 29(1), 15–21. https://doi.org/10.1093/bioinformatics/bts635

---

## 27. Chapter completion checklist

- [ ] Understand why RNA-seq reads require splice-aware alignment.
- [ ] Understand the role of STAR.
- [ ] Distinguish reference FASTA and annotation GTF files.
- [ ] Understand genome assemblies and chromosome naming.
- [ ] Understand STAR genome indexing.
- [ ] Understand `sjdbOverhang`.
- [ ] Install STAR and SAMtools.
- [ ] Check available CPU and RAM.
- [ ] Generate a STAR genome index.
- [ ] Align paired-end FASTQ files.
- [ ] Understand single-end alignment.
- [ ] Identify the main STAR output files.
- [ ] Interpret `Log.final.out`.
- [ ] Understand uniquely mapped, multi-mapped and unmapped reads.
- [ ] Inspect BAM files using SAMtools.
- [ ] Generate a BAM index.
- [ ] Understand STAR gene-count output.
- [ ] Generate an alignment quality-control report.
- [ ] Save commands, logs and software versions.

**Next chapter:** Chapter 06 — RNA-seq Alignment Quality Control and BAM File Processing.
