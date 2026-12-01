
# 07. Reference Genomes, Genome Annotation and Sequence Alignment Fundamentals

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain what a reference genome is.
- Understand genome assemblies and assembly versions.
- Distinguish between GRCh37, GRCh38 and other reference assemblies.
- Understand chromosomes, scaffolds and contigs.
- Identify common reference genome file formats.
- Explain the purpose of genome annotation.
- Distinguish between FASTA, GTF, GFF3 and BED files.
- Understand gene, transcript, exon and intron annotations.
- Explain how sequencing reads are aligned to a reference genome.
- Understand the difference between genome and transcriptome alignment.
- Identify common sequence alignment tools.
- Understand the basic structure of SAM and BAM files.
- Interpret important alignment metrics.
- Explain why reference genome and annotation versions must be compatible.

---

## 2. What is a reference genome?

A reference genome is a representative assembled DNA sequence used as a coordinate system for analysing genetic information.

It provides a standard sequence against which sequencing reads from biological samples can be compared.

For example, if sequencing is performed on human cells, the reads can be aligned against an appropriate human reference genome.

This helps identify:

- Where sequencing reads originate.
- Which genes and genomic regions are covered.
- Differences between the sample and reference sequence.
- Genetic variants.
- Gene expression.
- Structural changes and rearrangements.

### Why is a reference genome required?

Consider an experiment in which DNA is extracted from a human sample and sequenced.

The sequencing instrument generates millions of short DNA reads.

These reads are not automatically labelled with their genomic positions.

A reference genome provides the sequence needed to determine where the reads may originate.

### General workflow

```text
Biological sample
       |
       v
DNA or RNA extraction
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
Read alignment
       |
       v
Reference genome
       |
       v
SAM/BAM alignment files
       |
       v
Downstream analysis
```

**Important:**

A reference genome is not necessarily the exact genome sequence of the individual being studied. It is a reference representation used for comparison.

---

## 3. Understanding genome assemblies

A genome assembly is a computational reconstruction of a genome from sequencing information.

Because it is generally not possible to sequence an entire chromosome continuously using conventional sequencing methods, genome assemblies are constructed by combining shorter DNA sequences.

### 3.1 What are contigs?

A contig is a continuous assembled DNA sequence.

It represents a region of the genome reconstructed from overlapping sequencing information.

### 3.2 What are scaffolds?

A scaffold is a collection of contigs ordered and oriented relative to one another using additional evidence.

Gaps may remain between contigs within a scaffold.

### 3.3 What are chromosomes?

Chromosomes are larger organised DNA structures.

High-quality genome assemblies may contain sequences assembled into chromosome-level representations.

### Genome assembly hierarchy

```text
Sequencing reads
       |
       v
     Contigs
       |
       v
    Scaffolds
       |
       v
 Chromosome-level
    assembly
```

This is a simplified representation of genome assembly organisation. Actual assembly workflows can be more complex.

### 3.4 Genome assembly quality

Genome assemblies can differ in quality.

Important characteristics include:

- Completeness.
- Accuracy.
- Continuity.
- Number of gaps.
- Chromosome representation.
- Presence of duplicated or missing regions.

An assembly with longer continuous sequences is generally more contiguous, but contiguity alone does not guarantee accuracy or completeness.

### 3.5 N50

N50 is a commonly used measure of genome assembly contiguity.

It is the sequence length at which 50% of the total assembly length is contained in contigs or scaffolds of that length or longer.

For example, consider an assembly containing sequences of different lengths.

If the N50 is 500,000 bp, at least half of the total assembled sequence is contained in sequences that are 500,000 bp or longer.

**Important:**

N50 is not a direct measure of genome accuracy or completeness. It should be interpreted alongside other assembly-quality metrics.

---

## 4. Understanding human reference genome assemblies

Different versions of the human reference genome have been released over time.

Two commonly encountered assemblies are:

- GRCh37
- GRCh38

GRCh stands for Genome Reference Consortium human reference.

### 4.1 GRCh37

GRCh37 is an earlier human reference genome assembly.

It is also associated with the commonly used name hg19 in certain genome resources.

Some older sequencing studies and analysis pipelines use GRCh37.

### 4.2 GRCh38

GRCh38 is a later human reference genome assembly.

It includes corrections and improvements compared with earlier assemblies.

It is commonly used in modern human genomics workflows.

### 4.3 GRCh37 versus GRCh38

| Feature | GRCh37 | GRCh38 |
|---|---|---|
| Release period | 2009 | 2013 |
| Common UCSC name | hg19 | hg38 |
| Reference generation | Earlier assembly | Later assembly |
| Use | Older studies and pipelines | Many current analysis workflows |

The UCSC genome browser names hg19 and hg38 are commonly associated with GRCh37 and GRCh38, respectively. However, resource-specific sequence sets and annotation releases should still be checked.

### 4.4 Why does assembly selection matter?

Genomic coordinates can differ between reference assemblies.

For example, a gene or variant may have different genomic coordinates in GRCh37 and GRCh38.

If reads are aligned against one assembly but interpreted using annotation from another assembly, incorrect genomic assignments may occur.

This can affect:

- Gene expression analysis.
- Variant annotation.
- Gene fusion detection.
- Transcript identification.
- Genomic region analysis.

**Best practice:**

Record the reference assembly and annotation release used in every analysis.

Do not mix reference assemblies without a deliberate coordinate-conversion workflow.

---

## 5. Understanding reference genome file formats

Reference genome sequences are commonly provided in FASTA format.

Additional files may be required for indexing and downstream analysis.

### 5.1 Genomic FASTA

A genomic FASTA file contains nucleotide sequences for chromosomes, scaffolds or contigs.

Example:

```text
>chr1
ATGCGTACGTAGCTAGCTAGCTAG
>chr2
GCTAGCTAGCTAACGTAGCTAGCTA
```

Each sequence begins with a header line starting with `>`.

The following lines contain nucleotide sequences.

Common extensions include:

- `.fa`
- `.fasta`
- `.fna`

### 5.2 Transcript FASTA

Transcript FASTA files contain nucleotide sequences corresponding to annotated transcripts.

These sequences may represent:

- Protein-coding transcripts.
- Non-coding RNA transcripts.
- Alternative transcript isoforms.

### 5.3 Protein FASTA

Protein FASTA files contain amino acid sequences.

They are commonly used in protein sequence analysis and functional annotation.

### 5.4 Reference genome index files

Alignment tools often require an indexed reference genome.

An index allows software to access genomic sequences efficiently without repeatedly scanning the entire FASTA file.

Different alignment tools use different index formats.

Examples include:

| Tool | Common index output |
|---|---|
| BWA | `.amb`, `.ann`, `.bwt`, `.pac`, `.sa` |
| Bowtie2 | `.bt2` or `.bt2l` |
| HISAT2 | `.ht2` or `.ht2l` |
| STAR | Genome index directory |
| SAMtools | `.fai` FASTA index |

**Important:**

A SAMtools FASTA index is not the same as an alignment index used by BWA, Bowtie2, HISAT2 or STAR.

---

## 6. What is genome annotation?

Genome annotation is the process of identifying and describing biological features within a genome sequence.

It helps determine where genes and other genomic elements are located.

A reference genome provides the nucleotide sequence, while annotation provides information about the biological features associated with that sequence.

### Common annotated features

- Genes.
- Transcripts.
- Exons.
- Introns.
- Coding sequences (CDS).
- Untranslated regions (UTRs).
- Non-coding RNAs.
- Regulatory regions, where available.

### Example

Consider a simplified gene:

```text
Genomic region:

-------------------------------------------------
       |---------|       |---------|       |-----|
          Exon 1             Exon 2          Exon 3
       |---------|       |---------|       |-----|

          <---------- Gene region ---------->
```

A gene may contain multiple exons separated by introns.

During RNA processing, introns are generally removed and exons are joined to produce a mature transcript.

### Why is annotation important?

Annotation allows researchers to connect genomic coordinates with biological information.

For example:

- Which gene contains a sequencing read?
- Which exon does a read overlap?
- Which transcript does a sequence represent?
- Is a variant located within a coding region?
- Does a read support a splice junction?

Without annotation, genomic coordinates alone provide limited biological interpretation.

---

## 7. Understanding genes, transcripts, exons and introns

### 7.1 Gene

A gene is a genomic region associated with the production of a functional RNA or protein product.

### 7.2 Transcript

A transcript is an RNA molecule produced from a gene.

A single gene can produce multiple transcript isoforms through alternative transcription start sites, alternative splicing and alternative polyadenylation.

### 7.3 Exon

An exon is a region retained in a mature RNA transcript.

Exons may contain:

- Protein-coding sequence.
- Untranslated regions.
- Non-coding RNA sequence.

### 7.4 Intron

An intron is a region removed during RNA processing in many eukaryotic transcripts.

### 7.5 Coding sequence (CDS)

The coding sequence represents the part of a transcript that is translated into protein.

Not every exon is entirely coding. Some exons contain untranslated regions.

### 7.6 UTR

UTR stands for untranslated region.

The two major types are:

- 5' UTR.
- 3' UTR.

These regions are part of mature RNA transcripts but are not translated into protein.

### Example gene structure

```text
DNA:

Promoter
   |
   v
---[Exon 1]----Intron----[Exon 2]----Intron----[Exon 3]---

                 Transcription
                       |
                       v

Primary RNA transcript:

---[Exon 1]----Intron----[Exon 2]----Intron----[Exon 3]---

                 RNA splicing
                       |
                       v

Mature RNA:

---[Exon 1]----------------[Exon 2]----------------[Exon 3]---
```

This is a simplified representation of a typical eukaryotic protein-coding transcript.

**Important:**

Alternative splicing can produce different mature transcripts from the same gene by including or excluding particular exons.

---

## 8. Understanding annotation file formats

Two commonly used genome annotation formats are:

- GTF
- GFF3

Both describe genomic features using genomic coordinates and associated attributes.

### 8.1 GTF format

GTF stands for Gene Transfer Format.

It is widely used in RNA-seq workflows.

GTF files describe features such as:

- Genes.
- Transcripts.
- Exons.
- Coding sequences.
- UTRs.

Example:

```text
chr1  HAVANA  gene  1000  5000  .  +  .  gene_id "GENE001";
chr1  HAVANA  transcript  1000  5000  .  +  .  gene_id "GENE001"; transcript_id "TRANSCRIPT001";
chr1  HAVANA  exon  1000  1500  .  +  .  gene_id "GENE001"; transcript_id "TRANSCRIPT001"; exon_number "1";
chr1  HAVANA  exon  2500  3000  .  +  .  gene_id "GENE001"; transcript_id "TRANSCRIPT001"; exon_number "2";
```

The example is simplified and uses illustrative identifiers.

### 8.2 GFF3 format

GFF3 stands for General Feature Format Version 3.

It stores genomic feature information in a structured format.

Example:

```text
chr1  RefSeq  gene  1000  5000  .  +  .  ID=gene001
chr1  RefSeq  mRNA  1000  5000  .  +  .  ID=transcript001;Parent=gene001
chr1  RefSeq  exon  1000  1500  .  +  .  ID=exon001;Parent=transcript001
chr1  RefSeq  exon  2500  3000  .  +  .  ID=exon002;Parent=transcript001
```

GFF3 uses attributes such as `ID` and `Parent` to describe relationships between features.

### 8.3 GTF versus GFF3

| Feature | GTF | GFF3 |
|---|---|---|
| Full name | Gene Transfer Format | General Feature Format Version 3 |
| Structure | 9 columns | 9 columns |
| Attribute style | Key-value attributes, commonly quoted | Key-value attributes separated by semicolons |
| Feature relationships | Commonly represented using gene and transcript identifiers | Explicit relationships using ID and Parent |
| Common use | RNA-seq and transcript annotation | General genome annotation |

### 8.4 The nine columns

Both formats use nine tab-separated columns.

| Column | Description |
|---|---|
| 1. seqid | Chromosome or sequence identifier |
| 2. source | Source of the annotation |
| 3. type | Feature type, such as gene, exon or transcript |
| 4. start | Start coordinate |
| 5. end | End coordinate |
| 6. score | Feature score, if available |
| 7. strand | Forward (+) or reverse (-) strand |
| 8. phase | Reading-frame information for CDS features |
| 9. attributes | Additional feature information |

### 8.5 Understanding the strand

The strand column indicates the orientation of a genomic feature.

- `+` represents the forward strand.
- `-` represents the reverse strand.
- `.` indicates that strand information is not specified or not applicable.

Genes can be located on either DNA strand.

### 8.6 Understanding phase

The phase column is relevant to coding sequence features.

It indicates how many bases should be skipped at the beginning of a CDS feature to reach the next complete codon, taking the reading frame into account.

Typical values are:

- `0`
- `1`
- `2`

For features where phase is not applicable, the value may be `.`.

**Important:**

Do not confuse the CDS phase with genomic coordinate information.

---

## 9. Understanding genomic coordinate systems

Genomic coordinates identify positions within a reference sequence.

Different file formats and software tools may use different coordinate conventions.

### 9.1 One-based closed coordinates

GTF and GFF3 use one-based, inclusive coordinates.

For example:

```text
Start = 100
End   = 200
```

This represents positions 100 through 200, including both endpoints.

The feature length is:

```text
200 - 100 + 1 = 101 bp
```

### 9.2 Zero-based half-open coordinates

BED files use zero-based, half-open coordinates.

For example:

```text
Start = 99
End   = 200
```

This represents positions 100 through 200 when expressed using one-based biological coordinates.

The feature length is:

```text
200 - 99 = 101 bp
```

### 9.3 Comparison

| Format | Coordinate system | Start | End |
|---|---|---|---|
| GTF | One-based, inclusive | 100 | 200 |
| GFF3 | One-based, inclusive | 100 | 200 |
| BED | Zero-based, half-open | 99 | 200 |

**Important:**

Coordinate conversion errors can cause incorrect genomic region assignments.

Always check the coordinate convention before combining files from different tools.

---

## 10. What is sequence alignment?

Sequence alignment is the process of comparing a sequencing read against a reference sequence to identify where it most likely originates.

In NGS analysis, millions of sequencing reads may be aligned against a reference genome.

The alignment software searches for positions where reads match the reference, allowing for differences such as:

- Sequencing errors.
- Genetic variants.
- Insertions.
- Deletions.
- Splice junctions in RNA sequencing.

### Example

Reference sequence:

```text
ATGCGTACGTAGCTAG
```

Sequencing read:

```text
ATGCGTACGTAGCTAG
```

The read matches the reference exactly.

Now consider:

Reference:

```text
ATGCGTACGTAGCTAG
```

Read:

```text
ATGCGTTCGTAGCTAG
```

There is a difference at one position.

The alignment tool can identify the read's genomic location and represent the mismatch in the alignment output.

### Why is alignment important?

Alignment allows researchers to:

- Determine the genomic origin of reads.
- Identify sequence mismatches.
- Detect insertions and deletions.
- Quantify reads overlapping genes.
- Identify splice junctions.
- Support variant calling.
- Investigate gene fusions.

---

## 11. Genome alignment versus transcriptome alignment

Different sequencing experiments may require different reference sequences and alignment strategies.

### 11.1 Genome alignment

Genome alignment maps sequencing reads to the genomic reference sequence.

It is commonly used for:

- Whole-genome sequencing.
- Whole-exome sequencing.
- DNA variant analysis.
- Structural variant analysis.
- Some RNA-seq workflows.

Genome alignment must account for the presence of introns when processing RNA-seq reads.

### 11.2 Transcriptome alignment

Transcriptome alignment maps reads to annotated transcript sequences rather than the complete genome.

It is commonly used in some RNA-seq quantification workflows.

For example, reads can be compared against a collection of known transcript sequences.

### 11.3 Spliced alignment

RNA-seq reads may cross exon-exon junctions.

Consider a gene containing three exons:

```text
Genome:

[ Exon 1 ]------Intron------[ Exon 2 ]------Intron------[ Exon 3 ]


Mature RNA:

[ Exon 1 ][ Exon 2 ][ Exon 3 ]
```

A sequencing read from mature RNA may contain sequence from two exons that are separated by a large intron in the genome.

A spliced aligner can map different parts of the same read to separate genomic regions while accounting for the intervening intron.

### 11.4 Comparison

| Feature | Genome alignment | Transcriptome alignment |
|---|---|---|
| Reference | Genomic sequence | Transcript sequences |
| Introns | Present in genomic reference | Absent from mature transcript sequences |
| Splice junctions | Must be handled by spliced alignment for RNA-seq | Represented in transcript sequences |
| Common application | DNA-seq and genome-based RNA-seq | Transcript quantification |

**Important:**

The appropriate alignment strategy depends on the experiment and the downstream analysis.

---

## 12. Common sequence alignment tools

Different tools are designed for different sequencing applications.

### 12.1 BWA

BWA stands for Burrows-Wheeler Aligner.

It is commonly used for aligning short DNA sequencing reads against a reference genome.

Applications include:

- Whole-genome sequencing.
- Whole-exome sequencing.
- DNA variant analysis.

### 12.2 Bowtie2

Bowtie2 is a fast aligner for short DNA sequencing reads.

It supports local and end-to-end alignment.

It is commonly used in DNA sequencing workflows and some transcriptomic applications.

### 12.3 HISAT2

HISAT2 is a fast and sensitive spliced aligner.

It is commonly used for RNA-seq alignment against reference genomes.

It can identify reads spanning exon-exon junctions.

### 12.4 STAR

STAR stands for Spliced Transcripts Alignment to a Reference.

It is widely used for RNA-seq alignment.

It supports:

- Spliced alignment.
- Detection of splice junctions.
- Alignment of RNA-seq reads.
- Chimeric and fusion-related alignment information.

STAR is also used as part of some gene fusion detection workflows.

### 12.5 Comparison

| Tool | Main application | Important feature |
|---|---|---|
| BWA | DNA sequencing | Short-read genomic alignment |
| Bowtie2 | DNA sequencing | Fast short-read alignment |
| HISAT2 | RNA-seq | Spliced alignment |
| STAR | RNA-seq | Spliced alignment and junction detection |

**Important:**

Choose an aligner according to the sequencing data type and analysis objective. A tool designed for DNA alignment should not automatically be substituted for a splice-aware RNA-seq aligner.

---

## 13. Reference genome indexing

Before alignment, many aligners require a reference genome index.

Indexing organises reference sequence information so that alignment software can search efficiently.

### General workflow

```text
Reference genome FASTA
          |
          v
     Indexing
          |
          v
 Reference genome index
          |
          v
 Sequencing reads (FASTQ)
          |
          v
       Aligner
          |
          v
    SAM/BAM output
```

### Different aligners use different indexes

| Tool | Indexing approach |
|---|---|
| BWA | `bwa index` |
| Bowtie2 | `bowtie2-build` |
| HISAT2 | `hisat2-build` |
| STAR | `--runMode genomeGenerate` |

The index must be generated using the correct reference genome sequence.

**Important:**

Do not use an index created from one genome assembly with FASTQ analysis intended for a different assembly.

---

## 14. Understanding SAM and BAM files

After alignment, sequencing reads are commonly stored in SAM or BAM format.

### 14.1 SAM

SAM stands for Sequence Alignment/Map.

It is a text-based format that stores information about how sequencing reads align to a reference.

A SAM file can be opened and inspected using a text editor or command-line tools.

### 14.2 BAM

BAM is the binary version of SAM.

It stores equivalent alignment information in a compressed binary representation.

BAM files are smaller and more efficient to process than ordinary SAM text files.

### 14.3 SAM/BAM information

These files can contain:

- Read identifiers.
- Alignment flags.
- Reference sequence names.
- Alignment positions.
- Mapping quality.
- CIGAR strings.
- Read sequences.
- Base quality scores.
- Additional alignment tags.

### 14.4 Example SAM record

```text
READ001  0  chr1  1000  60  100M  *  0  0  ATGCGTACGT  IIIIIIIIII
```

This is a simplified example.

The main fields are:

| Field | Example | Meaning |
|---|---|---|
| QNAME | READ001 | Read identifier |
| FLAG | 0 | Alignment flag |
| RNAME | chr1 | Reference sequence |
| POS | 1000 | Alignment start position |
| MAPQ | 60 | Mapping quality |
| CIGAR | 100M | Alignment operations |
| RNEXT | * | Mate reference information |
| PNEXT | 0 | Mate position |
| TLEN | 0 | Template length |
| SEQ | ATGCGTACGT | Read sequence |
| QUAL | IIIIIIIIII | Base quality string |

A real record may contain additional fields and tags.

---

## 15. Understanding important alignment metrics

### 15.1 Mapping quality (MAPQ)

Mapping quality represents the aligner's confidence that a read has been placed correctly.

A higher MAPQ generally indicates greater confidence in the alignment.

A lower MAPQ may indicate:

- Multiple possible alignment locations.
- Repetitive genomic regions.
- Ambiguous sequence matches.
- Uncertain alignment placement.

Mapping quality values are aligner-dependent.

Do not interpret MAPQ as identical to the Phred base quality score.

### 15.2 Alignment position

The POS field identifies the leftmost mapping position of the read on the reference sequence.

For SAM files, this coordinate is one-based.

### 15.3 CIGAR string

CIGAR describes how a read aligns to the reference sequence.

Common operations include:

| Operation | Meaning |
|---|---|
| M | Alignment match or mismatch |
| I | Insertion relative to the reference |
| D | Deletion relative to the reference |
| N | Skipped region in the reference |
| S | Soft clipping |
| H | Hard clipping |
| = | Exact sequence match |
| X | Sequence mismatch |

Example:

```text
100M
```

This indicates 100 aligned bases represented by the `M` operation.

Another example:

```text
50M10S
```

This represents 50 aligned bases followed by 10 soft-clipped bases.

### 15.4 Soft clipping

Soft clipping indicates that part of a read is not included in the alignment but remains present in the stored read sequence.

Soft-clipped bases may occur because:

- The read contains adapter sequence.
- The read extends beyond an alignment region.
- The sequence differs substantially from the reference.
- The read spans a structural or fusion breakpoint.

### 15.5 Paired-end alignment

For paired-end sequencing, alignment tools can use information from both reads to improve placement.

Important information includes:

- Read orientation.
- Distance between paired reads.
- Whether both reads map.
- Whether the pair maps to the same reference sequence.

Unexpected paired-end alignment patterns can help identify structural variants or other genomic events.

---

## 16. Sorting and indexing BAM files

After alignment, BAM files are often sorted by genomic coordinate.

Coordinate sorting places reads in the order of their genomic positions.

This makes many downstream operations more efficient.

### 16.1 Sorting with SAMtools

SAMtools is a widely used command-line toolkit for manipulating SAM, BAM and CRAM files.

Example:

```bash
samtools sort \
  -o SampleA.sorted.bam \
  SampleA.bam
```

This creates a coordinate-sorted BAM file.

### 16.2 Indexing a BAM file

```bash
samtools index SampleA.sorted.bam
```

This generates a BAM index, commonly ending in `.bai`.

The index allows tools to access alignments from specific genomic regions efficiently.

### 16.3 Checking BAM statistics

```bash
samtools flagstat SampleA.sorted.bam
```

This generates a summary of alignment statistics.

It can report:

- Total reads.
- Mapped reads.
- Unmapped reads.
- Properly paired reads.
- Secondary alignments.
- Supplementary alignments.
- Duplicate-marked reads.

### 16.4 Viewing the BAM header

```bash
samtools view -H SampleA.sorted.bam
```

This displays the header information.

The header can include:

- Reference sequence names.
- Reference sequence lengths.
- Alignment program information.
- Sorting information.

### 16.5 Viewing the first alignment records

```bash
samtools view SampleA.sorted.bam | head
```

This displays the first alignment records in SAM text format.

**Important:**

Sorting and indexing are different operations. Sorting organises alignment records, while indexing allows efficient access to genomic regions.

---

## 17. Understanding alignment rate

Alignment rate describes the proportion of sequencing reads that successfully align to a reference.

For example:

```text
Total reads:       10,000,000
Mapped reads:       9,000,000
Unmapped reads:     1,000,000
```

The overall mapping percentage is:

\[
\text{Mapping rate}=
\frac{\text{Mapped reads}}{\text{Total reads}}\times100
\]

For this example:

\[
\frac{9,000,000}{10,000,000}\times100=90\%
\]

The mapping rate is 90%.

### What can affect mapping rate?

- Reference genome selection.
- Sequencing quality.
- Adapter contamination.
- Contamination from other organisms.
- Read length.
- Genome complexity.
- Alignment parameters.
- Sample preparation.

### Is a high mapping rate always good?

Not necessarily.

A high mapping rate does not guarantee that all reads are correctly aligned.

A low mapping rate does not automatically mean the sequencing data are unusable.

Mapping rates should be interpreted in relation to the organism, library type and experiment.

For example, RNA-seq mapping rates can differ from whole-genome sequencing mapping rates.

---

## 18. Reference genome and annotation compatibility

One of the most important considerations in NGS analysis is ensuring that the reference genome and annotation files are compatible.

Consider the following files:

```text
Reference genome: GRCh38
Annotation file:  GRCh37
```

These files represent different genome assemblies.

Their genomic coordinates may not match.

This can lead to incorrect gene assignments and downstream interpretation.

### What should match?

Check the following:

- Organism and species.
- Genome assembly.
- Chromosome or contig identifiers.
- Annotation release.
- Reference sequence identifiers.
- Coordinate conventions.

### Chromosome naming differences

Different resources may use different chromosome naming conventions.

For example:

```text
chr1
```

versus:

```text
1
```

These identifiers may represent the same chromosome, but software generally requires matching sequence names.

### Why does this matter?

If the FASTA file contains:

```text
>chr1
```

but the annotation file uses:

```text
1
```

some tools may fail to associate the annotation with the reference sequence.

**Best practice:**

Download the reference genome and annotation from a compatible source and release whenever possible.

Do not change chromosome names or coordinates without understanding the consequences.

---

## 19. Practical example: Inspecting a reference genome

This section introduces basic commands for working with reference genome files in Ubuntu.

### Step 1: Create a project directory

```bash
mkdir -p Reference_Genome_Practice
cd Reference_Genome_Practice
```

### Step 2: Organise the files

```bash
mkdir reference annotation indexes
```

Example structure:

```text
Reference_Genome_Practice/
|
|-- reference/
|-- annotation/
|-- indexes/
```

### Step 3: Identify the reference FASTA file

After downloading a reference genome, place it in the `reference/` directory.

Example file:

```text
reference/genome.fa
```

### Step 4: Inspect the FASTA file

```bash
head reference/genome.fa
```

This displays the beginning of the file.

### Step 5: Count reference sequences

```bash
grep -c "^>" reference/genome.fa
```

This counts the FASTA header lines.

The result provides the number of sequence records in the file.

### Step 6: Check the file size

```bash
ls -lh reference/genome.fa
```

### Step 7: Create a FASTA index using SAMtools

If SAMtools is installed:

```bash
samtools faidx reference/genome.fa
```

This generates:

```text
genome.fa.fai
```

The `.fai` file contains indexing information for the reference sequences.

### Step 8: Inspect the index

```bash
head reference/genome.fa.fai
```

The index contains information such as:

- Sequence name.
- Sequence length.
- File offset.
- Bases per line.
- Bytes per line.

### Step 9: Check the annotation file

```bash
head annotation/genes.gtf
```

This allows you to inspect the first annotation records.

**Note:**

The example commands assume that the files have already been downloaded and placed in the specified directories.

---

## 20. Common mistakes and troubleshooting

### Mistake 1: Using the wrong reference assembly

**Problem:**

Aligning reads against GRCh38 but using GRCh37 annotation.

**Correction:**

Confirm that the reference genome and annotation correspond to the same assembly.

### Mistake 2: Confusing genome and transcriptome FASTA files

**Problem:**

Using transcript sequences when a genomic reference is required.

**Correction:**

Check the reference type and select the appropriate sequence for the alignment workflow.

### Mistake 3: Confusing GTF and GFF3

**Problem:**

Assuming the two formats have identical attribute structures.

**Correction:**

Check the file format and use software that supports the selected annotation format.

### Mistake 4: Ignoring chromosome naming differences

**Problem:**

Reference FASTA uses `chr1`, while annotation uses `1`.

**Correction:**

Check sequence identifiers and use compatible reference and annotation files.

### Mistake 5: Confusing mapping quality with base quality

**Problem:**

Assuming MAPQ describes the confidence of every nucleotide in a read.

**Correction:**

- Base quality describes confidence in individual base calls.
- Mapping quality describes confidence in the alignment location.

### Mistake 6: Assuming every read must align

**Problem:**

Expecting a 100% mapping rate.

**Correction:**

Some reads may be unmapped because of sequencing errors, contamination, low complexity or differences from the reference.

### Mistake 7: Confusing SAM and BAM

**Problem:**

Assuming they are different biological datasets.

**Correction:**

SAM is the text representation, while BAM is its compressed binary representation.

### Mistake 8: Ignoring coordinate systems

**Problem:**

Combining BED coordinates with GTF coordinates without conversion.

**Correction:**

Remember that BED uses zero-based, half-open coordinates, while GTF and GFF3 use one-based, inclusive coordinates.

### Mistake 9: Assuming a high N50 means a perfect genome assembly

**Problem:**

Using N50 as the only assembly-quality measurement.

**Correction:**

Evaluate assembly contiguity together with completeness, accuracy and other quality metrics.

---

## 21. Best practices

- Select the correct organism and reference genome assembly.
- Record the assembly name and version.
- Use compatible annotation files.
- Preserve the original reference FASTA.
- Keep reference files separate from sample sequencing data.
- Understand the difference between genomic and transcript sequences.
- Check chromosome and contig identifiers.
- Understand the coordinate system used by each file format.
- Use an aligner appropriate for the sequencing experiment.
- Keep alignment indexes associated with the correct reference.
- Evaluate mapping rate alongside other alignment metrics.
- Preserve alignment logs and software versions.
- Document reference and annotation releases for reproducibility.

---

## 22. Key takeaways

1. A reference genome provides a coordinate system for interpreting sequencing reads.
2. Genome assemblies are reconstructed from sequencing information.
3. Contigs are continuous assembled sequences, while scaffolds organise contigs.
4. GRCh37 and GRCh38 are different human reference genome assemblies.
5. FASTA files store genomic, transcript or protein sequences.
6. Genome annotation describes biological features such as genes, transcripts, exons and introns.
7. GTF and GFF3 are commonly used genome annotation formats.
8. BED uses zero-based, half-open coordinates, while GTF and GFF3 use one-based, inclusive coordinates.
9. Sequence alignment determines where sequencing reads originate in a reference.
10. BWA and Bowtie2 are commonly used for DNA read alignment.
11. HISAT2 and STAR support spliced RNA-seq alignment.
12. SAM is a text-based alignment format, while BAM is its compressed binary version.
13. Mapping quality describes confidence in read placement, not base-call quality.
14. Reference genome and annotation files must be compatible.
15. Alignment statistics help evaluate the performance of an alignment workflow.

---

## 23. Useful resources

- [NCBI Genome and Assembly resources](https://www.ncbi.nlm.nih.gov/datasets/genome/)
- [NCBI Datasets Genome Package](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/data-packages/genome/)
- [Ensembl Genome Assemblies](https://www.ensembl.org/info/genome/genebuild/assembly.html)
- [NCBI Genome Annotation](https://www.ncbi.nlm.nih.gov/genome/guide/build.shtml)
- [GFF3 Specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md)
- [SAM/BAM Format Specification](https://samtools.github.io/hts-specs/SAMv1.pdf)
- [SAMtools Documentation](https://www.htslib.org/doc/samtools.html)
- [BWA Documentation](https://github.com/lh3/bwa)
- [Bowtie2 Documentation](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml)
- [HISAT2 Documentation](https://daehwankimlab.github.io/hisat2/)
- [STAR GitHub Repository](https://github.com/alexdobin/STAR)

---

## 24. Next chapter

**Chapter 08: Sequence Alignment Tools and Practical Read Alignment**

In the next chapter, we will move from alignment concepts to practical alignment workflows.

We will explore how to prepare reference indexes, align DNA and RNA sequencing reads, generate SAM/BAM files and evaluate alignment results using common bioinformatics tools.
