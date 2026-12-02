
# Chapter 03 — Bioinformatics File Formats and Data Structure Reference

## 1. Introduction

Bioinformatics workflows use different file formats to store sequencing reads, genomic coordinates, gene annotations, expression measurements and analysis results.

Understanding these formats is essential because different tools require specific input structures.

For example:

- FastQC reads FASTQ files.
- Alignment tools commonly use FASTQ as input.
- SAMtools processes SAM and BAM files.
- FeatureCounts uses alignment files and gene annotations.
- DESeq2 uses a count matrix and sample metadata.
- Bismark produces files used in DNA methylation analysis.
- Seurat commonly works with feature-barcode matrices or count matrices.
- WGCNA uses a transformed expression matrix.

This chapter provides a practical reference for:

1. Sequencing read formats.
2. Reference genome formats.
3. Alignment formats.
4. Gene annotation formats.
5. Variant and mutation formats.
6. Expression data formats.
7. Single-cell data formats.
8. Epigenomics and methylation formats.
9. Compressed and indexed files.
10. File inspection and troubleshooting.

---

## 2. Overview of Common Bioinformatics File Formats

| File extension | Full name or description | Common purpose |
|---|---|---|
| `.fastq` | FASTQ | Sequencing reads and quality scores |
| `.fq` | FASTQ abbreviation | Sequencing reads and quality scores |
| `.fasta` | FASTA | Reference sequences |
| `.fa` | FASTA abbreviation | Reference sequences |
| `.fna` | FASTA nucleotide sequence | Nucleotide sequences |
| `.sam` | Sequence Alignment/Map | Read alignments |
| `.bam` | Binary Alignment/Map | Compressed binary alignments |
| `.cram` | Compressed Reference-oriented Alignment Map | Reference-based alignment storage |
| `.bai` | BAM index | Random access to BAM files |
| `.crai` | CRAM index | Random access to CRAM files |
| `.gtf` | Gene Transfer Format | Gene and transcript annotation |
| `.gff` | General Feature Format | Genomic feature annotation |
| `.gff3` | GFF version 3 | Genomic feature annotation |
| `.bed` | Browser Extensible Data | Genomic intervals |
| `.vcf` | Variant Call Format | Genetic variants |
| `.bcf` | Binary Call Format | Binary variant data |
| `.tbi` | Tabix index | Indexed genomic text files |
| `.bai` | BAM index | Indexed alignment access |
| `.mtx` | Matrix Market | Sparse matrices |
| `.h5` | HDF5 | Structured and potentially large datasets |
| `.h5ad` | AnnData HDF5 format | Single-cell data |
| `.loom` | Loom format | Single-cell expression matrices |
| `.csv` | Comma-separated values | Tabular data |
| `.tsv` | Tab-separated values | Tabular data |
| `.txt` | Plain text | General data |
| `.gz` | Gzip compression | Compressed files |
| `.tar.gz` | Compressed tar archive | Collections of files |
| `.rds` | R serialized object | One R object |
| `.RData` | R workspace data | Multiple R objects |

A file extension suggests the file type, but does not guarantee its contents or internal structure. Always inspect the file and its generating software documentation.

---

# PART I — SEQUENCING READ FORMATS

## 3. FASTA Format

### 3.1 What is FASTA?

FASTA is a text-based format used to store nucleotide or amino acid sequences.

It is commonly used for:

- Reference genomes.
- Reference transcripts.
- Protein sequences.
- DNA sequences.
- RNA sequences.

### 3.2 FASTA structure

A FASTA record contains:

1. A header line beginning with `>`.
2. One or more sequence lines.

Example:

```text
>Gene_1
ATGCGTACGTAGCTAGCTAG
>Gene_2
ATGCCCGGTTAACTGACTGA
```

The header identifies the sequence.

The lines following the header contain the sequence itself.

### 3.3 Inspect a FASTA file

Display the first lines:

```bash
head reference.fa
```

Count sequence headers:

```bash
grep -c "^>" reference.fa
```

Count total lines:

```bash
wc -l reference.fa
```

### 3.4 Common FASTA file extensions

| Extension | Typical use |
|---|---|
| `.fa` | General FASTA |
| `.fasta` | General FASTA |
| `.fna` | Nucleotide FASTA |
| `.faa` | Amino acid FASTA |
| `.ffn` | Nucleotide sequences of coding regions |

### 3.5 Important considerations

- FASTA files can contain multiple sequences.
- Sequence identifiers should be unique where required by downstream tools.
- Header descriptions may contain spaces and additional metadata.
- FASTA files do not contain per-base sequencing quality scores.

---

## 4. FASTQ Format

### 4.1 What is FASTQ?

FASTQ is a text-based format used to store sequencing reads together with their quality scores.

It is commonly produced by sequencing platforms.

FASTQ is used as input for:

- FastQC.
- Adapter trimming.
- Read alignment.
- RNA-seq workflows.
- DNA sequencing workflows.
- Single-cell sequencing workflows.

### 4.2 FASTQ structure

A standard FASTQ record contains four lines.

```text
@Read_001
ATGCGTACGTAG
+
IIIIIIIIIIII
```

| Line | Content | Meaning |
|---|---|---|
| 1 | `@Read_001` | Read identifier |
| 2 | `ATGCGTACGTAG` | Nucleotide sequence |
| 3 | `+` | Separator |
| 4 | `IIIIIIIIIIII` | Quality string |

### 4.3 Quality scores

The fourth line contains encoded base quality scores.

A quality score estimates the probability that a base call is incorrect.

The Phred quality score is:

\[
Q = -10\log_{10}(P_{\text{error}})
\]

Examples:

| Phred score | Approximate error probability |
|---:|---:|
| 10 | 10% |
| 20 | 1% |
| 30 | 0.1% |
| 40 | 0.01% |

Quality characters are encoded using a character representation defined by the FASTQ quality encoding.

Modern sequencing FASTQ files commonly use Phred+33 encoding, but the encoding should be verified for older or unusual datasets.

### 4.4 Paired-end FASTQ files

Paired-end sequencing produces two read files for each sample.

Example:

```text
Sample_1_R1.fastq.gz
Sample_1_R2.fastq.gz
```

- R1 contains forward reads.
- R2 contains reverse reads.

Read identifiers should correspond to the same sequencing fragments.

### 4.5 Inspect FASTQ files

Display the first record:

```bash
head -n 4 sample.fastq
```

Inspect compressed FASTQ:

```bash
zcat sample.fastq.gz | head -n 4
```

Count records in a standard four-line FASTQ file:

```bash
awk 'END {print NR / 4}' sample.fastq
```

For compressed FASTQ:

```bash
zcat sample.fastq.gz | awk 'END {print NR / 4}'
```

These record-count commands assume the FASTQ is complete and each record occupies exactly four lines.

### 4.6 Common FASTQ problems

- Missing sequence lines.
- Sequence and quality strings of different lengths.
- Truncated files.
- Incorrect paired-read matching.
- Unexpected quality encoding.
- Corrupted compressed files.

Specialised FASTQ validators and sequencing quality-control tools should be used for complete validation.

---

# PART II — REFERENCE GENOME AND ANNOTATION FORMATS

## 5. Reference Genome Files

A reference genome is an assembled sequence used as a coordinate system for mapping reads and locating genomic features.

Reference genomes are often distributed in FASTA format.

Example:

```text
GRCh38.fa
```

A reference genome may include:

- Chromosome sequences.
- Mitochondrial sequence.
- Unplaced scaffolds.
- Alternate contigs.
- Other assembly-specific sequences.

### 5.1 Reference genome builds

Examples of human genome assemblies include:

- GRCh37.
- GRCh38.

Mouse genome assemblies include:

- GRCm38.
- GRCm39.

The reference assembly must be recorded because genomic coordinates differ between builds.

### 5.2 Inspect chromosome identifiers

```bash
grep "^>" GRCh38.fa | head
```

The chromosome naming convention may use:

```text
>chr1
>chr2
```

or:

```text
>1
>2
```

Different tools and annotation files may use different naming conventions.

### 5.3 FASTA index

A FASTA index commonly has the extension:

```text
.fa.fai
```

Create an index using samtools:

```bash
samtools faidx reference.fa
```

Inspect the index:

```bash
head reference.fa.fai
```

The index supports efficient access to specific regions of the reference sequence.

---

## 6. GTF Format

### 6.1 What is GTF?

GTF stands for Gene Transfer Format.

It stores genomic annotations such as:

- Genes.
- Transcripts.
- Exons.
- Coding sequences.
- Start codons.
- Stop codons.
- Untranslated regions.

It is commonly used in RNA-seq analysis.

### 6.2 GTF structure

GTF files contain nine tab-separated columns.

| Column | Description |
|---|---|
| 1 | Sequence name or chromosome |
| 2 | Source |
| 3 | Feature type |
| 4 | Start coordinate |
| 5 | End coordinate |
| 6 | Score |
| 7 | Strand |
| 8 | Frame |
| 9 | Attributes |

Example:

```text
chr1  HAVANA  gene  1000  5000  .  +  .  gene_id "ENSG000001"; gene_name "GENE1";
```

The example uses spaces for readability. Actual GTF files use tab separators between the nine columns.

### 6.3 Important GTF fields

The ninth column often contains attributes such as:

- `gene_id`
- `gene_name`
- `transcript_id`
- `gene_type`
- `transcript_type`

### 6.4 Inspect a GTF file

```bash
head annotation.gtf
```

Display gene records:

```bash
awk '$3 == "gene"' annotation.gtf | head
```

Display exon records:

```bash
awk '$3 == "exon"' annotation.gtf | head
```

### 6.5 Why GTF is important

GTF annotations help tools assign aligned reads to genes or transcripts.

For example:

- FeatureCounts uses gene annotations.
- StringTie can use reference annotations.
- RNA-seq quantification workflows use gene and transcript definitions.

### 6.6 Important considerations

- Confirm the genome assembly.
- Confirm chromosome naming conventions.
- Confirm the annotation release.
- Ensure that the GTF and reference genome are compatible.
- Understand whether the workflow expects gene-level or transcript-level features.

---

## 7. GFF and GFF3 Formats

### 7.1 What is GFF?

GFF stands for General Feature Format.

GFF3 is a widely used version for describing genomic features.

It can represent:

- Genes.
- Transcripts.
- Exons.
- CDS regions.
- Regulatory regions.
- Other genomic features.

### 7.2 GFF3 structure

GFF3 also uses nine tab-separated columns.

| Column | Description |
|---|---|
| 1 | Sequence ID |
| 2 | Source |
| 3 | Feature type |
| 4 | Start |
| 5 | End |
| 6 | Score |
| 7 | Strand |
| 8 | Phase |
| 9 | Attributes |

Example:

```text
chr1  source  gene  1000  5000  .  +  .  ID=gene1;Name=GENE1
```

### 7.3 GTF versus GFF3

| Feature | GTF | GFF3 |
|---|---|---|
| Number of columns | 9 | 9 |
| Delimiter | Tab | Tab |
| Feature information | Attribute column | Attribute column |
| Attribute style | Commonly key-value pairs with quoted values | Key=value pairs |
| Relationships | Often represented using gene and transcript IDs | Can explicitly represent Parent relationships |

Do not assume that every tool accepts both formats interchangeably.

Some tools require conversion or a specific annotation convention.

---

## 8. BED Format

### 8.1 What is BED?

BED stands for Browser Extensible Data.

It represents genomic intervals.

Common applications include:

- Peak analysis.
- ChIP-seq.
- ATAC-seq.
- Regulatory region analysis.
- Genomic overlap analysis.

### 8.2 Basic BED structure

The first three columns are:

| Column | Description |
|---|---|
| 1 | Chromosome |
| 2 | Start |
| 3 | End |

Example:

```text
chr1    1000    2000
chr1    3000    4000
chr2    5000    6000
```

Additional BED columns can contain:

- Feature name.
- Score.
- Strand.
- Thick start and end.
- Display colour.
- Block information.

### 8.3 BED coordinate system

BED coordinates are generally zero-based and half-open.

For example:

```text
chr1    100    200
```

represents bases with zero-based positions 100 through 199.

The interval has a length of:

\[
200 - 100 = 100
\]

This differs from GTF/GFF coordinates, which are generally one-based and inclusive.

### 8.4 Why coordinate conventions matter

A mismatch between coordinate systems can cause genomic intervals to be shifted.

This may affect:

- Peak annotation.
- Gene overlap.
- Promoter analysis.
- Regulatory element analysis.
- Variant annotation.

Always verify the coordinate convention expected by the tool.

---

# PART III — ALIGNMENT FILE FORMATS

## 9. SAM Format

### 9.1 What is SAM?

SAM stands for Sequence Alignment/Map.

It stores information about how sequencing reads align to a reference genome.

SAM is a text-based format.

It is commonly produced by alignment tools such as:

- STAR.
- HISAT2.
- BWA.
- Bowtie2.

### 9.2 SAM structure

SAM contains:

1. Header lines beginning with `@`.
2. Alignment records.

Example header:

```text
@HD VN:1.6 SO:coordinate
@SQ SN:chr1 LN:248956422
```

Example alignment record:

```text
READ001  0  chr1  1000  60  50M  *  0  0  ATGC...  IIII...
```

### 9.3 Important SAM columns

SAM contains 11 mandatory fields.

| Column | Field | Meaning |
|---|---|---|
| 1 | QNAME | Query/read name |
| 2 | FLAG | Bitwise alignment information |
| 3 | RNAME | Reference sequence name |
| 4 | POS | Alignment position |
| 5 | MAPQ | Mapping quality |
| 6 | CIGAR | Alignment operations |
| 7 | RNEXT | Reference name of mate |
| 8 | PNEXT | Position of mate |
| 9 | TLEN | Template length |
| 10 | SEQ | Read sequence |
| 11 | QUAL | Quality string |

Optional tags can provide additional alignment information.

### 9.4 Inspect SAM files

```bash
head alignment.sam
```

Count alignment records while excluding header lines:

```bash
grep -vc "^@" alignment.sam
```

This is a basic text count and does not replace alignment statistics.

---

## 10. BAM Format

### 10.1 What is BAM?

BAM is the compressed binary representation of SAM alignment data.

It stores essentially the same alignment information in a more compact and efficient format.

BAM is commonly used because it:

- Reduces storage requirements.
- Supports efficient processing.
- Can be indexed.
- Is compatible with many downstream tools.

### 10.2 Convert SAM to BAM

```bash
samtools view -bS alignment.sam > alignment.bam
```

### 10.3 Sort BAM

```bash
samtools sort \
  -o alignment.sorted.bam \
  alignment.bam
```

### 10.4 Index BAM

```bash
samtools index alignment.sorted.bam
```

This creates an index file, usually:

```text
alignment.sorted.bam.bai
```

### 10.5 View BAM as SAM text

```bash
samtools view alignment.sorted.bam | head
```

### 10.6 Count mapped reads

```bash
samtools view -c -F 4 alignment.sorted.bam
```

This excludes records marked as unmapped.

The count is an alignment-record count, not necessarily a count of unique biological fragments.

### 10.7 Generate alignment statistics

```bash
samtools flagstat alignment.sorted.bam
```

### 10.8 Inspect a genomic region

```bash
samtools view alignment.sorted.bam chr1:100000-200000
```

Indexed, coordinate-sorted alignments are generally required for efficient region queries.

---

## 11. CRAM Format

### 11.1 What is CRAM?

CRAM is a compressed alignment format designed to reduce storage requirements.

It can use the reference genome to improve compression.

### 11.2 CRAM characteristics

- Stores aligned sequencing data.
- Supports indexing.
- Can require a compatible reference genome for decoding.
- Is useful for large sequencing projects.

### 11.3 Inspect CRAM

```bash
samtools view sample.cram | head
```

If necessary, provide the reference:

```bash
samtools view \
  -T reference.fa \
  sample.cram | head
```

### 11.4 Index CRAM

```bash
samtools index sample.cram
```

### 11.5 Important considerations

Always retain the reference assembly information used to generate the CRAM file.

A reference mismatch can prevent correct decoding or interpretation.

---

# PART IV — VARIANT FILE FORMATS

## 12. VCF Format

### 12.1 What is VCF?

VCF stands for Variant Call Format.

It stores genetic variants identified from sequencing data.

Common variant types include:

- Single nucleotide variants (SNVs).
- Insertions.
- Deletions.
- Multiallelic variants.
- Other sequence alterations.

VCF is used in whole-genome sequencing and whole-exome sequencing workflows.

### 12.2 VCF structure

A VCF file contains:

1. Metadata lines beginning with `##`.
2. A column header beginning with `#CHROM`.
3. Variant records.

Example:

```text
##fileformat=VCFv4.2
#CHROM  POS  ID  REF  ALT  QUAL  FILTER  INFO
1       1000 .   A    G    60    PASS    DP=30
```

The example is simplified for readability.

### 12.3 Important VCF columns

| Column | Meaning |
|---|---|
| CHROM | Chromosome |
| POS | Position |
| ID | Variant identifier |
| REF | Reference allele |
| ALT | Alternate allele |
| QUAL | Variant quality score |
| FILTER | Filtering status |
| INFO | Additional variant information |
| FORMAT | Sample-level field definitions |
| Sample columns | Genotype and other sample-level values |

### 12.4 Genotype information

Common FORMAT fields include:

- GT: Genotype.
- DP: Read depth.
- AD: Allelic depths.
- GQ: Genotype quality.
- PL: Phred-scaled genotype likelihoods.

Example:

```text
GT:DP:AD:GQ
0/1:30:15,15:99
```

This represents a heterozygous genotype in the simplified example.

### 12.5 Inspect VCF

Display the header:

```bash
grep "^#CHROM" variants.vcf
```

Display variant records:

```bash
grep -v "^#" variants.vcf | head
```

Count variant records:

```bash
grep -vc "^#" variants.vcf
```

For compressed VCF:

```bash
zgrep -vc "^#" variants.vcf.gz
```

### 12.6 Important VCF considerations

- Confirm the genome assembly.
- Check chromosome naming.
- Inspect FILTER values.
- Understand multiallelic representation.
- Distinguish missing genotypes from reference genotypes.
- Consider variant normalisation.
- Check annotation version.

A VCF record does not automatically represent a clinically significant variant.

---

## 13. BCF Format

BCF is the binary representation of VCF.

It stores variant information in a compact binary format.

Common operations use BCFtools.

### View BCF

```bash
bcftools view variants.bcf | head
```

### Convert BCF to VCF

```bash
bcftools view \
  -Ov \
  variants.bcf \
  -o variants.vcf
```

### Compress VCF

```bash
bcftools view \
  -Oz \
  variants.vcf \
  -o variants.vcf.gz
```

### Index compressed VCF

```bash
bcftools index variants.vcf.gz
```

BCF and compressed VCF files are useful for efficient variant processing and region-based queries.

---

# PART V — EXPRESSION DATA FORMATS

## 14. Gene Count Matrix

A gene count matrix stores the number of sequencing fragments or reads assigned to each gene in each sample.

It is commonly used for bulk RNA-seq differential expression analysis.

### 14.1 Example structure

| Gene_ID | Sample_1 | Sample_2 | Sample_3 |
|---|---:|---:|---:|
| Gene_1 | 120 | 150 | 100 |
| Gene_2 | 80 | 95 | 110 |
| Gene_3 | 250 | 220 | 270 |

Typical orientation:

- Rows: genes.
- Columns: samples.

### 14.2 Common file extensions

- `.txt`
- `.tsv`
- `.csv`

### 14.3 Import into R

```r
count_matrix <- read.delim(
  "gene_counts.tsv",
  row.names = 1,
  check.names = FALSE
)
```

Check:

```r
dim(count_matrix)

head(count_matrix)
```

### 14.4 Important considerations

- Gene identifiers should be clearly defined.
- Sample names should match metadata.
- Raw count matrices should contain appropriate count data.
- Counts should not be confused with TPM or FPKM.
- Confirm whether the matrix contains gene-level or transcript-level counts.

For DESeq2, the input count matrix should contain non-negative integer counts representing the appropriate counting unit.

---

## 15. Normalised Expression Matrices

Normalised expression matrices contain expression measurements adjusted for factors such as sequencing depth or library size.

Common measures include:

- CPM.
- TPM.
- FPKM.
- VST-transformed counts.
- rlog-transformed counts.
- Log-transformed normalised expression.

### 15.1 CPM

Counts per million adjusts counts relative to the total library size.

### 15.2 TPM

Transcripts per million accounts for transcript length and sequencing depth.

TPM is commonly used for comparing relative transcript abundance within a sample.

### 15.3 FPKM

Fragments per kilobase of transcript per million mapped fragments.

FPKM is a length- and library-size-normalised measure.

### 15.4 VST

Variance stabilising transformation is available through DESeq2.

```r
vsd <- vst(
  dds,
  blind = FALSE
)
```

Extract:

```r
vst_matrix <- assay(vsd)
```

### 15.5 Important distinction

Different expression measures are designed for different purposes.

| Measure | Common use |
|---|---|
| Raw counts | Count-based differential expression |
| CPM | Library-size-normalised expression |
| TPM | Relative transcript abundance |
| FPKM | Length- and library-size-normalised expression |
| VST | Variance-stabilised expression |
| rlog | Variance-stabilised expression |

Do not automatically substitute one measure for another.

For example, DESeq2 differential expression modelling uses raw count data rather than TPM values as its standard input.

---

## 16. Sample Metadata Files

Sample metadata describe the biological and experimental characteristics of each sample.

Example:

| Sample | Condition | Batch | Age |
|---|---|---|---:|
| S1 | Control | Batch_1 | 25 |
| S2 | Control | Batch_1 | 27 |
| S3 | Treatment | Batch_2 | 26 |
| S4 | Treatment | Batch_2 | 29 |

### 16.1 Common metadata fields

- Sample ID.
- Condition.
- Treatment.
- Batch.
- Age.
- Sex.
- Tissue.
- Developmental stage.
- Biological replicate.
- Technical replicate.

The fields depend on the research question and study design.

### 16.2 Import metadata into R

```r
sample_metadata <- read.delim(
  "sample_metadata.tsv",
  row.names = 1
)
```

### 16.3 Check sample alignment

```r
identical(
  colnames(count_matrix),
  rownames(sample_metadata)
)
```

If the sample identifiers match but the order differs:

```r
sample_metadata <- sample_metadata[
  colnames(count_matrix),
  ,
  drop = FALSE
]
```

Verify:

```r
stopifnot(
  identical(
    colnames(count_matrix),
    rownames(sample_metadata)
  )
)
```

Sample alignment is essential for correct differential expression analysis.

---

# PART VI — SINGLE-CELL DATA FORMATS

## 17. 10x Genomics Matrix Market Format

10x Genomics commonly provides gene expression data as a sparse matrix with associated feature and barcode files.

A typical directory contains:

```text
filtered_feature_bc_matrix/
│
├── matrix.mtx.gz
├── barcodes.tsv.gz
└── features.tsv.gz
```

### 17.1 matrix.mtx.gz

Stores the expression matrix in Matrix Market format.

It represents a sparse matrix efficiently.

A sparse matrix stores non-zero entries rather than every possible matrix value.

### 17.2 barcodes.tsv.gz

Contains cell barcode identifiers.

Each barcode identifies a cell-associated library barcode.

### 17.3 features.tsv.gz

Contains feature identifiers and names.

For gene expression experiments, features commonly represent genes.

For multiomic experiments, features can also represent other modalities.

### 17.4 Read the matrix in R

Using Seurat:

```r
library(Seurat)

counts <- Read10X(
  data.dir = "filtered_feature_bc_matrix/"
)
```

Create an object:

```r
seurat_object <- CreateSeuratObject(
  counts = counts,
  project = "SingleCell_Project"
)
```

### 17.5 Important considerations

- Check whether the matrix contains filtered or raw barcodes.
- Verify feature types.
- Confirm whether multiple modalities are present.
- Check barcode consistency.
- Do not assume all features are protein-coding genes.

---

## 18. HDF5 Files

HDF5 is a hierarchical data storage format designed for large and structured datasets.

It is used in many bioinformatics tools.

Examples include:

- 10x Genomics HDF5 matrices.
- Single-cell expression datasets.
- Large-scale numerical arrays.
- Structured scientific data.

### 18.1 Inspect an HDF5 file

On Ubuntu, if HDF5 utilities are installed:

```bash
h5ls file.h5
```

Inspect groups recursively:

```bash
h5ls -r file.h5
```

### 18.2 Read HDF5 in R

Install:

```r
BiocManager::install("rhdf5")
```

Load:

```r
library(rhdf5)
```

List objects:

```r
h5ls("file.h5")
```

### 18.3 Important considerations

An HDF5 extension does not identify the exact biological data structure.

The internal hierarchy and dataset names depend on the software that created the file.

Use the corresponding software documentation to interpret it.

---

## 19. H5AD Format

H5AD is the file format used by AnnData.

It is widely used in single-cell analysis, particularly in Python-based workflows.

An AnnData object commonly stores:

| Component | Description |
|---|---|
| X | Main data matrix |
| obs | Cell metadata |
| var | Feature metadata |
| obsm | Multidimensional cell annotations |
| varm | Multidimensional feature annotations |
| obsp | Pairwise cell matrices |
| varp | Pairwise feature matrices |
| layers | Additional expression matrices |
| uns | Unstructured metadata |

### 19.1 Read H5AD in Python

```python
import scanpy as sc

adata = sc.read_h5ad("dataset.h5ad")
```

Inspect:

```python
adata
```

### 19.2 Important considerations

- Check whether X contains raw counts or transformed values.
- Inspect layers for alternative expression matrices.
- Check observation and feature identifiers.
- Review metadata before analysis.
- Do not assume the main matrix contains raw counts.

---

## 20. Loom Format

Loom is another format used to store large single-cell expression matrices.

It can contain:

- Gene expression matrices.
- Cell metadata.
- Gene metadata.
- Additional annotations.

Loom files are generally HDF5-based.

Their internal structure should be inspected using compatible software.

Do not assume a Loom file is interchangeable with H5AD without checking its metadata and matrix orientation.

---

# PART VII — EPIGENOMICS AND DNA METHYLATION FORMATS

## 21. Bisulfite Sequencing Data Formats

Bisulfite sequencing is used to study DNA methylation.

Common files include:

- FASTQ.
- SAM.
- BAM.
- Coverage files.
- Methylation extraction files.
- BED.
- BigWig.

### 21.1 Bismark coverage format

Bismark can produce coverage files containing information about cytosine methylation.

A common coverage file contains six columns:

| Column | Description |
|---|---|
| 1 | Chromosome |
| 2 | Start position |
| 3 | End position |
| 4 | Methylated count |
| 5 | Unmethylated count |
| 6 | Methylation percentage |

Example:

```text
chr1    100    100    8    2    80
chr1    200    200    3    7    30
```

These values are illustrative.

### 21.2 Inspect coverage files

```bash
head sample_coverage.txt
```

Count records:

```bash
wc -l sample_coverage.txt
```

### 21.3 Important considerations

- Confirm the exact coverage format produced by the selected Bismark options.
- Check coordinate conventions.
- Verify whether the output is strand-specific or strand-combined.
- Check how cytosine contexts are represented.
- Confirm that methylated and unmethylated counts are interpreted correctly.

---

## 22. BigWig Format

BigWig is a binary indexed format used to store continuous genomic signal values.

Common applications include:

- DNA methylation signal.
- ChIP-seq signal.
- ATAC-seq coverage.
- RNA-seq coverage.
- Genome browser visualisation.

### Advantages

- Compact storage.
- Efficient regional access.
- Compatible with genome browsers.
- Suitable for large signal tracks.

### Important considerations

- Confirm genome assembly.
- Confirm chromosome naming.
- Check the signal-generation method.
- Ensure the file is indexed and valid.

---

# PART VIII — COMPRESSED AND INDEXED FILES

## 23. Gzip Compression

Many bioinformatics files are stored in gzip-compressed form.

Examples:

```text
sample.fastq.gz
variants.vcf.gz
annotation.gtf.gz
```

### 23.1 Compress a file

```bash
gzip sample.fastq
```

### 23.2 Decompress a file

```bash
gunzip sample.fastq.gz
```

### 23.3 Keep the original while compressing

```bash
gzip -k sample.fastq
```

### 23.4 Inspect compressed text

```bash
zcat sample.fastq.gz | head
```

### 23.5 Search compressed text

```bash
zgrep "chr1" variants.vcf.gz
```

Compression reduces storage requirements but does not automatically provide efficient random access.

---

## 24. Tabix Index Files

Tabix indexing supports fast regional queries from suitable coordinate-sorted, bgzip-compressed genomic text files.

Common file extensions include:

```text
.vcf.gz
.bed.gz
.gff.gz
```

A Tabix index commonly ends in:

```text
.tbi
```

### 24.1 Compress a VCF using bgzip

```bash
bgzip -c variants.vcf > variants.vcf.gz
```

### 24.2 Index the VCF

```bash
tabix -p vcf variants.vcf.gz
```

### 24.3 Query a region

```bash
tabix variants.vcf.gz chr1:100000-200000
```

### Important distinction

Ordinary gzip compression and BGZF compression are not interchangeable for indexed genomic text access.

Use BGZF-compatible compression when required by Tabix.

---

## 25. BAM and CRAM Index Files

### BAM index

Common extension:

```text
.bai
```

Create:

```bash
samtools index alignment.sorted.bam
```

### CRAM index

Common extension:

```text
.crai
```

Create:

```bash
samtools index alignment.cram
```

Indexes allow tools to retrieve alignment records from selected genomic regions without reading the entire file.

---

# PART IX — PRACTICAL FILE INSPECTION

## 26. How to Identify a File Before Analysis

Do not rely only on the filename.

Use the following commands.

### 26.1 Check file type

```bash
file sample.fastq.gz
```

### 26.2 Inspect file size

```bash
ls -lh sample.fastq.gz
```

### 26.3 Inspect the beginning of a text file

```bash
head sample.tsv
```

### 26.4 Inspect compressed content

```bash
zcat sample.tsv.gz | head
```

### 26.5 Inspect directory contents

```bash
ls -lah
```

### 26.6 Check whether a file is empty

```bash
test -s sample.fastq.gz && echo "File is not empty"
```

### 26.7 Check archive integrity

For gzip:

```bash
gzip -t sample.fastq.gz
```

For ZIP:

```bash
unzip -t archive.zip
```

### 26.8 Check disk usage

```bash
du -sh sample.fastq.gz
```

---

## 27. Common File Format Errors

### Error 1: Wrong delimiter

A TSV file is imported as a single column.

Possible cause:

The file was imported using comma separation.

Check:

```bash
head sample.tsv
```

Use:

```r
data <- read.delim("sample.tsv")
```

### Error 2: Sample names do not match

Possible cause:

The count matrix and metadata contain different sample identifiers or orders.

Check:

```r
colnames(count_matrix)

rownames(sample_metadata)
```

Reorder metadata explicitly and verify the result.

### Error 3: Genome assembly mismatch

Possible cause:

The BAM file was aligned to one reference assembly, while the annotation file uses another.

Consequences can include incorrect feature assignment and genomic overlap.

Solution:

Confirm the reference assembly and use compatible annotations.

### Error 4: Chromosome naming mismatch

One file uses:

```text
chr1
```

Another uses:

```text
1
```

The tools may fail to recognise matching chromosomes.

Check chromosome names before analysis.

### Error 5: Coordinate system mismatch

BED generally uses zero-based, half-open intervals.

GTF/GFF generally uses one-based, inclusive coordinates.

Incorrect conversion can shift genomic intervals.

### Error 6: BAM file cannot be queried by genomic region

Possible causes:

- BAM is not coordinate sorted.
- Index is missing.
- Index is outdated.
- Reference sequence names do not match.

Solution:

```bash
samtools sort \
  -o alignment.sorted.bam \
  alignment.bam

samtools index alignment.sorted.bam
```

### Error 7: Tabix cannot index a file

Possible causes:

- File is not BGZF-compressed.
- File is not sorted correctly.
- Coordinates are malformed.
- The selected preset does not match the file format.

Inspect and correct the file before indexing.

### Error 8: Incorrect FASTQ record count

Possible causes:

- Truncated file.
- Malformed records.
- Wrapped FASTQ sequence or quality lines.
- Incomplete download.

Do not rely on dividing line count by four unless the FASTQ uses standard four-line records and has been validated.

---

## 28. Choosing the Correct File for Each Workflow

| Workflow | Common input files | Common output files |
|---|---|---|
| Sequencing QC | FASTQ | HTML and ZIP reports |
| Read trimming | FASTQ | Trimmed FASTQ |
| Genome alignment | FASTQ, FASTA | SAM/BAM/CRAM |
| RNA-seq quantification | BAM/CRAM, GTF | Gene count matrix |
| Differential expression | Count matrix, metadata | Results tables |
| Single-cell analysis | Matrix Market, HDF5, metadata | Seurat or AnnData objects |
| Variant calling | BAM/CRAM, reference FASTA | VCF/BCF |
| ATAC-seq | BAM, BED | Peak BED files |
| DNA methylation | FASTQ, reference, annotation | Coverage and methylation tables |
| WGCNA | Transformed expression matrix | Modules, eigengenes and network tables |

A workflow may use additional intermediate files depending on the software and experimental design.

---

## 29. Final File Format Checklist

Before starting an analysis, verify the following.

### Sequencing reads

- [ ] Is the input FASTQ or FASTA?
- [ ] Are the reads paired-end or single-end?
- [ ] Are compressed files readable?
- [ ] Are sequencing quality scores present?
- [ ] Are paired-read identifiers consistent?

### Reference and annotation

- [ ] Is the correct reference genome available?
- [ ] Is the genome assembly recorded?
- [ ] Does the annotation match the reference?
- [ ] Are chromosome naming conventions consistent?
- [ ] Are coordinates interpreted correctly?

### Alignment files

- [ ] Is the file SAM, BAM or CRAM?
- [ ] Is the BAM coordinate sorted when required?
- [ ] Is the appropriate index available?
- [ ] Is the reference genome compatible?

### Expression data

- [ ] Are gene identifiers present?
- [ ] Are rows and columns correctly oriented?
- [ ] Are the values raw counts or transformed expression?
- [ ] Is sample metadata available?
- [ ] Do sample names match exactly?

### Single-cell data

- [ ] Are barcodes available?
- [ ] Are feature identifiers available?
- [ ] Is the matrix sparse or dense?
- [ ] Are feature types identified?
- [ ] Are raw and filtered matrices distinguished?

### Epigenomics

- [ ] Is the methylation or accessibility file format known?
- [ ] Are genomic coordinates correct?
- [ ] Is the genome assembly compatible?
- [ ] Are coverage and methylation values understood?

---

## 30. Chapter Summary

This chapter introduced the major file formats used across bioinformatics workflows.

The key formats to remember are:

| Format | Main purpose |
|---|---|
| FASTA | Reference sequences |
| FASTQ | Sequencing reads and quality |
| GTF/GFF3 | Gene and transcript annotation |
| BED | Genomic intervals |
| SAM | Text-based alignments |
| BAM | Binary compressed alignments |
| CRAM | Reference-oriented compressed alignments |
| VCF | Genetic variants |
| BCF | Binary variant data |
| TSV/CSV | Tabular data |
| MTX | Sparse matrix storage |
| H5AD | AnnData single-cell data |
| HDF5 | Structured scientific data |
| BigWig | Continuous genomic signal |
| Gzip | File compression |
| TBI | Tabix index |
| BAI | BAM index |
| CRAI | CRAM index |

Understanding file structure, coordinate systems, sample identifiers and reference genome compatibility prevents many downstream analysis errors.

The most important habit is to inspect and validate files before passing them to bioinformatics tools.

---

## 31. Further Documentation

### Sequencing and alignment

- SAM/BAM specifications:
  https://samtools.github.io/hts-specs/

- SAMtools:
  https://www.htslib.org/

- FASTA and FASTQ format guidance:
  https://www.ncbi.nlm.nih.gov/sra/docs/submitformats/

### Annotation and genomic intervals

- GFF3 specification:
  https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md

- UCSC BED format:
  https://genome.ucsc.edu/FAQ/FAQformat.html

### Variant formats

- VCF specification:
  https://samtools.github.io/hts-specs/VCFv4.3.pdf

- BCFtools:
  https://samtools.github.io/bcftools/

### Single-cell formats

- 10x Genomics:
  https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-outputs-mex-matrices

- AnnData:
  https://anndata.readthedocs.io/

- HDF5:
  https://www.hdfgroup.org/solutions/hdf5/

### DNA methylation

- Bismark:
  https://www.bioinformatics.babraham.ac.uk/projects/bismark/

- BigWig format:
  https://genome.ucsc.edu/goldenPath/help/bigWig.html
