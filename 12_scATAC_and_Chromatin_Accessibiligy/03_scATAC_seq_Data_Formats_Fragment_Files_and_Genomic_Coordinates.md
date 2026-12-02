
# 3. scATAC-seq Data Formats, Fragment Files and Genomic Coordinates

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Identify the major file formats used in scATAC-seq.
- Understand the information stored in FASTQ, BAM, BED and fragment files.
- Understand genomic coordinates and chromosome naming conventions.
- Interpret the structure of a fragment file.
- Understand cell barcodes and fragment counts.
- Distinguish between reads, fragments, peaks and genomic regions.
- Understand how fragment files are indexed.
- Recognise the role of metadata files.
- Understand how scATAC-seq data are organised for downstream analysis.

---

## 2. Overview of scATAC-seq data generation

scATAC-seq produces several types of data during experimental and computational processing.

The main data flow is:

```text
Raw Sequencing Reads
       |
       v
FASTQ Files
       |
       v
Read Processing
       |
       v
Genome Alignment
       |
       v
BAM Files
       |
       v
Fragment Generation
       |
       v
Fragment Files
       |
       v
Peak Calling
       |
       v
Peak BED Files
       |
       v
Cell-by-Peak Matrix
       |
       v
Downstream Analysis
```

Each file contains different information.

Understanding these formats is essential before beginning computational analysis.

---

## 3. FASTQ files

FASTQ files contain raw sequencing reads and their associated quality scores.

They are generally the starting point for sequencing-data processing.

### 3.1 FASTQ structure

Each FASTQ record contains four lines.

Example:

```text
@READ_001
ATCGGCTAGCTAGCTA
+
FFFFFFFFFFFFFFFF
```

The four lines represent:

| Line | Information |
|---|---|
| 1 | Read identifier |
| 2 | Nucleotide sequence |
| 3 | Separator |
| 4 | Base quality scores |

### 3.2 Paired-end FASTQ files

Paired-end sequencing produces two reads from each DNA fragment.

The files are commonly named:

```text
sample_R1.fastq.gz
sample_R2.fastq.gz
```

- R1: First sequencing read.
- R2: Second sequencing read.

Depending on the platform, additional sequencing reads may contain barcode or sample-index information.

### 3.3 Compressed FASTQ files

The `.gz` extension indicates gzip compression.

Example:

```text
sample_R1.fastq.gz
```

To inspect the first few lines in Ubuntu:

```bash
zcat sample_R1.fastq.gz | head -n 8
```

To count FASTQ records:

```bash
zcat sample_R1.fastq.gz | awk 'END {print NR/4}'
```

Each FASTQ record contains four lines, so the total line count is divided by four.

For large files, this command may take time because the compressed file must be read.

---

## 4. BAM files

BAM stands for Binary Alignment/Map.

A BAM file stores sequencing reads aligned to a reference genome.

It is the compressed binary form of SAM (Sequence Alignment/Map).

### 4.1 Why are BAM files generated?

Raw sequencing reads do not directly provide their genomic positions.

Alignment software compares sequencing reads against a reference genome.

The resulting alignments provide information about where reads originated.

### 4.2 Information stored in BAM files

A BAM file can contain:

- Read identifiers.
- Chromosome names.
- Genomic alignment positions.
- Mapping quality.
- Alignment flags.
- CIGAR strings.
- Sequence information.
- Base quality scores.
- Additional alignment tags.

### 4.3 BAM indexing

A BAM index allows software to access specific genomic regions without reading the entire BAM file.

Common file pairs:

```text
sample.bam
sample.bam.bai
```

The index is commonly generated using:

```bash
samtools index sample.bam
```

To view the first few alignment records:

```bash
samtools view sample.bam | head
```

To view the BAM header:

```bash
samtools view -H sample.bam
```

### 4.4 SAM versus BAM

| Feature | SAM | BAM |
|---|---|---|
| Full form | Sequence Alignment/Map | Binary Alignment/Map |
| Format | Text | Binary |
| Human-readable | Yes | Not directly |
| Storage | Usually larger | Usually smaller |
| Main purpose | Alignment representation | Efficient alignment storage |

---

## 5. Understanding genomic coordinates

Genomic coordinates identify positions on chromosomes.

They are used throughout scATAC-seq analysis to describe the locations of DNA fragments and accessible regions.

### 5.1 Chromosome names

Examples:

```text
chr1
chr2
chr3
chrX
chrY
chrM
```

Some reference genomes or software use chromosome names without the `chr` prefix.

For example:

```text
1
2
3
X
Y
MT
```

The chromosome naming convention must be consistent across files.

### 5.2 Genomic position

A genomic position identifies a specific location on a chromosome.

For example:

```text
chr1:100000
```

This represents position 100,000 on chromosome 1.

### 5.3 Genomic interval

A genomic interval represents a region between two positions.

Example:

```text
chr1:100000-100500
```

This describes a region on chromosome 1.

### 5.4 Why coordinates matter

Genomic coordinates are used to:

- Identify accessible DNA regions.
- Locate promoters and enhancers.
- Compare accessibility across samples.
- Connect peaks with genes.
- Perform motif analysis.
- Integrate ATAC-seq with RNA-seq.

---

## 6. Zero-based and one-based coordinate systems

One of the most important concepts in genomic data processing is coordinate convention.

Different file formats may use different coordinate systems.

### 6.1 One-based coordinates

In a one-based system, the first base of a chromosome is position 1.

Example:

```text
Position 1 = first base
Position 2 = second base
Position 3 = third base
```

### 6.2 Zero-based coordinates

In a zero-based system, the first base begins at position 0.

Example:

```text
Position 0 = first base
Position 1 = second base
Position 2 = third base
```

### 6.3 BED coordinate convention

BED files use zero-based, half-open coordinates.

For example:

```text
chr1    100    200
```

This represents bases from position 101 through position 200 when described using one-based inclusive coordinates.

The interval includes the start coordinate but excludes the end coordinate.

Its length is:

```text
200 - 100 = 100 bp
```

### 6.4 Why is this important?

Mixing coordinate conventions can produce incorrect genomic overlaps.

For example:

- Peak-to-gene assignment may be inaccurate.
- Motif locations may be shifted.
- Genomic intervals may not overlap as expected.

Always check the coordinate convention used by the file format and software.

---

## 7. BED files

BED stands for Browser Extensible Data.

It is a commonly used text-based format for storing genomic intervals.

BED files are frequently used to represent peaks identified by ATAC-seq analysis.

### 7.1 Basic BED structure

A basic BED file contains three required columns:

1. Chromosome.
2. Start position.
3. End position.

Example:

```text
chr1    100000    100500
chr1    250000    250400
chr2    500000    500600
```

Each line represents a genomic interval.

### 7.2 Additional BED columns

BED files can contain additional information.

Common columns include:

| Column | Description |
|---|---|
| 1 | Chromosome |
| 2 | Start |
| 3 | End |
| 4 | Feature name |
| 5 | Score |
| 6 | Strand |
| 7 | Thick start |
| 8 | Thick end |
| 9 | Item RGB |
| 10 | Block count |
| 11 | Block sizes |
| 12 | Block starts |

Not every BED file contains all 12 columns.

### 7.3 Example peak file

```text
chr1    100000    100500    Peak_1    500    .
chr1    250000    250400    Peak_2    350    .
chr2    500000    500600    Peak_3    700    .
```

Here:

- Peak_1 is located on chromosome 1.
- Its start coordinate is 100000.
- Its end coordinate is 100500.
- Its score is 500.
- The strand is unspecified.

### 7.4 Inspecting a BED file

Use:

```bash
head peaks.bed
```

Count the number of peaks:

```bash
wc -l peaks.bed
```

Check the first three columns:

```bash
cut -f1-3 peaks.bed | head
```

Sort genomic intervals:

```bash
sort -k1,1 -k2,2n peaks.bed > peaks_sorted.bed
```

This sorts by chromosome name and then by numerical start coordinate.

For complex chromosome naming conventions, use a reference-aware sorting method where appropriate.

---

## 8. Fragment files

Fragment files are among the most important data formats in single-cell ATAC-seq analysis.

They contain genomic fragment coordinates linked to individual cell barcodes.

### 8.1 What is a fragment?

A fragment represents a DNA segment recovered from an accessible chromatin region.

In paired-end sequencing, the two reads can be used to infer the genomic boundaries of the original fragment.

### 8.2 General fragment-file structure

A commonly used fragment file contains five columns:

| Column | Description |
|---|---|
| 1 | Chromosome |
| 2 | Start coordinate |
| 3 | End coordinate |
| 4 | Cell barcode |
| 5 | Fragment count |

Example:

```text
chr1    100000    100300    AAACGAAAGT-1    1
chr1    100500    100800    AAACGAAAGT-1    1
chr2    250000    250250    AAACGTGCTA-1    1
chr3    700000    700350    AAACGAAAGT-1    2
```

This is an illustrative example.

Actual fragment-file specifications should be checked for the software and platform used.

### 8.3 Understanding each column

**Column 1: Chromosome**

Identifies the chromosome containing the fragment.

**Column 2: Start**

Indicates the genomic start coordinate.

**Column 3: End**

Indicates the genomic end coordinate.

**Column 4: Barcode**

Identifies the cell or nucleus associated with the fragment.

**Column 5: Count**

Represents the number of observations associated with that fragment record.

### 8.4 Why are fragment files important?

Fragment files retain the relationship between:

- Genomic location.
- Fragment boundaries.
- Cell identity.

This allows researchers to compare chromatin accessibility across individual cells.

### 8.5 Fragment files and cell barcodes

Example:

```text
chr1    100000    100300    CELL_A    1
chr2    200000    200400    CELL_A    1
chr3    300000    300250    CELL_B    1
chr4    400000    400500    CELL_B    1
```

Interpretation:

- CELL_A has fragments in two genomic regions.
- CELL_B has fragments in two different genomic regions.

Fragments can therefore be grouped by barcode to reconstruct cell-specific accessibility profiles.

---

## 9. Compressed fragment files

Fragment files are often compressed to reduce storage requirements.

Example:

```text
sample_fragments.tsv.gz
```

The `.tsv` extension indicates tab-separated values.

The `.gz` extension indicates gzip compression.

### Inspect the file

```bash
zcat sample_fragments.tsv.gz | head
```

### Count fragment records

```bash
zcat sample_fragments.tsv.gz | wc -l
```

### Count unique cell barcodes

```bash
zcat sample_fragments.tsv.gz | cut -f4 | sort -u | wc -l
```

This provides the number of distinct barcodes represented in the file.

It does not necessarily equal the final number of accepted cells because barcode filtering and cell calling may occur separately.

### Inspect chromosome names

```bash
zcat sample_fragments.tsv.gz | cut -f1 | sort -u
```

### Inspect fragment lengths

For a fragment file with the standard five-column structure:

```bash
zcat sample_fragments.tsv.gz | \
awk 'BEGIN {OFS="\t"} {print $3-$2}' | head
```

This calculates the length of each fragment using:

```text
Fragment length = End - Start
```

---

## 10. Fragment-file indexing

Large fragment files may contain millions of records.

Reading the entire file repeatedly is inefficient.

An index allows software to retrieve fragments from particular genomic regions more efficiently.

A commonly used indexing format is Tabix.

### Tabix index

A compressed, coordinate-sorted fragment file may have an index such as:

```text
sample_fragments.tsv.gz.tbi
```

### Why is indexing useful?

It allows software to retrieve fragments from a specific genomic region without scanning the complete file.

For example, a genomic browser may request fragments from:

```text
chr1:100000-200000
```

The index helps locate the relevant records.

### General workflow

```bash
bgzip -c sample_fragments.tsv > sample_fragments.tsv.gz
```

Index the compressed file:

```bash
tabix -p bed sample_fragments.tsv.gz
```

Important:

- The input file must be sorted by genomic coordinates.
- The file must follow a compatible BED-like coordinate structure.
- The correct compression and indexing procedure depends on the format.
- Do not recompress an already compressed file using this command.

If a platform-generated fragment file is already compressed and indexed, preserve the original files unless regeneration is required.

---

## 11. Cell-by-peak matrices

A cell-by-peak matrix represents accessibility measurements across cells and genomic peaks.

### Matrix structure

- Rows: Peaks.
- Columns: Cells.
- Values: Accessibility counts or measurements.

Example:

| Peak | Cell_001 | Cell_002 | Cell_003 |
|---|---:|---:|---:|
| Peak_1 | 1 | 1 | 0 |
| Peak_2 | 0 | 1 | 1 |
| Peak_3 | 1 | 0 | 1 |

The exact orientation depends on the software and data structure.

For example, common single-cell analysis packages may store features as rows and cells as columns.

### Why is the matrix sparse?

Most cells do not show detected fragments in every accessible region.

Therefore, many matrix entries are zero.

Sparse matrix storage reduces memory requirements.

### Relationship with fragment files

Fragment files contain individual fragment-level information.

Cell-by-peak matrices summarise accessibility over a defined set of peaks.

The matrix is therefore a processed representation of fragment information.

---

## 12. Metadata files

Metadata files contain information describing samples, cells and experimental conditions.

They are essential for interpreting scATAC-seq results.

### 12.1 Sample metadata

Example:

| Sample_ID | Condition | Tissue | Replicate |
|---|---|---|---|
| Sample_1 | Control | Tissue_A | 1 |
| Sample_2 | Control | Tissue_A | 2 |
| Sample_3 | Treated | Tissue_A | 1 |
| Sample_4 | Treated | Tissue_A | 2 |

### 12.2 Cell metadata

Cell-level metadata may contain:

- Cell barcode.
- Sample identity.
- Biological condition.
- Cluster assignment.
- Cell-type annotation.
- Number of fragments.
- TSS enrichment.
- Nucleosome signal.
- QC status.

### 12.3 Why is metadata important?

Metadata allows researchers to:

- Compare biological conditions.
- Identify sample-specific effects.
- Group cells by cell type.
- Evaluate experimental replicates.
- Interpret accessibility differences.
- Perform integrated analyses.

### Important

Keep cell barcodes consistent between the fragment files, accessibility matrices and metadata.

Incorrect barcode matching can result in incorrect cell assignments.

---

## 13. Reference genomes and genome builds

Genomic coordinates are meaningful only in relation to a reference genome assembly.

Common human reference genome assemblies include:

- GRCh37 / hg19.
- GRCh38 / hg38.

Common mouse reference genome assemblies include:

- GRCm38 / mm10.
- GRCm39 / mm39.

### Why does the genome build matter?

The same genomic region may have different coordinates in different reference assemblies.

For example:

A peak identified using hg19 coordinates cannot automatically be interpreted using hg38 annotations.

### Genome-build compatibility

Before analysis, check:

1. Which reference genome was used for alignment?
2. Which genome build was used for peak calling?
3. Which genome build is used by the annotation database?
4. Are chromosome naming conventions consistent?

### Important

Genome-coordinate conversion requires an appropriate method, such as a validated genome lift-over procedure.

Coordinate conversion should not be assumed to be exact for every region.

---

## 14. Chromosome naming consistency

Files may use different chromosome naming conventions.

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

These represent the same chromosome naming convention in different forms.

However, software may fail to match intervals if naming conventions are inconsistent.

### Check chromosome names

For a BED file:

```bash
cut -f1 peaks.bed | sort -u | head
```

For a compressed fragment file:

```bash
zcat sample_fragments.tsv.gz | cut -f1 | sort -u | head
```

### Best practice

Use a consistent reference genome and chromosome naming convention throughout the analysis.

Do not remove or add the `chr` prefix without checking the requirements of the downstream software.

---

## 15. Important differences between reads, fragments and peaks

These terms are related but represent different concepts.

| Term | Meaning |
|---|---|
| Read | A sequence produced by the sequencing instrument |
| Read pair | Two reads obtained from opposite ends of a DNA fragment |
| Fragment | The inferred genomic DNA segment represented by paired-end reads |
| Peak | A genomic region with enriched accessibility signal |
| Cell-by-peak matrix | A summary of accessibility measurements across cells and peaks |

### Example

A single accessible genomic region may contain many sequenced fragments.

Peak calling identifies the enriched region.

The cell-by-peak matrix then summarises fragment overlap with that region for each cell.

### Why is this distinction important?

A sequencing read is not equivalent to a fragment.

A fragment is not equivalent to a peak.

A peak is not equivalent to a gene.

These distinctions are essential when interpreting ATAC-seq results.

---

## 16. Practical exercise: inspect example data files

The following exercises use example text files that you can create in Ubuntu.

### Exercise 1: Create a small BED file

```bash
mkdir -p ~/scATAC_practice
cd ~/scATAC_practice
```

Create a BED file:

```bash
cat > example_peaks.bed << 'EOF'
chr1	100000	100500	Peak_1	500	.
chr1	250000	250400	Peak_2	350	.
chr2	500000	500600	Peak_3	700	.
chr3	700000	700350	Peak_4	400	.
EOF
```

Inspect it:

```bash
cat example_peaks.bed
```

Count the peaks:

```bash
wc -l example_peaks.bed
```

Expected result:

```text
4 example_peaks.bed
```

This result is expected because four example intervals were created.

### Exercise 2: Create a small fragment file

```bash
cat > example_fragments.tsv << 'EOF'
chr1	100100	100300	CELL_A	1
chr1	100200	100400	CELL_A	1
chr2	500100	500350	CELL_B	1
chr3	700050	700300	CELL_C	1
chr1	250100	250300	CELL_A	2
EOF
```

Inspect the file:

```bash
cat example_fragments.tsv
```

Count fragment records:

```bash
wc -l example_fragments.tsv
```

Expected result:

```text
5 example_fragments.tsv
```

### Exercise 3: Identify unique barcodes

```bash
cut -f4 example_fragments.tsv | sort -u
```

Expected output:

```text
CELL_A
CELL_B
CELL_C
```

Count unique barcodes:

```bash
cut -f4 example_fragments.tsv | sort -u | wc -l
```

Expected result:

```text
3
```

### Exercise 4: Calculate fragment lengths

```bash
awk 'BEGIN {OFS="\t"} {print $1, $2, $3, $3-$2}' example_fragments.tsv
```

The fourth column represents fragment length.

For example:

```text
chr1    100100    100300    200
```

The fragment length is:

```text
100300 - 100100 = 200 bp
```

### Exercise 5: Check chromosome distribution

```bash
cut -f1 example_fragments.tsv | sort | uniq -c
```

This counts the number of fragment records associated with each chromosome.

The output will depend on the example records created above.

---

## 17. Common data-format problems

### Problem 1: Chromosome naming mismatch

Example:

```text
chr1
```

versus:

```text
1
```

Possible consequence:

Genomic interval overlaps may fail.

Solution:

Check chromosome naming consistency across all input files.

### Problem 2: Incorrect coordinate convention

Possible consequence:

Genomic intervals may be shifted or overlap incorrectly.

Solution:

Confirm whether the file uses zero-based or one-based coordinates.

### Problem 3: Incorrect fragment-file column structure

Possible consequence:

Software may interpret the barcode or coordinates incorrectly.

Solution:

Check the fragment-file specification for the software being used.

### Problem 4: Unsorted genomic coordinates

Possible consequence:

Index generation may fail or return incorrect results.

Solution:

Sort the file according to the expected genomic coordinate order.

### Problem 5: Missing fragment index

Possible consequence:

Some tools may not be able to retrieve fragments efficiently.

Solution:

Generate the required index using the appropriate indexing software.

### Problem 6: Incorrect genome build

Possible consequence:

Peaks may be assigned to the wrong genes or fail to overlap with annotation files.

Solution:

Confirm the reference genome assembly used throughout the workflow.

### Problem 7: Barcode mismatch

Possible consequence:

Cell-level data may be assigned incorrectly or excluded.

Solution:

Check barcode consistency across fragment files, matrices and metadata.

---

## 18. Best practices

- Preserve original FASTQ files.
- Record the reference genome assembly.
- Understand the difference between SAM and BAM.
- Keep BAM indexes with their corresponding BAM files.
- Understand the coordinate convention of each file.
- Use consistent chromosome naming.
- Keep fragment files sorted and indexed where required.
- Preserve cell barcode information.
- Keep metadata tables organised.
- Do not confuse reads, fragments, peaks and genes.
- Check genome-build compatibility before annotation.
- Use compressed files for large datasets where supported.
- Document the software versions used to generate processed files.

---

## 19. Self-assessment questions

1. What information is stored in a FASTQ file?
2. What is the difference between SAM and BAM?
3. Why is a BAM index required?
4. What are genomic coordinates?
5. What is the difference between zero-based and one-based coordinates?
6. What is the coordinate convention used by BED files?
7. What are the five common columns in a scATAC-seq fragment file?
8. What is a cell barcode?
9. Why are fragment files important?
10. What is the purpose of a Tabix index?
11. What is stored in a cell-by-peak matrix?
12. Why are metadata files important?
13. What is a reference genome build?
14. Why can inconsistent chromosome naming cause problems?
15. Explain the difference between reads, fragments and peaks.

---

## 20. Key points to remember

- FASTQ files contain raw sequencing reads and quality scores.
- BAM files contain aligned sequencing reads.
- BAM indexes allow efficient access to genomic regions.
- Genomic coordinates identify chromosome positions and intervals.
- BED files commonly represent genomic intervals using zero-based, half-open coordinates.
- Fragment files link genomic fragments to cell barcodes.
- Fragment files are commonly compressed and indexed.
- Cell-by-peak matrices summarise accessibility across cells and genomic regions.
- Metadata provides essential sample and cell information.
- Genome-build consistency is necessary for reliable genomic interpretation.
- Reads, fragments, peaks and genes are different biological and computational concepts.

---

## 21. References and further reading

1. Buenrostro JD et al. (2013). Transposition of native chromatin for fast and sensitive epigenomic profiling of open chromatin, DNA-binding proteins and nucleosome position. *Nature Methods*.
   https://doi.org/10.1038/nmeth.2688

2. Buenrostro JD et al. (2015). Single-cell chromatin accessibility reveals principles of regulatory variation. *Nature*.
   https://doi.org/10.1038/nature14590

3. 10x Genomics Cell Ranger ATAC documentation:
   https://www.10xgenomics.com/support/software/cell-ranger-atac

4. UCSC Genome Browser BED format documentation:
   https://genome.ucsc.edu/FAQ/FAQformat.html

5. SAMtools documentation:
   https://www.htslib.org/doc/samtools.html

6. HTSlib Tabix documentation:
   https://www.htslib.org/doc/tabix.html

7. Signac documentation:
   https://stuartlab.org/signac/
