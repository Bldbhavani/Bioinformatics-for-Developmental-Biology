
# 08. Working with Biological Data Files

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Understand common file formats used in bioinformatics.
- Import CSV, TSV and TXT files into R.
- Import Excel spreadsheets.
- Inspect imported datasets.
- Understand FASTA and FASTQ file structures.
- Read sequence data using suitable R packages.
- Understand basic GFF and GTF annotation files.
- Work with compressed biological data files.
- Export processed datasets.
- Save R objects for future analysis.
- Recognise common file-import errors.

---

## 2. Introduction to Biological Data Files

Bioinformatics involves working with different types of biological data.

Depending on the experiment, data may contain:

- Gene-expression measurements.
- DNA sequences.
- RNA sequences.
- Protein sequences.
- Sequencing reads.
- Genome annotations.
- Sample metadata.
- DNA variants.
- Single-cell expression matrices.

These datasets are stored in different file formats.

R provides built-in functions and specialised packages to import, inspect, process and export these files.

### 2.1 Common Bioinformatics File Formats

| File format | Extension | Typical application |
|---|---|---|
| Comma-separated values | `.csv` | Expression tables and metadata |
| Tab-separated values | `.tsv` | Gene counts and annotations |
| Text file | `.txt` | General biological data |
| Excel | `.xlsx`, `.xls` | Experimental spreadsheets |
| FASTA | `.fasta`, `.fa`, `.fna`, `.faa` | DNA, RNA and protein sequences |
| FASTQ | `.fastq`, `.fq` | Sequencing reads with quality scores |
| SAM | `.sam` | Sequence alignment records |
| BAM | `.bam` | Binary sequence alignment records |
| VCF | `.vcf` | Genetic variants |
| GFF | `.gff`, `.gff3` | Genome feature annotations |
| GTF | `.gtf` | Gene and transcript annotations |
| BED | `.bed` | Genomic intervals |
| Matrix Market | `.mtx` | Sparse numerical matrices |
| HDF5 | `.h5`, `.hdf5` | Large structured datasets |
| RDS | `.rds` | A single saved R object |
| RData | `.RData` | One or more saved R objects |

Different formats store different types of information. A file extension alone does not guarantee that a file contains the expected structure.

---

## 3. Understanding Delimited Text Files

Delimited text files store information in rows and columns.

The separator determines where one column ends and another begins.

### 3.1 CSV Files

CSV stands for Comma-Separated Values.

Example:

```text
Gene,Control,Treated
LAMA3,100,150
MKI67,80,120
SOX2,60,90
```

Each column is separated by a comma.

### 3.2 TSV Files

TSV stands for Tab-Separated Values.

Example:

```text
Gene	Control	Treated
LAMA3	100	150
MKI67	80	120
SOX2	60	90
```

Each column is separated by a tab.

### 3.3 TXT Files

TXT is a general text-file extension.

A TXT file may contain:

- Tab-separated data.
- Space-separated data.
- Comma-separated data.
- Plain text.
- Biological sequences.

Always inspect the contents before deciding how to import a TXT file.

---

## 4. Create Practice Files in R

Before importing external files, we will create some example biological datasets.

### 4.1 Create a Gene-Expression Dataset

```r
gene_expression <- data.frame(
    Gene = c(
        "LAMA3",
        "MKI67",
        "SOX2",
        "NANOG",
        "POU5F1"
    ),
    Control = c(
        100, 80, 60, 75, 90
    ),
    Treated = c(
        150, 120, 90, 110, 130
    )
)

print(gene_expression)
```

### 4.2 Create a Sample Metadata Dataset

```r
sample_metadata <- data.frame(
    Sample_ID = c(
        "S1",
        "S2",
        "S3",
        "S4"
    ),
    Condition = c(
        "Control",
        "Control",
        "Treated",
        "Treated"
    ),
    Replicate = c(
        1, 2, 1, 2
    )
)

print(sample_metadata)
```

### 4.3 Check Your Working Directory

```r
getwd()
```

The working directory is the default location R uses when reading or writing files with relative paths.

### 4.4 Create a Directory for Practice Files

```r
dir.create(
    "Biological_Data",
    showWarnings = FALSE
)
```

### 4.5 Export the Practice Datasets

```r
write.csv(
    gene_expression,
    "Biological_Data/gene_expression.csv",
    row.names = FALSE
)

write.table(
    sample_metadata,
    "Biological_Data/sample_metadata.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
```

The files are now saved inside the `Biological_Data` directory under the working directory.

---

## 5. Importing CSV Files

R provides the `read.csv()` function to import comma-separated files.

### 5.1 Basic CSV Import

```r
gene_data <- read.csv(
    "Biological_Data/gene_expression.csv"
)

print(gene_data)
```

### 5.2 Inspect the Imported Dataset

```r
head(gene_data)

tail(gene_data)

str(gene_data)

dim(gene_data)

names(gene_data)

summary(gene_data)
```

These functions help us understand the imported dataset.

| Function | Purpose |
|---|---|
| `head()` | Displays the first six rows by default |
| `tail()` | Displays the last six rows by default |
| `str()` | Shows the structure and data types |
| `dim()` | Returns the number of rows and columns |
| `names()` | Displays column names |
| `summary()` | Provides summary statistics |

### 5.3 Change the Number of Rows Displayed

```r
head(
    gene_data,
    n = 3
)
```

This displays the first three rows.

### 5.4 Check Column Names

```r
colnames(gene_data)
```

### 5.5 Check the Number of Observations

```r
nrow(gene_data)
```

### 5.6 Check the Number of Variables

```r
ncol(gene_data)
```

---

## 6. Importing TSV Files

TSV files use tab characters as column separators.

R provides `read.delim()` for this format.

### 6.1 Import a TSV File

```r
metadata <- read.delim(
    "Biological_Data/sample_metadata.tsv"
)

print(metadata)
```

### 6.2 Alternative Using read.table()

```r
metadata <- read.table(
    "Biological_Data/sample_metadata.tsv",
    header = TRUE,
    sep = "\t"
)
```

Important arguments:

- `header = TRUE`: first row contains column names.
- `sep = "\t"`: columns are separated by tabs.

### 6.3 Read a Space-Separated File

```r
data <- read.table(
    "example.txt",
    header = TRUE,
    sep = ""
)
```

When `sep = ""`, R treats one or more spaces, tabs or other whitespace characters as separators.

Use this only when the file is genuinely whitespace-delimited.

---

## 7. Important Arguments for Importing Data

The `read.csv()` and `read.table()` functions provide several useful arguments.

### 7.1 Header

Specifies whether the first row contains column names.

```r
read.csv(
    "Biological_Data/gene_expression.csv",
    header = TRUE
)
```

### 7.2 Separator

Specifies the delimiter between columns.

```r
read.table(
    "Biological_Data/sample_metadata.tsv",
    sep = "\t",
    header = TRUE
)
```

### 7.3 Missing Values

Biological datasets may contain missing measurements.

R commonly recognises `NA` as a missing value.

If the file uses another missing-value symbol, specify it using `na.strings`.

```r
data <- read.csv(
    "example.csv",
    na.strings = c(
        "NA",
        "",
        "missing"
    )
)
```

### 7.4 Strings as Characters

For reliable character-column handling:

```r
data <- read.csv(
    "example.csv",
    stringsAsFactors = FALSE
)
```

In modern R versions, character columns are not converted to factors by default in `read.csv()`. Explicitly setting this argument can make the intended behaviour clear.

### 7.5 Select Specific Columns

```r
data <- read.csv(
    "example.csv",
    colClasses = c(
        "character",
        "numeric",
        "numeric"
    )
)
```

This specifies the expected data type of each column.

The number and order of entries must match the file's columns.

---

## 8. Importing Excel Files

Excel files commonly use `.xlsx` or `.xls` extensions.

R does not provide a built-in Excel import function. A commonly used package is `readxl`.

### 8.1 Install readxl

```r
install.packages("readxl")
```

### 8.2 Load the Package

```r
library(readxl)
```

### 8.3 Import an Excel File

```r
excel_data <- read_excel(
    "Biological_Data/experiment.xlsx"
)

print(excel_data)
```

### 8.4 Import a Specific Sheet

```r
excel_data <- read_excel(
    "Biological_Data/experiment.xlsx",
    sheet = 1
)
```

You can also use a sheet name:

```r
excel_data <- read_excel(
    "Biological_Data/experiment.xlsx",
    sheet = "Expression"
)
```

### 8.5 List Available Sheets

```r
excel_sheets(
    "Biological_Data/experiment.xlsx"
)
```

### 8.6 Import a Specific Range

```r
excel_data <- read_excel(
    "Biological_Data/experiment.xlsx",
    range = "A1:D10"
)
```

### 8.7 Important Considerations

Before importing an Excel dataset, check:

- Whether the correct sheet is selected.
- Whether column names are present.
- Whether merged cells affect the structure.
- Whether missing values are represented consistently.
- Whether numerical measurements have been stored as text.

---

## 9. Importing FASTA Files

FASTA is a text-based format used to store biological sequences.

It is commonly used for:

- DNA sequences.
- RNA sequences.
- Protein sequences.

### 9.1 Structure of a FASTA File

Example:

```text
>Sequence_1
ATGCGTACGTAGCTAG
>Sequence_2
ATGCCCGTTAGCTAA
>Sequence_3
ATGTTTACCGTAGGA
```

A FASTA record contains:

1. A header beginning with `>`.
2. A sequence on the following line or lines.

The header usually identifies the sequence.

### 9.2 Common FASTA Extensions

| Extension | Typical content |
|---|---|
| `.fa` | FASTA sequence |
| `.fasta` | FASTA sequence |
| `.fna` | Nucleotide sequence |
| `.faa` | Amino acid sequence |
| `.fas` | FASTA sequence |

### 9.3 Create a Practice FASTA File

```r
fasta_lines <- c(
    ">Gene_1",
    "ATGCGTACGTAGCTAG",
    ">Gene_2",
    "ATGCCCGTTAGCTAA",
    ">Gene_3",
    "ATGTTTACCGTAGGA"
)

writeLines(
    fasta_lines,
    "Biological_Data/genes.fasta"
)
```

### 9.4 Read a FASTA File as Text

```r
fasta_text <- readLines(
    "Biological_Data/genes.fasta"
)

print(fasta_text)
```

This reads the file as text lines. It does not yet create a structured sequence object.

### 9.5 Import FASTA Using Biostrings

`Biostrings` is a Bioconductor package for working with biological sequences.

Install it through Bioconductor:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("Biostrings")
```

Load the package:

```r
library(Biostrings)
```

Read DNA sequences:

```r
dna_sequences <- readDNAStringSet(
    "Biological_Data/genes.fasta"
)

print(dna_sequences)
```

For RNA sequences:

```r
rna_sequences <- readRNAStringSet(
    "example_rna.fasta"
)
```

For protein sequences:

```r
protein_sequences <- readAAStringSet(
    "example_proteins.fasta"
)
```

### 9.6 Inspect FASTA Sequences

```r
length(dna_sequences)

names(dna_sequences)

width(dna_sequences)
```

These functions provide:

- Number of sequences.
- Sequence identifiers.
- Sequence lengths.

### 9.7 Access an Individual Sequence

```r
dna_sequences[1]
```

Extract its sequence as a character string:

```r
as.character(
    dna_sequences[1]
)
```

### 9.8 Calculate GC Content

GC content represents the percentage of nucleotides that are guanine (G) or cytosine (C).

\[
GC\% =
\frac{G+C}{A+T+G+C}\times 100
\]

Using Biostrings:

```r
gc_counts <- letterFrequency(
    dna_sequences,
    letters = c("G", "C")
)

gc_percentage <- rowSums(gc_counts) /
    width(dna_sequences) * 100

print(gc_percentage)
```

This example assumes ordinary, unambiguous DNA sequences. If sequences contain ambiguous nucleotide symbols, decide how those symbols should be handled when calculating GC percentage.

---

## 10. Importing FASTQ Files

FASTQ is a common file format used to store high-throughput sequencing reads.

Unlike FASTA, FASTQ contains both:

- Nucleotide sequence.
- Quality scores for each nucleotide.

### 10.1 Structure of a FASTQ Record

A typical FASTQ record contains four lines:

```text
@Read_001
ATGCGTACGTAG
+
IIIIIIIIIIII
```

| Line | Description |
|---|---|
| 1 | Read identifier beginning with `@` |
| 2 | Nucleotide sequence |
| 3 | Separator beginning with `+` |
| 4 | Quality-score characters |

A FASTQ file contains many such records.

### 10.2 FASTA Versus FASTQ

| Feature | FASTA | FASTQ |
|---|---|---|
| Sequence identifier | Yes | Yes |
| Sequence | Yes | Yes |
| Per-base quality scores | No | Yes |
| Common application | Reference sequences | Sequencing reads |

### 10.3 FASTQ Quality Scores

Sequencing platforms encode per-base quality information as characters.

These values are commonly interpreted using Phred quality scores.

\[
Q = -10\log_{10}(P)
\]

Where \(P\) is the probability of an incorrect base call.

| Phred score | Approximate error probability |
|---|---:|
| Q10 | 1 in 10 |
| Q20 | 1 in 100 |
| Q30 | 1 in 1,000 |
| Q40 | 1 in 10,000 |

Higher Phred scores indicate greater base-call quality.

### 10.4 Import FASTQ Using ShortRead

`ShortRead` is a Bioconductor package for reading and analysing short sequencing reads.

Install:

```r
BiocManager::install("ShortRead")
```

Load:

```r
library(ShortRead)
```

Read a FASTQ file:

```r
fastq_data <- readFastq(
    "sample.fastq"
)
```

### 10.5 Inspect FASTQ Data

```r
fastq_data
```

Extract read sequences:

```r
sread(fastq_data)
```

Extract read quality information:

```r
quality(fastq_data)
```

Extract read identifiers:

```r
id(fastq_data)
```

Count the number of reads:

```r
length(fastq_data)
```

### 10.6 Read Compressed FASTQ Files

Sequencing data are frequently compressed using gzip.

For example:

```text
sample.fastq.gz
```

ShortRead can read supported compressed FASTQ files:

```r
fastq_data <- readFastq(
    "sample.fastq.gz"
)
```

### 10.7 Important FASTQ Considerations

FASTQ files can be extremely large.

For routine sequencing quality control, dedicated command-line tools such as FastQC are commonly used.

R can be useful for custom downstream processing, but importing an entire large FASTQ file into memory may be inefficient.

---

## 11. Understanding GFF and GTF Files

Genome annotation files describe the locations and features of genes and other genomic elements.

They are commonly used in RNA-seq, genome annotation and variant analysis.

### 11.1 GFF Format

GFF stands for General Feature Format.

GFF3 contains nine tab-separated columns.

| Column | Description |
|---|---|
| 1 | Sequence or chromosome |
| 2 | Source |
| 3 | Feature type |
| 4 | Start position |
| 5 | End position |
| 6 | Score |
| 7 | Strand |
| 8 | Phase |
| 9 | Attributes |

Example:

```text
chr1	Ensembl	gene	1000	5000	.	+	.	ID=gene1;Name=LAMA3
```

### 11.2 GTF Format

GTF stands for Gene Transfer Format.

It also uses nine tab-separated columns.

It commonly stores:

- Gene identifiers.
- Transcript identifiers.
- Exon locations.
- Gene names.
- Feature types.

Example:

```text
chr1	ENSEMBL	exon	1000	1200	.	+	.	gene_id "ENSG000001"; transcript_id "ENST000001";
```

### 11.3 GFF Versus GTF

Both formats describe genomic features, but their attribute conventions differ.

GFF3 commonly uses key-value attributes separated by semicolons.

GTF commonly uses quoted attributes such as `gene_id` and `transcript_id`.

Always check which format your downstream software expects.

### 11.4 Import a GTF File

The `rtracklayer` package provides functions for importing and exporting genomic annotation files.

Install:

```r
BiocManager::install("rtracklayer")
```

Load:

```r
library(rtracklayer)
```

Import:

```r
gtf_data <- import(
    "annotation.gtf"
)

print(gtf_data)
```

### 11.5 Inspect Annotation Data

```r
seqnames(gtf_data)

ranges(gtf_data)

strand(gtf_data)

mcols(gtf_data)
```

These functions inspect:

- Chromosome or sequence names.
- Genomic coordinates.
- Strand information.
- Feature metadata.

---

## 12. Working with Compressed Files

Large bioinformatics files are often compressed to save storage space and reduce transfer time.

Common compressed formats include:

| Extension | Description |
|---|---|
| `.gz` | Gzip-compressed file |
| `.zip` | ZIP archive |
| `.bz2` | Bzip2-compressed file |
| `.tar.gz` | Compressed TAR archive |

### 12.1 Read a Gzip-Compressed CSV

R can read supported compressed files directly.

```r
data <- read.csv(
    gzfile("gene_expression.csv.gz")
)
```

### 12.2 Read a Gzip-Compressed TSV

```r
data <- read.delim(
    gzfile("gene_counts.tsv.gz")
)
```

### 12.3 Write a Gzip-Compressed CSV

```r
con <- gzfile(
    "gene_expression.csv.gz",
    open = "wt"
)

write.csv(
    gene_expression,
    con,
    row.names = FALSE
)

close(con)
```

The connection should be closed after writing.

---

## 13. Importing Large Biological Datasets

Large datasets may contain millions of rows or many thousands of columns.

Standard import functions can become slow or consume substantial memory.

### 13.1 Use data.table

The `data.table` package provides efficient functions for reading and processing large tabular datasets.

Install:

```r
install.packages("data.table")
```

Load:

```r
library(data.table)
```

### 13.2 Import a CSV File

```r
large_data <- fread(
    "large_dataset.csv"
)
```

### 13.3 Import a TSV File

```r
large_data <- fread(
    "large_dataset.tsv",
    sep = "\t"
)
```

### 13.4 Inspect the Dataset

```r
dim(large_data)

names(large_data)

head(large_data)
```

### 13.5 Why Use fread()?

`fread()` is designed for fast import of large delimited text files.

It can automatically detect many common file characteristics, including separators and column types.

Always inspect the imported result to confirm that the data were interpreted correctly.

---

## 14. Exporting Data from R

After processing a biological dataset, it is often necessary to save the results.

### 14.1 Export a CSV File

```r
write.csv(
    gene_expression,
    "Biological_Data/processed_expression.csv",
    row.names = FALSE
)
```

### 14.2 Export a TSV File

```r
write.table(
    gene_expression,
    "Biological_Data/processed_expression.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
```

### 14.3 Export a TXT File

```r
write.table(
    gene_expression,
    "Biological_Data/processed_expression.txt",
    sep = "\t",
    row.names = FALSE
)
```

### 14.4 Export an Excel File

The `writexl` package can write Excel files.

Install:

```r
install.packages("writexl")
```

Load:

```r
library(writexl)
```

Export:

```r
write_xlsx(
    gene_expression,
    "Biological_Data/processed_expression.xlsx"
)
```

### 14.5 Export Multiple Excel Sheets

```r
write_xlsx(
    list(
        Expression = gene_expression,
        Metadata = sample_metadata
    ),
    "Biological_Data/analysis_results.xlsx"
)
```

This creates one Excel workbook containing two worksheets.

---

## 15. Saving R Objects

R provides functions for saving objects in formats that preserve their structure.

### 15.1 Save a Single Object Using RDS

```r
saveRDS(
    gene_expression,
    "Biological_Data/gene_expression.rds"
)
```

Read the object later:

```r
gene_expression_copy <- readRDS(
    "Biological_Data/gene_expression.rds"
)
```

### 15.2 Save Multiple Objects Using RData

```r
save(
    gene_expression,
    sample_metadata,
    file = "Biological_Data/biological_data.RData"
)
```

Load the saved objects:

```r
load(
    "Biological_Data/biological_data.RData"
)
```

### 15.3 RDS Versus RData

| Feature | RDS | RData |
|---|---|---|
| Saves | One R object | One or more R objects |
| Loading | Returns the object | Restores objects into the environment |
| Function | `saveRDS()` | `save()` |
| Reading | `readRDS()` | `load()` |

Use RDS when you want to save and explicitly retrieve one object.

Use RData when you want to save multiple objects together.

---

## 16. Working with File Paths

Correct file paths are essential when importing biological data.

### 16.1 Absolute Paths

An absolute path specifies the complete location of a file.

Example:

```r
data <- read.csv(
    "/home/bhavani/Biological_Data/gene_expression.csv"
)
```

### 16.2 Relative Paths

A relative path specifies the file location in relation to the current working directory.

```r
data <- read.csv(
    "Biological_Data/gene_expression.csv"
)
```

### 16.3 Check the Current Working Directory

```r
getwd()
```

### 16.4 Change the Working Directory

```r
setwd(
    "/home/bhavani"
)
```

Use a directory that actually exists on your system.

### 16.5 List Files in a Directory

```r
list.files()
```

List files in a specific directory:

```r
list.files(
    "Biological_Data"
)
```

### 16.6 Check Whether a File Exists

```r
file.exists(
    "Biological_Data/gene_expression.csv"
)
```

Expected output:

```text
TRUE
```

If the file cannot be found, check the working directory, file name, extension and path.

---

## 17. Practical Exercise: Import, Inspect and Export Biological Data

This exercise combines the main skills covered in this chapter.

### Step 1: Create a Gene-Expression Dataset

```r
gene_expression <- data.frame(
    Gene = c(
        "LAMA3",
        "MKI67",
        "SOX2",
        "NANOG",
        "POU5F1"
    ),
    Control = c(
        100, 80, 60, 75, 90
    ),
    Treated = c(
        150, 120, 90, 110, 130
    )
)
```

### Step 2: Create a Directory

```r
dir.create(
    "Bioinformatics_Practice",
    showWarnings = FALSE
)
```

### Step 3: Export the Dataset

```r
write.csv(
    gene_expression,
    "Bioinformatics_Practice/expression.csv",
    row.names = FALSE
)
```

### Step 4: Import the Dataset

```r
imported_data <- read.csv(
    "Bioinformatics_Practice/expression.csv"
)
```

### Step 5: Inspect the Dataset

```r
head(imported_data)

str(imported_data)

dim(imported_data)

summary(imported_data)
```

### Step 6: Calculate the Difference Between Groups

```r
imported_data$Difference <-
    imported_data$Treated -
    imported_data$Control

print(imported_data)
```

### Step 7: Export the Processed Dataset

```r
write.csv(
    imported_data,
    "Bioinformatics_Practice/processed_expression.csv",
    row.names = FALSE
)
```

### Step 8: Save the R Object

```r
saveRDS(
    imported_data,
    "Bioinformatics_Practice/processed_expression.rds"
)
```

### Step 9: Read the Saved Object

```r
final_data <- readRDS(
    "Bioinformatics_Practice/processed_expression.rds"
)

print(final_data)
```

The exercise demonstrates a basic data-management workflow:

1. Create a dataset.
2. Export it.
3. Import it.
4. Inspect it.
5. Process it.
6. Export the processed results.
7. Save the R object for future analysis.

---

## 18. Common Errors and Troubleshooting

### 18.1 Cannot Open the File

Possible error:

```text
cannot open file: No such file or directory
```

Possible causes:

- Incorrect working directory.
- Incorrect file name.
- Incorrect file extension.
- Incorrect folder name.
- File has not been downloaded.

Check:

```r
getwd()

list.files()

file.exists(
    "Biological_Data/gene_expression.csv"
)
```

### 18.2 Incorrect Column Separation

If all values appear in one column, the separator may be incorrect.

For a TSV file:

```r
read.table(
    "sample_metadata.tsv",
    sep = "\t",
    header = TRUE
)
```

For a CSV file:

```r
read.csv(
    "gene_expression.csv"
)
```

### 18.3 Numbers Imported as Characters

Check:

```r
str(data)
```

Convert a column only after confirming that its values represent numbers.

```r
data$Expression <- as.numeric(
    data$Expression
)
```

Non-numeric text may become `NA` during conversion.

### 18.4 Unexpected Column Names

Inspect:

```r
names(data)
```

If the first row was imported as data rather than column names, check the `header` argument.

### 18.5 Missing Values After Import

Inspect:

```r
is.na(data)

colSums(is.na(data))
```

Check the original file to understand why values are missing.

### 18.6 FASTQ Import Uses Too Much Memory

Large FASTQ files can exceed available memory.

Consider:

- Using FastQC for initial quality control.
- Processing data in smaller chunks where supported.
- Using command-line tools for large-scale sequencing workflows.
- Avoiding unnecessary copies of large objects.

### 18.7 Package Not Found

Install the required package before loading it.

For CRAN packages:

```r
install.packages("readxl")
```

For Bioconductor packages:

```r
BiocManager::install("Biostrings")
```

---

## 19. Best Practices for Biological Data Management

1. Inspect files before importing them.
2. Confirm the delimiter and file structure.
3. Keep raw data unchanged.
4. Save processed data separately from original data.
5. Use clear and descriptive file names.
6. Keep sample identifiers consistent across datasets.
7. Check data types after importing.
8. Inspect missing values.
9. Preserve gene identifiers and sequence identifiers.
10. Avoid accidentally converting identifiers into numerical values.
11. Use suitable packages for specialised biological formats.
12. Consider memory requirements when importing large sequencing files.
13. Document data sources and genome assembly versions where relevant.
14. Record the software and package versions used.
15. Keep file paths reproducible wherever possible.

---

## 20. Key Takeaways

- Biological research uses many different file formats.
- CSV and TSV files are common for tabular datasets.
- Excel files can be imported using `readxl`.
- FASTA stores biological sequences.
- FASTQ stores sequences and per-base quality information.
- Biostrings provides tools for sequence analysis.
- ShortRead supports sequencing-read processing.
- GFF and GTF files contain genomic feature annotations.
- `rtracklayer` can import genome annotation files.
- `fread()` is useful for importing large tabular datasets.
- `write.csv()` and `write.table()` export processed data.
- `saveRDS()` and `save()` preserve R objects.
- Correct file paths are essential for reproducible workflows.
- Always inspect imported data before starting downstream analysis.

---

## 21. References and Further Reading

1. R Data Import/Export Manual: https://cran.r-project.org/doc/manuals/r-release/R-data.html
2. readxl Documentation: https://readxl.tidyverse.org/
3. Bioconductor: https://bioconductor.org/
4. Biostrings Documentation: https://bioconductor.org/packages/Biostrings/
5. ShortRead Documentation: https://bioconductor.org/packages/ShortRead/
6. rtracklayer Documentation: https://bioconductor.org/packages/rtracklayer/
7. data.table Documentation: https://rdatatable.gitlab.io/data.table/
8. FASTA Format: https://www.ncbi.nlm.nih.gov/genbank/fastaformat/
9. SAM/BAM and related format specifications: https://samtools.github.io/hts-specs/
