
# 08. RNA-seq Count Matrix Preparation and Sample Metadata

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the structure and purpose of a gene-level count matrix.
- Import featureCounts output into R.
- Remove unnecessary annotation columns while retaining gene identifiers.
- Prepare raw count matrices for downstream analysis.
- Create and organise sample metadata.
- Match sample names between count data and metadata.
- Check for missing values, duplicate genes and invalid count values.
- Understand how experimental design is represented in sample metadata.
- Save analysis-ready count matrices and metadata files.
- Prepare the input required for DESeq2 differential expression analysis.

---

## 2. Why prepare a count matrix?

In the previous chapter, we used featureCounts and HTSeq to assign aligned RNA-seq reads to genes.

The output from featureCounts contains gene identifiers, annotation information and read counts for each sample.

However, the complete featureCounts output is not yet the final input format we want for downstream statistical analysis.

We need to:

1. Import the quantification output.
2. Extract the gene identifiers.
3. Retain the sample count columns.
4. Check the count values.
5. Create a separate sample metadata table.
6. Match sample names between the two files.
7. Save the final count matrix and metadata.

The resulting files will be used in differential expression analysis.

### Overall workflow

```text
featureCounts output
        |
        v
Import count table into R
        |
        v
Extract gene identifiers
        |
        v
Remove annotation columns
        |
        v
Create raw count matrix
        |
        v
Check count values and gene IDs
        |
        v
Prepare sample metadata
        |
        v
Match samples and metadata
        |
        v
Save analysis-ready files
        |
        v
Differential expression analysis
```

---

## 3. Understanding the featureCounts output

A featureCounts output file generally contains the following columns:

```text
Geneid
Chr
Start
End
Strand
Length
Control_1.bam
Control_2.bam
Treated_1.bam
Treated_2.bam
```

The first six columns describe the genomic features.

The remaining columns contain the read or fragment counts for each sample.

Example:

| Geneid | Chr | Start | End | Strand | Length | Control_1 | Control_2 | Treated_1 | Treated_2 |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|
| ENSG00000141510 | chr17 | 7668402 | 7687550 | - | 19149 | 120 | 135 | 250 | 265 |
| ENSG00000146648 | chr7 | 55019017 | 55211628 | + | 192612 | 450 | 420 | 380 | 395 |
| ENSG00000171862 | chr10 | 87863113 | 87971930 | - | 108818 | 80 | 95 | 170 | 185 |

The numbers are illustrative.

### Which columns do we need?

For standard gene-level differential expression analysis, we need:

- Gene identifiers.
- Raw counts for every sample.

We do not need chromosome, start, end, strand or gene length as columns in the numerical count matrix.

These annotation details can be retained separately if required.

---

## 4. Why use raw counts?

Raw counts represent the number of reads or fragments assigned to each gene.

For example:

| Gene | Control_1 | Control_2 | Treated_1 | Treated_2 |
|---|---:|---:|---:|---:|
| Gene_A | 100 | 120 | 250 | 270 |
| Gene_B | 500 | 480 | 300 | 320 |
| Gene_C | 50 | 45 | 100 | 110 |

These are raw count values.

For DESeq2, the input should be an unnormalised matrix of non-negative integer counts.

Do not provide the following as a substitute for raw counts:

- TPM.
- FPKM.
- RPKM.
- CPM.
- Log-transformed expression values.
- Z-score-transformed values.

DESeq2 performs its own library-size normalisation as part of its statistical workflow.

**Important:** Keep the original raw count values unchanged. Do not manually divide the counts by library size before importing them into DESeq2.

---

## 5. Understanding sample metadata

A count matrix contains gene counts, but it does not fully describe the biological experiment.

We also need information about the samples.

This information is stored in a separate table called **sample metadata**.

Sample metadata describes the experimental characteristics of each sample.

It may include:

- Sample name.
- Experimental condition.
- Treatment.
- Genotype.
- Tissue.
- Biological replicate.
- Time point.
- Batch.
- Sex.
- Other experimental variables.

### Example sample metadata

| Sample | Condition | Genotype | Tissue |
|---|---|---|---|
| Control_1 | Control | WT | Liver |
| Control_2 | Control | WT | Liver |
| Treated_1 | Treated | WT | Liver |
| Treated_2 | Treated | WT | Liver |

The sample metadata allows us to identify which samples belong to which experimental groups.

### Why is metadata important?

Imagine that we have eight RNA-seq samples:

- Four control samples.
- Four treated samples.

Without metadata, the count matrix only tells us the number of reads assigned to each gene.

It does not tell the statistical analysis which samples are controls and which are treated.

The metadata provides this information.

It is also important for accounting for experimental variables such as batch, genotype and tissue type.

---

## 6. Organising the project files

A practical directory structure:

```text
Bulk_RNA_Seq/
│
├── data/
│   ├── bam/
│   ├── annotation/
│   └── metadata/
│       └── sample_metadata.csv
│
├── results/
│   ├── gene_counts/
│   │   ├── all_samples_counts.txt
│   │   └── all_samples_counts.txt.summary
│   │
│   └── prepared_data/
│       ├── raw_gene_count_matrix.csv
│       └── sample_metadata.csv
│
└── scripts/
    └── prepare_count_matrix.R
```

Create the required directories:

```bash
mkdir -p data/metadata
mkdir -p results/prepared_data
mkdir -p scripts
```

The directory structure keeps raw data, metadata, analysis outputs and scripts separate.

---

## 7. Preparing the sample metadata file

Before importing data into R, prepare a sample metadata CSV file.

Create a file named:

```text
sample_metadata.csv
```

Example:

```csv
Sample,Condition
Control_1,Control
Control_2,Control
Treated_1,Treated
Treated_2,Treated
```

For a more detailed experiment:

```csv
Sample,Condition,Genotype,Tissue,Batch
Control_1,Control,WT,Liver,Batch1
Control_2,Control,WT,Liver,Batch1
Treated_1,Treated,WT,Liver,Batch2
Treated_2,Treated,WT,Liver,Batch2
```

Save the file in:

```text
data/metadata/sample_metadata.csv
```

### Important metadata rules

- Every sample must have a unique sample name.
- Sample names must match the count matrix column names.
- Do not use different spellings for the same condition.
- Avoid missing condition labels.
- Use consistent labels such as `Control` and `Treated`.
- Record biological replicates correctly.
- Record batch information when relevant.
- Do not confuse biological replicates with technical replicates.

### Biological versus technical replicates

**Biological replicates** are independent biological samples representing the same experimental condition.

For example:

```text
Control_1
Control_2
Control_3
```

These may represent three independent biological samples.

**Technical replicates** are repeated measurements of the same biological material.

Technical replicates should not automatically be treated as independent biological replicates.

The experimental design must be considered before combining or analysing technical replicates.

---

## 8. Importing featureCounts output into R

Open RStudio and create a new R script:

```text
prepare_count_matrix.R
```

Set the working directory to your project directory.

For example:

```r
setwd("~/Embryo_RNAseq")
```

Check the current working directory:

```r
getwd()
```

### Step 1: Import the featureCounts file

featureCounts produces a tab-separated output file.

Use `read.delim()` to import it.

```r
featurecounts <- read.delim(
    "results/gene_counts/all_samples_counts.txt",
    header = TRUE,
    check.names = FALSE
)
```

### Understanding the parameters

| Parameter | Function |
|---|---|
| `read.delim()` | Reads tab-separated data |
| `header = TRUE` | Uses the first row as column names |
| `check.names = FALSE` | Preserves original column names |

### Step 2: Inspect the imported data

Display the first few rows:

```r
head(featurecounts)
```

Display the column names:

```r
colnames(featurecounts)
```

Display the dimensions:

```r
dim(featurecounts)
```

Display the structure:

```r
str(featurecounts)
```

The `dim()` function returns:

```text
Number of rows × Number of columns
```

For example:

```text
20000 10
```

This means the table contains 20,000 rows and 10 columns.

---

## 9. Extracting gene identifiers and count columns

The featureCounts output contains six annotation columns before the sample counts.

We need to extract:

- `Geneid`
- All sample count columns.

### Step 1: Extract gene identifiers

```r
gene_ids <- featurecounts$Geneid
```

Check the first few gene identifiers:

```r
head(gene_ids)
```

### Step 2: Extract the sample count columns

```r
counts <- featurecounts[, 7:ncol(featurecounts)]
```

This selects columns from column 7 to the last column.

### Step 3: Inspect the count matrix

```r
head(counts)
```

Check its dimensions:

```r
dim(counts)
```

Check the sample names:

```r
colnames(counts)
```

### Step 4: Assign gene identifiers as row names

```r
rownames(counts) <- gene_ids
```

Check the result:

```r
head(counts)
```

The gene identifiers should now appear as row names.

### Important

The example assumes that the featureCounts output has six annotation columns.

If your file has a different structure, inspect the column names and select the correct sample columns rather than assuming that every count table has the same number of annotation columns.

---

## 10. Checking the count matrix

Before downstream analysis, inspect the count matrix carefully.

### 10.1 Check the dimensions

```r
dim(counts)
```

### 10.2 Check the first few rows

```r
head(counts)
```

### 10.3 Check the sample names

```r
colnames(counts)
```

### 10.4 Check the gene identifiers

```r
head(rownames(counts))
```

### 10.5 Check the data type

```r
class(counts)
```

### 10.6 Check whether values are numeric

```r
sapply(counts, class)
```

The sample columns should contain numerical count values.

### 10.7 Check for missing values

```r
sum(is.na(counts))
```

Expected result:

```text
0
```

A count matrix should not contain missing count values.

### 10.8 Check for negative values

```r
any(counts < 0)
```

Expected result:

```text
FALSE
```

Raw read counts cannot be negative.

### 10.9 Check for non-integer values

```r
any(as.matrix(counts) %% 1 != 0)
```

Expected result:

```text
FALSE
```

For standard featureCounts output, the gene counts should be integers.

---

## 11. Checking duplicate gene identifiers

Gene identifiers should be examined before using them as row names.

Check for duplicates:

```r
sum(duplicated(gene_ids))
```

Check the duplicated identifiers:

```r
gene_ids[duplicated(gene_ids)]
```

### Why can duplicate identifiers be a problem?

A count matrix should have one row per gene.

If the same gene identifier appears more than once, downstream analysis may interpret the rows as separate features.

This can lead to incorrect or confusing results.

### Important

Do not automatically remove duplicate rows.

First investigate why duplicates are present.

Possible reasons include:

- Annotation inconsistencies.
- Different feature definitions.
- Repeated gene identifiers in the input.
- Incorrect grouping during quantification.

If duplicate gene rows genuinely represent the same gene and the counting strategy supports combining them, counts may need to be aggregated carefully.

Do not combine rows based only on similar gene names.

Use stable gene identifiers and verify the annotation.

---

## 12. Cleaning sample column names

The sample columns may contain BAM filenames.

For example:

```text
Control_1.bam
Control_2.bam
Treated_1.bam
Treated_2.bam
```

It may be useful to remove the `.bam` extension.

```r
colnames(counts) <- sub(
    "\\.bam$",
    "",
    colnames(counts)
)
```

Check the new names:

```r
colnames(counts)
```

Expected output:

```text
Control_1
Control_2
Treated_1
Treated_2
```

### Important

Do not change sample names without making the same changes in the metadata.

The names must match exactly.

---

## 13. Importing sample metadata into R

Import the metadata file:

```r
metadata <- read.csv(
    "data/metadata/sample_metadata.csv",
    header = TRUE,
    stringsAsFactors = FALSE
)
```

Inspect the metadata:

```r
head(metadata)
```

Check the structure:

```r
str(metadata)
```

Check the column names:

```r
colnames(metadata)
```

Check the number of samples:

```r
nrow(metadata)
```

The number of metadata rows should equal the number of count matrix columns.

---

## 14. Assigning sample names as row names

The first column of the metadata contains the sample names.

Set these as row names:

```r
rownames(metadata) <- metadata$Sample
```

Remove the redundant `Sample` column:

```r
metadata$Sample <- NULL
```

Inspect the metadata:

```r
metadata
```

Example:

```text
          Condition
Control_1 Control
Control_2 Control
Treated_1 Treated
Treated_2 Treated
```

The sample names are now the row names of the metadata table.

---

## 15. Matching count matrix and metadata

This is one of the most important steps before differential expression analysis.

The columns of the count matrix must correspond to the rows of the metadata.

For example:

Count matrix:

```text
Control_1
Control_2
Treated_1
Treated_2
```

Metadata:

```text
Control_1
Control_2
Treated_1
Treated_2
```

The sample names must match exactly and must be in the same order.

### Step 1: Compare sample names

```r
colnames(counts)
```

```r
rownames(metadata)
```

### Step 2: Check whether all samples are present

```r
all(colnames(counts) %in% rownames(metadata))
```

Expected result:

```text
TRUE
```

Check the reverse:

```r
all(rownames(metadata) %in% colnames(counts))
```

Expected result:

```text
TRUE
```

### Step 3: Check whether the order is identical

```r
all(colnames(counts) == rownames(metadata))
```

Expected result:

```text
TRUE
```

If the result is `FALSE`, the samples may be in a different order.

### Step 4: Reorder metadata

Use the count matrix column order to arrange the metadata:

```r
metadata <- metadata[colnames(counts), , drop = FALSE]
```

Check again:

```r
all(colnames(counts) == rownames(metadata))
```

Expected result:

```text
TRUE
```

### Why is this important?

Statistical software does not automatically know which metadata row belongs to which count matrix column.

Incorrect sample matching can result in an invalid analysis or incorrect biological interpretation.

Always check sample order explicitly.

---

## 16. Checking the experimental conditions

Convert the experimental condition into a factor.

```r
metadata$Condition <- factor(metadata$Condition)
```

Inspect the factor levels:

```r
levels(metadata$Condition)
```

Count the number of samples in each condition:

```r
table(metadata$Condition)
```

Example:

```text
Control Treated
      2       2
```

This confirms that there are two samples in each group.

### Setting the reference condition

For a control-versus-treated experiment, it is often useful to set Control as the reference level.

```r
metadata$Condition <- relevel(
    metadata$Condition,
    ref = "Control"
)
```

Check the levels:

```r
levels(metadata$Condition)
```

Expected order:

```text
Control
Treated
```

The reference level influences the direction of the comparison in downstream statistical analysis.

For example, the comparison can be interpreted as:

```text
Treated versus Control
```

---

## 17. Understanding experimental design in metadata

Experimental design determines which biological comparisons can be made.

A simple experiment may contain:

```text
Control
Treated
```

The design can be represented as:

```text
~ Condition
```

A more complex experiment may include treatment and batch:

```text
~ Batch + Condition
```

A genotype experiment may include:

```text
~ Genotype
```

A time-course experiment may include:

```text
~ Time
```

### Example: treatment and batch

| Sample | Condition | Batch |
|---|---|---|
| Control_1 | Control | Batch1 |
| Control_2 | Control | Batch2 |
| Treated_1 | Treated | Batch1 |
| Treated_2 | Treated | Batch2 |

The metadata allows us to account for batch effects in a statistical model when the experimental design supports it.

### Important design consideration

Batch and condition must not be completely confounded.

For example:

| Sample | Condition | Batch |
|---|---|---|
| Control_1 | Control | Batch1 |
| Control_2 | Control | Batch1 |
| Treated_1 | Treated | Batch2 |
| Treated_2 | Treated | Batch2 |

Here, all control samples are in Batch1 and all treated samples are in Batch2.

It is impossible to distinguish the treatment effect from the batch effect using this design alone.

Whenever possible, distribute experimental conditions across batches.

---

## 18. Preparing a clean raw count matrix

After completing the checks, ensure that the count matrix contains only gene identifiers and sample counts.

Convert the count data into a matrix:

```r
count_matrix <- as.matrix(counts)
```

Check the matrix:

```r
head(count_matrix)
```

Check its data type:

```r
class(count_matrix)
```

Check the sample names:

```r
colnames(count_matrix)
```

Check the gene identifiers:

```r
rownames(count_matrix)
```

Check that all values are integers:

```r
all(count_matrix %% 1 == 0)
```

Check that all values are non-negative:

```r
all(count_matrix >= 0)
```

The matrix is now organised for downstream analysis, provided all other checks have passed.

---

## 19. Complete R script for count matrix preparation

The following script combines the main steps from this chapter.

Save it as:

```text
scripts/prepare_count_matrix.R
```

```r
# --------------------------------------------------
# RNA-seq Count Matrix Preparation
# --------------------------------------------------

# 1. Set working directory

setwd("~/Embryo_RNAseq")


# 2. Import featureCounts output

featurecounts <- read.delim(
    "results/gene_counts/all_samples_counts.txt",
    header = TRUE,
    check.names = FALSE
)


# 3. Inspect featureCounts output

head(featurecounts)

dim(featurecounts)

colnames(featurecounts)


# 4. Extract gene identifiers

gene_ids <- featurecounts$Geneid


# 5. Extract sample count columns

counts <- featurecounts[, 7:ncol(featurecounts)]


# 6. Assign gene identifiers as row names

rownames(counts) <- gene_ids


# 7. Clean sample names

colnames(counts) <- sub(
    "\\.bam$",
    "",
    colnames(counts)
)


# 8. Convert to a numerical matrix

count_matrix <- as.matrix(counts)


# 9. Check count matrix

dim(count_matrix)

head(count_matrix)

sum(is.na(count_matrix))

any(count_matrix < 0)

any(count_matrix %% 1 != 0)

sum(duplicated(rownames(count_matrix)))


# 10. Import sample metadata

metadata <- read.csv(
    "data/metadata/sample_metadata.csv",
    header = TRUE,
    stringsAsFactors = FALSE
)


# 11. Assign sample names as row names

rownames(metadata) <- metadata$Sample

metadata$Sample <- NULL


# 12. Convert condition to a factor

metadata$Condition <- factor(metadata$Condition)


# 13. Set Control as the reference condition

metadata$Condition <- relevel(
    metadata$Condition,
    ref = "Control"
)


# 14. Match metadata to count matrix

metadata <- metadata[colnames(count_matrix), , drop = FALSE]


# 15. Confirm sample matching

all(colnames(count_matrix) == rownames(metadata))


# 16. Inspect experimental groups

table(metadata$Condition)


# 17. Save prepared count matrix

write.csv(
    count_matrix,
    "results/prepared_data/raw_gene_count_matrix.csv"
)


# 18. Save sample metadata

write.csv(
    metadata,
    "results/prepared_data/sample_metadata.csv"
)


# --------------------------------------------------
# End of script
# --------------------------------------------------
```

### Important notes about the script

- The script assumes that the featureCounts file has six annotation columns.
- The sample metadata must contain a column named `Sample` and a condition column named `Condition`.
- The example assumes that `Control` is one of the condition labels.
- The script assumes that the count matrix and metadata contain the same sample names.
- Do not proceed if the sample matching check returns `FALSE`.
- Investigate duplicate gene identifiers rather than automatically removing them.
- The script saves the raw counts without applying normalisation.

---

## 20. Saving the prepared files

The prepared files should be saved separately from the original featureCounts output.

### Raw count matrix

```text
results/prepared_data/raw_gene_count_matrix.csv
```

### Sample metadata

```text
results/prepared_data/sample_metadata.csv
```

These files can be imported into the next analysis stage.

### Why keep the original files?

Keep the original featureCounts output because it contains:

- Original gene identifiers.
- Genomic coordinates.
- Feature lengths.
- Original sample count columns.
- Assignment information in the summary file.

The prepared count matrix is a downstream working file, not a replacement for the original output.

---

## 21. Common problems and troubleshooting

### Problem 1: Sample names do not match

Possible cause:

- `.bam` extensions are present in one file but not the other.
- Sample names have different spellings.
- Extra spaces are present.
- Samples are missing from the metadata.

Check:

```r
colnames(count_matrix)

rownames(metadata)
```

Identify missing metadata samples:

```r
setdiff(
    colnames(count_matrix),
    rownames(metadata)
)
```

Identify metadata samples without count columns:

```r
setdiff(
    rownames(metadata),
    colnames(count_matrix)
)
```

Resolve these differences before continuing.

### Problem 2: Count matrix contains missing values

Check:

```r
sum(is.na(count_matrix))
```

Investigate the source file and import process.

Do not automatically replace missing values with zero.

A missing value is not necessarily the same as a gene with zero assigned reads.

### Problem 3: Count values are not integers

Check:

```r
any(count_matrix %% 1 != 0)
```

Possible causes:

- Normalised expression values were imported instead of raw counts.
- The wrong output file was selected.
- The data were transformed before importing.

For standard DESeq2 analysis, use the original unnormalised integer count data.

### Problem 4: Duplicate gene identifiers

Check:

```r
sum(duplicated(rownames(count_matrix)))
```

Investigate the annotation and counting output.

Do not delete duplicates without understanding their origin.

### Problem 5: Metadata rows are in a different order

Reorder the metadata:

```r
metadata <- metadata[colnames(count_matrix), , drop = FALSE]
```

Confirm:

```r
all(colnames(count_matrix) == rownames(metadata))
```

### Problem 6: Condition labels are inconsistent

For example:

```text
Control
control
CTRL
Treated
treated
```

These labels may be interpreted as different groups.

Standardise the labels before converting the column to a factor.

### Problem 7: The number of samples differs

Check:

```r
ncol(count_matrix)

nrow(metadata)
```

Investigate missing or extra samples.

Do not simply remove samples to make the dimensions match.

---

## 22. Best practices

- Keep raw count data unchanged.
- Keep annotation information separate from numerical count data.
- Use stable gene identifiers.
- Check for duplicate gene identifiers.
- Keep sample names consistent across all files.
- Match metadata rows to count matrix columns explicitly.
- Record all experimental conditions.
- Include batch information when relevant.
- Distinguish biological replicates from technical replicates.
- Check missing and invalid values.
- Avoid using TPM, FPKM or CPM as DESeq2 raw count input.
- Save scripts used to prepare the data.
- Preserve the original featureCounts output and summary files.

---

## 23. Chapter summary

In this chapter, we covered:

- The structure of a featureCounts output file.
- The purpose of a gene-level raw count matrix.
- Why raw counts are required for standard DESeq2 analysis.
- How to import featureCounts output into R.
- How to extract gene identifiers and sample counts.
- How to inspect and validate the count matrix.
- How to identify duplicate gene identifiers.
- How to prepare sample metadata.
- How to match count matrix columns with metadata rows.
- How to represent experimental conditions and batches.
- How to save analysis-ready count and metadata files.

The main outcome is a validated raw gene-count matrix and a corresponding sample metadata table.

These are the two essential inputs for the next stage of bulk RNA-seq analysis.

---

## 24. References and documentation

1. DESeq2 — Bioconductor official vignette:
   https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html

2. DESeq2 — Bioconductor package documentation:
   https://bioconductor.org/packages/DESeq2/

3. Subread — featureCounts documentation:
   https://subread.sourceforge.net/featureCounts.html

4. R documentation — Reading tabular data:
   https://stat.ethz.ch/R-manual/R-devel/library/utils/html/read.table.html

5. R documentation — Factors:
   https://stat.ethz.ch/R-manual/R-devel/library/base/html/factor.html

---

**End of Chapter 08**
