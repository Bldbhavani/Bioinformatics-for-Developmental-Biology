
# 04. Differential Exon Usage Using DEXSeq

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain differential exon usage and its biological significance.
- Understand how DEXSeq identifies changes in exon usage.
- Distinguish differential exon usage from differential gene expression.
- Understand the role of exon-counting bins.
- Prepare a flattened annotation file for DEXSeq.
- Generate exon-level count files from RNA-seq alignment data.
- Create a DEXSeqDataSet object in R.
- Perform normalisation and dispersion estimation.
- Test for differential exon usage.
- Interpret adjusted p-values and exon usage fold changes.
- Visualise significant exon usage patterns.
- Export and interpret DEXSeq results.

---

## 2. What is differential exon usage?

A gene may contain multiple exons, and these exons do not always contribute equally to every transcript.

During alternative splicing, different combinations of exons can be included in mature RNA molecules.

For example, consider a gene containing three exons:

```text
Transcript 1:

Exon 1 -------- Exon 2 -------- Exon 3


Transcript 2:

Exon 1 ------------------------ Exon 3
```

In Transcript 1, all three exons are included.

In Transcript 2, Exon 2 is skipped.

If the proportion of RNA-seq reads supporting Exon 2 changes between experimental conditions, this may indicate a change in exon usage.

### 2.1 Differential exon usage

Differential exon usage occurs when the relative usage of an exon or exon-counting region changes between conditions.

For example:

| Exon | Control | Treated |
|---|---:|---:|
| Exon 1 | 100 | 105 |
| Exon 2 | 100 | 25 |
| Exon 3 | 100 | 110 |

In this illustrative example, Exon 2 has substantially lower read support in the treated group relative to the other exons.

This could indicate a change in exon inclusion or transcript composition.

These values are hypothetical and are used only to explain the concept.

### 2.2 Differential gene expression versus differential exon usage

These two analyses answer different biological questions.

**Differential gene expression (DGE):**

Asks whether the overall expression of a gene changes between conditions.

**Differential exon usage (DEU):**

Asks whether the relative usage of individual exons changes within a gene between conditions.

Example:

| Measurement | Control | Treated |
|---|---:|---:|
| Exon 1 | 100 | 200 |
| Exon 2 | 100 | 50 |
| Exon 3 | 100 | 200 |

The overall read support may increase or decrease depending on the counting and normalisation approach, but the relative contribution of Exon 2 clearly differs from that of the other exons.

This is the type of pattern that differential exon usage analysis is designed to investigate.

### Important distinction

A gene can:

- Show differential gene expression without differential exon usage.
- Show differential exon usage without substantial overall gene expression change.
- Show both differential gene expression and differential exon usage.
- Show neither.

---

## 3. Introduction to DEXSeq

DEXSeq is a Bioconductor package used to identify differential exon usage from RNA-seq data.

It uses exon-level read counts and statistical modelling to determine whether the relative usage of exonic regions changes between experimental conditions.

### 3.1 Main principle

DEXSeq compares the read counts of an exon-counting region with the combined counts of other regions belonging to the same gene.

It uses a statistical model based on the negative binomial distribution and generalized linear models.

The model accounts for:

- Differences between samples.
- Variation between biological replicates.
- Differences in exon usage.
- Changes associated with experimental conditions.

### 3.2 Why use DEXSeq?

DEXSeq is useful when the research question focuses on:

- Differential exon usage.
- Changes in exon inclusion.
- Changes in exon representation within genes.
- Potential alternative splicing patterns.
- Exons that respond differently to experimental conditions.

### 3.3 What DEXSeq does not directly establish

DEXSeq identifies changes in exon usage.

However, a significant exon does not automatically prove a particular alternative splicing mechanism.

For example, differential exon usage alone does not necessarily establish:

- Exon skipping.
- Intron retention.
- A specific transcript isoform.
- A complete transcript structure.
- A functional protein consequence.

Additional transcript-level or junction-level evidence may be needed.

---

## 4. Understand the DEXSeq analysis workflow

DEXSeq requires exon-level count information.

The general workflow is:

```text
RNA-seq FASTQ files
        |
        v
Quality control and preprocessing
        |
        v
STAR alignment
        |
        v
Coordinate-sorted BAM files
        |
        v
Gene annotation GTF
        |
        v
Prepare flattened annotation
        |
        v
Count reads in exon-counting bins
        |
        v
Generate count files
        |
        v
Import count files into R
        |
        v
Create DEXSeqDataSet
        |
        v
Estimate size factors
        |
        v
Estimate dispersions
        |
        v
Test for differential exon usage
        |
        v
Estimate exon usage fold changes
        |
        v
Generate DEXSeqResults
        |
        v
Visualise and interpret results
```

### Main components

| Component | Purpose |
|---|---|
| STAR | Aligns RNA-seq reads |
| GTF annotation | Provides gene and exon structures |
| dexseq_prepare_annotation.py | Prepares annotation for DEXSeq counting |
| dexseq_count.py | Counts reads in exon-counting bins |
| DEXSeq | Performs statistical analysis |
| R | Imports, analyses and visualises results |

---

## 5. Understand exon-counting bins

DEXSeq does not simply count every annotated exon independently.

It uses a concept called exon-counting bins.

### 5.1 What is an exon-counting bin?

A counting bin is a genomic region used to measure read support for part of a gene.

The annotation preparation step divides gene regions into non-overlapping counting regions based on the annotated exon structures.

These regions help distinguish shared and transcript-specific exon segments.

### 5.2 Why are counting bins important?

Consider two transcripts:

```text
Transcript A:

Exon 1 -------- Exon 2 -------- Exon 3


Transcript B:

Exon 1 ------------------------ Exon 3
```

Exon 1 and Exon 3 are shared.

Exon 2 is present only in Transcript A.

The counting strategy allows DEXSeq to evaluate the relative usage of the corresponding exonic regions.

### 5.3 Flattened annotation

DEXSeq uses a specially prepared annotation file.

The script `dexseq_prepare_annotation.py` converts the original gene annotation into a flattened GFF annotation suitable for exon-counting.

This is important because the counting regions must be consistently defined across the transcripts of each gene.

### Important

Do not use the original GTF directly as though it were the flattened DEXSeq annotation.

Prepare the annotation using the DEXSeq workflow and use the same prepared annotation for the corresponding counting step.

---

## 6. Input files required

The main inputs are:

| Input | Purpose |
|---|---|
| Coordinate-sorted BAM | Aligned RNA-seq reads |
| BAM index | Allows efficient access to genomic regions |
| Original GTF | Gene and transcript annotation |
| Flattened GFF | DEXSeq counting annotation |
| Sample information | Experimental conditions and replicate IDs |
| Exon-count files | Counts for each sample |

### 6.1 Example sample design

Suppose the experiment contains two conditions:

```text
Control group:
Control_1
Control_2
Control_3

Treated group:
Treated_1
Treated_2
Treated_3
```

Each sample must have its own exon-count file.

Biological replicates must remain separate.

Do not combine biological replicates into a single count file.

Technical sequencing lanes belonging to the same biological sample should generally be combined or treated as the same sample, rather than incorrectly considered independent biological replicates.

---

## 7. Install DEXSeq

DEXSeq is available through Bioconductor.

Open R or RStudio.

### 7.1 Install BiocManager

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
```

### 7.2 Install DEXSeq

```r
BiocManager::install("DEXSeq")
```

### 7.3 Load the package

```r
library(DEXSeq)
```

### 7.4 Check the installed version

```r
packageVersion("DEXSeq")
```

### 7.5 Open the official vignette

```r
browseVignettes("DEXSeq")
```

The vignette provides the package's detailed workflow and examples.

### Important

Bioconductor package versions are linked to R versions.

If installation fails, check whether the installed R version is compatible with the Bioconductor release.

---

## 8. Prepare the analysis directory

Use the project directory created in the previous chapter.

Example:

```bash
cd ~/Alternative_Splicing_Analysis
```

Create additional directories:

```bash
mkdir -p dexseq/annotation
mkdir -p dexseq/counts
mkdir -p dexseq/results
mkdir -p dexseq/plots
mkdir -p dexseq/logs
```

Suggested structure:

```text
Alternative_Splicing_Analysis/
|
|-- alignment/
|   |-- Control_1/
|   |-- Control_2/
|   |-- Control_3/
|   |-- Treated_1/
|   |-- Treated_2/
|   |-- Treated_3/
|
|-- reference/
|   |-- genome.fa
|   |-- annotation.gtf
|
|-- dexseq/
|   |-- annotation/
|   |-- counts/
|   |-- results/
|   |-- plots/
|   |-- logs/
```

The directory and sample names are examples. Use the names corresponding to your actual files.

---

## 9. Prepare the flattened annotation

The original GTF annotation must first be converted into a flattened annotation file.

### 9.1 Locate the DEXSeq annotation script

The DEXSeq package includes helper scripts used for annotation preparation and counting.

The exact location depends on how DEXSeq was installed.

For example, search for the script:

```bash
find ~ -name "dexseq_prepare_annotation.py" 2>/dev/null
```

If you installed DEXSeq through another environment, search that environment as well.

The script may be distributed with the package or its associated workflow resources.

### 9.2 Prepare the annotation

Example:

```bash
python3 dexseq_prepare_annotation.py \
reference/annotation.gtf \
dexseq/annotation/annotation.dexseq.gff
```

The first argument is the original GTF annotation.

The second argument is the output flattened annotation file.

The file names are examples. Replace them with your actual paths.

### 9.3 Check the output

```bash
ls -lh dexseq/annotation/
```

Inspect the first few records:

```bash
head dexseq/annotation/annotation.dexseq.gff
```

### Why is this step necessary?

The flattened annotation defines the counting regions that will be used consistently across samples.

The same prepared annotation must be used for all samples in the comparison.

### Important

Do not prepare a separate flattened annotation for each sample.

Use one compatible annotation for the entire experiment.

---

## 10. Count reads in exon-counting bins

After preparing the annotation, the next step is to count aligned reads in the corresponding regions.

DEXSeq provides the script:

```text
dexseq_count.py
```

### 10.1 Understand the counting process

The counting script uses:

- A BAM alignment file.
- The flattened annotation.
- Information about paired-end or single-end sequencing.
- Information about library strandedness.

It produces a count file for each sample.

### 10.2 Example paired-end counting command

```bash
python3 dexseq_count.py \
-f bam \
-r pos \
-s no \
-p yes \
dexseq/annotation/annotation.dexseq.gff \
alignment/Control_1/Control_1_Aligned.sortedByCoord.out.bam \
dexseq/counts/Control_1.txt
```

This example assumes:

- BAM input.
- Coordinate-sorted reads.
- Unstranded RNA-seq data.
- Paired-end sequencing.

Change the settings according to your actual library.

### Explanation of important options

| Option | Meaning |
|---|---|
| `-f bam` | Input alignment format is BAM |
| `-r pos` | Reads are position-sorted |
| `-s no` | Unstranded library |
| `-p yes` | Paired-end sequencing |
| Annotation file | Flattened DEXSeq annotation |
| BAM file | Aligned reads |
| Output file | Exon-counting results |

### 10.3 Library strandedness

The `-s` option must match the RNA-seq library protocol.

Common settings include:

- `no`: Unstranded.
- `yes`: Forward-stranded.
- `reverse`: Reverse-stranded.

Do not select `no` automatically.

Use the library preparation information or an appropriate strandedness assessment to determine the correct setting.

### 10.4 Paired-end versus single-end data

For paired-end sequencing:

```bash
-p yes
```

For single-end sequencing:

```bash
-p no
```

The correct setting is essential because paired-end reads represent two ends of the same sequencing fragment.

### 10.5 Generate count files for all samples

Repeat the counting command for every biological replicate.

Example:

```bash
python3 dexseq_count.py \
-f bam -r pos -s no -p yes \
dexseq/annotation/annotation.dexseq.gff \
alignment/Control_1/Control_1_Aligned.sortedByCoord.out.bam \
dexseq/counts/Control_1.txt
```

```bash
python3 dexseq_count.py \
-f bam -r pos -s no -p yes \
dexseq/annotation/annotation.dexseq.gff \
alignment/Control_2/Control_2_Aligned.sortedByCoord.out.bam \
dexseq/counts/Control_2.txt
```

```bash
python3 dexseq_count.py \
-f bam -r pos -s no -p yes \
dexseq/annotation/annotation.dexseq.gff \
alignment/Control_3/Control_3_Aligned.sortedByCoord.out.bam \
dexseq/counts/Control_3.txt
```

Repeat the same process for the treated samples.

### 10.6 Check count files

```bash
ls -lh dexseq/counts/
```

Inspect one file:

```bash
head dexseq/counts/Control_1.txt
```

The output contains identifiers for the counting regions and their corresponding read counts.

The exact format depends on the DEXSeq counting script version.

### Important counting considerations

- Use the same flattened annotation for all samples.
- Use the correct library strandedness.
- Use the correct paired-end or single-end setting.
- Ensure that the BAM files are valid.
- Keep each biological replicate separate.
- Do not use gene-level count files as substitutes for DEXSeq exon-count files.

---

## 11. Prepare sample metadata in R

After generating the exon-count files, import them into R.

Open RStudio.

Set the working directory:

```r
setwd("~/Alternative_Splicing_Analysis")
```

Load DEXSeq:

```r
library(DEXSeq)
```

### 11.1 Create the sample information table

```r
sampleTable <- data.frame(
    row.names = c(
        "Control_1",
        "Control_2",
        "Control_3",
        "Treated_1",
        "Treated_2",
        "Treated_3"
    ),

    condition = factor(
        c(
            "Control",
            "Control",
            "Control",
            "Treated",
            "Treated",
            "Treated"
        ),
        levels = c("Control", "Treated")
    )
)
```

Inspect the table:

```r
sampleTable
```

The sample table records which condition each sample belongs to.

### 11.2 Understand the metadata structure

| Sample | Condition |
|---|---|
| Control_1 | Control |
| Control_2 | Control |
| Control_3 | Control |
| Treated_1 | Treated |
| Treated_2 | Treated |
| Treated_3 | Treated |

The sample names must match the count-file names used in the next step.

### Important

The order of the sample information and count files must be consistent.

Incorrect sample matching can result in misleading analysis.

---

## 12. Import exon-count files into DEXSeq

Create a vector containing the count-file paths.

```r
countFiles <- file.path(
    "dexseq",
    "counts",
    paste0(rownames(sampleTable), ".txt")
)
```

Check the paths:

```r
countFiles
```

Check that every file exists:

```r
file.exists(countFiles)
```

All entries should return `TRUE`.

### 12.1 Create the DEXSeqDataSet object

```r
dxd <- DEXSeqDataSetFromHTSeq(
    countfiles = countFiles,
    sampleData = sampleTable,
    design = ~ sample + exon + condition:exon,
    flattenedfile = "dexseq/annotation/annotation.dexseq.gff"
)
```

### What is DEXSeqDataSet?

`DEXSeqDataSet` is the main data structure used by DEXSeq.

It stores:

- Exon-counting information.
- Sample information.
- Gene and feature identifiers.
- Experimental design.
- Data needed for statistical analysis.

### 12.2 Understand the design formula

```r
~ sample + exon + condition:exon
```

This formula is central to DEXSeq.

| Term | Meaning |
|---|---|
| `sample` | Accounts for differences between individual samples |
| `exon` | Represents the counting-region effect |
| `condition:exon` | Tests whether exon usage changes with condition |

The interaction term is especially important.

It allows DEXSeq to identify exonic regions whose relative usage changes between conditions.

### 12.3 Check the dataset

```r
dxd
```

Inspect sample information:

```r
colData(dxd)
```

Inspect the number of counting regions:

```r
nrow(dxd)
```

---

## 13. Estimate size factors

RNA-seq samples may have different sequencing depths.

For example:

- Sample A may contain 20 million reads.
- Sample B may contain 35 million reads.

Raw counts are therefore not directly comparable without appropriate normalisation.

DEXSeq uses size factors to account for differences in library size and related count distributions.

Run:

```r
dxd <- estimateSizeFactors(dxd)
```

Inspect the size factors:

```r
sizeFactors(dxd)
```

### Why is normalisation important?

Without appropriate normalisation, differences in sequencing depth may be confused with biological changes.

Size-factor estimation helps make count measurements more comparable across samples.

---

## 14. Estimate dispersion

Biological replicates rarely have identical read counts.

Variation may occur because of:

- Biological differences.
- Library preparation.
- Sequencing variation.
- Technical noise.

DEXSeq estimates dispersion to model this variability.

Run:

```r
dxd <- estimateDispersions(dxd)
```

### What is dispersion?

Dispersion describes variability beyond the expected variation under a simple Poisson model.

In RNA-seq analysis, the negative binomial model is commonly used because biological count data often show greater variability than a Poisson model can accommodate.

DEXSeq estimates dispersion using information across counting regions and samples.

### 14.1 Visualise dispersion estimates

```r
plotDispEsts(dxd)
```

This plot helps inspect the relationship between mean normalised counts and estimated dispersion.

### Why is dispersion estimation important?

Without modelling variability between biological replicates, statistical testing may overestimate the evidence for differential exon usage.

---

## 15. Test for differential exon usage

Once size factors and dispersions have been estimated, perform the statistical test.

```r
dxd <- testForDEU(dxd)
```

### What does testForDEU() do?

It tests whether the relative usage of an exon-counting region differs between experimental conditions.

DEXSeq compares a full model with a reduced model.

The full model includes the condition-by-exon interaction:

```r
~ sample + exon + condition:exon
```

The reduced model excludes that interaction:

```r
~ sample + exon
```

The comparison tests whether adding the condition-specific exon effect improves the model.

A significant result provides evidence of differential exon usage.

### Important

A significant result does not automatically identify the precise biological splicing event.

Further examination of exon coordinates, transcript structures and junction evidence is needed.

---

## 16. Estimate exon usage fold changes

After testing, estimate the relative exon usage fold changes.

```r
dxd <- estimateExonFoldChanges(
    dxd,
    fitExpToVar = "condition"
)
```

### What does this step provide?

It estimates changes in relative exon usage associated with the experimental condition.

This helps describe the direction and magnitude of exon usage changes.

For example:

- Positive change: Relative usage is higher in the treated condition.
- Negative change: Relative usage is lower in the treated condition.

The interpretation depends on the reference condition and the model coefficients.

Do not interpret the sign without checking the condition levels and coefficient definitions.

### Differential gene expression versus exon usage

DEXSeq separates overall gene expression effects from exon usage effects through its model.

A gene may increase in expression while one exon decreases in relative usage.

This distinction is important when interpreting alternative splicing.

---

## 17. Generate the DEXSeq results table

Use `DEXSeqResults()` to extract the results.

```r
dxr <- DEXSeqResults(dxd)
```

Inspect the results:

```r
dxr
```

Convert the result object into a standard data frame:

```r
resultsTable <- as.data.frame(dxr)
```

Inspect the first rows:

```r
head(resultsTable)
```

### 17.1 Important result columns

The result object contains information such as:

| Column | Meaning |
|---|---|
| `groupID` | Gene or group identifier |
| `featureID` | Exon-counting region identifier |
| `exonBaseMean` | Mean normalised count for the feature |
| `dispersion` | Estimated dispersion |
| `stat` | Test statistic |
| `pvalue` | Raw p-value |
| `padj` | Multiple-testing adjusted p-value |
| `log2fold_*` | Exon usage fold-change information |

The exact column names and additional metadata depend on the installed DEXSeq version and the result object.

Inspect available columns:

```r
colnames(resultsTable)
```

### 17.2 Understand p-values

A p-value measures the compatibility of the observed data with the statistical null hypothesis.

A smaller p-value provides stronger evidence against the null hypothesis, under the assumptions of the model.

However, thousands of exon-counting regions may be tested.

This creates a multiple-testing problem.

### 17.3 Understand adjusted p-values

DEXSeq reports Benjamini-Hochberg adjusted p-values.

These are commonly used to control the false discovery rate (FDR).

For example:

```text
padj < 0.05
```

is a commonly used significance threshold.

It is not a universal biological rule.

The threshold should be selected and reported according to the study design and analysis objectives.

### 17.4 Identify significant exon-counting regions

```r
significantExons <- subset(
    resultsTable,
    !is.na(padj) & padj < 0.05
)
```

Inspect the significant results:

```r
head(significantExons)
```

Count the number of significant regions:

```r
nrow(significantExons)
```

### 17.5 Identify genes with at least one significant region

```r
significantGenes <- unique(
    significantExons$groupID
)
```

Count the genes:

```r
length(significantGenes)
```

This counts genes with at least one significant exon-counting region.

It does not mean that every exon in those genes is differentially used.

### Important

Do not create or report significant results if the analysis has not been run.

The code above identifies significant regions from the actual result object.

---

## 18. Visualise differential exon usage

Visualisation helps understand how individual exon-counting regions behave across conditions.

DEXSeq provides the `plotDEXSeq()` function.

### 18.1 Inspect available functions

```r
?plotDEXSeq
```

### 18.2 Plot an individual gene

Use a real gene identifier from your results.

```r
plotDEXSeq(
    dxr,
    geneID = "GENE_ID",
    displayTranscripts = TRUE,
    legend = TRUE
)
```

Replace `GENE_ID` with an actual identifier from the `groupID` column.

For example, inspect the available gene identifiers:

```r
head(unique(resultsTable$groupID))
```

### 18.3 What does the plot show?

Depending on the plotting options, DEXSeq visualisations can display:

- Exon-counting regions.
- Relative exon usage.
- Differences between conditions.
- Transcript structures.
- Exon-level expression patterns.

### 18.4 Why visualise significant genes?

A significant adjusted p-value identifies statistical evidence of differential exon usage.

A plot helps determine:

- Which region is affected.
- Whether the pattern is consistent across replicates.
- Whether one exon behaves differently from the others.
- Whether the pattern is biologically plausible.

### Important

A significant exon-counting region should be interpreted in the context of its genomic coordinates and annotated transcript structure.

---

## 19. Export DEXSeq results

Save the complete result table.

```r
write.csv(
    resultsTable,
    "dexseq/results/DEXSeq_all_results.csv",
    row.names = FALSE
)
```

Save significant exon-counting regions:

```r
write.csv(
    significantExons,
    "dexseq/results/DEXSeq_significant_exons.csv",
    row.names = FALSE
)
```

Save significant gene identifiers:

```r
write.csv(
    data.frame(geneID = significantGenes),
    "dexseq/results/DEXSeq_significant_genes.csv",
    row.names = FALSE
)
```

### Save the R analysis object

```r
saveRDS(
    dxd,
    "dexseq/results/DEXSeq_dataset.rds"
)
```

Save the final results object:

```r
saveRDS(
    dxr,
    "dexseq/results/DEXSeq_results.rds"
)
```

These files allow you to reload the analysis objects without repeating every step.

---

## 20. Complete DEXSeq analysis script

The following script combines the main R analysis steps.

It assumes that:

- DEXSeq is installed.
- The flattened annotation has been generated.
- Exon-count files have been created.
- The sample names match the count-file names.
- The count files use the expected DEXSeq/HTSeq-style format.

Save the script as:

```text
scripts/run_dexseq.R
```

### Complete R script

```r
# --------------------------------------------------
# Differential Exon Usage Analysis Using DEXSeq
# --------------------------------------------------

# 1. Load package

library(DEXSeq)


# 2. Set working directory

setwd("~/Alternative_Splicing_Analysis")


# 3. Define sample information

sampleTable <- data.frame(
    row.names = c(
        "Control_1",
        "Control_2",
        "Control_3",
        "Treated_1",
        "Treated_2",
        "Treated_3"
    ),

    condition = factor(
        c(
            "Control",
            "Control",
            "Control",
            "Treated",
            "Treated",
            "Treated"
        ),
        levels = c("Control", "Treated")
    )
)


# 4. Define count files

countFiles <- file.path(
    "dexseq",
    "counts",
    paste0(rownames(sampleTable), ".txt")
)


# 5. Check count files

if (!all(file.exists(countFiles))) {
    stop("One or more DEXSeq count files are missing.")
}


# 6. Define flattened annotation

flattenedFile <- "dexseq/annotation/annotation.dexseq.gff"

if (!file.exists(flattenedFile)) {
    stop("Flattened annotation file not found.")
}


# 7. Create DEXSeqDataSet

dxd <- DEXSeqDataSetFromHTSeq(
    countfiles = countFiles,
    sampleData = sampleTable,
    design = ~ sample + exon + condition:exon,
    flattenedfile = flattenedFile
)


# 8. Estimate size factors

dxd <- estimateSizeFactors(dxd)


# 9. Estimate dispersions

dxd <- estimateDispersions(dxd)


# 10. Test for differential exon usage

dxd <- testForDEU(dxd)


# 11. Estimate exon usage fold changes

dxd <- estimateExonFoldChanges(
    dxd,
    fitExpToVar = "condition"
)


# 12. Extract results

dxr <- DEXSeqResults(dxd)

resultsTable <- as.data.frame(dxr)


# 13. Identify significant regions

significantExons <- subset(
    resultsTable,
    !is.na(padj) & padj < 0.05
)


# 14. Identify significant genes

significantGenes <- unique(
    significantExons$groupID
)


# 15. Save results

write.csv(
    resultsTable,
    "dexseq/results/DEXSeq_all_results.csv",
    row.names = FALSE
)

write.csv(
    significantExons,
    "dexseq/results/DEXSeq_significant_exons.csv",
    row.names = FALSE
)

write.csv(
    data.frame(geneID = significantGenes),
    "dexseq/results/DEXSeq_significant_genes.csv",
    row.names = FALSE
)


# 16. Save analysis objects

saveRDS(
    dxd,
    "dexseq/results/DEXSeq_dataset.rds"
)

saveRDS(
    dxr,
    "dexseq/results/DEXSeq_results.rds"
)


# 17. Print summary

cat("DEXSeq analysis completed.\n")

cat(
    "Number of tested exon-counting regions:",
    nrow(resultsTable),
    "\n"
)

cat(
    "Number of significant regions:",
    nrow(significantExons),
    "\n"
)

cat(
    "Number of genes with significant regions:",
    length(significantGenes),
    "\n"
)
```

### Important

The script is a reusable workflow template.

It does not contain actual experimental results.

The analysis will only produce results after the correct input files have been supplied and the commands have run successfully.

---

## 21. Common mistakes and troubleshooting

### Problem 1: DEXSeq cannot find the count files

Possible causes:

- Incorrect working directory.
- Incorrect file names.
- Missing count files.
- File extensions do not match.

Check:

```r
getwd()

countFiles

file.exists(countFiles)
```

### Problem 2: Flattened annotation file is missing

Possible causes:

- Annotation preparation was not completed.
- Output was saved in another directory.
- Incorrect file path.

Check:

```bash
ls -lh dexseq/annotation/
```

### Problem 3: Count files contain mostly zero values

Possible causes:

- Incorrect BAM file.
- Incorrect genome assembly.
- Incorrect annotation.
- Incorrect strandedness.
- Incorrect paired-end settings.
- Low sequencing depth.

Check the alignment summary and counting parameters.

### Problem 4: DEXSeq reports an invalid design formula

Possible causes:

- Missing `condition` column.
- Incorrect sample metadata.
- Condition values are not factors.
- Sample information does not match count files.

Check:

```r
str(sampleTable)

rownames(sampleTable)

levels(sampleTable$condition)
```

### Problem 5: Dispersion estimation fails

Possible causes:

- Too few biological replicates.
- Insufficient count information.
- Incorrect count-file format.
- Missing or invalid sample information.
- Strong differences between samples.

Inspect the input data and package error message.

### Problem 6: No significant exons are detected

Possible explanations:

- No substantial differential exon usage.
- Low sequencing depth.
- Low read support for the affected regions.
- High biological variability.
- Limited number of biological replicates.
- Multiple-testing correction.
- Inappropriate experimental design.

A result with no significant regions is not automatically evidence of a failed analysis.

### Problem 7: Significant exon regions do not match an expected splicing event

DEXSeq identifies differential exon usage.

It does not automatically assign every significant region to a specific event such as exon skipping or intron retention.

Inspect the annotation, transcript structures and junction evidence.

Consider complementary analysis with rMATS.

### Problem 8: Sample names do not match

The sample names in the metadata must correspond to the correct count files.

Check:

```r
rownames(sampleTable)

basename(countFiles)
```

Incorrect sample matching can invalidate the comparison.

---

## 22. Interpretation and biological significance

DEXSeq results can help identify genes with changes in exon usage between experimental conditions.

For example, in developmental biology, differential exon usage may be relevant to:

- Embryonic development.
- Cell differentiation.
- Tissue-specific gene regulation.
- Stem-cell fate decisions.
- Cell proliferation.
- Apoptosis.
- Organ development.
- Reproductive biology.

### Example research interpretation

Suppose a gene shows:

- No substantial change in overall gene expression.
- A significant reduction in relative usage of one exon.
- Consistent evidence across biological replicates.

This may suggest that the gene's transcript composition changes between conditions.

Further investigation could examine:

1. Whether the affected exon is included in known transcripts.
2. Whether junction reads support exon skipping.
3. Whether the exon is part of a protein-coding domain.
4. Whether the change alters the reading frame.
5. Whether the affected transcript is subject to nonsense-mediated decay.
6. Whether the change has a potential functional consequence.

### Important limitation

Differential exon usage is not identical to a confirmed isoform switch.

An isoform-level analysis is required to investigate changes in the relative abundance of complete transcript isoforms.

---

## 23. DEXSeq versus other alternative splicing tools

DEXSeq is one of several approaches for investigating alternative splicing.

| Feature | DEXSeq | rMATS | IsoformSwitchAnalyzeR |
|---|---|---|---|
| Main focus | Differential exon usage | Alternative splicing events | Transcript isoform switching |
| Main evidence | Exon-counting regions | Splice-event inclusion and skipping counts | Transcript abundance |
| Typical input | Exon counts and annotation | BAM files and GTF | Transcript quantification and annotation |
| Main output | Differential exon usage results | Event-level results | Isoform switching and functional consequences |
| Biological question | Which exonic regions change in relative usage? | Which splicing events change between conditions? | Which transcript isoforms change in relative abundance? |

### When should DEXSeq be used?

Use DEXSeq when the main question is:

"Which exon-counting regions show changes in relative usage between conditions?"

### When should rMATS be used?

Use rMATS when the main question is:

"Which defined alternative splicing events, such as exon skipping or alternative splice-site usage, change between conditions?"

### When should IsoformSwitchAnalyzeR be used?

Use IsoformSwitchAnalyzeR when the main question is:

"Do the relative abundances of transcript isoforms change, and what could be the functional consequences?"

These methods are complementary rather than interchangeable.

---

## 24. Final workflow checklist

### Installation and preparation

- [ ] DEXSeq installed successfully.
- [ ] Package version recorded.
- [ ] Reference genome and annotation are compatible.
- [ ] BAM files are available.
- [ ] BAM files are coordinate-sorted and indexed.
- [ ] Sample metadata prepared.

### Annotation and counting

- [ ] Flattened annotation generated.
- [ ] Same annotation used across samples.
- [ ] Correct library strandedness selected.
- [ ] Correct paired-end or single-end setting selected.
- [ ] Exon-count files generated for all samples.
- [ ] Count files checked.

### Statistical analysis

- [ ] Count files imported.
- [ ] DEXSeqDataSet created.
- [ ] Experimental design checked.
- [ ] Size factors estimated.
- [ ] Dispersions estimated.
- [ ] Differential exon usage tested.
- [ ] Exon usage fold changes estimated.
- [ ] DEXSeqResults generated.

### Interpretation and reporting

- [ ] Adjusted p-values examined.
- [ ] Significant exon-counting regions identified.
- [ ] Significant genes identified.
- [ ] Relevant genes visualised.
- [ ] Transcript structures examined.
- [ ] Results exported.
- [ ] Analysis objects saved.
- [ ] Biological interpretation separated from statistical evidence.

---

## 25. Chapter summary

In this chapter, we learned how to perform differential exon usage analysis using DEXSeq.

The workflow included:

1. Understanding differential exon usage.
2. Distinguishing exon usage from overall gene expression.
3. Understanding exon-counting bins.
4. Preparing a flattened gene annotation.
5. Counting reads in exon-counting regions.
6. Preparing sample metadata.
7. Creating a DEXSeqDataSet object.
8. Estimating size factors and dispersions.
9. Testing for differential exon usage.
10. Estimating exon usage fold changes.
11. Extracting and visualising results.
12. Exporting the analysis outputs.

The main concept is that DEXSeq identifies exonic regions whose relative usage changes between experimental conditions.

It provides evidence of differential exon usage, but further analysis is needed to establish the precise splicing event and its functional consequences.

The next chapter will focus on event-level alternative splicing analysis using rMATS.

---

## 26. References and documentation

- DEXSeq Bioconductor package: https://bioconductor.org/packages/DEXSeq/
- DEXSeq official vignette: https://bioconductor.org/packages/release/bioc/vignettes/DEXSeq/inst/doc/DEXSeq.html
- DEXSeq reference manual: https://bioconductor.org/packages/release/bioc/manuals/DEXSeq/man/DEXSeq.pdf
- Bioconductor: https://bioconductor.org/
- STAR aligner: https://github.com/alexdobin/STAR
- SAMtools: https://www.htslib.org/
- rMATS: https://github.com/Xinglab/rmats-turbo
- IsoformSwitchAnalyzeR: https://bioconductor.org/packages/IsoformSwitchAnalyzeR/
