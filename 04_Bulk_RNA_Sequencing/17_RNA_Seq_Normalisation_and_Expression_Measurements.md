
# 17. RNA-seq Normalisation and Expression Measurements

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why RNA-seq read counts require normalisation.
- Understand sequencing depth and gene length as sources of variation.
- Distinguish raw counts from normalised expression measurements.
- Explain CPM, RPKM, FPKM and TPM.
- Understand the differences between library-size normalisation and gene-length normalisation.
- Calculate simple expression measurements.
- Understand DESeq2 size-factor normalisation.
- Select an appropriate expression measurement for different analysis purposes.

---

## 2. Introduction to RNA-seq normalisation

RNA-seq experiments generate sequencing reads that are assigned to genes.

The number of reads assigned to a gene is called its raw read count.

However, raw counts cannot always be compared directly between samples.

This is because samples may differ in:

1. Sequencing depth.
2. Gene length.
3. RNA composition.
4. Library preparation and technical characteristics.

Normalisation helps reduce the influence of these differences so that expression measurements can be interpreted more appropriately.

### Example

Consider two samples:

| Gene | Sample A | Sample B |
|---|---:|---:|
| Gene X | 500 | 1,000 |
| Gene Y | 250 | 500 |
| Gene Z | 100 | 200 |

Sample B has approximately twice as many reads for every gene.

This could be because Sample B was sequenced more deeply rather than because all genes are biologically more highly expressed.

Comparing raw counts directly would therefore be misleading.

Normalisation helps account for differences in sequencing depth.

---

## 3. Sources of variation in RNA-seq data

### 3.1 Sequencing depth

Sequencing depth refers to the number of sequencing reads generated for a sample.

For example:

| Sample | Total reads |
|---|---:|
| Sample A | 10 million |
| Sample B | 20 million |

Sample B has twice the sequencing depth.

More reads can lead to higher raw counts even when the underlying expression proportions are similar.

### 3.2 Gene length

Longer genes can generate more sequencing reads than shorter genes when their expression levels are otherwise comparable.

For example:

| Gene | Length | Read count |
|---|---:|---:|
| Gene A | 1,000 bp | 100 |
| Gene B | 2,000 bp | 200 |

The larger read count for Gene B may partly reflect its greater length.

Gene-length normalisation is therefore useful when comparing expression abundance between different genes.

### 3.3 RNA composition

RNA composition refers to the distribution of sequencing reads across transcripts.

A small number of highly expressed genes can account for a large proportion of all reads in a sample.

This can affect the relative counts of other genes.

For example, if one sample contains a highly abundant transcript, other genes may represent a smaller proportion of the total library even if their absolute RNA abundance has not changed.

Normalisation methods such as DESeq2 median-of-ratios account for library composition differently from simple total-count scaling.

---

## 4. Raw counts versus normalised expression

Raw counts are the number of reads or fragments assigned to a gene.

Example:

| Gene | Sample A | Sample B |
|---|---:|---:|
| Gene A | 100 | 200 |
| Gene B | 300 | 600 |
| Gene C | 500 | 1,000 |

Raw counts are important because they retain the count information used by statistical models such as DESeq2.

However, raw counts are affected by sequencing depth and cannot always be compared directly.

Normalised expression measurements adjust counts using different approaches.

Common measurements include:

- CPM.
- RPKM.
- FPKM.
- TPM.

These measurements are not interchangeable.

---

## 5. Counts Per Million (CPM)

CPM stands for Counts Per Million.

It adjusts gene counts according to the total number of mapped reads or fragments in the sample.

### Formula

\[
CPM = \frac{\text{Gene count}}{\text{Total library count}} \times 10^6
\]

### Example

Suppose:

- Gene count = 500.
- Total library size = 10,000,000 reads.

\[
CPM = \frac{500}{10,000,000} \times 1,000,000
\]

\[
CPM = 50
\]

The gene has an expression measurement of 50 CPM.

### Another example

| Gene | Raw count | Total library size | CPM |
|---|---:|---:|---:|
| Gene A | 500 | 10 million | 50 |
| Gene B | 1,000 | 20 million | 50 |
| Gene C | 250 | 10 million | 25 |

Gene A and Gene B have the same CPM despite different raw counts.

This is because their counts are proportional to their respective library sizes.

### Calculate CPM in R

```r
counts <- matrix(
    c(
        500, 1000,
        250, 500,
        100, 200
    ),
    nrow = 3,
    byrow = TRUE
)

rownames(counts) <- c(
    "Gene_A",
    "Gene_B",
    "Gene_C"
)

colnames(counts) <- c(
    "Sample_A",
    "Sample_B"
)

library_sizes <- colSums(counts)

cpm <- sweep(
    counts,
    2,
    library_sizes,
    "/"
) * 1e6

cpm
```

### Important considerations

- CPM adjusts for library size.
- CPM does not adjust for gene length.
- Simple CPM does not fully account for differences in RNA composition.
- CPM is commonly used in exploratory expression analysis and in methods such as edgeR.

---

## 6. Reads Per Kilobase per Million (RPKM)

RPKM stands for Reads Per Kilobase per Million mapped reads.

It adjusts for:

1. Sequencing depth.
2. Gene length.

It was originally developed for single-end RNA-seq data.

### Formula

\[
RPKM =
\frac{\text{Read count} \times 10^9}
{\text{Gene length in bp} \times \text{Total mapped reads}}
\]

### Example

Suppose:

- Gene count = 500.
- Gene length = 2,000 bp.
- Total mapped reads = 10,000,000.

\[
RPKM =
\frac{500 \times 10^9}
{2,000 \times 10,000,000}
\]

\[
RPKM = 25
\]

### Calculate RPKM in R

```r
gene_counts <- c(
    Gene_A = 500,
    Gene_B = 1000,
    Gene_C = 250
)

gene_lengths <- c(
    Gene_A = 2000,
    Gene_B = 4000,
    Gene_C = 1000
)

total_mapped_reads <- 10000000

rpkm <- (
    gene_counts * 1e9
) / (
    gene_lengths * total_mapped_reads
)

rpkm
```

### Important considerations

- RPKM accounts for gene length.
- It adjusts for sequencing depth.
- It is primarily associated with single-end sequencing.
- It is not the preferred default for differential expression testing.

---

## 7. Fragments Per Kilobase per Million (FPKM)

FPKM stands for Fragments Per Kilobase per Million mapped fragments.

It is similar to RPKM but was developed for paired-end sequencing.

In paired-end sequencing, two reads originate from the same DNA or cDNA fragment.

Counting both reads independently can inflate the apparent number of sequenced fragments.

FPKM uses the number of fragments rather than treating each read as a separate fragment.

### Formula

\[
FPKM =
\frac{\text{Fragment count} \times 10^9}
{\text{Gene length in bp} \times \text{Total mapped fragments}}
\]

### Example

Suppose:

- Fragment count = 500.
- Gene length = 2,000 bp.
- Total mapped fragments = 10,000,000.

\[
FPKM =
\frac{500 \times 10^9}
{2,000 \times 10,000,000}
\]

\[
FPKM = 25
\]

### Calculate FPKM in R

```r
fragment_counts <- c(
    Gene_A = 500,
    Gene_B = 1000,
    Gene_C = 250
)

gene_lengths <- c(
    Gene_A = 2000,
    Gene_B = 4000,
    Gene_C = 1000
)

total_mapped_fragments <- 10000000

fpkm <- (
    fragment_counts * 1e9
) / (
    gene_lengths * total_mapped_fragments
)

fpkm
```

### RPKM versus FPKM

| Feature | RPKM | FPKM |
|---|---|---|
| Full form | Reads Per Kilobase per Million | Fragments Per Kilobase per Million |
| Original application | Single-end RNA-seq | Paired-end RNA-seq |
| Sequencing depth adjustment | Yes | Yes |
| Gene-length adjustment | Yes | Yes |
| Counting unit | Reads | Fragments |

The distinction between reads and fragments is important when working with paired-end sequencing data.

---

## 8. Transcripts Per Million (TPM)

TPM stands for Transcripts Per Million.

It adjusts for gene length first and then scales the resulting values so that the total expression across all included genes equals one million.

TPM is commonly used to describe relative transcript abundance.

### Calculation steps

**Step 1: Divide each gene's count by its length in kilobases.**

This produces a length-normalised count.

\[
RPK = \frac{\text{Read or fragment count}}{\text{Gene length in kb}}
\]

**Step 2: Calculate the sum of all RPK values.**

\[
\text{Sum of RPK} = \sum RPK
\]

**Step 3: Divide each gene's RPK by the total RPK and multiply by one million.**

\[
TPM =
\frac{RPK}{\sum RPK} \times 10^6
\]

### Example

Consider three genes:

| Gene | Count | Length (kb) |
|---|---:|---:|
| Gene A | 500 | 2 |
| Gene B | 1,000 | 4 |
| Gene C | 250 | 1 |

**Step 1: Calculate RPK.**

| Gene | Count | Length (kb) | RPK |
|---|---:|---:|---:|
| Gene A | 500 | 2 | 250 |
| Gene B | 1,000 | 4 | 250 |
| Gene C | 250 | 1 | 250 |

**Step 2: Calculate total RPK.**

\[
250 + 250 + 250 = 750
\]

**Step 3: Calculate TPM.**

For each gene:

\[
TPM = \frac{250}{750} \times 10^6
\]

\[
TPM = 333,333.33
\]

Final values:

| Gene | TPM |
|---|---:|
| Gene A | 333,333.33 |
| Gene B | 333,333.33 |
| Gene C | 333,333.33 |
| Total | 1,000,000 |

The values are illustrative.

### Calculate TPM in R

```r
gene_counts <- c(
    Gene_A = 500,
    Gene_B = 1000,
    Gene_C = 250
)

gene_lengths_kb <- c(
    Gene_A = 2,
    Gene_B = 4,
    Gene_C = 1
)

rpk <- gene_counts / gene_lengths_kb

tpm <- (
    rpk / sum(rpk)
) * 1e6

tpm
```

Check the total:

```r
sum(tpm)
```

The result should be approximately:

```text
1000000
```

### Important considerations

- TPM adjusts for gene length.
- TPM accounts for the total length-normalised abundance in the sample.
- TPM values sum to one million within the defined set of quantified features.
- TPM is useful for describing relative transcript abundance.
- TPM is not a substitute for raw counts in standard DESeq2 differential expression analysis.

---

## 9. Comparing CPM, RPKM, FPKM and TPM

| Measurement | Sequencing depth | Gene length | Main purpose |
|---|---|---|---|
| CPM | Yes | No | Library-size-adjusted expression |
| RPKM | Yes | Yes | Length- and depth-adjusted expression |
| FPKM | Yes | Yes | Length- and depth-adjusted fragment abundance |
| TPM | Yes | Yes | Relative transcript abundance |

### Which measurement should be used?

| Analysis objective | Appropriate approach |
|---|---|
| Differential expression using DESeq2 | Raw integer counts with DESeq2 normalisation |
| Differential expression using edgeR | Raw counts with edgeR normalisation |
| Exploratory expression comparisons | Appropriate normalised expression values |
| Comparing relative transcript abundance | TPM, with suitable quantification |
| Comparing expression of different genes | Length-adjusted measurements may be useful |
| Comparing gene expression across samples | Use a method appropriate to the analysis and its assumptions |

**Important:** CPM, RPKM, FPKM and TPM are not interchangeable, and none should automatically be treated as an absolute measurement of RNA molecules per cell.

---

## 10. Normalisation in DESeq2

DESeq2 uses a different normalisation strategy from CPM, RPKM, FPKM and TPM.

It estimates size factors to account for differences in sequencing depth and RNA composition.

### 10.1 Median-of-ratios method

DESeq2 estimates a reference value for each gene using the geometric mean of its counts across samples.

For each sample, it calculates the ratio between the observed count and the gene's reference value.

The median of these ratios is used as the sample's size factor.

### Simplified process

```text
Raw count matrix
       |
       v
Calculate geometric mean
for each gene
       |
       v
Calculate count-to-reference ratios
       |
       v
Calculate median ratio
for each sample
       |
       v
Estimate size factors
       |
       v
Normalised counts
```

### 10.2 Calculate size factors in DESeq2

Assume a DESeq2 dataset called `dds` already exists.

```r
dds <- estimateSizeFactors(dds)
```

Retrieve the size factors:

```r
sizeFactors(dds)
```

Retrieve normalised counts:

```r
normalised_counts <- counts(
    dds,
    normalized = TRUE
)
```

Inspect the normalised count matrix:

```r
head(normalised_counts)
```

### 10.3 What does a size factor represent?

A size factor represents the estimated scaling difference for a sample.

For example, hypothetical size factors might be:

| Sample | Size factor |
|---|---:|
| Control_1 | 0.80 |
| Control_2 | 1.00 |
| Control_3 | 1.20 |

A sample with a size factor greater than one has counts scaled down during normalisation.

A sample with a size factor below one has counts scaled up.

The size factor is not a biological expression measurement.

### 10.4 Important distinction

DESeq2 normalisation does not use gene length in its standard differential expression model.

Gene length is generally constant across samples for a given gene and therefore does not need to be included as a sample-level scaling factor for standard gene-level comparisons.

However, gene length matters when estimating and comparing transcript abundance across different genes.

---

## 11. CPM calculation using edgeR

The edgeR package provides functions for calculating CPM and performing count-based differential expression analysis.

Install edgeR:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("edgeR")
```

Load the package:

```r
library(edgeR)
```

Assume a raw count matrix called `count_data`:

```r
head(count_data)
```

Calculate CPM:

```r
cpm_values <- cpm(
    count_data,
    log = FALSE
)
```

Calculate log2 CPM:

```r
log_cpm <- cpm(
    count_data,
    log = TRUE,
    prior.count = 2
)
```

### What is log2 CPM?

Log2 CPM transforms CPM values using a logarithm.

This is useful because gene expression measurements can vary over several orders of magnitude.

The `prior.count` parameter helps avoid taking the logarithm of zero and stabilises values for low-count genes.

Log2 CPM is useful for exploratory visualisation and some downstream analyses.

It is not a replacement for the count-based statistical model used by edgeR.

---

## 12. Why normalised counts are not the same as differential expression results

Normalisation and differential expression testing are separate steps.

Normalisation adjusts counts to make samples more comparable.

Differential expression analysis uses a statistical model to estimate expression differences and assess uncertainty.

For example, DESeq2 performs:

1. Size-factor estimation.
2. Dispersion estimation.
3. Negative binomial modelling.
4. Statistical testing.
5. Multiple-testing correction.

A normalised count matrix alone does not provide:

- Log2 fold change estimates.
- Statistical test results.
- P-values.
- Adjusted p-values.

These are obtained from the differential expression model.

---

## 13. A note on gene length and transcript length

Gene-level and transcript-level quantification are not identical.

A gene may contain multiple transcript isoforms.

Different transcripts can have different lengths because of:

- Alternative splicing.
- Alternative transcription start sites.
- Alternative polyadenylation.
- Different exon combinations.

For transcript-level abundance estimation, tools such as Salmon and kallisto can estimate transcript abundance using a transcript reference.

These tools commonly report TPM.

For gene-level differential expression, raw gene counts or estimated counts can be used with an appropriate statistical workflow.

When converting transcript-level abundance to gene-level abundance, the method used to summarise transcripts should be documented.

---

## 14. Common mistakes in RNA-seq normalisation

| Mistake | Why it is problematic | Better approach |
|---|---|---|
| Comparing raw counts across samples with different library sizes | Sequencing depth affects counts | Apply appropriate normalisation |
| Ignoring gene length when comparing different genes | Longer genes can generate more reads | Consider length-adjusted abundance measurements |
| Treating CPM and TPM as identical | They use different calculations | Understand the underlying formulas |
| Using RPKM and FPKM interchangeably | They use different counting units | Match the measurement to sequencing design |
| Using TPM as standard DESeq2 input | TPM does not preserve the raw count information required by the standard model | Use raw counts |
| Assuming normalised counts prove biological differences | Normalisation is not statistical testing | Perform differential expression analysis |
| Ignoring RNA composition | Highly abundant genes can affect library proportions | Use suitable composition-aware normalisation |
| Treating TPM as absolute molecules per cell | TPM is a relative measurement | Avoid absolute abundance claims without suitable calibration |

---

## 15. Practical comparison exercise in R

Create a small example count matrix:

```r
counts <- matrix(
    c(
        500, 1000, 250,
        1000, 2000, 500
    ),
    nrow = 3,
    byrow = FALSE
)

rownames(counts) <- c(
    "Gene_A",
    "Gene_B",
    "Gene_C"
)

colnames(counts) <- c(
    "Sample_A",
    "Sample_B"
)

counts
```

Calculate CPM:

```r
library_sizes <- colSums(counts)

cpm_values <- sweep(
    counts,
    2,
    library_sizes,
    "/"
) * 1e6

cpm_values
```

Define gene lengths:

```r
gene_lengths <- c(
    Gene_A = 1000,
    Gene_B = 2000,
    Gene_C = 500
)
```

Calculate RPKM:

```r
rpkm <- sweep(
    counts,
    1,
    gene_lengths,
    "/"
)

rpkm <- sweep(
    rpkm,
    2,
    library_sizes,
    "/"
) * 1e9

rpkm
```

Calculate TPM separately for each sample:

```r
rpk <- sweep(
    counts,
    1,
    gene_lengths / 1000,
    "/"
)

tpm <- sweep(
    rpk,
    2,
    colSums(rpk),
    "/"
) * 1e6

tpm
```

Check that each sample sums to one million:

```r
colSums(tpm)
```

### Questions to investigate

1. Why do CPM values differ from RPKM values?
2. Why does TPM sum to one million for each sample?
3. What happens when gene length doubles but the count remains unchanged?
4. Why is TPM more appropriate than raw counts for describing relative transcript abundance across genes?
5. Why should raw counts still be used for standard DESeq2 differential expression analysis?

---

## 16. Chapter summary

RNA-seq normalisation helps account for differences between sequencing libraries and gene features.

The main measurements covered are:

- CPM: adjusts for library size.
- RPKM: adjusts for sequencing depth and gene length.
- FPKM: adjusts for sequencing depth and gene length using fragment counts.
- TPM: adjusts for gene length and scales relative abundance to one million.

DESeq2 uses median-of-ratios size-factor normalisation rather than directly using CPM, RPKM, FPKM or TPM as input.

The most important distinction is:

- Raw counts are used for standard count-based differential expression analysis.
- Normalised measurements help with appropriate expression comparisons and visualisation.
- Statistical testing is a separate step from normalisation.

---

## 17. Further reading and documentation

- [DESeq2 Bioconductor documentation](https://bioconductor.org/packages/DESeq2/)
- [edgeR Bioconductor documentation](https://bioconductor.org/packages/edgeR/)
- [RNA-seq workflow using DESeq2](https://bioconductor.org/help/workflows/rnaseqGene/)
- [Salmon documentation](https://salmon.readthedocs.io/)
- [kallisto documentation](https://pachterlab.github.io/kallisto/)
- [tximport Bioconductor documentation](https://bioconductor.org/packages/tximport/)

---

## 18. Completion checklist

- [ ] Understand why RNA-seq normalisation is necessary.
- [ ] Explain sequencing depth and gene length.
- [ ] Distinguish raw counts from normalised expression measurements.
- [ ] Calculate CPM.
- [ ] Explain RPKM.
- [ ] Explain FPKM.
- [ ] Calculate TPM.
- [ ] Compare CPM, RPKM, FPKM and TPM.
- [ ] Understand DESeq2 size-factor normalisation.
- [ ] Calculate normalised counts using DESeq2.
- [ ] Understand the role of edgeR CPM functions.
- [ ] Explain why normalisation is not the same as differential expression testing.
