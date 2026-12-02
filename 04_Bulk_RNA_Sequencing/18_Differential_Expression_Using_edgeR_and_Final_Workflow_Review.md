
# 18. Differential Expression Analysis Using edgeR and Final Bulk RNA-seq Workflow Review

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the purpose of the edgeR package.
- Understand the negative binomial model used for RNA-seq count data.
- Prepare a count matrix and sample metadata for edgeR.
- Filter lowly expressed genes.
- Perform TMM normalisation.
- Estimate biological variability and dispersion.
- Perform differential expression analysis using a quasi-likelihood method.
- Interpret log2 fold change, P-values and FDR.
- Visualise differential expression results.
- Understand the differences between edgeR and DESeq2.
- Recognise how the complete bulk RNA-seq workflow fits together.

---

## 2. Introduction to edgeR

edgeR is an R and Bioconductor package used for analysing differential gene expression from RNA-seq count data.

It was developed for the statistical analysis of replicated count data.

Like DESeq2, edgeR models RNA-seq counts using the negative binomial distribution.

The negative binomial model accounts for:

- Differences in sequencing depth.
- Biological variability between replicates.
- Overdispersion in RNA-seq count data.

edgeR is commonly used to identify genes whose expression differs between experimental conditions.

### What is the negative binomial distribution?

RNA-seq read counts are discrete values.

A simple Poisson distribution assumes that the variance equals the mean.

However, biological RNA-seq data commonly show greater variability than this assumption allows.

The negative binomial distribution allows the variance to exceed the mean.

A simplified representation is:

\[
Var(Y) = \mu + \phi\mu^2
\]

Where:

- \(Y\) = observed read count.
- \(\mu\) = expected mean count.
- \(\phi\) = dispersion parameter.

The dispersion parameter represents variability beyond that expected from the mean alone.

---

## 3. edgeR analysis workflow

A typical edgeR differential expression workflow follows these steps:

```text
Raw gene count matrix
          |
          v
Sample metadata
          |
          v
Create DGEList object
          |
          v
Filter lowly expressed genes
          |
          v
Calculate normalisation factors
          |
          v
Explore sample relationships
          |
          v
Estimate dispersion
          |
          v
Fit negative binomial model
          |
          v
Perform statistical testing
          |
          v
Adjust P-values
          |
          v
Identify differentially expressed genes
          |
          v
Visualise and interpret results
```

The main stages are explained below.

---

## 4. Installing and loading edgeR

edgeR is available through Bioconductor.

If BiocManager is not installed:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
```

Install edgeR:

```r
BiocManager::install("edgeR")
```

Load the package:

```r
library(edgeR)
```

Check the installed version:

```r
packageVersion("edgeR")
```

It is good practice to record package versions when performing reproducible analyses.

---

## 5. Preparing the input data

edgeR requires a gene-level count matrix and sample information.

### 5.1 Count matrix

The count matrix contains:

- Rows representing genes.
- Columns representing samples.
- Values representing raw read or fragment counts.

Example:

| Gene | Control_1 | Control_2 | Control_3 | Treated_1 | Treated_2 | Treated_3 |
|---|---:|---:|---:|---:|---:|---:|
| Gene_A | 100 | 120 | 110 | 250 | 270 | 260 |
| Gene_B | 500 | 480 | 520 | 450 | 460 | 470 |
| Gene_C | 10 | 12 | 9 | 80 | 90 | 85 |

For standard edgeR analysis, use raw integer counts rather than TPM, FPKM or RPKM values.

### 5.2 Sample metadata

The metadata describes the experimental design.

Example:

| Sample | Condition |
|---|---|
| Control_1 | Control |
| Control_2 | Control |
| Control_3 | Control |
| Treated_1 | Treated |
| Treated_2 | Treated |
| Treated_3 | Treated |

The sample names must match the column names in the count matrix.

### 5.3 Read the count matrix

Assume the count matrix is saved as a tab-separated file.

```r
count_data <- read.delim(
    "gene_counts.txt",
    row.names = 1,
    check.names = FALSE
)
```

Inspect the data:

```r
head(count_data)
dim(count_data)
```

Check whether the values are numeric and non-negative:

```r
count_matrix <- as.matrix(count_data)

stopifnot(
    is.numeric(count_matrix),
    all(is.finite(count_matrix)),
    all(count_matrix >= 0)
)
```

Check whether the counts are integers:

```r
all(count_matrix == round(count_matrix))
```

For standard gene-level edgeR analysis using featureCounts output, integer counts are expected.

Do not silently round estimated abundance values such as TPM or FPKM and treat them as raw counts.

### 5.4 Create sample metadata

```r
sample_info <- data.frame(
    row.names = colnames(count_matrix),
    condition = c(
        "Control",
        "Control",
        "Control",
        "Treated",
        "Treated",
        "Treated"
    )
)
```

Check the metadata:

```r
sample_info
```

Check sample matching:

```r
stopifnot(
    identical(
        colnames(count_matrix),
        rownames(sample_info)
    )
)
```

This is important because an incorrect sample order can produce incorrect biological conclusions.

---

## 6. Creating a DGEList object

edgeR uses a data structure called `DGEList`.

It stores the count matrix and associated information, including library sizes and normalisation factors.

Create the object:

```r
y <- DGEList(
    counts = count_matrix,
    samples = sample_info
)
```

Inspect it:

```r
y
```

View library sizes:

```r
y$samples
```

The library size is the total number of counts assigned to each sample before normalisation.

---

## 7. Filtering lowly expressed genes

Genes with extremely low expression provide limited information for differential expression testing.

Including large numbers of genes with very few reads can reduce statistical power and increase the number of tests.

edgeR provides `filterByExpr()` to identify genes with sufficient expression for analysis.

### Apply expression filtering

```r
keep <- filterByExpr(
    y,
    group = y$samples$condition
)
```

Check how many genes are retained:

```r
table(keep)
```

Filter the DGEList:

```r
y <- y[keep, , keep.lib.sizes = FALSE]
```

Inspect the filtered object:

```r
dim(y)
```

### Why use filterByExpr()?

The function considers the experimental design and library sizes when determining whether genes have sufficient expression.

It is generally preferable to choosing an arbitrary universal count threshold.

**Important:** Filtering is performed before normalisation and statistical modelling. Keep a record of how many genes were removed.

---

## 8. TMM normalisation

TMM stands for Trimmed Mean of M-values.

It is a normalisation method available in edgeR.

TMM accounts for differences in RNA composition between samples.

This is important because a small number of highly expressed genes can dominate the total read counts in a sample.

### How does TMM work?

TMM compares the expression of genes between samples.

It calculates log fold changes and removes extreme values from the comparison before estimating a scaling factor.

The resulting normalisation factors adjust the effective library sizes.

### Apply TMM normalisation

```r
y <- calcNormFactors(
    y,
    method = "TMM"
)
```

Inspect the normalisation factors:

```r
y$samples
```

The effective library size is calculated as:

\[
Effective\ Library\ Size =
Library\ Size \times Normalisation\ Factor
\]

### Other normalisation methods

edgeR supports different normalisation approaches.

| Method | Description |
|---|---|
| TMM | Trimmed Mean of M-values |
| TMMwsp | TMM method adapted for datasets with many zero counts |
| RLE | Relative Log Expression |
| Upperquartile | Uses the upper quartile of counts |
| none | No composition normalisation |

TMM is a commonly used default.

The best approach depends on the characteristics of the dataset.

---

## 9. Exploring sample relationships

Before performing differential expression analysis, examine whether samples show patterns consistent with the experimental design.

### 9.1 Multidimensional scaling (MDS)

MDS visualisation helps explore similarities and differences between samples.

```r
plotMDS(
    y,
    labels = colnames(y),
    col = as.numeric(
        factor(y$samples$condition)
    )
)
```

Samples with similar expression profiles may appear closer together.

Look for:

- Clustering of biological replicates.
- Separation between experimental conditions.
- Unexpected outlier samples.
- Patterns associated with batch effects.

MDS separation does not prove that a biological condition caused the difference.

### 9.2 Log2 CPM values

Calculate log2 CPM:

```r
log_cpm <- cpm(
    y,
    log = TRUE,
    prior.count = 2
)
```

Inspect the values:

```r
head(log_cpm)
```

These values can be used for exploratory visualisation.

### 9.3 Sample correlation

Calculate sample-to-sample correlation:

```r
sample_cor <- cor(
    log_cpm,
    method = "pearson"
)
```

Visualise the correlation matrix:

```r
heatmap(
    sample_cor,
    scale = "none",
    margins = c(8, 8)
)
```

High correlation between biological replicates is generally expected, although the acceptable level depends on the biological system and experimental variability.

---

## 10. Creating the experimental design matrix

A design matrix describes the experimental conditions being compared.

For a simple experiment with two groups:

- Control.
- Treated.

Create a factor:

```r
group <- factor(
    y$samples$condition,
    levels = c("Control", "Treated")
)
```

Create the design matrix:

```r
design <- model.matrix(
    ~ 0 + group
)
```

Assign clear column names:

```r
colnames(design) <- levels(group)
```

Inspect the design:

```r
design
```

The design matrix tells edgeR which samples belong to each experimental group.

### Why is the design matrix important?

RNA-seq experiments can include multiple variables, such as:

- Treatment.
- Genotype.
- Age.
- Sex.
- Tissue.
- Sequencing batch.
- Donor.

The design matrix allows these variables to be included in the statistical model.

An incorrect design can lead to misleading results.

---

## 11. Estimating dispersion

Dispersion represents biological variability between samples beyond the expected counting variation.

Biological replicates are important because they allow the model to estimate this variability.

edgeR provides functions to estimate dispersion.

### Estimate dispersion

```r
y <- estimateDisp(
    y,
    design
)
```

Inspect the estimated dispersion:

```r
y$common.dispersion
```

### Biological coefficient of variation

The biological coefficient of variation (BCV) is related to the square root of dispersion.

\[
BCV = \sqrt{\phi}
\]

Where:

- BCV = biological coefficient of variation.
- \(\phi\) = dispersion.

Higher dispersion indicates greater variability.

### Plot biological coefficient of variation

```r
plotBCV(y)
```

This plot helps examine the relationship between expression abundance and estimated biological variability.

### Why are biological replicates important?

Without biological replicates, it is difficult to estimate biological variation reliably.

Technical replicates measure technical variation but do not replace independent biological replicates.

---

## 12. Fitting the quasi-likelihood model

edgeR supports several statistical testing approaches.

The quasi-likelihood framework is a widely recommended approach for robust differential expression analysis.

It accounts for uncertainty in dispersion estimation and provides a useful framework for hypothesis testing.

### Fit the model

```r
fit <- glmQLFit(
    y,
    design,
    robust = TRUE
)
```

The `robust = TRUE` option makes dispersion estimation more robust to genes with unusually large variability.

### Inspect quasi-likelihood dispersions

```r
plotQLDisp(fit)
```

This helps examine the estimated quasi-likelihood variability across genes.

---

## 13. Performing differential expression testing

We now test whether gene expression differs between the treated and control groups.

### Define the comparison

```r
contrast <- makeContrasts(
    Treated - Control,
    levels = design
)
```

The contrast specifies the direction of the comparison.

Here:

\[
Log2FC = Treated - Control
\]

A positive log2 fold change indicates higher expression in the treated group.

A negative log2 fold change indicates lower expression in the treated group.

### Perform the quasi-likelihood test

```r
qlf <- glmQLFTest(
    fit,
    contrast = contrast
)
```

The result contains statistical evidence for differential expression.

### View the top genes

```r
topTags(
    qlf,
    n = 20
)
```

To retrieve all tested genes:

```r
edgeR_results <- topTags(
    qlf,
    n = Inf
)$table
```

Inspect the results:

```r
head(edgeR_results)
```

---

## 14. Understanding edgeR differential expression results

A typical edgeR result table contains:

| Column | Meaning |
|---|---|
| logFC | Log2 fold change |
| logCPM | Average log2 counts per million |
| F | Quasi-likelihood F-statistic |
| PValue | Unadjusted P-value |
| FDR | False discovery rate |

### 14.1 Log2 fold change

Log2 fold change measures the relative expression difference between conditions.

| Log2FC | Interpretation |
|---:|---|
| +2 | Approximately 4-fold higher |
| +1 | Approximately 2-fold higher |
| 0 | No estimated change |
| -1 | Approximately 2-fold lower |
| -2 | Approximately 4-fold lower |

The direction depends on the contrast.

### 14.2 P-value

The P-value measures the evidence against the null hypothesis under the statistical model.

A small P-value indicates stronger evidence of a difference.

### 14.3 False discovery rate (FDR)

RNA-seq analysis tests thousands of genes.

Multiple-testing correction is therefore necessary.

edgeR reports FDR-adjusted P-values using the Benjamini-Hochberg procedure.

A commonly used significance threshold is:

```text
FDR < 0.05
```

This is a conventional threshold, not a universal biological rule.

### 14.4 Identify differentially expressed genes

```r
significant_genes <- edgeR_results[
    edgeR_results$FDR < 0.05,
]
```

Count significant genes:

```r
nrow(significant_genes)
```

Identify upregulated genes:

```r
upregulated <- edgeR_results[
    edgeR_results$FDR < 0.05 &
    edgeR_results$logFC > 0,
]
```

Identify downregulated genes:

```r
downregulated <- edgeR_results[
    edgeR_results$FDR < 0.05 &
    edgeR_results$logFC < 0,
]
```

Count each category:

```r
nrow(upregulated)
nrow(downregulated)
```

These classifications describe the direction of the estimated difference for the specified contrast.

---

## 15. Visualising differential expression results

Visualisation helps identify expression patterns and communicate results.

### 15.1 Smear plot

A smear plot displays log fold change against average expression.

```r
plotSmear(
    qlf,
    de.tags = rownames(
        edgeR_results[
            edgeR_results$FDR < 0.05,
        ]
    )
)
```

This helps identify genes with large estimated expression changes.

### 15.2 Volcano plot

A volcano plot displays:

- Log2 fold change on the x-axis.
- Negative log10 adjusted P-value on the y-axis.

Create a basic volcano plot:

```r
with(
    edgeR_results,
    plot(
        logFC,
        -log10(FDR),
        pch = 20,
        xlab = "Log2 Fold Change",
        ylab = "-Log10 FDR",
        main = "edgeR Differential Expression"
    )
)
```

Add reference lines:

```r
abline(
    v = c(-1, 1),
    lty = 2
)

abline(
    h = -log10(0.05),
    lty = 2
)
```

For a more informative plot, label selected genes using their gene identifiers.

**Important:** If any FDR values are zero due to numerical precision, avoid directly calculating their negative logarithm. Use a small positive plotting floor for display only.

### 15.3 Heatmap of significant genes

Use the log2 CPM matrix for exploratory visualisation.

```r
library(pheatmap)
```

Install the package if required:

```r
install.packages("pheatmap")
```

Select significant genes:

```r
selected_genes <- rownames(
    edgeR_results[
        edgeR_results$FDR < 0.05,
    ]
)
```

Create a heatmap:

```r
if (length(selected_genes) > 1) {

    pheatmap(
        log_cpm[selected_genes, , drop = FALSE],
        scale = "row",
        show_rownames = TRUE,
        show_colnames = TRUE,
        main = "Differentially Expressed Genes"
    )

}
```

If no genes meet the selected FDR threshold, investigate the overall expression patterns or use a clearly labelled exploratory gene set rather than claiming significant differential expression.

---

## 16. Exporting edgeR results

Save the complete result table:

```r
write.csv(
    edgeR_results,
    file = "edgeR_differential_expression_results.csv",
    row.names = TRUE
)
```

Save only significant genes:

```r
write.csv(
    significant_genes,
    file = "edgeR_significant_genes.csv",
    row.names = TRUE
)
```

Save upregulated genes:

```r
write.csv(
    upregulated,
    file = "edgeR_upregulated_genes.csv",
    row.names = TRUE
)
```

Save downregulated genes:

```r
write.csv(
    downregulated,
    file = "edgeR_downregulated_genes.csv",
    row.names = TRUE
)
```

Always retain the complete results, including genes that do not meet the significance threshold.

---

## 17. Differential expression with more complex experimental designs

Real RNA-seq experiments often contain more than two conditions or additional variables.

### 17.1 Including batch information

Suppose samples were sequenced in two batches.

The experimental design may include:

- Condition.
- Batch.

Create a design matrix:

```r
design <- model.matrix(
    ~ batch + condition,
    data = sample_info
)
```

This allows the model to account for the batch variable while testing the condition effect.

### 17.2 Paired experimental design

Suppose each biological subject contributes a control and a treated sample.

The subject or donor identity should be included in the model.

```r
design <- model.matrix(
    ~ donor + condition,
    data = sample_info
)
```

This accounts for differences between donors.

### 17.3 Multiple treatment groups

Suppose the experiment contains:

- Control.
- Treatment A.
- Treatment B.

Create a factor:

```r
sample_info$condition <- factor(
    sample_info$condition,
    levels = c(
        "Control",
        "Treatment_A",
        "Treatment_B"
    )
)
```

Create the design:

```r
design <- model.matrix(
    ~ 0 + condition,
    data = sample_info
)
```

Define a comparison:

```r
contrast <- makeContrasts(
    Treatment_A - Control,
    levels = design
)
```

The model can then be fitted and tested using the same quasi-likelihood workflow.

### Important considerations

- The experimental design must reflect how samples were collected.
- Batch and condition should not be completely confounded.
- Paired samples must be correctly identified.
- Replicates must represent independent biological samples.
- A model cannot reliably separate two variables that are perfectly confounded.

---

## 18. edgeR versus DESeq2

Both edgeR and DESeq2 are widely used for differential expression analysis of RNA-seq count data.

They share some statistical principles but use different implementations.

| Feature | edgeR | DESeq2 |
|---|---|---|
| Input | Raw count matrix | Raw count matrix |
| Statistical model | Negative binomial | Negative binomial |
| Normalisation | Commonly TMM | Median-of-ratios size factors |
| Dispersion estimation | Common, trended and tagwise approaches | Gene-wise and trend-based estimation with shrinkage |
| Differential expression testing | Exact tests and GLM-based methods | Wald tests and likelihood ratio tests |
| Common recommended workflow | Quasi-likelihood GLM | DESeq() workflow |
| Multiple-testing correction | FDR | Adjusted P-values |
| Main output | LogFC, logCPM, F, PValue, FDR | log2FoldChange, baseMean, stat, pvalue, padj |

### Which should you use?

There is no universal winner.

Both packages are appropriate for many bulk RNA-seq experiments.

Consider:

- The experimental design.
- The number of biological replicates.
- The type of comparison.
- The assumptions of the statistical method.
- The requirements of the research project.

It is generally better to choose a suitable method before analysing the data than to run several methods and select whichever produces the largest number of significant genes.

### Can both packages be used on the same dataset?

Yes.

Running both can be useful for understanding methodological differences or checking whether important biological findings are broadly consistent.

However:

- Do not treat agreement as independent experimental validation.
- Do not combine P-values without a justified statistical method.
- Do not choose results solely because one package produces more significant genes.
- Report which method was used for the primary analysis.

---

## 19. Final end-to-end bulk RNA-seq workflow

This section brings together the major steps covered throughout this folder.

### Stage 1: Experimental design

Before generating sequencing data, define:

- Biological question.
- Experimental conditions.
- Biological replicates.
- Control and treatment groups.
- Potential confounding variables.
- Sequencing strategy.

### Stage 2: Data acquisition

Obtain raw FASTQ files from:

- Your own sequencing experiment.
- NCBI Sequence Read Archive (SRA).
- European Nucleotide Archive (ENA).
- Other appropriate sequencing repositories.

Record sample metadata and accession information.

### Stage 3: Raw data quality control

Use FastQC to assess:

- Per-base sequence quality.
- Sequence quality scores.
- GC content.
- Adapter contamination.
- Sequence duplication.
- Overrepresented sequences.

Use MultiQC to combine results across samples.

### Stage 4: Read trimming

Use tools such as:

- Cutadapt.
- Trimmomatic.

Remove adapters and, when justified, low-quality bases.

Re-run FastQC and MultiQC after trimming.

### Stage 5: Reference genome alignment

Use STAR to align reads to the reference genome.

Important inputs include:

- FASTQ files.
- Reference genome.
- Genome annotation.
- STAR genome index.

### Stage 6: Alignment quality control

Use Samtools and alignment QC tools to:

- Convert SAM to BAM.
- Sort BAM files.
- Index BAM files.
- Examine mapping statistics.
- Check alignment quality.

### Stage 7: Gene-level quantification

Use featureCounts or another suitable quantification tool.

Generate a gene-level count matrix.

Ensure that the counting parameters match:

- Single-end or paired-end sequencing.
- Strandedness.
- Reference annotation.
- Feature and grouping attributes.

### Stage 8: Count matrix preparation

Prepare:

- Gene count matrix.
- Sample metadata.
- Experimental design information.

Check sample names, count values and annotation consistency.

### Stage 9: Differential expression analysis

Choose a suitable statistical package:

- DESeq2.
- edgeR.

Perform:

- Expression filtering.
- Normalisation.
- Dispersion estimation.
- Model fitting.
- Statistical testing.
- Multiple-testing correction.

### Stage 10: Result interpretation

Identify candidate genes using:

- Adjusted P-values.
- Log2 fold changes.
- Expression patterns.
- Biological relevance.
- Existing literature.

Avoid interpreting statistical significance as proof of biological importance.

### Stage 11: Pathway and functional analysis

Use approaches such as:

- Gene Ontology enrichment.
- KEGG pathway analysis.
- Over-representation analysis.
- Gene Set Enrichment Analysis.

Interpret enriched pathways in the context of the experimental question.

### Stage 12: Visualisation and reporting

Prepare:

- Sample QC summaries.
- MDS or PCA plots.
- Sample correlation heatmaps.
- Volcano plots.
- Heatmaps.
- MA or smear plots.
- Pathway enrichment plots.

Document all software versions, parameters and filtering decisions.

---

## 20. Suggested project directory structure

A consistent directory structure makes the analysis easier to reproduce.

```text
Bulk_RNA_Seq_Project/
|
|-- 01_raw_data/
|   |-- fastq/
|
|-- 02_quality_control/
|   |-- fastqc/
|   |-- multiqc/
|
|-- 03_trimmed_data/
|
|-- 04_alignment/
|   |-- bam/
|   |-- logs/
|
|-- 05_quantification/
|   |-- featurecounts/
|
|-- 06_metadata/
|   |-- sample_metadata.csv
|
|-- 07_differential_expression/
|   |-- DESeq2/
|   |-- edgeR/
|
|-- 08_pathway_analysis/
|
|-- 09_visualisation/
|
|-- 10_reports/
|
|-- scripts/
|
|-- references/
|
|-- README.md
```

This is an example structure. Modify it according to the project size and analysis requirements.

---

## 21. Reproducibility checklist

Before considering a bulk RNA-seq analysis complete, check the following.

### Experimental design

- [ ] Biological replicates are correctly identified.
- [ ] Sample metadata is complete.
- [ ] Experimental conditions are clearly defined.
- [ ] Potential batch effects and confounders are considered.

### Data quality

- [ ] Raw FASTQ quality has been assessed.
- [ ] Adapter contamination has been checked.
- [ ] Trimming decisions are documented.
- [ ] Post-trimming quality has been assessed.
- [ ] Alignment quality has been examined.

### Quantification

- [ ] Reference genome version is recorded.
- [ ] Genome annotation version is recorded.
- [ ] Counting parameters are documented.
- [ ] Sample names match the metadata.
- [ ] Count matrix contains the expected gene identifiers.

### Differential expression

- [ ] Raw counts are used as input.
- [ ] Lowly expressed genes are filtered appropriately.
- [ ] Normalisation is performed.
- [ ] The design matrix represents the experiment.
- [ ] Biological variability is considered.
- [ ] Multiple-testing correction is applied.
- [ ] Log2 fold changes and adjusted P-values are interpreted correctly.

### Reporting

- [ ] Software and package versions are recorded.
- [ ] Analysis parameters are documented.
- [ ] Figures have clear labels and legends.
- [ ] Complete result tables are saved.
- [ ] Significant and non-significant results are retained.
- [ ] Biological conclusions are supported by the results.

---

## 22. Common problems and troubleshooting

| Problem | Possible reason | What to check |
|---|---|---|
| Sample names do not match | Metadata and count matrix are ordered differently | Compare column and row names |
| DGEList creation fails | Invalid or non-numeric count matrix | Inspect count matrix structure |
| No genes pass filtering | Expression is very low or design information is incorrect | Check library sizes, groups and filtering |
| Normalisation factors look unusual | Strong RNA composition differences or problematic samples | Examine sample composition and QC |
| Samples do not cluster by condition | Biological variability, batch effects or sample issues | Examine MDS, metadata and QC |
| Very few significant genes | Low power, high variability or small biological effect | Examine replication, dispersion and effect sizes |
| Many significant genes | Strong biological effect or possible technical confounding | Review experimental design and QC |
| Contrast cannot be created | Design column names do not match the contrast | Inspect `colnames(design)` |
| Heatmap fails | No significant genes or incorrect gene identifiers | Check selected gene list and matrix row names |

Do not change thresholds simply to obtain more significant genes.

Investigate the underlying data and experimental design first.

---

## 23. Final chapter summary

edgeR is an important tool for differential gene expression analysis in bulk RNA-seq.

The main workflow includes:

1. Preparing raw count data.
2. Creating a DGEList object.
3. Filtering lowly expressed genes.
4. Performing TMM normalisation.
5. Exploring sample relationships.
6. Estimating dispersion.
7. Fitting a quasi-likelihood model.
8. Performing differential expression testing.
9. Applying FDR correction.
10. Visualising and exporting results.

Together with DESeq2, edgeR provides a strong foundation for statistical analysis of bulk RNA-seq experiments.

The complete workflow extends from raw sequencing data through quality control, alignment, quantification, differential expression, pathway analysis and biological interpretation.

---

## 24. Further reading and documentation

- [edgeR Bioconductor documentation](https://bioconductor.org/packages/edgeR/)
- [edgeR User's Guide](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)
- [DESeq2 Bioconductor documentation](https://bioconductor.org/packages/DESeq2/)
- [Bioconductor RNA-seq workflow](https://bioconductor.org/help/workflows/rnaseqGene/)
- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [MultiQC](https://multiqc.info/)
- [Cutadapt documentation](https://cutadapt.readthedocs.io/)
- [STAR GitHub repository](https://github.com/alexdobin/STAR)
- [Samtools documentation](https://www.htslib.org/)
- [Subread and featureCounts](https://subread.sourceforge.net/)

---

## 25. Completion checklist

- [ ] Understand the purpose of edgeR.
- [ ] Explain the negative binomial model.
- [ ] Prepare a count matrix and metadata.
- [ ] Create a DGEList object.
- [ ] Filter lowly expressed genes.
- [ ] Perform TMM normalisation.
- [ ] Explore sample relationships using MDS.
- [ ] Estimate dispersion.
- [ ] Fit a quasi-likelihood model.
- [ ] Perform differential expression testing.
- [ ] Interpret logFC, P-value and FDR.
- [ ] Create smear plots, volcano plots and heatmaps.
- [ ] Export differential expression results.
- [ ] Understand complex experimental designs.
- [ ] Compare edgeR and DESeq2.
- [ ] Explain the complete bulk RNA-seq workflow.
- [ ] Understand the importance of reproducibility and documentation.
