
# 12. Statistical Foundations of RNA-seq Differential Expression Analysis

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain what differential gene expression analysis means.
- Distinguish biological replicates from technical replicates.
- Understand why biological variation must be considered.
- Explain why RNA-seq counts are commonly modelled using a negative binomial distribution.
- Understand the relationship between mean counts and dispersion.
- Interpret fold change and log2 fold change.
- Distinguish p-values, adjusted p-values and false discovery rate (FDR).
- Understand the importance of multiple-testing correction.
- Explain the purpose of low-count filtering.
- Understand contrasts and experimental design formulas.
- Recognise the limitations of differential expression analysis.
- Interpret the main columns in a differential expression results table.

---

## 2. What is differential gene expression analysis?

Differential gene expression (DGE) analysis identifies genes whose expression levels differ between biological conditions.

For example, suppose an experiment compares gene expression between:

- Control cells.
- Drug-treated cells.

The objective is to identify genes that show evidence of increased or decreased expression after treatment.

Another example could compare:

- Healthy tissue.
- Diseased tissue.

The analysis may identify genes associated with disease-related changes.

### Why is differential expression analysis important?

Differential expression analysis helps researchers:

- Identify genes responding to a treatment.
- Investigate differences between healthy and diseased tissues.
- Identify genes associated with developmental stages.
- Explore changes in cellular pathways.
- Generate candidates for further experimental validation.
- Understand molecular responses to environmental or genetic changes.

### What does the analysis produce?

A typical differential expression results table contains:

| Column | Meaning |
|---|---|
| Gene | Gene identifier |
| baseMean | Mean of normalised counts across samples |
| log2FoldChange | Estimated log2 fold change |
| lfcSE | Standard error of the log2 fold change |
| stat | Test statistic |
| pvalue | Unadjusted p-value |
| padj | Multiple-testing-adjusted p-value |

Each row represents a gene tested for differential expression.

---

## 3. Understanding biological and technical replicates

Replication is essential for reliable differential expression analysis.

### 3.1 Biological replicates

Biological replicates are independent biological samples representing the same experimental condition.

For example:

- Three independently collected control samples.
- Three independently collected treated samples.

These samples represent biological variation between individuals, animals, tissues or independently prepared biological systems.

Example:

| Condition | Sample |
|---|---|
| Control | Control_1 |
| Control | Control_2 |
| Control | Control_3 |
| Treated | Treated_1 |
| Treated | Treated_2 |
| Treated | Treated_3 |

These are six biological samples if each sample represents an independent biological replicate.

Biological replicates help estimate the natural variability within each condition.

### 3.2 Technical replicates

Technical replicates are repeated measurements of the same biological material.

Examples include:

- Sequencing the same library more than once.
- Repeating a measurement using the same biological sample.
- Technical measurements from the same prepared specimen.

Technical replicates help assess measurement variability, but they do not represent additional independent biological samples.

### 3.3 Biological versus technical replicates

| Feature | Biological replicates | Technical replicates |
|---|---|---|
| Represents | Independent biological samples | Repeated measurements of the same material |
| Captures biological variation | Yes | No, not independently |
| Provides independent biological information | Yes | No |
| Role in experimental design | Essential for estimating biological variability | Helps assess technical consistency |

> Important: Sequencing the same library multiple times does not create additional biological replicates.

### 3.4 Why are biological replicates important?

Consider two experiments.

**Experiment A**

- 1 control sample.
- 1 treated sample.

**Experiment B**

- 3 control biological replicates.
- 3 treated biological replicates.

Experiment B provides information about the variation within each condition.

This variation is important because two biological samples from the same condition may not have identical gene expression.

Without biological replication, it is not possible to estimate biological variability reliably using standard DESeq2 workflows. Current DESeq2 documentation does not support standard differential expression analysis without replication.

### How many replicates are required?

There is no single number suitable for every experiment.

The required number depends on:

- Biological variability.
- Expected effect size.
- Sequencing depth.
- Number of conditions.
- Statistical power.
- Available biological material.
- Experimental design.

Three biological replicates per condition are often used as a basic starting point in teaching examples, but they are not a universal guarantee of sufficient statistical power.

More biological replicates can improve the ability to estimate variability and detect genuine expression changes.

---

## 4. Why raw RNA-seq counts require statistical modelling

RNA-seq data are count data.

A gene may have:

- 0 reads.
- 5 reads.
- 100 reads.
- 10,000 reads.

These values are non-negative integers in conventional gene-level read-count matrices.

Count data are different from normally distributed continuous measurements.

RNA-seq counts also have variability arising from:

1. Sequencing sampling.
2. Biological differences between samples.
3. Technical variation.

Therefore, standard statistical methods designed for normally distributed continuous data are not directly suitable for modelling raw RNA-seq counts.

Count-based methods such as DESeq2 and edgeR use statistical models designed for this type of data.

---

## 5. The negative binomial distribution

The negative binomial distribution is widely used for RNA-seq differential expression analysis.

DESeq2 and edgeR use negative binomial-based statistical models.

### 5.1 Why not use a simple Poisson distribution?

A Poisson distribution is commonly used to model count data.

In a Poisson distribution:

```text
Variance = Mean
```

However, biological RNA-seq data often show more variation than a Poisson distribution can accommodate.

For example, two biological replicates from the same condition may have noticeably different counts for a gene.

This additional variability is called **overdispersion**.

### 5.2 What is overdispersion?

Overdispersion occurs when the observed variance is greater than the variance expected under a Poisson distribution.

For RNA-seq data, biological variability often contributes to overdispersion.

The negative binomial distribution includes an additional parameter called dispersion.

### 5.3 Negative binomial model

A simplified variance relationship is:

```text
Variance = Mean + (Dispersion × Mean²)
```

In mathematical notation:

\[
Var(K) = \mu + \alpha\mu^2
\]

Where:

- `K` = observed count.
- `μ` = expected mean count.
- `α` = dispersion parameter.

The dispersion parameter describes the additional variability beyond the Poisson sampling variation.

### 5.4 Understanding dispersion

Consider two genes with similar mean expression.

| Gene | Mean count | Dispersion |
|---|---:|---:|
| Gene A | 100 | 0.05 |
| Gene B | 100 | 0.50 |

Gene A has lower dispersion.

Gene B has higher dispersion.

This means Gene B shows greater variability relative to its expected mean.

A gene with high variability may require stronger evidence before it can be identified as differentially expressed.

### 5.5 Why is dispersion important?

Dispersion helps distinguish genuine expression differences from variation between biological samples.

For example:

- A gene may have higher counts in treated samples.
- However, if the treated samples vary considerably, the evidence for a consistent treatment effect may be weaker.
- A statistical model accounts for this variability when estimating the significance of the difference.

### DESeq2 and dispersion estimation

DESeq2 estimates gene-wise dispersion and uses information across genes to improve the estimates.

This is particularly useful because RNA-seq experiments often contain relatively few biological replicates.

The estimated dispersion values are used in the negative binomial model.

---

## 6. Understanding fold change

Fold change describes how much the expression of a gene differs between two conditions.

For example:

- Control expression = 100.
- Treated expression = 200.

```text
Fold change = Treated expression / Control expression

Fold change = 200 / 100

Fold change = 2
```

The gene has a two-fold increase in the treated condition.

### 6.1 Examples of fold change

| Control | Treated | Fold change | Interpretation |
|---:|---:|---:|---|
| 100 | 200 | 2 | Two-fold increase |
| 100 | 300 | 3 | Three-fold increase |
| 200 | 100 | 0.5 | Two-fold decrease |
| 100 | 50 | 0.5 | Expression reduced by half |

### 6.2 Log2 fold change

RNA-seq results commonly report fold changes on a log2 scale.

Formula:

```text
log2 fold change = log2(Treated / Control)
```

Examples:

| Fold change | log2 fold change | Interpretation |
|---:|---:|---|
| 1 | 0 | No change |
| 2 | +1 | Two-fold increase |
| 4 | +2 | Four-fold increase |
| 0.5 | -1 | Two-fold decrease |
| 0.25 | -2 | Four-fold decrease |

### 6.3 Positive and negative log2 fold changes

A positive log2 fold change indicates higher expression in the numerator condition.

A negative log2 fold change indicates lower expression in the numerator condition.

For a comparison of Treated versus Control:

- Positive log2FC: higher expression in Treated.
- Negative log2FC: lower expression in Treated.

Always check the contrast direction before interpreting the sign.

### 6.4 Why use a logarithmic scale?

The log2 scale makes increases and decreases easier to compare.

For example:

```text
2-fold increase  = +1

2-fold decrease  = -1
```

The two changes have equal magnitude in opposite directions.

---

## 7. Hypothesis testing in differential expression analysis

Differential expression analysis tests whether the observed expression difference provides evidence against a null hypothesis.

### 7.1 Null hypothesis

The null hypothesis generally states that there is no difference in expression between the conditions being compared.

```text
H0: No difference in expression between conditions.
```

### 7.2 Alternative hypothesis

The alternative hypothesis states that there is a difference in expression between the conditions.

```text
H1: Expression differs between conditions.
```

The statistical model uses the count data, estimated variability and experimental design to assess the evidence for a difference.

### 7.3 What does the statistical test calculate?

Depending on the method and model, the analysis produces:

- A test statistic.
- A p-value.
- An estimated log2 fold change.
- An estimate of uncertainty.

The p-value measures how compatible the observed data are with the null hypothesis under the statistical model.

It is not the probability that the null hypothesis is true.

---

## 8. Understanding p-values

A p-value is a measure of statistical evidence against the null hypothesis.

A small p-value indicates that the observed result would be relatively unusual if the null hypothesis and model assumptions were correct.

A commonly used threshold is:

```text
p-value < 0.05
```

However, RNA-seq experiments test thousands of genes simultaneously.

This creates a multiple-testing problem.

### Example

Suppose a gene has:

```text
p-value = 0.001
```

This provides evidence against the null hypothesis for that gene.

However, the result must also be considered in the context of the many other genes tested.

For RNA-seq, adjusted p-values are generally used to interpret differential expression results.

---

## 9. Multiple testing and false discovery rate

A typical RNA-seq experiment may test 10,000 to 30,000 genes.

If every gene is tested independently using a p-value threshold of 0.05, some genes may appear significant by chance.

This is called the multiple-testing problem.

### 9.1 Why is multiple-testing correction necessary?

Suppose 20,000 genes are tested.

If all genes were truly unchanged and a significance threshold of 0.05 were applied without correction, approximately 5% of tests could be expected to produce p-values below 0.05 under ideal null conditions.

```text
20,000 × 0.05 = 1,000
```

This illustrates why unadjusted p-values alone are not sufficient for genome-wide differential expression analysis.

### 9.2 False discovery rate (FDR)

FDR stands for **False Discovery Rate**.

It controls the expected proportion of false discoveries among the results declared significant, under the assumptions of the correction procedure.

For example, an FDR threshold of 0.05 aims to control the expected false discovery proportion at approximately 5% among the selected discoveries.

It does not mean that each individual significant gene has exactly a 5% probability of being false.

### 9.3 Adjusted p-values

Adjusted p-values account for multiple testing.

Common methods include:

- Benjamini-Hochberg.
- Bonferroni correction.
- Holm correction.

The Benjamini-Hochberg method is commonly used in RNA-seq differential expression analysis to control FDR.

### 9.4 Benjamini-Hochberg correction

The Benjamini-Hochberg procedure ranks p-values and adjusts them to control the false discovery rate.

In R:

```r
adjusted_pvalues <- p.adjust(
  pvalues,
  method = "BH"
)
```

Other available methods:

```r
p.adjust(
  pvalues,
  method = "bonferroni"
)

p.adjust(
  pvalues,
  method = "holm"
)
```

### 9.5 Common significance threshold

A commonly used threshold is:

```text
Adjusted p-value < 0.05
```

In a DESeq2 results table, the adjusted p-value is stored in the `padj` column.

Example:

| Gene | p-value | Adjusted p-value |
|---|---:|---:|
| Gene_A | 0.001 | 0.010 |
| Gene_B | 0.020 | 0.080 |
| Gene_C | 0.0001 | 0.002 |
| Gene_D | 0.040 | 0.120 |

Using an adjusted p-value threshold of 0.05:

- Gene_A passes.
- Gene_B does not pass.
- Gene_C passes.
- Gene_D does not pass.

> Important: A statistically significant result is not automatically biologically important. Consider effect size, biological context and experimental evidence.

---

## 10. Low-count filtering

Some genes have very low counts across all samples.

For example:

| Gene | Control_1 | Control_2 | Treated_1 | Treated_2 |
|---|---:|---:|---:|---:|
| Gene_A | 500 | 480 | 900 | 950 |
| Gene_B | 0 | 1 | 0 | 1 |
| Gene_C | 2 | 3 | 1 | 2 |

Genes with very low counts often provide little information for reliable differential expression testing.

They may have high uncertainty and low statistical power.

Filtering can reduce the number of tests and improve computational efficiency.

### 10.1 Why filter lowly expressed genes?

Low-count filtering can:

- Remove genes with little evidence of expression.
- Reduce the number of statistical tests.
- Improve the power of multiple-testing procedures.
- Reduce unnecessary computation.

### 10.2 Filtering in edgeR

edgeR provides `filterByExpr()`.

Example:

```r
library(edgeR)

y <- DGEList(
  counts = count_matrix,
  group = sample_metadata$Condition
)

keep <- filterByExpr(
  y,
  group = sample_metadata$Condition
)

y <- y[keep, , keep.lib.sizes = FALSE]
```

This function uses expression information and the experimental design to identify genes suitable for testing.

### 10.3 Filtering in DESeq2

DESeq2 performs independent filtering by default when generating results.

It generally uses the mean of normalised counts as a filtering statistic.

Example:

```r
res <- results(dds)
```

Inspect the adjusted p-values:

```r
head(res$padj)
```

Some adjusted p-values may be `NA` because of independent filtering or other result-handling rules.

Do not automatically interpret every `NA` as a failed experiment or a zero expression value.

---

## 11. Experimental design and design formulas

The experimental design describes how samples are organised and which variables should be considered in the statistical analysis.

A correct design is essential for reliable differential expression results.

### 11.1 Simple two-condition experiment

Suppose an experiment compares:

- Control.
- Treated.

A simple DESeq2 design formula is:

```r
design = ~ Condition
```

This tells the model to estimate the expression difference associated with the experimental condition.

### 11.2 Experiment with a batch variable

Suppose samples were processed in two sequencing batches.

Metadata:

| Sample | Condition | Batch |
|---|---|---|
| Control_1 | Control | Batch_1 |
| Control_2 | Control | Batch_2 |
| Treated_1 | Treated | Batch_1 |
| Treated_2 | Treated | Batch_2 |

A possible design formula is:

```r
design = ~ Batch + Condition
```

This accounts for batch and condition in the model.

The design is only useful if the experimental structure allows their effects to be distinguished.

If all control samples are in Batch 1 and all treated samples are in Batch 2, batch and condition are completely confounded.

In that situation, their individual effects cannot be reliably separated by adding both variables to the design formula.

### 11.3 Paired experimental design

Suppose samples are collected from the same individuals before and after treatment.

The two observations from each individual are related.

A design formula can include the individual identifier:

```r
design = ~ Individual + Condition
```

This accounts for differences between individuals while testing the condition effect.

A paired design requires correctly matched samples and an appropriate experimental structure.

### 11.4 Multiple conditions

Suppose an experiment includes:

- Control.
- Low dose.
- High dose.

A design formula can be:

```r
design = ~ Condition
```

The condition variable contains three levels.

Specific comparisons can then be selected using contrasts.

### 11.5 Why does experimental design matter?

A model can only estimate effects that are supported by the experimental design.

Important considerations include:

- Biological replication.
- Randomisation.
- Batch effects.
- Paired or repeated measurements.
- Confounding variables.
- Balanced sample allocation.
- Correct sample metadata.

A poorly designed experiment cannot always be corrected during downstream analysis.

---

## 12. Understanding contrasts

A contrast specifies the comparison of interest in a statistical model.

For example:

```text
Treated versus Control
```

This comparison defines the direction of the log2 fold change.

### 12.1 Two-condition contrast in DESeq2

```r
res <- results(
  dds,
  contrast = c(
    "Condition",
    "Treated",
    "Control"
  )
)
```

This estimates:

```text
Treated / Control
```

Interpretation:

- Positive log2FC: higher expression in Treated.
- Negative log2FC: lower expression in Treated.

### 12.2 Multiple-condition example

Suppose the experiment has:

- Control.
- LowDose.
- HighDose.

Possible comparisons include:

```r
# Low dose versus control
res_low <- results(
  dds,
  contrast = c(
    "Condition",
    "LowDose",
    "Control"
  )
)
```

```r
# High dose versus control
res_high <- results(
  dds,
  contrast = c(
    "Condition",
    "HighDose",
    "Control"
  )
)
```

```r
# High dose versus low dose
res_dose <- results(
  dds,
  contrast = c(
    "Condition",
    "HighDose",
    "LowDose"
  )
)
```

Each contrast answers a different biological question.

### 12.3 Why are contrasts important?

A differential expression model may contain several groups or variables.

The contrast tells the software which specific effect should be tested.

Always document the comparison direction when reporting log2 fold changes.

---

## 13. Understanding a DESeq2 results table

A DESeq2 results table commonly contains the following columns:

| Column | Explanation |
|---|---|
| baseMean | Average of normalised counts across all samples |
| log2FoldChange | Estimated log2 fold change |
| lfcSE | Standard error of the log2 fold change |
| stat | Wald test statistic, when using the Wald test |
| pvalue | Unadjusted p-value |
| padj | Adjusted p-value |

Example:

| Gene | baseMean | log2FoldChange | lfcSE | pvalue | padj |
|---|---:|---:|---:|---:|---:|
| Gene_A | 500 | 2.0 | 0.3 | 0.0001 | 0.001 |
| Gene_B | 200 | -1.5 | 0.4 | 0.002 | 0.010 |
| Gene_C | 80 | 0.3 | 0.5 | 0.550 | 0.700 |
| Gene_D | 20 | -2.0 | 0.8 | 0.020 | 0.080 |

These values are illustrative.

### 13.1 Interpreting baseMean

`baseMean` is the average of normalised counts across samples.

It provides an indication of the average expression level of a gene in the experiment.

It is not a fold change or a measure of statistical significance.

### 13.2 Interpreting log2FoldChange

- Positive value: increased expression in the numerator condition.
- Negative value: decreased expression in the numerator condition.
- Zero: no estimated difference.

### 13.3 Interpreting lfcSE

`lfcSE` is the standard error of the estimated log2 fold change.

A larger standard error indicates greater uncertainty in the estimated effect.

### 13.4 Interpreting pvalue

The p-value measures evidence against the null hypothesis for the individual test.

It does not account for the full multiple-testing problem by itself.

### 13.5 Interpreting padj

`padj` is the adjusted p-value.

It is commonly used to identify genes passing an FDR threshold.

For example:

```text
padj < 0.05
```

A gene passing this threshold is considered statistically significant under the selected procedure and analysis assumptions.

---

## 14. Statistical significance versus biological significance

Statistical significance and biological significance are different concepts.

### Statistical significance

Statistical significance describes the strength of evidence against the null hypothesis under the statistical model.

It is commonly assessed using an adjusted p-value.

### Biological significance

Biological significance considers whether the size and direction of an expression change are meaningful in the context of the biological question.

For example:

- A gene may show a statistically significant but very small expression change.
- Another gene may show a large estimated change but have substantial uncertainty.
- A gene may be important because of its known role in a biological pathway, but this does not replace statistical evidence.

### Example

| Gene | log2FC | Adjusted p-value | Interpretation |
|---|---:|---:|---|
| Gene_A | 0.1 | 0.001 | Statistically significant, small estimated change |
| Gene_B | 2.5 | 0.200 | Large estimated change, not statistically significant at FDR 0.05 |
| Gene_C | -1.5 | 0.010 | Statistically significant decrease |

A useful interpretation considers both effect size and statistical evidence.

Do not select genes based on fold change alone or adjusted p-value alone without considering the biological question.

---

## 15. Overview of DESeq2 and edgeR statistical approaches

DESeq2 and edgeR are widely used R packages for differential expression analysis.

Both use negative binomial-based methods for RNA-seq count data.

### DESeq2

DESeq2 includes:

- Size-factor estimation.
- Dispersion estimation.
- Negative binomial generalised linear models.
- Wald tests and likelihood ratio tests.
- Multiple-testing adjustment.
- Independent filtering.
- Log2 fold-change shrinkage options.

A typical workflow:

```r
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_metadata,
  design = ~ Condition
)

dds <- DESeq(dds)

res <- results(dds)
```

### edgeR

edgeR includes:

- TMM normalisation.
- Negative binomial models.
- Dispersion estimation.
- Generalised linear models.
- Quasi-likelihood testing.
- Multiple-testing adjustment.

A simplified workflow:

```r
library(edgeR)

y <- DGEList(
  counts = count_matrix,
  group = sample_metadata$Condition
)

keep <- filterByExpr(y)

y <- y[keep, , keep.lib.sizes = FALSE]

y <- calcNormFactors(y)

design <- model.matrix(
  ~ group,
  data = y$samples
)

y <- estimateDisp(y, design)

fit <- glmQLFit(y, design)

qlf <- glmQLFTest(
  fit,
  coef = 2
)

topTags(qlf)
```

### Comparison

| Feature | DESeq2 | edgeR |
|---|---|---|
| Input | Raw counts | Raw counts |
| Count model | Negative binomial | Negative binomial |
| Normalisation | Median of ratios | TMM |
| Dispersion estimation | Gene-wise estimates moderated using a fitted trend | Common, trended and tagwise estimates |
| Statistical testing | Wald test or likelihood ratio test | Likelihood ratio or quasi-likelihood approaches |
| Multiple-testing correction | Yes | Yes |

Both packages are suitable for many bulk RNA-seq differential expression analyses.

The best choice depends on the study design, workflow requirements and analysis objectives.

---

## 16. Important limitations of differential expression analysis

Differential expression analysis is powerful, but its conclusions depend on the quality of the experiment and the assumptions of the statistical model.

### 16.1 Insufficient biological replication

Too few biological replicates can make it difficult to estimate biological variability.

This reduces the reliability and power of statistical testing.

### 16.2 Batch effects

Technical differences between sample-processing batches can influence expression measurements.

If batch information is available, it should be recorded in the metadata and considered during experimental design and analysis.

### 16.3 Confounding

If two variables are completely confounded, their individual effects cannot be reliably separated.

For example, if every control sample is processed in one batch and every treated sample in another, the treatment effect cannot be distinguished from the batch effect using that design alone.

### 16.4 Low expression

Genes with very low counts may provide limited evidence for differential expression.

Appropriate filtering can improve the analysis.

### 16.5 Outlier samples

An unusual sample can influence estimated expression differences.

Sample-level QC and outlier investigation are important before interpreting results.

### 16.6 RNA-seq measures relative abundance

Conventional RNA-seq normalisation estimates relative expression.

It does not automatically determine absolute transcript molecules per cell.

### 16.7 Differential expression does not establish causation

A gene showing differential expression between two conditions is associated with the observed difference.

This alone does not prove that the gene caused the biological change.

Further experiments are required to investigate causality.

### 16.8 Differential expression does not identify the mechanism

A list of differentially expressed genes does not automatically reveal the underlying biological mechanism.

Further analysis may include:

- Gene Ontology enrichment.
- Pathway enrichment.
- Gene set enrichment analysis.
- Protein interaction networks.
- Functional experiments.
- Independent validation.

---

## 17. Practical checklist before differential expression analysis

Use this checklist before starting a statistical analysis.

### Experimental design

- [ ] Biological replicates are identified correctly.
- [ ] Technical replicates are not treated as independent biological samples.
- [ ] Experimental conditions are clearly defined.
- [ ] Relevant batch variables are recorded.
- [ ] Paired or repeated-measurement structures are identified.
- [ ] The design formula reflects the experimental structure.

### Input data

- [ ] Raw gene-level counts are available.
- [ ] Count matrix contains genes as rows and samples as columns.
- [ ] Sample identifiers match the metadata.
- [ ] Count values are non-negative whole numbers for conventional read-count data.
- [ ] No annotation columns have been included as count columns.
- [ ] The reference genome and annotation are documented.

### Statistical analysis

- [ ] Appropriate normalisation is performed.
- [ ] Low-count filtering is considered.
- [ ] Biological variability is accounted for.
- [ ] The correct contrast is specified.
- [ ] Multiple-testing correction is applied.
- [ ] Effect sizes and adjusted p-values are interpreted together.

### Interpretation

- [ ] Positive and negative log2 fold changes are interpreted in the correct direction.
- [ ] Significant genes are assessed in biological context.
- [ ] Potential outliers are investigated.
- [ ] Limitations are documented.
- [ ] Findings are not interpreted as proof of causation.

---

## 18. Key takeaways

1. Differential expression analysis identifies genes whose expression differs between conditions.
2. Biological replicates are essential for estimating biological variability.
3. Technical replicates do not replace biological replicates.
4. RNA-seq counts are commonly modelled using the negative binomial distribution.
5. Dispersion describes variability beyond the Poisson sampling variation.
6. Fold change describes the magnitude of an expression difference.
7. Log2 fold change represents increases and decreases on a symmetric logarithmic scale.
8. P-values measure evidence against the null hypothesis but do not account for all genes tested.
9. Adjusted p-values and FDR are important for genome-wide differential expression analysis.
10. Low-count filtering can improve the efficiency and power of statistical testing.
11. Contrasts specify the comparison being tested.
12. Experimental design must account for relevant variables such as batch and pairing.
13. Statistical significance and biological significance are not the same.
14. Differential expression does not establish causation.

---

## 19. Further reading and documentation

- [DESeq2 Bioconductor vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)
- [DESeq2 publication: Love, Huber and Anders (2014)](https://doi.org/10.1186/s13059-014-0550-8)
- [edgeR Bioconductor package](https://bioconductor.org/packages/release/bioc/html/edgeR.html)
- [edgeR User's Guide](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)
- [Bioconductor RNA-seq workflow](https://bioconductor.org/help/course-materials/2015/SeattleApr2015/B04.1_RNASeqLab.html)

---

**End of Chapter 12**
