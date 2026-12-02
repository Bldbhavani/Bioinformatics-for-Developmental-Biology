
# Chapter 07: Differential DNA Methylation Analysis Between Biological Conditions

## 1. Introduction

After extracting methylation information from bisulfite sequencing data, the next step is to identify differences in DNA methylation between biological conditions.

This process is called **differential methylation analysis**.

It helps identify genomic positions or regions that show different methylation levels between groups.

Examples of biological comparisons include:

- Control versus treated cells.
- Healthy versus diseased tissues.
- Early versus late developmental stages.
- Embryonic versus adult tissues.
- Wild-type versus genetically modified cells.
- Differentiated versus pluripotent stem cells.

Differential methylation analysis can identify changes associated with gene regulation, cell identity and developmental transitions.

This chapter covers:

1. Differential methylation concepts.
2. CpG-level and region-level comparisons.
3. Methylated and unmethylated count matrices.
4. Biological replicates and experimental design.
5. Coverage filtering.
6. Statistical testing.
7. Differentially methylated positions.
8. Differentially methylated regions.
9. DMR analysis tools.
10. Visualisation and interpretation.
11. Multiple-testing correction.
12. Common errors and best practices.

---

## 2. What Is Differential DNA Methylation?

Differential DNA methylation analysis identifies genomic positions or regions where methylation differs between experimental conditions.

Consider two groups:

```text
Control:

CpG_001 = 80% methylation

Treatment:

CpG_001 = 30% methylation
```

The difference is:

\[
\text{Difference} = 30-80=-50
\]

The methylation level decreases by 50 percentage points in the treatment group.

### 2.1 Example: Multiple CpG positions

| CpG | Control methylation | Treatment methylation |
|---|---:|---:|
| CpG_001 | 80% | 30% |
| CpG_002 | 70% | 25% |
| CpG_003 | 90% | 40% |
| CpG_004 | 20% | 75% |

Interpretation:

- CpG_001, CpG_002 and CpG_003 show lower methylation in treatment.
- CpG_004 shows higher methylation in treatment.

These are illustrative values, not experimental results.

### 2.2 Why is differential methylation analysis useful?

It can help investigate:

- Developmental epigenetic changes.
- Gene regulatory mechanisms.
- Disease-associated methylation patterns.
- Cell differentiation.
- Tissue-specific epigenetic states.
- Responses to environmental or experimental treatments.

A methylation difference does not automatically demonstrate a change in gene expression or prove a regulatory mechanism.

---

## 3. Differentially Methylated Positions and Regions

Differential methylation analysis can be performed at different genomic scales.

### 3.1 Differentially Methylated Positions (DMPs)

A DMP is an individual cytosine position showing a statistically supported methylation difference between conditions.

Example:

```text
chr1:100000

Control methylation:   80%
Treatment methylation: 25%
```

This position may be identified as differentially methylated if the statistical evidence and analysis criteria support the difference.

### 3.2 Differentially Methylated Regions (DMRs)

A DMR is a genomic region containing a group of cytosines with a coordinated methylation difference between conditions.

Example:

```text
Promoter region:

CpG_001: 80% -> 30%
CpG_002: 75% -> 25%
CpG_003: 85% -> 35%
CpG_004: 90% -> 40%
```

The region shows a consistent reduction in methylation.

### 3.3 DMP versus DMR

| Feature | DMP | DMR |
|---|---|---|
| Analysis level | Individual cytosine | Genomic region |
| Genomic scale | Single position | Multiple positions |
| Interpretation | Local methylation difference | Regional methylation pattern |
| Main output | Position and statistical result | Region coordinates and statistical result |

A DMR is not simply a list of nearby DMPs. Region-level methods account for the structure of methylation measurements across genomic positions.

---

## 4. Biological Replicates and Experimental Design

Biological replication is essential for reliable differential methylation analysis.

### 4.1 What is a biological replicate?

A biological replicate represents an independent biological sample from the experimental population.

For example:

```text
Control:
Control_01
Control_02
Control_03

Treatment:
Treatment_01
Treatment_02
Treatment_03
```

These samples represent three biological replicates per condition, assuming they are independently collected experimental units.

### 4.2 Technical versus biological replicates

| Biological replicate | Technical replicate |
|---|---|
| Independent biological sample | Repeated measurement of the same biological material |
| Captures biological variability | Captures technical variability |
| Supports condition-level inference | Does not replace biological replication |

Sequencing the same DNA sample multiple times does not create additional biological replicates.

### 4.3 Why are replicates important?

Biological replicates help estimate:

- Variation within each condition.
- Consistency of methylation changes.
- Uncertainty around group differences.
- Statistical significance.

A comparison with only one sample per condition cannot reliably estimate biological variation.

Two biological replicates per group are generally weak for robust inference. More replication is preferable when feasible, with sample size determined by study design and expected variability.

### 4.4 Consider important covariates

Record relevant information such as:

- Age.
- Sex, where biologically relevant.
- Tissue type.
- Developmental stage.
- Cell composition.
- Treatment batch.
- DNA extraction batch.
- Sequencing batch.
- Experimental date.

These variables can influence observed methylation patterns.

### 4.5 Cell composition

A tissue sample may contain multiple cell populations.

For example, a tissue sample containing epithelial, stromal and immune cells may show a methylation difference because the proportions of these cell populations changed.

This does not necessarily mean that methylation changed within each cell type.

Where possible, use purified cell populations, cell-composition estimates or appropriate experimental designs.

---

## 5. Preparing Methylation Data for Differential Analysis

Differential methylation analysis requires more than a percentage matrix.

The analysis should retain:

- Methylated read counts.
- Unmethylated read counts.
- Coverage.
- Genomic coordinates.
- Sample identifiers.
- Experimental conditions.

### 5.1 Example data structure

| CpG | Sample | Condition | Methylated | Unmethylated |
|---|---|---|---:|---:|
| CpG_001 | Control_01 | Control | 80 | 20 |
| CpG_001 | Control_02 | Control | 75 | 25 |
| CpG_001 | Treatment_01 | Treatment | 30 | 70 |
| CpG_001 | Treatment_02 | Treatment | 25 | 75 |

### 5.2 Why retain raw counts?

Two sites can have the same methylation percentage but very different coverage.

For example:

```text
Site A:

Methylated = 8
Unmethylated = 2
Methylation = 80%
Coverage = 10
```

```text
Site B:

Methylated = 800
Unmethylated = 200
Methylation = 80%
Coverage = 1000
```

The estimated methylation percentage is the same, but the amount of sequencing evidence differs.

Count-based statistical methods can account for coverage and sampling variability.

Do not discard methylated and unmethylated counts after calculating percentages.

---

## 6. Create an Illustrative Methylation Dataset in R

This section creates a small example dataset for learning the basic workflow.

The values are simulated for demonstration and are not real sequencing results.

### 6.1 Create sample metadata

```r
sample_metadata <- data.frame(
  Sample = c(
    "Control_01",
    "Control_02",
    "Control_03",
    "Treatment_01",
    "Treatment_02",
    "Treatment_03"
  ),

  Condition = c(
    "Control",
    "Control",
    "Control",
    "Treatment",
    "Treatment",
    "Treatment"
  )
)

sample_metadata$Condition <- factor(
  sample_metadata$Condition,
  levels = c("Control", "Treatment")
)

sample_metadata
```

### 6.2 Create methylated counts

Rows represent CpG positions and columns represent samples.

```r
methylated_counts <- matrix(
  c(
    80, 75, 78, 30, 25, 28,
    70, 68, 72, 25, 30, 28,
    20, 25, 22, 75, 80, 78,
    50, 55, 52, 50, 48, 53,
    90, 85, 88, 85, 80, 82
  ),

  nrow = 5,
  byrow = TRUE
)

rownames(methylated_counts) <- paste0(
  "CpG_00",
  1:5
)

colnames(methylated_counts) <- sample_metadata$Sample
```

### 6.3 Create unmethylated counts

```r
unmethylated_counts <- matrix(
  c(
    20, 25, 22, 70, 75, 72,
    30, 32, 28, 75, 70, 72,
    80, 75, 78, 25, 20, 22,
    50, 45, 48, 50, 52, 47,
    10, 15, 12, 15, 20, 18
  ),

  nrow = 5,
  byrow = TRUE
)

rownames(unmethylated_counts) <- rownames(
  methylated_counts
)

colnames(unmethylated_counts) <- sample_metadata$Sample
```

### 6.4 Inspect both matrices

```r
methylated_counts
```

```r
unmethylated_counts
```

### 6.5 Calculate coverage

```r
coverage_counts <-
  methylated_counts +
  unmethylated_counts
```

### 6.6 Calculate methylation percentages

```r
methylation_percentages <-
  100 * methylated_counts /
  coverage_counts
```

Inspect:

```r
round(methylation_percentages, 2)
```

---

## 7. Calculate Group-Level Methylation Differences

For descriptive analysis, calculate mean methylation percentages within each condition.

### 7.1 Identify control samples

```r
control_samples <- sample_metadata$Sample[
  sample_metadata$Condition == "Control"
]
```

### 7.2 Identify treatment samples

```r
treatment_samples <- sample_metadata$Sample[
  sample_metadata$Condition == "Treatment"
]
```

### 7.3 Calculate control means

```r
control_mean <- rowMeans(
  methylation_percentages[
    ,
    control_samples,
    drop = FALSE
  ]
)
```

### 7.4 Calculate treatment means

```r
treatment_mean <- rowMeans(
  methylation_percentages[
    ,
    treatment_samples,
    drop = FALSE
  ]
)
```

### 7.5 Calculate methylation differences

```r
methylation_difference <-
  treatment_mean - control_mean
```

### 7.6 Create a summary table

```r
methylation_summary <- data.frame(
  CpG = rownames(methylated_counts),

  Control_Mean = control_mean,

  Treatment_Mean = treatment_mean,

  Difference = methylation_difference
)

methylation_summary
```

### 7.7 Interpret the difference

The difference is calculated as:

\[
\Delta\beta =
\beta_{\text{Treatment}}
-
\beta_{\text{Control}}
\]

Where beta represents the methylation proportion.

Interpretation:

- Positive difference: higher methylation in treatment.
- Negative difference: lower methylation in treatment.
- Difference near zero: similar average methylation.

For percentages, a change from 80% to 30% is a difference of -50 percentage points.

Do not describe this as a 50% relative decrease unless calculating relative change explicitly.

---

## 8. Coverage Filtering Before Differential Analysis

Low-coverage positions may produce unstable methylation estimates.

Filtering can help remove poorly supported measurements.

### 8.1 Calculate coverage for every CpG and sample

```r
coverage_counts
```

### 8.2 Apply a minimum coverage threshold

For demonstration, retain CpGs with at least five reads in every sample.

```r
keep_cpg <- rowSums(
  coverage_counts >= 5
) == ncol(coverage_counts)
```

### 8.3 Filter the count matrices

```r
filtered_methylated <- methylated_counts[
  keep_cpg,
  ,
  drop = FALSE
]

filtered_unmethylated <- unmethylated_counts[
  keep_cpg,
  ,
  drop = FALSE
]
```

### 8.4 Inspect the number of retained positions

```r
nrow(methylated_counts)

nrow(filtered_methylated)
```

### 8.5 Important filtering considerations

The minimum coverage threshold must be selected according to:

- Sequencing depth.
- Experimental design.
- Assay type.
- Number of biological replicates.
- Downstream statistical method.

A filter requiring coverage in every sample can remove positions with missing measurements in one sample.

Alternative strategies may retain positions covered in a sufficient proportion of biological replicates.

Do not use an arbitrary threshold without assessing its effect on the data.

---

## 9. Statistical Approaches for Differential Methylation

Several statistical approaches are available.

The choice depends on the data structure and the scientific question.

### 9.1 Beta-binomial models

Methylated and unmethylated read counts can be modelled using beta-binomial approaches.

The beta-binomial distribution accounts for extra variability beyond a simple binomial model.

This is useful because biological samples can show greater variation than expected from read sampling alone.

### 9.2 Logistic regression

A binomial logistic regression model can analyse methylated and unmethylated counts.

However, a simple binomial model assumes a particular relationship between the observations and may underestimate variability when biological heterogeneity is present.

Models should account for biological replication and relevant covariates.

### 9.3 Linear models on methylation proportions

Some methods transform methylation proportions and use linear models.

These approaches may be useful in particular settings, but their assumptions and treatment of coverage must be evaluated.

### 9.4 Tool comparison

| Tool | Main purpose | Data type |
|---|---|---|
| DSS | Differential methylation and DMR detection | Bisulfite sequencing counts |
| methylKit | Methylation comparison and DMR analysis | Bisulfite sequencing coverage |
| bsseq | Methylation smoothing and regional analysis | Bisulfite sequencing data |
| DMRcate | DMR identification, commonly for array methylation data | Methylation array data |
| limma | Linear modelling, including methylation array analysis | Appropriate transformed or normalised measurements |

Do not treat these tools as interchangeable.

For example, DMRcate is commonly used for array-based methylation analysis, whereas DSS and methylKit support bisulfite sequencing workflows.

---

## 10. Differential Methylation Analysis Using DSS

DSS is a Bioconductor package for differential methylation analysis using bisulfite sequencing data.

It uses statistical models that account for biological variability.

Documentation:

https://bioconductor.org/packages/DSS/

### 10.1 Install DSS

```r
if (!requireNamespace(
  "BiocManager",
  quietly = TRUE
)) {
  install.packages("BiocManager")
}

BiocManager::install("DSS")
```

### 10.2 Load the package

```r
library(DSS)
```

### 10.3 Understand the input format

DSS requires methylated and total read counts associated with genomic positions.

A typical data structure includes:

- Chromosome.
- Genomic position.
- Number of methylated reads.
- Total read coverage.

The following example demonstrates the expected structure.

```r
example_dss_data <- data.frame(
  chr = c(
    "chr1",
    "chr1",
    "chr1"
  ),

  pos = c(
    100,
    200,
    300
  ),

  N = c(
    100,
    100,
    100
  ),

  X = c(
    80,
    40,
    20
  )
)

example_dss_data
```

Where:

- `chr` represents chromosome.
- `pos` represents genomic position.
- `N` represents total coverage.
- `X` represents methylated read count.

This is a demonstration of the input structure, not a complete differential analysis.

### 10.4 Create a BSseq object

A BSseq object stores methylation counts and genomic coordinates.

For actual analysis, create one object per biological sample and combine them according to the package workflow.

The following example uses a small illustrative dataset.

```r
library(DSS)
library(bsseq)

example_bs <- makeBSseqData(
  list(
    data.frame(
      chr = c("chr1", "chr1", "chr1"),
      pos = c(100, 200, 300),
      N = c(100, 100, 100),
      X = c(80, 40, 20)
    ),

    data.frame(
      chr = c("chr1", "chr1", "chr1"),
      pos = c(100, 200, 300),
      N = c(100, 100, 100),
      X = c(75, 45, 25)
    ),

    data.frame(
      chr = c("chr1", "chr1", "chr1"),
      pos = c(100, 200, 300),
      N = c(100, 100, 100),
      X = c(30, 70, 75)
    ),

    data.frame(
      chr = c("chr1", "chr1", "chr1"),
      pos = c(100, 200, 300),
      N = c(100, 100, 100),
      X = c(25, 65, 80)
    )
  ),

  sampleNames = c(
    "Control_01",
    "Control_02",
    "Treatment_01",
    "Treatment_02"
  )
)
```

The first two samples represent the control group and the last two represent the treatment group.

### 10.5 Define group membership

```r
group <- c(
  "Control",
  "Control",
  "Treatment",
  "Treatment"
)
```

### 10.6 Perform differential methylation testing

```r
dml_results <- DMLtest(
  example_bs,
  group1 = c(1, 2),
  group2 = c(3, 4),
  smoothing = FALSE
)
```

The example uses only two biological replicates per group and is intended to demonstrate the workflow.

Such a small design provides limited power and should not be treated as a strong experimental design recommendation.

### 10.7 Inspect the results

```r
head(dml_results)
```

DSS reports position-level statistical results.

Depending on the package version, output fields include methylation estimates, differences and statistical evidence.

Consult the installed package documentation for the exact result structure.

### 10.8 Identify candidate differentially methylated positions

```r
dml_results <- callDML(
  dml_results,
  p.threshold = 0.001
)
```

The threshold is illustrative.

For a genome-wide analysis, use multiple-testing-aware significance criteria and report effect sizes as well as adjusted statistical evidence.

### 10.9 Identify differentially methylated regions

```r
dmr_results <- callDMR(
  dml_results,
  p.threshold = 0.001,
  delta = 0.1,
  minlen = 50,
  minCG = 3
)
```

The parameters control regional calling criteria.

Their interpretation and exact behaviour depend on the DSS version.

Review the package documentation before using these settings in a real experiment.

### 10.10 Inspect DMR results

```r
head(dmr_results)
```

Typical regional information includes:

- Chromosome.
- Start position.
- End position.
- Number of CpG sites.
- Methylation difference.
- Statistical significance.

A region should be interpreted in relation to its genomic annotation and biological context.

---

## 11. Differential Methylation Analysis Using methylKit

methylKit is another widely used package for bisulfite sequencing methylation analysis.

It supports methylation data import, filtering, normalisation, differential methylation testing and regional analysis.

Documentation:

https://bioconductor.org/packages/methylKit/

### 11.1 Install methylKit

```r
if (!requireNamespace(
  "BiocManager",
  quietly = TRUE
)) {
  install.packages("BiocManager")
}

BiocManager::install("methylKit")
```

### 11.2 Load the package

```r
library(methylKit)
```

### 11.3 Understand the input format

A typical methylKit coverage file contains:

```text
chromosome
start
end
methylated_count
unmethylated_count
```

For example:

```text
chr1  100  100  80  20
chr1  200  200  40  60
chr1  300  300  20  80
```

Use the exact format expected by the import function and confirm how coordinates are interpreted.

### 11.4 Import coverage files

The following example assumes that four appropriately formatted coverage files are available.

```r
file.list <- list(
  "Control_01.bismark.cov",
  "Control_02.bismark.cov",
  "Treatment_01.bismark.cov",
  "Treatment_02.bismark.cov"
)
```

Import:

```r
myobj <- methRead(
  file.list,
  sample.id = c(
    "Control_01",
    "Control_02",
    "Treatment_01",
    "Treatment_02"
  ),

  assembly = "GRCh38",

  treatment = c(
    0,
    0,
    1,
    1
  ),

  context = "CpG",

  pipeline = "bismarkCoverage"
)
```

The assembly name should match the reference genome actually used.

### 11.5 Inspect the imported object

```r
myobj
```

### 11.6 Filter low-coverage positions

```r
filtered_obj <- filterByCoverage(
  myobj,
  lo.count = 5,
  lo.perc = NULL,
  hi.count = NULL,
  hi.perc = 99.9
)
```

These are example filtering parameters.

The lower and upper coverage filters should be selected based on the experimental data and analysis plan.

### 11.7 Normalise coverage

```r
normalised_obj <- normalizeCoverage(
  filtered_obj
)
```

Coverage normalisation addresses differences in sequencing coverage between samples.

It does not correct all sources of biological or technical variation.

### 11.8 Unite CpG positions across samples

```r
meth_united <- unite(
  normalised_obj,
  destrand = FALSE
)
```

This creates a combined methylation object containing genomic positions represented across samples according to the selected settings.

Check whether strand combination is appropriate for the assay and analysis.

### 11.9 Perform differential methylation analysis

```r
meth_diff <- calculateDiffMeth(
  meth_united
)
```

This performs differential methylation testing using the selected methylKit workflow.

### 11.10 Inspect results

```r
head(
  getData(meth_diff)
)
```

### 11.11 Identify significant positions

```r
significant_positions <- getMethylDiff(
  meth_diff,
  difference = 25,
  qvalue = 0.01
)
```

Here:

- `difference = 25` selects positions with an absolute methylation difference of at least 25 percentage points.
- `qvalue = 0.01` applies an adjusted significance threshold.

These are example thresholds, not universal standards.

### 11.12 Identify differentially methylated regions

methylKit provides a regional analysis function.

For example:

```r
tiles <- tileMethylCounts(
  normalised_obj,
  win.size = 1000,
  step.size = 1000,
  cov.bases = 3
)
```

This creates tiled genomic regions for regional analysis.

The window size and step size determine how genomic positions are grouped.

A separate differential analysis can then be performed on the tiled methylation object.

```r
tiles_united <- unite(
  tiles,
  destrand = FALSE
)

tiles_diff <- calculateDiffMeth(
  tiles_united
)
```

Inspect:

```r
head(
  getData(tiles_diff)
)
```

Tiling is one way to perform regional analysis. It is not identical to every DMR-calling strategy.

---

## 12. Comparing DSS and methylKit

Both packages support bisulfite sequencing analysis, but their workflows and statistical models differ.

| Feature | DSS | methylKit |
|---|---|---|
| Main input | Methylated and total read counts | Coverage files and methylation objects |
| DMP analysis | Yes | Yes |
| DMR analysis | Yes | Regional and tiled approaches |
| Biological variability | Beta-binomial modelling | Supported statistical approaches, depending on workflow |
| Data management | BSseq objects | Methylation-specific objects |
| Main use | Count-based differential methylation analysis | Flexible methylation data processing and comparison |

### Which tool should be used?

Choose based on:

- Experimental design.
- Number of biological replicates.
- Sequencing depth.
- Required statistical model.
- DMP or DMR analysis objectives.
- Compatibility with the downstream workflow.

Do not select a package solely because it produces more significant results.

---

## 13. Multiple-Testing Correction

Genome-wide methylation analysis tests many positions or regions.

Testing thousands or millions of positions increases the probability of false-positive findings.

Therefore, multiple-testing correction is essential.

### 13.1 P-value

A p-value measures how compatible the observed data are with a specified null hypothesis under the model assumptions.

A small p-value provides evidence against the null hypothesis.

### 13.2 False Discovery Rate (FDR)

FDR correction controls the expected proportion of false discoveries among the rejected hypotheses under the relevant procedure and assumptions.

The Benjamini-Hochberg procedure is commonly used.

### 13.3 Adjust p-values in R

```r
p_values <- c(
  0.001,
  0.02,
  0.04,
  0.15,
  0.0005
)

adjusted_p <- p.adjust(
  p_values,
  method = "BH"
)

adjusted_p
```

### 13.4 Common significance criteria

Researchers may use criteria such as:

```text
Adjusted p-value < 0.05
```

A methylation difference threshold may also be applied.

For example:

```text
Absolute methylation difference >= 10 percentage points
```

The thresholds should be defined before interpreting the results and justified by the biological question.

### 13.5 Statistical significance versus biological significance

A very small methylation difference can be statistically significant when coverage and sample size are large.

Conversely, a biologically interesting difference may not reach statistical significance in an underpowered study.

Always report:

- Effect size.
- Direction of methylation change.
- Adjusted p-value.
- Number of biological replicates.
- Coverage information.

---

## 14. Visualising Differential Methylation Results

Visualisation helps inspect methylation changes and identify patterns.

### 14.1 Methylation difference plot

```r
plot(
  methylation_summary$Control_Mean,
  methylation_summary$Treatment_Mean,

  xlab = "Control Methylation (%)",

  ylab = "Treatment Methylation (%)",

  main = "Methylation Comparison"
)

abline(
  a = 0,
  b = 1,
  lty = 2
)
```

Interpretation:

- Points above the diagonal have higher treatment methylation.
- Points below the diagonal have lower treatment methylation.
- Points close to the diagonal have similar group means.

This is a descriptive plot, not a significance test.

### 14.2 Difference distribution

```r
hist(
  methylation_summary$Difference,
  breaks = 20,

  main = "Distribution of Methylation Differences",

  xlab = "Treatment - Control (%)"
)
```

### 14.3 Heatmap of methylation values

```r
heatmap(
  methylation_percentages,

  scale = "none",

  margins = c(8, 8),

  main = "CpG Methylation Across Samples"
)
```

This exploratory heatmap displays CpG methylation values across samples.

For larger datasets, use dedicated heatmap packages and consider appropriate row and column scaling.

---

## 15. Genomic Annotation of Differentially Methylated Regions

After identifying DMRs, genomic annotation helps determine their locations relative to genes and regulatory features.

Possible annotations include:

- Promoters.
- Gene bodies.
- Exons.
- Introns.
- Enhancers.
- CpG islands.
- CpG shores.
- Intergenic regions.

### 15.1 Why annotate DMRs?

A methylation difference in a promoter may have a different potential interpretation from a difference in a repetitive region or gene body.

Annotation helps prioritise regions for further investigation.

### 15.2 GenomicRanges

Bioconductor's GenomicRanges package supports genomic interval operations.

Documentation:

https://bioconductor.org/packages/GenomicRanges/

Install:

```r
if (!requireNamespace(
  "BiocManager",
  quietly = TRUE
)) {
  install.packages("BiocManager")
}

BiocManager::install("GenomicRanges")
```

Load:

```r
library(GenomicRanges)
```

### 15.3 Create example DMR ranges

```r
dmr_ranges <- GRanges(
  seqnames = c(
    "chr1",
    "chr1",
    "chr2"
  ),

  ranges = IRanges(
    start = c(
      100000,
      200000,
      300000
    ),

    end = c(
      100500,
      200700,
      301000
    )
  )
)
```

Inspect:

```r
dmr_ranges
```

These are illustrative genomic coordinates.

### 15.4 Create promoter ranges

```r
promoter_ranges <- GRanges(
  seqnames = c(
    "chr1",
    "chr2"
  ),

  ranges = IRanges(
    start = c(
      99000,
      299000
    ),

    end = c(
      101000,
      302000
    )
  )
)
```

### 15.5 Find overlapping regions

```r
overlap_results <- findOverlaps(
  dmr_ranges,
  promoter_ranges
)
```

Inspect:

```r
overlap_results
```

This identifies DMRs overlapping the example promoter intervals.

It does not prove that the methylation differences regulate the associated genes.

### 15.6 Coordinate consistency

Before overlapping genomic intervals, confirm:

- Same genome assembly.
- Same chromosome naming convention.
- Compatible coordinate systems.
- Correct interval boundaries.

Bismark, BED files and R genomic ranges can use different coordinate conventions.

Do not assume that a coordinate can be transferred between formats without checking whether it is zero-based or one-based.

---

## 16. Biological Interpretation of Differential Methylation

Differential methylation findings must be interpreted according to genomic context.

### 16.1 Promoter methylation

In some contexts, increased promoter methylation is associated with reduced transcription.

However, this is not a universal rule.

The relationship depends on:

- Promoter structure.
- Transcription factor binding.
- Cell type.
- Gene regulation mechanisms.
- Local chromatin environment.

### 16.2 Gene-body methylation

Gene-body methylation can be associated with transcriptional activity, alternative promoter use and alternative splicing.

Its biological meaning is context-dependent.

### 16.3 Enhancer methylation

Changes in enhancer methylation may be associated with altered regulatory activity.

However, methylation alone does not establish enhancer function.

### 16.4 Repetitive DNA methylation

Methylation of repetitive sequences can contribute to maintaining genomic stability and suppressing transposable elements.

### 16.5 Developmental interpretation

During development, methylation patterns can change as cells acquire distinct identities.

For example, comparisons between pluripotent and differentiated cells may reveal methylation changes associated with lineage specification.

However, a developmental methylation difference should be interpreted alongside:

- Cell identity.
- Developmental stage.
- Gene expression.
- Chromatin accessibility.
- Regulatory element activity.

---

## 17. Integrating Methylation with RNA-seq

Methylation data become more informative when combined with gene expression measurements.

For example:

```text
Promoter methylation increases
          |
          v
Gene expression decreases
```

This may suggest a potential relationship between promoter methylation and transcriptional regulation.

However, correlation does not establish causation.

### 17.1 Example integration table

| Gene | Promoter methylation change | RNA expression change |
|---|---|---|
| Gene_A | Increased | Decreased |
| Gene_B | Decreased | Increased |
| Gene_C | Increased | Increased |
| Gene_D | No clear change | Decreased |

### 17.2 Interpretation

- Gene_A: Pattern is consistent with a possible inverse relationship.
- Gene_B: Pattern is also consistent with a possible inverse relationship.
- Gene_C: Both measurements increase, showing that methylation-expression relationships are not always inverse.
- Gene_D: Expression changes without an obvious promoter methylation difference.

### 17.3 Important considerations

Before integrating datasets, check:

- Whether samples are matched.
- Whether the same tissue or cell population was analysed.
- Whether genomic annotations use the same reference assembly.
- Whether methylation and expression measurements correspond to relevant regulatory regions.
- Whether developmental stages and conditions are comparable.

For matched samples, sample-level association analysis may be possible.

For unmatched datasets, interpretation should be more cautious.

---

## 18. Common Errors and Troubleshooting

### Error 1: Using methylation percentages without counts

Why it is problematic:

- Coverage differences are ignored.
- Sampling uncertainty is lost.
- Statistical models may not be appropriate.

Solution:

Retain methylated and unmethylated counts.

### Error 2: Treating sequencing reads as biological replicates

Why it is problematic:

Reads from the same biological sample are not independent biological experimental units.

Solution:

Use biological samples as replicates.

### Error 3: Too few biological replicates

Why it is problematic:

Biological variability cannot be estimated reliably.

Solution:

Plan adequate biological replication before sequencing.

### Error 4: Incorrect group assignment

Why it is problematic:

Samples may be compared against the wrong condition.

Solution:

Check sample metadata and group membership before running differential analysis.

### Error 5: Ignoring multiple testing

Why it is problematic:

Genome-wide analysis can generate many false-positive findings.

Solution:

Apply appropriate multiple-testing correction.

### Error 6: Interpreting every DMR as a regulatory region

Why it is problematic:

A DMR may overlap a region without having a demonstrated regulatory effect.

Solution:

Annotate DMRs and integrate additional evidence.

### Error 7: Ignoring cell composition

Why it is problematic:

Differences in cell-type proportions can produce apparent methylation differences.

Solution:

Use appropriate cell composition controls or purified populations where possible.

### Error 8: Mixing genome assemblies

Why it is problematic:

Genomic coordinates may not correspond to the same regions.

Solution:

Use a consistent genome assembly throughout the workflow.

### Error 9: Confusing percentage points with relative percentage change

Why it is problematic:

A change from 80% to 30% is a decrease of 50 percentage points, not necessarily a 50% relative decrease.

Solution:

State the calculation clearly.

---

## 19. Best Practices Checklist

Before reporting differential methylation findings:

- [ ] Confirm sample identities.
- [ ] Confirm experimental conditions.
- [ ] Check biological replicate numbers.
- [ ] Retain methylated and unmethylated counts.
- [ ] Apply appropriate coverage filtering.
- [ ] Select a statistical method suited to the experiment.
- [ ] Account for important covariates.
- [ ] Apply multiple-testing correction.
- [ ] Report methylation differences and adjusted p-values.
- [ ] Distinguish DMPs from DMRs.
- [ ] Check genomic coordinates and reference assembly.
- [ ] Annotate DMRs using suitable genomic features.
- [ ] Consider cell composition.
- [ ] Avoid treating association as causation.
- [ ] Integrate RNA-seq or chromatin data where appropriate.
- [ ] Document software versions and analysis parameters.

---

## 20. Key Takeaways

1. Differential methylation analysis identifies methylation changes between biological conditions.
2. DMPs represent individual differentially methylated cytosines.
3. DMRs represent genomic regions showing differential methylation.
4. Biological replicates are essential for reliable inference.
5. Methylated and unmethylated counts should be retained.
6. Coverage filtering helps remove poorly supported measurements.
7. DSS and methylKit are useful tools for bisulfite sequencing analysis.
8. Multiple-testing correction is essential for genome-wide analysis.
9. Genomic annotation helps interpret DMR locations.
10. Promoter methylation does not always predict gene expression.
11. Cell composition can influence methylation differences.
12. Integrating methylation with RNA-seq can provide additional biological context.

---

## 21. References and Documentation

1. DSS Bioconductor package: https://bioconductor.org/packages/DSS/
2. methylKit Bioconductor package: https://bioconductor.org/packages/methylKit/
3. bsseq Bioconductor package: https://bioconductor.org/packages/bsseq/
4. Bioconductor: https://www.bioconductor.org/
5. GenomicRanges: https://bioconductor.org/packages/GenomicRanges/
6. UCSC Genome Browser: https://genome.ucsc.edu/
7. Krueger F and Andrews SR. (2011). Bismark: a flexible aligner and methylation caller for Bisulfite-Seq applications. *Bioinformatics*.
8. Feng H, Conneely KN and Wu H. (2014). A Bayesian hierarchical model to detect differentially methylated loci from single nucleotide resolution sequencing data. *Nucleic Acids Research*.
