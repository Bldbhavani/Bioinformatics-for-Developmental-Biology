
# 15. Integrated Bioinformatics Practical

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Organise a complete R bioinformatics analysis.
- Import biological datasets into R.
- Inspect and validate sample metadata.
- Perform basic data quality checks.
- Clean and transform biological data.
- Calculate descriptive statistics.
- Perform statistical comparisons.
- Apply multiple-testing correction.
- Visualise gene expression results.
- Interpret biological findings.
- Save analysis results and figures.
- Organise an analysis for reproducibility.

---

## 2. Introduction

Bioinformatics analysis usually involves several connected steps.

A typical analysis workflow includes:

1. Obtaining biological data.
2. Importing data into R.
3. Inspecting data structure.
4. Checking data quality.
5. Cleaning and preprocessing.
6. Performing statistical analysis.
7. Visualising results.
8. Interpreting biological findings.
9. Exporting results.
10. Documenting the workflow.

In this practical, we will simulate a small gene expression experiment and analyse it using R.

The dataset is artificial. It is designed to practise the analysis workflow and does not represent experimental or clinical findings.

### Research question

Does a treatment change the expression of genes compared with a control condition?

We will investigate:

- Gene expression across biological samples.
- Differences between control and treated groups.
- Statistical significance.
- Effect sizes.
- Visual patterns in gene expression.

---

## 3. Create the project directory

Open Ubuntu and navigate to the directory where you keep your R projects.

For example:

```bash
cd ~
```

Create a project directory:

```bash
mkdir Integrated_Bioinformatics_Practical
```

Navigate into it:

```bash
cd Integrated_Bioinformatics_Practical
```

Create folders for the analysis:

```bash
mkdir data
mkdir scripts
mkdir results
mkdir figures
mkdir reports
```

Check the directory structure:

```bash
tree
```

If `tree` is not installed:

```bash
sudo apt update

sudo apt install tree
```

The project should look like this:

```text
Integrated_Bioinformatics_Practical/
|
|-- data/
|
|-- scripts/
|
|-- results/
|
|-- figures/
|
|-- reports/
```

### Purpose of each folder

| Folder | Purpose |
|---|---|
| data | Input datasets and metadata |
| scripts | R scripts used for analysis |
| results | Statistical and processed results |
| figures | Exported plots |
| reports | Analysis summaries and reports |

---

## 4. Set up the R environment

Open RStudio and create a new R project inside:

```text
Integrated_Bioinformatics_Practical/
```

Create a new R script:

```text
scripts/01_integrated_analysis.R
```

### 4.1 Install required packages

We will use:

- `tidyverse` for data manipulation and visualisation.
- `readr` for importing and exporting data.
- `ggplot2` for plots.
- `pheatmap` for expression heatmaps.

Install the packages:

```r
install.packages("tidyverse")

install.packages("pheatmap")
```

### 4.2 Load the packages

```r
library(tidyverse)

library(pheatmap)
```

### 4.3 Check package availability

```r
packageVersion("tidyverse")

packageVersion("ggplot2")

packageVersion("pheatmap")
```

---

## 5. Generate an artificial gene expression dataset

In a real project, expression data may come from:

- RNA sequencing.
- Microarray experiments.
- Quantitative PCR.
- Other gene expression assays.

For this practical, we will generate an artificial expression matrix.

### 5.1 Define genes and samples

```r
set.seed(123)

genes <- paste0(
  "Gene_",
  1:100
)

samples <- paste0(
  "Sample_",
  1:12
)
```

We have:

- 100 genes.
- 12 biological samples.

### 5.2 Create sample metadata

```r
metadata <- data.frame(

  Sample = samples,

  Condition = rep(
    c("Control", "Treated"),
    each = 6
  )

)
```

Inspect the metadata:

```r
head(metadata)

str(metadata)

table(metadata$Condition)
```

Our experiment contains:

- 6 control samples.
- 6 treated samples.

Each sample represents an independent simulated biological unit.

### 5.3 Generate the expression matrix

```r
expression_matrix <- matrix(

  rnorm(
    100 * 12,
    mean = 100,
    sd = 20
  ),

  nrow = 100,

  ncol = 12

)
```

Assign gene and sample names:

```r
rownames(expression_matrix) <- genes

colnames(expression_matrix) <- samples
```

### 5.4 Introduce treatment-associated changes

We will simulate increased expression in some genes and decreased expression in others.

```r
treated_samples <- metadata$Sample[
  metadata$Condition == "Treated"
]
```

Increase expression in the first 10 genes:

```r
expression_matrix[
  1:10,
  treated_samples
] <- expression_matrix[
  1:10,
  treated_samples
] + 40
```

Decrease expression in the next 10 genes:

```r
expression_matrix[
  11:20,
  treated_samples
] <- expression_matrix[
  11:20,
  treated_samples
] - 30
```

This gives us three groups of genes:

- Genes 1–10: simulated increased expression.
- Genes 11–20: simulated decreased expression.
- Genes 21–100: no deliberately introduced treatment shift.

The random variation means the observed differences will not be identical across genes.

### 5.5 Inspect the matrix

```r
dim(expression_matrix)

expression_matrix[1:5, 1:5]
```

Expected dimensions:

```text
100 12
```

This means:

- 100 rows representing genes.
- 12 columns representing samples.

---

## 6. Save the artificial input data

In a reproducible project, input data should be saved separately from analysis results.

### 6.1 Save the expression matrix

```r
write.csv(

  expression_matrix,

  "data/expression_matrix.csv"

)
```

### 6.2 Save the metadata

```r
write.csv(

  metadata,

  "data/sample_metadata.csv",

  row.names = FALSE

)
```

We now have two input files:

```text
data/
|
|-- expression_matrix.csv
|
|-- sample_metadata.csv
```

---

## 7. Import the data into R

Although the data are currently available in memory, we will import them again to practise a typical analysis workflow.

### 7.1 Import the expression matrix

```r
expression_data <- read.csv(

  "data/expression_matrix.csv",

  row.names = 1,

  check.names = FALSE

)
```

### 7.2 Import the sample metadata

```r
sample_metadata <- read.csv(

  "data/sample_metadata.csv",

  stringsAsFactors = FALSE

)
```

### 7.3 Inspect the imported data

```r
head(expression_data)

head(sample_metadata)
```

Check the dimensions:

```r
dim(expression_data)

dim(sample_metadata)
```

Check the data types:

```r
str(expression_data)

str(sample_metadata)
```

---

## 8. Perform initial data quality checks

Before statistical analysis, examine the imported data.

### 8.1 Check missing values

```r
sum(is.na(expression_data))

sum(is.na(sample_metadata))
```

### 8.2 Check duplicate gene names

```r
sum(duplicated(rownames(expression_data)))
```

### 8.3 Check duplicate sample names

```r
sum(duplicated(sample_metadata$Sample))
```

### 8.4 Check sample matching

The sample names in the expression matrix should match the metadata.

```r
all(
  colnames(expression_data) ==
  sample_metadata$Sample
)
```

If this returns:

```text
TRUE
```

the sample order matches.

If it returns `FALSE`, investigate the sample identifiers and reorder the metadata before proceeding.

For example:

```r
sample_metadata <- sample_metadata[
  match(
    colnames(expression_data),
    sample_metadata$Sample
  ),
]
```

Check again:

```r
all(
  colnames(expression_data) ==
  sample_metadata$Sample
)
```

### 8.5 Check expression value ranges

```r
summary(
  as.vector(
    as.matrix(expression_data)
  )
)
```

This helps identify unusual values.

### 8.6 Important note about quality control

Real sequencing data require more specialised quality control.

For example:

- FASTQ quality scores.
- Read quality distribution.
- Adapter contamination.
- Mapping percentage.
- Library size.
- Gene detection.
- Sample outliers.
- Batch effects.

A simple expression matrix inspection does not replace these checks.

---

## 9. Convert the expression data into a matrix

Many bioinformatics functions expect a numerical matrix.

```r
expression_matrix <- as.matrix(
  expression_data
)
```

Check its structure:

```r
class(expression_matrix)

dim(expression_matrix)

typeof(expression_matrix)
```

Check whether values are numerical:

```r
is.numeric(expression_matrix)
```

---

## 10. Calculate descriptive statistics

Descriptive statistics help us understand the data before formal statistical testing.

### 10.1 Calculate mean expression

```r
gene_means <- rowMeans(
  expression_matrix
)
```

### 10.2 Calculate standard deviation

```r
gene_sd <- apply(

  expression_matrix,

  1,

  sd

)
```

### 10.3 Create a summary table

```r
gene_summary <- data.frame(

  Gene = rownames(expression_matrix),

  Mean_Expression = gene_means,

  SD_Expression = gene_sd

)
```

Inspect the results:

```r
head(gene_summary)
```

### 10.4 Identify highly expressed genes

```r
gene_summary <- gene_summary %>%

  arrange(
    desc(Mean_Expression)
  )
```

Display the top 10:

```r
head(
  gene_summary,
  10
)
```

---

## 11. Visualise the expression data

Visualisation helps identify patterns and possible differences between samples.

### 11.1 Boxplot of sample expression

Convert the matrix into long format:

```r
expression_long <- as.data.frame(
  expression_matrix
) %>%

  rownames_to_column(
    "Gene"
  ) %>%

  pivot_longer(

    cols = -Gene,

    names_to = "Sample",

    values_to = "Expression"

  )
```

Add sample metadata:

```r
expression_long <- expression_long %>%

  left_join(
    sample_metadata,
    by = "Sample"
  )
```

Create a boxplot:

```r
ggplot(

  expression_long,

  aes(
    x = Sample,
    y = Expression,
    fill = Condition
  )

) +

  geom_boxplot() +

  theme_classic() +

  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  ) +

  labs(
    title = "Expression Distribution Across Samples",
    x = "Sample",
    y = "Expression"
  )
```

### 11.2 Mean expression by condition

```r
condition_summary <- expression_long %>%

  group_by(Condition) %>%

  summarise(

    Mean_Expression = mean(Expression),

    SD_Expression = sd(Expression),

    .groups = "drop"

  )
```

Inspect:

```r
condition_summary
```

Visualise:

```r
ggplot(

  condition_summary,

  aes(
    x = Condition,
    y = Mean_Expression
  )

) +

  geom_col() +

  labs(
    title = "Mean Expression by Condition",
    x = "Condition",
    y = "Mean Expression"
  ) +

  theme_classic()
```

This plot summarises expression across all genes. It should not be interpreted as a gene-specific differential expression analysis.

---

## 12. Calculate differential expression using a simple model

For this artificial dataset, we will use a linear model separately for each gene.

The purpose is to practise:

- Comparing two conditions.
- Extracting model coefficients.
- Calculating p-values.
- Applying multiple-testing correction.

**Important:** This is an educational analysis of simulated continuous measurements. It is not the recommended method for analysing raw RNA-seq counts.

### 12.1 Create a result table

```r
results <- data.frame(

  Gene = rownames(expression_matrix),

  Mean_Control = NA_real_,

  Mean_Treated = NA_real_,

  Difference = NA_real_,

  P_Value = NA_real_

)
```

### 12.2 Calculate the group means

```r
control_samples <- sample_metadata$Sample[
  sample_metadata$Condition == "Control"
]

treated_samples <- sample_metadata$Sample[
  sample_metadata$Condition == "Treated"
]
```

```r
results$Mean_Control <- rowMeans(

  expression_matrix[
    ,
    control_samples,
    drop = FALSE
  ]

)
```

```r
results$Mean_Treated <- rowMeans(

  expression_matrix[
    ,
    treated_samples,
    drop = FALSE
  ]

)
```

Calculate the difference:

```r
results$Difference <- results$Mean_Treated -
  results$Mean_Control
```

### 12.3 Fit a model for each gene

```r
for (i in seq_len(nrow(expression_matrix))) {

  gene_values <- as.numeric(
    expression_matrix[i, ]
  )

  model_data <- data.frame(

    Expression = gene_values,

    Condition = factor(
      sample_metadata$Condition,
      levels = c("Control", "Treated")
    )

  )

  fit <- lm(
    Expression ~ Condition,
    data = model_data
  )

  results$P_Value[i] <- summary(fit)$coefficients[
    "ConditionTreated",
    "Pr(>|t|)"
  ]

}
```

The model estimates the difference between the treated and control groups for each gene.

### 12.4 Apply multiple-testing correction

```r
results$Adjusted_P_Value <- p.adjust(

  results$P_Value,

  method = "BH"

)
```

### 12.5 Calculate a simple fold-change measure

Because this artificial dataset contains positive continuous values, we can calculate the ratio of the group means:

```r
results$Fold_Change <- results$Mean_Treated /
  results$Mean_Control
```

Calculate log2 fold change:

```r
results$Log2_Fold_Change <- log2(
  results$Fold_Change
)
```

This is a simple ratio-based measure for the simulated data.

It is not a substitute for the normalisation and statistical modelling used in established RNA-seq differential expression workflows.

### 12.6 Identify genes with adjusted p-values below 0.05

```r
significant_genes <- results %>%

  filter(
    Adjusted_P_Value < 0.05
  )
```

Inspect:

```r
head(significant_genes)
```

The threshold is used here for demonstration. Statistical significance should always be interpreted alongside effect size, uncertainty and biological context.

---

## 13. Create a volcano plot

A volcano plot displays the relationship between:

- Log2 fold change.
- Statistical significance.

### 13.1 Prepare the data

```r
results$Negative_Log10_FDR <- -log10(
  pmax(
    results$Adjusted_P_Value,
    .Machine$double.xmin
  )
)
```

### 13.2 Create the volcano plot

```r
ggplot(

  results,

  aes(
    x = Log2_Fold_Change,
    y = Negative_Log10_FDR
  )

) +

  geom_point() +

  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed"
  ) +

  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +

  labs(
    title = "Volcano Plot",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value"
  ) +

  theme_classic()
```

### 13.3 Interpret the volcano plot

- Positive log2 fold change: higher expression in the treated group.
- Negative log2 fold change: lower expression in the treated group.
- Larger absolute log2 fold change: larger difference between group means.
- Higher y-axis value: smaller adjusted p-value.

The dashed lines represent illustrative thresholds.

A volcano plot should not be interpreted using fold-change thresholds alone. The statistical model and experimental design also matter.

---

## 14. Create an expression heatmap

Heatmaps help visualise expression patterns across genes and samples.

For this example, we will use the first 20 genes.

### 14.1 Extract the selected genes

```r
top_genes <- rownames(
  expression_matrix
)[1:20]
```

```r
heatmap_data <- expression_matrix[
  top_genes,
  ,
  drop = FALSE
]
```

### 14.2 Scale expression across genes

```r
heatmap_scaled <- t(
  scale(
    t(heatmap_data)
  )
)
```

This standardises each gene across samples.

The resulting values represent relative expression patterns rather than original expression measurements.

### 14.3 Create the heatmap

```r
annotation <- data.frame(

  Condition = sample_metadata$Condition

)

rownames(annotation) <- sample_metadata$Sample
```

```r
pheatmap(

  heatmap_scaled,

  annotation_col = annotation,

  scale = "none",

  main = "Gene Expression Heatmap"

)
```

---

## 15. Perform principal component analysis

Principal component analysis (PCA) is a dimensionality-reduction method.

It transforms correlated variables into a smaller number of uncorrelated components.

In gene expression analysis, PCA can help explore:

- Sample similarity.
- Sample separation.
- Major sources of variation.
- Possible batch effects.
- Unusual samples.

### 15.1 Prepare the data

PCA requires samples as rows and genes as columns.

```r
pca_input <- t(
  expression_matrix
)
```

### 15.2 Scale the data

```r
pca_model <- prcomp(

  pca_input,

  center = TRUE,

  scale. = TRUE

)
```

### 15.3 Examine the PCA results

```r
summary(pca_model)
```

### 15.4 Extract sample scores

```r
pca_scores <- as.data.frame(
  pca_model$x
)
```

Add sample metadata:

```r
pca_scores$Sample <- rownames(
  pca_scores
)
```

```r
pca_scores <- pca_scores %>%

  left_join(
    sample_metadata,
    by = "Sample"
  )
```

### 15.5 Visualise PCA

```r
ggplot(

  pca_scores,

  aes(
    x = PC1,
    y = PC2,
    colour = Condition
  )

) +

  geom_point(
    size = 3
  ) +

  labs(
    title = "PCA of Gene Expression Data",
    x = "Principal Component 1",
    y = "Principal Component 2"
  ) +

  theme_classic()
```

PCA is exploratory. Separation between groups does not by itself prove that a treatment caused the observed differences.

---

## 16. Export the analysis results

A reproducible analysis should save important outputs.

### 16.1 Save the complete differential expression table

```r
write.csv(

  results,

  "results/differential_expression_results.csv",

  row.names = FALSE

)
```

### 16.2 Save significant genes

```r
write.csv(

  significant_genes,

  "results/significant_genes.csv",

  row.names = FALSE

)
```

### 16.3 Save gene summary statistics

```r
write.csv(

  gene_summary,

  "results/gene_summary.csv",

  row.names = FALSE

)
```

---

## 17. Save figures

Figures should be exported at an appropriate resolution.

### 17.1 Save the volcano plot

```r
volcano_plot <- ggplot(

  results,

  aes(
    x = Log2_Fold_Change,
    y = Negative_Log10_FDR
  )

) +

  geom_point() +

  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed"
  ) +

  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +

  labs(
    title = "Volcano Plot",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value"
  ) +

  theme_classic()
```

```r
ggsave(

  "figures/volcano_plot.png",

  plot = volcano_plot,

  width = 8,

  height = 6,

  dpi = 300

)
```

### 17.2 Save the PCA plot

```r
pca_plot <- ggplot(

  pca_scores,

  aes(
    x = PC1,
    y = PC2,
    colour = Condition
  )

) +

  geom_point(
    size = 3
  ) +

  theme_classic()
```

```r
ggsave(

  "figures/pca_plot.png",

  plot = pca_plot,

  width = 8,

  height = 6,

  dpi = 300

)
```

---

## 18. Record software versions

Recording software and package versions helps make an analysis reproducible.

### 18.1 Record the R version

```r
R.version.string
```

### 18.2 Record package versions

```r
packageVersion("tidyverse")

packageVersion("ggplot2")

packageVersion("pheatmap")
```

### 18.3 Save session information

```r
writeLines(

  capture.output(
    sessionInfo()
  ),

  "reports/session_info.txt"

)
```

The file records information about:

- R version.
- Operating system.
- Loaded packages.
- Package versions.
- Locale and other session details.

### 18.4 Save the random seed

The random seed was set using:

```r
set.seed(123)
```

Using the same seed helps reproduce the artificial dataset generated by this practical.

---

## 19. Understand the limitations of this practical

This practical uses simulated continuous expression values.

It demonstrates an analysis structure but does not reproduce a complete RNA-seq workflow.

### 19.1 Raw RNA-seq counts

Raw RNA-seq counts are discrete sequencing counts.

They should not be analysed using ordinary linear regression on raw counts as if they were normally distributed continuous measurements.

Specialised tools include:

- DESeq2.
- edgeR.

These methods use statistical models designed for count data and account for differences in sequencing depth and biological variability.

### 19.2 Typical bulk RNA-seq workflow

A simplified bulk RNA-seq workflow is:

```text
FASTQ files
    |
    v
Quality control
    |
    v
Adapter trimming
    |
    v
Read alignment or pseudoalignment
    |
    v
Gene-level quantification
    |
    v
Count matrix
    |
    v
Sample metadata
    |
    v
Quality assessment
    |
    v
Differential expression analysis
    |
    v
Visualisation
    |
    v
Biological interpretation
```

### 19.3 Example DESeq2 design formula

A basic two-condition design:

```r
design = ~ condition
```

A design that accounts for batch:

```r
design = ~ batch + condition
```

A factorial design investigating genotype and treatment:

```r
design = ~ genotype * treatment
```

The design formula should reflect the actual experimental design.

For a real DESeq2 analysis, use:

- Raw integer gene counts.
- Correct sample metadata.
- Independent biological replicates.
- An appropriate design formula.

Do not use an already normalised expression matrix as the raw count input to DESeq2.

---

## 20. Reproducible analysis checklist

Before considering an analysis complete, check the following:

### Project organisation

- [ ] Project directory created.
- [ ] Input data stored separately.
- [ ] R scripts organised.
- [ ] Results saved separately.
- [ ] Figures exported.
- [ ] Software versions recorded.

### Data quality

- [ ] Sample identifiers checked.
- [ ] Gene identifiers checked.
- [ ] Missing values examined.
- [ ] Duplicate entries investigated.
- [ ] Metadata matched to expression data.
- [ ] Expression values inspected.

### Statistical analysis

- [ ] Research question clearly defined.
- [ ] Experimental design considered.
- [ ] Biological replicates identified.
- [ ] Appropriate statistical model selected.
- [ ] Model assumptions examined.
- [ ] Multiple-testing correction applied where needed.
- [ ] Effect sizes considered.

### Interpretation

- [ ] Figures labelled clearly.
- [ ] Statistical results interpreted correctly.
- [ ] Biological significance considered.
- [ ] Limitations documented.
- [ ] Conclusions supported by the data.

---

## 21. Common mistakes and troubleshooting

| Problem | Possible reason | Solution |
|---|---|---|
| File not found | Incorrect working directory | Check `getwd()` and file paths |
| Sample names do not match | Different sample ordering | Use `match()` to align metadata |
| Expression matrix imported as character | Non-numeric entries | Inspect columns and convert carefully |
| Missing values | Incomplete input data | Identify their source before handling |
| Duplicate gene names | Multiple entries or identifiers | Investigate before aggregation |
| Incorrect heatmap | Wrong matrix orientation | Confirm genes are rows and samples are columns |
| PCA gives an error | Non-numeric or missing values | Check matrix structure and missing values |
| No significant genes | Small effect, variability or limited power | Examine effect sizes and uncertainty |
| Too many significant genes | Multiple testing not corrected | Apply an appropriate FDR procedure |
| Results cannot be reproduced | Random seed or software versions not recorded | Record seeds and session information |

---

## 22. Key takeaways

- A bioinformatics analysis is a connected sequence of data-processing and interpretation steps.
- Good project organisation improves reproducibility.
- Sample metadata must match the expression matrix.
- Data quality should be checked before statistical analysis.
- Descriptive statistics help understand biological datasets.
- Statistical models quantify differences and relationships.
- Multiple-testing correction is important when analysing many genes.
- Volcano plots and heatmaps help explore expression patterns.
- PCA helps investigate sample-level variation.
- Results and figures should be exported systematically.
- Software and package versions should be recorded.
- Statistical methods must match the type of biological data.
- Simulated data are useful for learning but cannot replace real experimental validation.

---

## 23. Useful documentation and resources

### R and data analysis

- R Project: https://www.r-project.org/
- RStudio documentation: https://docs.posit.co/
- Tidyverse: https://www.tidyverse.org/
- ggplot2: https://ggplot2.tidyverse.org/
- pheatmap: https://cran.r-project.org/package=pheatmap

### Bulk RNA-seq analysis

- DESeq2: https://bioconductor.org/packages/DESeq2/
- edgeR: https://bioconductor.org/packages/edgeR/

### Reproducible research

- R Markdown: https://rmarkdown.rstudio.com/
- Quarto: https://quarto.org/
- Bioconductor: https://www.bioconductor.org/

---
