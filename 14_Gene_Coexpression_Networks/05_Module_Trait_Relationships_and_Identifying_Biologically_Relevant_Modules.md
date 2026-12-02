
# Chapter 05 — Module-Trait Relationships and Identifying Biologically Relevant Modules

## 1. Introduction

After identifying gene co-expression modules, the next step is to determine whether these modules are associated with biological characteristics or experimental conditions.

Examples of traits include:

- Control versus treatment.
- Healthy versus diseased tissue.
- Embryonic developmental stage.
- Age.
- Tissue type.
- Drug exposure.
- Disease severity.
- Quantitative measurements such as hormone concentration.

This analysis is called **module-trait relationship analysis**.

The objective is to identify modules whose expression patterns are associated with the biological traits being investigated.

The main steps are:

1. Prepare sample-level trait information.
2. Calculate module eigengenes.
3. Correlate module eigengenes with traits.
4. Calculate statistical significance.
5. Visualise module-trait relationships.
6. Identify biologically relevant modules.
7. Examine individual genes within selected modules.
8. Save the results for downstream analysis.

---

## 2. What Is a Module-Trait Relationship?

A module-trait relationship describes the statistical association between a gene co-expression module and a biological characteristic.

For example, consider an RNA-seq study comparing:

- Control embryos.
- Treated embryos.

Suppose WGCNA identifies five gene modules.

The turquoise module may show higher expression in treated embryos, while the blue module may show lower expression.

These associations can suggest that the modules are related to biological processes affected by treatment.

However, an association does not establish that a module causes the observed biological change.

### Example

| Module | Control | Treatment | Possible interpretation |
|---|---|---|---|
| Turquoise | Lower | Higher | Positively associated with treatment |
| Blue | Higher | Lower | Negatively associated with treatment |
| Brown | Similar | Similar | Weak association with treatment |

This table is illustrative rather than actual experimental output.

---

## 3. What Is a Module Eigengene?

A module eigengene represents the dominant expression pattern of genes belonging to a module.

It is calculated using principal component analysis.

The first principal component of the standardised expression profiles is used as the module eigengene.

For example, suppose a turquoise module contains 100 genes.

Instead of analysing all 100 genes individually, the module eigengene summarises their dominant shared expression pattern across samples.

### Why are module eigengenes useful?

They allow researchers to:

- Represent an entire module using one expression profile.
- Compare modules with biological traits.
- Identify modules associated with experimental conditions.
- Examine similarities between modules.
- Prioritise modules for further investigation.

### Important distinction

A module eigengene is not the average expression of all genes in a module.

It is a principal component derived from their expression profiles.

---

## 4. Prepare the Expression Data and Module Assignments

This chapter continues from Chapter 04.

The following objects are assumed to be available:

- `datExpr`: normalised expression matrix with samples in rows and genes in columns.
- `merged_colors`: final module colour assigned to each gene.
- `merged_MEs`: module eigengene matrix from Chapter 04.

Load the saved module detection results:

```r
library(WGCNA)

network_data <- readRDS(
  "results/WGCNA_network_construction.rds"
)

module_data <- readRDS(
  "results/WGCNA_module_detection.rds"
)

datExpr <- network_data$expression

module_colors <- module_data$final_modules
```

Check the dimensions:

```r
dim(datExpr)

length(module_colors)

table(module_colors)
```

The number of module assignments must equal the number of genes in `datExpr`.

Check the gene ordering:

```r
length(colnames(datExpr))

length(module_colors)
```

If the module vector was generated using the same expression matrix and gene order, the assignments should correspond directly.

### Recalculate module eigengenes

For a reproducible workflow, calculate the eigengenes from the final module assignments:

```r
ME_list <- moduleEigengenes(
  datExpr,
  colors = module_colors
)

MEs <- ME_list$eigengenes
```

Inspect the matrix:

```r
head(MEs)

dim(MEs)
```

Each row represents a sample.

Each column represents a module eigengene.

---

## 5. Prepare Sample Metadata

Module-trait analysis requires biological information for each sample.

This information is generally stored in a sample metadata table.

For example:

| Sample | Condition | Developmental stage |
|---|---|---|
| Sample_01 | Control | Stage_1 |
| Sample_02 | Control | Stage_1 |
| Sample_03 | Control | Stage_2 |
| Sample_04 | Treatment | Stage_1 |
| Sample_05 | Treatment | Stage_2 |

The metadata must correspond exactly to the samples in the expression matrix.

### 5.1 Load metadata

```r
sample_metadata <- read.csv(
  "metadata/sample_metadata.csv",
  row.names = 1
)
```

Inspect the metadata:

```r
head(sample_metadata)

str(sample_metadata)
```

Check sample names:

```r
rownames(datExpr)

rownames(sample_metadata)
```

### 5.2 Align metadata with expression data

This is an essential step.

The sample order must be identical in both objects.

```r
sample_metadata <- sample_metadata[
  rownames(datExpr),
  ,
  drop = FALSE
]
```

Verify the alignment:

```r
identical(
  rownames(datExpr),
  rownames(sample_metadata)
)
```

Expected result:

```text
TRUE
```

If the result is `FALSE`, stop and investigate the sample identifiers before calculating correlations.

Also check for missing metadata:

```r
any(is.na(sample_metadata))
```

A missing value in a trait may reduce the number of samples available for a particular correlation.

---

## 6. Convert Categorical Traits into Numeric Variables

Correlation analysis requires numeric trait variables.

Categorical variables such as Control and Treatment must therefore be encoded numerically.

### 6.1 Binary trait encoding

For a simple two-group comparison:

```r
sample_metadata$Treatment_status <- ifelse(
  sample_metadata$Condition == "Treatment",
  1,
  0
)
```

The coding is:

| Condition | Numeric value |
|---|---:|
| Control | 0 |
| Treatment | 1 |

This allows the module eigengene to be correlated with treatment status.

### 6.2 Why does binary encoding work?

A positive correlation indicates that the module eigengene tends to increase with the treatment indicator.

A negative correlation indicates that the module eigengene tends to decrease with the treatment indicator.

The interpretation depends on the selected reference group and the coding direction.

### 6.3 Encode multiple categorical groups

Suppose the experiment contains three developmental stages:

- Stage_1.
- Stage_2.
- Stage_3.

Do not encode them as 1, 2 and 3 and automatically interpret them as a continuous variable.

That coding imposes an ordered numerical relationship.

Instead, use indicator variables:

```r
sample_metadata$Stage_2 <- as.numeric(
  sample_metadata$Developmental_stage == "Stage_2"
)

sample_metadata$Stage_3 <- as.numeric(
  sample_metadata$Developmental_stage == "Stage_3"
)
```

Stage_1 is represented by zero in both columns.

This is a one-hot or dummy-variable representation with Stage_1 as the reference category.

For unordered categorical traits, dummy variables are generally more appropriate than arbitrary numerical labels.

### 6.4 Encode continuous traits

Continuous measurements can generally remain numeric.

Examples:

```r
sample_metadata$Age <- as.numeric(
  sample_metadata$Age
)

sample_metadata$Hormone_level <- as.numeric(
  sample_metadata$Hormone_level
)
```

Inspect the resulting data:

```r
str(sample_metadata)
```

---

## 7. Select Traits for Analysis

Do not automatically use every metadata column.

Select variables that are biologically relevant and sufficiently measured.

For example:

```r
trait_data <- sample_metadata[
  ,
  c(
    "Treatment_status",
    "Age",
    "Hormone_level"
  ),
  drop = FALSE
]
```

Inspect the selected traits:

```r
head(trait_data)

summary(trait_data)
```

Confirm that all selected columns are numeric:

```r
sapply(
  trait_data,
  is.numeric
)
```

Remove variables that have no variation.

For example, if every sample belongs to the same treatment group, treatment status cannot be meaningfully correlated with module eigengenes.

```r
trait_data <- trait_data[
  ,
  sapply(
    trait_data,
    function(x) {
      length(unique(na.omit(x))) > 1
    }
  ),
  drop = FALSE
]
```

Also examine missingness and sample counts for each trait before analysis.

---

## 8. Calculate Module-Trait Correlations

The next step is to calculate correlations between module eigengenes and biological traits.

Pearson correlation is commonly used for this purpose.

The correlation coefficient ranges from -1 to +1.

| Correlation | Interpretation |
|---:|---|
| +1 | Perfect positive correlation |
| +0.5 | Moderate positive correlation |
| 0 | No linear correlation |
| -0.5 | Moderate negative correlation |
| -1 | Perfect negative correlation |

### 8.1 Calculate correlations

```r
module_trait_cor <- cor(
  MEs,
  trait_data,
  use = "pairwise.complete.obs",
  method = "pearson"
)
```

Inspect the results:

```r
module_trait_cor
```

The rows represent module eigengenes.

The columns represent biological traits.

### 8.2 Example interpretation

Suppose the results contain:

| Module | Treatment status |
|---|---:|
| MEblue | -0.72 |
| MEbrown | 0.15 |
| MEturquoise | 0.81 |

Possible interpretation:

- The blue module is negatively associated with treatment.
- The brown module has a weak association.
- The turquoise module is positively associated with treatment.

These values are illustrative.

A correlation coefficient alone does not establish statistical significance or biological importance.

---

## 9. Calculate Statistical Significance

A correlation coefficient describes the strength and direction of an association.

A p-value helps assess the statistical evidence against a null hypothesis of no correlation.

WGCNA provides the `corPvalueStudent()` function for calculating approximate p-values for correlations under its assumptions.

### 9.1 Calculate p-values

```r
nSamples <- nrow(datExpr)

module_trait_pvalue <- corPvalueStudent(
  module_trait_cor,
  nSamples
)
```

Inspect the p-values:

```r
module_trait_pvalue
```

### 9.2 Why use the number of samples?

The uncertainty of a correlation estimate depends partly on the number of observations.

A correlation calculated from a small number of samples is generally less precise than the same correlation calculated from a larger number of independent samples.

### 9.3 Important statistical considerations

The approximate p-values assume that the correlation test is appropriate for the data.

Consider:

- Sample independence.
- Outliers.
- Distribution of the variables.
- Number of biological replicates.
- Missing observations.
- Multiple testing.

If a trait contains missing values, pairwise correlations may use different sample counts.

For a rigorous analysis, calculate the effective sample size for each module-trait pair and use an appropriate test.

Do not assume that the total number of rows is the valid sample count for every pair when missing observations are present.

---

## 10. Correct for Multiple Testing

When several modules are tested against several traits, many statistical tests are performed.

This increases the chance of obtaining apparently significant results by chance.

Multiple-testing correction is therefore important.

A commonly used method is the Benjamini-Hochberg false discovery rate procedure.

### 10.1 Apply FDR correction

```r
module_trait_fdr <- matrix(
  p.adjust(
    as.vector(module_trait_pvalue),
    method = "BH"
  ),
  nrow = nrow(module_trait_pvalue),
  ncol = ncol(module_trait_pvalue),
  dimnames = dimnames(module_trait_pvalue)
)
```

Inspect adjusted p-values:

```r
module_trait_fdr
```

### 10.2 Interpretation

| Adjusted p-value | Interpretation |
|---:|---|
| Below 0.05 | Often treated as statistically significant |
| 0.05–0.10 | May be considered suggestive in some exploratory analyses |
| Above 0.10 | Does not meet these illustrative thresholds |

The threshold should be defined before interpreting results and in the context of the study.

FDR correction does not eliminate the need to examine effect sizes and biological relevance.

---

## 11. Create a Module-Trait Results Table

It is useful to combine correlation coefficients and adjusted p-values in one table.

```r
module_trait_results <- data.frame(
  Module = rep(
    rownames(module_trait_cor),
    times = ncol(module_trait_cor)
  ),
  Trait = rep(
    colnames(module_trait_cor),
    each = nrow(module_trait_cor)
  ),
  Correlation = as.vector(module_trait_cor),
  P_value = as.vector(module_trait_pvalue),
  FDR = as.vector(module_trait_fdr)
)
```

Inspect the results:

```r
head(module_trait_results)
```

Sort by adjusted p-value:

```r
module_trait_results <- module_trait_results[
  order(module_trait_results$FDR),
]
```

Inspect the strongest statistical associations:

```r
head(module_trait_results, 10)
```

Save the table:

```r
write.csv(
  module_trait_results,
  "results/module_trait_relationships.csv",
  row.names = FALSE
)
```

---

## 12. Visualise Module-Trait Relationships

A heatmap is commonly used to visualise module-trait correlations.

The heatmap displays:

- Rows: module eigengenes.
- Columns: biological traits.
- Cell values: correlation coefficients.
- Cell colours: positive or negative associations.

WGCNA provides `labeledHeatmap()` for this purpose.

### 12.1 Prepare correlation labels

```r
textMatrix <- paste(
  signif(module_trait_cor, 2),
  "\n(",
  signif(module_trait_fdr, 2),
  ")",
  sep = ""
)

dim(textMatrix) <- dim(module_trait_cor)
```

The text displays:

- Correlation coefficient.
- FDR-adjusted p-value in parentheses.

### 12.2 Plot the heatmap

```r
labeledHeatmap(
  Matrix = module_trait_cor,
  xLabels = colnames(trait_data),
  yLabels = rownames(module_trait_cor),
  ySymbols = rownames(module_trait_cor),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 0.7,
  zlim = c(-1, 1),
  main = "Module-Trait Relationships"
)
```

Save the plot:

```r
png(
  "plots/module_trait_heatmap.png",
  width = 1400,
  height = 1000,
  res = 150
)

labeledHeatmap(
  Matrix = module_trait_cor,
  xLabels = colnames(trait_data),
  yLabels = rownames(module_trait_cor),
  ySymbols = rownames(module_trait_cor),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 0.7,
  zlim = c(-1, 1),
  main = "Module-Trait Relationships"
)

dev.off()
```

### 12.3 How to interpret the heatmap

A positive correlation indicates that the module eigengene increases as the numeric trait increases.

A negative correlation indicates that the eigengene tends to decrease as the numeric trait increases.

A stronger absolute correlation indicates a stronger linear association.

The FDR value provides information about statistical evidence after multiple-testing correction.

Do not interpret a positive correlation as proof that every gene in the module is upregulated in every treated sample.

The eigengene represents the dominant module expression pattern, not identical behaviour by every gene.

---

## 13. Identify Biologically Relevant Modules

Modules can be prioritised using several considerations:

1. Strength of module-trait correlation.
2. Direction of association.
3. FDR-adjusted p-value.
4. Biological relevance of the trait.
5. Stability of the module.
6. Gene content.
7. Replication in independent datasets.

A statistically significant module is not automatically biologically important.

Similarly, a module with a moderate correlation may still be biologically interesting, particularly in a small or heterogeneous dataset.

### 13.1 Select modules using FDR

For example, identify module-trait relationships with an FDR below 0.05:

```r
significant_relationships <- subset(
  module_trait_results,
  FDR < 0.05
)
```

Inspect the results:

```r
significant_relationships
```

This is an example threshold.

The analysis plan should specify the chosen threshold.

### 13.2 Prioritise by correlation strength

For exploratory ranking:

```r
module_trait_results$Absolute_correlation <- abs(
  module_trait_results$Correlation
)

ranked_relationships <- module_trait_results[
  order(
    module_trait_results$FDR,
    -module_trait_results$Absolute_correlation
  ),
]
```

Inspect:

```r
head(ranked_relationships, 10)
```

This ranks results primarily by FDR and then by absolute correlation.

It should not replace biological interpretation.

---

## 14. Examine Module Expression Across Conditions

A module-trait heatmap provides a summary of association.

It is also useful to visualise module eigengene values across experimental groups.

For example:

```r
boxplot(
  MEs$MEturquoise ~ sample_metadata$Condition,
  xlab = "Condition",
  ylab = "Turquoise Module Eigengene",
  main = "Turquoise Module Expression Pattern"
)
```

This code assumes that a module named `MEturquoise` exists.

Check the actual eigengene names first:

```r
colnames(MEs)
```

If the selected module does not exist, replace the example with an available module name.

### 14.1 Interpretation

The boxplot shows how the module eigengene distribution differs between groups.

Look for:

- Differences in median eigengene values.
- Variation within each group.
- Outlying samples.
- Overlap between conditions.

The visual pattern should be interpreted alongside the correlation results and the study design.

---

## 15. Examine Individual Genes Within a Relevant Module

After identifying a module associated with a trait, researchers may examine its individual genes.

For example, suppose the turquoise module is associated with treatment.

Extract the genes assigned to it:

```r
selected_module <- "turquoise"

genes_in_module <- final_gene_modules$Gene[
  final_gene_modules$Module == selected_module
]
```

If the object `final_gene_modules` is not available, recreate it:

```r
final_gene_modules <- data.frame(
  Gene = colnames(datExpr),
  Module = module_colors
)
```

Check the selected genes:

```r
head(genes_in_module)

length(genes_in_module)
```

These genes can be used for:

- Functional enrichment analysis.
- Gene ontology analysis.
- Pathway analysis.
- Hub gene identification.
- Literature-based biological interpretation.
- Independent expression validation.

A module associated with a trait should be investigated as a group rather than relying on one gene alone.

---

## 16. Module Membership and Gene Significance

Two useful gene-level measures are:

1. Module membership.
2. Gene significance.

These help prioritise genes within biologically relevant modules.

### 16.1 Module membership

Module membership is also called kME.

It measures the correlation between a gene's expression profile and a module eigengene.

A high absolute kME indicates that the gene is strongly associated with the expression pattern represented by that module eigengene.

For example:

```r
module_membership <- cor(
  datExpr,
  MEs,
  use = "pairwise.complete.obs"
)
```

Inspect the matrix:

```r
head(module_membership)
```

Rows represent genes.

Columns represent module eigengenes.

### 16.2 Gene significance

Gene significance measures the association between an individual gene's expression and a particular trait.

For a numeric trait:

```r
gene_significance <- cor(
  datExpr,
  sample_metadata["Treatment_status"],
  use = "pairwise.complete.obs"
)
```

Inspect:

```r
head(gene_significance)
```

A high absolute correlation indicates a stronger association between the gene and the selected trait.

Gene significance should be interpreted in the context of sample size, experimental design and multiple testing.

### 16.3 Compare module membership and gene significance

Genes with high module membership and high gene significance may be useful candidates for further investigation.

They are often prioritised when searching for genes that are both:

- Strongly associated with a module.
- Strongly associated with a biological trait.

These measurements are associations, not proof of biological function or causal regulation.

---

## 17. Calculate Module Membership for a Selected Module

For example, calculate the relationship between each gene and the turquoise module eigengene.

```r
selected_ME <- MEs$MEturquoise

turquoise_membership <- cor(
  datExpr,
  selected_ME,
  use = "pairwise.complete.obs"
)
```

Extract the gene membership values:

```r
turquoise_membership <- data.frame(
  Gene = colnames(datExpr),
  kME = as.numeric(turquoise_membership)
)
```

Sort genes by absolute module membership:

```r
turquoise_membership <- turquoise_membership[
  order(
    abs(turquoise_membership$kME),
    decreasing = TRUE
  ),
]
```

Inspect the top genes:

```r
head(turquoise_membership, 20)
```

These are candidate highly connected or strongly module-associated genes.

High kME alone does not establish that a gene is a network hub under every definition.

---

## 18. Visualise Module Membership and Gene Significance

A scatterplot can show the relationship between module membership and gene significance.

For the turquoise module:

```r
selected_module <- "turquoise"

selected_ME_name <- paste0(
  "ME",
  selected_module
)

selected_ME <- MEs[[selected_ME_name]]

module_genes <- module_colors == selected_module

kME <- cor(
  datExpr[, module_genes, drop = FALSE],
  selected_ME,
  use = "pairwise.complete.obs"
)

GS <- cor(
  datExpr[, module_genes, drop = FALSE],
  sample_metadata$Treatment_status,
  use = "pairwise.complete.obs"
)

plot(
  abs(kME[, 1]),
  abs(GS[, 1]),
  xlab = "Module Membership |kME|",
  ylab = "Gene Significance |GS|",
  main = "Module Membership vs Gene Significance"
)
```

### Interpretation

Genes in the upper-right region have:

- High absolute module membership.
- High absolute gene significance.

These genes may be prioritised for downstream investigation.

The plot does not demonstrate that the genes regulate the trait.

---

## 19. Important Considerations for Experimental Design

Module-trait relationships depend strongly on the quality of the experimental design.

### 19.1 Biological replicates

Biological replicates are independent biological samples.

For example, three independently collected embryo samples are biological replicates if they represent independent experimental units.

Multiple sequencing libraries from the same biological sample are not automatically independent biological replicates.

### 19.2 Small sample sizes

Correlation estimates are unstable when the number of samples is small.

A large correlation coefficient in a small dataset may be driven by one or two samples.

WGCNA and module-trait analysis are generally more reliable when supported by sufficient independent biological samples.

There is no universal minimum sample number that guarantees reliable results.

### 19.3 Confounding variables

A module may correlate with treatment because treatment is associated with another variable.

Examples include:

- Batch.
- Age.
- Sex.
- Developmental stage.
- Tissue composition.
- Sequencing centre.

If treatment and batch are completely confounded, their independent effects cannot be separated statistically.

### 19.4 Repeated or paired samples

If samples are paired or collected repeatedly from the same biological subject, ordinary Pearson correlation may not account for the dependence between observations.

The study structure should be considered when selecting statistical methods.

### 19.5 Cell composition

Bulk RNA-seq expression can change because the proportions of cell types change.

A module associated with a condition may therefore reflect altered tissue composition rather than a transcriptional response within a specific cell type.

Consider cell composition when interpreting tissue-level co-expression networks.

---

## 20. Correlation Is Not Causation

A module-trait relationship identifies statistical association.

It does not prove that the module causes the phenotype.

For example:

A module may be positively correlated with embryo developmental stage.

This does not establish that every gene in the module directly controls embryo development.

The association may reflect:

- A shared upstream regulatory process.
- Changes in cell composition.
- A developmental response.
- A downstream consequence of the phenotype.
- Other unmeasured variables.

Further experiments and independent evidence are required to establish biological mechanisms.

---

## 21. Complete Module-Trait Analysis Workflow

The following workflow assumes:

- `datExpr` contains normalised expression values.
- `module_colors` contains final module assignments.
- `sample_metadata.csv` contains sample-level metadata.
- Samples in the expression matrix and metadata can be matched using their identifiers.

```r
# ==========================================
# WGCNA Module-Trait Analysis
# ==========================================

library(WGCNA)

options(stringsAsFactors = FALSE)

# 1. Load network and module results

network_data <- readRDS(
  "results/WGCNA_network_construction.rds"
)

module_data <- readRDS(
  "results/WGCNA_module_detection.rds"
)

datExpr <- network_data$expression

module_colors <- module_data$final_modules

# 2. Check gene assignments

stopifnot(
  length(module_colors) == ncol(datExpr)
)

# 3. Calculate module eigengenes

ME_list <- moduleEigengenes(
  datExpr,
  colors = module_colors
)

MEs <- orderMEs(
  ME_list$eigengenes
)

# 4. Load sample metadata

sample_metadata <- read.csv(
  "metadata/sample_metadata.csv",
  row.names = 1
)

# 5. Align sample metadata

stopifnot(
  all(rownames(datExpr) %in% rownames(sample_metadata))
)

sample_metadata <- sample_metadata[
  rownames(datExpr),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(datExpr),
    rownames(sample_metadata)
  )
)

# 6. Encode treatment status

sample_metadata$Treatment_status <- ifelse(
  sample_metadata$Condition == "Treatment",
  1,
  0
)

# 7. Select traits

trait_data <- sample_metadata[
  ,
  "Treatment_status",
  drop = FALSE
]

# 8. Check trait values

stopifnot(
  all(is.finite(trait_data$Treatment_status))
)

stopifnot(
  length(unique(trait_data$Treatment_status)) > 1
)

# 9. Calculate module-trait correlations

module_trait_cor <- cor(
  MEs,
  trait_data,
  use = "pairwise.complete.obs",
  method = "pearson"
)

# 10. Calculate p-values

module_trait_pvalue <- corPvalueStudent(
  module_trait_cor,
  nSamples = nrow(datExpr)
)

# 11. Apply multiple-testing correction

module_trait_fdr <- matrix(
  p.adjust(
    as.vector(module_trait_pvalue),
    method = "BH"
  ),
  nrow = nrow(module_trait_pvalue),
  ncol = ncol(module_trait_pvalue),
  dimnames = dimnames(module_trait_pvalue)
)

# 12. Create results table

module_trait_results <- data.frame(
  Module = rep(
    rownames(module_trait_cor),
    times = ncol(module_trait_cor)
  ),
  Trait = rep(
    colnames(module_trait_cor),
    each = nrow(module_trait_cor)
  ),
  Correlation = as.vector(module_trait_cor),
  P_value = as.vector(module_trait_pvalue),
  FDR = as.vector(module_trait_fdr)
)

# 13. Sort results

module_trait_results <- module_trait_results[
  order(module_trait_results$FDR),
]

# 14. Save results

write.csv(
  module_trait_results,
  "results/module_trait_relationships.csv",
  row.names = FALSE
)

# 15. Create heatmap labels

textMatrix <- paste(
  signif(module_trait_cor, 2),
  "\n(",
  signif(module_trait_fdr, 2),
  ")",
  sep = ""
)

dim(textMatrix) <- dim(module_trait_cor)

# 16. Save module-trait heatmap

png(
  "plots/module_trait_heatmap.png",
  width = 1400,
  height = 1000,
  res = 150
)

labeledHeatmap(
  Matrix = module_trait_cor,
  xLabels = colnames(trait_data),
  yLabels = rownames(module_trait_cor),
  ySymbols = rownames(module_trait_cor),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 0.7,
  zlim = c(-1, 1),
  main = "Module-Trait Relationships"
)

dev.off()

# 17. Identify FDR-significant associations

significant_relationships <- subset(
  module_trait_results,
  FDR < 0.05
)

write.csv(
  significant_relationships,
  "results/significant_module_trait_relationships.csv",
  row.names = FALSE
)

# 18. Save analysis objects

saveRDS(
  list(
    module_eigengenes = MEs,
    module_trait_cor = module_trait_cor,
    module_trait_pvalue = module_trait_pvalue,
    module_trait_fdr = module_trait_fdr,
    module_trait_results = module_trait_results,
    significant_relationships = significant_relationships
  ),
  "results/WGCNA_module_trait_analysis.rds"
)
```

**Important statistical limitation:** The example uses a single numeric treatment indicator and approximate correlation p-values. It assumes independent samples and complete trait measurements. If there are missing observations, repeated measurements, paired samples, covariates or complex experimental designs, use an analysis that explicitly accounts for those features. The example is not a substitute for a design-specific statistical model.

---

## 22. Common Errors and Troubleshooting

| Problem | Possible reason | Solution |
|---|---|---|
| Correlation calculation fails | Non-numeric trait columns | Convert categorical traits into suitable numeric indicators |
| Sample alignment returns FALSE | Different sample ordering or identifiers | Match metadata rows to expression matrix row names |
| Module eigengene names differ | Different module assignments or package behaviour | Inspect `colnames(MEs)` |
| Correlations are unexpectedly high | Outliers or confounding | Inspect sample-level expression and metadata |
| No significant relationships | Weak associations, small sample size or multiple-testing burden | Examine effect sizes and study design |
| Many significant relationships | Multiple testing or correlated traits | Apply FDR correction and interpret cautiously |
| Heatmap labels are incorrect | Correlation and p-value matrix dimensions differ | Check dimensions and dimnames |
| Trait correlation cannot be calculated | Trait has no variation | Remove or redesign the uninformative trait |
| Module eigengenes contain missing values | Missing or problematic expression values | Check expression data and module composition |
| Different modules show similar trait relationships | Correlated module eigengenes | Examine module similarity and consider biological overlap |

---

## 23. Best Practices

1. Match sample metadata to expression data before analysis.
2. Use sample-level biological traits.
3. Encode categorical traits appropriately.
4. Do not treat unordered categories as continuous variables.
5. Calculate module eigengenes using final module assignments.
6. Examine correlation coefficients and p-values together.
7. Correct for multiple testing.
8. Report the number of independent biological samples.
9. Investigate outliers and confounding variables.
10. Consider batch and cell-composition effects.
11. Examine module gene content before assigning biological meaning.
12. Validate important module-trait relationships independently.
13. Avoid interpreting correlation as causation.
14. Save module-trait results and analysis settings.

---

## 24. Key Concepts to Remember

| Term | Meaning |
|---|---|
| Module-trait relationship | Association between a module eigengene and a biological trait |
| Module eigengene | First principal component of a module's expression profiles |
| Pearson correlation | Measures linear association between two variables |
| Correlation coefficient | Measures strength and direction of association |
| P-value | Statistical evidence against a null hypothesis |
| FDR | False discovery rate adjustment for multiple testing |
| Module membership | Correlation between a gene and a module eigengene |
| Gene significance | Association between an individual gene and a trait |
| Confounding | A variable associated with both the trait and observed expression pattern |
| Biological replicate | An independent biological experimental unit |

---

## 25. Chapter Summary

This chapter explained how to identify gene co-expression modules associated with biological characteristics.

The main topics included:

1. Preparing sample metadata.
2. Encoding categorical and continuous traits.
3. Calculating module eigengenes.
4. Calculating module-trait correlations.
5. Calculating statistical significance.
6. Correcting p-values using FDR.
7. Visualising module-trait relationships.
8. Prioritising biologically relevant modules.
9. Calculating module membership and gene significance.
10. Understanding experimental design limitations.
11. Interpreting module-trait associations.
12. Saving reproducible analysis results.

The key principle is that module-trait analysis helps identify groups of co-expressed genes associated with biological conditions.

The next step is to investigate the biological functions and pathways represented by these modules.

---

## 26. References and Documentation

### Software documentation

- WGCNA:
  https://cran.r-project.org/package=WGCNA

- WGCNA tutorials:
  https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/

### Important publications

- Langfelder P, Horvath S. (2008). WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics*, 9, 559.
  https://doi.org/10.1186/1471-2105-9-559

- Zhang B, Horvath S. (2005). A general framework for weighted gene co-expression network analysis. *Statistical Applications in Genetics and Molecular Biology*, 4(1).
  https://doi.org/10.2202/1544-6115.1128
