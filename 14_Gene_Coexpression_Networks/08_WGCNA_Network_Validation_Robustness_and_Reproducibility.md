
# Chapter 08 — WGCNA Network Validation, Robustness and Reproducibility

## 1. Introduction

Weighted Gene Co-expression Network Analysis (WGCNA) identifies groups of genes with similar expression patterns across samples.

After constructing a network, identifying modules, examining module-trait relationships, performing functional enrichment and prioritising hub genes, it is important to evaluate how reliable the results are.

A network can produce visually convincing modules even when the results are sensitive to:

- The number of samples.
- The genes selected for analysis.
- Expression normalisation.
- Outlier samples.
- Correlation method.
- Soft-thresholding power.
- Network type.
- Module detection parameters.
- Module merging thresholds.

Therefore, WGCNA results should not be accepted solely because a network contains clearly separated modules.

Network validation asks whether the identified patterns are supported by the data and whether they remain reasonably consistent under appropriate alternative analysis choices.

This chapter covers:

1. Quality checks before network construction.
2. Sample and gene outlier assessment.
3. Parameter sensitivity analysis.
4. Module preservation.
5. Network robustness.
6. Independent dataset validation.
7. Biological validation.
8. Reproducibility and reporting.

---

## 2. What Is Network Validation?

Network validation is the process of evaluating whether the network structure and biological conclusions are sufficiently reliable.

It is useful to distinguish several types of validation.

| Validation type | Main question |
|---|---|
| Data quality validation | Are the input samples and genes suitable? |
| Parameter sensitivity | Do results change substantially when analysis parameters change? |
| Module preservation | Are modules reproducible in another dataset? |
| Network robustness | Are network patterns stable under reasonable perturbations? |
| Biological validation | Are the identified modules biologically meaningful? |
| Independent validation | Are findings supported by another dataset or experiment? |
| Computational reproducibility | Can the analysis be repeated using recorded inputs and settings? |

These approaches evaluate different aspects of reliability.

A module may be statistically stable but biologically difficult to interpret. Conversely, a biologically interesting module may be poorly preserved in another dataset.

---

## 3. Recheck Input Data Quality

Before validating network results, examine the original expression data.

WGCNA is sensitive to sample quality because gene-gene correlations are calculated across samples.

A poor-quality sample can influence many correlations.

### 3.1 Check expression matrix dimensions

```r
dim(datExpr)
```

For WGCNA:

- Rows represent samples.
- Columns represent genes.

Check:

```r
head(rownames(datExpr))

head(colnames(datExpr))
```

### 3.2 Check missing values

```r
sum(is.na(datExpr))
```

Check whether any genes contain missing values:

```r
colSums(is.na(datExpr))
```

Check whether any samples contain missing values:

```r
rowSums(is.na(datExpr))
```

Large amounts of missing data can affect correlation calculations and network construction.

### 3.3 Check gene variation

Genes with little or no variation provide limited information for co-expression analysis.

Calculate gene standard deviations:

```r
gene_sd <- apply(
  datExpr,
  2,
  sd,
  na.rm = TRUE
)

summary(gene_sd)
```

Identify genes with zero variance:

```r
zero_variance_genes <- names(
  gene_sd[gene_sd == 0]
)

length(zero_variance_genes)
```

These genes should generally be removed before calculating correlations.

### 3.4 Use WGCNA quality checks

```r
gsg <- goodSamplesGenes(
  datExpr,
  verbose = 3
)

gsg$allOK
```

If the result is not `TRUE`, inspect:

```r
gsg$goodSamples

gsg$goodGenes
```

Remove flagged samples and genes only after investigating why they were flagged.

```r
datExpr_clean <- datExpr[
  gsg$goodSamples,
  gsg$goodGenes
]
```

If samples are removed, update the metadata using the same retained sample identifiers.

**Important:** `goodSamplesGenes()` is a useful technical quality check, not a complete assessment of biological sample quality.

---

## 4. Identify Sample Outliers

Sample outliers can affect correlation estimates and module detection.

Hierarchical clustering can help identify samples with unusual expression patterns.

### 4.1 Calculate sample clustering

```r
sample_tree <- hclust(
  dist(datExpr_clean),
  method = "average"
)
```

Plot:

```r
plot(
  sample_tree,
  main = "Sample Clustering",
  xlab = "",
  sub = "",
  cex = 0.8
)
```

Samples with unusually long branches may deserve further investigation.

### 4.2 Interpret the clustering tree

A sample that separates from the others may represent:

- A technical outlier.
- A sample with poor sequencing quality.
- A biological difference.
- A batch effect.
- A genuine rare biological state.

Do not automatically remove a sample because it clusters separately.

Check independent evidence such as:

- Sequencing quality.
- Library size.
- Mapping rate.
- Sample identity.
- Experimental metadata.
- Batch information.
- Known biological characteristics.

### 4.3 Compare sample clustering with metadata

```r
sample_metadata <- sample_metadata[
  rownames(datExpr_clean),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(datExpr_clean),
    rownames(sample_metadata)
  )
)
```

Compare sample positions with experimental groups and batches.

A clustering pattern dominated by batch may indicate a technical effect rather than the biological relationship of interest.

---

## 5. Parameter Sensitivity Analysis

WGCNA results depend partly on analysis parameters.

A sensitivity analysis examines whether conclusions change when reasonable alternative parameter values are used.

Parameters that may be investigated include:

- Soft-thresholding power.
- Correlation method.
- Signed versus unsigned network.
- Minimum module size.
- Module merging threshold.
- Gene filtering strategy.

### 5.1 Why perform sensitivity analysis?

Suppose a module appears strongly associated with a biological condition using one set of parameters.

If the module disappears completely after a small, reasonable change in settings, the result may be sensitive to those choices.

Sensitivity analysis helps distinguish stable patterns from parameter-dependent findings.

### 5.2 Compare soft-thresholding powers

Use `pickSoftThreshold()` to inspect candidate powers.

```r
powers <- c(
  1:10,
  seq(12, 30, by = 2)
)

sft <- pickSoftThreshold(
  datExpr_clean,
  powerVector = powers,
  networkType = "signed",
  verbose = 5
)
```

Inspect the results:

```r
head(sft$fitIndices)
```

Plot scale-free topology fit:

```r
plot(
  sft$fitIndices[, 1],
  sft$fitIndices[, 2],
  type = "b",
  xlab = "Soft Thresholding Power",
  ylab = "Scale-Free Topology Fit"
)
```

Plot mean connectivity:

```r
plot(
  sft$fitIndices[, 1],
  sft$fitIndices[, 5],
  type = "b",
  xlab = "Soft Thresholding Power",
  ylab = "Mean Connectivity"
)
```

Check the column names before using numerical column positions:

```r
colnames(sft$fitIndices)
```

Compare candidate powers rather than selecting one solely because it produces the highest scale-free fit.

A high fit accompanied by very low connectivity may not be useful.

The scale-free topology criterion is a heuristic, not proof that the network accurately represents biological relationships.

### 5.3 Compare module detection settings

For example, investigate how different minimum module sizes affect the network.

```r
min_sizes <- c(
  20,
  30,
  40,
  50
)
```

These values are illustrative.

The actual settings should reflect the dataset and biological question.

A comparison can be performed by running the module detection workflow with each setting and recording:

- Number of modules.
- Module sizes.
- Number of unassigned genes.
- Module-trait relationships.
- Module preservation in independent data.

Avoid changing many parameters simultaneously because it becomes difficult to identify which choice caused the observed differences.

---

## 6. Compare Module Assignments Across Analyses

When two WGCNA analyses use different parameter settings, their module colours may differ.

Module colours are arbitrary labels and should not be compared directly.

Instead, compare the genes assigned to each module.

### 6.1 Create module gene lists

For example, use two sets of module assignments:

```r
modules_run1 <- module_colors

modules_run2 <- alternative_module_colors
```

Check:

```r
length(modules_run1)

length(modules_run2)
```

The gene order must be identical:

```r
stopifnot(
  identical(
    names(modules_run1),
    names(modules_run2)
  )
)
```

If module vectors do not have names, first align them using the corresponding gene identifiers.

### 6.2 Calculate module overlap

For two modules, the Jaccard similarity is:

\[
J(A,B) =
\frac{|A \cap B|}{|A \cup B|}
\]

Where:

- \(A\) is the gene set in the first module.
- \(B\) is the gene set in the second module.
- The intersection represents shared genes.
- The union represents all genes appearing in either module.

A value closer to 1 indicates greater overlap.

### 6.3 Calculate Jaccard similarity in R

```r
jaccard_similarity <- function(
  genes_A,
  genes_B
) {

  intersection_size <- length(
    intersect(genes_A, genes_B)
  )

  union_size <- length(
    union(genes_A, genes_B)
  )

  if (union_size == 0) {
    return(NA_real_)
  }

  intersection_size / union_size
}
```

Example:

```r
module_A <- c(
  "Gene1",
  "Gene2",
  "Gene3",
  "Gene4"
)

module_B <- c(
  "Gene2",
  "Gene3",
  "Gene4",
  "Gene5"
)

jaccard_similarity(
  module_A,
  module_B
)
```

The result is 0.6 because three genes are shared among five unique genes.

This is a mathematical example, not an observed biological result.

### 6.4 Interpret module overlap carefully

High overlap suggests that two module definitions share many genes.

Low overlap does not necessarily mean the biological signal is absent.

A module may split into smaller modules or merge with another module when parameters change.

Also compare:

- Module eigengene patterns.
- Module-trait relationships.
- Enriched biological functions.
- Preservation statistics.

---

## 7. Module Preservation Analysis

Module preservation asks whether modules identified in one dataset retain similar network properties in another dataset.

For example:

- Dataset 1: Control samples.
- Dataset 2: Independent treatment or validation samples.

The first dataset is used to define modules.

The second dataset is used to assess whether those modules are preserved.

WGCNA provides `modulePreservation()` for this purpose.

### 7.1 What does module preservation measure?

Module preservation examines whether the relationships among genes in a module are maintained in another dataset.

It can evaluate aspects such as:

- Density preservation.
- Connectivity preservation.
- Overall module preservation.

Preservation does not mean that every gene has identical expression levels in both datasets.

A module can be preserved even when its average expression changes between conditions.

### 7.2 Prepare reference and test datasets

The reference and test expression matrices should:

- Represent comparable biological measurements.
- Use compatible gene identifiers.
- Use the same genome and annotation conventions where relevant.
- Have consistent expression processing.
- Contain sufficient samples for meaningful network estimation.

Only genes available in both datasets can be compared.

Example:

```r
common_genes <- intersect(
  colnames(reference_data),
  colnames(test_data)
)
```

Subset both datasets:

```r
reference_common <- reference_data[
  ,
  common_genes,
  drop = FALSE
]

test_common <- test_data[
  ,
  common_genes,
  drop = FALSE
]
```

Make the gene order identical:

```r
test_common <- test_common[
  ,
  colnames(reference_common),
  drop = FALSE
]

stopifnot(
  identical(
    colnames(reference_common),
    colnames(test_common)
  )
)
```

### 7.3 Create reference module labels

Use module assignments from the reference network.

```r
reference_colors <- reference_module_colors

names(reference_colors) <- colnames(
  reference_common
)
```

Check:

```r
length(reference_colors)

length(common_genes)
```

Make sure the labels correspond to the common genes in exactly the same order.

```r
reference_colors <- reference_colors[
  colnames(reference_common)
]
```

### 7.4 Run module preservation

```r
multiExpr <- list(
  Reference = list(
    data = reference_common
  ),
  Test = list(
    data = test_common
  )
)
```

Create the module colour list:

```r
colorList <- list(
  Reference = reference_colors
)
```

Run preservation:

```r
preservation_results <- modulePreservation(
  multiExpr,
  colorList,
  referenceNetworks = 1,
  nPermutations = 200,
  randomSeed = 123,
  verbose = 3
)
```

The number of permutations shown is illustrative.

More permutations generally provide more stable estimates but require additional computation time.

For a final analysis, choose a permutation count appropriate for the dataset, computational resources and reporting requirements.

### 7.5 Extract preservation statistics

```r
preservation_summary <- preservation_results$preservation$z
```

Inspect:

```r
names(preservation_summary)
```

The returned object contains statistics organised by reference and test datasets.

Extract the relevant summary after checking the actual object structure:

```r
preservation_summary[
  ["Reference.Test"]
]
```

The exact object names depend on the dataset labels supplied to `multiExpr`.

Use:

```r
str(
  preservation_results,
  max.level = 3
)
```

to inspect the complete result structure.

### 7.6 Interpret Zsummary

The Zsummary statistic combines evidence about module preservation.

Commonly used interpretive guidelines are:

| Zsummary | General interpretation |
|---:|---|
| Below 2 | Little evidence of preservation |
| 2 to 10 | Weak to moderate evidence |
| Above 10 | Strong evidence of preservation |

These are guidelines, not universal biological thresholds.

Zsummary can be influenced by module size and the number of genes.

Small modules may have limited statistical power.

### 7.7 Interpret medianRank

MedianRank provides a relative ranking of module preservation.

A lower medianRank indicates stronger relative preservation compared with other modules.

Unlike Zsummary, it is less directly dependent on module size.

It should still be interpreted in the context of the complete preservation analysis.

### Important distinction

Preservation does not demonstrate that a module has the same biological function in every condition.

It indicates that certain network properties are maintained.

---

## 8. Validate Modules in Independent Datasets

Independent datasets can provide evidence that network findings are not restricted to one sample collection.

For example, a module associated with embryonic development in one RNA-seq dataset could be examined in another dataset involving a comparable developmental stage or biological condition.

### 8.1 Independent validation strategies

Possible approaches include:

1. Reconstructing a network in an independent dataset.
2. Testing module preservation.
3. Calculating module eigengenes using the original module gene sets.
4. Examining whether module eigengenes associate with comparable traits.
5. Comparing enriched biological functions.
6. Examining expression patterns of candidate hub genes.

### 8.2 Check gene overlap

```r
common_genes <- intersect(
  colnames(reference_data),
  colnames(validation_data)
)

length(common_genes)
```

A low overlap may limit validation.

Check whether important module genes are represented:

```r
module_gene_overlap <- intersect(
  reference_module_genes,
  common_genes
)

length(module_gene_overlap)
```

Report the number and proportion of module genes available for validation.

### 8.3 Calculate an eigengene-like score in validation data

One option is to project validation expression profiles onto the reference module's eigengene loading vector.

This requires compatible gene scaling and careful handling of missing genes.

A simpler exploratory alternative is to calculate the first principal component of the validation expression profiles for the module genes:

```r
validation_module_genes <- intersect(
  reference_module_genes,
  colnames(validation_data)
)

validation_module_expression <- validation_data[
  ,
  validation_module_genes,
  drop = FALSE
]
```

Standardise genes across validation samples:

```r
validation_scaled <- scale(
  validation_module_expression
)
```

Calculate the first principal component:

```r
validation_module_pc <- prcomp(
  validation_scaled,
  center = FALSE,
  scale. = FALSE
)
```

Extract the first component:

```r
validation_module_score <- validation_module_pc$x[
  ,
  1
]
```

This gives an exploratory summary of the dominant expression pattern among the available module genes.

**Important:** This is a newly estimated principal component in the validation dataset. Its sign is arbitrary, and it is not automatically identical to the reference module eigengene. For formal validation of the original eigengene pattern, project the validation data using the reference PCA loadings after applying compatible preprocessing and scaling.

---

## 9. Evaluate Module-Trait Relationships

A module may show an association with a biological trait in the discovery dataset.

Check whether a comparable association exists in an independent dataset.

### 9.1 Calculate module eigengenes

```r
validation_ME <- moduleEigengenes(
  validation_data,
  colors = validation_module_colors
)$eigengenes
```

This example calculates eigengenes from validation-specific module assignments.

For validating original modules, use the reference gene sets and an appropriate reference-based eigengene projection instead.

### 9.2 Correlate module eigengenes with traits

```r
validation_trait_correlation <- cor(
  validation_ME,
  validation_metadata["Treatment_status"],
  use = "pairwise.complete.obs"
)
```

Inspect:

```r
validation_trait_correlation
```

Compare the direction and magnitude with the discovery dataset.

Do not expect identical correlations across datasets.

Differences may reflect:

- Biological heterogeneity.
- Sample size.
- Experimental design.
- Developmental stage.
- Tissue composition.
- Technical differences.
- Batch effects.

---

## 10. Assess Hub Gene Stability

Hub gene rankings may change when network settings or sample composition changes.

A robust candidate should ideally show evidence of relevance across more than one analysis.

### 10.1 Compare hub gene lists

Suppose two analyses produced separate hub gene lists:

```r
hub_genes_run1 <- head(
  run1_hub_table$Gene,
  50
)

hub_genes_run2 <- head(
  run2_hub_table$Gene,
  50
)
```

Find shared genes:

```r
shared_hub_genes <- intersect(
  hub_genes_run1,
  hub_genes_run2
)
```

Inspect:

```r
shared_hub_genes
```

Calculate overlap:

```r
length(shared_hub_genes)
```

### 10.2 Calculate hub gene Jaccard similarity

```r
hub_jaccard <- jaccard_similarity(
  hub_genes_run1,
  hub_genes_run2
)

hub_jaccard
```

A higher value indicates greater overlap between the two ranked lists.

This comparison depends on the chosen list size and ranking method.

### 10.3 Compare connectivity rankings

```r
hub_comparison <- merge(
  run1_hub_table,
  run2_hub_table,
  by = "Gene",
  suffixes = c("_run1", "_run2")
)
```

Compare rankings using Spearman correlation:

```r
cor(
  hub_comparison$kWithin_run1,
  hub_comparison$kWithin_run2,
  method = "spearman",
  use = "complete.obs"
)
```

This evaluates whether genes retain similar relative connectivity rankings.

A high correlation does not necessarily mean that absolute connectivity values are identical.

---

## 11. Biological Validation

Statistical network properties should be interpreted alongside biological evidence.

For example, a module associated with embryo development may contain genes involved in:

- Cell fate specification.
- Morphogenesis.
- Cell adhesion.
- Cell proliferation.
- Developmental signalling.
- Extracellular matrix organisation.

Biological validation may include:

- Gene Ontology enrichment.
- Reactome pathway analysis.
- Literature review.
- Comparison with known developmental genes.
- Independent transcriptomic datasets.
- Protein expression evidence.
- Functional experiments.

### 11.1 Use biological context carefully

An enriched pathway does not prove that every gene in the module performs the same function.

A module may contain several related but distinct biological processes.

Similarly, a known developmental gene appearing in a module does not prove that the entire module controls embryonic development.

Interpret the complete gene set and the experimental context.

---

## 12. Reproducibility of WGCNA Analysis

Reproducibility means that another researcher can understand and repeat the analysis using the recorded data, software and parameters.

A WGCNA analysis should preserve:

- Input data provenance.
- Sample metadata.
- Gene filtering decisions.
- Normalisation method.
- Expression transformation.
- Outlier handling.
- Correlation method.
- Soft-thresholding power.
- Network type.
- TOM settings.
- Module detection parameters.
- Module merging parameters.
- Trait encoding.
- Enrichment settings.
- Software versions.
- Random seeds where relevant.

### 12.1 Record software versions

```r
sessionInfo()
```

Save the output:

```r
writeLines(
  capture.output(sessionInfo()),
  "results/WGCNA_sessionInfo.txt"
)
```

### 12.2 Record network parameters

```r
analysis_parameters <- list(

  correlation_method = "bicor",

  network_type = "signed",

  soft_power = 8,

  min_module_size = 30,

  merge_cut_height = 0.25,

  selected_module = "turquoise"

)
```

The values above are illustrative. Replace them with the settings actually used in the analysis.

Save:

```r
saveRDS(
  analysis_parameters,
  "results/WGCNA_analysis_parameters.rds"
)
```

### 12.3 Save important objects

```r
saveRDS(
  datExpr,
  "results/WGCNA_expression_matrix.rds"
)

saveRDS(
  module_colors,
  "results/WGCNA_module_assignments.rds"
)

saveRDS(
  MEs,
  "results/WGCNA_module_eigengenes.rds"
)

saveRDS(
  module_membership,
  "results/WGCNA_module_membership.rds"
)
```

Save module-trait results and enrichment outputs as well.

### 12.4 Maintain a clear folder structure

A possible output structure:

```text
WGCNA_Analysis/
│
├── data/
│   ├── expression_matrix.csv
│   └── sample_metadata.csv
│
├── scripts/
│   ├── 01_data_preparation.R
│   ├── 02_network_construction.R
│   ├── 03_module_detection.R
│   ├── 04_module_trait_analysis.R
│   ├── 05_functional_enrichment.R
│   ├── 06_hub_gene_analysis.R
│   └── 07_network_validation.R
│
├── results/
│   ├── modules/
│   ├── enrichment/
│   ├── hub_genes/
│   ├── preservation/
│   └── figures/
│
└── reports/
    ├── sessionInfo.txt
    └── analysis_parameters.rds
```

This is an example organisation. Adapt it to the actual project structure.

---

## 13. Common Validation Errors and Troubleshooting

| Problem | Possible reason | Solution |
|---|---|---|
| Module preservation fails | Reference and test genes are not aligned | Match gene identifiers and order |
| Few common genes between datasets | Different annotation versions or gene filtering | Harmonise identifiers and document overlap |
| Module preservation statistics are unstable | Small sample size or limited permutations | Examine uncertainty and increase permutations where feasible |
| Modules change after parameter adjustment | Network is sensitive to settings | Compare module overlap and biological conclusions |
| Hub gene rankings differ | Different gene sets or network structures | Compare rankings and investigate the cause |
| Sample clustering separates by batch | Technical variation | Examine batch effects and experimental design |
| Validation eigengene direction is reversed | Principal component signs are arbitrary | Compare absolute correlations or orient scores consistently |
| Zsummary is low for a small module | Limited module size or statistical power | Interpret with medianRank and other evidence |
| Validation results disagree with discovery | Biological or technical differences | Check tissue, stage, conditions and preprocessing |
| Results cannot be reproduced | Missing parameters or software versions | Save scripts, inputs, settings and session information |

---

## 14. Best Practices for WGCNA Validation

1. Check expression data quality before constructing networks.
2. Investigate sample outliers using independent evidence.
3. Do not remove samples solely because of unusual clustering.
4. Perform parameter sensitivity analysis.
5. Compare gene membership rather than module colour labels.
6. Use independent datasets where possible.
7. Assess module preservation using appropriate reference and test datasets.
8. Interpret Zsummary and medianRank together.
9. Check the overlap of genes available across datasets.
10. Examine the stability of hub gene rankings.
11. Validate biological interpretations independently.
12. Record all network construction settings.
13. Save software versions and analysis objects.
14. Report limitations, including sample size and potential confounding.
15. Avoid describing association or preservation as proof of causality.

---

## 15. Complete WGCNA Validation Checklist

Before reporting a WGCNA analysis, check the following:

### Data quality

- [ ] Expression matrix orientation is correct.
- [ ] Sample identifiers match metadata.
- [ ] Missing values and zero-variance genes have been checked.
- [ ] Sample outliers have been investigated.
- [ ] Normalisation and transformation methods are documented.

### Network construction

- [ ] Correlation method is documented.
- [ ] Network type is documented.
- [ ] Soft-thresholding power is justified.
- [ ] TOM settings are recorded.
- [ ] Module detection parameters are recorded.
- [ ] Gene order is consistent across saved objects.

### Module interpretation

- [ ] Module-trait relationships are examined.
- [ ] Multiple testing is considered.
- [ ] Functional enrichment uses an appropriate background.
- [ ] Enriched terms are interpreted biologically.
- [ ] Module-specific candidate genes are documented.

### Validation

- [ ] Parameter sensitivity has been assessed.
- [ ] Module overlap has been examined where appropriate.
- [ ] Independent validation data have been considered.
- [ ] Module preservation has been assessed when suitable data are available.
- [ ] Hub gene stability has been examined.
- [ ] Biological conclusions are supported by appropriate evidence.

### Reproducibility

- [ ] Scripts are saved.
- [ ] Input data sources are documented.
- [ ] Software versions are recorded.
- [ ] Parameters are saved.
- [ ] Important analysis objects are preserved.
- [ ] Figures and tables are saved with clear names.

---

## 16. Chapter Summary

This chapter explained how to evaluate WGCNA network reliability and reproducibility.

The main topics included:

1. Expression data quality checks.
2. Sample outlier assessment.
3. Parameter sensitivity analysis.
4. Module assignment comparisons.
5. Jaccard similarity.
6. Module preservation.
7. Zsummary and medianRank.
8. Independent dataset validation.
9. Hub gene stability.
10. Biological validation.
11. Reproducible analysis and reporting.

The central principle is that WGCNA findings should be evaluated using multiple lines of evidence.

A convincing network is not simply one that produces modules. Its important biological patterns should also be reasonably stable, interpretable and supported by appropriate validation.

---

## 17. References and Documentation

### WGCNA documentation

- WGCNA package:
  https://cran.r-project.org/package=WGCNA

- WGCNA tutorials and documentation:
  https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/

### Important publications

- Langfelder P, Horvath S. (2008). WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics*, 9, 559.
  https://doi.org/10.1186/1471-2105-9-559

- Langfelder P, Luo R, Oldham MC, Horvath S. (2011). Is my network module preserved and reproducible? *PLoS Computational Biology*, 7(1), e1001057.
  https://doi.org/10.1371/journal.pcbi.1001057

- Zhang B, Horvath S. (2005). A general framework for weighted gene co-expression network analysis. *Statistical Applications in Genetics and Molecular Biology*, 4(1).
  https://doi.org/10.2202/1544-6115.1128
