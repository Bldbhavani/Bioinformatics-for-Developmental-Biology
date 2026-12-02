
# 07. Differential Expression Between Conditions Within Cell Types

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain differential gene expression analysis in single-cell RNA-seq.
- Distinguish cluster marker analysis from condition-level differential expression.
- Understand why comparisons should often be performed within cell types.
- Identify upregulated and downregulated genes.
- Understand log fold change, p-values and adjusted p-values.
- Perform exploratory differential expression using Seurat.
- Perform exploratory differential expression using Scanpy.
- Understand the importance of biological replicates.
- Recognise pseudoreplication in single-cell analysis.
- Understand why pseudobulk analysis is often preferred for formal condition-level inference.
- Interpret and report differential-expression results.

---

## 2. Introduction

After identifying and annotating cell populations, researchers often want to understand how gene expression changes between experimental conditions.

For example, a study may compare:

- Healthy versus diseased tissue.
- Control versus treated samples.
- Wild-type versus knockout samples.
- Early versus late developmental stages.
- Before versus after treatment.

Differential gene expression analysis identifies genes whose expression differs between the groups being compared.

In single-cell RNA-seq, this analysis can be performed across all cells or within specific cell populations.

However, comparing conditions within individual cell types is often more biologically informative because different cell populations have different baseline expression profiles.

### Example

Suppose a study contains two conditions:

- Control.
- Treatment.

The dataset contains three annotated cell types:

- Epithelial cells.
- Fibroblasts.
- Endothelial cells.

A researcher may ask:

1. Which genes change in epithelial cells after treatment?
2. Which genes change in fibroblasts?
3. Which genes change in endothelial cells?

These are separate differential-expression comparisons.

### General workflow

```text
Annotated single-cell dataset
          |
          v
Identify biological conditions
          |
          v
Select a cell type
          |
          v
Separate cells by condition
          |
          v
Perform differential expression
          |
          v
Identify upregulated and downregulated genes
          |
          v
Apply multiple-testing correction
          |
          v
Interpret biological significance
          |
          v
Repeat for other cell types
```

---

## 3. What is differential gene expression?

Differential gene expression analysis compares gene-expression measurements between two or more groups.

A gene is considered differentially expressed when the observed difference meets the statistical criteria used in the analysis.

### Example

Suppose the expression of a hypothetical gene is:

| Condition | Mean expression |
|---|---:|
| Control | 5 |
| Treatment | 15 |

The gene has higher expression in the treatment group.

This may indicate that the gene is upregulated under the treatment condition.

### Important terminology

| Term | Meaning |
|---|---|
| Differential expression | Difference in gene expression between groups |
| Upregulated gene | Gene with higher expression in the comparison's first or designated target group, depending on the contrast |
| Downregulated gene | Gene with lower expression in the designated target group |
| Fold change | Ratio of expression between two groups |
| Log fold change | Logarithm of the fold-change ratio |
| P-value | Evidence against the statistical null hypothesis |
| Adjusted p-value | P-value corrected for multiple testing |
| Biological replicate | Independent biological sample |

Always check the comparison direction before interpreting upregulated and downregulated genes.

---

## 4. Cluster marker analysis versus condition-level differential expression

These two analyses are related but answer different biological questions.

### 4.1 Cluster marker analysis

Cluster marker analysis identifies genes that distinguish one cluster from other clusters.

Example:

```text
Cluster 0 versus all remaining clusters
```

Question:

Which genes characterise cluster 0?

### 4.2 Condition-level differential expression

Condition-level analysis compares gene expression between experimental conditions.

Example:

```text
Fibroblasts:
Treatment versus Control
```

Question:

Which genes change in fibroblasts after treatment?

### Comparison

| Feature | Cluster marker analysis | Condition-level differential expression |
|---|---|---|
| Comparison | One cluster versus another cluster or the rest | Experimental conditions |
| Main objective | Identify cell identities | Identify condition-associated expression changes |
| Groups | Cell clusters | Control, treatment, disease, genotype, etc. |
| Biological interpretation | Cellular identity | Biological response or condition association |
| Common use | Cell-type annotation | Understanding treatment or disease effects |

### Important

A gene that distinguishes fibroblasts from epithelial cells is not necessarily a gene that changes in fibroblasts after treatment.

These analyses should not be confused.

---

## 5. Why compare conditions within cell types?

Different cell types have different gene-expression profiles.

If all cells are compared together, differences in cell composition can influence the results.

### Example

Consider a dataset containing:

- Control: 1,000 epithelial cells and 500 fibroblasts.
- Treatment: 500 epithelial cells and 1,000 fibroblasts.

Suppose a gene is naturally expressed more strongly in fibroblasts than in epithelial cells.

A whole-dataset comparison may show a difference because the proportion of fibroblasts changed.

This does not necessarily mean that the gene changed its expression within fibroblasts.

### Cell-type-specific comparison

Instead, compare:

```text
Control epithelial cells
          versus
Treatment epithelial cells
```

Then compare:

```text
Control fibroblasts
          versus
Treatment fibroblasts
```

This helps distinguish changes in expression within a cell population from changes caused by different cell-type proportions.

### Two different biological questions

| Analysis | Biological question |
|---|---|
| Differential expression within cell types | Does expression change within this cell population? |
| Differential cell-type abundance | Does the proportion or abundance of this population change between conditions? |

These are complementary analyses.

A condition can affect gene expression, cell abundance, or both.

---

## 6. Understanding the experimental design

Before performing differential expression, identify the biological groups and replicates.

### Example experimental design

| Sample | Condition | Biological replicate |
|---|---|---|
| Control_1 | Control | 1 |
| Control_2 | Control | 2 |
| Control_3 | Control | 3 |
| Treatment_1 | Treatment | 1 |
| Treatment_2 | Treatment | 2 |
| Treatment_3 | Treatment | 3 |

The biological samples are independent experimental units.

Individual cells collected from one sample are not independent biological replicates.

### Why are biological replicates important?

Biological replicates capture variation between independently collected samples.

They help estimate biological variability and support reliable statistical inference.

### Technical versus biological replicates

**Biological replicates:**

Independent biological samples, such as animals, donors or independently collected tissues.

**Technical replicates:**

Repeated measurements or technical processing of the same biological material.

Technical replicates do not replace independent biological replicates.

### Important

A dataset containing thousands of cells from one control sample and thousands from one treatment sample still has only one biological replicate per condition.

Having many cells does not create additional biological replication.

---

## 7. Understanding fold change and log fold change

Fold change describes the ratio of expression between two groups.

\[
FC = \frac{\text{Expression in Treatment}}{\text{Expression in Control}}
\]

### Example 1: Upregulation

Control expression = 5

Treatment expression = 20

\[
FC = \frac{20}{5} = 4
\]

The expression is four times higher in treatment.

### Example 2: Downregulation

Control expression = 20

Treatment expression = 5

\[
FC = \frac{5}{20} = 0.25
\]

The expression is lower in treatment.

### Log2 fold change

Log2 fold change is commonly used in differential-expression results.

\[
\log_2 FC = \log_2
\left(
\frac{\text{Treatment}}{\text{Control}}
\right)
\]

| Fold change | Log2 fold change | Interpretation |
|---:|---:|---|
| 4 | +2 | Fourfold higher |
| 2 | +1 | Twofold higher |
| 1 | 0 | No change |
| 0.5 | -1 | Twofold lower |
| 0.25 | -2 | Fourfold lower |

### Interpretation

- Positive log2 fold change: higher expression in the designated numerator or target group.
- Negative log2 fold change: lower expression in the designated target group.
- Zero: no difference in the estimated expression ratio.

The exact direction depends on the contrast specified by the analysis.

---

## 8. Understanding p-values and adjusted p-values

Differential-expression analysis usually tests thousands of genes.

Testing many genes increases the chance of obtaining apparently significant results by chance.

This is called the multiple-testing problem.

### P-value

A p-value measures how compatible the observed data are with the null hypothesis under the statistical model.

A small p-value provides evidence against the null hypothesis.

### Adjusted p-value

An adjusted p-value accounts for multiple statistical tests.

Common approaches include:

- Benjamini-Hochberg false discovery rate correction.
- Bonferroni correction.

### False discovery rate

The false discovery rate (FDR) controls the expected proportion of false discoveries among the genes declared significant, under the assumptions of the procedure.

### Common reporting criteria

A commonly used exploratory threshold is:

```text
Adjusted p-value < 0.05
```

A fold-change threshold may also be applied.

However, thresholds should be chosen according to the study design and biological question.

### Important

Statistical significance does not automatically mean biological importance.

A gene can have a statistically significant but very small expression difference.

Likewise, a biologically interesting difference may not reach statistical significance in a small study.

---

## 9. Differential expression within cell types using Seurat

Seurat provides the `FindMarkers()` function for differential-expression testing.

For exploratory comparisons, cells from one condition can be compared with cells from another condition within a selected cell type.

### Step 1: Check metadata

```r
head(seurat_object@meta.data)
```

Confirm that the dataset contains:

- A cell-type annotation column.
- A condition column.
- A sample identifier column.

For example:

```text
cell_type
condition
sample_id
```

### Step 2: Check available cell types

```r
table(seurat_object$cell_type)
```

### Step 3: Check experimental conditions

```r
table(seurat_object$condition)
```

### Step 4: Select a cell type

For example, select fibroblasts:

```r
fibroblast_cells <- subset(
    seurat_object,
    subset = cell_type == "Fibroblasts"
)
```

### Step 5: Check condition distribution

```r
table(fibroblast_cells$condition)
```

### Step 6: Set condition identities

```r
Idents(fibroblast_cells) <- "condition"
```

### Step 7: Compare treatment and control

```r
fibroblast_de <- FindMarkers(
    fibroblast_cells,
    ident.1 = "Treatment",
    ident.2 = "Control",
    test.use = "wilcox",
    logfc.threshold = 0.25,
    min.pct = 0.1
)
```

This performs an exploratory cell-level comparison using the Wilcoxon rank-sum test.

The comparison direction is:

```text
Treatment versus Control
```

Positive fold changes indicate higher expression in Treatment, subject to the assay and fold-change settings.

### Step 8: Examine the results

```r
head(fibroblast_de)
```

Common output columns include:

- `p_val`
- `avg_log2FC`
- `pct.1`
- `pct.2`
- `p_val_adj`

Column names can vary with the Seurat version and analysis settings.

### Step 9: Identify statistically significant genes

```r
significant_genes <- subset(
    fibroblast_de,
    p_val_adj < 0.05
)
```

### Step 10: Save the results

```r
write.csv(
    fibroblast_de,
    "fibroblast_treatment_vs_control_DE.csv"
)
```

### Important statistical limitation

This cell-level Wilcoxon comparison treats cells as the observations being compared.

Cells from the same biological sample are correlated.

Consequently, the p-values may be overly optimistic if biological replication is not accounted for.

Use this type of comparison for exploratory investigation, not as a substitute for a replicate-aware condition-level analysis.

---

## 10. Differential expression within cell types using Scanpy

Scanpy provides `sc.tl.rank_genes_groups()` for differential-expression ranking.

### Step 1: Check metadata

```python
print(adata.obs.head())
```

Confirm that the following information is available:

```text
cell_type
condition
sample_id
```

### Step 2: Check available cell types

```python
adata.obs["cell_type"].value_counts()
```

### Step 3: Check conditions

```python
adata.obs["condition"].value_counts()
```

### Step 4: Select fibroblasts

```python
fibroblasts = adata[
    adata.obs["cell_type"] == "Fibroblasts"
].copy()
```

### Step 5: Check the condition distribution

```python
fibroblasts.obs["condition"].value_counts()
```

### Step 6: Set the expression comparison

```python
sc.tl.rank_genes_groups(
    fibroblasts,
    groupby="condition",
    groups=["Treatment"],
    reference="Control",
    method="wilcoxon"
)
```

This ranks genes in Treatment relative to Control within the selected fibroblast population.

### Step 7: Extract results

```python
de_results = sc.get.rank_genes_groups_df(
    fibroblasts,
    group="Treatment"
)
```

### Step 8: Examine the results

```python
de_results.head()
```

### Step 9: Filter by adjusted p-value

```python
significant_genes = de_results[
    de_results["pvals_adj"] < 0.05
]
```

### Step 10: Save the results

```python
de_results.to_csv(
    "fibroblast_treatment_vs_control_DE.csv",
    index=False
)
```

### Important statistical limitation

This is also a cell-level comparison.

The test does not automatically account for the correlation between cells from the same biological sample.

For formal condition-level inference, use a replicate-aware approach such as pseudobulk differential expression.

---

## 11. Why cell-level differential expression can be misleading

Single-cell RNA-seq datasets may contain thousands of cells from a small number of biological samples.

If all cells are treated as independent observations, the statistical model may underestimate biological variability.

This problem is known as pseudoreplication.

### Example

Suppose a study contains:

| Condition | Biological samples | Cells |
|---|---:|---:|
| Control | 3 | 3,000 |
| Treatment | 3 | 3,000 |

The study contains six biological samples, not 6,000 independent biological replicates.

### Why does this matter?

Cells from the same sample share:

- Genetic background.
- Environmental exposure.
- Sample-processing conditions.
- Biological characteristics.

Their expression measurements are therefore not fully independent.

### Consequences

Cell-level tests may produce:

- Inflated statistical significance.
- Very small p-values.
- Excessive numbers of significant genes.
- Misleading conclusions about condition effects.

### Recommended principle

For condition-level differential-expression inference, the biological sample should be represented in the statistical design.

Pseudobulk analysis is one widely used approach.

---

## 12. Introduction to pseudobulk differential expression

Pseudobulk analysis aggregates gene counts from cells belonging to the same cell type and biological sample.

Instead of treating every cell as an independent replicate, the analysis produces one aggregated expression profile per sample and cell type.

### Example

Original single-cell data:

```text
Control sample 1
    Cell 1
    Cell 2
    Cell 3
    ...
    
Control sample 2
    Cell 1
    Cell 2
    Cell 3
    ...

Treatment sample 1
    Cell 1
    Cell 2
    Cell 3
    ...
```

After aggregation:

```text
Fibroblast pseudobulk samples

Control_1
Control_2
Control_3
Treatment_1
Treatment_2
Treatment_3
```

Each pseudobulk sample represents the aggregated gene counts for a particular cell type in one biological sample.

### Advantages

- Accounts for biological replication.
- Supports established bulk RNA-seq differential-expression methods.
- Reduces pseudoreplication.
- Allows sample-level experimental designs.
- Can incorporate covariates such as batch, where appropriate.

### Common tools

- DESeq2.
- edgeR.
- limma-voom.

### Important

Pseudobulk aggregation should use raw gene counts, not normalised or scaled expression values.

The resulting sample-level count matrix can then be analysed using an appropriate bulk RNA-seq statistical method.

Detailed pseudobulk workflows are covered in the next chapter.

---

## 13. Interpreting differential-expression results

Differential-expression analysis produces a ranked list of genes.

Interpretation should consider several pieces of information.

### 13.1 Log2 fold change

Shows the direction and magnitude of the estimated expression difference.

### 13.2 Adjusted p-value

Indicates statistical evidence after multiple-testing correction.

### 13.3 Detection percentage

Shows the proportion of cells expressing a gene in each comparison group.

### 13.4 Biological function

Consider whether the gene is involved in a relevant biological process.

### Example result table

The following values are hypothetical:

| Gene | log2FC | Adjusted p-value | Interpretation |
|---|---:|---:|---|
| Gene_A | +1.8 | 0.001 | Higher in treatment |
| Gene_B | -1.2 | 0.004 | Lower in treatment |
| Gene_C | +0.2 | 0.65 | Not statistically significant |
| Gene_D | -2.0 | 0.0005 | Lower in treatment |

### Questions to ask

1. Is the difference statistically supported?
2. Is the fold change biologically meaningful?
3. Is the gene expressed in a reasonable proportion of cells?
4. Does the gene have a known biological function?
5. Is the result consistent across biological samples?
6. Could the result reflect a technical or batch effect?

Do not interpret genes using adjusted p-values alone.

---

## 14. Visualising differential-expression results

Visualisation helps communicate the results and identify patterns.

### 14.1 Volcano plot

A volcano plot displays:

- Log2 fold change on the x-axis.
- Negative log10 adjusted p-value on the y-axis.

Genes with larger expression differences and stronger statistical evidence appear farther from the centre and higher on the plot.

Seurat:

```r
library(ggplot2)

de_results <- fibroblast_de

de_results$gene <- rownames(de_results)

ggplot(
    de_results,
    aes(
        x = avg_log2FC,
        y = -log10(p_val_adj)
    )
) +
    geom_point(alpha = 0.5) +
    theme_classic() +
    labs(
        x = "Average log2 fold change",
        y = "-log10 adjusted p-value",
        title = "Fibroblast: Treatment versus Control"
    )
```

Before plotting, remove or handle missing and zero adjusted p-values appropriately. A zero adjusted p-value cannot be transformed directly using `-log10()`.

### 14.2 Heatmap

A heatmap displays expression patterns across genes and cells or samples.

Seurat:

```r
top_genes <- rownames(
    significant_genes
)[1:min(20, nrow(significant_genes))]

DoHeatmap(
    fibroblast_cells,
    features = top_genes
)
```

For formal condition-level inference, a sample-level pseudobulk heatmap is often more appropriate for displaying replicate-level patterns.

### 14.3 Violin plot

A violin plot shows the distribution of expression for a selected gene.

```r
VlnPlot(
    fibroblast_cells,
    features = "COL1A1",
    group.by = "condition"
)
```

### 14.4 Dot plot

A dot plot can compare selected genes across conditions or cell populations.

```r
DotPlot(
    fibroblast_cells,
    features = c(
        "COL1A1",
        "DCN",
        "ACTA2"
    ),
    group.by = "condition"
)
```

Visualisations should complement statistical analysis rather than replace it.

---

## 15. Comparing differential expression across cell types

A condition may affect different cell types in different ways.

For example:

| Cell type | Possible biological response |
|---|---|
| Epithelial cells | Changes in barrier-related genes |
| Fibroblasts | Changes in extracellular matrix genes |
| Endothelial cells | Changes in vascular-related genes |
| Immune cells | Changes in inflammatory response genes |

These are illustrative possibilities, not guaranteed outcomes.

### Recommended approach

1. Select one annotated cell type.
2. Compare the experimental conditions.
3. Record the significant genes.
4. Repeat for the other cell types.
5. Compare the resulting gene lists.
6. Identify shared and cell-type-specific responses.
7. Interpret results using an appropriate statistical design.

### Shared versus cell-type-specific responses

**Shared responses:** Genes or pathways that change across multiple cell types.

**Cell-type-specific responses:** Genes or pathways that show evidence of change in particular populations.

A gene being significant in one cell type but not another does not automatically prove that the treatment effect differs between those cell types.

A formal interaction or cell-type-by-condition analysis is needed to test differences in effects.

---

## 16. Common problems and troubleshooting

### Problem 1: No significant genes are detected

Possible causes:

- Small biological sample size.
- High biological variability.
- Small effect sizes.
- Low sequencing depth.
- Inappropriate statistical model.

Solution:

Review the experimental design, QC and statistical power.

### Problem 2: Thousands of genes are significant

Possible causes:

- Pseudoreplication.
- Incorrect comparison groups.
- Confounding.
- Technical batch effects.
- Incorrect use of normalised data or statistical assumptions.

Solution:

Check the design and use replicate-aware methods for condition-level inference.

### Problem 3: Unexpected fold-change direction

Possible causes:

- Reversed comparison groups.
- Incorrect reference category.
- Misinterpreted log fold change.

Solution:

Confirm the target and reference groups before interpreting the results.

### Problem 4: A cell type is absent from one condition

Possible causes:

- Genuine biological absence.
- Low cell recovery.
- Filtering differences.
- Sample-specific technical effects.

Solution:

Check sample-level cell counts and consider whether differential expression is statistically estimable.

A missing cell population is primarily an abundance or detection question, not automatically a gene-expression comparison.

### Problem 5: Genes are detected in only a small number of cells

Possible causes:

- Low expression.
- Dropout.
- Rare expression.
- Inadequate sequencing depth.

Solution:

Review detection percentages and interpret the results carefully.

### Problem 6: Results differ between Seurat and Scanpy

Possible causes:

- Different input expression matrices.
- Different normalisation or assay choices.
- Different statistical tests.
- Different gene filters.
- Different thresholds.

Solution:

Compare the inputs, methods and parameters before interpreting differences.

---

## 17. Practical exercise

Use the annotated single-cell dataset from the previous chapters.

### Part A: Review experimental metadata

Identify:

- Biological samples.
- Experimental conditions.
- Cell-type labels.
- Sample identifiers.
- Relevant covariates.

### Part B: Select a cell type

Choose one population, such as fibroblasts.

### Part C: Compare conditions

Perform an exploratory comparison using Seurat or Scanpy.

Record:

- Comparison groups.
- Statistical method.
- Log fold changes.
- Adjusted p-values.
- Detection percentages.

### Part D: Visualise the results

Generate:

- Volcano plot.
- Violin plot.
- Heatmap.
- Dot plot.

### Part E: Review biological replicates

Determine the number of independent samples in each condition.

Do not treat the total number of cells as the number of biological replicates.

### Part F: Interpret results

Identify:

- Higher-expression genes.
- Lower-expression genes.
- Genes without strong statistical evidence.
- Potential biological processes.

### Part G: Prepare a results table

| Cell type | Comparison | Significant genes | Statistical approach |
|---|---|---|---|
| Fibroblasts | Treatment vs Control | Actual results | Method used |
| Epithelial cells | Treatment vs Control | Actual results | Method used |

Do not invent gene lists or statistical results.

---

## 18. Recommended reporting format

For each differential-expression analysis, document:

| Field | Description |
|---|---|
| Cell type | Population analysed |
| Target condition | First comparison group |
| Reference condition | Comparison reference |
| Biological samples | Number of independent samples |
| Statistical method | Test or model used |
| Input expression | Counts or other specified data |
| Log fold-change threshold | Threshold applied, if any |
| Adjusted p-value threshold | Significance criterion |
| Significant genes | Number identified |
| Limitations | Statistical and technical considerations |

Also report whether the analysis was exploratory at the cell level or replicate-aware at the sample level.

---

## 19. Self-assessment questions

1. What is differential gene expression analysis?
2. What is the difference between cluster marker analysis and condition-level differential expression?
3. Why is it useful to compare conditions within individual cell types?
4. What is fold change?
5. What does a positive log2 fold change indicate?
6. What does a negative log2 fold change indicate?
7. Why are adjusted p-values used?
8. What is the false discovery rate?
9. What is a biological replicate?
10. Why are individual cells not independent biological replicates?
11. What is pseudoreplication?
12. What is pseudobulk analysis?
13. Why should raw counts be used for pseudobulk aggregation?
14. What information does a volcano plot display?
15. Why should statistical significance and biological significance be considered separately?
16. Why does significance in one cell type but not another not prove that the effects differ?

---

## 20. Key points to remember

- Differential expression identifies genes whose expression differs between groups.
- Cluster marker analysis and condition-level differential expression answer different questions.
- Comparing conditions within cell types helps separate expression changes from cell-composition differences.
- Log2 fold change indicates the direction and magnitude of an expression difference.
- Adjusted p-values account for multiple testing.
- Biological replicates are essential for reliable condition-level inference.
- Individual cells from one sample are not independent biological replicates.
- Cell-level differential-expression tests can produce misleading significance when pseudoreplication is ignored.
- Pseudobulk analysis aggregates counts by biological sample and cell type.
- Volcano plots, heatmaps, violin plots and dot plots help interpret results.
- Statistical evidence should be considered alongside biological context.
- A gene being significant in one cell type but not another does not itself establish a difference in treatment effects.

---

## 21. References and further reading

1. Squair JW et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications*.
   https://doi.org/10.1038/s41467-021-25960-2

2. Zimmerman KD, Espeland MA, Langefeld CD. (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nature Communications*.
   https://doi.org/10.1038/s41467-021-21038-1

3. Seurat documentation — FindMarkers:
   https://satijalab.org/seurat/reference/findmarkers

4. Scanpy documentation — rank_genes_groups:
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.tl.rank_genes_groups.html

5. DESeq2 documentation:
   https://bioconductor.org/packages/DESeq2/

6. edgeR documentation:
   https://bioconductor.org/packages/edgeR/

7. muscat: Multi-sample multi-group scRNA-seq differential analysis:
   https://bioconductor.org/packages/muscat/

8. Bioconductor single-cell analysis resources:
   https://bioconductor.org/
