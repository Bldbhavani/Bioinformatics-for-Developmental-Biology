
# 02. Identifying Cluster Marker Genes Using Differential Expression

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain what cluster marker genes are.
- Understand how differential gene expression identifies cluster markers.
- Distinguish marker identification from condition-level differential expression.
- Understand fold change, log fold change and adjusted p-values.
- Perform marker-gene analysis using Seurat.
- Perform marker-gene analysis using Scanpy.
- Interpret differential-expression tables.
- Visualise marker genes using violin plots, feature plots, dot plots and heatmaps.
- Filter and rank candidate marker genes.
- Recognise common statistical and biological limitations.

---

## 2. Introduction

After clustering a single-cell RNA-seq dataset, each cell is assigned to a computational cluster.

For example:

```text
Cluster 0
Cluster 1
Cluster 2
Cluster 3
Cluster 4
```

The next step is to understand what makes these clusters different.

Researchers examine genes that are expressed more strongly in one cluster compared with other cells.

These genes are called **cluster marker genes**.

Marker genes help researchers:

- Characterise each cluster.
- Identify potential cell types.
- Distinguish related cell populations.
- Understand cellular functions.
- Support biological interpretation.

Differential gene expression analysis provides a statistical approach for identifying genes that differ between defined groups.

### Typical workflow

```text
Clustered single-cell dataset
          |
          v
Define comparison groups
          |
          v
Perform differential expression analysis
          |
          v
Calculate fold changes and p-values
          |
          v
Adjust for multiple testing
          |
          v
Identify candidate marker genes
          |
          v
Visualise expression patterns
          |
          v
Interpret biological significance
```

---

## 3. What are cluster marker genes?

A marker gene is a gene whose expression pattern helps distinguish a particular cell population from other populations.

For example, suppose a dataset contains three clusters.

| Cluster | Example highly expressed genes |
|---|---|
| Cluster 0 | EPCAM, KRT8, KRT18 |
| Cluster 1 | COL1A1, COL1A2, DCN |
| Cluster 2 | PECAM1, VWF, EMCN |

These genes may help distinguish epithelial, fibroblast-like and endothelial populations, respectively.

These are illustrative examples, not actual analysis results.

### 3.1 Positive markers

Positive markers are genes expressed more highly in a particular cluster than in the comparison group.

For example:

```text
Cluster 0:
EPCAM expression is higher than in other cells.
```

### 3.2 Negative markers

Negative markers are genes expressed at lower levels in a particular cluster compared with the comparison group.

They can help distinguish populations, although low expression alone is not sufficient to establish cell identity.

### 3.3 Cluster-specific markers

A cluster-specific marker shows a relatively distinctive expression pattern in one cluster.

However, a gene does not need to be completely absent from every other cluster to be useful as a marker.

### Important

A marker gene is not necessarily exclusive to one cell type.

Marker expression can vary across tissues, species, developmental stages and experimental conditions.

---

## 4. What is differential gene expression analysis?

Differential gene expression (DGE) analysis identifies genes whose expression differs between two or more defined groups.

In cluster marker analysis, the comparison is usually between one cluster and another group of cells.

There are two common comparison strategies.

### 4.1 One cluster versus all other cells

This compares one cluster against all remaining cells.

Example:

```text
Cluster 0 versus all other clusters
Cluster 1 versus all other clusters
Cluster 2 versus all other clusters
```

This approach helps identify genes that characterise individual clusters.

### 4.2 One cluster versus another cluster

This compares two specific clusters.

Example:

```text
Cluster 0 versus Cluster 1
Cluster 1 versus Cluster 2
```

This is useful when investigating differences between closely related populations.

### Comparison

| Approach | Comparison | Main purpose |
|---|---|---|
| One versus all | One cluster against remaining cells | Identify cluster-associated markers |
| Pairwise | One cluster against another | Identify differences between selected populations |

### Important

The comparison must be defined before interpreting differential-expression results.

A gene may be significant in one comparison but not another.

---

## 5. Understanding the statistical measurements

Differential-expression tools commonly report several statistical measurements.

The most important include:

1. Average expression.
2. Log fold change.
3. P-value.
4. Adjusted p-value.
5. Percentage of cells expressing the gene.

### 5.1 Fold change

Fold change describes how much gene expression differs between two groups.

For example:

```text
Expression in Cluster A = 20
Expression in Cluster B = 5

Fold change = 20 / 5 = 4
```

The gene has four times the expression in Cluster A compared with Cluster B, using these illustrative expression values.

### 5.2 Log fold change

Log fold change expresses the fold change on a logarithmic scale.

A common convention is log base 2:

\[
\log_2 FC = \log_2\left(\frac{Expression_A}{Expression_B}\right)
\]

Examples:

| Fold change | Log2 fold change |
|---:|---:|
| 1 | 0 |
| 2 | 1 |
| 4 | 2 |
| 8 | 3 |
| 0.5 | -1 |
| 0.25 | -2 |

Interpretation:

- Positive log2 fold change: higher expression in the first group.
- Negative log2 fold change: lower expression in the first group.
- Zero: equal expression according to the comparison.

### Important

Software packages may use different logarithm bases, transformations or reference-group conventions.

Always check the method and documentation before interpreting the reported fold change.

### 5.3 P-value

A p-value measures how compatible the observed data are with the null hypothesis under the statistical model.

A small p-value indicates that the observed difference would be relatively unlikely under that null model.

A commonly used threshold is:

```text
p-value < 0.05
```

However, a p-value alone does not establish biological importance.

### 5.4 Adjusted p-value

Thousands of genes may be tested simultaneously.

Performing many statistical tests increases the chance of obtaining false-positive results.

Multiple-testing correction helps control this problem.

A commonly used approach is the Benjamini-Hochberg procedure, which controls the false discovery rate (FDR).

A commonly used threshold is:

```text
Adjusted p-value < 0.05
```

### 5.5 Percentage of cells expressing a gene

Single-cell differential-expression tables may report the percentage of cells expressing a gene in each comparison group.

For example:

| Gene | Cluster A | Other cells |
|---|---:|---:|
| Gene X | 80% | 10% |
| Gene Y | 45% | 40% |

Gene X may be more useful for distinguishing Cluster A because expression is more restricted to that population.

Gene Y is expressed in a similar proportion of both groups.

### Important

A gene can have a statistically significant difference without being a strong or specific marker.

Consider both effect size and expression distribution.

---

## 6. Multiple testing and false discovery rate

Single-cell datasets can contain thousands of genes.

When thousands of genes are tested, some may appear significant by chance.

Multiple-testing correction reduces the risk of interpreting these false-positive findings as genuine differences.

### Benjamini-Hochberg correction

The Benjamini-Hochberg procedure adjusts p-values to control the expected proportion of false discoveries among the rejected hypotheses.

This is commonly reported as:

- Adjusted p-value.
- FDR.
- q-value, depending on the method.

### Example

| Gene | Raw p-value | Adjusted p-value |
|---|---:|---:|
| Gene A | 0.0001 | 0.001 |
| Gene B | 0.002 | 0.015 |
| Gene C | 0.020 | 0.120 |
| Gene D | 0.050 | 0.250 |

Using an adjusted p-value threshold of 0.05:

- Gene A passes.
- Gene B passes.
- Gene C does not pass.
- Gene D does not pass.

These values are illustrative.

### Important

Do not interpret raw p-values as though they were adjusted p-values.

Always identify which statistical column is being used.

---

## 7. Cluster marker identification using Seurat

Seurat provides `FindAllMarkers()` and `FindMarkers()` for differential-expression analysis.

### 7.1 Check the cluster identities

```r
Idents(seurat_object)
```

Check the number of cells in each cluster:

```r
table(Idents(seurat_object))
```

### 7.2 Identify markers for all clusters

```r
markers <- FindAllMarkers(
    seurat_object,
    only.pos = TRUE
)
```

This identifies genes that are more highly expressed in each cluster compared with the remaining cells.

The result is stored in a data frame.

### 7.3 Understand the output

A typical result may contain columns such as:

| Column | Meaning |
|---|---|
| `gene` | Gene identifier |
| `cluster` | Cluster associated with the result |
| `avg_log2FC` | Average log2 fold change |
| `pct.1` | Proportion of cells expressing the gene in the first group |
| `pct.2` | Proportion of cells expressing the gene in the comparison group |
| `p_val` | Raw p-value |
| `p_val_adj` | Adjusted p-value |

Exact output columns can depend on the Seurat version and selected test.

### 7.4 Filter significant markers

```r
significant_markers <- subset(
    markers,
    p_val_adj < 0.05
)
```

### 7.5 Filter by fold change

```r
strong_markers <- subset(
    markers,
    p_val_adj < 0.05 &
    avg_log2FC > 0.25
)
```

This selects genes with:

- Adjusted p-value below 0.05.
- Positive average log2 fold change greater than 0.25.

The fold-change threshold is an example, not a universal rule.

### 7.6 Sort markers by adjusted p-value

```r
markers_sorted <- markers[
    order(markers$p_val_adj),
]
```

### 7.7 Select the top markers for each cluster

```r
library(dplyr)

top_markers <- markers %>%
    group_by(cluster) %>%
    slice_min(
        order_by = p_val_adj,
        n = 10
    )
```

This selects up to ten genes with the smallest adjusted p-values in each cluster.

For a more biologically focused ranking, also consider effect size and the percentage of cells expressing each gene.

### 7.8 Compare two specific clusters

```r
cluster_markers <- FindMarkers(
    seurat_object,
    ident.1 = 0,
    ident.2 = 1
)
```

This compares cluster 0 with cluster 1.

Check the identities before running the analysis to ensure the comparison is correct.

### 7.9 Change the statistical test

Seurat supports several differential-expression tests.

For example:

```r
cluster_markers <- FindMarkers(
    seurat_object,
    ident.1 = 0,
    ident.2 = 1,
    test.use = "wilcox"
)
```

Other available tests include options such as:

- `wilcox`
- `bimod`
- `roc`
- `t`
- `negbinom`
- `poisson`
- `LR`
- `MAST`
- `DESeq2`

Availability and requirements depend on the installed version and data representation.

### Important

The default Wilcoxon test is commonly used for exploratory cluster-marker identification.

However, the statistical method must be appropriate for the comparison and experimental design.

---

## 8. Cluster marker identification using Scanpy

Scanpy provides `sc.tl.rank_genes_groups()` for identifying genes associated with groups of cells.

### 8.1 Check cluster information

```python
adata.obs["leiden"].value_counts()
```

Replace `"leiden"` with the actual clustering column in your dataset.

### 8.2 Identify marker genes for all clusters

```python
sc.tl.rank_genes_groups(
    adata,
    groupby="leiden",
    method="wilcoxon"
)
```

This compares each group against the remaining cells by default.

### 8.3 Visualise marker-gene results

```python
sc.pl.rank_genes_groups(
    adata,
    n_genes=10,
    sharey=False
)
```

### 8.4 Extract the results

```python
result = adata.uns["rank_genes_groups"]

print(result.keys())
```

### 8.5 Convert results into a DataFrame

```python
markers = sc.get.rank_genes_groups_df(
    adata,
    group=None
)

print(markers.head())
```

### 8.6 Filter significant markers

```python
significant_markers = markers[
    markers["pvals_adj"] < 0.05
]
```

### 8.7 Filter by log fold change

```python
strong_markers = significant_markers[
    significant_markers["logfoldchanges"] > 0.25
]
```

The exact columns depend on the selected method and Scanpy version.

### 8.8 Compare selected groups

```python
sc.tl.rank_genes_groups(
    adata,
    groupby="leiden",
    groups=["0"],
    reference="1",
    method="wilcoxon"
)
```

This compares group 0 against group 1.

### 8.9 Alternative statistical methods

Scanpy supports several methods, including:

- `t-test`
- `t-test_overestim_var`
- `wilcoxon`
- `logreg`

The selected method affects the statistical results and interpretation.

### Important

The `rank_genes_groups()` function is designed for ranking genes across groups.

It should not automatically be treated as a complete solution for condition-level differential expression across biological replicates.

---

## 9. Comparing Seurat and Scanpy

Both packages provide tools for identifying cluster-associated genes.

| Feature | Seurat | Scanpy |
|---|---|---|
| Identify markers for all clusters | `FindAllMarkers()` | `sc.tl.rank_genes_groups()` |
| Compare two groups | `FindMarkers()` | `rank_genes_groups()` with selected groups |
| Common test | Wilcoxon | Wilcoxon |
| Adjusted p-value | `p_val_adj` | `pvals_adj` |
| Log fold change | `avg_log2FC` | `logfoldchanges` |
| Result format | Data frame | AnnData results and DataFrame |
| Visualisation | Seurat plotting functions | Scanpy plotting functions |

### Important

The output values from different software packages may not be directly identical.

Differences can arise from:

- Statistical implementation.
- Data transformation.
- Test settings.
- Filtering.
- Reference group.
- Software version.

Use consistent data and methods when comparing results.

---

## 10. Visualising marker genes

Statistical tables are useful, but visualisation helps researchers understand the expression patterns behind the results.

Common visualisation methods include:

1. Violin plots.
2. Feature plots.
3. Dot plots.
4. Heatmaps.

### 10.1 Violin plots

Violin plots show the distribution of gene expression across groups.

#### Seurat

```r
VlnPlot(
    seurat_object,
    features = c("EPCAM", "COL1A1"),
    group.by = "seurat_clusters"
)
```

#### Scanpy

```python
sc.pl.violin(
    adata,
    keys=["EPCAM", "COL1A1"],
    groupby="leiden"
)
```

Use violin plots to examine:

- Expression distribution.
- Differences between clusters.
- Variation within clusters.
- Whether expression is restricted to particular groups.

### 10.2 Feature plots

Feature plots display gene expression on a low-dimensional embedding.

#### Seurat

```r
FeaturePlot(
    seurat_object,
    features = c("EPCAM", "COL1A1")
)
```

#### Scanpy

```python
sc.pl.umap(
    adata,
    color=["EPCAM", "COL1A1"]
)
```

These plots help identify where a gene is expressed across the embedding.

### 10.3 Dot plots

Dot plots summarise gene-expression patterns across clusters.

They commonly represent:

- Dot size: percentage of cells expressing a gene.
- Dot colour: average expression level.

#### Seurat

```r
DotPlot(
    seurat_object,
    features = c(
        "EPCAM",
        "KRT8",
        "COL1A1",
        "DCN",
        "PECAM1",
        "VWF"
    )
) + RotatedAxis()
```

#### Scanpy

```python
sc.pl.dotplot(
    adata,
    var_names=[
        "EPCAM",
        "KRT8",
        "COL1A1",
        "DCN",
        "PECAM1",
        "VWF"
    ],
    groupby="leiden"
)
```

Dot plots are particularly useful for comparing multiple candidate markers across clusters.

### 10.4 Heatmaps

Heatmaps display gene-expression patterns across cells or groups.

#### Seurat

```r
DoHeatmap(
    seurat_object,
    features = top_markers$gene
)
```

#### Scanpy

```python
sc.pl.heatmap(
    adata,
    var_names=[
        "EPCAM",
        "COL1A1",
        "PECAM1"
    ],
    groupby="leiden",
    standard_scale="var"
)
```

For large datasets, a heatmap of selected genes or group-level summaries is often easier to interpret than plotting every cell.

### Important

A heatmap of scaled expression should not be interpreted as raw expression abundance.

Always check the scaling and normalisation used.

---

## 11. Interpreting differential-expression results

A statistically significant gene is not automatically a useful cell-type marker.

Interpret results using several criteria.

### 11.1 Statistical significance

Examine the adjusted p-value.

A common exploratory threshold is:

```text
Adjusted p-value < 0.05
```

### 11.2 Effect size

Examine the magnitude of the log fold change.

A very small fold change may be statistically significant in a large dataset but provide limited discriminatory value.

### 11.3 Percentage of cells expressing the gene

Compare `pct.1` and `pct.2` in Seurat or equivalent expression summaries.

A marker expressed in a large proportion of one cluster and a small proportion of other cells may be particularly informative.

### 11.4 Biological relevance

Check whether the gene is associated with the candidate cell type or function.

Use relevant literature and marker databases.

### 11.5 Specificity

Determine whether the gene is also expressed in other populations.

A gene expressed broadly across the tissue may not be a useful marker for one particular cluster.

### Example

Consider two hypothetical genes:

| Measurement | Gene A | Gene B |
|---|---:|---:|
| Adjusted p-value | 0.001 | 0.002 |
| Log2 fold change | 2.5 | 0.3 |
| Percentage in cluster | 85% | 80% |
| Percentage in other cells | 5% | 70% |

Gene A may be a more informative marker because it shows a larger expression difference and greater specificity.

These values are illustrative.

---

## 12. Choosing useful marker genes

A good candidate marker should ideally have several supporting characteristics.

Consider:

- Strong expression in the cluster.
- Lower expression in comparison populations.
- Meaningful fold change.
- Appropriate adjusted p-value.
- Expression in a reasonable proportion of cells.
- Biological relevance.
- Support from multiple related markers.

### Practical marker-selection checklist

- [ ] Adjusted p-value is appropriate.
- [ ] Effect size is meaningful.
- [ ] Percentage of expressing cells is examined.
- [ ] Expression is visualised.
- [ ] Gene is biologically relevant.
- [ ] Marker specificity is considered.
- [ ] Other markers support the same interpretation.
- [ ] Tissue and species context are considered.

Do not select markers using adjusted p-value alone.

---

## 13. Common problems and troubleshooting

### Problem 1: No significant marker genes are detected

Possible causes:

- Clusters have similar expression profiles.
- Too few cells are present.
- Expression values are not suitable for the selected method.
- Filtering is too strict.
- The comparison groups are not appropriate.

Solution:

Check the input data, cluster sizes, test settings and filtering thresholds.

### Problem 2: Too many genes are significant

Possible causes:

- Large cell numbers.
- Small but consistent expression differences.
- Broad comparison groups.
- Technical differences between populations.

Solution:

Consider effect size, specificity and biological relevance.

### Problem 3: Marker genes are expressed in several clusters

Possible causes:

- The gene is not cell-type-specific.
- Multiple populations share the same biological pathway.
- Related cell types express overlapping markers.
- Clusters contain similar cell states.

Solution:

Use marker combinations and investigate more specific genes.

### Problem 4: Marker results differ between Seurat and Scanpy

Possible causes:

- Different statistical tests.
- Different expression transformations.
- Different filtering settings.
- Different reference groups.
- Different software versions.

Solution:

Compare the methods and input data before interpreting the differences.

### Problem 5: Significant genes do not match expected cell markers

Possible causes:

- Incorrect cluster labels.
- Unexpected biological populations.
- Tissue-specific expression.
- Technical artefacts.
- Incorrect reference information.

Solution:

Investigate the complete expression profile and avoid forcing an expected annotation.

### Problem 6: Some clusters have very few cells

Possible causes:

- Rare populations.
- Over-clustering.
- Doublets.
- Low-quality cells.

Solution:

Review the cluster's size, marker genes and QC metrics before interpreting its differential-expression results.

---

## 14. Important distinction: Cluster markers versus condition-level differential expression

This distinction is essential.

### Cluster marker analysis

Question:

**Which genes distinguish one cluster from other cells?**

Example:

```text
Fibroblast-like cluster versus all other cells
```

Purpose:

- Characterise clusters.
- Support cell-type annotation.
- Identify candidate marker genes.

### Condition-level differential expression

Question:

**Which genes change between experimental conditions within a defined biological population?**

Example:

```text
Control fibroblasts versus treated fibroblasts
```

Purpose:

- Identify condition-associated molecular changes.
- Investigate disease or treatment responses.
- Identify altered pathways.

### Comparison

| Feature | Cluster marker analysis | Condition-level differential expression |
|---|---|---|
| Comparison | One cluster versus other cells | Same cell type across conditions |
| Main objective | Characterise cell populations | Identify biological-condition effects |
| Typical output | Cluster marker genes | Condition-associated genes |
| Replication considerations | Often exploratory and cell-level | Biological replication is essential |
| Common methods | Seurat FindAllMarkers, Scanpy rank_genes_groups | Pseudobulk or suitable replicate-aware methods |

### Important: Pseudoreplication

Cells from the same biological sample are not independent biological replicates.

For condition-level comparisons, use methods that account for the experimental design.

Pseudobulk approaches commonly aggregate raw counts by biological sample and cell type before differential-expression testing.

Do not treat thousands of cells from one sample as thousands of independent biological replicates.

---

## 15. Practical exercise

Use a clustered, QC-processed single-cell dataset.

### Part A: Check cluster assignments

Seurat:

```r
table(Idents(seurat_object))
```

Scanpy:

```python
adata.obs["leiden"].value_counts()
```

### Part B: Identify cluster markers

Seurat:

```r
markers <- FindAllMarkers(
    seurat_object,
    only.pos = TRUE
)
```

Scanpy:

```python
sc.tl.rank_genes_groups(
    adata,
    groupby="leiden",
    method="wilcoxon"
)

markers = sc.get.rank_genes_groups_df(
    adata,
    group=None
)
```

### Part C: Filter results

Seurat:

```r
significant_markers <- subset(
    markers,
    p_val_adj < 0.05
)
```

Scanpy:

```python
significant_markers = markers[
    markers["pvals_adj"] < 0.05
]
```

### Part D: Select top markers

Identify the top ten candidate markers for each cluster.

Consider:

- Adjusted p-value.
- Log fold change.
- Percentage of expressing cells.
- Biological relevance.

### Part E: Visualise the selected genes

Generate:

1. Violin plots.
2. Feature plots.
3. Dot plots.
4. Heatmaps.

### Part F: Interpret the results

Prepare a table:

| Cluster | Top markers | Candidate identity | Evidence |
|---|---|---|---|
| Cluster 0 | Record actual genes | Candidate label | Marker evidence |
| Cluster 1 | Record actual genes | Candidate label | Marker evidence |
| Cluster 2 | Record actual genes | Candidate label | Marker evidence |

Use actual analysis results rather than copying the hypothetical examples in this chapter.

---

## 16. Self-assessment questions

1. What are cluster marker genes?
2. How does differential gene expression help identify markers?
3. What is the difference between one-versus-all and pairwise comparisons?
4. What does fold change represent?
5. What is log2 fold change?
6. What does a positive log2 fold change indicate?
7. Why is multiple-testing correction necessary?
8. What is the Benjamini-Hochberg procedure?
9. What is the difference between a p-value and an adjusted p-value?
10. Why should effect size be examined?
11. What do `pct.1` and `pct.2` represent in common Seurat marker results?
12. Which Seurat function identifies markers for all clusters?
13. Which Scanpy function ranks genes across groups?
14. What information does a dot plot provide?
15. Why should marker genes be checked using multiple visualisation methods?
16. How does cluster marker analysis differ from condition-level differential expression?
17. What is pseudoreplication?
18. Why should biological replicates be considered in condition-level comparisons?

---

## 17. Key points to remember

- Cluster marker genes help characterise computational cell populations.
- Differential expression compares gene expression between defined groups.
- One-versus-all analysis is commonly used for cluster marker identification.
- Pairwise comparisons investigate differences between selected clusters.
- Fold change describes the magnitude and direction of expression differences.
- Adjusted p-values account for multiple testing.
- The Benjamini-Hochberg method is commonly used to control false discovery rate.
- Marker selection should consider effect size, specificity and biological relevance.
- Seurat uses `FindAllMarkers()` and `FindMarkers()`.
- Scanpy uses `sc.tl.rank_genes_groups()`.
- Violin plots, feature plots, dot plots and heatmaps help interpret marker expression.
- Cluster marker analysis is different from condition-level differential expression.
- Condition-level comparisons must account for biological replication.

---

## 18. References and further reading

1. Squair JW et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications*.
   https://doi.org/10.1038/s41467-021-25960-2

2. Soneson C, Robinson MD. (2018). Bias, robustness and scalability in single-cell differential expression analysis. *Nature Methods*.
   https://doi.org/10.1038/nmeth.4612

3. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.
   https://doi.org/10.15252/msb.20188746

4. Seurat documentation — `FindAllMarkers`.
   https://satijalab.org/seurat/reference/findallmarkers

5. Seurat documentation — `FindMarkers`.
   https://satijalab.org/seurat/reference/findmarkers

6. Scanpy documentation — `rank_genes_groups`.
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.tl.rank_genes_groups.html

7. Scanpy documentation — `get.rank_genes_groups_df`.
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.get.rank_genes_groups_df.html
