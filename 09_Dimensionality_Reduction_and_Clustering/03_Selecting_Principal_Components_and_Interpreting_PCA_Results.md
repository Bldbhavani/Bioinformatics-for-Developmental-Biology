
# 03. Selecting Principal Components and Interpreting PCA Results

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why selecting principal components is necessary.
- Interpret PCA variance and standard deviation plots.
- Understand the elbow method.
- Examine genes contributing to individual PCs.
- Interpret positive and negative gene loadings.
- Identify technical and biological sources of variation.
- Examine the relationship between PCs and sample metadata.
- Compare different PC-selection strategies.
- Select PCs for neighbourhood graph construction.
- Perform PCA interpretation using Seurat and Scanpy.

---

## 2. Introduction

In the previous chapter, we learned that PCA transforms thousands of gene-expression measurements into a smaller number of principal components.

However, PCA may calculate dozens or hundreds of components.

Not every component is equally useful for downstream analysis.

Some components may capture important biological variation, while others may capture:

- Technical noise.
- Batch effects.
- Sequencing-depth differences.
- Cell-cycle variation.
- Other biological or experimental differences.

Selecting principal components is therefore an important part of single-cell analysis.

The selected components are commonly used to construct a cell-neighbourhood graph before clustering.

The objective is not simply to retain the largest possible number of PCs.

It is to identify a useful representation of the biological variation in the dataset while considering technical effects.

---

## 3. Why select principal components?

Consider a dataset in which PCA calculates 50 components.

```text
PCA output:

PC1
PC2
PC3
PC4
PC5
...
PC50
```

Using all 50 components may introduce dimensions that contribute little useful information.

Using too few components may miss meaningful differences between cell populations.

Therefore, PC selection helps balance:

- Retention of meaningful variation.
- Reduction of less informative dimensions.
- Computational efficiency.
- Stability of downstream clustering.

### Example

A researcher may compare:

```text
Analysis A: First 10 PCs

Analysis B: First 20 PCs

Analysis C: First 30 PCs
```

The resulting neighbourhood graphs and clusters can then be examined.

The best choice depends on the dataset and biological question.

---

## 4. Understanding standard deviation and explained variance

Each principal component captures a proportion of the total variance.

PCA software commonly reports:

- Eigenvalues.
- Standard deviations.
- Explained variance.
- Explained variance ratios.
- Cumulative explained variance.

### 4.1 Standard deviation

The standard deviation of a principal component describes the spread of cell scores along that component.

A larger standard deviation generally indicates more variation captured by that component.

### 4.2 Explained variance

Explained variance represents the amount of variation captured by an individual PC.

For a component:

\[
\text{Explained variance ratio}_i =
\frac{\lambda_i}{\sum_j \lambda_j}
\]

Where:

- \(\lambda_i\) is the eigenvalue for component \(i\).
- The denominator is the sum of eigenvalues across components.

### 4.3 Cumulative explained variance

Cumulative explained variance is the sum of the explained variance ratios up to a selected component.

For example:

| PC | Individual variance | Cumulative variance |
|---|---:|---:|
| PC1 | 18% | 18% |
| PC2 | 12% | 30% |
| PC3 | 9% | 39% |
| PC4 | 7% | 46% |
| PC5 | 5% | 51% |
| PC6 | 4% | 55% |

These are illustrative values.

The first six components together capture 55% of the total variance in this example.

### Important

Single-cell datasets often contain complex biological variation.

A relatively small cumulative explained variance does not automatically mean that the selected PCs are unsuitable.

---

## 5. Understanding the elbow method

The elbow method is a visual approach used to help select the number of principal components.

An elbow plot displays the variation captured by successive PCs.

The x-axis represents the PC number.

The y-axis commonly represents standard deviation or variance.

A typical pattern shows:

- A steep decline across early components.
- A gradual decline across later components.
- A flatter region where additional components contribute less variation.

The transition is called the elbow.

### Illustrative example

```text
Standard deviation
       |
       | *
       |   *
       |      *
       |         *
       |           *
       |             * * * * *
       |
       +---------------------------->
          PC1 PC2 PC3 PC4 PC5 PC6 ...
```

If the curve becomes relatively flat after PC15, a researcher might investigate using approximately 15 PCs.

This is a guide, not a universal rule.

### Limitations of the elbow method

- Some datasets do not show a clear elbow.
- The elbow can be subjective.
- Technical effects may contribute to early PCs.
- Biologically meaningful variation may appear in later PCs.
- Different preprocessing methods can change the curve.

The elbow plot should be interpreted together with other evidence.

---

## 6. Examining principal component loadings

PCA loadings describe how strongly each original feature contributes to a principal component.

In single-cell RNA-seq, the features are generally genes.

A component may have:

- Strong positive loadings for some genes.
- Strong negative loadings for other genes.
- Small loadings for many remaining genes.

Genes with larger absolute loadings contribute more strongly to that component.

### 6.1 Positive loadings

A positive loading means that a gene contributes in the positive direction of the component.

Cells with higher scores along that PC tend to have higher values for the gene, relative to the direction defined by the component.

### 6.2 Negative loadings

A negative loading means that the gene contributes in the opposite direction.

Cells with higher scores along that PC tend to have lower relative values for that gene, compared with genes contributing positively.

### Important

The overall sign of a principal component is arbitrary.

If all signs for a component are reversed, the PCA solution remains mathematically equivalent.

Therefore, interpret the relationship between genes and cell scores rather than treating positive and negative signs as biological labels.

---

## 7. Identifying genes that contribute to each PC

Examining highly weighted genes can help interpret the biological or technical patterns represented by a component.

For example, a component may be associated with:

- Epithelial identity.
- Immune-cell expression.
- Cell-cycle activity.
- Stress responses.
- Mitochondrial expression.
- Ribosomal expression.

These interpretations should be supported by multiple genes and relevant metadata.

### 7.1 Seurat: inspect loadings

```r
Loadings(
    seurat_object,
    reduction = "pca"
)[1:10, 1:5]
```

This displays an example selection of gene loadings across the first five PCs.

### 7.2 Seurat: visualise loadings

```r
VizDimLoadings(
    seurat_object,
    dims = 1:2,
    reduction = "pca"
)
```

### 7.3 Scanpy: inspect loadings

```python
loadings = adata.varm["PCs"]

print(loadings[:10, :5])
```

The rows correspond to genes and the columns correspond to principal components.

### 7.4 Identify genes with the largest absolute loadings

In Python:

```python
import numpy as np
import pandas as pd

pc_number = 0

pc_loadings = pd.Series(
    adata.varm["PCs"][:, pc_number],
    index=adata.var_names
)

top_genes = pc_loadings.abs().sort_values(
    ascending=False
).head(20)

print(top_genes)
```

This identifies genes with the largest absolute loading values.

To inspect their signed loadings:

```python
print(
    pc_loadings.loc[top_genes.index]
)
```

Do not interpret loading magnitude as a statistical significance value.

---

## 8. Identifying biological and technical sources of variation

A principal component may capture biological variation, technical variation or a combination of both.

Understanding what drives a component is important before using it for clustering.

### 8.1 Biological variation

Examples include:

- Different cell types.
- Cell-cycle stages.
- Developmental states.
- Differentiation status.
- Treatment responses.
- Tissue-specific expression.

### 8.2 Technical variation

Examples include:

- Sequencing depth.
- Library preparation differences.
- Batch effects.
- RNA quality.
- Sample processing.
- Technical differences between experiments.

### 8.3 Example

Suppose PC1 separates cells from two different samples.

This could represent:

- A genuine biological difference.
- A batch effect.
- A difference in sample quality.
- A combination of these factors.

The PC should not automatically be labelled as a biological difference.

Investigate sample metadata and contributing genes.

---

## 9. Examining PCs using metadata

Metadata helps determine whether particular PCs are associated with known experimental or technical variables.

Useful metadata may include:

- Sample ID.
- Treatment group.
- Tissue source.
- Sequencing batch.
- Number of detected genes.
- Total counts.
- Mitochondrial percentage.
- Cell-cycle scores.

### 9.1 Seurat: PCA plot coloured by metadata

```r
DimPlot(
    seurat_object,
    reduction = "pca",
    group.by = "sample"
)
```

Replace `sample` with the actual metadata column name.

Colouring by experimental condition:

```r
DimPlot(
    seurat_object,
    reduction = "pca",
    group.by = "condition"
)
```

### 9.2 Seurat: compare PCs with QC variables

```r
FeaturePlot(
    seurat_object,
    features = "percent.mt",
    reduction = "pca",
    dims = c(1, 2)
)
```

### 9.3 Scanpy: PCA coloured by metadata

```python
sc.pl.pca(
    adata,
    color="sample"
)
```

For experimental condition:

```python
sc.pl.pca(
    adata,
    color="condition"
)
```

For mitochondrial percentage:

```python
sc.pl.pca(
    adata,
    color="pct_counts_mt"
)
```

Replace metadata names with the actual columns in the dataset.

### Interpretation

Ask:

1. Are cells from different samples separated?
2. Does a particular condition dominate one PC?
3. Are cells with high mitochondrial percentages grouped together?
4. Is the variation associated with sequencing depth?
5. Does the separation correspond to a known biological difference?

These observations help guide subsequent analysis.

---

## 10. Using correlation to investigate technical effects

A PC score can be compared with QC measurements.

For example, a strong relationship between PC1 and total counts may indicate that sequencing depth contributes to variation along that component.

### 10.1 Seurat example

Extract PCA scores:

```r
pca_scores <- Embeddings(
    seurat_object,
    reduction = "pca"
)

metadata <- seurat_object@meta.data
```

Calculate correlation between PC1 and total counts:

```r
cor(
    pca_scores[, "PC_1"],
    metadata$nCount_RNA,
    method = "spearman"
)
```

Compare PC1 with mitochondrial percentage:

```r
cor(
    pca_scores[, "PC_1"],
    metadata$percent.mt,
    method = "spearman"
)
```

### 10.2 Scanpy example

```python
import pandas as pd
from scipy.stats import spearmanr

pc1 = adata.obsm["X_pca"][:, 0]

total_counts = adata.obs["total_counts"].to_numpy()

correlation, p_value = spearmanr(
    pc1,
    total_counts
)

print("Correlation:", correlation)

print("P-value:", p_value)
```

Compare PC1 with mitochondrial percentage:

```python
correlation, p_value = spearmanr(
    pc1,
    adata.obs["pct_counts_mt"].to_numpy()
)

print("Correlation:", correlation)

print("P-value:", p_value)
```

A correlation does not prove that a PC is exclusively technical or biological.

It identifies an association that should be investigated.

---

## 11. Comparing different PC-selection strategies

There are several ways to select principal components.

### 11.1 Elbow plot

Select components around the point where the decline in variation becomes less steep.

Advantage:
- Simple visual interpretation.

Limitation:
- The elbow may be unclear.

### 11.2 Explained variance

Examine the proportion of variance captured by successive components.

Advantage:
- Provides quantitative information.

Limitation:
- There is no universal percentage required for single-cell analysis.

### 11.3 Gene loading interpretation

Inspect genes contributing strongly to individual components.

Advantage:
- Helps understand the patterns represented by PCs.

Limitation:
- Requires biological knowledge and careful interpretation.

### 11.4 Downstream clustering stability

Compare clustering results using different PC ranges.

Advantage:
- Directly evaluates the effect of PC selection on downstream analysis.

Limitation:
- Requires additional computation and biological interpretation.

### Recommended approach

Use more than one method.

For example:

1. Examine the elbow plot.
2. Review explained variance.
3. Inspect major gene loadings.
4. Check associations with sample metadata and QC metrics.
5. Compare clustering stability using reasonable PC ranges.

---

## 12. Selecting PCs in Seurat

Seurat commonly uses the selected PCs during neighbourhood graph construction.

For example:

```r
seurat_object <- FindNeighbors(
    seurat_object,
    dims = 1:20
)
```

This uses the first 20 PCs to calculate cell-neighbour relationships.

The number 20 is illustrative.

It should be selected based on the PCA results.

The selected dimensions can then be used for clustering:

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5
)
```

The resolution controls clustering granularity and is a separate parameter from PC selection.

---

## 13. Selecting PCs in Scanpy

In Scanpy, PCA is followed by neighbourhood graph construction.

Example:

```python
sc.pp.neighbors(
    adata,
    n_neighbors=15,
    n_pcs=20
)
```

This uses the first 20 PCs to calculate the neighbourhood graph.

The values of `n_neighbors` and `n_pcs` are separate parameters.

The graph can then be used for clustering:

```python
sc.tl.leiden(
    adata,
    resolution=0.5
)
```

The Leiden resolution is illustrative.

Use a resolution appropriate for the dataset and analytical objective.

---

## 14. Understanding the effect of too few or too many PCs

### 14.1 Too few PCs

Using too few components may:

- Miss important biological variation.
- Merge distinct cell populations.
- Reduce the resolution of cell relationships.
- Exclude meaningful expression patterns.

### 14.2 Too many PCs

Using too many components may:

- Include less informative variation.
- Increase the influence of noise.
- Affect neighbourhood relationships.
- Produce less stable clustering.

These effects are dataset-dependent.

More PCs do not automatically produce better results, and fewer PCs do not automatically produce cleaner results.

### 14.3 Practical comparison

Compare several reasonable choices.

For example:

```text
First 10 PCs
First 20 PCs
First 30 PCs
```

Evaluate:

- Neighbourhood graph structure.
- Cluster assignments.
- Cluster marker genes.
- Biological interpretability.
- Stability across parameter choices.

---

## 15. Common mistakes and troubleshooting

### Mistake 1: Selecting PCs only from the elbow plot

Some datasets have no clear elbow.

**Correction:** Combine visual inspection with gene loadings, metadata and downstream stability.

### Mistake 2: Assuming high variance means biological importance

Technical factors may explain substantial variation.

**Correction:** Examine QC metrics and experimental metadata.

### Mistake 3: Treating positive and negative loadings as fixed biological labels

The sign of a principal component can be reversed without changing the PCA solution.

**Correction:** Interpret the relative contributions of genes and cell scores.

### Mistake 4: Using the same number of PCs for every dataset

Different datasets have different structures.

**Correction:** Select PCs based on the actual PCA results.

### Mistake 5: Ignoring batch effects

Batch variation may dominate one or more components.

**Correction:** Visualise PCs by sample and batch.

### Mistake 6: Confusing the number of PCs with clustering resolution

These parameters control different stages of analysis.

**Correction:** PC selection controls the dimensions used to construct the graph; resolution controls clustering granularity.

### Mistake 7: Assuming correlation proves causation

A PC associated with mitochondrial percentage is not necessarily caused entirely by mitochondrial expression.

**Correction:** Investigate multiple variables and gene contributions.

---

## 16. Practical exercise

Use a QC-processed single-cell dataset with PCA already calculated or perform PCA using Seurat or Scanpy.

### Part A: Examine explained variance

Generate an elbow plot or PCA variance-ratio plot.

Record:

- The first five PCs with the highest explained variance.
- The approximate point where the curve becomes flatter.
- Whether the elbow is clear or ambiguous.

### Part B: Examine gene loadings

For PC1, PC2 and PC3:

- Identify the ten genes with the largest absolute loadings.
- Separate positive and negative loadings.
- Investigate their known biological functions.

### Part C: Compare metadata

Colour PCA plots by:

- Sample ID.
- Experimental condition.
- Mitochondrial percentage.
- Total counts.

Describe the visible patterns.

### Part D: Investigate associations

Calculate correlations between selected PCs and QC metrics.

Record the correlation values.

### Part E: Compare PC ranges

Prepare downstream neighbourhood graphs using reasonable alternative PC ranges.

For example:

- First 10 PCs.
- First 20 PCs.
- First 30 PCs.

Compare the resulting clustering patterns.

### Part F: Make a selection

Choose a suitable number of PCs.

Explain your decision using:

- Variance patterns.
- Gene loadings.
- Metadata.
- Clustering stability.

Do not use an arbitrary number without justification.

---

## 17. Self-assessment questions

1. Why is PC selection important?
2. What is explained variance?
3. What is cumulative explained variance?
4. What does an elbow plot show?
5. What are PCA loadings?
6. What does a positive gene loading represent?
7. Why is the sign of a PC arbitrary?
8. How can metadata help interpret PCs?
9. Why should PCs be compared with mitochondrial percentage and total counts?
10. What can happen if too few PCs are selected?
11. What can happen if too many PCs are selected?
12. How can clustering stability help with PC selection?
13. What is the difference between PC selection and clustering resolution?
14. Why should technical and biological variation be investigated separately?

---

## 18. Key points to remember

- PC selection determines which dimensions are used for subsequent analysis.
- Explained variance describes the variation captured by each PC.
- The elbow method provides a visual guide.
- PCA loadings identify genes contributing to each component.
- PCA scores describe cell positions along components.
- Positive and negative loading signs are relative and mathematically arbitrary.
- Metadata can help identify biological and technical sources of variation.
- Correlation with QC variables can reveal potential technical influences.
- PC selection should consider multiple sources of evidence.
- The selected PCs are commonly used for neighbourhood graph construction.
- PC selection and clustering resolution are separate decisions.

---

## 19. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.  
   https://doi.org/10.15252/msb.20188746

2. Stuart T et al. (2019). Comprehensive Integration of Single-Cell Data. *Cell*.  
   https://doi.org/10.1016/j.cell.2019.05.031

3. Seurat documentation — Dimensional reduction.  
   https://satijalab.org/seurat/articles/dim_reduction_vignette

4. Scanpy documentation — PCA.  
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.pp.pca.html

5. scikit-learn documentation — Principal Component Analysis.  
   https://scikit-learn.org/stable/modules/generated/sklearn.decomposition.PCA.html

