
# 02. Principal Component Analysis (PCA) in Single-Cell RNA-seq

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the purpose of PCA in single-cell RNA-seq.
- Understand genes, cells and dimensions in an expression matrix.
- Explain variance and covariance.
- Understand principal components and their importance.
- Distinguish PC1, PC2 and subsequent components.
- Understand explained variance and standard deviation.
- Interpret an elbow plot.
- Examine genes contributing to principal components.
- Perform PCA using Seurat and Scanpy.
- Select principal components for downstream analysis.
- Recognise common PCA interpretation errors.

---

## 2. Introduction to PCA

Principal Component Analysis (PCA) is a linear dimensionality-reduction method.

Single-cell RNA-seq datasets commonly contain thousands of genes measured across thousands of cells.

Analysing all genes simultaneously can be computationally demanding.

PCA transforms the original gene-expression variables into a smaller set of new variables called principal components.

These components summarise patterns of variation in the original data.

PCA is commonly used before:

- Neighbourhood graph construction.
- Cell clustering.
- UMAP visualisation.
- t-SNE visualisation.
- Exploration of major expression patterns.

PCA does not directly identify cell types or remove all technical variation.

Its purpose is to create a reduced representation of the data.

---

## 3. Understanding the input expression matrix

Consider a simplified gene-expression matrix:

| Cell | Gene A | Gene B | Gene C | Gene D |
|---|---:|---:|---:|---:|
| Cell 1 | 5 | 0 | 8 | 2 |
| Cell 2 | 4 | 1 | 7 | 2 |
| Cell 3 | 0 | 9 | 1 | 6 |
| Cell 4 | 1 | 8 | 2 | 5 |

Each row represents a cell, and each column represents a gene in this example.

In typical single-cell RNA-seq analysis:

- Cells are observations.
- Genes are features.
- Expression measurements are the values.

A real dataset may contain 20,000 genes and 5,000 cells.

This creates a high-dimensional expression matrix.

PCA identifies combinations of genes that capture major patterns of variation across cells.

### Matrix orientation

The orientation differs between common analysis frameworks.

| Software | Matrix orientation |
|---|---|
| Seurat | Genes × cells |
| Scanpy / AnnData | Cells × genes |

The software handles the matrix orientation internally when PCA is performed through its standard functions.

---

## 4. Understanding variance

Variance measures how much values differ from their mean.

Consider two genes:

```text
Gene A expression:

5, 5, 5, 5, 5

Gene B expression:

1, 3, 5, 7, 9
```

Gene A has no variation in this example.

Gene B shows variation across the observations.

Genes with varying expression patterns may help distinguish cell populations.

However, high variance does not automatically mean that a gene is biologically important.

Variation can arise from:

- Biological differences.
- Technical noise.
- Sequencing depth.
- Batch effects.
- Cell-cycle differences.
- Other experimental factors.

PCA captures patterns of variation, whether biological or technical.

---

## 5. Understanding covariance

Covariance describes how two variables vary together.

For example:

- Two genes may increase together.
- One gene may increase while another decreases.
- Two genes may show little relationship.

Consider:

| Cell | Gene A | Gene B |
|---|---:|---:|
| Cell 1 | 2 | 3 |
| Cell 2 | 4 | 5 |
| Cell 3 | 6 | 7 |
| Cell 4 | 8 | 9 |

Both genes increase together.

They show positive covariance.

Now consider:

| Cell | Gene A | Gene C |
|---|---:|---:|
| Cell 1 | 2 | 9 |
| Cell 2 | 4 | 7 |
| Cell 3 | 6 | 5 |
| Cell 4 | 8 | 3 |

As Gene A increases, Gene C decreases.

They show negative covariance.

PCA uses relationships between variables to identify major patterns of variation.

---

## 6. What are principal components?

Principal components are new variables created as linear combinations of the original variables.

In single-cell RNA-seq, each principal component is calculated from gene-expression measurements.

For example:

```text
Original genes:

Gene A
Gene B
Gene C
Gene D
Gene E
...
Gene 20,000

        |
        v

PCA

        |
        v

PC1
PC2
PC3
PC4
PC5
...
```

Each component represents a direction in the original feature space.

### 6.1 First principal component (PC1)

PC1 captures the greatest possible variance along one linear direction.

It represents the strongest overall pattern of variation identified by PCA.

### 6.2 Second principal component (PC2)

PC2 captures the greatest remaining variance while being orthogonal to PC1.

It represents a different pattern of variation from PC1.

### 6.3 Subsequent principal components

PC3, PC4 and later components capture additional patterns of variation.

The amount of variation explained generally decreases as the component number increases.

### Important

PC1 does not necessarily represent the most biologically important process.

It may reflect:

- Cell-type differences.
- Cell-cycle variation.
- Sequencing depth.
- Batch effects.
- Other technical or biological differences.

Principal components require interpretation.

---

## 7. How PCA works conceptually

PCA can be understood through the following simplified sequence:

```text
Gene-expression matrix
          |
          v
Prepare and scale selected features
          |
          v
Examine patterns of variation
          |
          v
Calculate principal components
          |
          v
Rank components by explained variance
          |
          v
Select useful components
          |
          v
Use them for downstream analysis
```

Mathematically, PCA identifies directions that maximise variance while keeping the principal components orthogonal to one another.

The calculation can be performed using eigenvalue decomposition or singular value decomposition (SVD).

### 7.1 Eigenvectors

Eigenvectors describe the directions of the principal components.

### 7.2 Eigenvalues

Eigenvalues describe the amount of variance associated with each principal component.

A larger eigenvalue indicates that the component explains more variance.

### 7.3 Singular value decomposition

SVD is a matrix factorisation method commonly used to calculate PCA efficiently.

Single-cell analysis software often uses efficient implementations of SVD, especially for large datasets.

You do not need to calculate eigenvectors or eigenvalues manually when using Seurat or Scanpy.

---

## 8. Feature selection before PCA

PCA is commonly performed on selected informative genes rather than every gene in the original expression matrix.

Highly variable gene selection is frequently used before PCA.

### Why select highly variable genes?

Genes with little variation across cells may contribute limited information for distinguishing cell populations.

Selecting variable genes helps focus PCA on features that show variation across the dataset.

A typical workflow is:

```text
Normalised expression matrix
          |
          v
Highly variable gene selection
          |
          v
Scale selected genes
          |
          v
PCA
```

The exact workflow depends on the software and analysis strategy.

### Important distinction

Highly variable gene selection is not the same as PCA.

- Highly variable gene selection identifies a subset of genes.
- PCA transforms the selected expression features into principal components.

---

## 9. Scaling genes before PCA

Genes may have different expression ranges and variances.

Scaling is commonly used so that genes contribute according to their standardised expression patterns rather than simply their original variance.

A commonly used approach is z-score scaling:

\[
Z = \frac{X-\mu}{\sigma}
\]

Where:

- \(X\) = original expression value.
- \(\mu\) = mean expression.
- \(\sigma\) = standard deviation.
- \(Z\) = scaled expression value.

After scaling, each gene is centred around zero and scaled according to its standard deviation.

### Why scale genes?

Without scaling, genes with larger variance may dominate PCA.

Scaling can make the contribution of selected genes more comparable.

### Important considerations

Scaling choices depend on the analysis.

In single-cell workflows, scaling is generally performed on normalised expression values rather than raw counts.

Do not confuse scaling with normalisation.

- Normalisation adjusts expression measurements across cells.
- Scaling standardises expression values across observations for each feature.

---

## 10. Explained variance

Explained variance describes how much of the total variation is captured by each principal component.

For example, consider this illustrative result:

| Component | Explained variance |
|---|---:|
| PC1 | 20% |
| PC2 | 15% |
| PC3 | 10% |
| PC4 | 8% |
| PC5 | 5% |

PC1 captures 20% of the variance.

PC2 captures another 15%.

Together, PC1 and PC2 capture 35% of the total variance.

These values are hypothetical and are not expected results for every dataset.

### Cumulative explained variance

Cumulative explained variance is the total variance explained by the first several components.

For example:

| Component | Individual variance | Cumulative variance |
|---|---:|---:|
| PC1 | 20% | 20% |
| PC2 | 15% | 35% |
| PC3 | 10% | 45% |
| PC4 | 8% | 53% |
| PC5 | 5% | 58% |

This helps assess how much information is represented by a selected number of components.

However, a fixed cumulative variance target is not always appropriate for single-cell analysis.

The useful number of PCs should also be evaluated in relation to downstream clustering and biological structure.

---

## 11. Understanding an elbow plot

An elbow plot displays the amount of variation explained by each principal component.

The x-axis represents the principal component number.

The y-axis represents a measure of variation, commonly standard deviation or variance explained.

A typical pattern may look like:

```text
Variation
   |
   | *
   |   *
   |      *
   |        *
   |          *
   |            * * * * *
   |
   +---------------------------->
       PC1 PC2 PC3 PC4 PC5 ...
```

The plot may show a steep decline followed by a flatter region.

The point where the decline becomes less steep is often called the elbow.

### Why is the elbow useful?

It provides a visual guide for deciding how many principal components to retain.

For example, if the curve becomes relatively flat after PC20, a researcher may investigate using approximately 20 PCs.

This is not an automatic rule.

The appropriate number depends on:

- Dataset size.
- Biological heterogeneity.
- Technical variation.
- Downstream analysis.
- The structure of the PCA results.

### Important

Do not select PCs only because they produce the clearest-looking UMAP plot.

The selected components should also capture meaningful variation.

---

## 12. PCA in Seurat

Seurat provides `RunPCA()` to perform principal component analysis.

### 12.1 Load Seurat

```r
library(Seurat)
```

Assume the Seurat object has already undergone:

- Basic QC.
- Cell filtering.
- Normalisation.
- Highly variable gene selection.

### 12.2 Inspect highly variable genes

```r
head(
    VariableFeatures(seurat_object)
)
```

Check the number selected:

```r
length(
    VariableFeatures(seurat_object)
)
```

### 12.3 Scale the selected features

```r
seurat_object <- ScaleData(
    seurat_object,
    features = VariableFeatures(seurat_object)
)
```

### 12.4 Run PCA

```r
seurat_object <- RunPCA(
    seurat_object,
    features = VariableFeatures(seurat_object)
)
```

By default, Seurat stores the PCA result in the object's dimensional-reduction information.

### 12.5 Inspect PCA results

```r
seurat_object[["pca"]]
```

Inspect the cell embeddings:

```r
head(
    Embeddings(
        seurat_object,
        reduction = "pca"
    )
)
```

Each row represents a cell.

Each column represents a principal component score.

### 12.6 Visualise an elbow plot

```r
ElbowPlot(
    seurat_object,
    ndims = 50
)
```

The plot helps assess the number of PCs to consider for downstream analysis.

### 12.7 Examine genes contributing to PCs

```r
VizDimLoadings(
    seurat_object,
    dims = 1:2,
    reduction = "pca"
)
```

Inspect the strongest positive and negative gene loadings:

```r
print(
    Loadings(
        seurat_object,
        reduction = "pca"
    )[1:10, 1:2]
)
```

Gene loadings help identify which genes contribute to a principal component.

---

## 13. PCA in Scanpy

Scanpy provides `sc.pp.pca()` to perform PCA.

### 13.1 Load Scanpy

```python
import scanpy as sc
```

Assume the AnnData object has already undergone QC, filtering and normalisation.

### 13.2 Identify highly variable genes

If not already calculated:

```python
sc.pp.highly_variable_genes(
    adata,
    n_top_genes=2000,
    flavor="seurat"
)
```

### 13.3 Scale the data

```python
sc.pp.scale(
    adata,
    max_value=10
)
```

This standardises expression values.

The clipping limit is an example parameter and may be adjusted according to the workflow.

### 13.4 Run PCA

```python
sc.tl.pca(
    adata,
    n_comps=50,
    use_highly_variable=True
)
```

This calculates 50 principal components using highly variable genes.

The number should be selected according to the dataset.

### 13.5 Inspect PCA results

```python
print(adata.obsm["X_pca"].shape)
```

The output contains cell-level principal component scores.

Inspect the variance ratios:

```python
print(
    adata.uns["pca"]["variance_ratio"]
)
```

### 13.6 Visualise the PCA results

```python
sc.pl.pca(
    adata,
    color="n_genes_by_counts"
)
```

This can help examine whether a QC variable is associated with variation in PCA space.

### 13.7 Plot the explained variance

```python
sc.pl.pca_variance_ratio(
    adata,
    n_pcs=50,
    log=True
)
```

This helps assess how much variance is captured by each component.

---

## 14. Understanding PCA loadings and cell scores

Two important outputs of PCA are loadings and scores.

### 14.1 PCA loadings

Loadings describe how strongly the original variables contribute to a principal component.

In single-cell RNA-seq, the variables are genes.

A gene with a large positive loading contributes strongly in the positive direction of that component.

A gene with a large negative loading contributes strongly in the opposite direction.

The sign of a component is mathematically arbitrary: reversing all signs does not change the PCA solution.

### 14.2 PCA scores

Scores describe the position of each cell along the principal components.

For example:

| Cell | PC1 score | PC2 score |
|---|---:|---:|
| Cell 1 | 2.5 | 1.1 |
| Cell 2 | 2.1 | 0.8 |
| Cell 3 | -2.0 | 1.5 |
| Cell 4 | -2.4 | 1.2 |

These are hypothetical values.

Cells with similar scores across the selected components may have similar expression patterns.

### Difference

| PCA output | Represents |
|---|---|
| Loadings | Contribution of genes to PCs |
| Scores | Position of cells along PCs |

Both are useful for interpreting PCA.

---

## 15. Interpreting principal components biologically

PCA can help reveal major patterns in a dataset.

For example:

- PC1 may separate epithelial and immune populations.
- PC2 may reflect cell-cycle variation.
- PC3 may reflect a developmental state.
- Another component may be associated with batch variation.

These are possible interpretations, not universal patterns.

### 15.1 Examine gene loadings

Identify genes with strong positive and negative loadings.

### 15.2 Compare cell metadata

Check whether cells at different ends of a component differ in:

- Sample identity.
- Experimental condition.
- Cell-cycle state.
- Tissue origin.
- QC metrics.

### 15.3 Investigate technical effects

If a component strongly correlates with sequencing depth or mitochondrial percentage, investigate whether technical variation is influencing the analysis.

### Important

Do not assign a biological function to a PC based on one gene alone.

Examine multiple contributing genes and relevant metadata.

---

## 16. Choosing the number of principal components

Selecting the number of PCs is an important analytical decision.

Too few PCs may fail to capture meaningful variation.

Too many PCs may introduce additional noise or less useful variation into downstream analysis.

Consider:

1. Elbow plot.
2. Explained variance.
3. Gene loadings.
4. Biological patterns.
5. Dataset size.
6. Stability of downstream clustering.
7. Technical variation.

### Example

A researcher may compare downstream results using:

- First 15 PCs.
- First 20 PCs.
- First 30 PCs.

The resulting neighbourhood graphs and clusters can then be examined for stability and biological interpretability.

The best choice should be justified rather than selected automatically.

---

## 17. Common PCA mistakes and troubleshooting

### Mistake 1: Running PCA directly on raw counts without appropriate preprocessing

Raw counts contain substantial differences in library size and expression scale.

**Correction:** Follow an appropriate normalisation, feature-selection and scaling workflow.

### Mistake 2: Using all genes without considering feature selection

Genes with very limited variation may contribute little useful information.

**Correction:** Consider highly variable gene selection before PCA.

### Mistake 3: Confusing normalisation and scaling

These are separate preprocessing procedures.

**Correction:** Normalisation adjusts measurements across cells; scaling standardises feature values.

### Mistake 4: Assuming PC1 represents the most important biological process

PC1 captures the greatest variance, not necessarily the greatest biological importance.

**Correction:** Examine gene loadings and metadata.

### Mistake 5: Selecting PCs using only an arbitrary fixed number

The same number of PCs is not suitable for every dataset.

**Correction:** Examine variance patterns and downstream results.

### Mistake 6: Ignoring batch effects

Technical variation may contribute strongly to PCA.

**Correction:** Colour PCA plots by sample and batch to investigate patterns.

### Mistake 7: Misinterpreting negative PC scores

Negative scores do not mean negative gene expression.

**Correction:** Understand that scores represent positions relative to the component direction.

### Mistake 8: Treating PCA as a clustering algorithm

PCA creates a reduced representation but does not assign cluster identities.

**Correction:** Use an appropriate clustering method after constructing the cell-neighbourhood graph.

---

## 18. Practical exercise

Use a QC-processed single-cell RNA-seq dataset.

### Part A: Inspect the dataset

Record:

- Number of cells.
- Number of genes.
- Normalisation method.
- Number of highly variable genes.

### Part B: Perform PCA

Use Seurat or Scanpy.

Calculate a suitable number of principal components.

### Part C: Examine explained variance

Generate an elbow or variance-ratio plot.

Identify where the decline in explained variance becomes less steep.

### Part D: Examine loadings

Identify genes with strong positive and negative loadings for PC1 and PC2.

Record the genes and investigate their known functions.

### Part E: Examine cell scores

Visualise cells using their first two principal components.

Colour the plot by a relevant metadata variable, such as sample or experimental condition.

### Part F: Investigate technical variation

Check whether principal components are associated with:

- Total counts.
- Number of detected genes.
- Mitochondrial percentage.
- Sample identity.

### Part G: Select PCs

Choose a set of components for subsequent neighbourhood graph construction.

Write down why you selected that number.

Do not assume that the example number of PCs in this chapter is appropriate for every dataset.

---

## 19. Self-assessment questions

1. What does PCA stand for?
2. Why is PCA used in single-cell RNA-seq?
3. What is variance?
4. What is covariance?
5. What is a principal component?
6. What does PC1 represent?
7. How does PC2 differ from PC1?
8. What are eigenvectors and eigenvalues?
9. What is the role of singular value decomposition?
10. What is explained variance?
11. What is cumulative explained variance?
12. What does an elbow plot show?
13. What are PCA loadings?
14. What are PCA scores?
15. Why is scaling performed before PCA?
16. How does PCA differ from UMAP?
17. Why should technical variation be examined in PCA?
18. Why is selecting the number of PCs important?

---

## 20. Key points to remember

- PCA is a linear dimensionality-reduction method.
- It transforms original features into principal components.
- PC1 captures the greatest possible variance along one direction.
- Subsequent components capture additional, orthogonal patterns of variation.
- Highly variable genes are commonly selected before PCA.
- Scaling is commonly performed before PCA.
- Explained variance indicates how much variation each PC captures.
- An elbow plot helps guide PC selection.
- Loadings describe gene contributions to PCs.
- Scores describe the positions of cells along PCs.
- PCA captures technical and biological variation.
- PCA does not directly identify cell types or perform clustering.
- The selected PCs are commonly used for neighbourhood graph construction.

---

## 21. References and further reading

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

