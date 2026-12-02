
# 08. t-SNE: An Alternative Method for Single-Cell Visualisation

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why t-SNE is used in single-cell RNA-seq analysis.
- Understand the basic principle of t-SNE.
- Explain similarities and differences between t-SNE and UMAP.
- Understand perplexity and other important t-SNE parameters.
- Generate t-SNE embeddings using Seurat and Scanpy.
- Interpret t-SNE plots carefully.
- Recognise the limitations of t-SNE.
- Understand why visual separation does not automatically indicate distinct biological cell types.

---

## 2. Introduction

Single-cell RNA-seq datasets contain expression measurements for thousands of genes across individual cells.

After preprocessing and dimensionality reduction, researchers often want to visualise relationships between cells.

PCA reduces the dimensionality of the dataset, but it may not capture all complex nonlinear relationships.

Two widely used nonlinear dimensionality-reduction techniques are:

1. UMAP — Uniform Manifold Approximation and Projection.
2. t-SNE — t-distributed Stochastic Neighbour Embedding.

Both methods transform high-dimensional data into a lower-dimensional representation.

t-SNE is particularly known for visualising local neighbourhood relationships and identifying patterns of similarity between observations.

In single-cell analysis, it can help researchers explore groups of cells with similar expression profiles.

### Typical workflow

```text
Single-cell gene-expression matrix
              |
              v
Quality control and preprocessing
              |
              v
Normalisation and feature selection
              |
              v
PCA
              |
              v
Selected principal components
              |
              v
t-SNE
              |
              v
Two-dimensional visualisation
```

---

## 3. What is t-SNE?

t-SNE stands for:

**t-distributed Stochastic Neighbour Embedding.**

It is a nonlinear dimensionality-reduction method developed for visualising high-dimensional data.

Its main objective is to preserve important local similarities between observations when representing them in fewer dimensions.

In a typical single-cell application:

- Each cell is represented by a high-dimensional expression profile.
- Similarity between cells is estimated in the input space.
- The algorithm creates a lower-dimensional representation.
- The positions of cells are optimised to represent local similarities.

The result is commonly a two-dimensional plot.

Each point represents one cell.

### Important

t-SNE is a visualisation technique. It does not independently perform biological cell-type annotation or establish developmental relationships.

---

## 4. Why is t-SNE used?

Imagine a dataset containing:

- 5,000 cells.
- 2,000 selected genes.
- Multiple cell populations.
- Several experimental conditions.

It is difficult to understand the relationships between all cells by examining thousands of expression measurements.

t-SNE provides a two-dimensional representation that can help researchers explore local cellular similarities.

It can be useful for:

- Exploring cellular populations.
- Visualising groups of similar cells.
- Identifying potentially unusual cell populations.
- Comparing visual patterns with cluster assignments.
- Exploring differences between experimental conditions.

The resulting plot should always be interpreted alongside marker genes, QC measurements and sample metadata.

---

## 5. How does t-SNE work conceptually?

t-SNE works by comparing similarity relationships in the original high-dimensional space with relationships in a lower-dimensional space.

The process can be understood in four stages.

### Step 1: Calculate similarities in the high-dimensional space

The algorithm estimates how similar observations are to one another.

Nearby cells receive higher similarity values than distant cells.

These similarities are represented using probability distributions.

### Step 2: Represent similarities in the low-dimensional space

The algorithm assigns low-dimensional coordinates to the observations.

For a standard visualisation, these coordinates are usually two-dimensional.

### Step 3: Compare the two similarity distributions

The algorithm compares the high-dimensional and low-dimensional similarity distributions.

It uses a divergence measure called Kullback–Leibler divergence (KL divergence).

### Step 4: Optimise the embedding

The algorithm adjusts the positions of points to reduce the difference between the two distributions.

This process produces the final t-SNE embedding.

### Conceptual workflow

```text
High-dimensional expression data
             |
             v
Calculate cell similarities
             |
             v
Convert similarities into probabilities
             |
             v
Create low-dimensional representation
             |
             v
Compare probability distributions
             |
             v
Optimise using KL divergence
             |
             v
Final t-SNE embedding
```

---

## 6. Understanding perplexity

Perplexity is one of the most important t-SNE parameters.

It is related to the effective number of neighbouring observations considered when estimating local similarities.

It influences the scale of neighbourhood relationships represented by the algorithm.

### Lower perplexity

A lower perplexity generally places more emphasis on smaller local neighbourhoods.

Possible effects:

- Fine-scale structures may become more visible.
- The embedding may become more fragmented.
- Small groups may appear more distinct.

### Higher perplexity

A higher perplexity generally considers broader neighbourhood relationships.

Possible effects:

- Broader patterns may become more apparent.
- Some small local structures may become less prominent.
- The overall arrangement may change.

### Important

Perplexity is not simply a fixed number of nearest neighbours.

It is a parameter related to the entropy of the probability distribution used by t-SNE.

The appropriate value depends on the dataset and the implementation.

### Practical example

You can compare several perplexity values:

```text
perplexity = 5
perplexity = 15
perplexity = 30
perplexity = 50
```

These are example values, not universal recommendations.

The perplexity must also be appropriate for the number of observations in the dataset.

---

## 7. Other important t-SNE parameters

### 7.1 n_components

Controls the number of dimensions in the output embedding.

Common values:

```text
n_components = 2
n_components = 3
```

Two-dimensional embeddings are commonly used for visualisation.

### 7.2 learning_rate

Controls the step size used during optimisation.

An unsuitable learning rate may produce poor or unstable embeddings.

### 7.3 n_iter or max_iter

Controls the number of optimisation iterations.

The parameter name depends on the software and version.

### 7.4 random_state

Controls the random initialisation and stochastic behaviour.

Setting a fixed random seed helps improve reproducibility.

### 7.5 metric

Defines how distances or similarities are calculated in the input space.

Examples include:

- Euclidean distance.
- Manhattan distance.
- Cosine distance, where supported by the implementation.

### 7.6 Initialization

The initial positions of points can influence the optimisation process.

Some implementations allow random or PCA-based initialisation.

### Important

Always check the installed software documentation because parameter names, defaults and supported options can change between versions.

---

## 8. t-SNE using Seurat

Seurat provides `RunTSNE()` to calculate a t-SNE embedding.

The usual workflow is to calculate PCA first and then use selected principal components as input.

### 8.1 Basic t-SNE workflow

```r
seurat_object <- RunTSNE(
    seurat_object,
    reduction = "pca",
    dims = 1:20
)
```

This calculates t-SNE using the first 20 principal components.

The number of PCs is illustrative and should be selected based on the dataset.

### 8.2 Specify perplexity

```r
seurat_object <- RunTSNE(
    seurat_object,
    reduction = "pca",
    dims = 1:20,
    perplexity = 30,
    seed.use = 42
)
```

Parameters:

- `reduction = "pca"`: uses PCA coordinates as input.
- `dims = 1:20`: selects the first 20 PCs.
- `perplexity = 30`: sets the perplexity.
- `seed.use = 42`: sets the random seed.

### 8.3 Visualise the t-SNE embedding

```r
DimPlot(
    seurat_object,
    reduction = "tsne"
)
```

### 8.4 Colour by cluster

```r
DimPlot(
    seurat_object,
    reduction = "tsne",
    group.by = "seurat_clusters",
    label = TRUE
)
```

### 8.5 Colour by sample

```r
DimPlot(
    seurat_object,
    reduction = "tsne",
    group.by = "sample"
)
```

### 8.6 Colour by experimental condition

```r
DimPlot(
    seurat_object,
    reduction = "tsne",
    group.by = "condition"
)
```

Replace metadata column names with those available in your object.

---

## 9. t-SNE using Scanpy

Scanpy provides t-SNE through `sc.tl.tsne()`.

It is generally useful to calculate PCA before running t-SNE.

### 9.1 Calculate PCA

```python
sc.tl.pca(
    adata,
    n_comps=50
)
```

This calculates up to 50 principal components, subject to the dimensions of the input data.

If PCA has already been calculated, this step may not be necessary.

### 9.2 Calculate t-SNE

```python
sc.tl.tsne(
    adata,
    use_rep="X_pca",
    perplexity=30,
    random_state=42
)
```

Parameters:

- `use_rep="X_pca"`: uses PCA coordinates.
- `perplexity=30`: sets the perplexity.
- `random_state=42`: sets the random seed.

Check the installed Scanpy version for the current function signature and available parameters.

### 9.3 Visualise t-SNE

```python
sc.pl.tsne(adata)
```

### 9.4 Colour by cluster

```python
sc.pl.tsne(
    adata,
    color="leiden"
)
```

### 9.5 Colour by sample

```python
sc.pl.tsne(
    adata,
    color="sample"
)
```

### 9.6 Colour by QC metrics

```python
sc.pl.tsne(
    adata,
    color=[
        "total_counts",
        "n_genes_by_counts",
        "pct_counts_mt"
    ]
)
```

Replace these metadata names if your dataset uses different column names.

---

## 10. Understanding t-SNE plots

A t-SNE plot usually contains two axes:

- t-SNE1.
- t-SNE2.

Each point represents a cell.

The axes are coordinates in the low-dimensional embedding.

They do not correspond to individual genes or directly interpretable biological measurements.

### 10.1 Compact groups

Cells may form compact visual groups.

This suggests that the embedding represents their local similarity relationships in a concentrated region.

Investigate whether the cells share marker genes or biological characteristics.

### 10.2 Separated groups

Two groups may appear far apart.

This does not automatically prove that they are biologically unrelated.

t-SNE focuses on preserving local similarities, and the global arrangement can be distorted.

### 10.3 Overlapping groups

Overlapping regions may indicate similar local relationships or insufficient visual separation.

Investigate their marker genes and cluster assignments.

### 10.4 Continuous patterns

Some populations may appear as gradual structures instead of isolated groups.

These patterns may be consistent with continuous changes in cell state.

However, t-SNE alone cannot establish a developmental trajectory.

### 10.5 Isolated points

Isolated points may represent:

- Rare cells.
- Outliers.
- Low-quality cells.
- Technical artefacts.
- Cells with unusual expression profiles.

Investigate them before assigning biological meaning.

---

## 11. Understanding the limitations of t-SNE

t-SNE is useful for visualisation, but it has several important limitations.

### 11.1 Global distances are difficult to interpret

The distance between two groups on a t-SNE plot does not reliably represent their original high-dimensional distance.

### 11.2 Cluster sizes may be misleading

The apparent size or area of a group does not necessarily reflect the number of cells or the biological diversity of that population.

Always examine actual cell counts.

### 11.3 Density can be distorted

The density of points in the embedding does not necessarily preserve density in the original high-dimensional space.

### 11.4 Results depend on parameters

Different perplexity values and other settings can produce different visual layouts.

### 11.5 Computational requirements

t-SNE can become computationally demanding for large datasets, although modern implementations use optimisations to improve performance.

### 11.6 Visual separation is not biological validation

A separated group is not automatically a distinct cell type.

Biological interpretation requires additional evidence.

---

## 12. Comparing t-SNE, UMAP and PCA

These methods have different mathematical principles and analysis objectives.

| Feature | PCA | UMAP | t-SNE |
|---|---|---|---|
| Method | Linear | Nonlinear | Nonlinear |
| Main purpose | Dimensionality reduction and variation analysis | Visualisation and low-dimensional representation | Visualisation |
| Preserves | Directions of maximum variance | Important neighbourhood relationships | Local similarity relationships |
| Output | Principal components | UMAP coordinates | t-SNE coordinates |
| Explained variance | Available | Not directly available | Not directly available |
| Global distances | Interpretable within the PCA representation, with appropriate scaling and context | Require caution | Generally difficult to interpret |
| Important parameter | Number of PCs | n_neighbors, min_dist | Perplexity |
| Common role | Input to downstream analysis | Visualising cellular relationships | Visualising cellular relationships |

### Practical interpretation

PCA is commonly used before UMAP or t-SNE to reduce the number of dimensions and remove some noise.

UMAP and t-SNE then create visual embeddings from the selected representation.

Neither visualisation should replace quantitative analysis or biological validation.

---

## 13. Comparing UMAP and t-SNE in practice

When analysing a single-cell dataset, it can be useful to generate both embeddings.

Compare:

1. Whether similar groups of cells appear together.
2. Whether known marker-defined populations remain recognisable.
3. Whether rare populations are visible.
4. Whether sample-specific patterns are present.
5. Whether QC metrics are associated with particular regions.
6. Whether the visual structure changes substantially with parameters.

### Important

Do not expect UMAP and t-SNE to produce identical layouts.

Their algorithms and optimisation objectives differ.

The axes, orientation, distances and shapes are not directly comparable.

Focus on whether the underlying biological conclusions are supported by the data.

---

## 14. Practical exercise

Use a QC-processed single-cell RNA-seq dataset with PCA already calculated.

### Part A: Generate t-SNE using Seurat

```r
seurat_object <- RunTSNE(
    seurat_object,
    reduction = "pca",
    dims = 1:20,
    perplexity = 30,
    seed.use = 42
)
```

### Part B: Visualise clusters

```r
DimPlot(
    seurat_object,
    reduction = "tsne",
    group.by = "seurat_clusters",
    label = TRUE
)
```

### Part C: Visualise sample distribution

```r
DimPlot(
    seurat_object,
    reduction = "tsne",
    group.by = "sample"
)
```

### Part D: Generate t-SNE using Scanpy

```python
sc.tl.tsne(
    adata,
    use_rep="X_pca",
    perplexity=30,
    random_state=42
)
```

### Part E: Visualise clusters

```python
sc.pl.tsne(
    adata,
    color="leiden"
)
```

### Part F: Compare with UMAP

Generate a UMAP plot using the same dataset.

Compare the two visualisations.

Record:

- Similarities in local groupings.
- Differences in visual arrangement.
- Changes in the appearance of rare populations.
- Sample-specific patterns.
- The influence of parameter selection.

Do not assume that either plot is automatically more biologically correct.

---

## 15. Troubleshooting

### Problem 1: t-SNE calculation fails

Possible causes:

- PCA has not been calculated.
- The selected reduction is missing.
- Too few observations are available for the selected perplexity.
- Invalid parameter values.
- Insufficient computational resources.

**Solution:**

Check the PCA representation, number of cells and parameter settings.

### Problem 2: t-SNE produces unexpected groups

Possible causes:

- Different perplexity values.
- Different input dimensions.
- Batch effects.
- Low-quality cells.
- Different random initialisation.

**Solution:**

Check preprocessing, metadata and marker genes. Compare reasonable parameter settings.

### Problem 3: Different runs produce different layouts

Possible causes:

- Different random seeds.
- Different initialisation.
- Different software versions.
- Different parameter settings.

**Solution:**

Set a random seed and document all important settings.

### Problem 4: Small populations are difficult to identify

Possible causes:

- Small cell numbers.
- Strong similarity to other populations.
- Parameter selection.
- Limited representation of rare cells.

**Solution:**

Examine marker genes and cell-level metadata. Do not rely on visual separation alone.

---

## 16. Practical interpretation checklist

Before interpreting a t-SNE plot, check:

- [ ] Was the dataset quality-controlled?
- [ ] Was the input representation appropriate?
- [ ] Were the selected principal components documented?
- [ ] Was perplexity appropriate for the dataset?
- [ ] Was a random seed recorded?
- [ ] Were clusters and sample identities examined?
- [ ] Were QC metrics visualised?
- [ ] Were marker genes investigated?
- [ ] Were global distances interpreted cautiously?
- [ ] Were biological conclusions supported by additional evidence?

---

## 17. Self-assessment questions

1. What does t-SNE stand for?
2. Is t-SNE a linear or nonlinear method?
3. Why is t-SNE used in single-cell RNA-seq?
4. What does each point represent in a t-SNE plot?
5. What is perplexity?
6. What is the role of KL divergence?
7. Why is PCA often used before t-SNE?
8. What does `random_state` control?
9. Why should distances between groups be interpreted cautiously?
10. Does the size of a t-SNE cluster directly represent its biological importance?
11. How does t-SNE differ from UMAP?
12. Can t-SNE identify cell types automatically?
13. Why should sample metadata be examined?
14. Why can different perplexity values produce different visualisations?
15. Why is a t-SNE plot insufficient to establish developmental lineage?

---

## 18. Key points to remember

- t-SNE stands for t-distributed Stochastic Neighbour Embedding.
- It is a nonlinear dimensionality-reduction technique.
- It is commonly used to visualise high-dimensional single-cell data.
- It focuses on preserving local similarity relationships.
- Perplexity is an important parameter.
- PCA is commonly used as an input representation.
- t-SNE1 and t-SNE2 are embedding coordinates, not gene measurements.
- Global distances and cluster sizes require cautious interpretation.
- Different parameters can produce different layouts.
- t-SNE does not independently identify biological cell types.
- Marker genes, sample metadata and QC information are essential for interpretation.

---

## 19. References and further reading

1. van der Maaten L, Hinton G. (2008). Visualizing Data using t-SNE. *Journal of Machine Learning Research*, 9, 2579–2605.
   https://www.jmlr.org/papers/v9/vandermaaten08a.html

2. Becht E et al. (2019). Dimensionality reduction for visualizing single-cell data using UMAP. *Nature Biotechnology*.
   https://doi.org/10.1038/nbt.4314

3. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.
   https://doi.org/10.15252/msb.20188746

4. Seurat documentation — `RunTSNE`.
   https://satijalab.org/seurat/reference/runtsne

5. Scanpy documentation — `scanpy.tl.tsne`.
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.tl.tsne.html
