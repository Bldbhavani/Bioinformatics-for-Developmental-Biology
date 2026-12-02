
# 07. UMAP: Visualising Single-Cell Data

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why dimensionality reduction is used for visualisation.
- Understand the principles of UMAP.
- Distinguish PCA from UMAP.
- Understand local and global structure in UMAP.
- Explain important UMAP parameters.
- Generate UMAP visualisations using Seurat and Scanpy.
- Colour UMAP plots using cluster labels and metadata.
- Interpret UMAP plots carefully.
- Understand the limitations of two-dimensional embeddings.
- Recognise common UMAP interpretation mistakes.

---

## 2. Introduction

Single-cell RNA-seq datasets contain thousands of genes measured across thousands or even millions of cells.

After preprocessing, each cell is represented by a high-dimensional expression profile.

Although PCA reduces the dimensionality of the data, the resulting representation may still contain many dimensions.

It is difficult to visualise relationships between cells across dozens of principal components.

UMAP provides a way to represent high-dimensional relationships in a lower-dimensional space, commonly two dimensions.

This allows researchers to visualise:

- Groups of similar cells.
- Differences between cell populations.
- Potential transitional states.
- Cluster distributions.
- Relationships between samples and experimental conditions.

UMAP stands for:

**Uniform Manifold Approximation and Projection.**

It is a nonlinear dimensionality-reduction technique.

### Typical workflow

```text
Gene-expression matrix
        |
        v
Normalisation and preprocessing
        |
        v
Highly variable gene selection
        |
        v
PCA
        |
        v
Construct neighbourhood graph
        |
        v
UMAP
        |
        v
Two-dimensional visualisation
```

UMAP can also be calculated from selected PCA coordinates or an existing neighbourhood representation, depending on the software and workflow.

---

## 3. Why is UMAP needed?

Consider a dataset containing 20,000 genes and 5,000 cells.

Each cell has an expression profile across thousands of genes.

It is not practical to visualise all these dimensions directly.

UMAP converts the high-dimensional representation into a smaller number of dimensions.

For example:

```text
Original data:

Cell 1 -> 2,000 gene measurements
Cell 2 -> 2,000 gene measurements
Cell 3 -> 2,000 gene measurements
...
```

After dimensionality reduction:

```text
Cell 1 -> UMAP1, UMAP2
Cell 2 -> UMAP1, UMAP2
Cell 3 -> UMAP1, UMAP2
...
```

Each cell can now be displayed as a point on a two-dimensional plot.

Cells with similar neighbourhood relationships are often placed near one another.

### Important

UMAP is primarily used for visualisation.

It does not independently identify biological cell types.

---

## 4. Understanding nonlinear dimensionality reduction

Dimensionality-reduction methods can be broadly divided into linear and nonlinear approaches.

### 4.1 Linear dimensionality reduction

PCA is a linear method.

It creates new dimensions as combinations of the original features.

It captures directions of variation using linear transformations.

### 4.2 Nonlinear dimensionality reduction

UMAP is nonlinear.

It attempts to represent relationships in complex high-dimensional data using a lower-dimensional embedding.

This is useful when the structure of the data cannot be adequately represented by a simple linear transformation.

### Comparison

| Feature | PCA | UMAP |
|---|---|---|
| Method | Linear | Nonlinear |
| Main purpose | Dimensionality reduction and variation analysis | Low-dimensional representation and visualisation |
| Output | Principal components | UMAP coordinates |
| Interpretation | Components describe directions of variation | Coordinates describe an embedding |
| Common use | Input to downstream analysis | Visualising cell relationships |

---

## 5. How UMAP works conceptually

UMAP is based on the idea that high-dimensional data can be represented using relationships between neighbouring observations.

Its workflow can be understood in several stages.

### Step 1: Identify nearest neighbours

UMAP identifies nearby cells in the original feature space or selected representation.

In single-cell analysis, this is often based on PCA coordinates or a previously calculated neighbourhood graph.

### Step 2: Construct a fuzzy neighbourhood representation

UMAP uses local relationships to construct a weighted representation of the neighbourhood structure.

Connections between cells represent their estimated local relationships.

### Step 3: Create a low-dimensional representation

UMAP places cells in a lower-dimensional space.

For a standard UMAP plot, this is usually two dimensions.

### Step 4: Optimise the embedding

The algorithm adjusts the positions of cells to make the low-dimensional representation preserve important aspects of the high-dimensional neighbourhood relationships.

### Conceptual illustration

```text
High-dimensional data
        |
        v
Neighbour relationships
        |
        v
Fuzzy graph representation
        |
        v
Low-dimensional embedding
        |
        v
UMAP1 and UMAP2
```

### Important

UMAP does not simply project cells onto two selected genes.

It creates an optimised representation of relationships in the input data.

---

## 6. Understanding local and global structure

UMAP is particularly useful for representing local neighbourhood relationships.

### 6.1 Local structure

Local structure describes relationships between nearby cells.

For example:

- Cells with similar expression profiles.
- Closely related cellular states.
- Small subpopulations.

UMAP is commonly used to explore these relationships.

### 6.2 Global structure

Global structure describes relationships across broader regions of the dataset.

For example:

- Distances between major cell populations.
- Relative positioning of different clusters.
- Overall organisation of cellular populations.

UMAP may not preserve all global distances faithfully.

### Important interpretation rule

The distance between two clusters on a UMAP plot should not automatically be interpreted as their exact biological or transcriptional distance.

A UMAP plot is a visual representation of high-dimensional relationships, not a direct measurement of biological similarity.

---

## 7. Understanding UMAP coordinates

A standard two-dimensional UMAP plot contains two axes:

- UMAP1.
- UMAP2.

Each point represents one cell.

The coordinates describe the cell's position in the low-dimensional embedding.

For example:

| Cell | UMAP1 | UMAP2 |
|---|---:|---:|
| Cell A | 1.2 | 0.8 |
| Cell B | 1.5 | 1.0 |
| Cell C | -2.0 | 1.5 |

These are illustrative values.

### Important

UMAP1 and UMAP2 do not represent individual genes.

They are not directly interpretable biological variables.

The orientation and numerical coordinates can change between runs without necessarily changing the underlying neighbourhood structure.

---

## 8. Important UMAP parameters

Several parameters influence the appearance and structure of a UMAP embedding.

The most important include:

1. `n_neighbors`
2. `min_dist`
3. `spread`
4. `metric`
5. `n_components`
6. Random seed.

### 8.1 n_neighbors

This parameter controls how many neighbouring cells are considered when constructing the local representation.

A smaller value:

- Focuses on more local relationships.
- May reveal fine-scale structures.
- Can produce more fragmented visual patterns.

A larger value:

- Considers broader neighbourhoods.
- May produce smoother, broader structures.
- Can reduce the visibility of small local groups.

### 8.2 min_dist

This parameter controls how closely points can be positioned in the low-dimensional embedding.

A smaller value:

- Allows points to be placed more tightly.
- May produce compact visual groups.
- Can create visually separated islands.

A larger value:

- Encourages a more spread-out arrangement.
- May produce less compact groups.

### 8.3 spread

This parameter controls the overall scale of the embedding in relation to `min_dist`.

It influences how broadly points can be distributed.

### 8.4 metric

The metric defines how distances are calculated in the input space.

Examples include:

- Euclidean.
- Cosine.
- Manhattan.

The choice of metric depends on the representation and analysis method.

### 8.5 n_components

This controls the number of output dimensions.

Examples:

```text
n_components = 2
n_components = 3
```

Two dimensions are commonly used for visualisation.

### 8.6 Random seed

UMAP uses stochastic optimisation.

Different random seeds may produce different embeddings.

Setting a random seed helps make the workflow reproducible.

---

## 9. UMAP using Seurat

Seurat provides `RunUMAP()` to calculate UMAP coordinates.

Assume that PCA and neighbourhood graph construction have already been completed.

### 9.1 Basic UMAP workflow

```r
seurat_object <- RunUMAP(
    seurat_object,
    reduction = "pca",
    dims = 1:20
)
```

This calculates UMAP using the first 20 PCs.

The number of PCs is illustrative.

### 9.2 Specify UMAP parameters

```r
seurat_object <- RunUMAP(
    seurat_object,
    reduction = "pca",
    dims = 1:20,
    n.neighbors = 30,
    min.dist = 0.3,
    seed.use = 42
)
```

Parameters:

- `reduction = "pca"`: uses PCA coordinates as input.
- `dims = 1:20`: selects the first 20 PCs.
- `n.neighbors = 30`: number of neighbours considered.
- `min.dist = 0.3`: controls how tightly points can be packed.
- `seed.use = 42`: sets the random seed.

### Important

Seurat also supports workflows that use a previously constructed graph as the input to UMAP.

The appropriate method depends on the intended analysis and installed Seurat version.

### 9.3 Visualise UMAP

```r
DimPlot(
    seurat_object,
    reduction = "umap"
)
```

### 9.4 Colour cells by cluster

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    group.by = "seurat_clusters",
    label = TRUE
)
```

### 9.5 Colour cells by sample

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    group.by = "sample"
)
```

### 9.6 Colour cells by experimental condition

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    group.by = "condition"
)
```

Replace metadata names with the columns present in your object.

---

## 10. UMAP using Scanpy

Scanpy provides UMAP through `sc.tl.umap()`.

A neighbourhood graph should generally be constructed before calculating the embedding.

### 10.1 Construct neighbourhood graph

```python
sc.pp.neighbors(
    adata,
    n_neighbors=15,
    n_pcs=20
)
```

### 10.2 Calculate UMAP

```python
sc.tl.umap(adata)
```

### 10.3 Visualise UMAP

```python
sc.pl.umap(adata)
```

### 10.4 Specify UMAP parameters

```python
sc.tl.umap(
    adata,
    min_dist=0.3,
    spread=1.0,
    random_state=42
)
```

The embedding is calculated from the neighbourhood representation stored in the AnnData object.

### 10.5 Colour by cluster

```python
sc.pl.umap(
    adata,
    color="leiden"
)
```

### 10.6 Colour by sample

```python
sc.pl.umap(
    adata,
    color="sample"
)
```

### 10.7 Colour by QC metrics

```python
sc.pl.umap(
    adata,
    color=[
        "total_counts",
        "n_genes_by_counts",
        "pct_counts_mt"
    ]
)
```

Replace these names if your dataset uses different metadata columns.

---

## 11. Interpreting UMAP plots

UMAP plots are useful for exploring cell populations.

However, interpretation should consider the biological and technical context.

### 11.1 Separated groups

Two groups may appear as separate regions.

This suggests that their neighbourhood relationships differ in the embedding.

Investigate whether the groups have distinct marker genes and biological characteristics.

### 11.2 Overlapping groups

Two groups may overlap.

Possible explanations include:

- Similar expression profiles.
- Related cell states.
- Transitional populations.
- Limited separation in the selected representation.

Overlap does not automatically mean that the clustering is incorrect.

### 11.3 Continuous structures

Some datasets show gradual patterns rather than clearly separated islands.

These may reflect:

- Differentiation.
- Activation.
- Developmental progression.
- Cell-state transitions.

A continuous structure should not automatically be divided into multiple cell types.

### 11.4 Isolated groups

An isolated region may represent:

- A distinct population.
- A rare cell type.
- A technical artefact.
- A batch-specific group.
- A low-quality population.

Investigate marker genes and sample information before interpreting it.

---

## 12. UMAP versus t-SNE

Both UMAP and t-SNE are nonlinear dimensionality-reduction techniques commonly used to visualise high-dimensional data.

| Feature | UMAP | t-SNE |
|---|---|---|
| Full name | Uniform Manifold Approximation and Projection | t-distributed Stochastic Neighbour Embedding |
| Method | Nonlinear | Nonlinear |
| Main use | Low-dimensional visualisation | Low-dimensional visualisation |
| Local relationships | Designed to preserve important neighbourhood structure | Emphasises local similarity |
| Global relationships | May retain some broader structure, but global distances require caution | Global distances are generally difficult to interpret |
| Common output | 2D or 3D embedding | 2D or 3D embedding |

Neither method provides a direct measurement of biological distance.

The appearance of clusters can depend on parameters and preprocessing.

---

## 13. UMAP versus PCA

PCA and UMAP serve different purposes.

| Feature | PCA | UMAP |
|---|---|---|
| Method | Linear | Nonlinear |
| Output | Principal components | UMAP coordinates |
| Main interpretation | Directions of variation | Low-dimensional representation of neighbourhood relationships |
| Explained variance | Available | No equivalent PCA explained-variance interpretation |
| Common role | Dimensionality reduction and input to downstream analysis | Visualisation |
| Biological interpretation | Examine component loadings and scores | Examine cell relationships and supporting expression evidence |

### Important

A UMAP axis does not have an explained-variance percentage like a principal component.

Do not interpret UMAP1 or UMAP2 as equivalent to PC1 or PC2.

---

## 14. Reproducibility in UMAP analysis

UMAP may produce different layouts when parameters or random seeds change.

To make the analysis reproducible, record:

- Software version.
- Input representation.
- Number of PCs.
- Number of neighbours.
- Minimum distance.
- Distance metric.
- Random seed.
- Other relevant settings.

### Seurat example

```r
packageVersion("Seurat")
```

### Scanpy example

```python
import scanpy as sc

print(sc.__version__)
```

Record the parameters used to generate the embedding.

A fixed random seed improves reproducibility, but different software versions and computational environments can still produce differences.

---

## 15. Common mistakes and troubleshooting

### Mistake 1: Treating UMAP as a clustering algorithm

UMAP visualises cell relationships but does not automatically assign biological clusters.

**Correction:** Use an appropriate clustering algorithm such as Leiden or Louvain on the neighbourhood graph.

### Mistake 2: Assuming distant clusters are biologically unrelated

The distance between regions on a UMAP plot is not a direct biological distance.

**Correction:** Examine expression profiles and other evidence.

### Mistake 3: Assuming visually separated islands are different cell types

Visual separation alone does not establish cell identity.

**Correction:** Examine marker genes, QC metrics and sample metadata.

### Mistake 4: Changing parameters until the plot looks attractive

A visually appealing embedding may not accurately represent the biological question.

**Correction:** Choose parameters based on the analysis objective and document them.

### Mistake 5: Interpreting UMAP axes as genes

UMAP1 and UMAP2 are embedding coordinates.

**Correction:** Use gene-expression visualisations to investigate biological features.

### Mistake 6: Ignoring batch effects

UMAP may reveal strong sample-specific separation.

**Correction:** Colour the embedding by sample and batch metadata.

### Mistake 7: Comparing embeddings with different settings as if their coordinates were directly comparable

UMAP layouts can rotate, flip or change shape across runs.

**Correction:** Compare neighbourhood and biological patterns rather than exact coordinate positions.

### Mistake 8: Using UMAP as proof of developmental lineage

A continuous visual pattern does not prove that cells are direct developmental ancestors or descendants.

**Correction:** Use appropriate lineage-tracing, temporal or trajectory-analysis evidence.

---

## 16. Practical exercise

Use a QC-processed single-cell RNA-seq dataset.

Complete the following steps.

### Part A: Prepare the neighbourhood graph

In Seurat:

```r
seurat_object <- FindNeighbors(
    seurat_object,
    reduction = "pca",
    dims = 1:20
)
```

In Scanpy:

```python
sc.pp.neighbors(
    adata,
    n_neighbors=15,
    n_pcs=20
)
```

### Part B: Calculate UMAP

In Seurat:

```r
seurat_object <- RunUMAP(
    seurat_object,
    reduction = "pca",
    dims = 1:20,
    seed.use = 42
)
```

In Scanpy:

```python
sc.tl.umap(
    adata,
    random_state=42
)
```

### Part C: Visualise clusters

Generate UMAP plots coloured by cluster assignments.

### Part D: Visualise metadata

Colour the plots by:

- Sample ID.
- Experimental condition.
- Total counts.
- Number of detected genes.
- Mitochondrial percentage.

### Part E: Compare parameters

Generate embeddings using different values of:

```text
n_neighbors = 10, 20, 30

min_dist = 0.1, 0.3, 0.5
```

Compare the resulting layouts.

### Part F: Interpret

Answer:

1. How many cell populations are visible?
2. Which groups appear separated?
3. Which groups overlap?
4. Are there continuous patterns?
5. Do some regions correspond to individual samples?
6. Do QC metrics appear associated with particular regions?
7. How did changing UMAP parameters affect the visualisation?

Record actual observations rather than assuming that every separated region represents a different cell type.

---

## 17. Self-assessment questions

1. What does UMAP stand for?
2. Why is UMAP used in single-cell RNA-seq?
3. Is UMAP a linear or nonlinear method?
4. How does UMAP differ from PCA?
5. What does each point represent in a UMAP plot?
6. What are UMAP1 and UMAP2?
7. What does `n_neighbors` control?
8. What does `min_dist` control?
9. What is the role of a random seed?
10. Why should global distances on UMAP be interpreted cautiously?
11. Can UMAP identify cell types automatically?
12. How does UMAP differ from t-SNE?
13. Why should UMAP plots be coloured by sample and QC metadata?
14. Why can two UMAP runs have different layouts?
15. Why does visual separation not prove developmental lineage?

---

## 18. Key points to remember

- UMAP is a nonlinear dimensionality-reduction technique.
- It is commonly used to visualise single-cell relationships.
- Each point represents a cell.
- UMAP1 and UMAP2 are embedding coordinates.
- UMAP commonly uses PCA coordinates or a neighbourhood representation.
- `n_neighbors` influences the neighbourhood scale.
- `min_dist` influences how tightly points can be positioned.
- UMAP is useful for visualising local cellular relationships.
- Global distances and cluster sizes on UMAP require cautious interpretation.
- UMAP does not independently identify biological cell types.
- UMAP is different from PCA and t-SNE.
- Biological interpretation requires marker genes, metadata and supporting evidence.

---

## 19. References and further reading

1. McInnes L, Healy J, Melville J. (2018). UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction.
   https://arxiv.org/abs/1802.03426

2. Becht E et al. (2019). Dimensionality reduction for visualizing single-cell data using UMAP. *Nature Biotechnology*.
   https://doi.org/10.1038/nbt.4314

3. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.
   https://doi.org/10.15252/msb.20188746

4. Seurat documentation — `RunUMAP`.
   https://satijalab.org/seurat/reference/runumap

5. Scanpy documentation — `scanpy.tl.umap`.
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.tl.umap.html

6. Scanpy documentation — `scanpy.pl.umap`.
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.pl.umap.html
