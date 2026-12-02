
# 01. Introduction to Dimensionality Reduction and Clustering

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why dimensionality reduction is needed in single-cell RNA-seq analysis.
- Understand what high-dimensional gene-expression data mean.
- Distinguish dimensionality reduction from clustering.
- Explain the purpose of Principal Component Analysis (PCA).
- Understand how UMAP and t-SNE are used to visualise single-cell data.
- Explain how clustering identifies groups of similar cells.
- Understand the relationship between gene-expression matrices and reduced-dimensional representations.
- Recognise the major steps involved in dimensionality reduction and clustering.
- Identify common tools used in R and Python.

---

## 2. Introduction

Single-cell RNA sequencing measures the expression of thousands of genes in individual cells.

A typical dataset may contain:

- Thousands of genes.
- Hundreds to millions of cells.
- Different cell populations.
- Variation in gene-expression patterns.
- Technical and biological differences between cells.

Each cell is represented by its gene-expression profile.

For example, a dataset containing 2,000 cells and 20,000 genes has 20,000 expression measurements for each cell.

This creates a high-dimensional dataset.

Analysing all genes simultaneously can be computationally demanding and difficult to visualise.

**Dimensionality reduction** helps represent complex expression data using a smaller number of variables.

**Clustering** groups cells according to similarities in their expression profiles.

Together, these methods help researchers explore cellular heterogeneity and identify potential cell populations.

---

## 3. What is high-dimensional data?

A dimension represents a variable or feature used to describe an observation.

In single-cell RNA-seq:

- Each cell is an observation.
- Each gene is a feature.
- Gene expression is the measured value.

Consider a simplified expression matrix:

| Cell | Gene A | Gene B | Gene C | Gene D |
|---|---:|---:|---:|---:|
| Cell 1 | 5 | 0 | 8 | 2 |
| Cell 2 | 4 | 1 | 7 | 2 |
| Cell 3 | 0 | 9 | 1 | 6 |

Each cell is described by four gene-expression measurements.

Therefore, this simplified dataset has four dimensions.

A real single-cell RNA-seq dataset may contain thousands of genes, resulting in thousands of dimensions.

### Why is high dimensionality challenging?

1. Visualising thousands of variables simultaneously is difficult.
2. Many genes may contain limited information for a particular analysis.
3. Technical noise can influence similarity measurements.
4. Computational requirements may increase.
5. Identifying meaningful patterns becomes more difficult.

Dimensionality reduction helps address some of these challenges.

---

## 4. What is dimensionality reduction?

Dimensionality reduction is the process of transforming data from a large number of dimensions into a smaller number of dimensions while attempting to retain useful information.

For example:

```text
Original expression data

20,000 genes
      |
      v
Dimensionality reduction
      |
      v
Reduced representation

50 principal components
      |
      v
Visualisation

2 dimensions (UMAP 1 and UMAP 2)
```

The reduced representation makes it easier to:

- Identify patterns.
- Examine similarities between cells.
- Visualise cellular heterogeneity.
- Perform downstream clustering.
- Explore potential cell populations.

Dimensionality reduction does not mean that the original genes are deleted from the dataset.

The original expression matrix can be retained while a reduced representation is calculated.

---

## 5. What is clustering?

Clustering is an unsupervised learning approach that groups observations according to similarities in their features.

In single-cell RNA-seq, clustering groups cells with similar gene-expression profiles.

For example, a dataset may contain cells from different populations:

- Epithelial cells.
- Fibroblasts.
- Endothelial cells.
- Immune cells.

Cells with similar expression patterns may be grouped into the same cluster.

The clustering algorithm does not automatically know the biological identity of each group.

It only identifies groups according to the selected expression features and similarity method.

Biological interpretation comes later through marker-gene analysis and cell-type annotation.

### Important distinction

A cluster is not automatically a confirmed cell type.

A cluster may represent:

- A distinct cell population.
- A cell state.
- A developmental stage.
- A technical artefact.
- A group influenced by experimental conditions.

Clusters require biological interpretation.

---

## 6. Dimensionality reduction versus clustering

These procedures are related but have different purposes.

| Feature | Dimensionality reduction | Clustering |
|---|---|---|
| Main purpose | Reduce the number of dimensions | Group similar observations |
| Input | High-dimensional expression data | Expression data or reduced representation |
| Output | Reduced-dimensional coordinates | Cluster assignments |
| Example methods | PCA, UMAP, t-SNE | Louvain, Leiden |
| Main application | Data representation and visualisation | Identification of groups |

### Example

PCA can represent cells using a smaller number of principal components.

A neighbourhood graph can then be constructed using those components.

A clustering algorithm can identify groups of connected, similar cells.

UMAP can display the cells in two dimensions, with colours representing their cluster assignments.

---

## 7. Introduction to Principal Component Analysis (PCA)

Principal Component Analysis is a widely used linear dimensionality-reduction method.

PCA transforms correlated variables into a smaller set of new variables called principal components.

Each principal component represents a combination of the original variables.

### 7.1 Why use PCA?

Single-cell expression matrices contain thousands of genes.

Many genes show correlated expression patterns.

PCA helps summarise major patterns of variation across cells.

It can reduce the number of dimensions used in subsequent analysis.

### 7.2 Principal components

The first principal component (PC1) captures the greatest amount of variation possible along one linear direction.

The second principal component (PC2) captures the greatest remaining variation while being orthogonal to PC1.

Additional principal components capture further patterns of variation.

```text
Original gene-expression data
          |
          v
          PCA
          |
          v
PC1, PC2, PC3, PC4, ...
          |
          v
Select useful components
          |
          v
Downstream analysis
```

### 7.3 Important considerations

- PCA is a linear method.
- Principal components are combinations of original variables.
- Components are ordered by the amount of variance they explain.
- Technical variation may also contribute to principal components.
- Selecting components requires examining the data.

PCA does not automatically identify biological cell types.

---

## 8. Introduction to UMAP

UMAP stands for Uniform Manifold Approximation and Projection.

It is a non-linear dimensionality-reduction method commonly used to visualise single-cell datasets.

UMAP represents cells in a lower-dimensional space, commonly two dimensions.

Each point in a UMAP plot represents a cell.

Cells with similar expression profiles may appear near each other in the visualisation.

### 8.1 Why use UMAP?

UMAP is useful for:

- Exploring cellular heterogeneity.
- Visualising clusters.
- Examining cell populations.
- Displaying relationships between groups.
- Comparing expression patterns across cells.

### 8.2 Understanding a UMAP plot

A typical UMAP plot contains:

- One point per cell.
- UMAP 1 on the x-axis.
- UMAP 2 on the y-axis.
- Colours representing clusters or metadata categories.

### Important interpretation

UMAP axes do not directly represent gene expression.

The numerical values of UMAP 1 and UMAP 2 generally do not have direct biological meanings.

Distances and cluster shapes should not be interpreted as exact biological measurements.

UMAP is primarily a visualisation tool.

---

## 9. Introduction to t-SNE

t-SNE stands for t-distributed Stochastic Neighbor Embedding.

It is another non-linear dimensionality-reduction method.

It is designed to represent local similarities between observations in a lower-dimensional space.

In single-cell analysis, t-SNE is often used to visualise groups of similar cells.

### Comparison of UMAP and t-SNE

| Feature | UMAP | t-SNE |
|---|---|---|
| Full name | Uniform Manifold Approximation and Projection | t-distributed Stochastic Neighbor Embedding |
| Method | Non-linear | Non-linear |
| Common use | Single-cell visualisation | Single-cell visualisation |
| Output | Reduced-dimensional coordinates | Reduced-dimensional coordinates |
| Interpretation | Mainly exploratory | Mainly exploratory |

Neither method automatically identifies cell types.

Both methods depend on parameter choices and the representation of the input data.

---

## 10. Introduction to cell neighbourhood graphs

Many single-cell clustering workflows use a cell-neighbourhood graph.

A graph represents relationships between cells.

- Nodes represent cells.
- Edges represent connections between similar cells.

Cells are connected according to their similarity in the selected reduced-dimensional representation.

### Why construct a neighbourhood graph?

The graph provides a representation of local relationships between cells.

Clustering algorithms can use this graph to identify groups of densely connected cells.

A common workflow is:

```text
Normalised expression data
          |
          v
Highly variable genes
          |
          v
PCA
          |
          v
Neighbourhood graph
          |
          v
Clustering
          |
          v
UMAP visualisation
```

---

## 11. Introduction to clustering algorithms

Two commonly used algorithms in single-cell RNA-seq analysis are Louvain and Leiden.

### 11.1 Louvain clustering

Louvain is a community-detection algorithm.

It identifies groups of strongly connected nodes in a graph.

In single-cell analysis, it can identify groups of cells with similar neighbourhood relationships.

### 11.2 Leiden clustering

Leiden is another graph-based community-detection algorithm.

It was developed to improve aspects of community detection and partition quality compared with Louvain.

It is widely used in single-cell analysis.

### Comparison

| Feature | Louvain | Leiden |
|---|---|---|
| Main purpose | Graph community detection | Graph community detection |
| Input | Neighbourhood graph | Neighbourhood graph |
| Output | Cluster assignments | Cluster assignments |
| Use | Cell grouping | Cell grouping |

The choice of algorithm and its parameters can influence the number and structure of clusters.

---

## 12. Understanding clustering resolution

Resolution is an important parameter in graph-based clustering.

It influences how finely the algorithm divides the cell population.

Generally:

- Lower resolution tends to produce fewer, larger clusters.
- Higher resolution tends to produce more, smaller clusters.

For example:

```text
Lower resolution
      |
      v
Fewer broad clusters

Higher resolution
      |
      v
More detailed clusters
```

The exact result depends on the dataset, graph structure and algorithm.

A higher number of clusters does not necessarily mean better biological resolution.

Clusters should be evaluated using:

- Marker genes.
- Biological knowledge.
- Cell numbers.
- Reproducibility.
- Experimental context.

---

## 13. Common tools for dimensionality reduction and clustering

### R ecosystem

| Tool | Purpose |
|---|---|
| Seurat | Single-cell analysis workflow |
| irlba | Fast partial singular value decomposition |
| uwot | UMAP implementation |
| Rtsne | t-SNE implementation |
| igraph | Graph analysis |

### Python ecosystem

| Tool | Purpose |
|---|---|
| Scanpy | Single-cell analysis workflow |
| scikit-learn | Machine-learning and dimensionality-reduction methods |
| umap-learn | UMAP implementation |
| igraph | Graph analysis |
| leidenalg | Leiden clustering |

Seurat and Scanpy provide integrated functions for common dimensionality-reduction and clustering workflows.

---

## 14. Typical single-cell analysis workflow

The following is a simplified overview of how these methods are connected.

```text
Single-cell count matrix
          |
          v
Quality control
          |
          v
Cell and gene filtering
          |
          v
Normalisation
          |
          v
Highly variable gene selection
          |
          v
PCA
          |
          v
Neighbourhood graph
          |
          v
Clustering
          |
          v
UMAP or t-SNE
          |
          v
Marker-gene analysis
          |
          v
Cell-type annotation
```

This chapter introduces the concepts.

The following chapters will cover the individual methods and their practical implementation.

---

## 15. Common mistakes and misunderstandings

### Mistake 1: Assuming dimensionality reduction and clustering are the same

They are separate procedures.

**Correction:** Dimensionality reduction transforms the representation of the data; clustering assigns observations to groups.

### Mistake 2: Treating UMAP coordinates as gene-expression measurements

UMAP coordinates represent a reduced-dimensional embedding.

**Correction:** Use expression values and marker-gene analysis to understand biological features.

### Mistake 3: Assuming each cluster is a separate cell type

Clusters are computational groups, not confirmed biological identities.

**Correction:** Use marker genes and biological evidence for annotation.

### Mistake 4: Assuming PCA removes all technical variation

PCA captures variation, including technical and biological variation.

**Correction:** Examine the contribution of technical factors to the principal components.

### Mistake 5: Assuming more clusters mean better analysis

Increasing clustering resolution can divide existing populations into smaller groups.

**Correction:** Evaluate cluster quality and biological relevance.

### Mistake 6: Interpreting UMAP distances as exact biological distances

UMAP is a non-linear visualisation method.

**Correction:** Use it for exploratory interpretation rather than exact quantitative distance measurements.

---

## 16. Practical exercise

Use a single-cell RNA-seq dataset that has completed basic QC and preprocessing.

### Part A: Inspect the data

Record:

- Number of cells.
- Number of genes.
- Normalisation method.
- Number of highly variable genes.

### Part B: Understand PCA

Review the principal components calculated by the analysis software.

Identify:

- Number of components.
- Variance explained by each component.
- Components selected for downstream analysis.

### Part C: Understand the neighbourhood graph

Record:

- Number of principal components used.
- Number of neighbours.
- Graph construction method.

### Part D: Understand clustering

Compare the cluster assignments generated using different resolution values.

Record the number of clusters produced.

### Part E: Visualise the data

Generate a UMAP plot.

Identify whether cells form visibly separated or overlapping groups.

### Part F: Interpret the results

Explain:

- Why dimensionality reduction was performed.
- Why a neighbourhood graph was constructed.
- How clustering grouped cells.
- Why clusters require marker-gene analysis before biological annotation.

Do not assume that every visible group represents a distinct cell type.

---

## 17. Self-assessment questions

1. What is high-dimensional data?
2. Why is dimensionality reduction useful in single-cell RNA-seq?
3. What is the difference between dimensionality reduction and clustering?
4. What does PCA stand for?
5. What is a principal component?
6. What is the purpose of UMAP?
7. What does t-SNE stand for?
8. How does UMAP differ from PCA?
9. What is a cell-neighbourhood graph?
10. What are nodes and edges in a cell-neighbourhood graph?
11. What is Louvain clustering?
12. What is Leiden clustering?
13. How does clustering resolution affect the number of clusters?
14. Why is a cluster not automatically a confirmed cell type?
15. Why should marker-gene analysis follow clustering?

---

## 18. Key points to remember

- Single-cell RNA-seq produces high-dimensional gene-expression data.
- Each gene represents a feature, and each cell represents an observation.
- Dimensionality reduction creates a lower-dimensional representation.
- PCA is a linear dimensionality-reduction method.
- UMAP and t-SNE are non-linear dimensionality-reduction methods commonly used for visualisation.
- Neighbourhood graphs represent similarities between cells.
- Louvain and Leiden are graph-based clustering algorithms.
- Clustering resolution influences how finely cells are grouped.
- Clustering identifies computational groups, not confirmed biological cell types.
- Marker-gene analysis is important for biological interpretation.

---

## 19. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.  
   https://doi.org/10.15252/msb.20188746

2. McInnes L, Healy J, Melville J. (2018). UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction.  
   https://arxiv.org/abs/1802.03426

3. van der Maaten L, Hinton G. (2008). Visualizing Data using t-SNE. *Journal of Machine Learning Research*.  
   https://www.jmlr.org/papers/v9/vandermaaten08a.html

4. Traag VA, Waltman L, van Eck NJ. (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports*.  
   https://doi.org/10.1038/s41598-019-41695-z

5. Stuart T et al. (2019). Comprehensive Integration of Single-Cell Data. *Cell*.  
   https://doi.org/10.1016/j.cell.2019.05.031

6. Seurat documentation.  
   https://satijalab.org/seurat/

7. Scanpy documentation.  
   https://scanpy.readthedocs.io/en/stable/

