
# 04. Building Cell-Neighbourhood Graphs in Single-Cell RNA-seq

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why neighbourhood graphs are used in single-cell analysis.
- Understand how cells are represented as points in PCA space.
- Explain nearest-neighbour relationships.
- Understand k-nearest-neighbour (kNN) graphs.
- Understand shared nearest-neighbour (SNN) graphs.
- Distinguish cells, nodes, edges and edge weights.
- Understand how graph construction parameters affect cell relationships.
- Construct neighbourhood graphs using Seurat and Scanpy.
- Visualise and inspect graph-based relationships.
- Recognise common problems during graph construction.

---

## 2. Introduction

After PCA, each cell is represented by coordinates across multiple principal components.

Cells with similar gene-expression profiles tend to occupy nearby positions in this reduced-dimensional space.

However, PCA coordinates alone do not directly define cell clusters.

To identify groups of related cells, single-cell analysis commonly constructs a cell-neighbourhood graph.

A graph represents relationships between cells.

In this graph:

- Each cell is represented as a node.
- Connections between cells are represented as edges.
- Edge weights can represent the strength of relationships.

This graph provides the structure used by graph-based clustering algorithms such as Louvain and Leiden.

### Typical workflow

```text
Normalised expression matrix
             |
             v
Highly variable gene selection
             |
             v
Scaling
             |
             v
PCA
             |
             v
Select principal components
             |
             v
Find neighbouring cells
             |
             v
Construct neighbourhood graph
             |
             v
Graph-based clustering
```

---

## 3. What is a cell-neighbourhood graph?

A cell-neighbourhood graph is a mathematical representation of relationships between cells.

Cells with similar expression profiles are connected based on their positions in the selected PCA dimensions.

For example, consider five cells:

```text
Cell A
Cell B
Cell C
Cell D
Cell E
```

If Cell A and Cell B have similar expression profiles, they may be connected in the graph.

If Cell D has a very different expression profile, it may be located far away and have fewer connections to the other cells.

### Biological interpretation

A neighbourhood graph helps represent local similarities between cells.

It can support the identification of:

- Similar cell populations.
- Distinct cell groups.
- Transitional cell states.
- Rare populations.
- Relationships between cellular states.

A graph connection indicates similarity under the chosen computational representation. It does not prove that two cells have a direct biological interaction or lineage relationship.

---

## 4. Understanding graph terminology

Before constructing a graph, understand its basic components.

### 4.1 Node

A node represents an individual cell.

For example:

```text
A
```

Here, A represents one cell.

### 4.2 Edge

An edge represents a connection between two cells.

```text
A -------- B
```

The edge indicates that the cells are considered neighbours.

### 4.3 Edge weight

An edge weight represents the strength of a connection.

A higher weight generally indicates a stronger similarity or neighbourhood relationship, depending on the graph construction method.

### 4.4 Degree

The degree of a node is the number of edges connected to it.

A cell with many neighbours has a higher degree than a cell with only a few neighbours.

### 4.5 Weighted graph

A weighted graph contains edges with numerical weights.

These weights provide more information than simply recording whether two cells are connected.

---

## 5. Understanding nearest neighbours

Nearest-neighbour analysis identifies cells that are closest to one another in the selected dimensional space.

For single-cell RNA-seq, this is commonly performed using PCA coordinates.

### Example

Imagine that five cells have the following positions in a simplified two-dimensional PCA space:

| Cell | PC1 | PC2 |
|---|---:|---:|
| A | 1.0 | 1.0 |
| B | 1.2 | 1.1 |
| C | 1.5 | 1.3 |
| D | 5.0 | 5.0 |
| E | 5.2 | 5.1 |

Cells A, B and C are close to each other.

Cells D and E are also close to each other.

The nearest-neighbour algorithm identifies these local relationships.

The table is illustrative and does not represent experimental results.

---

## 6. How distance is calculated

Nearest-neighbour methods use distance measurements to compare cells.

### 6.1 Euclidean distance

Euclidean distance measures the straight-line distance between two points.

For two points:

\[
A=(x_1,y_1)
\]

\[
B=(x_2,y_2)
\]

The Euclidean distance is:

\[
d(A,B)=\sqrt{(x_2-x_1)^2+(y_2-y_1)^2}
\]

For example:

```text
Cell A = (1, 1)
Cell B = (2, 2)
```

The distance is:

\[
d=\sqrt{(2-1)^2+(2-1)^2}
\]

\[
d=\sqrt{2}
\]

Euclidean distance is commonly used in PCA-based neighbourhood analysis.

### 6.2 Other distance measures

Other possible distance or similarity measures include:

- Cosine distance.
- Manhattan distance.
- Correlation-based distance.

The appropriate measure depends on the data representation and analysis method.

Do not assume every single-cell workflow uses the same distance metric.

---

## 7. What is a k-nearest-neighbour graph?

A k-nearest-neighbour graph, or kNN graph, connects each cell to its k closest cells.

The parameter k represents the number of neighbours considered for each cell.

For example:

```text
k = 5
```

Each cell is assigned five nearest neighbours, subject to the implementation's handling of self-neighbours and graph symmetrisation.

### Example

Suppose Cell A has these distances to other cells:

| Cell | Distance from A |
|---|---:|
| B | 0.2 |
| C | 0.5 |
| D | 0.8 |
| E | 2.1 |
| F | 3.5 |

If k = 3, the nearest neighbours of A are:

```text
B
C
D
```

The graph connects Cell A to these three neighbours.

### Why does k matter?

The choice of k affects how local relationships are represented.

A smaller k:

- Focuses on very local relationships.
- May preserve fine-scale neighbourhood structure.
- Can produce a more fragmented graph.
- May be sensitive to noise or outliers.

A larger k:

- Considers a broader neighbourhood.
- May connect more cells.
- Can improve connectivity.
- May connect cells from distinct populations.

These are general tendencies, not guaranteed outcomes.

---

## 8. What is a shared nearest-neighbour graph?

A shared nearest-neighbour graph, or SNN graph, uses overlap between the neighbour lists of two cells.

Instead of considering only whether Cell A is close to Cell B, it also considers whether the two cells share similar neighbours.

### Example

Suppose:

```text
Cell A neighbours: B, C, D, E

Cell B neighbours: A, C, D, E

Cell X neighbours: P, Q, R, S
```

Cells A and B share several neighbours.

Cells A and X do not share the same local neighbourhood.

Therefore, A and B may receive a stronger SNN connection than A and X.

### Why use shared neighbours?

A shared-neighbour approach can provide a more robust representation of local cell relationships than relying only on direct pairwise distances.

It is particularly useful as the basis for graph-based clustering in Seurat.

### Important distinction

- kNN identifies the nearest cells for each cell.
- SNN evaluates similarity between the neighbour sets of cells.

The two concepts are related but are not identical.

---

## 9. kNN versus SNN

| Feature | kNN graph | SNN graph |
|---|---|---|
| Full name | k-nearest-neighbour graph | Shared nearest-neighbour graph |
| Main idea | Connect cells to nearest neighbours | Evaluate overlap between neighbour lists |
| Uses | Local neighbourhood construction | Refining cell-to-cell graph relationships |
| Main parameter | Number of neighbours, k | Neighbourhood structure and weighting method |
| Application | Cell similarity representation | Common basis for graph-based clustering |

In Seurat, the standard workflow commonly constructs a kNN graph and then an SNN graph.

Scanpy's standard workflow constructs a neighbourhood representation with connectivities and distances. It should not automatically be described as identical to Seurat's SNN implementation.

---

## 10. Parameters that influence graph construction

Several parameters influence the neighbourhood graph.

### 10.1 Number of principal components

The selected PCs determine the dimensions used to calculate distances.

Example:

```text
First 10 PCs
First 20 PCs
First 30 PCs
```

Using different PC ranges can change the distances between cells and therefore their neighbours.

### 10.2 Number of neighbours

The number of neighbours determines how many nearby cells are considered.

Example:

```text
k = 10
k = 15
k = 30
```

A higher k generally produces broader neighbourhoods.

### 10.3 Distance metric

The distance metric determines how similarity between cells is measured.

### 10.4 Graph weighting

Some workflows assign weights to connections.

These weights represent the strength of the neighbourhood relationship.

### 10.5 Approximate nearest-neighbour search

Large single-cell datasets may contain hundreds of thousands of cells.

Calculating every possible pairwise distance can be computationally expensive.

Approximate nearest-neighbour algorithms can reduce computation time by identifying close neighbours without exhaustively comparing every possible pair.

The resulting relationships are approximate rather than guaranteed to be the exact nearest neighbours.

---

## 11. Constructing neighbourhood graphs in Seurat

Seurat provides the `FindNeighbors()` function.

It can construct a kNN graph and an SNN graph from the selected dimensional reduction.

### 11.1 Basic workflow

Assume PCA has already been performed.

```r
seurat_object <- FindNeighbors(
    seurat_object,
    reduction = "pca",
    dims = 1:20
)
```

This uses the first 20 PCs to calculate cell-neighbour relationships.

The number 20 is illustrative.

### 11.2 Specify the number of neighbours

```r
seurat_object <- FindNeighbors(
    seurat_object,
    reduction = "pca",
    dims = 1:20,
    k.param = 20
)
```

Here:

- `reduction = "pca"` specifies the dimensional reduction.
- `dims = 1:20` selects the first 20 PCs.
- `k.param = 20` specifies the number of neighbours considered.

### 11.3 Inspect graph outputs

```r
names(seurat_object@graphs)
```

Seurat commonly stores graph objects with names similar to:

```text
RNA_nn
RNA_snn
```

The exact names depend on the assay and graph naming settings.

### 11.4 Inspect the SNN graph

```r
snn_graph <- seurat_object@graphs[[1]]

snn_graph
```

This retrieves the first stored graph.

For a more explicit selection, inspect the graph names first:

```r
graph_names <- names(seurat_object@graphs)

print(graph_names)
```

Then retrieve the appropriate graph by name:

```r
snn_graph <- seurat_object@graphs[["RNA_snn"]]
```

Replace `RNA_snn` if your graph has a different name.

### 11.5 Important note about Seurat versions

Seurat versions and assay configurations may affect graph names and storage details.

Always inspect the object rather than assuming a particular graph name.

---

## 12. Constructing neighbourhood graphs in Scanpy

Scanpy uses `sc.pp.neighbors()` to calculate the neighbourhood representation.

Assume PCA has already been performed.

### 12.1 Basic workflow

```python
sc.pp.neighbors(
    adata,
    n_neighbors=15,
    n_pcs=20
)
```

Parameters:

- `adata`: AnnData object.
- `n_neighbors`: Number of neighbours considered.
- `n_pcs`: Number of principal components used.

The values are illustrative.

### 12.2 Inspect the generated graph

```python
print(adata.uns["neighbors"])
```

The neighbourhood information is stored in the AnnData object.

### 12.3 Inspect connectivity matrix

```python
connectivities = adata.obsp["connectivities"]

print(connectivities.shape)
```

The connectivity matrix represents weighted neighbourhood relationships between cells.

### 12.4 Inspect distance matrix

```python
distances = adata.obsp["distances"]

print(distances.shape)
```

The distance matrix stores neighbourhood distances.

These matrices are generally sparse, meaning that most possible cell-to-cell connections are not stored as non-zero entries.

### 12.5 Visualise the graph using UMAP

After constructing the neighbourhood graph:

```python
sc.tl.umap(adata)

sc.pl.umap(adata)
```

UMAP provides a two-dimensional visualisation based on the neighbourhood structure.

The UMAP plot is not the graph itself. It is a low-dimensional representation of the graph structure.

---

## 13. Understanding sparse matrices

A dataset with many cells can produce a very large potential cell-to-cell relationship matrix.

For example, a dataset containing 10,000 cells has:

```text
10,000 × 10,000 = 100,000,000 possible entries
```

However, each cell is connected to only a relatively small number of neighbours.

Most entries are therefore zero.

Storing all zero entries wastes memory.

A sparse matrix stores mainly the non-zero values and their positions.

### Example

A dense matrix:

```text
0  1  0  0
1  0  1  0
0  1  0  1
0  0  1  0
```

The same matrix can be stored in a sparse representation that records only the non-zero connections.

### Why this matters

Sparse matrices:

- Reduce memory requirements.
- Improve computational efficiency.
- Support large graph-based analyses.

Scanpy commonly stores graph matrices as sparse matrices.

---

## 14. Understanding graph connectivity

Graph connectivity describes how cells are linked to one another.

A highly connected region contains many linked cells.

A weakly connected or disconnected region contains fewer connections to other regions.

### Possible graph patterns

```text
Group A              Group B

A ---- B             E ---- F
|    /               |    /
|  /                 |  /
C ---- D             G ---- H
```

The two groups have strong internal connections and no visible connections between them in this simplified example.

In real datasets, cell populations may have:

- Strong internal connections.
- Weak connections between populations.
- Transitional relationships.
- Isolated cells.
- Rare populations.

A graph does not always contain completely separated groups.

Cells from related populations may share neighbourhood connections.

---

## 15. What happens after graph construction?

The neighbourhood graph becomes the input for graph-based clustering.

Common algorithms include:

- Louvain.
- Leiden.

These algorithms identify groups of nodes that have relatively dense connections within groups compared with connections between groups.

The workflow is:

```text
PCA
 |
 v
Select PCs
 |
 v
Construct kNN graph
 |
 v
Construct or calculate graph connectivity
 |
 v
Graph-based clustering
 |
 v
Identify cell clusters
```

### Seurat

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5
)
```

### Scanpy

```python
sc.tl.leiden(
    adata,
    resolution=0.5
)
```

The resolution values are illustrative.

Clustering algorithms and their parameters are covered in greater detail in the following chapters.

---

## 16. Common mistakes and troubleshooting

### Mistake 1: Constructing a graph before PCA

The usual PCA-based workflow requires a dimensional reduction to calculate cell distances.

**Correction:** Perform PCA and select appropriate PCs before constructing the graph.

### Mistake 2: Using too few PCs

Important biological variation may be excluded.

**Correction:** Review PCA results and compare reasonable PC ranges.

### Mistake 3: Using too many PCs

Less informative dimensions may influence neighbourhood relationships.

**Correction:** Investigate variance, loadings and technical effects before selecting PCs.

### Mistake 4: Choosing k without considering the dataset

A very small or large neighbourhood size may influence graph structure.

**Correction:** Compare reasonable neighbour settings and inspect their downstream effects.

### Mistake 5: Confusing kNN and SNN

These graph representations use different principles.

**Correction:** Remember that kNN identifies nearby cells, while SNN considers overlap between their neighbour lists.

### Mistake 6: Assuming every connection proves biological interaction

A graph edge represents computational similarity, not necessarily a physical or molecular interaction.

**Correction:** Interpret graph relationships as similarity in the selected expression space.

### Mistake 7: Treating UMAP as the original neighbourhood graph

UMAP is a visualisation based on the neighbourhood structure.

**Correction:** Inspect the graph connectivity and distance matrices separately when needed.

### Mistake 8: Assuming Seurat and Scanpy construct identical graphs

Their implementations and graph representations differ.

**Correction:** Understand the output and parameters of the software being used.

---

## 17. Practical exercise

Use a QC-processed single-cell RNA-seq dataset.

Complete the following steps.

### Part A: Perform PCA

If PCA has not already been performed, complete the PCA workflow using Seurat or Scanpy.

### Part B: Construct a neighbourhood graph

In Seurat:

```r
seurat_object <- FindNeighbors(
    seurat_object,
    reduction = "pca",
    dims = 1:20,
    k.param = 20
)
```

In Scanpy:

```python
sc.pp.neighbors(
    adata,
    n_neighbors=20,
    n_pcs=20
)
```

### Part C: Inspect graph outputs

For Seurat:

```r
names(seurat_object@graphs)
```

For Scanpy:

```python
print(adata.obsp["connectivities"].shape)

print(adata.obsp["distances"].shape)
```

### Part D: Compare neighbour settings

Construct graphs using different neighbour counts.

For example:

```text
k = 10
k = 20
k = 30
```

Compare the graph structure and resulting clustering.

### Part E: Interpret the results

Answer the following:

1. How many cells are present in the dataset?
2. Which PCs were used?
3. How many neighbours were selected?
4. What graph outputs were generated?
5. Did changing k affect the clustering?
6. Were some populations more clearly separated?
7. Did any rare populations appear isolated?

Record only observations from your actual analysis.

---

## 18. Self-assessment questions

1. What is a cell-neighbourhood graph?
2. What does a node represent?
3. What does an edge represent?
4. What is an edge weight?
5. What is a k-nearest-neighbour graph?
6. What does the parameter k control?
7. What is a shared nearest-neighbour graph?
8. How does SNN differ from kNN?
9. Why are PCA coordinates commonly used for graph construction?
10. What is Euclidean distance?
11. Why are sparse matrices useful?
12. What is the difference between a connectivity matrix and a distance matrix?
13. Which function constructs neighbourhood graphs in Seurat?
14. Which function constructs neighbourhood graphs in Scanpy?
15. Why is a UMAP plot not the same as the original neighbourhood graph?

---

## 19. Key points to remember

- A neighbourhood graph represents relationships between cells.
- Each cell is represented as a node.
- Connections between cells are represented as edges.
- Edge weights can represent the strength of a relationship.
- kNN connects cells to their nearest neighbours.
- SNN evaluates overlap between neighbour lists.
- PCA coordinates are commonly used to calculate cell distances.
- The number of PCs and neighbours influences graph construction.
- Sparse matrices reduce memory requirements.
- Seurat uses `FindNeighbors()` for neighbourhood construction.
- Scanpy uses `sc.pp.neighbors()`.
- Graph-based clustering uses neighbourhood relationships to identify cell groups.
- Graph connections represent computational similarity, not proof of direct biological interaction.

---

## 20. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.
   https://doi.org/10.15252/msb.20188746

2. Stuart T et al. (2019). Comprehensive Integration of Single-Cell Data. *Cell*.
   https://doi.org/10.1016/j.cell.2019.05.031

3. Seurat documentation — `FindNeighbors`.
   https://satijalab.org/seurat/reference/findneighbors

4. Scanpy documentation — `scanpy.pp.neighbors`.
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.pp.neighbors.html

5. Scanpy documentation — Neighbourhood graph representation.
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.Neighbors.html

6. McInnes L, Healy J, Melville J. (2018). UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction.
   https://arxiv.org/abs/1802.03426
