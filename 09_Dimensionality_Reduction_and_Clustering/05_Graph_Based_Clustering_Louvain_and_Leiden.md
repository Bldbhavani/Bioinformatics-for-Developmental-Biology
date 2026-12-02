
# 05. Graph-Based Clustering: Louvain and Leiden Algorithms

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain graph-based clustering in single-cell RNA-seq.
- Understand how clustering uses cell-neighbourhood graphs.
- Explain community detection.
- Understand modularity and its role in graph clustering.
- Describe the Louvain algorithm.
- Describe the Leiden algorithm.
- Compare Louvain and Leiden.
- Understand the effect of clustering resolution.
- Perform graph-based clustering using Seurat and Scanpy.
- Interpret and visualise cell clusters.
- Recognise common clustering problems.

---

## 2. Introduction

In the previous chapter, we learned how to construct a cell-neighbourhood graph.

The graph represents relationships between cells based on their similarity in the selected PCA dimensions.

The next step is to identify groups of closely connected cells.

This process is called graph-based clustering.

Graph-based clustering identifies communities of nodes that have relatively strong connections within groups compared with connections between groups.

In single-cell RNA-seq:

- Each node represents a cell.
- Each edge represents a neighbourhood relationship.
- Clustering assigns cells to groups based on graph structure.

These groups are called clusters.

Each cluster may represent a distinct cell population or a particular cellular state.

However, computational clusters are not automatically confirmed cell types. Biological annotation is required later.

### General workflow

```text
Normalised gene-expression matrix
              |
              v
Highly variable gene selection
              |
              v
PCA
              |
              v
Select principal components
              |
              v
Construct neighbourhood graph
              |
              v
Graph-based clustering
              |
              v
Identify cell clusters
              |
              v
Cell-type annotation
```

---

## 3. What is graph-based clustering?

Graph-based clustering groups nodes based on their connectivity.

Consider a simplified graph:

```text
Cluster A                 Cluster B

A ---- B                  E ---- F
|    /                    |    /
|  /                      |  /
C ---- D                  G ---- H
```

The nodes in Cluster A are strongly connected to one another.

The nodes in Cluster B also have strong internal connections.

There are no connections between the two groups in this simplified example.

A clustering algorithm attempts to identify these communities.

### Biological interpretation

In single-cell analysis, graph-based clustering can help identify:

- Different immune-cell populations.
- Epithelial subpopulations.
- Stromal-cell populations.
- Differentiation states.
- Developmental cell populations.
- Treatment-associated cellular states.

The biological meaning of a cluster must be investigated using gene expression and other supporting evidence.

---

## 4. What is community detection?

Community detection is the process of identifying groups of nodes that are more strongly connected within groups than between groups.

In a cell-neighbourhood graph:

- Nodes represent cells.
- Edges represent similarities.
- Communities represent groups of related cells.

Graph-based clustering algorithms are often described as community-detection algorithms.

Two commonly used methods are:

1. Louvain.
2. Leiden.

Both methods are designed to identify communities in graphs, but their optimisation procedures differ.

---

## 5. Understanding modularity

Modularity is a measure used to evaluate the quality of a graph partition.

It compares the observed connections within communities with the connections expected under a suitable random-graph null model.

A commonly used modularity formulation is:

\[
Q = \frac{1}{2m}
\sum_{ij}
\left[
A_{ij} -
\frac{k_i k_j}{2m}
\right]
\delta(c_i,c_j)
\]

Where:

- \(Q\) = modularity.
- \(A_{ij}\) = weight of the connection between nodes i and j.
- \(k_i\) = total edge weight connected to node i.
- \(k_j\) = total edge weight connected to node j.
- \(m\) = total edge weight in the graph, with the convention that the total edge weight is \(2m\) in an undirected graph.
- \(c_i\) and \(c_j\) = community assignments.
- \(\delta(c_i,c_j)\) = 1 when the nodes belong to the same community, otherwise 0.

### Interpretation

A higher modularity value generally indicates that the partition contains more within-community connectivity than expected under the null model.

However, maximising modularity does not guarantee that the resulting communities correspond to true biological cell types.

### Important

Modularity is one objective used in graph clustering.

Different implementations may support other quality functions, including the Constant Potts Model (CPM).

The choice of quality function can influence the resulting clusters.

---

## 6. Louvain algorithm

The Louvain algorithm is a graph-based community-detection method introduced by Blondel and colleagues in 2008.

It identifies communities by optimising modularity.

### 6.1 How Louvain works

The algorithm generally follows two main phases.

#### Phase 1: Local movement of nodes

1. Each node initially belongs to its own community.
2. A node is considered for movement into neighbouring communities.
3. The algorithm evaluates whether moving the node improves modularity.
4. The node is moved when the objective improves.
5. This process continues until no further beneficial local movement is identified.

#### Phase 2: Network aggregation

1. Each identified community is represented as a new aggregated node.
2. Connections between communities are combined.
3. A smaller graph is generated.
4. The local optimisation process is repeated.

These phases continue until the algorithm cannot further improve the objective.

### 6.2 Advantages

- Computationally efficient.
- Suitable for large graphs.
- Widely used in single-cell analysis.
- Can identify communities at different levels of granularity.

### 6.3 Limitations

- The original Louvain method can produce poorly connected or even disconnected communities.
- Results may vary with algorithm settings and randomisation.
- Different resolutions can produce different partitions.
- Modularity optimisation can suffer from a resolution limit.

The resolution limit means that modularity-based optimisation may fail to identify some smaller communities as separate groups, depending on the structure and size of the graph.

---

## 7. Leiden algorithm

The Leiden algorithm was introduced by Traag and colleagues in 2019.

It was developed to improve community detection, particularly by addressing connectivity problems that can occur with Louvain.

### 7.1 How Leiden works

The Leiden algorithm uses three main phases.

#### Phase 1: Local moving

Nodes are moved between communities when doing so improves the selected quality function.

#### Phase 2: Refinement

The algorithm refines the communities to identify well-connected subcommunities.

This phase helps avoid poorly connected communities.

#### Phase 3: Aggregation

The refined communities are aggregated into a smaller graph.

The algorithm then repeats the process.

### 7.2 Advantages

- Produces better-connected communities under its refinement procedure.
- Often provides improved clustering quality.
- Efficient for large networks.
- Supports different quality functions, depending on implementation.

### 7.3 Limitations

- Results depend on resolution and graph construction.
- Different random seeds or settings may produce different partitions.
- Computational output still requires biological validation.
- A high-quality graph partition is not necessarily a biologically correct cell-type classification.

---

## 8. Louvain versus Leiden

| Feature | Louvain | Leiden |
|---|---|---|
| Introduction | 2008 | 2019 |
| Main purpose | Community detection | Improved community detection |
| Main optimisation | Commonly modularity | Modularity or other supported quality functions |
| Main phases | Local moving and aggregation | Local moving, refinement and aggregation |
| Connectivity | Can produce poorly connected communities | Refinement improves community connectivity |
| Computational efficiency | Efficient | Also efficient |
| Single-cell use | Widely used | Widely used |

### Which algorithm should be used?

Leiden is commonly preferred in modern single-cell workflows because its refinement phase addresses important connectivity limitations of the original Louvain algorithm.

However, the choice should also consider software compatibility, reproducibility and the analytical objective.

---

## 9. Understanding clustering resolution

Resolution controls the granularity of graph-based clustering.

It influences whether the algorithm identifies broader groups or more finely divided communities.

### Lower resolution

A lower resolution often produces fewer, broader clusters.

### Higher resolution

A higher resolution often produces more numerous, smaller clusters.

### Illustrative example

```text
Low resolution:

Cluster 1
Cluster 2
Cluster 3


Higher resolution:

Cluster 1A
Cluster 1B
Cluster 2A
Cluster 2B
Cluster 3A
Cluster 3B
```

These are conceptual examples, not guaranteed outcomes.

### Important

Resolution does not directly represent the number of cell types in a sample.

A higher number of computational clusters does not necessarily mean that more biologically distinct cell types exist.

The result depends on:

- The neighbourhood graph.
- Number of PCs.
- Number of neighbours.
- Clustering algorithm.
- Quality function.
- Resolution.
- Dataset complexity.

---

## 10. Exploring different resolutions

It is useful to compare clustering results across a reasonable range of resolution values.

For example:

```text
0.2
0.4
0.6
0.8
1.0
```

These are illustrative values.

A very low resolution may merge distinct populations.

A very high resolution may divide one biological population into multiple smaller clusters.

The goal is to identify a clustering structure that is useful and biologically interpretable.

Do not select a resolution simply because it produces a preferred number of clusters.

---

## 11. Graph-based clustering in Seurat

Seurat provides `FindClusters()` for graph-based clustering.

The function operates on a previously constructed graph.

### 11.1 Run Louvain clustering

Assume that `FindNeighbors()` has already been performed.

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5,
    algorithm = 1
)
```

In Seurat, `algorithm = 1` specifies the original Louvain algorithm.

### 11.2 Run Louvain with multilevel refinement

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5,
    algorithm = 2
)
```

`algorithm = 2` specifies the multilevel Louvain algorithm with refinement.

### 11.3 Run Leiden clustering

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5,
    algorithm = 4
)
```

`algorithm = 4` specifies Leiden in Seurat versions that support this option.

The required Leiden implementation and dependencies must be available.

Check the documentation for the installed Seurat version before running the method.

### 11.4 Visualise clusters

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    label = TRUE
)
```

This displays cells coloured according to their cluster assignments.

UMAP must already have been calculated.

### 11.5 Inspect cluster assignments

```r
head(seurat_object$seurat_clusters)
```

Count cells in each cluster:

```r
table(seurat_object$seurat_clusters)
```

The cluster identities are stored in the Seurat object metadata.

---

## 12. Graph-based clustering in Scanpy

Scanpy supports Leiden and Louvain clustering through separate functions.

A neighbourhood graph must be calculated first.

### 12.1 Run Leiden clustering

```python
sc.tl.leiden(
    adata,
    resolution=0.5
)
```

The result is stored in:

```python
adata.obs["leiden"]
```

### 12.2 Run Louvain clustering

```python
sc.tl.louvain(
    adata,
    resolution=0.5
)
```

The result is stored in:

```python
adata.obs["louvain"]
```

The availability of these functions and their optional arguments depends on the installed Scanpy version and required dependencies.

### 12.3 Visualise Leiden clusters

```python
sc.tl.umap(adata)

sc.pl.umap(
    adata,
    color="leiden"
)
```

### 12.4 Visualise Louvain clusters

```python
sc.pl.umap(
    adata,
    color="louvain"
)
```

### 12.5 Count cells in each cluster

For Leiden:

```python
print(
    adata.obs["leiden"].value_counts()
)
```

For Louvain:

```python
print(
    adata.obs["louvain"].value_counts()
)
```

These commands help examine the number and size of the identified clusters.

---

## 13. Comparing clustering resolutions in Seurat

Seurat allows multiple clustering resolutions to be evaluated.

Example:

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = c(0.2, 0.4, 0.6, 0.8, 1.0)
)
```

This calculates clustering assignments at several resolutions.

The results are stored as separate metadata columns.

Inspect the available columns:

```r
colnames(seurat_object@meta.data)
```

Visualise one resolution:

```r
DimPlot(
    seurat_object,
    group.by = "RNA_snn_res.0.6",
    reduction = "umap",
    label = TRUE
)
```

The metadata column name depends on the graph name and Seurat configuration.

Inspect the actual column names before using one.

---

## 14. Comparing clustering resolutions in Scanpy

A simple way to compare resolutions is to run Leiden repeatedly.

```python
sc.tl.leiden(
    adata,
    resolution=0.2,
    key_added="leiden_0_2"
)

sc.tl.leiden(
    adata,
    resolution=0.4,
    key_added="leiden_0_4"
)

sc.tl.leiden(
    adata,
    resolution=0.6,
    key_added="leiden_0_6"
)

sc.tl.leiden(
    adata,
    resolution=0.8,
    key_added="leiden_0_8"
)
```

Visualise the results:

```python
sc.pl.umap(
    adata,
    color=[
        "leiden_0_2",
        "leiden_0_4",
        "leiden_0_6",
        "leiden_0_8"
    ]
)
```

This allows the clustering structures to be compared using the same embedding.

---

## 15. Understanding cluster stability

Cluster stability describes how consistently similar groups of cells are identified when analysis settings are changed.

A cluster may be more convincing when its membership remains reasonably consistent across sensible parameter choices.

For example, compare:

- Different resolution values.
- Different PC ranges.
- Different neighbour counts.
- Different random seeds.

### Example

Suppose a group of cells remains together across several reasonable settings.

This suggests that the group may represent a relatively stable structure in the graph.

If a cluster repeatedly splits into smaller groups, further investigation may be needed.

### Important

Stability alone does not prove biological validity.

A stable cluster may still reflect a technical effect or an artefact.

Use marker genes, sample information and biological knowledge to assess the result.

---

## 16. Interpreting cluster results

After clustering, each cell receives a cluster assignment.

For example:

```text
Cell barcode     Cluster

Cell_001         0
Cell_002         0
Cell_003         1
Cell_004         1
Cell_005         2
```

The cluster numbers are computational labels.

They do not indicate a biological hierarchy or cell-type identity.

### What should be examined?

For each cluster, investigate:

1. Number of cells.
2. Expression of characteristic genes.
3. Cluster-specific marker genes.
4. Sample distribution.
5. Treatment or condition distribution.
6. QC characteristics.
7. Biological interpretation.

Marker-gene analysis and cell-type annotation are covered in later folders.

---

## 17. Common mistakes and troubleshooting

### Mistake 1: Running clustering without constructing a neighbourhood graph

Graph-based clustering requires a graph representation.

**Correction:** Run `FindNeighbors()` in Seurat or `sc.pp.neighbors()` in Scanpy first.

### Mistake 2: Assuming higher resolution is always better

Higher resolution may divide biologically similar cells into smaller groups.

**Correction:** Compare multiple reasonable resolutions and investigate marker genes.

### Mistake 3: Treating cluster numbers as cell identities

Cluster 0 does not automatically represent a particular cell type.

**Correction:** Use marker genes and supporting biological evidence.

### Mistake 4: Assuming Leiden and Louvain always produce the same clusters

The algorithms use different optimisation procedures.

**Correction:** Compare their outputs rather than assuming identical results.

### Mistake 5: Ignoring small clusters

Small clusters may represent rare populations, transitional states or technical artefacts.

**Correction:** Investigate their marker genes, cell quality and sample distribution.

### Mistake 6: Interpreting UMAP separation as proof of distinct biological populations

A two-dimensional embedding is a visualisation, not definitive biological evidence.

**Correction:** Validate clusters using expression profiles and relevant metadata.

### Mistake 7: Comparing algorithms on different neighbourhood graphs

Differences in graph construction can influence clustering independently of the algorithm.

**Correction:** When comparing Louvain and Leiden, use the same graph and comparable settings.

### Mistake 8: Forgetting reproducibility

Randomisation and software settings can affect clustering results.

**Correction:** Record software versions, parameters, graph settings and random seeds where supported.

---

## 18. Practical exercise

Use a single-cell dataset for which PCA and neighbourhood graph construction have already been completed.

### Part A: Run Louvain

In Seurat:

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5,
    algorithm = 1
)
```

In Scanpy:

```python
sc.tl.louvain(
    adata,
    resolution=0.5
)
```

### Part B: Run Leiden

In Seurat:

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5,
    algorithm = 4
)
```

In Scanpy:

```python
sc.tl.leiden(
    adata,
    resolution=0.5
)
```

### Part C: Compare cluster counts

Record:

- Total number of cells.
- Number of clusters.
- Number of cells in each cluster.
- Presence of very small clusters.

### Part D: Compare resolutions

Run clustering at several reasonable resolutions.

For example:

```text
0.2
0.4
0.6
0.8
```

Compare the number and size of clusters.

### Part E: Visualise

Generate UMAP plots coloured by cluster assignments.

Compare the separation and distribution of cells.

### Part F: Interpret

Answer:

1. Did Louvain and Leiden produce the same number of clusters?
2. Did changing resolution alter cluster assignments?
3. Were some clusters consistently identified?
4. Were any clusters very small?
5. Did clusters correspond to different samples or conditions?
6. Which clustering result would you investigate further, and why?

Record actual observations from your dataset.

---

## 19. Self-assessment questions

1. What is graph-based clustering?
2. What is community detection?
3. What is modularity?
4. What is the Louvain algorithm?
5. What are the two main phases of the original Louvain algorithm?
6. What is the Leiden algorithm?
7. What additional refinement step does Leiden introduce?
8. Why can Leiden be preferred over the original Louvain algorithm?
9. What does clustering resolution control?
10. What may happen when resolution is too low?
11. What may happen when resolution is too high?
12. Why are cluster numbers not biological cell-type labels?
13. Which function performs clustering in Seurat?
14. Which functions perform Leiden and Louvain clustering in Scanpy?
15. What is cluster stability?
16. Why should clusters be validated using marker genes and metadata?

---

## 20. Key points to remember

- Graph-based clustering groups cells using neighbourhood relationships.
- Community detection identifies groups of strongly connected nodes.
- Modularity compares observed within-community connections with an appropriate null model.
- Louvain is an established graph community-detection algorithm.
- Leiden introduces a refinement phase to improve community connectivity.
- Resolution influences clustering granularity.
- Lower resolution often produces broader clusters.
- Higher resolution often produces more numerous, smaller clusters.
- Cluster numbers are computational labels, not biological identities.
- Seurat uses `FindClusters()`.
- Scanpy provides `sc.tl.leiden()` and `sc.tl.louvain()`.
- Cluster stability and biological validation are important when interpreting results.

---

## 21. References and further reading

1. Blondel VD et al. (2008). Fast unfolding of communities in large networks. *Journal of Statistical Mechanics: Theory and Experiment*.
   https://doi.org/10.1088/1742-5468/2008/10/P10008

2. Traag VA, Waltman L, van Eck NJ. (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports*.
   https://doi.org/10.1038/s41598-019-41695-z

3. Seurat documentation — `FindClusters`.
   https://satijalab.org/seurat/reference/findclusters

4. Scanpy documentation — Leiden clustering.
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.tl.leiden.html

5. Scanpy documentation — Louvain clustering.
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.tl.louvain.html

6. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.
   https://doi.org/10.15252/msb.20188746
