
# 06. Clustering Resolution, Cluster Evaluation and Biological Interpretation

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain clustering resolution in graph-based single-cell analysis.
- Understand over-clustering and under-clustering.
- Compare cluster assignments across resolution values.
- Evaluate cluster size and distribution.
- Understand cluster stability.
- Use marker genes to investigate cluster identity.
- Distinguish computational clusters from biological cell types.
- Identify potential technical artefacts.
- Evaluate clustering results using Seurat and Scanpy.
- Document and justify clustering decisions.

---

## 2. Introduction

In the previous chapter, we learned how Louvain and Leiden algorithms identify groups of cells from a neighbourhood graph.

The clustering algorithm assigns every cell to a computational cluster.

However, the number of clusters depends on several analytical parameters.

One important parameter is clustering resolution.

Selecting an appropriate resolution is essential because:

- Too few clusters may combine biologically distinct populations.
- Too many clusters may divide similar cells into unnecessarily small groups.
- Some clusters may reflect technical variation rather than biology.

Clustering evaluation helps determine whether the resulting groups are meaningful and suitable for further analysis.

The objective is not simply to obtain the largest number of clusters.

It is to identify a useful and interpretable cellular structure.

---

## 3. Understanding clustering resolution

Resolution controls the granularity of graph-based clustering.

In general:

- Lower resolution tends to produce fewer, broader clusters.
- Higher resolution tends to produce more numerous, smaller clusters.

### Illustrative example

Suppose a dataset contains several cell populations.

At a low resolution:

```text
Cluster 1
Cluster 2
Cluster 3
```

At a higher resolution:

```text
Cluster 1A
Cluster 1B
Cluster 2A
Cluster 2B
Cluster 3A
Cluster 3B
```

The higher resolution may separate subpopulations that were grouped together previously.

However, these additional groups may not represent distinct biological cell types.

### Important

The effect of resolution depends on the graph, clustering algorithm and quality function.

A particular resolution value does not produce the same number of clusters across all datasets.

---

## 4. Under-clustering

Under-clustering occurs when distinct cellular populations are combined into broader clusters.

### Example

Imagine a dataset containing:

- T cells.
- B cells.
- Monocytes.

If all three populations are assigned to one large cluster, the clustering may be too broad for the biological question.

### Possible consequences

- Distinct cell populations may be merged.
- Important biological differences may be missed.
- Marker genes from different populations may appear together.
- Downstream cell-type annotation may become difficult.

### How to investigate

- Increase the resolution gradually.
- Examine cluster marker genes.
- Inspect expression of known cell-type markers.
- Review the PCA and UMAP distributions.
- Compare the resulting clusters with sample metadata.

Do not increase resolution automatically. First determine whether the combined cluster contains evidence of distinct populations.

---

## 5. Over-clustering

Over-clustering occurs when a biologically similar population is divided into many smaller computational clusters without sufficient evidence that the groups represent distinct populations or states.

### Example

A single T-cell population may be divided into several small clusters because of:

- Minor transcriptional differences.
- Cell-cycle variation.
- Technical variation.
- Differences in sequencing depth.
- Random variation in graph construction.

### Possible consequences

- Excessively small clusters.
- Difficult biological interpretation.
- Artificial separation of similar cells.
- Increased complexity during annotation.
- Potentially misleading downstream comparisons.

### How to investigate

- Examine marker genes for each small cluster.
- Compare their expression profiles.
- Check whether the clusters are driven by technical variables.
- Compare cluster assignments at lower resolutions.
- Investigate whether differences are biologically meaningful.

A small cluster is not automatically an artefact. Rare cell populations may be biologically important.

---

## 6. Choosing an appropriate resolution

There is no universal resolution value suitable for every single-cell dataset.

A practical strategy is to test several values.

For example:

```text
0.2
0.4
0.6
0.8
1.0
```

These values are illustrative.

### Suggested workflow

1. Construct the neighbourhood graph.
2. Run clustering at several reasonable resolutions.
3. Count the number of clusters at each resolution.
4. Compare cluster sizes.
5. Visualise the clustering results.
6. Examine marker genes.
7. Check sample and QC distributions.
8. Select a useful resolution for the biological question.

### What should influence the decision?

- Dataset size.
- Number of cells.
- Graph structure.
- Cell-population diversity.
- Biological question.
- Marker-gene expression.
- Technical variation.
- Reproducibility.

The selected resolution should be justified using evidence rather than a preferred cluster count.

---

## 7. Comparing cluster counts across resolutions

One simple way to evaluate clustering is to count the number of clusters produced at each resolution.

### 7.1 Seurat

Run clustering at several resolutions:

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = c(0.2, 0.4, 0.6, 0.8, 1.0)
)
```

Inspect the metadata columns:

```r
colnames(seurat_object@meta.data)
```

The resulting columns commonly have names similar to:

```text
RNA_snn_res.0.2
RNA_snn_res.0.4
RNA_snn_res.0.6
RNA_snn_res.0.8
RNA_snn_res.1
```

Actual names depend on graph and object configuration.

Count clusters for one resolution:

```r
length(
    unique(seurat_object$RNA_snn_res.0.6)
)
```

For metadata column names containing decimal points, use:

```r
length(
    unique(seurat_object[["RNA_snn_res.0.6"]][, 1])
)
```

Replace the column name with the one available in your object.

### 7.2 Scanpy

Run Leiden clustering at multiple resolutions:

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

sc.tl.leiden(
    adata,
    resolution=1.0,
    key_added="leiden_1_0"
)
```

Count clusters:

```python
adata.obs["leiden_0_6"].nunique()
```

Display the number of cells per cluster:

```python
adata.obs["leiden_0_6"].value_counts()
```

---

## 8. Evaluating cluster size

Cluster size describes the number of cells assigned to each cluster.

A cluster may contain:

- Many cells.
- A moderate number of cells.
- Very few cells.

### Why examine cluster size?

Very small clusters may represent:

- Rare cell populations.
- Transitional cell states.
- Low-quality cells.
- Doublets.
- Technical artefacts.
- Over-clustered populations.

A large cluster may contain several distinct populations that require further investigation.

### 8.1 Seurat: count cells per cluster

```r
table(
    seurat_object$seurat_clusters
)
```

For a specific resolution:

```r
table(
    seurat_object[["RNA_snn_res.0.6"]][, 1]
)
```

### 8.2 Scanpy: count cells per cluster

```python
print(
    adata.obs["leiden_0_6"].value_counts()
)
```

### Important

Do not remove small clusters simply because they contain few cells.

Rare populations may be biologically important.

Investigate their quality, markers and sample distribution before deciding how to handle them.

---

## 9. Visualising clusters

Visualisation helps examine how cells are distributed across clusters.

UMAP is commonly used for this purpose.

### 9.1 Seurat

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    group.by = "seurat_clusters",
    label = TRUE
)
```

For a specific resolution:

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    group.by = "RNA_snn_res.0.6",
    label = TRUE
)
```

### 9.2 Scanpy

```python
sc.pl.umap(
    adata,
    color="leiden_0_6"
)
```

### What should be examined?

- Are clusters visually separated?
- Are some clusters very small?
- Are several clusters close together?
- Are cells from different clusters mixed?
- Are potential transitional populations visible?

### Important limitation

UMAP is a two-dimensional representation of high-dimensional neighbourhood relationships.

The apparent distance between two clusters on UMAP does not necessarily represent their exact biological or transcriptional distance.

A visually separated cluster is not automatically a distinct cell type.

---

## 10. Evaluating cluster marker genes

Marker genes are genes that show characteristic expression patterns in particular cell populations.

They are useful for understanding the biological identity of clusters.

For example:

| Cell population | Example marker genes |
|---|---|
| T cells | CD3D, CD3E |
| B cells | MS4A1, CD79A |
| Monocytes | LYZ, S100A8 |
| Endothelial cells | PECAM1, VWF |
| Epithelial cells | EPCAM, KRT8, KRT18 |
| Fibroblasts | COL1A1, DCN |

These are illustrative examples. Marker expression depends on tissue, species, cell state and experimental context.

### Why use marker genes?

Marker genes can help determine whether:

- A cluster represents a known cell population.
- Two clusters have similar expression profiles.
- A cluster contains a distinct cellular state.
- A small cluster expresses unusual genes.
- A computational split has biological support.

### Important

No single marker gene should normally be used as the only basis for cell-type identification.

Use multiple genes and supporting evidence.

Detailed marker-gene identification and differential-expression analysis are covered in Folder 10.

---

## 11. Identifying possible technical clusters

Some clusters may be influenced by technical differences rather than genuine biological variation.

Examples include:

- High mitochondrial RNA percentage.
- Low detected gene counts.
- High sequencing depth.
- Doublets.
- Ambient RNA contamination.
- Sample-specific processing effects.
- Batch effects.

### 11.1 Seurat: visualise QC metrics

```r
FeaturePlot(
    seurat_object,
    features = "percent.mt",
    reduction = "umap"
)
```

```r
FeaturePlot(
    seurat_object,
    features = "nCount_RNA",
    reduction = "umap"
)
```

```r
FeaturePlot(
    seurat_object,
    features = "nFeature_RNA",
    reduction = "umap"
)
```

### 11.2 Scanpy: visualise QC metrics

```python
sc.pl.umap(
    adata,
    color=[
        "pct_counts_mt",
        "total_counts",
        "n_genes_by_counts"
    ]
)
```

Replace these column names if your dataset uses different metadata fields.

### Interpretation

If one cluster contains cells with consistently high mitochondrial percentages and low detected gene counts, investigate whether cell quality contributed to the clustering pattern.

Do not automatically remove the cluster.

First examine the cells and their biological characteristics.

---

## 12. Evaluating sample and condition distribution

A cluster may contain cells from:

- One sample only.
- Multiple samples.
- One treatment group.
- Several experimental conditions.

Examining sample distribution can help identify biological patterns and technical effects.

### Example

Suppose a cluster contains cells almost exclusively from one sample.

Possible explanations include:

- A genuine sample-specific population.
- A treatment-associated response.
- Batch effects.
- Sample-specific processing differences.
- Uneven cell recovery.

Further investigation is required.

### 12.1 Seurat: visualise sample distribution

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    group.by = "sample"
)
```

### 12.2 Seurat: compare cluster and sample

```r
table(
    seurat_object$seurat_clusters,
    seurat_object$sample
)
```

### 12.3 Scanpy: visualise sample distribution

```python
sc.pl.umap(
    adata,
    color="sample"
)
```

### 12.4 Scanpy: compare cluster and sample

```python
import pandas as pd

pd.crosstab(
    adata.obs["leiden_0_6"],
    adata.obs["sample"]
)
```

Replace `sample` with the appropriate metadata column.

### Important

A cluster dominated by one sample is not necessarily an artefact.

Its biological significance should be evaluated using experimental design and sample-level evidence.

---

## 13. Understanding cluster stability

Cluster stability describes how consistently groups of cells are identified when analysis settings change.

For example, compare clustering results using:

- Different resolutions.
- Different numbers of PCs.
- Different neighbour counts.
- Different random seeds.

### Example

Suppose a group of cells remains together across several reasonable parameter settings.

This suggests that the group may represent a stable structure in the neighbourhood graph.

If the group repeatedly splits or merges, its boundaries may be sensitive to parameter choices.

### Why is stability important?

It helps identify:

- Robust clusters.
- Parameter-sensitive clusters.
- Potential over-clustering.
- Potentially unstable rare populations.

### Important

A stable cluster is not automatically biologically meaningful.

A technical artefact may also produce a stable computational cluster.

Combine stability assessment with marker genes, QC metrics and sample information.

---

## 14. Comparing clustering assignments

Clustering results can be compared across resolutions or algorithms.

For example, compare:

- Leiden at resolution 0.4.
- Leiden at resolution 0.8.
- Louvain at resolution 0.5.

### 14.1 Seurat

Create a contingency table:

```r
table(
    seurat_object[["RNA_snn_res.0.4"]][, 1],
    seurat_object[["RNA_snn_res.0.8"]][, 1]
)
```

This helps identify which clusters at the lower resolution correspond to groups at the higher resolution.

### 14.2 Scanpy

```python
pd.crosstab(
    adata.obs["leiden_0_4"],
    adata.obs["leiden_0_8"]
)
```

### Interpretation

A lower-resolution cluster may divide into two or more higher-resolution clusters.

This may indicate finer structure within the original population.

Investigate whether the new subclusters have distinct marker genes or other supporting evidence.

---

## 15. Quantitative methods for cluster evaluation

Several quantitative methods can help compare clustering results.

They should be treated as supporting measures rather than definitive indicators of biological validity.

### 15.1 Silhouette score

The silhouette score measures how similar a cell is to its assigned cluster compared with other clusters.

It ranges from -1 to +1.

General interpretation:

- Close to +1: the cell is much closer to its own cluster than to other clusters.
- Around 0: the cell lies near a cluster boundary.
- Below 0: the cell may be closer to another cluster.

A higher average silhouette score can indicate better separation under the chosen distance representation.

However, biological cell populations may form continuous states rather than clearly separated groups.

A low score does not automatically mean that clustering is incorrect.

### Python example

For a manageable dataset:

```python
from sklearn.metrics import silhouette_score

scores = silhouette_score(
    adata.obsm["X_pca"][:, :20],
    adata.obs["leiden_0_6"].astype(str)
)

print("Silhouette score:", scores)
```

For large datasets, calculating the score on all cells may be computationally expensive.

A representative subset can be used when appropriate.

### 15.2 Adjusted Rand Index (ARI)

The Adjusted Rand Index compares two clustering assignments.

It measures how consistently pairs of cells are grouped together or separated.

It is useful when comparing:

- Different clustering resolutions.
- Different algorithms.
- Different random seeds.
- Computational clusters with an available reference annotation.

ARI ranges from -1 to 1.

A value of 1 indicates identical partitions.

A value near 0 indicates agreement similar to that expected by chance under the index's model.

Negative values indicate less agreement than expected by chance.

### Python example

```python
from sklearn.metrics import adjusted_rand_score

ari = adjusted_rand_score(
    adata.obs["leiden_0_4"].astype(str),
    adata.obs["leiden_0_8"].astype(str)
)

print("Adjusted Rand Index:", ari)
```

### Important

When comparing different resolutions, a lower ARI may simply reflect genuine cluster splitting.

It does not automatically mean that the higher-resolution result is worse.

### 15.3 Normalised Mutual Information (NMI)

NMI measures the agreement between two cluster assignments using information shared between them.

It is commonly used to compare clustering results.

### Python example

```python
from sklearn.metrics import normalized_mutual_info_score

nmi = normalized_mutual_info_score(
    adata.obs["leiden_0_4"].astype(str),
    adata.obs["leiden_0_8"].astype(str)
)

print("Normalised Mutual Information:", nmi)
```

NMI is useful for comparing partitions but does not establish biological correctness.

---

## 16. Biological interpretation of clusters

Computational clusters should be interpreted using biological evidence.

A useful interpretation considers:

1. Marker-gene expression.
2. Expression patterns across multiple genes.
3. Tissue and experimental context.
4. Sample distribution.
5. QC characteristics.
6. Existing biological knowledge.
7. Supporting literature.

### Example

A cluster expressing several characteristic epithelial genes may represent an epithelial population.

However, the researcher should also investigate:

- Whether the genes are consistently expressed.
- Whether other epithelial markers are present.
- Whether the cells have appropriate QC characteristics.
- Whether the population is present across relevant samples.

### Cell types versus cell states

A cluster may represent:

- A distinct cell type.
- A subtype of an existing cell type.
- A temporary activation state.
- A differentiation stage.
- A cell-cycle-associated state.
- A stress-associated state.

These possibilities should not be treated as interchangeable.

A transcriptionally distinct cluster does not necessarily represent a completely different cell type.

---

## 17. A practical cluster evaluation checklist

Before accepting a clustering result, review the following:

### Computational structure

- Was the neighbourhood graph constructed appropriately?
- Were the selected PCs justified?
- Were neighbour settings recorded?
- Was the clustering algorithm documented?
- Was resolution explored?

### Cluster composition

- How many clusters were identified?
- How many cells are present in each cluster?
- Are there unusually small clusters?
- Are large clusters potentially heterogeneous?

### Biological evidence

- Are marker genes consistent with the proposed identities?
- Are multiple genes supporting each interpretation?
- Could clusters represent cell states rather than different cell types?

### Technical evidence

- Are clusters associated with QC metrics?
- Are some clusters dominated by one sample?
- Could doublets or ambient RNA influence the results?
- Are batch effects present?

### Reproducibility

- Were software versions recorded?
- Were important parameters recorded?
- Were alternative settings compared?
- Can the workflow be repeated?

---

## 18. Practical exercise

Use a QC-processed single-cell dataset with PCA, neighbourhood graph construction and clustering completed.

### Part A: Explore resolution

Run clustering using several resolution values.

For example:

```text
0.2
0.4
0.6
0.8
1.0
```

Record the number of clusters for each resolution.

### Part B: Examine cluster sizes

Calculate the number of cells in each cluster.

Identify:

- Largest cluster.
- Smallest cluster.
- Clusters containing relatively few cells.

### Part C: Visualise

Generate UMAP plots for different clustering resolutions.

Compare how the populations divide.

### Part D: Investigate marker genes

Identify genes associated with selected clusters.

Look for multiple genes supporting each potential cell population.

### Part E: Examine technical factors

Visualise:

- Mitochondrial percentage.
- Total counts.
- Detected genes.
- Sample ID.
- Experimental condition.

### Part F: Compare clustering assignments

Use contingency tables, ARI or NMI to compare selected clustering results.

### Part G: Select a resolution

Choose a resolution for further investigation.

Justify the choice using:

- Cluster structure.
- Marker-gene evidence.
- Cell counts.
- Technical characteristics.
- Stability.
- Biological relevance.

Record observations from your actual dataset.

---

## 19. Self-assessment questions

1. What does clustering resolution control?
2. What is under-clustering?
3. What is over-clustering?
4. Why should a small cluster not automatically be removed?
5. How can cluster size help evaluate clustering?
6. Why is UMAP not sufficient for biological validation?
7. What are marker genes?
8. How can QC metrics reveal technical clusters?
9. Why should sample distribution be examined?
10. What is cluster stability?
11. What does the silhouette score measure?
12. What does the Adjusted Rand Index compare?
13. What does Normalised Mutual Information measure?
14. Why does a high clustering agreement score not prove biological correctness?
15. How can a computational cluster represent a cell state rather than a distinct cell type?
16. What evidence should support a proposed cell-type identity?

---

## 20. Key points to remember

- Resolution influences clustering granularity.
- Lower resolution generally produces broader clusters.
- Higher resolution generally produces more numerous, smaller clusters.
- Under-clustering can combine distinct populations.
- Over-clustering can divide similar populations unnecessarily.
- Cluster size should be examined but should not determine biological importance.
- Marker genes support biological interpretation.
- QC metrics can reveal potential technical effects.
- Sample distribution can help identify biological and technical patterns.
- Cluster stability helps assess sensitivity to parameter changes.
- Silhouette score evaluates cluster separation in a selected feature space.
- ARI and NMI compare clustering assignments.
- Computational clusters are not automatically biological cell types.
- Biological interpretation requires multiple sources of evidence.

---

## 21. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.
   https://doi.org/10.15252/msb.20188746

2. Blondel VD et al. (2008). Fast unfolding of communities in large networks. *Journal of Statistical Mechanics: Theory and Experiment*.
   https://doi.org/10.1088/1742-5468/2008/10/P10008

3. Traag VA, Waltman L, van Eck NJ. (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports*.
   https://doi.org/10.1038/s41598-019-41695-z

4. Rousseeuw PJ. (1987). Silhouettes: A graphical aid to the interpretation and validation of cluster analysis. *Journal of Computational and Applied Mathematics*.
   https://doi.org/10.1016/0377-0427(87)90125-7

5. Hubert L, Arabie P. (1985). Comparing partitions. *Journal of Classification*.
   https://doi.org/10.1007/BF01908075

6. Seurat documentation — `FindClusters`.
   https://satijalab.org/seurat/reference/findclusters

7. Scanpy documentation — Leiden clustering.
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.tl.leiden.html

8. scikit-learn documentation — Clustering performance evaluation.
   https://scikit-learn.org/stable/modules/clustering.html#clustering-performance-evaluation
