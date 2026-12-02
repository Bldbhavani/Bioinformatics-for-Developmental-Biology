
# 09. Integrated Dimensionality Reduction and Clustering Workflow

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the complete dimensionality-reduction and clustering workflow.
- Understand how PCA, neighbourhood graphs and clustering fit together.
- Perform dimensionality reduction using Seurat and Scanpy.
- Select principal components for downstream analysis.
- Construct a cell-neighbourhood graph.
- Apply Leiden or Louvain clustering.
- Generate UMAP and t-SNE visualisations.
- Evaluate clustering quality using biological and technical evidence.
- Identify common problems in dimensionality reduction and clustering.
- Record analysis parameters for reproducibility.
- Prepare a structured report of the results.

---

## 2. Introduction

In single-cell RNA-seq analysis, each cell is represented by an expression profile containing measurements for thousands of genes.

The purpose of dimensionality reduction and clustering is to simplify this complex information and identify groups of cells with related expression patterns.

These methods help researchers explore cellular heterogeneity and organise cells into computationally defined populations.

The major steps are:

1. Prepare the expression matrix.
2. Select highly variable genes.
3. Scale the expression data.
4. Perform PCA.
5. Select principal components.
6. Construct a neighbourhood graph.
7. Perform graph-based clustering.
8. Generate UMAP or t-SNE visualisations.
9. Evaluate and interpret the resulting clusters.

### Overall workflow

```text
QC-processed single-cell dataset
              |
              v
Normalisation
              |
              v
Highly variable gene selection
              |
              v
Scaling
              |
              v
Principal Component Analysis (PCA)
              |
              v
Select principal components
              |
              v
Construct neighbourhood graph
              |
              v
Leiden / Louvain clustering
              |
              v
UMAP / t-SNE visualisation
              |
              v
Cluster evaluation
              |
              v
Biological interpretation
```

### Important distinction

The workflow contains different analytical methods with different purposes.

| Method | Main purpose |
|---|---|
| Highly variable gene selection | Identify genes with informative expression variation |
| Scaling | Adjust expression values for PCA |
| PCA | Reduce dimensionality and capture major variation |
| Neighbourhood graph | Represent relationships between cells |
| Leiden / Louvain | Identify groups of interconnected cells |
| UMAP | Visualise cell relationships |
| t-SNE | Provide an alternative visualisation |
| Cluster evaluation | Assess whether the results are meaningful and reliable |

UMAP and t-SNE are not clustering algorithms.

Clustering and visualisation are related but separate steps.

---

## 3. Input data and requirements

Before beginning this workflow, ensure that the single-cell dataset has undergone appropriate quality control and preprocessing.

### 3.1 Required input

A typical input contains:

- A gene-expression matrix.
- Cell identifiers.
- Gene identifiers.
- Cell metadata.
- Sample information.
- Experimental condition information, where applicable.

### 3.2 Expression matrix

The expression matrix contains genes and cells.

For example:

| Gene | Cell_1 | Cell_2 | Cell_3 |
|---|---:|---:|---:|
| LAMA3 | 10 | 0 | 5 |
| EPCAM | 20 | 15 | 0 |
| VIM | 0 | 12 | 18 |
| COL1A1 | 5 | 2 | 25 |

These values are illustrative.

The matrix orientation depends on the software.

| Software | Typical orientation |
|---|---|
| Seurat | Genes × Cells |
| Scanpy / AnnData | Cells × Genes |

### 3.3 Cell metadata

Metadata may include:

- Sample ID.
- Donor ID.
- Experimental condition.
- Batch.
- Total counts.
- Number of detected genes.
- Mitochondrial percentage.

Metadata becomes important when checking whether clusters represent biological populations or technical differences.

### 3.4 Important preparation checks

Before analysis:

- Confirm that cell identifiers are unique.
- Confirm that gene identifiers are consistent.
- Check that the expression matrix contains the expected values.
- Confirm that metadata matches the expression matrix.
- Check that QC filtering has been completed.
- Identify whether the matrix contains raw counts or normalised values.

Do not apply normalisation repeatedly to data that have already been normalised.

---

## 4. Step 1 — Normalisation

Normalisation adjusts expression measurements to account for differences in sequencing depth and library size.

Cells can contain different numbers of detected RNA molecules.

Without appropriate normalisation, differences in sequencing depth may influence downstream analysis.

### Seurat

```r
seurat_object <- NormalizeData(
    seurat_object,
    normalization.method = "LogNormalize",
    scale.factor = 10000
)
```

This method:

1. Divides each gene count by the total counts for that cell.
2. Multiplies the result by the scale factor.
3. Applies a log transformation.

### Scanpy

Assuming `adata.X` contains raw counts:

```python
import scanpy as sc

sc.pp.normalize_total(
    adata,
    target_sum=10000
)

sc.pp.log1p(adata)
```

This normalises each cell to a target total and applies a natural logarithm transformation using `log(1 + x)`.

### Important

The commands above assume that raw counts are available.

If the data have already been normalised and log-transformed, do not repeat these operations.

Preserve raw counts separately when they are needed for later analyses.

---

## 5. Step 2 — Highly variable gene selection

Not all genes contribute equally to variation between cells.

Highly variable genes (HVGs) are genes that show relatively high variability across the cell population.

Selecting these genes reduces the number of features used in dimensionality reduction.

### Why are HVGs important?

They help:

- Reduce the influence of uninformative genes.
- Focus on genes that vary between cells.
- Reduce computational complexity.
- Improve the representation used for PCA.

### Seurat

```r
seurat_object <- FindVariableFeatures(
    seurat_object,
    selection.method = "vst",
    nfeatures = 2000
)
```

View the selected features:

```r
VariableFeatures(seurat_object)
```

Visualise highly variable genes:

```r
VariableFeaturePlot(seurat_object)
```

### Scanpy

```python
sc.pp.highly_variable_genes(
    adata,
    flavor="seurat",
    n_top_genes=2000
)
```

View the highly variable gene information:

```python
adata.var["highly_variable"].value_counts()
```

Visualise the result:

```python
sc.pl.highly_variable_genes(adata)
```

For the `seurat` flavour, use log-transformed expression data.

### Important

The number of highly variable genes is a parameter, not a universal biological rule.

The appropriate number depends on the dataset and analysis objective.

---

## 6. Step 3 — Scaling the expression data

Scaling transforms gene-expression values so that genes can be compared on a more comparable numerical scale.

For many PCA workflows, gene expression is centred and scaled.

A common transformation is:

\[
z = \frac{x-\mu}{\sigma}
\]

Where:

- \(x\) = original expression value.
- \(\mu\) = mean expression of the gene.
- \(\sigma\) = standard deviation of the gene.
- \(z\) = scaled expression value.

### Seurat

```r
seurat_object <- ScaleData(
    seurat_object,
    features = VariableFeatures(seurat_object)
)
```

### Scanpy

First, subset the analysis object to highly variable genes:

```python
adata_hvg = adata[
    :,
    adata.var["highly_variable"]
].copy()
```

Then scale:

```python
sc.pp.scale(
    adata_hvg,
    max_value=10
)
```

This example uses a separate object so that the original object remains available.

### Important considerations

Scaling may increase the influence of lowly expressed or highly variable genes.

Outlier values can also affect scaling.

In some workflows, regression of technical covariates is performed before scaling. This should be justified by the experimental design and biological question rather than applied automatically.

Do not automatically regress out biological variables that are important to the study.

---

## 7. Step 4 — Principal Component Analysis (PCA)

PCA reduces the dimensionality of the expression data.

It transforms the original gene-expression variables into new variables called principal components.

Each principal component represents a direction of variation in the dataset.

### Why perform PCA?

PCA helps:

- Reduce thousands of gene features into fewer dimensions.
- Capture major sources of variation.
- Reduce computational requirements for neighbourhood construction.
- Provide a representation for downstream clustering and visualisation.

### Seurat

```r
seurat_object <- RunPCA(
    seurat_object,
    features = VariableFeatures(seurat_object)
)
```

Visualise the PCA results:

```r
VizDimLoadings(
    seurat_object,
    dims = 1:2,
    reduction = "pca"
)
```

Generate an elbow plot:

```r
ElbowPlot(
    seurat_object,
    ndims = 50
)
```

### Scanpy

```python
sc.tl.pca(
    adata_hvg,
    n_comps=50
)
```

Visualise PCA:

```python
sc.pl.pca(
    adata_hvg,
    color="sample"
)
```

### Understanding PCA output

PCA produces:

- Principal component scores for cells.
- Gene loadings for principal components.
- Variance information for each component.

A principal component is not an individual gene.

It represents a combination of gene-expression features.

---

## 8. Step 5 — Selecting principal components

Not every principal component needs to be used for downstream analysis.

The first principal components often capture major patterns of variation.

Later components may contain weaker signals or technical noise, although this is not always the case.

### Methods for selecting PCs

#### 8.1 Elbow plot

An elbow plot displays the amount of variation associated with successive principal components.

The point where the curve begins to flatten can help identify a reasonable number of PCs.

#### 8.2 Explained variance

Examine the proportion of variation explained by each component.

#### 8.3 Gene loadings

Investigate genes contributing strongly to individual components.

#### 8.4 Technical associations

Check whether PCs correlate strongly with:

- Total counts.
- Number of detected genes.
- Mitochondrial percentage.
- Batch.
- Sample identity.

#### 8.5 Biological interpretation

Check whether the variation captured by PCs is consistent with the biological question.

### Example

Suppose the elbow plot suggests that the first 20 PCs capture useful variation.

The selected dimensions may then be:

```text
PC1 to PC20
```

This is only an illustrative example.

### Important

Do not select the number of PCs solely because it produces visually attractive clusters.

Record the reasoning behind PC selection.

---

## 9. Step 6 — Constructing the neighbourhood graph

After PCA, the next step is to calculate relationships between cells.

A neighbourhood graph represents cells as nodes and their relationships as edges.

The graph is used for graph-based clustering.

### Basic concepts

- Node: a cell.
- Edge: a connection between cells.
- Weight: the strength of a connection.
- Neighbourhood: a group of nearby cells.

### Seurat

```r
seurat_object <- FindNeighbors(
    seurat_object,
    reduction = "pca",
    dims = 1:20
)
```

### Scanpy

```python
sc.pp.neighbors(
    adata_hvg,
    n_neighbors=15,
    n_pcs=20
)
```

### Important parameters

| Parameter | Purpose |
|---|---|
| `dims` | Selects PCs used in Seurat |
| `n_pcs` | Selects PCs used in Scanpy |
| `n_neighbors` | Controls neighbourhood size |
| `metric` | Defines the distance calculation |

The number of neighbours influences the scale of relationships represented by the graph.

A smaller neighbourhood may emphasise local relationships, whereas a larger neighbourhood may connect broader groups of cells.

### Important

The neighbourhood graph is not the same as a UMAP plot.

The graph represents relationships between cells for downstream analysis.

UMAP creates a low-dimensional visual representation.

---

## 10. Step 7 — Graph-based clustering

Graph-based clustering identifies groups of interconnected cells.

Two commonly used algorithms are:

- Louvain.
- Leiden.

Both identify communities within a graph.

Leiden is widely used because it improves aspects of community detection and produces well-connected communities under its optimisation framework.

### 10.1 Leiden clustering using Seurat

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5,
    algorithm = 4
)
```

In Seurat, `algorithm = 4` selects Leiden clustering when the required Leiden dependency is available.

### 10.2 Louvain clustering using Seurat

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5,
    algorithm = 1
)
```

### 10.3 Leiden clustering using Scanpy

```python
sc.tl.leiden(
    adata_hvg,
    resolution=0.5,
    key_added="leiden"
)
```

### 10.4 Louvain clustering using Scanpy

```python
sc.tl.louvain(
    adata_hvg,
    resolution=0.5,
    key_added="louvain"
)
```

These methods use the previously constructed neighbourhood graph.

### Understanding resolution

Resolution controls the granularity of graph-based clustering.

Generally:

- Lower resolution tends to produce fewer, larger clusters.
- Higher resolution tends to produce more, smaller clusters.

For example:

```text
resolution = 0.2
resolution = 0.5
resolution = 0.8
resolution = 1.0
```

These are example values.

The optimal resolution depends on the dataset and the biological question.

### Important

A larger number of clusters does not automatically mean better clustering.

Evaluate cluster quality using marker genes, cell numbers, sample distribution and biological evidence.

---

## 11. Step 8 — UMAP visualisation

UMAP creates a low-dimensional representation of the cells.

It is commonly used to visualise the relationships between cell populations.

### Seurat

```r
seurat_object <- RunUMAP(
    seurat_object,
    reduction = "pca",
    dims = 1:20,
    seed.use = 42
)
```

Generate the UMAP plot:

```r
DimPlot(
    seurat_object,
    reduction = "umap"
)
```

Colour cells by cluster:

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    group.by = "seurat_clusters",
    label = TRUE
)
```

### Scanpy

```python
sc.tl.umap(
    adata_hvg,
    random_state=42
)
```

Generate the UMAP plot:

```python
sc.pl.umap(
    adata_hvg,
    color="leiden"
)
```

Colour cells by sample:

```python
sc.pl.umap(
    adata_hvg,
    color="sample"
)
```

### Interpretation

UMAP helps visualise:

- Local cellular relationships.
- Groups of cells.
- Potentially distinct populations.
- Overlapping cellular states.
- Sample-specific distributions.

### Important

The distance between two clusters on a UMAP plot is not a direct measurement of biological distance.

UMAP should be interpreted alongside expression data and metadata.

---

## 12. Step 9 — t-SNE visualisation

t-SNE provides an alternative nonlinear visualisation of the dataset.

It emphasises local similarity relationships.

### Seurat

```r
seurat_object <- RunTSNE(
    seurat_object,
    reduction = "pca",
    dims = 1:20,
    perplexity = 30,
    seed.use = 42
)
```

Visualise:

```r
DimPlot(
    seurat_object,
    reduction = "tsne",
    group.by = "seurat_clusters",
    label = TRUE
)
```

### Scanpy

```python
sc.tl.tsne(
    adata_hvg,
    use_rep="X_pca",
    perplexity=30,
    random_state=42
)
```

Visualise:

```python
sc.pl.tsne(
    adata_hvg,
    color="leiden"
)
```

### UMAP versus t-SNE

Both methods are useful for exploring cellular relationships.

However, their algorithms and optimisation objectives differ.

Do not expect the two embeddings to have identical shapes or coordinates.

---

## 13. Step 10 — Evaluating clustering results

After clustering, it is important to determine whether the resulting groups are meaningful.

A computationally generated cluster is not automatically a biologically distinct cell type.

Evaluate the results using multiple types of evidence.

### 13.1 Cluster size

Examine the number of cells in each cluster.

Seurat:

```r
table(Idents(seurat_object))
```

Scanpy:

```python
adata_hvg.obs["leiden"].value_counts()
```

Very small clusters should be investigated.

They may represent rare cell populations, technical artefacts or outliers.

### 13.2 Marker-gene expression

Marker genes help identify the molecular characteristics of each cluster.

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
    adata_hvg,
    groupby="leiden",
    method="wilcoxon"
)
```

Inspect marker-gene results before assigning biological identities.

### 13.3 Visualise marker genes

Seurat:

```r
FeaturePlot(
    seurat_object,
    features = c("EPCAM", "VIM")
)
```

Scanpy:

```python
sc.pl.umap(
    adata_hvg,
    color=["EPCAM", "VIM"]
)
```

The genes above are examples. Use markers appropriate to the tissue and biological question.

### 13.4 Check QC metrics

Seurat:

```r
FeaturePlot(
    seurat_object,
    features = c(
        "nCount_RNA",
        "nFeature_RNA",
        "percent.mt"
    )
)
```

Scanpy:

```python
sc.pl.umap(
    adata_hvg,
    color=[
        "total_counts",
        "n_genes_by_counts",
        "pct_counts_mt"
    ]
)
```

A cluster dominated by unusually high mitochondrial percentages or unusually low gene counts may require further investigation.

### 13.5 Check sample distribution

Seurat:

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    group.by = "sample"
)
```

Scanpy:

```python
sc.pl.umap(
    adata_hvg,
    color="sample"
)
```

Ask:

- Are clusters represented across multiple samples?
- Are some clusters dominated by a single sample?
- Are clusters associated with experimental conditions?
- Could batch effects explain the separation?

A sample-specific cluster is not necessarily an artefact. It may represent a real biological difference, but this requires investigation.

---

## 14. Step 11 — Comparing clustering resolutions

A useful approach is to compare several clustering resolutions.

### Seurat

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = c(0.2, 0.5, 0.8, 1.0)
)
```

Seurat stores the resulting clustering assignments as metadata columns.

Inspect the available metadata:

```r
colnames(seurat_object@meta.data)
```

Visualise one clustering result:

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    group.by = "RNA_snn_res.0.5",
    label = TRUE
)
```

The metadata column name depends on the clustering settings and Seurat version.

### Scanpy

Calculate clustering at different resolutions:

```python
for resolution in [0.2, 0.5, 0.8, 1.0]:
    key = f"leiden_{resolution}"
    sc.tl.leiden(
        adata_hvg,
        resolution=resolution,
        key_added=key
    )
```

Visualise one result:

```python
sc.pl.umap(
    adata_hvg,
    color="leiden_0.5"
)
```

### What should be compared?

| Evaluation | Question |
|---|---|
| Number of clusters | Does the resolution produce too few or too many groups? |
| Cluster size | Are some groups extremely small? |
| Marker genes | Do clusters show meaningful expression differences? |
| QC metrics | Are technical factors driving separation? |
| Sample distribution | Are groups associated with individual samples? |
| Stability | Do major populations remain recognisable across reasonable settings? |

### Important

Do not select a resolution based only on the number of clusters or the appearance of the UMAP plot.

The biological objective should guide the final choice.

---

## 15. Step 12 — Biological interpretation

Once clusters have been evaluated, researchers can begin interpreting their biological characteristics.

This process involves examining:

- Differentially expressed genes.
- Known marker genes.
- Gene-expression patterns.
- Tissue-specific knowledge.
- Sample and condition metadata.
- Published cell-type references.

### Example

Suppose a hypothetical cluster shows:

- High EPCAM expression.
- Expression of other epithelial-associated genes.
- Low expression of selected mesenchymal markers.

This may suggest an epithelial-like population.

However, a single marker is not sufficient to confirm cell identity.

Use multiple markers and supporting evidence.

### Cell type versus cell state

It is important to distinguish a cell type from a cell state.

**Cell type:** A population with a recognisable biological identity.

**Cell state:** A temporary or changing functional condition of a cell.

For example, cells belonging to the same broad cell type may show different activation, stress or differentiation states.

Clustering can separate these states depending on the dataset and resolution.

### Important

Computational clusters are not automatically equivalent to established biological cell types.

Cluster annotation requires biological validation and is the focus of the next folder.

---

## 16. Complete Seurat workflow

The following example combines the main steps into one workflow.

It assumes that:

- `seurat_object` is a QC-processed Seurat object.
- Raw RNA counts are available.
- The RNA assay is being analysed.
- The object has not already undergone these preprocessing operations.

```r
library(Seurat)

# 1. Normalisation
seurat_object <- NormalizeData(
    seurat_object,
    normalization.method = "LogNormalize",
    scale.factor = 10000
)

# 2. Highly variable genes
seurat_object <- FindVariableFeatures(
    seurat_object,
    selection.method = "vst",
    nfeatures = 2000
)

# 3. Scaling
seurat_object <- ScaleData(
    seurat_object,
    features = VariableFeatures(seurat_object)
)

# 4. PCA
seurat_object <- RunPCA(
    seurat_object,
    features = VariableFeatures(seurat_object)
)

# 5. Inspect PCA
ElbowPlot(
    seurat_object,
    ndims = 50
)

# 6. Construct neighbourhood graph
seurat_object <- FindNeighbors(
    seurat_object,
    reduction = "pca",
    dims = 1:20
)

# 7. Leiden clustering
seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5,
    algorithm = 4
)

# 8. UMAP
seurat_object <- RunUMAP(
    seurat_object,
    reduction = "pca",
    dims = 1:20,
    seed.use = 42
)

# 9. t-SNE
seurat_object <- RunTSNE(
    seurat_object,
    reduction = "pca",
    dims = 1:20,
    perplexity = 30,
    seed.use = 42
)

# 10. Visualise clusters
DimPlot(
    seurat_object,
    reduction = "umap",
    group.by = "seurat_clusters",
    label = TRUE
)

# 11. Visualise t-SNE
DimPlot(
    seurat_object,
    reduction = "tsne",
    group.by = "seurat_clusters",
    label = TRUE
)

# 12. Examine cluster sizes
table(Idents(seurat_object))

# 13. Identify cluster markers
markers <- FindAllMarkers(
    seurat_object,
    only.pos = TRUE
)

# 14. Save the processed object
saveRDS(
    seurat_object,
    file = "dimensionality_reduction_clustering_seurat.rds"
)
```

### Notes

- The first 20 PCs are illustrative. Select PCs using PCA evaluation.
- Resolution 0.5 is an example, not a universal optimum.
- `FindAllMarkers()` performs marker-gene testing; interpret the results with appropriate statistical caution.
- The workflow assumes the relevant assay and metadata are available.
- Leiden clustering requires the relevant software dependency.
- If an operation has already been completed, do not repeat it without checking the existing object.

---

## 17. Complete Scanpy workflow

The following example assumes that:

- `adata` is a QC-processed AnnData object.
- `adata.X` contains raw counts.
- Cell metadata is stored in `adata.obs`.
- The example starts with a copy to preserve the original object.

```python
import scanpy as sc

# 1. Create an analysis copy
adata_analysis = adata.copy()

# 2. Normalisation
sc.pp.normalize_total(
    adata_analysis,
    target_sum=10000
)

# 3. Log transformation
sc.pp.log1p(adata_analysis)

# 4. Highly variable genes
sc.pp.highly_variable_genes(
    adata_analysis,
    flavor="seurat",
    n_top_genes=2000
)

# 5. Create an HVG-only analysis object
adata_analysis = adata_analysis[
    :,
    adata_analysis.var["highly_variable"]
].copy()

# 6. Scaling
sc.pp.scale(
    adata_analysis,
    max_value=10
)

# 7. PCA
sc.tl.pca(
    adata_analysis,
    n_comps=50
)

# 8. Inspect PCA
sc.pl.pca_variance_ratio(
    adata_analysis,
    n_pcs=50,
    log=True
)

# 9. Construct neighbourhood graph
sc.pp.neighbors(
    adata_analysis,
    n_neighbors=15,
    n_pcs=20
)

# 10. Leiden clustering
sc.tl.leiden(
    adata_analysis,
    resolution=0.5,
    key_added="leiden"
)

# 11. UMAP
sc.tl.umap(
    adata_analysis,
    random_state=42
)

# 12. t-SNE
sc.tl.tsne(
    adata_analysis,
    use_rep="X_pca",
    perplexity=30,
    random_state=42
)

# 13. Visualise UMAP
sc.pl.umap(
    adata_analysis,
    color="leiden"
)

# 14. Visualise t-SNE
sc.pl.tsne(
    adata_analysis,
    color="leiden"
)

# 15. Examine cluster sizes
print(
    adata_analysis.obs["leiden"].value_counts()
)

# 16. Identify marker genes
sc.tl.rank_genes_groups(
    adata_analysis,
    groupby="leiden",
    method="wilcoxon"
)

# 17. Visualise marker-gene results
sc.pl.rank_genes_groups(
    adata_analysis,
    n_genes=10,
    sharey=False
)

# 18. Save the analysis object
adata_analysis.write(
    "dimensionality_reduction_clustering_scanpy.h5ad"
)
```

### Notes

- The example assumes `adata.X` contains raw counts before normalisation.
- If raw counts are stored in a separate layer, use that layer appropriately.
- The `seurat` HVG flavour expects log-transformed expression values.
- The example uses 2,000 HVGs and 20 PCs as illustrative settings.
- Leiden requires an appropriate backend and dependency.
- The exact available parameters may vary by Scanpy version.
- Marker-gene testing should be performed using suitable expression data and an appropriate statistical design.
- Preserve raw counts and important metadata for later analyses.

---

## 18. Reproducibility and record keeping

A reproducible analysis should contain enough information for another researcher to understand how the results were generated.

Record the following:

### Dataset information

- Dataset name.
- Source.
- Number of cells before analysis.
- Number of cells after QC.
- Number of genes.
- Number of samples.
- Experimental conditions.

### Preprocessing information

- Normalisation method.
- Highly variable gene selection method.
- Number of selected genes.
- Scaling method.
- Any regression or correction steps.

### Dimensionality-reduction information

- PCA method.
- Number of principal components calculated.
- Number of PCs selected.
- Reason for PC selection.

### Clustering information

- Neighbourhood graph settings.
- Distance metric.
- Clustering algorithm.
- Resolution parameter.
- Number of resulting clusters.

### Visualisation information

- UMAP parameters.
- t-SNE parameters.
- Random seed.
- Software versions.

### Example analysis record

| Step | Method | Parameter example |
|---|---|---|
| Normalisation | LogNormalize | Scale factor 10,000 |
| HVG selection | VST | 2,000 genes |
| PCA | PCA | 50 components calculated |
| PC selection | Elbow plot and evaluation | First 20 PCs |
| Neighbour graph | kNN/SNN | 15 neighbours in Scanpy |
| Clustering | Leiden | Resolution 0.5 |
| UMAP | UMAP | Random seed 42 |
| t-SNE | t-SNE | Perplexity 30 |

These values describe an example workflow, not a recommended fixed configuration for every dataset.

---

## 19. Troubleshooting

### Problem 1: PCA cannot be calculated

Possible causes:

- Scaling was not performed.
- No variable features were selected.
- Too few genes or cells are available.
- The expression matrix contains invalid values.

**Solution:**

Check the input matrix, variable features and scaling step.

### Problem 2: Too many clusters are generated

Possible causes:

- High clustering resolution.
- Very local neighbourhood structure.
- Technical variation.
- Overly fragmented graph structure.

**Solution:**

Compare reasonable resolution settings and examine marker genes, cluster sizes and sample distribution.

### Problem 3: Too few clusters are generated

Possible causes:

- Low clustering resolution.
- Broad neighbourhood connections.
- Similar expression profiles.
- Limited biological heterogeneity.

**Solution:**

Compare alternative resolutions and investigate whether meaningful subpopulations are being merged.

### Problem 4: Clusters are dominated by individual samples

Possible causes:

- Batch effects.
- Biological differences between samples.
- Sample-specific cell populations.
- Differences in sample quality.

**Solution:**

Examine sample metadata and technical factors. Do not automatically assume that all sample-specific separation is an artefact.

### Problem 5: UMAP and t-SNE show different arrangements

Possible causes:

- Different algorithms.
- Different parameter settings.
- Different optimisation objectives.
- Different random initialisation.

**Solution:**

Compare the underlying cell identities, marker genes and neighbourhood relationships rather than exact plot shapes.

### Problem 6: Marker genes do not clearly distinguish clusters

Possible causes:

- Overlapping cell states.
- Poorly selected clustering resolution.
- Limited biological variation.
- Low gene expression.
- Inadequate marker selection.

**Solution:**

Investigate additional markers and compare clusters using biological knowledge and reference datasets.

### Problem 7: Analysis is computationally slow

Possible causes:

- Large cell numbers.
- Too many genes.
- Insufficient memory.
- Expensive graph or embedding calculations.

**Solution:**

Use appropriate HVG selection, reduce unnecessary dimensions, check available resources and consider suitable large-scale analysis methods.

### Problem 8: Scanpy cannot find the Leiden backend

Possible cause:

- The required Leiden dependency is not installed.

**Solution:**

Check the Scanpy documentation and install a compatible Leiden backend in the active Python environment.

---

## 20. Practical exercise

Use a QC-processed single-cell RNA-seq dataset.

Complete the following analysis independently.

### Part A: Prepare the data

1. Load the processed dataset.
2. Check the expression matrix.
3. Examine cell and gene metadata.
4. Confirm that the data have not already undergone the preprocessing steps you intend to perform.

### Part B: Perform dimensionality reduction

1. Normalise the data if necessary.
2. Identify highly variable genes.
3. Scale the selected genes.
4. Perform PCA.
5. Generate an elbow plot.
6. Select a reasonable number of PCs.

### Part C: Construct the neighbourhood graph

1. Use the selected PCs.
2. Construct the cell-neighbourhood graph.
3. Record the number of neighbours and distance metric.

### Part D: Perform clustering

1. Apply Leiden clustering.
2. Repeat using different resolution settings.
3. Compare cluster numbers and sizes.
4. Identify whether major groups remain recognisable.

### Part E: Generate visualisations

1. Generate a UMAP plot.
2. Generate a t-SNE plot.
3. Colour cells by cluster.
4. Colour cells by sample.
5. Colour cells by experimental condition.
6. Visualise important QC metrics.

### Part F: Evaluate the results

1. Examine cluster sizes.
2. Identify marker genes.
3. Check sample distribution.
4. Investigate possible technical clusters.
5. Compare clustering resolutions.
6. Record the limitations of the analysis.

### Part G: Prepare a short report

Include:

- Dataset description.
- Preprocessing steps.
- PCA results.
- PC selection rationale.
- Neighbourhood graph parameters.
- Clustering algorithm and resolution.
- Number of clusters.
- UMAP and t-SNE plots.
- Marker-gene findings.
- Technical and biological interpretation.
- Limitations.

Do not assign cell-type identities solely from the appearance of the embedding.

---

## 21. Self-assessment questions

1. Why is dimensionality reduction important in single-cell RNA-seq?
2. What is the purpose of highly variable gene selection?
3. Why is scaling performed before PCA in common workflows?
4. What does a principal component represent?
5. How can an elbow plot help select PCs?
6. What is a cell-neighbourhood graph?
7. What is the difference between a node and an edge?
8. What is the purpose of Leiden clustering?
9. How does clustering resolution affect the number of clusters?
10. What is the difference between clustering and UMAP?
11. What is the difference between UMAP and t-SNE?
12. Why should marker genes be examined after clustering?
13. How can sample metadata help identify batch effects?
14. Why should cluster size be examined?
15. Why is a visually separated cluster not automatically a distinct cell type?
16. What information should be recorded for reproducibility?
17. Why should raw counts be preserved?
18. Why should biological variables not be removed automatically during regression?

---

## 22. Key points to remember

- Dimensionality reduction simplifies high-dimensional expression data.
- Highly variable genes are commonly selected before PCA.
- PCA captures major directions of variation.
- The number of PCs used downstream should be justified.
- Neighbourhood graphs represent relationships between cells.
- Leiden and Louvain identify graph communities.
- Resolution influences clustering granularity.
- UMAP and t-SNE are visualisation techniques, not clustering algorithms.
- Cluster evaluation requires marker genes, QC metrics and sample information.
- Computational clusters are not automatically biological cell types.
- Different parameter settings can change the results.
- Recording software versions and parameters supports reproducibility.
- Biological interpretation requires supporting evidence.

---

## 23. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.
   https://doi.org/10.15252/msb.20188746

2. Stuart T et al. (2019). Comprehensive Integration of Single-Cell Data. *Cell*.
   https://doi.org/10.1016/j.cell.2019.05.031

3. Traag VA, Waltman L, van Eck NJ. (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports*.
   https://doi.org/10.1038/s41598-019-41695-z

4. McInnes L, Healy J, Melville J. (2018). UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction.
   https://arxiv.org/abs/1802.03426

5. van der Maaten L, Hinton G. (2008). Visualizing Data using t-SNE. *Journal of Machine Learning Research*.
   https://www.jmlr.org/papers/v9/vandermaaten08a.html

6. Seurat documentation.
   https://satijalab.org/seurat/

7. Scanpy documentation.
   https://scanpy.readthedocs.io/en/stable/

8. Bioconductor documentation.
   https://bioconductor.org/
