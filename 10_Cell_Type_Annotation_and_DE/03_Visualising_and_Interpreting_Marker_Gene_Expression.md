
# 03. Visualising and Interpreting Marker Gene Expression

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why marker-gene visualisation is necessary after differential-expression analysis.
- Understand how to interpret FeaturePlots, ViolinPlots, DotPlots and Heatmaps.
- Visualise marker genes using Seurat.
- Visualise marker genes using Scanpy.
- Compare marker expression across clusters.
- Identify cluster-specific and broadly expressed genes.
- Recognise weak, overlapping and misleading marker patterns.
- Understand the limitations of visualisation in single-cell RNA-seq.

---

## 2. Introduction

Differential-expression analysis produces a list of genes that show differences between clusters.

However, a statistical table does not always reveal the complete expression pattern of a gene.

For example, a gene may have a significant adjusted p-value but:

- Be expressed in several clusters.
- Be detected in only a small number of cells.
- Have a very small expression difference.
- Show considerable variation within a cluster.
- Be associated with a technical artefact.

Visualisation allows researchers to examine these patterns directly.

The main purpose is to determine whether candidate marker genes show expression patterns that support the proposed biological identity of a cluster.

### Typical workflow

```text
Cluster marker analysis
          |
          v
Select candidate marker genes
          |
          v
Visualise gene expression
          |
          v
Compare expression across clusters
          |
          v
Evaluate marker specificity
          |
          v
Identify consistent marker combinations
          |
          v
Prepare evidence for cell-type annotation
```

---

## 3. Why visualise marker genes?

Visualisation helps answer several biological questions.

| Question | What to examine |
|---|---|
| Is a gene expressed in a particular cluster? | FeaturePlot |
| How is expression distributed across clusters? | ViolinPlot |
| What proportion of cells express a gene? | DotPlot |
| Which genes distinguish several clusters? | Heatmap |
| Are multiple markers expressed in the same population? | FeaturePlot and DotPlot |
| Is expression restricted or widespread? | All relevant plots |

No single plot provides all the information required for reliable cell-type annotation.

Using multiple visualisation methods gives a more complete understanding.

---

## 4. Feature plots

### 4.1 What is a FeaturePlot?

A FeaturePlot displays the expression of a selected gene on a low-dimensional embedding, such as UMAP.

Each point represents a cell.

The colour intensity represents the expression level of the selected gene according to the plotting scale.

Feature plots help researchers identify the location of gene-expressing cells within the embedding.

### Example

Suppose a dataset contains three clusters:

```text
Cluster 0: Epithelial-like cells
Cluster 1: Fibroblast-like cells
Cluster 2: Endothelial-like cells
```

Researchers may visualise:

- EPCAM for epithelial-associated expression.
- COL1A1 for fibroblast-associated expression.
- PECAM1 for endothelial-associated expression.

These are illustrative marker examples.

### 4.2 FeaturePlot using Seurat

```r
FeaturePlot(
    seurat_object,
    features = "EPCAM"
)
```

Visualise multiple genes:

```r
FeaturePlot(
    seurat_object,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1"
    )
)
```

Change the number of columns:

```r
FeaturePlot(
    seurat_object,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1"
    ),
    ncol = 3
)
```

### 4.3 FeaturePlot using Scanpy

```python
sc.pl.umap(
    adata,
    color="EPCAM"
)
```

Visualise multiple genes:

```python
sc.pl.umap(
    adata,
    color=[
        "EPCAM",
        "COL1A1",
        "PECAM1"
    ]
)
```

### 4.4 Interpreting FeaturePlots

Look for:

1. The cluster in which expression is strongest.
2. Whether expression is restricted to one population.
3. Whether other clusters also express the gene.
4. Whether expression is scattered across the embedding.
5. Whether only a small number of cells express the gene.

### Important

A FeaturePlot shows the spatial arrangement of cells in a computational embedding.

It does not show the actual anatomical location of cells in the original tissue.

UMAP distances and cluster positions should not automatically be interpreted as physical distances or developmental relationships.

---

## 5. Violin plots

### 5.1 What is a ViolinPlot?

A violin plot displays the distribution of gene expression across groups.

In single-cell RNA-seq, it helps compare expression levels between clusters.

It can reveal:

- Differences in expression distributions.
- Variation within clusters.
- Populations with many zero-expression cells.
- Whether a gene is expressed broadly or in a restricted subset.

### 5.2 ViolinPlot using Seurat

```r
VlnPlot(
    seurat_object,
    features = "EPCAM",
    group.by = "seurat_clusters"
)
```

Visualise several genes:

```r
VlnPlot(
    seurat_object,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1"
    ),
    group.by = "seurat_clusters",
    ncol = 3
)
```

### 5.3 ViolinPlot using Scanpy

```python
sc.pl.violin(
    adata,
    keys="EPCAM",
    groupby="leiden"
)
```

Multiple genes:

```python
sc.pl.violin(
    adata,
    keys=[
        "EPCAM",
        "COL1A1",
        "PECAM1"
    ],
    groupby="leiden"
)
```

### 5.4 Interpreting ViolinPlots

Consider the following:

- Which cluster has the highest expression?
- Is expression present in most cells or only a small subset?
- Are there many cells with zero expression?
- Does the gene show a clear difference between clusters?
- Is expression similar across several populations?

### Important

Violin plots commonly display transformed or normalised expression values rather than raw read counts.

Check the assay, layer or data slot used for plotting before comparing numerical values.

---

## 6. Dot plots

### 6.1 What is a DotPlot?

A DotPlot summarises gene expression across multiple clusters.

It usually displays two types of information:

1. Dot size represents the proportion of cells expressing a gene.
2. Dot colour represents the average expression level.

Dot plots are particularly useful when comparing several candidate marker genes simultaneously.

### Example

Consider a hypothetical dataset:

| Gene | Cluster 0 | Cluster 1 | Cluster 2 |
|---|---|---|---|
| EPCAM | High | Low | Low |
| COL1A1 | Low | High | Low |
| PECAM1 | Low | Low | High |

A dot plot can make these patterns easier to compare.

### 6.2 DotPlot using Seurat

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
    ),
    group.by = "seurat_clusters"
) + RotatedAxis()
```

### 6.3 DotPlot using Scanpy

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

### 6.4 Interpreting DotPlots

Examine:

- Dot size.
- Dot colour.
- Differences between clusters.
- Groups with similar expression profiles.
- Genes expressed across multiple populations.

A large, strongly coloured dot may indicate that a high proportion of cells express the gene and that its average expression is relatively high under the plotting scale.

### Important

The precise meaning of dot colour and dot size depends on the plotting function and its settings.

For example, Seurat commonly uses scaled average expression for colour, while Scanpy provides options to control expression scaling and dot-size representation.

Always check the plotting documentation and legend.

---

## 7. Heatmaps

### 7.1 What is a heatmap?

A heatmap represents gene-expression values using a colour scale.

Rows commonly represent genes, while columns represent cells or groups of cells.

Heatmaps are useful for examining several genes together.

They help identify:

- Cluster-associated expression patterns.
- Groups of genes with similar expression.
- Differences between cell populations.
- Potentially related cell populations.

### 7.2 Heatmap using Seurat

First identify a set of marker genes.

```r
top_genes <- c(
    "EPCAM",
    "KRT8",
    "COL1A1",
    "DCN",
    "PECAM1",
    "VWF"
)
```

Generate the heatmap:

```r
DoHeatmap(
    seurat_object,
    features = top_genes,
    group.by = "seurat_clusters"
)
```

### 7.3 Heatmap using Scanpy

```python
sc.pl.heatmap(
    adata,
    var_names=[
        "EPCAM",
        "KRT8",
        "COL1A1",
        "DCN",
        "PECAM1",
        "VWF"
    ],
    groupby="leiden",
    standard_scale="var"
)
```

### 7.4 Group-level heatmaps

For large datasets, plotting every cell may produce a very large and difficult-to-read figure.

Consider summarising expression by cluster or using a representative subset of cells.

Scanpy can generate a matrixplot:

```python
sc.pl.matrixplot(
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

### 7.5 Interpreting heatmaps

Check:

- Which genes are highly expressed in each cluster?
- Do multiple genes show similar patterns?
- Are some genes expressed across many clusters?
- Are there clusters with similar marker profiles?

### Important

Heatmaps often display scaled expression values.

A high value after scaling does not necessarily mean that a gene has higher absolute expression than another gene.

Interpret colours according to the scale and transformation used.

---

## 8. Comparing the four visualisation methods

| Feature | FeaturePlot | ViolinPlot | DotPlot | Heatmap |
|---|---|---|---|---|
| Main purpose | Locate expression on embedding | Compare distributions | Summarise expression and detection | Compare many genes |
| Shows individual cells | Yes | Distribution of cells | Summarised | Often yes, or grouped |
| Shows proportion expressing | Not directly | Indirectly | Yes | Not usually |
| Shows expression distribution | Limited | Yes | No | Depends on design |
| Best use | Spatial pattern in embedding | Expression variation | Marker comparison | Multi-gene patterns |

### Which plot should you use?

- Use FeaturePlots to see where a gene is expressed.
- Use ViolinPlots to compare expression distributions.
- Use DotPlots to compare many genes across clusters.
- Use Heatmaps to examine broader expression patterns.

For cell-type annotation, DotPlots are often particularly useful because they allow several candidate markers to be examined together.

---

## 9. Recognising different marker-expression patterns

Not every gene has a clear cluster-specific expression pattern.

Several patterns may occur.

### 9.1 Cluster-specific expression

A gene is strongly expressed in one cluster and weakly expressed in others.

This may support its use as a marker.

### 9.2 Broad expression

A gene is expressed across several clusters.

It may represent a general cellular function rather than a specific cell identity.

### 9.3 Subpopulation-restricted expression

Only a subset of cells within a cluster expresses the gene.

Possible explanations include:

- Different cell states.
- Cellular activation.
- Developmental heterogeneity.
- Technical variation.

### 9.4 Overlapping expression

Two or more clusters express similar marker genes.

Possible explanations include:

- Related cell types.
- Shared biological functions.
- Closely related developmental states.
- Insufficient clustering resolution.

### 9.5 Weak expression

A gene may show low expression throughout the dataset.

Possible reasons include:

- Low transcript abundance.
- Dropout.
- Low sequencing depth.
- Biological restriction to a small population.

A weak signal should not automatically be interpreted as absence of biological expression.

---

## 10. Using multiple marker genes together

Reliable cell-type annotation should not depend on a single gene.

Instead, researchers examine combinations of markers.

For example:

| Candidate population | Example marker combination |
|---|---|
| Epithelial cells | EPCAM, KRT8, KRT18 |
| Fibroblast-like cells | COL1A1, COL1A2, DCN |
| Endothelial cells | PECAM1, VWF, EMCN |
| T cells | CD3D, CD3E, TRAC |
| B cells | CD79A, MS4A1, CD74 |
| Macrophage-like cells | LST1, TYROBP, FCER1G |

These are examples of commonly used markers. Their suitability depends on tissue, species, developmental stage and experimental context.

### Why use marker combinations?

A single gene may be expressed in multiple populations.

A combination of independently informative genes provides stronger evidence for a candidate identity.

For example:

```text
COL1A1 alone
       |
       v
May indicate extracellular matrix production

COL1A1 + COL1A2 + DCN
       |
       v
Provides stronger support for a fibroblast-like identity
```

Marker combinations should still be checked against the relevant tissue and biological literature.

---

## 11. Common interpretation mistakes

### Mistake 1: Assuming the brightest cluster is the only expressing cluster

A gene may be expressed in other clusters at lower levels.

**Better approach:** Compare all clusters and examine the expression distribution.

### Mistake 2: Treating a significant gene as a definitive cell-type marker

Statistical significance does not prove cell-type specificity.

**Better approach:** Examine effect size, expression percentage and biological relevance.

### Mistake 3: Interpreting UMAP positions as anatomical locations

UMAP is a dimensionality-reduction visualisation.

**Better approach:** Use tissue imaging or spatial transcriptomics when anatomical localisation is required.

### Mistake 4: Comparing colour intensities without checking scales

Different plots may use different normalisation or colour scales.

**Better approach:** Check the legend, assay and transformation.

### Mistake 5: Using too many genes in one figure

Large heatmaps and crowded dot plots can become difficult to interpret.

**Better approach:** Select informative genes and create focused figures.

### Mistake 6: Using only one marker gene

A single marker may be shared by several cell populations.

**Better approach:** Use a panel of complementary markers.

---

## 12. Practical workflow: Seurat

The following workflow assumes that:

- The dataset has undergone quality control.
- Normalisation has been performed.
- Clustering has been completed.
- The object contains a UMAP embedding.
- The selected marker genes are present in the dataset.

### Step 1: Check the cluster identities

```r
table(Idents(seurat_object))
```

### Step 2: Identify candidate markers

```r
markers <- FindAllMarkers(
    seurat_object,
    only.pos = TRUE
)
```

### Step 3: Select significant markers

```r
significant_markers <- subset(
    markers,
    p_val_adj < 0.05
)
```

### Step 4: Select the top markers for each cluster

```r
library(dplyr)

top_markers <- significant_markers %>%
    group_by(cluster) %>%
    slice_min(
        order_by = p_val_adj,
        n = 5
    )
```

### Step 5: Create a DotPlot

```r
DotPlot(
    seurat_object,
    features = unique(top_markers$gene)
) + RotatedAxis()
```

### Step 6: Create FeaturePlots

```r
FeaturePlot(
    seurat_object,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1"
    )
)
```

### Step 7: Create ViolinPlots

```r
VlnPlot(
    seurat_object,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1"
    ),
    group.by = "seurat_clusters"
)
```

### Step 8: Create a Heatmap

```r
DoHeatmap(
    seurat_object,
    features = unique(top_markers$gene)
)
```

### Step 9: Interpret the results

Record:

- Genes enriched in each cluster.
- Percentage of cells expressing each gene.
- Whether expression is restricted or widespread.
- Whether the marker combination supports a biological identity.

---

## 13. Practical workflow: Scanpy

This workflow assumes that the AnnData object has undergone quality control, normalisation, clustering and UMAP generation.

### Step 1: Check cluster identities

```python
adata.obs["leiden"].value_counts()
```

### Step 2: Identify marker genes

```python
sc.tl.rank_genes_groups(
    adata,
    groupby="leiden",
    method="wilcoxon"
)
```

### Step 3: Extract marker results

```python
markers = sc.get.rank_genes_groups_df(
    adata,
    group=None
)
```

### Step 4: Filter significant genes

```python
significant_markers = markers[
    markers["pvals_adj"] < 0.05
]
```

### Step 5: Select genes for visualisation

```python
selected_genes = [
    "EPCAM",
    "COL1A1",
    "PECAM1"
]
```

### Step 6: Generate a FeaturePlot

```python
sc.pl.umap(
    adata,
    color=selected_genes
)
```

### Step 7: Generate a ViolinPlot

```python
sc.pl.violin(
    adata,
    keys=selected_genes,
    groupby="leiden"
)
```

### Step 8: Generate a DotPlot

```python
sc.pl.dotplot(
    adata,
    var_names=selected_genes,
    groupby="leiden"
)
```

### Step 9: Generate a Heatmap

```python
sc.pl.heatmap(
    adata,
    var_names=selected_genes,
    groupby="leiden",
    standard_scale="var"
)
```

### Step 10: Interpret the results

Compare the expression patterns across clusters and identify combinations that support candidate cell identities.

---

## 14. Preparing figures for reporting

When preparing figures for a scientific report or presentation, ensure that each plot communicates a clear biological question.

### Recommended figure organisation

**Figure A — UMAP cluster distribution**

Shows the overall organisation of the cell populations.

**Figure B — FeaturePlots**

Shows the expression location of selected marker genes.

**Figure C — ViolinPlots**

Compares the expression distribution across clusters.

**Figure D — DotPlot**

Summarises the expression of multiple candidate markers.

**Figure E — Heatmap**

Shows the overall marker-expression patterns across clusters.

### Figure interpretation checklist

- [ ] Cluster labels are clear.
- [ ] Gene names are correct.
- [ ] Legends are included.
- [ ] Colour scales are explained.
- [ ] Axes are labelled where appropriate.
- [ ] The normalisation or scaling method is documented.
- [ ] The figure supports the biological interpretation.
- [ ] The figure does not imply stronger evidence than the data provide.

---

## 15. Practical exercise

Use the same clustered single-cell dataset from the previous chapter.

### Exercise 1: Select candidate genes

Choose at least three candidate marker genes for each cluster using the differential-expression results.

### Exercise 2: Generate FeaturePlots

Visualise the selected genes on the UMAP embedding.

Record which clusters show the strongest expression.

### Exercise 3: Generate ViolinPlots

Compare expression distributions across clusters.

Determine whether expression is broad or restricted.

### Exercise 4: Generate a DotPlot

Compare the selected markers across all clusters.

Examine both dot size and colour.

### Exercise 5: Generate a Heatmap

Visualise a selected marker panel.

Look for groups of genes with similar expression patterns.

### Exercise 6: Interpret the results

Prepare a table:

| Cluster | Candidate markers | Expression pattern | Interpretation |
|---|---|---|---|
| Cluster 0 | Actual genes | Actual observation | Candidate identity |
| Cluster 1 | Actual genes | Actual observation | Candidate identity |
| Cluster 2 | Actual genes | Actual observation | Candidate identity |

Use actual results from your dataset.

Do not assign a cell type based only on the example markers in this chapter.

---

## 16. Self-assessment questions

1. Why is visualisation important after differential-expression analysis?
2. What information does a FeaturePlot provide?
3. What does each point represent in a FeaturePlot?
4. What is the main purpose of a ViolinPlot?
5. What do dot size and dot colour represent in a typical DotPlot?
6. What information can be obtained from a heatmap?
7. Why should expression scales be checked before comparing plots?
8. What does broad marker expression suggest?
9. Why might only a subset of cells express a marker?
10. Why are marker combinations more reliable than a single marker?
11. Does a UMAP position represent the anatomical location of a cell?
12. Why can a statistically significant gene be a poor cell-type marker?
13. Which Seurat function creates a FeaturePlot?
14. Which Scanpy function creates a DotPlot?
15. Why should visualisation settings be documented in a scientific report?

---

## 17. Key points to remember

- Visualisation helps validate candidate marker genes.
- FeaturePlots show gene expression on a low-dimensional embedding.
- ViolinPlots show expression distributions across groups.
- DotPlots summarise expression level and the proportion of expressing cells.
- Heatmaps reveal patterns across multiple genes and clusters.
- Marker specificity should be evaluated across all clusters.
- Marker combinations provide stronger evidence than individual genes.
- UMAP positions are computational coordinates, not anatomical locations.
- Normalisation and scaling influence how expression should be interpreted.
- Seurat and Scanpy provide several complementary visualisation tools.
- Figures should support, not replace, biological interpretation.

---

## 18. References and further reading

1. Seurat documentation — FeaturePlot:
   https://satijalab.org/seurat/reference/featureplot

2. Seurat documentation — VlnPlot:
   https://satijalab.org/seurat/reference/vlnplot

3. Seurat documentation — DotPlot:
   https://satijalab.org/seurat/reference/dotplot

4. Seurat documentation — DoHeatmap:
   https://satijalab.org/seurat/reference/doheatmap

5. Scanpy documentation — UMAP:
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.pl.umap.html

6. Scanpy documentation — Violin plot:
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.pl.violin.html

7. Scanpy documentation — Dot plot:
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.pl.dotplot.html

8. Scanpy documentation — Heatmap:
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.pl.heatmap.html

9. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.
   https://doi.org/10.15252/msb.20188746
