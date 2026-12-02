
# 04. Manual Cell Type Annotation Using Marker Genes

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain manual cell-type annotation in single-cell RNA-seq.
- Understand how marker genes support cell identity assignments.
- Use multiple sources of biological evidence for annotation.
- Assign preliminary cell-type labels to clusters.
- Distinguish cell types, subtypes and cell states.
- Annotate clusters using Seurat and Scanpy.
- Record annotation confidence and supporting evidence.
- Recognise ambiguous clusters and avoid over-annotation.
- Understand how to revise annotations when new evidence becomes available.

---

## 2. Introduction

After clustering, identifying marker genes and visualising their expression, the next step is to assign biological identities to the clusters.

This process is called **cell-type annotation**.

In manual annotation, researchers examine the expression of known marker genes and compare the observed expression patterns with established biological knowledge.

For example:

| Cluster | Example marker genes | Candidate identity |
|---|---|---|
| Cluster 0 | EPCAM, KRT8, KRT18 | Epithelial cells |
| Cluster 1 | COL1A1, COL1A2, DCN | Fibroblasts |
| Cluster 2 | PECAM1, VWF, EMCN | Endothelial cells |
| Cluster 3 | CD3D, CD3E, TRAC | T cells |

These are illustrative examples. Actual cell identities depend on tissue, species, developmental stage and experimental context.

### Why is manual annotation important?

Clustering identifies groups of transcriptionally similar cells, but it does not automatically tell us what those cells represent biologically.

Manual annotation connects computational results with biological knowledge.

It helps researchers:

- Identify major cell populations.
- Understand tissue composition.
- Recognise specialised cell populations.
- Investigate cellular heterogeneity.
- Prepare annotated datasets for downstream analysis.

### Typical workflow

```text
Clustered single-cell dataset
          |
          v
Identify cluster marker genes
          |
          v
Visualise marker expression
          |
          v
Compare with known biological markers
          |
          v
Evaluate multiple sources of evidence
          |
          v
Assign candidate cell-type labels
          |
          v
Record annotation confidence
          |
          v
Validate and refine annotations
```

---

## 3. What is manual cell-type annotation?

Manual annotation is the process of assigning cell identities to computational clusters based on biological interpretation.

Researchers typically consider:

1. Differentially expressed genes.
2. Known cell-type marker genes.
3. Expression patterns across clusters.
4. Tissue-specific biological knowledge.
5. Published literature.
6. Reference datasets.
7. Experimental evidence, when available.

### Example

Suppose differential-expression analysis identifies the following genes:

```text
Cluster 0:
EPCAM
KRT8
KRT18
KRT19
```

These genes are associated with epithelial populations.

The researcher can therefore assign a preliminary label:

```text
Cluster 0 → Epithelial cells
```

However, the label should be supported by the complete expression profile rather than one gene alone.

---

## 4. Understanding cell-type marker genes

Marker genes provide evidence about cellular identity.

Different cell populations express characteristic combinations of genes.

### 4.1 Epithelial cells

Common examples:

- EPCAM
- KRT8
- KRT18
- KRT19

These genes can support an epithelial identity.

### 4.2 Fibroblasts

Common examples:

- COL1A1
- COL1A2
- DCN
- LUM
- COL3A1

These genes are associated with extracellular matrix production and fibroblast-like populations.

### 4.3 Endothelial cells

Common examples:

- PECAM1
- VWF
- EMCN
- KDR
- CDH5

These genes can support an endothelial identity.

### 4.4 T cells

Common examples:

- CD3D
- CD3E
- TRAC
- TRBC1

These genes are associated with T-cell populations.

### 4.5 B cells

Common examples:

- CD79A
- MS4A1
- CD74
- CD79B

These genes can support a B-cell identity.

### 4.6 Macrophages and monocytes

Common examples:

- LST1
- TYROBP
- FCER1G
- CTSS
- LYZ

These genes can support myeloid or macrophage-like identities, depending on the tissue and additional evidence.

### Important

Marker genes are not universally specific.

A marker may be expressed by multiple cell populations, and some markers may be absent because of low sequencing depth or biological variation.

Use combinations of markers and relevant tissue-specific references.

---

## 5. A systematic approach to manual annotation

Manual annotation should follow a consistent process rather than assigning cell labels based on intuition.

### Step 1: Examine cluster marker genes

Start with the differential-expression results.

Identify the strongest candidate markers for each cluster.

Consider:

- Adjusted p-values.
- Log fold changes.
- Percentage of cells expressing each gene.
- Biological relevance.

### Step 2: Examine expression patterns

Use:

- FeaturePlots.
- ViolinPlots.
- DotPlots.
- Heatmaps.

Check whether candidate markers are enriched in the expected clusters.

### Step 3: Compare with known markers

Compare the observed genes with established cell-type marker panels.

Useful resources include:

- CellMarker.
- PanglaoDB.
- Human Protein Atlas.
- Published tissue-specific single-cell studies.

### Step 4: Examine the complete expression profile

Do not rely on one marker.

Look for several genes that support the same biological identity.

For example:

```text
COL1A1
COL1A2
DCN
LUM
COL3A1
```

A coordinated expression pattern across several genes may provide stronger evidence for a fibroblast-like population.

### Step 5: Consider tissue context

The expected cell populations depend on the tissue being studied.

For example, a reproductive tissue dataset may contain:

- Epithelial populations.
- Stromal or fibroblast populations.
- Endothelial populations.
- Immune populations.
- Smooth muscle populations.
- Tissue-specific specialised populations.

A marker panel developed for blood may not be appropriate for a reproductive tissue.

### Step 6: Assign a preliminary label

Assign the most appropriate cell identity supported by the available evidence.

Avoid assigning a highly specific subtype when the evidence supports only a broad cell category.

### Step 7: Record confidence

Document whether the annotation is strong, moderate or uncertain.

### Step 8: Review ambiguous clusters

Investigate clusters that do not show a clear marker profile.

Do not force an identity when evidence is insufficient.

---

## 6. Choosing the appropriate annotation level

Cell-type annotation can be performed at different levels of biological detail.

### Level 1: Broad cell classes

Examples:

- Epithelial cells.
- Stromal cells.
- Endothelial cells.
- Immune cells.

### Level 2: Cell types

Examples:

- Fibroblasts.
- T cells.
- B cells.
- Macrophages.

### Level 3: Subtypes

Examples:

- Cytotoxic T cells.
- Regulatory T cells.
- Inflammatory macrophages.
- Vascular endothelial cells.

### Level 4: Cell states

Examples:

- Activated T cells.
- Proliferating cells.
- Interferon-responsive cells.
- Stress-associated cells.

### Important distinction

A cell type and a cell state are not necessarily the same thing.

A cell type describes cellular identity.

A cell state describes a biological condition or functional programme that a cell may enter.

For example, a fibroblast can show an activated state while retaining its fibroblast identity.

Do not assign a cell-state label as though it were a separate cell type without supporting evidence.

---

## 7. Creating an annotation evidence table

An evidence table makes manual annotation transparent and reproducible.

### Recommended format

| Cluster | Candidate markers | Proposed identity | Confidence | Supporting evidence |
|---|---|---|---|---|
| 0 | Actual genes | Epithelial cells | High | Multiple epithelial markers |
| 1 | Actual genes | Fibroblasts | High | Extracellular matrix marker panel |
| 2 | Actual genes | Endothelial cells | High | Endothelial marker panel |
| 3 | Actual genes | Unresolved immune population | Low | Incomplete marker evidence |

The table above is a template, not an experimental result.

### What should be recorded?

For each cluster, document:

- Cluster identifier.
- Top marker genes.
- Expression evidence.
- Candidate cell type.
- Supporting literature or database.
- Confidence level.
- Alternative interpretations.
- Reason for uncertainty.

This documentation helps prevent arbitrary or unsupported labels.

---

## 8. Confidence levels in manual annotation

Not all cluster annotations have the same level of certainty.

A simple confidence system can be used.

### High confidence

Use when:

- Several established markers support the same identity.
- Markers show the expected expression pattern.
- The tissue context supports the interpretation.
- Alternative identities are less plausible.

### Moderate confidence

Use when:

- Some markers support the proposed identity.
- Expression is partly overlapping.
- The cluster may represent a related subtype.
- Additional validation would be useful.

### Low confidence

Use when:

- Marker genes are weak or ambiguous.
- Several possible identities remain.
- The cluster contains mixed expression patterns.
- The biological interpretation is uncertain.

### Unresolved

Use when the available evidence is insufficient to assign a reliable identity.

It is scientifically acceptable to leave a cluster unresolved.

### Example annotation labels

```text
Cluster 0 → Epithelial cells (High)
Cluster 1 → Fibroblasts (High)
Cluster 2 → Endothelial cells (Moderate)
Cluster 3 → Unresolved (Low)
```

These are illustrative labels.

---

## 9. Manual annotation using Seurat

Seurat stores cluster information in the metadata of the Seurat object.

Once candidate identities have been established, researchers can add annotation labels to the metadata.

### Step 1: Check the cluster identities

```r
table(Idents(seurat_object))
```

### Step 2: Examine the metadata

```r
head(seurat_object@meta.data)
```

Check the cluster column:

```r
table(seurat_object$seurat_clusters)
```

### Step 3: Create a cluster-to-cell-type mapping

The following is an illustrative mapping. Replace the cluster numbers and labels with identities supported by your own analysis.

```r
cluster_annotations <- c(
    "0" = "Epithelial cells",
    "1" = "Fibroblasts",
    "2" = "Endothelial cells",
    "3" = "Immune cells"
)
```

### Step 4: Add annotations to metadata

```r
seurat_object$cell_type <- unname(
    cluster_annotations[
        as.character(seurat_object$seurat_clusters)
    ]
)
```

### Step 5: Check the annotations

```r
table(seurat_object$cell_type)
```

### Step 6: Visualise annotated clusters

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    group.by = "cell_type",
    label = TRUE
)
```

### Step 7: Save the annotated object

```r
saveRDS(
    seurat_object,
    file = "annotated_seurat_object.rds"
)
```

### Important

The mapping above assumes that cluster identifiers are correctly represented in the `seurat_clusters` metadata column.

If your active identities or cluster metadata use another column, adapt the code accordingly.

Never copy example cluster assignments into a real analysis without checking the marker evidence.

---

## 10. Manual annotation using Scanpy

Scanpy stores cell metadata in `adata.obs`.

A new column can be created to store the assigned cell-type labels.

### Step 1: Examine cluster identities

```python
adata.obs["leiden"].value_counts()
```

### Step 2: Create a cluster-to-cell-type mapping

This is an illustrative example.

```python
cluster_annotations = {
    "0": "Epithelial cells",
    "1": "Fibroblasts",
    "2": "Endothelial cells",
    "3": "Immune cells"
}
```

### Step 3: Add cell-type labels

```python
adata.obs["cell_type"] = (
    adata.obs["leiden"]
    .astype(str)
    .map(cluster_annotations)
)
```

### Step 4: Check the annotations

```python
adata.obs["cell_type"].value_counts()
```

Check for missing assignments:

```python
adata.obs["cell_type"].isna().sum()
```

Missing values may indicate clusters that were not included in the mapping.

### Step 5: Visualise annotated clusters

```python
sc.pl.umap(
    adata,
    color="cell_type"
)
```

### Step 6: Save the annotated dataset

```python
adata.write("annotated_single_cell_data.h5ad")
```

### Important

Use the actual clustering column in your dataset. If you used a different Leiden or Louvain result, replace `"leiden"` accordingly.

---

## 11. Handling ambiguous clusters

Some clusters cannot be confidently identified using known markers.

This can happen because:

- The cluster contains a rare cell population.
- Marker genes are weakly expressed.
- The cell type is poorly represented in reference databases.
- Two related populations share similar expression profiles.
- The dataset contains transitional cell states.
- The cluster is affected by technical artefacts.

### Recommended approach

1. Review the top marker genes.
2. Examine the full expression profile.
3. Check whether several markers support one identity.
4. Compare with tissue-specific literature.
5. Examine related clusters.
6. Review QC and doublet information.
7. Consider whether the cluster represents a cell state rather than a distinct cell type.
8. Keep the annotation broad or unresolved if evidence remains insufficient.

### Example

Suppose a cluster expresses:

```text
COL1A1
COL1A2
DCN
LUM
ACTA2
TAGLN
```

This pattern could indicate a stromal population with contractile or smooth-muscle-associated features.

However, the precise identity requires further investigation.

Do not automatically label the cluster as smooth muscle cells based on ACTA2 alone.

---

## 12. Recognising mixed populations and possible doublets

Some clusters may show markers associated with two distinct cell populations.

For example:

```text
EPCAM
KRT8
KRT18
PTPRC
CD3D
```

This combination may require investigation.

Possible explanations include:

- Doublets.
- Ambient RNA contamination.
- A mixed or transitional biological population.
- Incorrect clustering.
- Technical artefacts.

### What should you check?

- Doublet scores.
- QC metrics.
- Expression of multiple lineage markers in the same cells.
- Whether the signal is driven by a small subset.
- Whether the cluster separates after further analysis.

A mixed marker profile is not sufficient evidence of a new biological cell type.

---

## 13. Annotation in developmental and reproductive tissues

Cell-type annotation requires particular care when studying developing tissues.

Cell identities and gene-expression patterns can change during development.

A population may express markers associated with more than one developmental stage or lineage.

For example, reproductive and developmental datasets may contain:

- Epithelial populations.
- Stromal or fibroblast populations.
- Endothelial populations.
- Immune populations.
- Smooth muscle populations.
- Germ-cell populations.
- Trophoblast populations in relevant placental or embryo-associated datasets.

### Important considerations

- Identify the species.
- Record the developmental stage.
- Consider the tissue and anatomical region.
- Use stage-appropriate marker references.
- Distinguish cell identity from developmental state.
- Avoid assuming that adult tissue markers apply unchanged to embryonic populations.

A marker panel should always be interpreted within its biological context.

---

## 14. Common annotation mistakes

### Mistake 1: Assigning identity based on one gene

One marker may be expressed in multiple populations.

**Better approach:** Use a combination of markers.

### Mistake 2: Treating every cluster as a different cell type

Clustering can separate related cells because of differences in activation, cell cycle or other expression programmes.

**Better approach:** Determine whether clusters represent distinct cell types, subtypes or states.

### Mistake 3: Assigning overly specific labels

A cluster may support a broad identity but not a specialised subtype.

**Better approach:** Use the most specific label supported by the evidence.

### Mistake 4: Ignoring tissue context

Markers can vary between tissues and species.

**Better approach:** Use tissue-specific references and literature.

### Mistake 5: Forcing an identity for every cluster

Some clusters remain ambiguous.

**Better approach:** Use an unresolved or unclassified label when necessary.

### Mistake 6: Ignoring technical artefacts

Doublets and ambient RNA can create misleading marker combinations.

**Better approach:** Review QC and contamination results.

### Mistake 7: Treating cell states as separate cell types

Activated or proliferating cells may retain the identity of their original cell population.

**Better approach:** Annotate identity and state separately where appropriate.

---

## 15. Practical exercise

Use the clustered single-cell dataset and marker results from the previous chapters.

### Part A: Review marker genes

For each cluster:

1. Identify the top marker genes.
2. Examine adjusted p-values and fold changes.
3. Review the percentage of cells expressing each marker.

### Part B: Visualise marker expression

Generate:

- FeaturePlots.
- ViolinPlots.
- DotPlots.
- Heatmaps.

### Part C: Compare with biological references

Search relevant marker databases and published studies.

Record the supporting references.

### Part D: Assign preliminary identities

Prepare an annotation table.

| Cluster | Marker genes | Candidate cell identity | Confidence |
|---|---|---|---|
| 0 | Actual genes | Candidate identity | High/Moderate/Low |
| 1 | Actual genes | Candidate identity | High/Moderate/Low |
| 2 | Actual genes | Candidate identity | High/Moderate/Low |

### Part E: Add annotations to the dataset

Use the Seurat or Scanpy workflow to add a `cell_type` metadata column.

### Part F: Visualise the final annotations

Generate a UMAP plot coloured by the assigned cell-type labels.

### Part G: Review uncertain clusters

Record any clusters that require additional evidence.

Do not invent cell identities to complete the table.

---

## 16. Recommended annotation record

For reproducibility, maintain an annotation record containing:

| Field | Description |
|---|---|
| Cluster ID | Original computational cluster |
| Cell type | Assigned broad identity |
| Cell subtype | More specific identity, if supported |
| Cell state | Activation or functional state, if relevant |
| Marker genes | Supporting genes |
| Evidence source | Literature or marker database |
| Confidence | High, moderate, low or unresolved |
| Notes | Alternative interpretations or limitations |

This record is useful when revisiting annotations or comparing results between datasets.

---

## 17. Self-assessment questions

1. What is manual cell-type annotation?
2. Why is clustering alone insufficient to identify cell types?
3. Why should multiple marker genes be used?
4. What is the difference between a broad cell class and a cell subtype?
5. What is the difference between a cell type and a cell state?
6. What evidence supports a high-confidence annotation?
7. Why is an unresolved label sometimes appropriate?
8. How can doublets produce misleading marker profiles?
9. Where does Seurat store cell metadata?
10. Where does Scanpy store cell metadata?
11. How can a new annotation column be added in Seurat?
12. How can a new annotation column be added in Scanpy?
13. Why should developmental stage and tissue context be considered?
14. What should be done when two cell identities are equally plausible?
15. Why should annotation decisions be documented?

---

## 18. Key points to remember

- Manual annotation connects computational clusters with biological identities.
- Marker combinations provide stronger evidence than individual genes.
- Expression patterns should be checked using multiple visualisation methods.
- Tissue, species and developmental stage influence marker interpretation.
- Cell types, subtypes and cell states should be distinguished.
- Not every cluster represents a distinct cell type.
- Ambiguous clusters should not be assigned unsupported identities.
- Seurat stores annotations in metadata.
- Scanpy stores annotations in `adata.obs`.
- Annotation confidence and supporting evidence should be documented.
- Cell-type annotation is an iterative process and may change as new evidence becomes available.

---

## 19. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.
   https://doi.org/10.15252/msb.20188746

2. Abdelaal T et al. (2019). A comparison of automatic cell identification methods for single-cell RNA sequencing data. *Genome Biology*.
   https://doi.org/10.1186/s13059-019-1795-z

3. Seurat documentation — Add metadata:
   https://satijalab.github.io/seurat-object/reference/AddMetaData.html

4. Seurat documentation — DimPlot:
   https://satijalab.org/seurat/reference/dimplot

5. Scanpy documentation — AnnData:
   https://anndata.readthedocs.io/en/latest/generated/anndata.AnnData.html

6. Scanpy documentation — UMAP:
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.pl.umap.html

7. CellMarker database:
   http://xteam.xbio.top/CellMarker/

8. PanglaoDB:
   https://panglaodb.se/

9. Human Protein Atlas:
   https://www.proteinatlas.org/
