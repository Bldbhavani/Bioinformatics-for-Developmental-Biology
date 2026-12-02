
# 06. Refining Cell Type Annotations and Resolving Ambiguous Clusters

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why initial cell-type annotations may require refinement.
- Identify ambiguous and mixed cell populations.
- Distinguish closely related cell types and subtypes.
- Recognise transitional and activated cell states.
- Investigate clusters with conflicting marker genes.
- Use differential-expression results and visualisation to refine annotations.
- Evaluate possible doublets and ambient RNA contamination.
- Review clustering resolution when populations are difficult to distinguish.
- Refine annotations using Seurat and Scanpy.
- Document annotation changes and uncertainty.

---

## 2. Introduction

Initial cell-type annotation is not always straightforward.

After identifying marker genes and comparing them with biological references, some clusters may still have unclear identities.

For example:

- Two clusters may express almost identical marker genes.
- A cluster may contain markers associated with multiple cell types.
- A population may show a transitional expression profile.
- Some clusters may have weak or incomplete marker expression.
- A cluster may represent an activated state rather than a separate cell type.

These situations require annotation refinement.

**Annotation refinement** is the process of reviewing and improving initial cell-type labels using additional biological, computational and experimental evidence.

The objective is not to assign the largest possible number of specific labels. It is to produce biologically meaningful annotations supported by the data.

### Typical workflow

```text
Initial cell-type annotation
          |
          v
Identify uncertain clusters
          |
          v
Review marker genes and expression
          |
          v
Investigate technical artefacts
          |
          v
Compare alternative biological identities
          |
          v
Review clustering and reference evidence
          |
          v
Refine cell-type labels
          |
          v
Validate and document final annotations
```

---

## 3. Why do annotations need refinement?

Initial annotation often uses the strongest marker genes from each cluster.

However, the strongest markers may not always distinguish closely related populations.

Consider two hypothetical clusters:

| Cluster | Marker genes |
|---|---|
| Cluster 0 | COL1A1, COL1A2, DCN, LUM |
| Cluster 1 | COL1A1, COL1A2, DCN, LUM, ACTA2 |

Both clusters show a fibroblast-associated expression profile.

Cluster 1 also expresses ACTA2, which may indicate a contractile or activated stromal population.

Possible interpretations include:

- Two related fibroblast populations.
- A fibroblast population with a distinct functional state.
- A stromal population with myofibroblast-like characteristics.
- A technical or clustering-related separation.

The additional marker alone is not enough to establish a definitive subtype.

### Common reasons for annotation refinement

1. Overlapping marker genes.
2. Closely related cell populations.
3. Incomplete reference datasets.
4. Developmental or activation-related expression changes.
5. Technical contamination.
6. Doublets.
7. Over-clustering or under-clustering.
8. Insufficient biological evidence.

---

## 4. Identifying ambiguous clusters

An ambiguous cluster is a population whose biological identity cannot be confidently determined from the available evidence.

### 4.1 Conflicting marker genes

A cluster may express genes associated with different cell lineages.

Example:

```text
EPCAM
KRT8
KRT18
PTPRC
CD3D
```

EPCAM and keratins are associated with epithelial populations, whereas PTPRC and CD3D are associated with immune and T-cell populations.

This combination needs investigation.

Possible explanations:

- Doublets.
- Ambient RNA contamination.
- A small number of contaminating cells.
- Incorrect clustering.
- A genuine but unusual biological population.

### 4.2 Weak marker expression

A cluster may not express established markers strongly enough to support a specific identity.

Possible causes:

- Low sequencing depth.
- Dropout.
- Rare cell populations.
- Developmental-stage-specific expression.
- Incomplete marker knowledge.

### 4.3 Overlapping cell identities

Closely related populations may share many genes.

For example:

- Fibroblasts and myofibroblast-like populations.
- Different endothelial subtypes.
- Monocytes and macrophages.
- Related epithelial subtypes.

Additional marker panels and biological context may be necessary.

### 4.4 Inconsistent automated predictions

Different reference-based annotation tools may assign different identities to the same population.

This may indicate:

- Differences between reference datasets.
- Incomplete reference coverage.
- Similarity between related cell populations.
- Uncertainty in the query expression profile.

Disagreement should trigger further investigation rather than automatic selection of one prediction.

---

## 5. Distinguishing biological heterogeneity from technical artefacts

An important part of refinement is determining whether an unusual expression profile reflects genuine biology or a technical problem.

### 5.1 Biological heterogeneity

Biological heterogeneity refers to genuine differences between cells.

Examples include:

- Different functional states.
- Developmental transitions.
- Cell-cycle stages.
- Activation responses.
- Differentiation trajectories.

### 5.2 Doublets

Doublets occur when two cells are captured together and recorded as one barcode.

A doublet may show markers associated with two unrelated cell types.

For example:

```text
EPCAM + KRT19
        +
PTPRC + CD3D
```

This could represent an epithelial–immune doublet.

### 5.3 Ambient RNA contamination

Ambient RNA consists of extracellular RNA present in the sample or droplet environment.

It can produce low-level expression of genes that do not originate from the cell being analysed.

For example, a non-epithelial cell may show weak expression of epithelial genes because of ambient RNA.

### 5.4 Low-quality cells

Damaged or dying cells may show abnormal expression patterns.

Review:

- Total UMI counts.
- Number of detected genes.
- Mitochondrial RNA percentage.
- Other relevant QC metrics.

### Comparison

| Feature | Biological heterogeneity | Technical artefact |
|---|---|---|
| Marker pattern | Often biologically coherent | May be inconsistent |
| Expression | May show coordinated programmes | May show contamination or abnormal profiles |
| Reproducibility | May appear across biological samples | May be sample- or batch-specific |
| Validation | May have supporting biological evidence | Often associated with QC or technical indicators |

These patterns are clues, not definitive tests.

---

## 6. Reviewing marker genes in more detail

When a cluster is ambiguous, examine more than its top few marker genes.

### Step 1: Examine a broader marker list

Review additional genes with meaningful effect sizes and expression patterns.

Seurat:

```r
cluster_markers <- FindMarkers(
    seurat_object,
    ident.1 = "3",
    ident.2 = NULL
)
```

This is an illustrative comparison of cluster 3 against the remaining cells when cluster identities are active.

For a full marker table across clusters:

```r
all_markers <- FindAllMarkers(
    seurat_object,
    only.pos = TRUE
)
```

Scanpy:

```python
sc.tl.rank_genes_groups(
    adata,
    groupby="leiden",
    groups=["3"],
    reference="rest",
    method="wilcoxon"
)

cluster_markers = sc.get.rank_genes_groups_df(
    adata,
    group="3"
)
```

### Step 2: Examine marker combinations

Look for several genes supporting the same biological identity.

For example:

```text
Epithelial-associated:
EPCAM
KRT8
KRT18
KRT19

Fibroblast-associated:
COL1A1
COL1A2
DCN
LUM
```

### Step 3: Visualise expression

Use:

- FeaturePlots.
- ViolinPlots.
- DotPlots.
- Heatmaps.

### Step 4: Examine expression across individual cells

Determine whether the conflicting markers are:

- Co-expressed in the same cells.
- Expressed in separate subsets of the cluster.
- Present only at very low levels.

This distinction is important when investigating doublets or mixed populations.

---

## 7. Distinguishing cell types, subtypes and cell states

A major challenge in annotation refinement is deciding whether a cluster represents a distinct cell type or a different state of an existing cell type.

### 7.1 Cell type

A cell type represents a biologically distinct cellular identity.

Examples:

- Epithelial cells.
- Endothelial cells.
- Fibroblasts.
- T cells.

### 7.2 Cell subtype

A subtype is a more specialised population within a broader cell type.

Examples:

- Vascular endothelial subtypes.
- Cytotoxic T cells.
- Distinct macrophage populations.

### 7.3 Cell state

A cell state describes a functional or physiological condition.

Examples:

- Activated.
- Proliferating.
- Stress-responsive.
- Interferon-responsive.

### Example: fibroblast populations

Suppose two clusters share:

```text
COL1A1
COL1A2
DCN
LUM
```

However, one cluster additionally expresses:

```text
ACTA2
TAGLN
```

The second cluster may represent a contractile or myofibroblast-like state.

Further evidence is required before deciding whether it should receive a separate subtype label.

### Important

Do not automatically interpret every transcriptionally distinct cluster as a separate cell type.

A cluster may represent a state within an existing population.

---

## 8. Investigating over-clustering and under-clustering

Clustering resolution affects how many populations are identified.

### 8.1 Over-clustering

Over-clustering occurs when a population is divided into many small clusters that may not represent biologically distinct cell types.

Possible signs:

- Several clusters share almost identical marker genes.
- Differences are driven by a small number of genes.
- Clusters separate mainly by cell-cycle or stress-related expression.
- Small clusters lack distinctive biological evidence.

### 8.2 Under-clustering

Under-clustering occurs when biologically distinct populations are grouped together.

Possible signs:

- A cluster contains clearly different marker combinations.
- Multiple known cell identities appear in the same group.
- Distinct populations form separable expression patterns within a cluster.

### 8.3 Review different clustering resolutions

Seurat:

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5
)
```

Try another resolution:

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.8
)
```

Scanpy:

```python
sc.tl.leiden(
    adata,
    resolution=0.5,
    key_added="leiden_05"
)
```

Try another resolution:

```python
sc.tl.leiden(
    adata,
    resolution=0.8,
    key_added="leiden_08"
)
```

Compare the results:

```python
sc.pl.umap(
    adata,
    color=["leiden_05", "leiden_08"]
)
```

### Important

Changing resolution is not a way to force the dataset to match an expected biological result.

Select a clustering solution based on stability, expression patterns and biological interpretability.

---

## 9. Refining annotations using Seurat

The following workflow demonstrates how to review and update annotations.

### Step 1: Check the existing annotation

```r
table(seurat_object$cell_type)
```

### Step 2: Identify uncertain clusters

Review marker results and visualisations.

Create a list of clusters requiring further investigation.

```r
uncertain_clusters <- c("2", "5")
```

The cluster identifiers are illustrative.

### Step 3: Examine marker genes

```r
cluster_2_markers <- FindMarkers(
    seurat_object,
    ident.1 = "2"
)
```

### Step 4: Visualise selected markers

```r
FeaturePlot(
    seurat_object,
    features = c(
        "COL1A1",
        "DCN",
        "ACTA2",
        "TAGLN"
    )
)
```

### Step 5: Compare expression distributions

```r
VlnPlot(
    seurat_object,
    features = c(
        "COL1A1",
        "DCN",
        "ACTA2",
        "TAGLN"
    ),
    group.by = "seurat_clusters"
)
```

### Step 6: Update annotations

Only after reviewing the evidence, update the cluster-to-cell-type mapping.

```r
cluster_annotations <- c(
    "0" = "Epithelial cells",
    "1" = "Fibroblasts",
    "2" = "Unresolved stromal population",
    "3" = "Endothelial cells"
)
```

Apply the mapping:

```r
seurat_object$cell_type_refined <- unname(
    cluster_annotations[
        as.character(seurat_object$seurat_clusters)
    ]
)
```

### Step 7: Compare initial and refined annotations

```r
table(
    Initial = seurat_object$cell_type,
    Refined = seurat_object$cell_type_refined
)
```

### Step 8: Visualise refined labels

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    group.by = "cell_type_refined",
    label = TRUE
)
```

### Step 9: Save the updated object

```r
saveRDS(
    seurat_object,
    file = "refined_annotated_seurat_object.rds"
)
```

---

## 10. Refining annotations using Scanpy

### Step 1: Review existing labels

```python
adata.obs["cell_type"].value_counts()
```

### Step 2: Identify uncertain clusters

```python
uncertain_clusters = ["2", "5"]
```

### Step 3: Examine marker genes

```python
sc.tl.rank_genes_groups(
    adata,
    groupby="leiden",
    groups=["2"],
    reference="rest",
    method="wilcoxon"
)
```

Extract the results:

```python
cluster_2_markers = sc.get.rank_genes_groups_df(
    adata,
    group="2"
)
```

### Step 4: Visualise selected genes

```python
sc.pl.umap(
    adata,
    color=[
        "COL1A1",
        "DCN",
        "ACTA2",
        "TAGLN"
    ]
)
```

### Step 5: Compare expression across clusters

```python
sc.pl.dotplot(
    adata,
    var_names=[
        "COL1A1",
        "DCN",
        "ACTA2",
        "TAGLN"
    ],
    groupby="leiden"
)
```

### Step 6: Update the annotation mapping

```python
cluster_annotations = {
    "0": "Epithelial cells",
    "1": "Fibroblasts",
    "2": "Unresolved stromal population",
    "3": "Endothelial cells"
}
```

### Step 7: Add refined labels

```python
adata.obs["cell_type_refined"] = (
    adata.obs["leiden"]
    .astype(str)
    .map(cluster_annotations)
)
```

### Step 8: Compare old and new annotations

```python
import pandas as pd

pd.crosstab(
    adata.obs["cell_type"],
    adata.obs["cell_type_refined"]
)
```

### Step 9: Visualise refined labels

```python
sc.pl.umap(
    adata,
    color="cell_type_refined"
)
```

### Step 10: Save the refined dataset

```python
adata.write("refined_annotated_single_cell_data.h5ad")
```

---

## 11. Using additional biological evidence

When marker genes do not provide a clear answer, additional evidence may be necessary.

### 11.1 Published literature

Compare the expression profile with studies of the same tissue and species.

### 11.2 Reference datasets

Compare the query with additional reference datasets.

Different references may provide complementary information.

### 11.3 Protein-level evidence

Protein markers can help validate cell identities.

Examples of methods include:

- Immunofluorescence.
- Immunohistochemistry.
- Flow cytometry.
- Mass cytometry.

### 11.4 Spatial information

Spatial transcriptomics can help determine whether populations occupy biologically plausible tissue locations.

### 11.5 Developmental information

In developmental datasets, compare expression with the expected developmental stage and lineage.

A population may show transitional gene expression during differentiation.

### Important

Additional evidence should be independent where possible.

A computational prediction based on the same expression matrix is not independent experimental validation of that expression profile.

---

## 12. Recognising transitional cell populations

Some cells may show expression profiles between two established populations.

These may represent:

- Differentiation intermediates.
- Developmental transitions.
- Cellular activation.
- Epithelial-to-mesenchymal transitions.
- Other biological state changes.

### Example

A hypothetical population may show:

```text
EPCAM
KRT8
KRT18
VIM
```

This combination could reflect a mixed or transitional expression programme.

However, it is not sufficient on its own to establish an epithelial-to-mesenchymal transition.

Further evidence should be considered, including:

- Coordinated expression of relevant gene programmes.
- Cellular morphology.
- Protein-level evidence.
- Developmental or experimental context.
- Trajectory analysis, where appropriate.

### Important

Do not infer a lineage transition solely from the position of cells on UMAP.

A low-dimensional embedding does not prove that one cell type develops into another.

---

## 13. Annotation consistency across biological samples

An annotation should be evaluated across the biological samples included in the study.

A cluster found in only one sample may represent:

- A genuine sample-specific population.
- A biological response.
- A batch effect.
- A technical artefact.
- Insufficient cell recovery in other samples.

### Useful checks

- Compare cell-type abundance across samples.
- Examine marker expression by sample.
- Check whether the population appears across biological replicates.
- Investigate batch effects.
- Review sample-specific QC metrics.

### Example

| Sample | Fibroblast-like cells |
|---|---:|
| Sample 1 | Present |
| Sample 2 | Present |
| Sample 3 | Present |

A population detected across multiple samples may provide stronger evidence of reproducibility than one detected in a single sample.

However, genuine biological populations can also be sample-specific.

Absence from another sample does not automatically invalidate a cell identity.

---

## 14. Common problems and troubleshooting

### Problem 1: Two clusters have nearly identical markers

Possible causes:

- Over-clustering.
- Closely related cell states.
- Similar cell types.

Solution:

Compare broader expression profiles and consider whether a broader annotation is more appropriate.

### Problem 2: A cluster expresses markers from two lineages

Possible causes:

- Doublets.
- Ambient RNA.
- Mixed populations.
- Transitional biological states.

Solution:

Review doublet scores, contamination estimates and expression at the individual-cell level.

### Problem 3: No known marker genes are detected

Possible causes:

- Rare or poorly characterised cell type.
- Low sequencing depth.
- Inappropriate reference marker panel.
- Species-specific differences.

Solution:

Review additional genes, literature and alternative reference datasets.

### Problem 4: Cluster identities change with resolution

Possible causes:

- The population contains multiple subgroups.
- The clustering structure is sensitive to resolution.
- The data have overlapping cell states.

Solution:

Compare multiple resolutions and choose a biologically interpretable result.

### Problem 5: Automated and manual annotations disagree

Possible causes:

- Reference mismatch.
- Incomplete marker evidence.
- Incorrect prediction.
- Closely related populations.

Solution:

Review the reference, marker expression and biological context.

### Problem 6: A rare cluster has very few cells

Possible causes:

- A genuinely rare population.
- Over-clustering.
- Doublets.
- Low-quality cells.

Solution:

Review the original cell-level profiles and consider whether the available evidence supports a separate population.

---

## 15. Practical exercise

Use the annotated dataset from the previous chapters.

### Part A: Identify uncertain populations

List clusters with:

- Conflicting markers.
- Weak marker expression.
- Similarity to other clusters.
- Conflicting automated predictions.

### Part B: Investigate marker expression

For each uncertain cluster:

1. Examine a broader marker list.
2. Generate FeaturePlots.
3. Generate ViolinPlots.
4. Generate DotPlots.
5. Examine co-expression at the individual-cell level.

### Part C: Review possible technical artefacts

Check:

- Doublet scores.
- Ambient RNA contamination.
- QC metrics.
- Sample distribution.

### Part D: Review clustering

Compare alternative clustering resolutions where justified.

### Part E: Refine the annotation

Prepare a table:

| Cluster | Initial label | New evidence | Refined label | Confidence |
|---|---|---|---|---|
| 0 | Initial identity | Actual evidence | Final identity | High/Moderate/Low |
| 1 | Initial identity | Actual evidence | Final identity | High/Moderate/Low |
| 2 | Initial identity | Actual evidence | Unresolved or revised identity | High/Moderate/Low |

### Part F: Document changes

Record why each label was retained, changed or left unresolved.

Do not change annotations simply to make all clusters appear distinct.

---

## 16. Recommended annotation decision record

Maintain a record of annotation decisions.

| Field | Description |
|---|---|
| Cluster ID | Original cluster identifier |
| Initial label | First assigned identity |
| Revised label | Updated identity |
| Supporting markers | Relevant marker genes |
| Additional evidence | Reference, literature or experimental support |
| Technical checks | QC, doublet and contamination review |
| Confidence | High, moderate, low or unresolved |
| Reason for change | Explanation for the revised assignment |

Keeping this record makes annotation decisions reproducible and easier to review.

---

## 17. Self-assessment questions

1. Why might initial cell-type annotations require refinement?
2. What is an ambiguous cluster?
3. How can conflicting marker genes arise?
4. What is the difference between biological heterogeneity and technical contamination?
5. How can doublets affect cell-type annotation?
6. What is ambient RNA contamination?
7. What is over-clustering?
8. What is under-clustering?
9. How can clustering resolution influence cell-type annotation?
10. What is the difference between a cell type and a cell state?
11. Why should marker expression be examined at the individual-cell level?
12. How can additional biological evidence improve annotation?
13. Why should annotations be reviewed across biological samples?
14. Why should uncertain clusters sometimes remain unresolved?
15. Why is it important to document annotation changes?

---

## 18. Key points to remember

- Initial cell-type labels may require refinement.
- Ambiguous clusters need additional biological and computational investigation.
- Conflicting markers may indicate doublets, ambient RNA, mixed populations or genuine biological transitions.
- Cell types, subtypes and cell states must be distinguished.
- Over-clustering and under-clustering can affect annotation.
- Marker combinations and individual-cell expression patterns provide useful evidence.
- Reference-based predictions should be compared with marker evidence.
- Biological samples should be examined for reproducibility.
- Additional experimental evidence can strengthen cell-type assignments.
- Unresolved labels are preferable to unsupported specificity.
- Annotation decisions should be documented and reproducible.

---

## 19. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.
   https://doi.org/10.15252/msb.20188746

2. Squair JW et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications*.
   https://doi.org/10.1038/s41467-021-25960-2

3. Wolock SL, Lopez R, Klein AM. (2019). Scrublet: computational identification of cell doublets in single-cell transcriptomic data. *Cell Systems*.
   https://doi.org/10.1016/j.cels.2018.11.005

4. Seurat documentation — FindClusters:
   https://satijalab.org/seurat/reference/findclusters

5. Seurat documentation — FindMarkers:
   https://satijalab.org/seurat/reference/findmarkers

6. Scanpy documentation — Leiden clustering:
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.tl.leiden.html

7. Scanpy documentation — UMAP:
   https://scanpy.readthedocs.io/en/stable/generated/scanpy.pl.umap.html

8. Scrublet documentation:
   https://github.com/swolock/scrublet

9. SoupX documentation:
   https://github.com/constantAmateur/SoupX
