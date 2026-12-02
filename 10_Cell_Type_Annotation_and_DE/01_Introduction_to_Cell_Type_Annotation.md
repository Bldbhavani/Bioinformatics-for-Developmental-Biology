
# 01. Introduction to Cell Type Annotation in Single-Cell RNA-seq

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain what cell-type annotation means.
- Understand why cell-type annotation is important.
- Distinguish clustering from cell-type annotation.
- Understand the role of marker genes.
- Identify different sources of evidence for cell identity.
- Understand manual and automated annotation approaches.
- Distinguish cell types from cell states.
- Understand the relationship between annotation and differential gene expression.
- Recognise common challenges in cell-type annotation.
- Understand why biological validation is important.

---

## 2. Introduction

Single-cell RNA sequencing (scRNA-seq) allows researchers to measure gene expression in individual cells.

After quality control, preprocessing, dimensionality reduction and clustering, the dataset contains groups of cells with similar expression profiles.

However, computational clustering does not automatically tell us the biological identity of each group.

For example, a clustering algorithm may identify:

```text
Cluster 0
Cluster 1
Cluster 2
Cluster 3
Cluster 4
```

These are computational labels.

Researchers must investigate the gene-expression characteristics of each cluster to determine which cell populations they may represent.

This process is called **cell-type annotation**.

Cell-type annotation assigns biological identities to computationally identified cell populations using gene-expression patterns and supporting biological evidence.

### Typical workflow

```text
Single-cell RNA-seq data
          |
          v
Quality control and preprocessing
          |
          v
Dimensionality reduction
          |
          v
Cell clustering
          |
          v
Identify cluster marker genes
          |
          v
Compare with known cell markers
          |
          v
Assign candidate cell identities
          |
          v
Validate annotations
          |
          v
Annotated cell populations
```

---

## 3. What is cell-type annotation?

Cell-type annotation is the process of identifying the biological identity of cells or cell populations based on their molecular characteristics.

In scRNA-seq analysis, gene-expression profiles are commonly used to distinguish different cell populations.

For example, a hypothetical dataset from a tissue may contain:

| Computational cluster | Candidate biological identity |
|---|---|
| Cluster 0 | Epithelial cells |
| Cluster 1 | Fibroblasts |
| Cluster 2 | Endothelial cells |
| Cluster 3 | T cells |
| Cluster 4 | Macrophages |

These identities should not be assigned simply because clusters have different numbers.

They must be supported by marker-gene expression and biological evidence.

### Why is annotation necessary?

Cell-type annotation helps researchers:

- Identify the cell populations present in a tissue.
- Understand cellular heterogeneity.
- Compare cell populations between experimental conditions.
- Identify rare cell populations.
- Investigate changes in cellular composition.
- Study cell-specific biological pathways.
- Understand disease-associated cellular changes.
- Identify populations involved in development and tissue regeneration.

---

## 4. Clustering versus cell-type annotation

Clustering and annotation are related but different analytical steps.

### 4.1 Clustering

Clustering is a computational process that groups cells according to similarities in their expression profiles or neighbourhood relationships.

Common algorithms include:

- Leiden.
- Louvain.

The result is a set of computational clusters.

### 4.2 Cell-type annotation

Annotation assigns biological meaning to these clusters.

It involves examining marker genes, expression patterns, reference datasets and biological knowledge.

### Comparison

| Feature | Clustering | Cell-type annotation |
|---|---|---|
| Main purpose | Group similar cells | Identify biological cell populations |
| Approach | Computational | Biological interpretation supported by computational evidence |
| Common methods | Leiden, Louvain | Marker-based and reference-based methods |
| Output | Cluster assignments | Candidate cell identities |
| Example | Cluster 0 | Fibroblast-like cells |

### Important

A cluster is not automatically a cell type.

Different clusters may represent:

- Different cell types.
- Different states of the same cell type.
- Different stages of differentiation.
- Technical variation.
- Subpopulations within a broader cell population.

Therefore, annotation requires careful interpretation.

---

## 5. Understanding marker genes

Marker genes are genes whose expression patterns help identify particular cell populations or cellular characteristics.

Some markers are strongly associated with specific cell types.

For example:

| Candidate cell population | Example marker genes |
|---|---|
| Epithelial cells | EPCAM, KRT8, KRT18 |
| Fibroblasts | COL1A1, COL1A2, DCN |
| Endothelial cells | PECAM1, VWF, EMCN |
| T cells | CD3D, CD3E, TRAC |
| B cells | MS4A1, CD79A, CD74 |
| Macrophages | LST1, CD68, C1QA |
| Natural killer cells | NKG7, GNLY, KLRD1 |
| Smooth muscle cells | ACTA2, TAGLN, MYH11 |

These are illustrative marker examples.

Marker expression can vary depending on tissue, species, developmental stage, disease condition and experimental method.

### 5.1 Why are marker genes useful?

Marker genes help researchers:

- Distinguish major cell populations.
- Identify cell-specific expression patterns.
- Compare clusters.
- Support cell-type annotation.
- Detect unexpected cell populations.

### 5.2 Single markers versus marker combinations

A single gene is rarely sufficient to confirm a cell identity.

For example, ACTA2 can be expressed by smooth muscle cells and some activated myofibroblast populations.

Therefore, researchers should examine combinations of markers.

A stronger annotation may be supported by several genes with consistent biological functions and expression patterns.

### Important

Do not assign a cell type using only one marker gene without checking the broader expression profile.

---

## 6. Sources of evidence for cell-type annotation

Cell-type annotation should combine multiple sources of evidence.

### 6.1 Differentially expressed genes

Researchers identify genes that are more highly expressed in one cluster compared with other cells or selected comparison groups.

These genes can help identify potential marker genes.

### 6.2 Known biological markers

Published literature and curated databases provide information about genes associated with known cell types.

Examples include:

- CellMarker.
- PanglaoDB.
- Human Protein Atlas.

### 6.3 Gene-expression visualisation

Expression patterns can be visualised across clusters using:

- Feature plots.
- Violin plots.
- Dot plots.
- Heatmaps.

These visualisations help determine whether marker genes are expressed in the expected populations.

### 6.4 Reference datasets

Researchers can compare their data with previously annotated single-cell reference datasets.

Reference-based methods can help assign candidate cell identities.

### 6.5 Biological context

The tissue of origin, species, developmental stage and experimental condition should guide annotation.

For example, a marker that identifies a cell population in adult tissue may not have the same specificity during embryonic development.

### 6.6 Protein-level evidence

Where available, protein expression can provide additional support.

Examples include:

- Immunofluorescence.
- Immunohistochemistry.
- Flow cytometry.
- Protein-level measurements.

RNA expression does not always correspond directly to protein abundance.

---

## 7. Cell types versus cell states

One important challenge in single-cell analysis is distinguishing cell types from cell states.

### 7.1 Cell type

A cell type represents a recognisable biological population with characteristic molecular and functional properties.

Examples include:

- Epithelial cells.
- Endothelial cells.
- Fibroblasts.
- T cells.
- Macrophages.

### 7.2 Cell state

A cell state describes the functional or physiological condition of a cell.

Examples include:

- Activated cells.
- Quiescent cells.
- Proliferating cells.
- Stressed cells.
- Differentiating cells.

Cells belonging to the same broad cell type can occupy different states.

### Example

Consider a fibroblast population.

Some fibroblasts may show:

- Increased extracellular matrix production.
- Increased collagen expression.
- Contractile gene expression.
- Wound-response activity.

These differences may reflect distinct functional states rather than completely different cell types.

### Why does this distinction matter?

If every transcriptionally different group is assigned a separate cell-type identity, the resulting annotation may exaggerate the biological diversity of the tissue.

Researchers should determine whether a cluster represents:

1. A distinct cell type.
2. A subtype of an existing cell type.
3. A temporary cell state.
4. A technical artefact.

---

## 8. Levels of cell-type annotation

Cell-type annotation can be performed at different levels of biological detail.

### Level 1: Broad cell classes

Examples:

- Epithelial.
- Stromal.
- Immune.
- Endothelial.

### Level 2: Major cell types

Examples:

- Fibroblasts.
- T cells.
- B cells.
- Macrophages.
- Endothelial cells.

### Level 3: Subtypes

Examples:

- Regulatory T cells.
- Cytotoxic T cells.
- Inflammatory macrophages.
- Vascular endothelial subtypes.

### Level 4: Functional states

Examples:

- Activated T cells.
- Proliferating fibroblasts.
- Interferon-responsive cells.
- Stress-associated epithelial cells.

### Important

Not every dataset supports annotation at every level.

A dataset may reliably identify broad cell classes but lack sufficient information to distinguish closely related subtypes.

Use the level of detail supported by the evidence.

---

## 9. Manual and automated annotation

There are two broad approaches to cell-type annotation.

### 9.1 Manual annotation

Manual annotation uses biological knowledge and marker-gene expression to assign identities to clusters.

Typical steps:

1. Identify cluster-specific genes.
2. Examine known marker genes.
3. Visualise gene expression.
4. Compare marker combinations.
5. Consult biological literature.
6. Assign candidate identities.
7. Record the supporting evidence.

Advantages:

- Allows biological interpretation.
- Can incorporate tissue-specific knowledge.
- Provides flexibility when analysing unusual or specialised populations.

Limitations:

- Depends on the researcher's knowledge.
- Can be subjective.
- May be difficult for closely related cell populations.
- Can become time-consuming for large datasets.

### 9.2 Automated annotation

Automated methods compare cells or clusters with reference information or use trained models to predict cell identities.

Examples include:

- SingleR.
- CellTypist.
- scmap.
- Azimuth reference mapping.

Advantages:

- Can process large datasets.
- Provides systematic predictions.
- Helps standardise annotation.
- Can reduce manual workload.

Limitations:

- Depends on reference quality.
- May misclassify unfamiliar cell populations.
- May not represent the tissue or condition being studied.
- Closely related cell types can be difficult to distinguish.

### Important

Automated annotation should not be treated as unquestionable ground truth.

Review predictions using marker genes and biological knowledge.

---

## 10. What is differential gene expression?

Differential gene expression (DGE) analysis identifies genes whose expression differs between defined groups of cells or biological conditions.

In single-cell RNA-seq, differential expression can be investigated in several ways.

### 10.1 Cluster marker identification

Genes are compared between one cluster and other cells.

This helps identify genes that characterise a particular cluster.

### 10.2 Cell-type comparison

Researchers compare gene expression between different annotated cell populations.

For example:

- Fibroblasts versus endothelial cells.
- Epithelial cells versus immune cells.

### 10.3 Condition comparison

Researchers compare the same cell type across different experimental conditions.

For example:

- Control fibroblasts versus treated fibroblasts.
- Healthy macrophages versus disease-associated macrophages.

### 10.4 Developmental comparison

Researchers may compare the same cell population across developmental stages.

For example:

- Early-stage epithelial cells versus late-stage epithelial cells.
- Progenitor populations versus differentiated populations.

### Important distinction

Finding marker genes for a cluster and testing differential expression between biological conditions are not the same analysis.

The comparison groups and statistical design must be clearly defined.

---

## 11. Why cell-type annotation and differential expression are connected

Cell-type annotation helps define the biological populations that can be studied independently.

Differential expression can then reveal molecular differences within those populations.

### Example

Imagine a study comparing control and treated tissue.

The initial analysis identifies:

```text
Cluster 0 -> Fibroblasts
Cluster 1 -> Epithelial cells
Cluster 2 -> Endothelial cells
Cluster 3 -> Macrophages
```

Researchers can then investigate:

- Whether fibroblast abundance changes between conditions.
- Whether treated fibroblasts show altered gene expression.
- Whether epithelial cells activate particular pathways.
- Whether macrophages show inflammatory gene-expression changes.

This provides a more biologically meaningful interpretation than comparing all cells together without considering cell identity.

### Example workflow

```text
Single-cell clustering
        |
        v
Cell-type annotation
        |
        v
Define biological populations
        |
        v
Select comparison groups
        |
        v
Differential expression analysis
        |
        v
Identify altered genes
        |
        v
Functional interpretation
```

---

## 12. Important statistical consideration: cells are not biological replicates

Single-cell datasets may contain thousands of cells, but these cells are often collected from a much smaller number of biological samples or donors.

Cells from the same individual are not independent biological replicates.

Treating every cell as an independent replicate can lead to inflated statistical significance.

This is known as pseudoreplication.

For many condition-level comparisons, researchers should consider **pseudobulk differential expression** or other methods that account for biological replication.

### Example

Imagine a study containing:

| Condition | Biological samples | Cells |
|---|---:|---:|
| Control | 3 | 3,000 |
| Treated | 3 | 3,200 |

The biological replication is three samples per condition, not thousands of independent biological replicates.

A pseudobulk approach can aggregate counts within each biological sample and cell type before performing differential expression.

The statistical design should reflect the actual experimental units.

### Important

The choice of differential-expression method depends on:

- Study design.
- Number of biological replicates.
- Paired or unpaired comparisons.
- Cell numbers.
- Expression characteristics.
- Experimental conditions.

We will examine these approaches in detail in later chapters.

---

## 13. Common challenges in cell-type annotation

### 13.1 Overlapping marker genes

Different cell types may express some of the same genes.

**Solution:** Use combinations of markers and examine the broader expression profile.

### 13.2 Rare cell populations

Rare populations may contain too few cells for confident annotation.

**Solution:** Examine additional markers and, where appropriate, compare with suitable reference datasets.

### 13.3 Transitional populations

Cells may show characteristics of more than one cell type or state.

**Solution:** Consider whether the population represents a transitional or differentiating state.

### 13.4 Tissue-specific marker expression

A marker may behave differently across tissues or developmental stages.

**Solution:** Use tissue-specific literature and suitable reference datasets.

### 13.5 Poor-quality clusters

Clusters containing low-quality cells may show misleading expression patterns.

**Solution:** Revisit QC metrics and inspect the expression profiles.

### 13.6 Doublets

A doublet may contain RNA from two different cells and appear to express markers from multiple cell types.

**Solution:** Review doublet detection results and investigate unusual marker combinations.

### 13.7 Batch-specific clusters

Technical differences between samples may create clusters unrelated to true biological identity.

**Solution:** Examine sample distribution and assess batch effects.

### 13.8 Incomplete reference datasets

A reference atlas may not contain a rare or specialised cell population.

**Solution:** Avoid forcing an uncertain population into an unsuitable reference category.

Use an appropriate broad label until stronger evidence is available.

---

## 14. Practical example: Annotating hypothetical clusters

Suppose a single-cell dataset contains four clusters.

The following marker-gene results are illustrative.

| Cluster | Highly expressed example genes | Candidate identity |
|---|---|---|
| Cluster 0 | EPCAM, KRT8, KRT18 | Epithelial cells |
| Cluster 1 | COL1A1, COL1A2, DCN | Fibroblasts |
| Cluster 2 | PECAM1, VWF, EMCN | Endothelial cells |
| Cluster 3 | CD3D, CD3E, TRAC | T cells |

### Interpretation

**Cluster 0**

Expression of EPCAM and keratin genes supports an epithelial identity.

**Cluster 1**

Expression of collagen genes and DCN supports a fibroblast-like identity.

**Cluster 2**

Expression of PECAM1, VWF and EMCN supports an endothelial identity.

**Cluster 3**

Expression of CD3D, CD3E and TRAC supports a T-cell identity.

### Important

These assignments are candidate annotations.

A real analysis should also investigate:

- Additional positive markers.
- Markers that distinguish related populations.
- Negative markers where appropriate.
- QC metrics.
- Sample distribution.
- Tissue-specific biological knowledge.

Do not use this hypothetical table as a universal marker reference for every tissue.

---

## 15. Introduction to annotation tools and resources

The following tools and resources are commonly used in cell-type annotation.

| Tool or resource | Main purpose |
|---|---|
| Seurat | Marker identification, visualisation and reference mapping |
| Scanpy | Single-cell analysis and marker visualisation |
| SingleR | Reference-based cell-type annotation |
| CellTypist | Automated cell-type classification |
| scmap | Reference-based cell identity prediction |
| Azimuth | Reference mapping and cell annotation |
| CellMarker | Curated cell marker information |
| PanglaoDB | Cell-type marker resource |
| Human Protein Atlas | Gene and protein expression information |

The choice of tool depends on the species, tissue, reference availability and biological question.

---

## 16. Practical exercise

Use a clustered and QC-processed single-cell RNA-seq dataset.

### Part A: Examine cluster assignments

Identify:

- Number of clusters.
- Number of cells in each cluster.
- Sample distribution across clusters.

### Part B: Identify marker genes

Use the marker-identification method available in your analysis software.

For Seurat:

```r
markers <- FindAllMarkers(
    seurat_object,
    only.pos = TRUE
)
```

For Scanpy:

```python
sc.tl.rank_genes_groups(
    adata,
    groupby="leiden",
    method="wilcoxon"
)
```

### Part C: Visualise candidate markers

For Seurat:

```r
FeaturePlot(
    seurat_object,
    features = c("EPCAM", "COL1A1", "PECAM1")
)
```

For Scanpy:

```python
sc.pl.umap(
    adata,
    color=["EPCAM", "COL1A1", "PECAM1"]
)
```

Replace the example genes with markers appropriate to your tissue.

### Part D: Consult biological references

For each cluster:

1. Identify several candidate marker genes.
2. Search for supporting evidence in relevant literature.
3. Check whether the markers are appropriate for the tissue and species.
4. Examine whether related cell populations could express the same genes.

### Part E: Create an annotation table

Prepare a table using this structure:

| Cluster | Candidate markers | Candidate identity | Confidence | Supporting evidence |
|---|---|---|---|---|
| Cluster 0 | Add observed markers | Add interpretation | High/medium/low | Add evidence |
| Cluster 1 | Add observed markers | Add interpretation | High/medium/low | Add evidence |
| Cluster 2 | Add observed markers | Add interpretation | High/medium/low | Add evidence |

Only enter identities supported by your actual results.

### Part F: Review your annotations

Ask:

- Are multiple markers supporting each identity?
- Could a cluster represent a cell state rather than a cell type?
- Are any clusters dominated by low-quality cells?
- Are some populations potentially doublets?
- Does the tissue context support the proposed identities?
- Is the evidence sufficient for subtype-level annotation?

---

## 17. Self-assessment questions

1. What is cell-type annotation?
2. Why is annotation performed after clustering?
3. What is the difference between a computational cluster and a biological cell type?
4. What are marker genes?
5. Why should multiple markers be used?
6. What is the difference between a cell type and a cell state?
7. What is manual annotation?
8. What is automated annotation?
9. Why are reference datasets important?
10. What is differential gene expression?
11. How does cluster marker identification differ from condition-level differential expression?
12. What is pseudoreplication?
13. Why are biological samples important in differential expression analysis?
14. How can doublets complicate cell-type annotation?
15. Why should tissue and developmental context be considered?
16. What should researchers do when cell identity is uncertain?

---

## 18. Key points to remember

- Cell-type annotation assigns biological identities to computationally identified cell populations.
- Clustering and annotation are separate processes.
- Marker genes provide evidence for cell identity.
- Multiple markers are generally more reliable than a single marker.
- Cell types and cell states should be distinguished.
- Annotation can be manual or automated.
- Reference datasets are useful but have limitations.
- Biological context is essential.
- Cluster marker identification and condition-level differential expression are different analyses.
- Cells from the same biological sample are not independent biological replicates.
- Pseudobulk methods can account for biological replication in condition-level comparisons.
- Uncertain cell populations should not be assigned overly specific identities.
- Annotation should be supported by multiple sources of evidence.

---

## 19. References and further reading

1. Aran D et al. (2019). Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage. *Nature Immunology*.
   https://doi.org/10.1038/s41590-018-0276-y

2. Zhang X et al. (2019). CellMarker: a manually curated resource of cell markers in human and mouse. *Nucleic Acids Research*.
   https://doi.org/10.1093/nar/gky900

3. Franzén O, Gan LM, Björkegren JLM. (2019). PanglaoDB: a web server for exploration of mouse and human single-cell RNA sequencing data. *Database*.
   https://doi.org/10.1093/database/baz046

4. Abdelaal T et al. (2019). A comparison of automatic cell identification methods for single-cell RNA sequencing data. *Genome Biology*.
   https://doi.org/10.1186/s13059-019-1795-z

5. Squair JW et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications*.
   https://doi.org/10.1038/s41467-021-25960-2

6. Seurat documentation.
   https://satijalab.org/seurat/

7. Scanpy documentation.
   https://scanpy.readthedocs.io/en/stable/

8. Human Protein Atlas.
   https://www.proteinatlas.org/

9. CellTypist documentation.
   https://www.celltypist.org/
