
# Chapter 09: Integrative scATAC-seq Analysis and Biological Interpretation

## 1. Introduction

Single-cell ATAC sequencing (scATAC-seq) provides information about chromatin accessibility across individual cells.

However, an individual analysis step rarely provides enough information to understand the complete regulatory landscape of a cell.

For example:

- Peak calling identifies accessible genomic regions.
- Motif analysis identifies potential transcription factor recognition sites.
- Differential accessibility identifies regions that change between groups.
- Peak-to-gene linking identifies candidate relationships between regulatory regions and genes.
- Gene expression analysis provides information about transcriptional output.

Integrative scATAC-seq analysis combines these results to investigate how chromatin accessibility is associated with cell identity, differentiation and biological conditions.

This chapter covers:

- The complete scATAC-seq analysis workflow.
- Integrating accessibility and cell identity.
- Comparing chromatin landscapes across cell types.
- Integrating motif, peak and gene information.
- Combining scATAC-seq with scRNA-seq.
- Biological interpretation.
- Developmental biology applications.
- Reporting and reproducibility.

---

## 2. Why Is Integrative Analysis Necessary?

Each scATAC-seq analysis method answers a different biological question.

| Analysis | Main question |
|---|---|
| Quality control | Are the cells and data reliable? |
| Peak calling | Which genomic regions are accessible? |
| Motif analysis | Which transcription factor motifs occur in accessible regions? |
| chromVAR | Which motifs show variable accessibility across cells? |
| Differential accessibility | Which regions differ between groups? |
| Peak-to-gene linking | Which genes may be associated with accessible regions? |
| Gene expression integration | Are accessibility patterns associated with transcriptional output? |

Combining these results helps researchers build a more complete picture of gene regulation.

### Example

Suppose a developmental cell population shows:

1. Increased accessibility at a group of distal peaks.
2. Enrichment of a particular transcription factor motif.
3. Higher chromVAR deviation scores for that motif.
4. Candidate links between some peaks and developmental genes.
5. Increased expression of those genes.

Together, these findings suggest a regulatory programme associated with that developmental cell population.

However, they do not independently establish direct transcription factor binding or causal enhancer activity.

---

## 3. Complete scATAC-seq Analysis Workflow

A typical scATAC-seq analysis includes several stages.

```text
Raw sequencing data
        |
        v
Read quality control
        |
        v
Adapter trimming and alignment
        |
        v
Fragment file generation
        |
        v
Cell calling and filtering
        |
        v
Cell-level quality control
        |
        v
Peak calling
        |
        v
Peak-by-cell accessibility matrix
        |
        v
Normalisation and dimensionality reduction
        |
        v
Clustering and cell annotation
        |
        v
Differential accessibility
        |
        v
Motif and transcription factor analysis
        |
        v
Peak-to-gene linking
        |
        v
Integration with gene expression
        |
        v
Biological interpretation
        |
        v
Reporting and validation
```

The exact order can vary depending on the experimental design and software.

For example, peak calling may be performed using pooled or pseudo-bulk fragments before constructing the final peak-by-cell matrix.

---

## 4. Preparing the scATAC-seq Analysis Object

For downstream analysis, researchers commonly use a Seurat object containing chromatin accessibility information.

Signac provides functions for working with scATAC-seq data.

### 4.1 Load packages

```r
library(Seurat)
library(Signac)
library(GenomeInfoDb)
library(GenomicRanges)
```

### 4.2 Inspect the object

Assume the processed object is named:

```r
seurat_obj
```

Check the assays:

```r
Assays(seurat_obj)
```

Check the number of cells:

```r
ncol(seurat_obj)
```

Check the number of features:

```r
nrow(seurat_obj[["peaks"]])
```

Check the metadata:

```r
head(seurat_obj@meta.data)
```

### 4.3 Check the fragment information

```r
Fragments(seurat_obj[["peaks"]])
```

The fragment file provides information about the genomic fragments observed in individual cells.

It is an important source for several chromatin accessibility analyses.

### 4.4 Check the genome assembly

The peak coordinates and reference genome must use the same assembly.

For example:

- Human GRCh38.
- Mouse mm10.
- Mouse mm39.

Do not combine genomic coordinates from different assemblies without an appropriate coordinate conversion procedure.

---

## 5. Visualising Chromatin Accessibility Across Cell Types

After clustering and annotating cells, accessibility patterns can be compared across cell populations.

### 5.1 UMAP visualisation

A UMAP plot can show the distribution of cells in a reduced-dimensionality space.

```r
DimPlot(
  seurat_obj,
  group.by = "cell_type",
  label = TRUE
)
```

This example assumes that cell identities have already been annotated and stored in the `cell_type` metadata column.

### 5.2 What does the plot show?

UMAP can help visualise:

- Groups of similar cells.
- Cell-type organisation.
- Potentially distinct cellular populations.
- Variation within annotated populations.

However, cells appearing close together on UMAP do not necessarily have a direct biological relationship.

UMAP is a visualisation method, not a direct measurement of developmental lineage or regulatory similarity.

### 5.3 Check cell-type distribution

```r
table(seurat_obj$cell_type)
```

This helps identify the number of cells assigned to each population.

Differences in cell numbers should be considered when comparing accessibility across populations.

---

## 6. Identifying Cell-Type-Specific Accessible Regions

Different cell types often have distinct chromatin accessibility patterns.

For example:

```text
Cell Type A:
Accessible at Peak 1, Peak 2 and Peak 5

Cell Type B:
Accessible at Peak 3, Peak 4 and Peak 6
```

These differences may reflect cell-type-specific regulatory programmes.

### 6.1 Differential accessibility between cell types

Set the chromatin assay:

```r
DefaultAssay(seurat_obj) <- "peaks"
```

Set the cell identities:

```r
Idents(seurat_obj) <- "cell_type"
```

Perform an illustrative comparison:

```r
celltype_da <- FindMarkers(
  object = seurat_obj,
  ident.1 = "CellType_A",
  ident.2 = "CellType_B",
  assay = "peaks",
  test.use = "LR",
  min.pct = 0.05,
  latent.vars = "nCount_peaks"
)
```

Inspect the results:

```r
head(celltype_da)
```

Identify statistically significant peaks:

```r
significant_celltype_peaks <- celltype_da[
  celltype_da$p_val_adj < 0.05,
]
```

### Important

This cell-level comparison is useful for exploratory analysis.

For replicated biological comparisons, use a statistical approach that preserves sample-level replication rather than treating all cells as independent biological replicates.

---

## 7. Integrating Motif Analysis With Differential Accessibility

Differentially accessible peaks can be investigated for transcription factor motifs.

This helps identify candidate regulatory factors associated with particular cell populations.

### 7.1 Identify significant peaks

```r
significant_peaks <- rownames(
  celltype_da[
    celltype_da$p_val_adj < 0.05,
  ]
)
```

### 7.2 Perform motif enrichment

If motif information has already been added to the chromatin assay:

```r
enriched_motifs <- FindMotifs(
  object = seurat_obj,
  features = significant_peaks
)
```

Inspect the results:

```r
head(enriched_motifs)
```

### 7.3 Interpret the results

Suppose a particular motif is enriched in peaks that are more accessible in Cell Type A.

This suggests that DNA regions containing that motif occur more frequently in the selected peak set than in the chosen background.

The corresponding transcription factor becomes a candidate regulator of the cell-type-specific chromatin landscape.

However:

- Motif presence does not prove transcription factor binding.
- Similar transcription factors can recognise related motifs.
- Enrichment does not demonstrate transcription factor activity.
- Independent evidence is needed to support a regulatory role.

---

## 8. Integrating chromVAR Results

chromVAR can be used to compare motif-associated accessibility across individual cells.

This provides complementary information to motif enrichment.

### 8.1 Run chromVAR

Assuming motif information and the required genome reference are available:

```r
seurat_obj <- RunChromVAR(
  object = seurat_obj,
  genome = BSgenome.Hsapiens.UCSC.hg38
)
```

The example assumes human GRCh38 data.

Use a matching reference genome for other organisms.

### 8.2 Inspect the resulting assay

```r
Assays(seurat_obj)
```

The resulting assay is commonly named:

```text
chromvar
```

### 8.3 Visualise motif-associated accessibility

Identify available motif features:

```r
head(rownames(seurat_obj[["chromvar"]]))
```

Select a motif feature present in the assay:

```r
FeaturePlot(
  seurat_obj,
  features = "MOTIF_ID"
)
```

Replace `MOTIF_ID` with a real motif identifier.

### 8.4 Interpretation

Higher deviation scores indicate greater motif-associated accessibility than expected under the chromVAR background model.

This can help identify cell populations with distinct motif-associated accessibility patterns.

It should not be interpreted as a direct measurement of transcription factor protein abundance or binding.

---

## 9. Integrating Differential Accessibility With Peak-to-Gene Links

Differentially accessible peaks can be linked to candidate target genes.

Signac provides:

```r
LinkPeaks()
```

Example:

```r
links <- LinkPeaks(
  object = seurat_obj,
  peak.assay = "peaks",
  expression.assay = "RNA",
  distance = 500000
)
```

This requires both chromatin accessibility and gene expression data in the object.

Inspect the links:

```r
peak_gene_links <- Links(
  seurat_obj[["peaks"]]
)
```

View the available metadata:

```r
head(mcols(peak_gene_links))
```

### 9.1 Why combine differential accessibility and linking?

Suppose a peak is:

- More accessible in Cell Type A.
- Associated with Gene A expression.
- Located in a distal regulatory region.
- Enriched for a particular transcription factor motif.

This provides several complementary pieces of evidence for a potential regulatory relationship.

### 9.2 Important limitation

Correlation-based peak-to-gene linking does not establish that the peak directly regulates the gene.

Cell identity, biological variation and technical factors can influence both measurements.

---

## 10. Integrating scATAC-seq With scRNA-seq

scATAC-seq and scRNA-seq measure different biological properties.

Integrating them helps investigate relationships between regulatory accessibility and transcriptional activity.

### 10.1 Why integrate the two assays?

scATAC-seq identifies accessible genomic regions.

scRNA-seq identifies genes being expressed.

Combining them can help investigate:

- Cell-type-specific regulatory programmes.
- Potential enhancer-target relationships.
- Transcription factor-associated gene expression.
- Developmental transitions.
- Condition-associated regulatory changes.

### 10.2 Two experimental designs

There are two common situations.

**Design A: Multiome data**

Chromatin accessibility and gene expression are measured in the same cell.

Advantages:

- Direct cell-level correspondence.
- More precise matching between accessibility and expression.
- Easier investigation of cell-specific regulatory relationships.

**Design B: Separate scATAC-seq and scRNA-seq experiments**

The two assays are generated from separate cell preparations or experiments.

Advantages:

- Can use existing datasets.
- Allows comparison across complementary experiments.

Limitations:

- Cell matching is indirect.
- Differences in sample composition may affect results.
- Batch and experimental differences require attention.

### 10.3 Integration workflow

```text
scATAC-seq dataset          scRNA-seq dataset
        |                          |
        v                          v
Chromatin QC                 RNA QC
        |                          |
        v                          v
Peak identification          Gene expression
        |                          |
        v                          v
Cell clustering              Cell clustering
        |                          |
        v                          v
Cell annotation              Cell annotation
        |                          |
        +------------+-------------+
                     |
                     v
           Compare cell populations
                     |
                     v
        Integrate regulatory information
                     |
                     v
          Interpret candidate pathways
```

---

## 11. Gene Activity Scores

scATAC-seq measures chromatin accessibility rather than gene expression.

However, gene activity scores can be estimated from accessibility around gene regions.

These scores provide an approximate indication of regulatory accessibility associated with a gene.

### 11.1 What is a gene activity score?

A gene activity score estimates accessibility around a gene using information from genomic regions such as:

- Promoters.
- Gene bodies.
- Nearby regulatory regions, depending on the method.

It provides an approximate gene-associated accessibility measurement.

### 11.2 Calculate gene activity using Signac

```r
gene.activities <- GeneActivity(
  object = seurat_obj
)
```

This requires suitable gene annotations and a correctly configured chromatin assay.

### 11.3 Add the gene activity assay

```r
seurat_obj[["ACTIVITY"]] <- CreateAssayObject(
  counts = gene.activities
)
```

### 11.4 Normalise the activity assay

```r
DefaultAssay(seurat_obj) <- "ACTIVITY"

seurat_obj <- NormalizeData(
  seurat_obj
)
```

### 11.5 Visualise a gene activity score

```r
FeaturePlot(
  seurat_obj,
  features = "GENE_NAME"
)
```

Replace `GENE_NAME` with a feature available in the activity assay.

### 11.6 Important limitation

Gene activity scores are not equivalent to RNA expression measurements.

They are estimates derived from chromatin accessibility.

Use scRNA-seq measurements when direct transcript abundance is required.

---

## 12. Integrating Gene Activity With scRNA-seq

Gene activity scores can be compared with RNA expression profiles.

For example:

```text
Gene A:

scATAC gene activity:
High in Cell Type A

scRNA gene expression:
High in Cell Type A
```

This is consistent with a relationship between accessible regulatory regions and gene expression.

Another possible result is:

```text
Gene B:

scATAC gene activity:
High in Cell Type A

scRNA gene expression:
Low in Cell Type A
```

Possible explanations include:

- The gene is transcriptionally inactive despite accessible regulatory regions.
- The regulatory regions are primed for future activity.
- The gene activity score is influenced by nearby accessibility.
- Additional transcriptional regulators are required.

Do not assume that gene activity scores and RNA expression must always agree.

---

## 13. Biological Interpretation Across Developmental Stages

scATAC-seq is particularly useful for studying changes in chromatin accessibility during development.

During development, cells acquire distinct identities through changes in gene regulation.

These changes are associated with alterations in transcription factor activity and chromatin organisation.

### 13.1 Early developmental stages

Early developmental cells may show accessible regions associated with:

- Cell identity establishment.
- Pluripotency-related regulatory programmes.
- Early lineage specification.
- Developmental signalling pathways.

### 13.2 Differentiation

During differentiation:

- Some regulatory regions become more accessible.
- Other regions lose accessibility.
- Different transcription factor motifs may become enriched.
- Gene-associated accessibility patterns may change.

These changes can accompany the establishment of lineage-specific transcriptional programmes.

### 13.3 Mature cell populations

Differentiated cell populations may maintain characteristic chromatin accessibility patterns associated with their specialised functions.

### 13.4 Example developmental comparison

Consider a hypothetical comparison between two developmental stages:

```text
Early developmental cells:
Higher accessibility at Peak A

Later developmental cells:
Higher accessibility at Peak B
```

Further analysis may reveal:

- Peak A contains a motif associated with an early developmental transcription factor.
- Peak B contains a motif associated with a differentiation-related factor.
- Peak A is linked to Gene A.
- Peak B is linked to Gene B.

This may suggest a change in regulatory programmes during development.

These are candidate regulatory interpretations and require additional evidence.

---

## 14. Biological Interpretation Across Experimental Conditions

scATAC-seq can also be used to study changes caused by experimental treatments or biological conditions.

Example:

```text
Control:
Peak 1 - Accessible
Peak 2 - Less accessible

Treatment:
Peak 1 - Less accessible
Peak 2 - More accessible
```

Possible interpretations include:

- Treatment-associated changes in chromatin accessibility.
- Altered regulatory element usage.
- Changes in transcription factor-associated accessibility.
- Changes in cellular state.

### 14.1 Avoid confusing cell composition with regulatory change

Suppose treatment increases the proportion of one cell type.

If all cells are analysed together, the observed accessibility difference may simply reflect the increased abundance of that cell type.

To investigate cell-intrinsic changes:

1. Annotate cell types.
2. Compare equivalent cell populations.
3. Preserve sample-level replication.
4. Account for technical variation.
5. Examine cell-composition changes separately.

This distinction is important in developmental and disease studies.

---

## 15. Integrating Multiple Layers of Evidence

A strong regulatory hypothesis should ideally be supported by several independent observations.

Consider the following example:

```text
Observation 1:
A genomic peak is accessible in Cell Type A.

Observation 2:
The peak is differentially accessible between conditions.

Observation 3:
A transcription factor motif is present in the peak.

Observation 4:
chromVAR indicates higher motif-associated accessibility.

Observation 5:
The peak is associated with Gene A expression.

Observation 6:
Gene A is expressed in Cell Type A.
```

Together, these observations support a candidate regulatory model.

However, each result has limitations.

| Evidence | What it supports | What it does not prove |
|---|---|---|
| Accessible peak | Chromatin accessibility | Enhancer function |
| Differential accessibility | Group-associated accessibility change | Gene activation |
| Motif enrichment | Motif overrepresentation | Actual TF binding |
| chromVAR | Motif-associated accessibility variation | TF protein activity |
| Peak-to-gene link | Candidate accessibility-expression association | Direct regulation |
| Gene expression | Transcriptional output | Which regulatory element caused it |

The strongest interpretation comes from combining evidence without overstating what any individual method demonstrates.

---

## 16. Building a Regulatory Network

The combined results can be represented as a candidate regulatory network.

A simple network may contain:

- Transcription factors.
- Accessible regulatory peaks.
- Target genes.
- Candidate relationships between these components.

### 16.1 Conceptual regulatory network

```text
Transcription Factor X
          |
          v
Candidate DNA motif
          |
          v
Accessible Peak 1
          |
          v
Candidate regulatory link
          |
          v
Gene A
```

This represents a proposed regulatory relationship.

### 16.2 More complex network

```text
TF X ------> Peak 1 ------> Gene A
  |
  +--------> Peak 2 ------> Gene B

TF Y ------> Peak 3 ------> Gene C
```

In real datasets:

- One transcription factor may be associated with many regulatory regions.
- One gene may be influenced by multiple regulatory elements.
- One regulatory region may potentially affect multiple genes.
- Multiple transcription factors may cooperate at the same regulatory region.

### 16.3 Network interpretation

A regulatory network can help generate hypotheses about:

- Cell identity.
- Differentiation.
- Developmental signalling.
- Condition-associated changes.
- Potential master regulatory factors.

Computationally inferred networks should be labelled as candidate networks unless supported by functional evidence.

---

## 17. Visualising Integrated Results

Several plots can be used to summarise the integrated analysis.

### 17.1 UMAP

Shows the distribution of cells based on a reduced-dimensionality representation.

```r
DimPlot(
  seurat_obj,
  group.by = "cell_type",
  label = TRUE
)
```

### 17.2 FeaturePlot

Displays a feature such as accessibility, gene activity or motif deviation across cells.

```r
FeaturePlot(
  seurat_obj,
  features = "GENE_NAME"
)
```

The selected feature must exist in the active assay.

### 17.3 CoveragePlot

Displays genomic accessibility and expression patterns around a selected region.

```r
CoveragePlot(
  object = seurat_obj,
  region = "GENE_NAME",
  group.by = "cell_type"
)
```

### 17.4 Heatmaps

Heatmaps can summarise accessibility patterns across selected peaks and cell populations.

They are useful for identifying groups of peaks with similar accessibility profiles.

### 17.5 Motif enrichment plots

These plots summarise transcription factor motifs enriched in selected accessible regions.

### 17.6 Regulatory link plots

These visualisations display candidate relationships between accessible peaks and genes.

Use multiple visualisations to support interpretation rather than relying on a single plot.

---

## 18. Common Problems and Troubleshooting

### Problem 1: Different analyses produce conflicting results

Possible causes:

- Different cell populations.
- Different statistical methods.
- Different background regions.
- Technical variation.
- Different assay characteristics.
- Insufficient biological replication.

Possible solutions:

- Confirm that the same cells and samples are being compared.
- Review the statistical design.
- Inspect individual genomic regions.
- Compare independent evidence.
- Report disagreements rather than forcing a single interpretation.

### Problem 2: Motif enrichment does not match chromVAR

These methods answer different questions.

Motif enrichment evaluates overrepresentation in a selected peak set.

chromVAR estimates motif-associated accessibility deviations across cells.

Differences between the results are not necessarily errors.

### Problem 3: Gene activity does not match RNA expression

Possible causes:

- Gene activity is only an accessibility-derived estimate.
- Regulatory regions may be accessible without active transcription.
- Expression may be regulated by additional factors.
- Cell populations may differ between assays.

Use direct RNA measurements when evaluating transcript abundance.

### Problem 4: Peak-to-gene links are inconsistent

Possible causes:

- Correlations driven by cell identity.
- Limited numbers of cells.
- Weak biological variation.
- Incorrect genomic annotations.
- Different cell compositions.

Possible solutions:

- Examine links within relevant cell populations.
- Check gene and peak annotations.
- Review sample metadata.
- Consider independent chromatin interaction evidence.

### Problem 5: Different conditions show large cell-composition changes

Possible causes:

- Treatment effects on cell survival.
- Changes in proliferation.
- Developmental progression.
- Changes in cell differentiation.

Analyse cell proportions separately from within-cell-type chromatin accessibility.

---

## 19. Best Practices for Integrative scATAC-seq Analysis

1. Begin with reliable cell-level quality control.
2. Confirm the reference genome and peak coordinates.
3. Use appropriate peak sets for cross-sample comparisons.
4. Preserve biological sample information.
5. Annotate cell populations carefully.
6. Analyse cell-type-specific accessibility where appropriate.
7. Interpret motif enrichment as sequence-based evidence.
8. Use chromVAR for motif-associated accessibility variation.
9. Use peak-to-gene linking to generate candidate regulatory relationships.
10. Distinguish gene activity estimates from measured RNA expression.
11. Integrate independent datasets carefully.
12. Consider cell composition and batch effects.
13. Use multiple forms of evidence to support regulatory hypotheses.
14. Avoid claiming direct TF binding or enhancer function from accessibility alone.
15. Validate important findings experimentally.

---

## 20. Reporting an Integrated scATAC-seq Study

A scientific report should describe the complete analysis workflow.

### 20.1 Experimental information

Include:

- Organism.
- Tissue or biological material.
- Experimental conditions.
- Developmental stage, where relevant.
- Number of biological replicates.
- Sequencing platform.
- Reference genome.

### 20.2 Quality control

Report:

- Cell filtering criteria.
- Fragment counts.
- TSS enrichment.
- Fraction of reads in peaks.
- Duplicate and nucleosomal fragment metrics, where applicable.
- Number of cells retained.

### 20.3 Accessibility analysis

Report:

- Peak-calling method.
- Peak set construction.
- Accessibility matrix generation.
- Dimensionality reduction.
- Clustering and annotation.
- Differential accessibility method.

### 20.4 Regulatory analysis

Report:

- Motif database and version.
- Motif enrichment method.
- chromVAR settings.
- Peak-to-gene linking method.
- Genomic distance parameters.
- Background selection.
- Statistical thresholds.

### 20.5 Integration

Report:

- scRNA-seq integration strategy.
- Cell annotation method.
- Gene activity calculation, if performed.
- Sample and batch information.
- Candidate regulatory relationships.

### 20.6 Biological interpretation

Discuss:

- Cell-type-specific regulatory programmes.
- Differentially accessible regions.
- Candidate transcription factors.
- Potential target genes.
- Developmental or condition-associated changes.
- Limitations and validation status.

---

## 21. Reproducibility Checklist

```text
Experimental design
[ ] Organism and tissue
[ ] Developmental stage or condition
[ ] Biological replicate information
[ ] Sequencing platform

Reference and processing
[ ] Genome assembly
[ ] Reference genome source
[ ] Fragment file generation
[ ] Peak-calling method
[ ] Peak set used

Quality control
[ ] Cell filtering thresholds
[ ] TSS enrichment
[ ] Fraction of reads in peaks
[ ] Fragment depth
[ ] Number of retained cells

Cell analysis
[ ] Normalisation method
[ ] Dimensionality reduction
[ ] Clustering method
[ ] Cell annotation

Regulatory analysis
[ ] Differential accessibility method
[ ] Motif database and version
[ ] chromVAR version
[ ] Peak-to-gene linking method
[ ] Gene annotation source
[ ] Background selection

Integration
[ ] scRNA-seq integration method
[ ] Gene activity method
[ ] Sample-level comparisons
[ ] Batch and confounding assessment

Reporting
[ ] Statistical thresholds
[ ] Software versions
[ ] Biological interpretation
[ ] Limitations
[ ] Experimental validation status
```

---

## 22. Key Takeaways

- Integrative scATAC-seq analysis combines multiple analytical layers to understand chromatin regulation.
- Peak calling identifies accessible genomic regions.
- Differential accessibility identifies regions that change between groups.
- Motif analysis identifies potential transcription factor recognition sites.
- chromVAR measures motif-associated accessibility variation across cells.
- Peak-to-gene linking identifies candidate regulatory relationships.
- Gene activity scores estimate gene-associated accessibility rather than directly measuring RNA.
- scRNA-seq provides complementary gene-expression information.
- Cell composition and biological replication must be considered.
- Regulatory networks generated from computational data represent hypotheses.
- Strong biological conclusions require independent evidence and experimental validation.

---

## 23. References and Documentation

1. Signac Documentation: https://stuartlab.org/signac/
2. Seurat Documentation: https://satijalab.org/seurat/
3. chromVAR Documentation: https://greenleaflab.github.io/chromVAR/
4. JASPAR Database: https://jaspar.genereg.net/
5. ENCODE Project: https://www.encodeproject.org/
6. Bioconductor: https://www.bioconductor.org/
7. Satija R et al. (2015). Spatial reconstruction of single-cell gene expression data. *Nature Biotechnology*.
8. Stuart T et al. (2019). Comprehensive Integration of Single-Cell Data. *Cell*.
9. Schep AN et al. (2017). chromVAR: Inferring transcription-factor-associated accessibility from single-cell epigenomic data. *Nature Methods*.
10. Stuart T et al. (2021). Single-cell chromatin state analysis with Signac. *Nature Methods*.
