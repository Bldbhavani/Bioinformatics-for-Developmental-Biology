
# 1. Introduction to Single-Cell Data Integration and Batch Effects

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the purpose of single-cell data integration.
- Explain what batch effects are.
- Identify common sources of technical variation.
- Distinguish batch effects from biological variation.
- Understand why multiple single-cell datasets may need integration.
- Recognise the risks of overcorrection.
- Understand the major approaches used for single-cell integration.
- Identify situations in which integration is and is not appropriate.

---

## 2. Introduction to single-cell data integration

Single-cell RNA sequencing experiments are often performed using multiple samples, sequencing runs, experimental batches or datasets.

Although these datasets may contain similar cell populations, their gene-expression measurements can differ because of technical factors.

For example, two samples collected from the same tissue may have been:

- Processed on different days.
- Prepared by different researchers.
- Sequenced in separate sequencing runs.
- Generated using different reagent batches.
- Processed using different library preparation protocols.

These technical differences can introduce variation that is unrelated to the underlying biological question.

Single-cell data integration refers to computational approaches used to combine datasets while accounting for unwanted technical differences and preserving meaningful biological variation.

### Example

Imagine that two groups of cells are collected from the same tissue.

- Dataset A: Control samples.
- Dataset B: Treatment samples.

If the control samples are processed in one batch and the treatment samples in another, technical differences may become mixed with treatment-related differences.

A computational analysis may then separate cells according to batch rather than their biological identity.

Integration methods attempt to reduce these unwanted differences.

---

## 3. What is a batch effect?

A batch effect is systematic variation introduced by technical or experimental differences between groups of samples.

It can occur when samples are processed, measured or sequenced under different conditions.

### Common sources of batch effects

| Source | Example |
|---|---|
| Experimental day | Samples processed on different days |
| Researcher | Different people perform sample preparation |
| Reagent batch | Different reagent lots are used |
| Library preparation | Different preparation kits or protocols |
| Sequencing run | Samples sequenced in separate runs |
| Instrument | Different sequencing instruments |
| Laboratory | Samples processed in different laboratories |
| Sample handling | Differences in storage or processing time |

### Why batch effects matter

Batch effects can influence:

- Gene-expression measurements.
- Cell clustering.
- Dimensionality reduction.
- Cell-type identification.
- Differential-expression analysis.
- Identification of biological pathways.

If batch effects are not recognised, technical variation may be mistaken for biological variation.

---

## 4. Biological variation versus technical variation

One of the most important steps in integration is distinguishing biological differences from technical differences.

### Biological variation

Biological variation reflects genuine differences between cells, samples or experimental conditions.

Examples include:

- Different cell types.
- Different cell states.
- Developmental stages.
- Disease-associated changes.
- Treatment responses.
- Differences between individuals.

### Technical variation

Technical variation arises from experimental or measurement procedures.

Examples include:

- Sequencing depth.
- Library preparation differences.
- Reagent batches.
- Instrument variation.
- Differences in sample processing.

### Comparison

| Feature | Biological variation | Technical variation |
|---|---|---|
| Origin | Biological processes | Experimental procedures |
| Example | Treatment-induced gene expression | Different sequencing runs |
| Biological meaning | May contain the signal of interest | Usually unwanted |
| Analysis objective | Preserve | Reduce when appropriate |

### Important

Not all differences between datasets are batch effects.

A difference may represent genuine biology.

Integration should not remove meaningful biological variation simply because it makes datasets look more similar.

---

## 5. Why integrate single-cell datasets?

Integration is useful when combining datasets that contain shared biological populations but also contain unwanted technical differences.

### Main objectives

1. Align corresponding cell populations across datasets.
2. Reduce unwanted technical variation.
3. Improve comparisons between datasets.
4. Support joint clustering and visualisation.
5. Identify shared and dataset-specific cell populations.
6. Improve the interpretation of multi-sample experiments.

### Example

Suppose a study contains three independent samples:

```text
Sample 1: Control
Sample 2: Control
Sample 3: Treatment
```

Each sample may contain:

- Epithelial cells.
- Fibroblasts.
- Endothelial cells.
- Immune cells.

However, sample-specific technical variation may cause the same cell type to form separate clusters.

Integration can help align corresponding populations across samples.

### Before integration

```text
Sample 1 epithelial cells --> Cluster A

Sample 2 epithelial cells --> Cluster B

Sample 3 epithelial cells --> Cluster C
```

The cells may be biologically similar but separated because of technical differences.

### After appropriate integration

```text
              Epithelial cells
             /       |       \
        Sample 1  Sample 2  Sample 3
```

Corresponding populations may become better aligned.

This is a conceptual illustration, not a guaranteed outcome.

---

## 6. What happens when datasets are not integrated?

Consider a single-cell experiment containing multiple samples.

If technical differences are substantial, cells may cluster according to sample identity.

### Example

| Cluster | Main sample contribution |
|---|---|
| Cluster 0 | Mostly Sample 1 |
| Cluster 1 | Mostly Sample 2 |
| Cluster 2 | Mostly Sample 3 |

This pattern may indicate sample-associated variation.

However, it does not prove that batch effects are responsible.

The samples may also differ biologically.

### Potential consequences

- The same cell type may appear in several clusters.
- Similar cells may fail to group together.
- Cell-type annotation may become more difficult.
- Dataset comparisons may become misleading.
- Technical differences may dominate principal components.

### Visual inspection

A UMAP coloured by sample can help identify sample-associated patterns.

Seurat:

```r
DimPlot(
    seurat_object,
    reduction = "umap",
    group.by = "sample_id"
)
```

Scanpy:

```python
sc.pl.umap(
    adata,
    color="sample_id"
)
```

### Interpretation

If cells separate strongly by sample, investigate:

- Whether sample processing differed.
- Whether sequencing depth varies.
- Whether cell quality differs.
- Whether the samples represent different biological conditions.
- Whether the experimental design confounds sample and batch.

Do not immediately apply an integration method without investigating the source of variation.

---

## 7. Batch effects in dimensionality reduction

Principal component analysis (PCA) identifies major directions of variation in gene-expression data.

If batch-associated variation is strong, some principal components may capture technical differences.

### Example

```text
Gene expression matrix
          |
          v
          PCA
          |
          v
Technical variation dominates
          |
          v
Cells separate by batch
```

A PCA plot can help reveal this pattern.

Seurat:

```r
DimPlot(
    seurat_object,
    reduction = "pca",
    group.by = "sample_id"
)
```

Scanpy:

```python
sc.pl.pca(
    adata,
    color="sample_id"
)
```

### Important

PCA separation by sample does not automatically indicate a batch effect.

Samples may contain genuine biological differences.

Additional metadata and experimental knowledge are necessary to interpret the pattern.

---

## 8. Integration versus batch correction

These terms are related but are not always interchangeable.

### Data integration

Integration refers broadly to combining datasets so that corresponding biological populations can be compared or analysed together.

It may involve:

- Identifying shared cell populations.
- Finding corresponding cells across datasets.
- Aligning datasets in a common representation.
- Constructing an integrated low-dimensional space.

### Batch correction

Batch correction refers to reducing unwanted technical differences associated with known batches or other technical factors.

It may involve:

- Statistical adjustment.
- Latent-variable modelling.
- Feature correction.
- Alignment of cell representations.

### Comparison

| Data integration | Batch correction |
|---|---|
| Combines datasets | Reduces unwanted technical variation |
| Can align shared populations | Can adjust batch-associated differences |
| Often supports joint analysis | May be one component of integration |
| May use corrected representations | May use statistical or computational correction |

Many integration methods perform both functions.

The precise meaning depends on the method and the data representation being corrected.

---

## 9. Common single-cell integration approaches

Several methods have been developed for integrating single-cell datasets.

### 9.1 Seurat integration

Seurat provides an integration workflow based on identifying shared anchors between datasets.

Anchors represent pairs of cells that are considered to correspond across datasets.

These anchors are used to construct an integrated representation.

Main steps:

1. Split or prepare datasets.
2. Normalise datasets.
3. Identify integration features.
4. Find integration anchors.
5. Integrate datasets.
6. Perform downstream dimensionality reduction and clustering.

Seurat documentation:

https://satijalab.org/seurat/articles/integration_introduction

### 9.2 Harmony

Harmony is an algorithm designed to correct batch-associated variation in low-dimensional representations.

It is commonly applied to PCA embeddings.

Main idea:

- Start with a low-dimensional representation.
- Identify batch-associated structure.
- Adjust the representation iteratively.
- Produce a corrected embedding for downstream analysis.

Harmony documentation:

https://portals.broadinstitute.org/harmony/

### 9.3 Scanorama

Scanorama identifies shared populations across datasets and aligns datasets using a panorama-based integration approach.

It is commonly used in Python single-cell workflows.

Documentation:

https://github.com/brianhie/scanorama

### 9.4 fastMNN

Fast mutual nearest neighbours (fastMNN) identifies mutual nearest-neighbour cell pairs across datasets.

These correspondences are used to estimate and correct batch-associated differences.

It is available through the `batchelor` Bioconductor package.

Documentation:

https://bioconductor.org/packages/batchelor/

### 9.5 scVI

scVI uses a probabilistic deep generative model to learn latent representations of single-cell gene-expression data.

It can model technical variation and support integration across datasets.

Documentation:

https://docs.scvi-tools.org/

### Summary

| Method | Main approach | Common environment |
|---|---|---|
| Seurat integration | Shared anchors | R |
| Harmony | Iterative embedding correction | R / Python |
| Scanorama | Dataset alignment | Python |
| fastMNN | Mutual nearest neighbours | R |
| scVI | Probabilistic deep generative modelling | Python |

Different methods have different assumptions, strengths and limitations.

There is no universally best integration method for every dataset.

---

## 10. When should integration be performed?

Integration is not automatically necessary for every single-cell experiment.

It is most useful when multiple datasets need to be compared or jointly analysed and technical differences are present.

### Situations where integration may be useful

- Combining multiple sequencing runs.
- Combining samples from different experimental batches.
- Combining datasets generated by different laboratories.
- Jointly analysing control and treatment samples.
- Comparing datasets generated using similar or different protocols.
- Combining compatible reference datasets.

### Situations where integration may not be necessary

- A single dataset with minimal technical variation.
- A study where sample-specific biological differences are the primary research question.
- Analyses where integration could obscure meaningful condition effects.
- Datasets with incompatible experimental designs or feature definitions.

### Important

Integration should be guided by the research question and experimental design.

Do not integrate datasets simply because an integration function is available.

---

## 11. The risk of overcorrection

Overcorrection occurs when an integration method removes genuine biological differences along with unwanted technical variation.

This is one of the most important limitations of batch correction.

### Example

Suppose a treatment induces a genuine transcriptional change in fibroblasts.

If treatment and control samples are strongly associated with different batches, an integration method may incorrectly treat part of the treatment-associated signal as technical variation.

The resulting representation may hide the genuine treatment effect.

### Possible consequences

- Distinct cell populations become artificially similar.
- Genuine condition-specific cell states are lost.
- Rare populations become difficult to identify.
- Biological differences are underestimated.
- Downstream conclusions become misleading.

### How to reduce overcorrection

1. Understand the experimental design.
2. Identify which variables represent known technical batches.
3. Identify which variables represent biological conditions.
4. Check whether biological groups are represented across batches.
5. Compare results before and after integration.
6. Validate known cell-type markers.
7. Examine condition-associated biological signals.
8. Avoid treating visual mixing as the only measure of success.

---

## 12. The problem of confounding between batch and condition

A particularly difficult situation occurs when batch and biological condition are completely confounded.

### Example

| Sample | Condition | Batch |
|---|---|---|
| Sample 1 | Control | Batch 1 |
| Sample 2 | Control | Batch 1 |
| Sample 3 | Treatment | Batch 2 |
| Sample 4 | Treatment | Batch 2 |

Here:

- All control samples belong to Batch 1.
- All treatment samples belong to Batch 2.

The experiment cannot independently distinguish the effect of treatment from the effect of batch using these data alone.

### Why is this a problem?

Any difference between the two groups could be caused by:

- Treatment.
- Batch.
- A combination of both.

A computational correction cannot reliably recover information that the experimental design did not provide.

### Better experimental design

Whenever possible, distribute biological conditions across batches.

Example:

| Sample | Condition | Batch |
|---|---|---|
| Sample 1 | Control | Batch 1 |
| Sample 2 | Treatment | Batch 1 |
| Sample 3 | Control | Batch 2 |
| Sample 4 | Treatment | Batch 2 |

This allows batch and condition effects to be examined more independently.

### Key lesson

Integration cannot compensate for every experimental-design limitation.

Balanced experimental design is essential.

---

## 13. Metadata required for integration

Before integrating datasets, prepare a consistent metadata table.

Useful columns include:

```text
cell_id
sample_id
condition
batch
donor
tissue
technology
```

### Example metadata

| Cell ID | Sample ID | Condition | Batch |
|---|---|---|---|
| Cell_001 | Sample_1 | Control | Batch_1 |
| Cell_002 | Sample_1 | Control | Batch_1 |
| Cell_003 | Sample_2 | Treatment | Batch_1 |
| Cell_004 | Sample_3 | Control | Batch_2 |
| Cell_005 | Sample_4 | Treatment | Batch_2 |

This is an illustrative metadata structure.

### Important checks

- Every cell should have a valid sample ID.
- Every sample should have the correct condition.
- Batch labels should be consistent.
- Missing metadata should be investigated.
- Biological and technical variables should be clearly distinguished.
- Cell barcodes should remain uniquely identifiable across datasets.

---

## 14. A general integration workflow

The overall process can be represented as follows:

```text
Dataset 1          Dataset 2          Dataset 3
    |                  |                  |
    v                  v                  v
QC and preprocessing for each dataset
    |                  |                  |
    +------------------+------------------+
                       |
                       v
              Metadata harmonisation
                       |
                       v
             Identify batch variables
                       |
                       v
             Choose integration method
                       |
                       v
                Integrate datasets
                       |
                       v
             Evaluate integration
                       |
                       v
            Dimensionality reduction
                       |
                       v
             Clustering and annotation
                       |
                       v
              Biological interpretation
```

The exact order of dimensionality reduction and integration depends on the selected method.

Some methods integrate low-dimensional representations, while others operate on gene-expression features or learn latent representations.

---

## 15. Evaluating integration quality

A successful integration should reduce unwanted technical differences while preserving meaningful biological structure.

### 15.1 Visualise by batch

```r
DimPlot(
    integrated_object,
    group.by = "batch"
)
```

This helps inspect whether corresponding populations show improved mixing across batches.

### 15.2 Visualise by condition

```r
DimPlot(
    integrated_object,
    group.by = "condition"
)
```

Check whether meaningful condition-associated structure remains.

### 15.3 Visualise by cell type

```r
DimPlot(
    integrated_object,
    group.by = "cell_type",
    label = TRUE
)
```

Check whether known biological populations remain identifiable.

### 15.4 Review marker expression

```r
FeaturePlot(
    integrated_object,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1"
    )
)
```

Known markers should remain biologically interpretable.

### Important

Good integration does not necessarily mean that every batch should mix completely.

Some populations may genuinely be present in only one dataset.

Integration quality should be assessed using both technical and biological evidence.

---

## 16. Integrated data and differential-expression analysis

A common mistake is to assume that the integrated expression representation should automatically be used for differential-expression testing.

Integration methods may generate corrected embeddings or corrected expression representations that are intended for alignment and visualisation.

For formal differential-expression analysis, use an appropriate expression count matrix and statistical model.

For replicate-aware condition comparisons:

- Preserve raw counts.
- Retain sample-level metadata.
- Aggregate counts by sample and cell type when using pseudobulk.
- Account for the experimental design.
- Include batch in the model only when it is estimable and scientifically appropriate.

For example, a DESeq2 design may include batch:

```r
design = ~ batch + condition
```

This design is appropriate only when batch and condition are not completely confounded and the design matrix is estimable.

### Important

Integration and differential-expression analysis answer different questions.

- Integration helps align datasets.
- Differential expression tests gene-expression differences between biological groups.

Do not substitute one for the other.

---

## 17. Common mistakes to avoid

1. Integrating datasets without understanding their experimental design.
2. Assuming all sample differences are technical.
3. Removing genuine biological variation.
4. Using batch correction when batch and condition are completely confounded.
5. Judging integration only by UMAP appearance.
6. Ignoring cell-type-specific biological differences.
7. Forgetting to harmonise metadata.
8. Reusing non-unique cell barcodes across datasets.
9. Performing differential expression using an inappropriate corrected representation.
10. Assuming that integration automatically improves every downstream analysis.

---

## 18. Practical exercise

Consider three single-cell RNA-seq datasets collected from the same tissue.

- Dataset A: Control samples, Batch 1.
- Dataset B: Treatment samples, Batch 1.
- Dataset C: Control and treatment samples, Batch 2.

### Exercise 1: Identify potential batch effects

List the technical factors that could differ between the datasets.

### Exercise 2: Prepare metadata

Create a metadata table containing:

- Cell ID.
- Sample ID.
- Condition.
- Batch.
- Cell type.

### Exercise 3: Visualise the unintegrated data

Generate:

- PCA coloured by batch.
- UMAP coloured by batch.
- UMAP coloured by condition.

### Exercise 4: Interpret the results

Ask:

- Do cells separate by batch?
- Do cells separate by condition?
- Are there biological populations shared across datasets?
- Could batch and condition be confounded?

### Exercise 5: Select an integration method

Choose one method from:

- Seurat.
- Harmony.
- Scanorama.
- fastMNN.
- scVI.

Explain why it is appropriate for the dataset.

### Exercise 6: Evaluate integration

Compare the results before and after integration.

Review:

- Batch mixing.
- Cell-type preservation.
- Marker expression.
- Condition-associated biological differences.

Do not assume that improved visual mixing alone demonstrates successful integration.

---

## 19. Self-assessment questions

1. What is single-cell data integration?
2. What is a batch effect?
3. List five common sources of batch effects.
4. How does technical variation differ from biological variation?
5. Why can batch effects influence clustering?
6. What is the difference between integration and batch correction?
7. What are integration anchors in Seurat?
8. What is the basic principle of Harmony?
9. What is mutual nearest-neighbour matching?
10. What is overcorrection?
11. Why is complete confounding between batch and condition problematic?
12. Why should integration quality be assessed using biological markers?
13. Should integrated expression values automatically be used for differential-expression testing?
14. Why is experimental design important for successful integration?

---

## 20. Key points to remember

- Single-cell integration combines datasets for joint analysis.
- Batch effects are systematic technical differences between experimental groups.
- Technical and biological variation must be distinguished.
- Integration can improve the alignment of shared cell populations.
- Seurat, Harmony, Scanorama, fastMNN and scVI are commonly used approaches.
- No integration method is universally best.
- Overcorrection can remove genuine biological signals.
- Complete confounding between batch and condition cannot be reliably resolved by computational correction alone.
- Metadata harmonisation is essential.
- Integration quality must be evaluated using both technical and biological evidence.
- Corrected representations intended for integration should not automatically replace raw counts for differential-expression analysis.

---

## 21. References and further reading

1. Seurat integration documentation:
   https://satijalab.org/seurat/articles/integration_introduction

2. Harmony:
   Korsunsky I et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods*.
   https://doi.org/10.1038/s41592-019-0619-0

3. Scanorama:
   Hie B et al. (2019). Efficient integration of heterogeneous single-cell transcriptomes using Scanorama. *Nature Biotechnology*.
   https://doi.org/10.1038/s41587-019-0113-3

4. fastMNN:
   Haghverdi L et al. (2018). Batch effects in single-cell RNA-sequencing data are corrected by matching mutual nearest neighbors. *Nature Biotechnology*.
   https://doi.org/10.1038/nbt.4091

5. scVI:
   Lopez R et al. (2018). Deep generative modeling for single-cell transcriptomics. *Nature Methods*.
   https://doi.org/10.1038/s41592-018-0229-2

6. Scanpy documentation:
   https://scanpy.readthedocs.io/

7. Bioconductor batchelor:
   https://bioconductor.org/packages/batchelor/
