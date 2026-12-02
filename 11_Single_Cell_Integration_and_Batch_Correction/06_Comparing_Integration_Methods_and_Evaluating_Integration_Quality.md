
# 6. Comparing Single-Cell Integration Methods and Evaluating Integration Quality

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the differences between major single-cell integration methods.
- Compare Seurat CCA, RPCA and Harmony.
- Understand the importance of batch mixing and biological conservation.
- Evaluate integration using visual and quantitative approaches.
- Understand common integration evaluation metrics.
- Identify overcorrection and undercorrection.
- Select an appropriate integration method for a dataset.
- Document and report integration results.

---

## 2. Why compare integration methods?

Single-cell RNA-seq experiments often involve multiple samples, batches, sequencing runs or experimental conditions.

These datasets may contain technical differences that affect gene-expression measurements.

Integration methods aim to reduce unwanted technical variation while preserving genuine biological differences.

However, different integration methods use different mathematical approaches.

Their performance can depend on:

- Number of cells.
- Number of datasets.
- Similarity between datasets.
- Strength of batch effects.
- Biological diversity.
- Number of shared cell populations.
- Experimental design.

Therefore, one integration method should not automatically be considered the best for every dataset.

### Main integration methods covered

| Method | Main approach |
|---|---|
| Seurat CCA | Identifies anchors using canonical correlation analysis |
| Seurat RPCA | Identifies anchors using reciprocal PCA |
| Harmony | Corrects low-dimensional embeddings |
| Seurat v5 integration | Provides a layer-based framework supporting multiple integration methods |

---

## 3. Understanding the two main objectives of integration

Integration quality should be evaluated using two important objectives.

### 3.1 Batch removal

Batch removal measures whether unwanted technical differences have been reduced.

For example, suppose three samples contain the same epithelial cell population.

Before correction, cells may separate according to sample because of technical variation.

After correction, corresponding epithelial cells should be better aligned across samples.

### 3.2 Biological conservation

Biological conservation measures whether genuine biological differences remain.

For example, an experiment may contain:

- Epithelial cells.
- Fibroblasts.
- Endothelial cells.
- Immune cells.

A good integration should preserve these biologically distinct populations.

### The balance

```text
                 Integration quality
                         |
              +----------+----------+
              |                     |
              v                     v
         Batch removal       Biological conservation
              |                     |
              v                     v
      Reduce technical       Preserve cell identities
         variation           and biological signals
              |                     |
              +----------+----------+
                         |
                         v
              Reliable integrated data
```

### Important

Successful integration does not mean that all cells should become identical or completely mixed.

The objective is to remove unwanted technical variation without eliminating meaningful biological variation.

---

## 4. Comparing CCA, RPCA and Harmony

### 4.1 Canonical correlation analysis (CCA)

CCA is used in Seurat anchor-based integration.

It identifies correlated patterns of variation across datasets.

These patterns help identify corresponding cells between datasets.

Typical workflow:

```r
anchors_cca <- FindIntegrationAnchors(
    object.list = object.list,
    anchor.features = integration_features,
    reduction = "cca",
    dims = 1:30
)

integrated_cca <- IntegrateData(
    anchorset = anchors_cca,
    dims = 1:30
)
```

Characteristics:

- Uses canonical correlation analysis.
- Identifies integration anchors.
- Can align datasets with substantial differences.
- May require more computational resources than RPCA in some settings.
- Requires evaluation for potential overcorrection.

### 4.2 Reciprocal PCA (RPCA)

RPCA uses PCA representations calculated independently for each dataset.

Reciprocal projections help identify corresponding cells.

Typical workflow:

```r
anchors_rpca <- FindIntegrationAnchors(
    object.list = object.list,
    anchor.features = integration_features,
    reduction = "rpca",
    dims = 1:30
)

integrated_rpca <- IntegrateData(
    anchorset = anchors_rpca,
    dims = 1:30
)
```

Characteristics:

- Uses reciprocal PCA projections.
- Often computationally efficient.
- Can provide conservative alignment.
- Often suitable for datasets with broadly similar cell populations.
- May be less effective when datasets are highly dissimilar.

### 4.3 Harmony

Harmony corrects low-dimensional embeddings using batch or covariate information.

Typical workflow:

```r
combined <- RunHarmony(
    object = combined,
    group.by.vars = "batch",
    reduction = "pca",
    dims.use = 1:30
)
```

Characteristics:

- Works on low-dimensional embeddings.
- Uses metadata to identify batch-associated variation.
- Generates a corrected dimensional reduction.
- Can be useful for large multi-sample datasets.
- Does not generate an integrated raw count matrix.

### Comparison table

| Feature | CCA | RPCA | Harmony |
|---|---|---|---|
| Main approach | Canonical correlation | Reciprocal PCA | Embedding correction |
| Input | Multiple datasets | Multiple datasets | PCA embeddings and metadata |
| Anchor identification | Yes | Yes | No Seurat anchors required |
| Main output | Integrated assay | Integrated assay | Corrected reduction |
| Computational efficiency | Can be more demanding | Often more efficient | Often efficient for large datasets |
| Biological conservation | Depends on data and parameters | Often conservative | Depends on data and parameters |
| Main function | `FindIntegrationAnchors()` | `FindIntegrationAnchors()` | `RunHarmony()` |

### Important

No method is universally superior.

The choice should be based on dataset characteristics and the biological question.

---

## 5. Understanding overcorrection and undercorrection

These are two important integration problems.

### 5.1 Undercorrection

Undercorrection occurs when unwanted technical differences remain after integration.

Example:

- The same cell type is present in three batches.
- Cells continue to separate primarily according to batch.
- Technical variation remains in the integrated representation.

Possible causes:

- Strong batch effects.
- Incorrect batch metadata.
- Poor anchor identification.
- Inappropriate integration parameters.
- Insufficient shared biological populations.

### 5.2 Overcorrection

Overcorrection occurs when integration removes genuine biological differences.

Example:

- Control and treatment samples contain different cell states.
- The integration method incorrectly aligns these distinct populations.
- Important biological differences become difficult to identify.

Possible causes:

- Incorrectly selected integration variables.
- Excessive correction.
- Inappropriate anchors.
- Strong confounding between biological condition and batch.

### Comparison

| Problem | Meaning | Possible result |
|---|---|---|
| Undercorrection | Technical differences remain | Cells separate by batch |
| Overcorrection | Biological differences are removed | Distinct cell populations become mixed |

### Important

A visually attractive UMAP does not necessarily indicate successful integration.

Always examine marker expression, sample distribution and biological context.

---

## 6. Visual evaluation of integration

Visualisation is an important first step in integration evaluation.

However, it should not be the only evaluation approach.

### 6.1 PCA before integration

Visualise the original PCA representation.

```r
DimPlot(
    combined,
    reduction = "pca",
    group.by = "batch"
)
```

This shows how cells are distributed before correction.

### 6.2 UMAP after Harmony

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "batch"
)
```

This shows batch distribution after Harmony-based analysis.

### 6.3 Visualise by condition

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "condition"
)
```

This helps examine whether biological condition-associated patterns remain visible.

### 6.4 Visualise by cell type

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "cell_type",
    label = TRUE
)
```

This helps assess whether known cell populations remain distinguishable.

### 6.5 Visualise marker expression

```r
DefaultAssay(combined) <- "RNA"

FeaturePlot(
    combined,
    features = c(
        "EPCAM",
        "COL1A1",
        "PECAM1"
    )
)
```

These are illustrative markers. Choose genes appropriate to the tissue being studied.

### What should be examined?

- Do corresponding cell populations overlap across batches?
- Are biologically distinct cell types still distinguishable?
- Are marker genes expressed in expected populations?
- Are rare cell populations retained?
- Are condition-associated patterns still interpretable?

---

## 7. Quantitative integration evaluation

Visual inspection can be subjective.

Quantitative metrics provide additional ways to assess integration.

Integration evaluation metrics are commonly grouped into two categories:

1. Batch removal metrics.
2. Biological conservation metrics.

### 7.1 Local inverse Simpson's index (LISI)

LISI evaluates the diversity of labels within a cell's local neighbourhood.

Two commonly discussed forms are:

- iLISI: integration LISI, used to assess batch mixing.
- cLISI: cell-type LISI, used to assess cell-type separation.

#### iLISI

iLISI evaluates how diverse the batch labels are among neighbouring cells.

A higher value can indicate better mixing across batches.

#### cLISI

cLISI evaluates whether neighbouring cells share the same cell-type identity.

A lower value can indicate better preservation of cell-type separation under the usual LISI formulation.

### Important

LISI values depend on the number of categories, neighbourhood settings and evaluation design.

Do not compare raw scores from unrelated datasets without considering these factors.

### 7.2 k-nearest-neighbour batch mixing

This approach examines the batch composition of each cell's nearest neighbours.

If a shared cell population is represented across several batches, good integration should generally improve local batch diversity.

However, batch mixing should only be expected where biological populations are genuinely shared.

### 7.3 Graph connectivity

Graph connectivity evaluates whether cells belonging to the same biological population remain connected in the neighbourhood graph across batches.

It can help identify whether shared populations have been fragmented by batch effects.

### 7.4 Cell-type silhouette score

Silhouette scores measure how well cells are grouped according to their labels.

For cell-type conservation, the metric evaluates whether cells assigned to the same cell type are close together relative to cells from other types.

A higher score generally indicates better separation under the chosen distance representation.

### 7.5 Summary of metrics

| Metric | Main objective | General interpretation |
|---|---|---|
| iLISI | Batch removal | Higher local batch diversity |
| cLISI | Cell-type conservation | Lower local cell-type diversity |
| kNN batch mixing | Batch removal | More appropriate local mixing |
| Graph connectivity | Biological conservation | Shared populations remain connected |
| Silhouette score | Biological conservation | Better separation of labelled populations |

### Important

The direction and interpretation of a score depend on the metric definition and implementation.

Always check the documentation of the software used to calculate it.

---

## 8. Using scIB for integration evaluation

scIB (single-cell integration benchmarking) is a framework for benchmarking single-cell integration methods.

It provides several metrics for assessing integration quality.

It can be used to compare methods across batch-removal and biological-conservation objectives.

### Main evaluation categories

**Batch correction metrics:**

- Batch ASW.
- iLISI.
- Graph connectivity.
- kBET.

**Biological conservation metrics:**

- Cell-type ASW.
- cLISI.
- Isolated label scores.
- Highly variable gene conservation.

### What is kBET?

kBET stands for k-nearest-neighbour batch effect test.

It evaluates whether the batch composition of local neighbourhoods differs from the expected composition.

It can help identify remaining batch-associated structure.

### What is ASW?

ASW stands for average silhouette width.

It measures how well observations are grouped according to a specified label.

Depending on the label being evaluated, it can assess:

- Batch separation.
- Cell-type conservation.

### Important

scIB provides a benchmarking framework rather than a single universal integration score.

The metrics should be selected according to the dataset and the biological objective.

Reference:

https://github.com/theislab/scib

---

## 9. Comparing integration methods in practice

To compare methods fairly, use the same starting datasets and consistent preprocessing decisions.

For example, compare:

- CCA.
- RPCA.
- Harmony.

### Step 1: Prepare the datasets

Use the same:

- Quality-controlled cells.
- Gene identifiers.
- Metadata.
- Biological annotations.
- Initial normalisation strategy, where appropriate.

### Step 2: Run the integration methods

Perform each integration method separately.

Avoid modifying the biological input datasets between methods unless the change is part of the method being evaluated.

### Step 3: Generate comparable visualisations

Create plots showing:

- Batch.
- Condition.
- Cell type.
- Cluster.

Use consistent plot settings where possible.

### Step 4: Calculate evaluation metrics

Select appropriate batch-removal and biological-conservation metrics.

### Step 5: Compare results

A comparison table may look like this:

| Evaluation criterion | CCA | RPCA | Harmony |
|---|---|---|---|
| Batch mixing | Evaluate | Evaluate | Evaluate |
| Cell-type conservation | Evaluate | Evaluate | Evaluate |
| Marker preservation | Evaluate | Evaluate | Evaluate |
| Rare population preservation | Evaluate | Evaluate | Evaluate |
| Computational time | Record | Record | Record |
| Memory requirements | Record | Record | Record |

Do not fill this table using assumptions.

Record the actual observations and measurements from the analysis.

---

## 10. Important considerations when comparing methods

### 10.1 Use the same biological annotations

If cell-type labels are used for evaluation, apply the same annotation system across the methods.

Otherwise, the comparison may become inconsistent.

### 10.2 Consider rare cell populations

Rare populations may be difficult to integrate because they have fewer corresponding cells across datasets.

Check whether they remain identifiable after integration.

### 10.3 Consider condition-associated variation

Suppose the experiment compares control and treatment samples.

The treatment may genuinely alter gene expression or cell-state composition.

Integration should not remove these biological effects simply to produce better mixing.

### 10.4 Consider computational resources

Large datasets may require substantial memory and processing time.

Record:

- Number of cells.
- Number of features.
- Number of batches.
- Number of dimensions.
- Runtime.
- Memory usage, if available.

### 10.5 Consider the biological question

The most appropriate integration method depends on what the analysis is intended to reveal.

For example:

- Cell-type identification may require strong preservation of cell identity.
- Cross-sample mapping may prioritise alignment of shared populations.
- Condition comparisons must retain meaningful condition-associated differences.

---

## 11. Choosing an integration method

The following decision guide can help structure method selection.

```text
Multiple single-cell datasets
             |
             v
Are there technical differences
between datasets?
             |
       +-----+-----+
       |           |
      No          Yes
       |           |
       v           v
Consider      Select an integration
unintegrated  strategy for evaluation
analysis           |
                   v
       Are datasets broadly similar?
                   |
             +-----+-----+
             |           |
            Yes          No
             |           |
             v           v
        Consider      Consider comparing
        RPCA or       CCA and other suitable
        Harmony       integration approaches
             |           |
             +-----+-----+
                   |
                   v
       Evaluate batch mixing and
       biological conservation
                   |
                   v
       Select the method that best
       supports the biological question
```

### General guidance

| Dataset situation | Methods worth evaluating |
|---|---|
| Similar datasets with shared cell populations | RPCA, Harmony |
| Datasets with substantial differences | CCA and other suitable approaches |
| Large multi-sample datasets | Harmony, RPCA |
| Need an integrated expression representation | Seurat anchor-based integration |
| Need corrected embeddings for clustering | Harmony or other embedding-based approaches |

These are starting points, not strict rules.

---

## 12. Differential expression after integration

Integration is commonly used before cell-type annotation and clustering.

However, integration does not automatically provide the correct input for differential expression testing.

### Important distinction

| Data representation | Main use |
|---|---|
| Original RNA counts | Count-based differential expression |
| Normalised RNA expression | Expression visualisation and exploration |
| Integrated assay | Integrated expression representation |
| Harmony embeddings | Neighbourhood analysis, clustering and visualisation |

### Why should original counts be retained?

Differential expression methods often require original counts or appropriately normalised expression data.

Corrected embeddings are not gene-expression count matrices.

### Example: pseudobulk analysis

When multiple biological replicates are available, pseudobulk analysis can be used to compare conditions within cell types.

A typical workflow is:

1. Assign cells to cell types.
2. Group cells by biological sample and cell type.
3. Sum original RNA counts within each group.
4. Perform differential expression using an appropriate statistical model.
5. Account for the experimental design.

### Important

Do not treat individual cells as independent biological replicates when the experimental unit is the biological sample.

Integration and differential expression answer different analytical questions.

---

## 13. Common integration evaluation problems

### Problem 1: All batches mix, but cell types are no longer distinguishable

Possible cause:

Overcorrection.

Solution:

- Review marker genes.
- Compare with unintegrated data.
- Evaluate cell-type conservation.
- Reconsider the correction strategy.

### Problem 2: Cells remain separated by batch

Possible causes:

- Undercorrection.
- Strong technical differences.
- Poorly selected integration features.
- Incorrect batch metadata.

Solution:

- Verify batch annotations.
- Review the PCA representation.
- Compare integration methods.
- Examine whether the batches contain shared populations.

### Problem 3: Rare cell populations disappear

Possible causes:

- Insufficient cells.
- Poor anchor identification.
- Overcorrection.
- Inappropriate clustering resolution.

Solution:

- Examine the original data.
- Check marker expression.
- Compare population representation before and after integration.
- Avoid assuming that every population should be shared across batches.

### Problem 4: Different methods produce different clusters

Possible causes:

- Different corrected representations.
- Different neighbourhood structures.
- Different parameter settings.
- Different levels of biological conservation.

Solution:

- Compare the same biological populations.
- Use consistent downstream settings where appropriate.
- Evaluate marker expression and biological annotations.

### Problem 5: A quantitative metric looks good but the biological result is poor

Possible cause:

The selected metric does not capture the biological question adequately.

Solution:

Use multiple complementary metrics and biological validation.

---

## 14. Practical exercise

Use two or more compatible single-cell RNA-seq datasets.

### Part A: Prepare the data

1. Load the datasets.
2. Perform quality control.
3. Add batch metadata.
4. Add condition metadata.
5. Create a common set of genes.
6. Check the number of cells per sample.

### Part B: Perform integration

Run the following approaches separately:

1. Seurat CCA.
2. Seurat RPCA.
3. Harmony.

### Part C: Generate visualisations

For each method, create:

- UMAP grouped by batch.
- UMAP grouped by condition.
- UMAP grouped by cluster.
- UMAP grouped by cell type.
- Marker-gene visualisations.

### Part D: Evaluate quality

Assess:

- Batch mixing.
- Cell-type conservation.
- Marker preservation.
- Rare cell populations.
- Condition-associated variation.

### Part E: Record computational performance

Record:

- Runtime.
- Memory usage, if available.
- Number of cells.
- Number of features.
- Number of dimensions.

### Part F: Prepare a comparison report

Use the following template:

| Criterion | CCA | RPCA | Harmony |
|---|---|---|---|
| Batch mixing | | | |
| Cell-type conservation | | | |
| Marker preservation | | | |
| Rare populations | | | |
| Condition preservation | | | |
| Runtime | | | |
| Memory usage | | | |

Complete the table using your own analysis results.

### Part G: Interpret the results

Answer:

1. Which method reduced unwanted batch-associated differences most effectively?
2. Which method best preserved known cell types?
3. Were rare populations retained?
4. Were biological condition differences preserved?
5. Did computational requirements differ?
6. Which method best supported the biological question?

There is no predetermined winning method.

---

## 15. Best practices

- Perform quality control before integration.
- Use accurate sample and batch metadata.
- Distinguish technical variation from biological variation.
- Compare integration methods using consistent starting datasets.
- Evaluate both batch removal and biological conservation.
- Use marker genes to validate cell identities.
- Examine rare populations separately.
- Do not rely only on UMAP appearance.
- Use quantitative metrics as complementary evidence.
- Keep original RNA counts available.
- Do not use corrected embeddings as raw expression counts.
- Consider biological replicates during differential expression.
- Record software versions and integration parameters.
- Document why a particular method was selected.

---

## 16. Self-assessment questions

1. Why should different integration methods be compared?
2. What are the two main objectives of integration evaluation?
3. How does CCA differ from RPCA?
4. How does Harmony differ from anchor-based integration?
5. What is undercorrection?
6. What is overcorrection?
7. What does iLISI measure?
8. What does cLISI measure?
9. What is kBET?
10. What is the purpose of graph connectivity?
11. What does ASW stand for?
12. Why is UMAP alone insufficient for integration evaluation?
13. Why should rare cell populations be examined separately?
14. Why should original RNA counts be retained?
15. Why can batch and condition confounding be problematic?
16. How should an integration method be selected?

---

## 17. Key points to remember

- Different integration methods use different mathematical approaches.
- CCA and RPCA identify anchors between datasets.
- Harmony corrects low-dimensional embeddings.
- Integration evaluation has two main objectives: batch removal and biological conservation.
- Undercorrection leaves unwanted technical differences.
- Overcorrection removes meaningful biological variation.
- iLISI evaluates local batch diversity.
- cLISI evaluates local cell-type diversity.
- kBET and graph connectivity provide additional evaluation approaches.
- scIB provides a framework for benchmarking integration methods.
- UMAP visualisation alone is not sufficient.
- Original RNA counts should be retained for appropriate differential expression analysis.
- The best method is the one that supports the biological question while preserving meaningful variation.

---

## 18. References and further reading

1. Luecken MD et al. (2022). Benchmarking atlas-level data integration in single-cell genomics. *Nature Methods*.
   https://doi.org/10.1038/s41592-021-01336-8

2. Stuart T et al. (2019). Comprehensive Integration of Single-Cell Data. *Cell*.
   https://doi.org/10.1016/j.cell.2019.05.031

3. Korsunsky I et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods*.
   https://doi.org/10.1038/s41592-019-0619-0

4. Seurat integration documentation:
   https://satijalab.org/seurat/articles/integration_introduction

5. Seurat v5 integration documentation:
   https://satijalab.org/seurat/articles/seurat5_integration

6. scIB GitHub repository:
   https://github.com/theislab/scib

7. Harmony GitHub repository:
   https://github.com/immunogenomics/harmony
