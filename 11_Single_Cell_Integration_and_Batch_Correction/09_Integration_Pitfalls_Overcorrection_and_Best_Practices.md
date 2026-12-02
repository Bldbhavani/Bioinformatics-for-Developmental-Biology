
# 9. Integration Pitfalls, Overcorrection and Best Practices

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Identify common problems encountered during single-cell data integration.
- Understand overcorrection and undercorrection.
- Recognise when biological differences have been removed during integration.
- Understand why visually mixed UMAP plots do not prove successful integration.
- Identify inappropriate integration of unrelated cell populations.
- Recognise problems caused by poor metadata and incorrect sample labels.
- Compare integrated and unintegrated representations.
- Select an appropriate integration strategy.
- Document integration decisions and limitations.

---

## 2. Introduction

Single-cell integration combines datasets generated from multiple samples, experiments or batches.

Integration can help researchers identify shared cell populations despite technical differences.

However, integration is not automatically beneficial.

An inappropriate integration strategy can:

- Remove genuine biological differences.
- Combine unrelated cell populations.
- Distort cell relationships.
- Hide rare populations.
- Create artificial similarities.
- Make downstream interpretation unreliable.

Two major problems are:

1. Undercorrection: unwanted technical differences remain.
2. Overcorrection: meaningful biological differences are removed.

The objective is not to produce the most visually mixed UMAP.

The objective is to reduce unwanted technical variation while preserving biologically meaningful information.

---

## 3. Undercorrection

### 3.1 What is undercorrection?

Undercorrection occurs when technical differences remain after integration.

For example, cells from the same cell type may continue to separate according to their sequencing batch.

### Example

Suppose two datasets contain the same immune-cell populations.

However, the datasets were processed using different library preparation batches.

After integration, cells may still form separate groups according to batch.

This suggests that some technical variation may remain.

### 3.2 Possible causes

- Incorrect batch metadata.
- Poor-quality input data.
- Insufficient shared cell populations.
- Inappropriate integration parameters.
- Strong technical differences.
- Incorrect feature selection.
- Incompatible datasets.

### 3.3 How to identify undercorrection

Visualise the integrated embedding by batch:

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "batch"
)
```

Examine the distribution of samples within individual cell types.

```r
table(
    combined$cell_type,
    combined$batch
)
```

### Interpretation

If a shared cell type separates strongly by batch, investigate whether technical differences remain.

However, batch-specific separation is not automatically evidence of failed integration.

It may also reflect genuine biological differences or differences in sample composition.

---

## 4. Overcorrection

### 4.1 What is overcorrection?

Overcorrection occurs when an integration method removes genuine biological variation along with unwanted technical variation.

This can make biologically different cells appear artificially similar.

### Example

Consider two conditions:

- Control.
- Treatment.

The treatment causes a genuine change in cell state.

If integration removes too much condition-associated variation, treated cells may become indistinguishable from control cells.

The biological effect may be obscured.

### 4.2 Possible causes

- Correcting the biological condition directly.
- Strongly confounded batch and condition variables.
- Excessive integration strength.
- Integrating biologically unrelated datasets.
- Forcing alignment between populations that should remain distinct.
- Using inappropriate integration features.

### 4.3 How to identify overcorrection

Compare integrated and unintegrated representations.

Check whether:

- Known marker genes remain detectable.
- Expected cell-state differences are preserved.
- Condition-associated patterns remain visible.
- Rare populations have disappeared.
- Distinct developmental stages have become artificially similar.

### Important

A reduction in batch separation does not prove that biological information has been preserved.

Integration quality must be assessed using both technical and biological criteria.

---

## 5. Integration of unrelated cell populations

Integration assumes that at least some biologically comparable populations exist across datasets.

Problems arise when datasets contain substantially different cell populations.

### Example

Dataset A contains:

- Epithelial cells.
- Fibroblasts.
- Endothelial cells.

Dataset B contains:

- Neurons.
- Astrocytes.
- Oligodendrocytes.

These datasets may have very limited biological overlap.

Attempting to force all populations into a shared structure can produce misleading alignments.

### Recommended approach

Before integration:

1. Inspect the cell populations in each dataset.
2. Identify shared biological populations.
3. Determine whether the datasets answer a compatible research question.
4. Avoid forcing alignment between unrelated populations.
5. Consider analysing different tissues or biological systems separately.

### Important

Integration does not mean every cell in every dataset must have a matching cell in another dataset.

Some populations may be genuinely sample-specific.

---

## 6. Incorrect metadata and sample identification

Integration depends on accurate metadata.

Incorrect labels can lead to inappropriate correction.

### Example

Suppose two samples are assigned incorrect batch labels.

```r
table(combined$sample_id, combined$batch)
```

The resulting table may reveal an unexpected sample-to-batch assignment.

### Inspect metadata

```r
head(combined@meta.data)
```

```r
colnames(combined@meta.data)
```

```r
unique(combined$sample_id)
```

```r
unique(combined$batch)
```

### Check missing values

```r
colSums(
    is.na(combined@meta.data)
)
```

### Check sample and condition combinations

```r
table(
    combined$sample_id,
    combined$condition
)
```

### Best practices

- Use unique sample identifiers.
- Keep metadata columns clearly named.
- Check sample-to-batch assignments.
- Confirm that condition labels are correct.
- Check for missing metadata.
- Maintain a separate sample information sheet.

---

## 7. Incorrect use of integration features

Integration methods often use selected genes or features to identify relationships between datasets.

Incorrect feature selection can affect integration quality.

### Potential problems

- Too few informative features.
- Too many uninformative features.
- Highly variable technical genes.
- Strongly condition-associated genes.
- Genes expressed in only a small number of cells.
- Inconsistent gene identifiers across datasets.

### Inspect variable features

For a Seurat object:

```r
VariableFeatures(combined)
```

Check the number of variable features:

```r
length(
    VariableFeatures(combined)
)
```

### Check gene identifiers

```r
head(
    rownames(combined)
)
```

Examples of gene identifier formats include:

- Gene symbols.
- Ensembl gene IDs.
- Other reference-specific identifiers.

Datasets should use compatible gene identifiers before integration.

### Important

Feature selection should be appropriate for the biological systems being compared.

Do not assume that increasing the number of integration features always improves the result.

---

## 8. Overreliance on UMAP visualisation

UMAP is useful for exploring cell populations.

However, UMAP is a two-dimensional representation of higher-dimensional data.

It does not preserve every aspect of the original expression space.

### Why can UMAP be misleading?

- Different parameter settings can change the visual structure.
- Distances in the embedding may not represent exact expression distances.
- Local and global relationships may be represented differently.
- A visually mixed embedding may hide remaining technical effects.
- A visually separated embedding may reflect genuine biology.

### Example

A UMAP plot may show cells from several batches mixed together.

However, this alone does not establish that the datasets were integrated correctly.

Additional checks are necessary.

### Recommended evaluation

Use multiple forms of evidence:

1. Batch distribution within shared cell types.
2. Biological marker expression.
3. Preservation of known cell populations.
4. Sample representation.
5. Quantitative integration metrics where appropriate.
6. Comparison with unintegrated data.

---

## 9. Loss of rare cell populations

Rare cell populations may be difficult to identify during integration.

A population found in only one sample may represent:

- A genuine biological population.
- A condition-specific cell state.
- A developmental-stage-specific population.
- A technical artefact.
- A low-quality or contaminated population.

It should not automatically be removed.

### Check cell representation

```r
table(
    combined$cell_type,
    combined$sample_id
)
```

### Examine rare populations

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "sample_id"
)
```

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "cell_type",
    label = TRUE
)
```

### Recommended approach

- Inspect marker genes.
- Review quality-control metrics.
- Check whether the population is biologically plausible.
- Examine its distribution across biological replicates.
- Avoid removing populations solely because they are not shared across datasets.

### Important

A population present in only one condition may be central to the biological question.

---

## 10. Incorrect comparison of integrated expression values

Integrated representations are primarily intended to support alignment and shared-space analysis.

They should not automatically be treated as the original gene-expression measurements.

### Seurat assays

A Seurat object may contain different assays, such as:

- RNA.
- SCT.
- Integrated.

The exact structure depends on the workflow and Seurat version.

### Inspect available assays

```r
Assays(combined)
```

### Inspect the default assay

```r
DefaultAssay(combined)
```

### Set the RNA assay for expression analysis

```r
DefaultAssay(combined) <- "RNA"
```

### Why is this important?

The integrated representation is modified for integration.

It is not equivalent to the original measured expression matrix.

For differential expression, use an appropriate expression representation and statistical model.

For replicate-aware differential expression, pseudobulk analysis using raw counts is often appropriate.

### Important

Do not assume that the integrated assay contains raw counts or that it is suitable for every downstream statistical test.

---

## 11. Differences between Seurat integration versions

Seurat has evolved, and integration workflows differ between versions.

### Legacy anchor-based workflow

The older workflow commonly uses:

```r
FindIntegrationAnchors()
IntegrateData()
```

### Seurat v5 layer-based workflow

Seurat v5 supports integration using layers.

A typical workflow includes:

```r
combined <- IntegrateLayers(
    object = combined,
    method = RPCAIntegration,
    orig.reduction = "pca",
    new.reduction = "integrated.rpca"
)
```

Another supported method is:

```r
combined <- IntegrateLayers(
    object = combined,
    method = HarmonyIntegration,
    orig.reduction = "pca",
    new.reduction = "harmony"
)
```

### Important

These are not interchangeable snippets for every Seurat object.

The required assay structure, layers, preprocessing and package versions must be checked.

Use the workflow appropriate for the installed Seurat version.

---

## 12. Comparing integrated and unintegrated data

One of the most useful quality checks is comparing the original representation with the integrated representation.

### Step 1: Preserve the original PCA

Before integration, retain the original PCA reduction.

For example:

```r
combined <- RunPCA(
    combined,
    npcs = 30
)
```

### Step 2: Visualise the original PCA

```r
DimPlot(
    combined,
    reduction = "pca",
    group.by = "batch"
)
```

### Step 3: Visualise the integrated embedding

For a Harmony workflow:

```r
combined <- RunUMAP(
    combined,
    reduction = "harmony",
    dims = 1:30
)
```

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "batch"
)
```

### Step 4: Examine biological groups

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "condition"
)
```

### Step 5: Compare marker expression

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

### Interpretation

Ask:

- Has unwanted batch-associated separation decreased?
- Are expected cell types still distinguishable?
- Are biological markers preserved?
- Are condition-associated differences still interpretable?
- Have rare populations disappeared?
- Are there unexpected alignments?

Do not judge success using one plot alone.

---

## 13. Quantitative integration evaluation

Visual inspection is useful but can be subjective.

Quantitative metrics can provide additional evidence.

### 13.1 Batch mixing

Measures how well cells from different batches are represented within comparable cell populations.

### 13.2 Cell-type conservation

Evaluates whether known biological cell populations remain distinct after integration.

### 13.3 Silhouette scores

Silhouette scores can help evaluate clustering structure.

They can be calculated using different labels, such as batch or cell type.

Interpretation depends on the purpose of the analysis.

For example:

- A batch-based silhouette score may help evaluate batch separation.
- A cell-type-based silhouette score may help evaluate biological separation.

### 13.4 Graph connectivity

Graph connectivity can help assess whether cells belonging to the same biological population are connected across batches.

### 13.5 LISI

Local Inverse Simpson's Index is a metric used to assess local diversity.

Two commonly discussed forms are:

- iLISI: integration or batch mixing.
- cLISI: cell-type separation.

### Important

No single metric provides a complete assessment of integration quality.

A method that performs well for batch mixing may perform poorly for biological conservation.

Use several complementary metrics and interpret them in the context of the experiment.

---

## 14. Choosing an appropriate integration strategy

The best integration method depends on the study design and biological question.

### Consider anchor-based integration when:

- Shared populations are expected across datasets.
- The datasets are reasonably comparable.
- Anchor-based alignment is suitable for the biological question.

### Consider RPCA integration when:

- Datasets contain substantial shared biological structure.
- A conservative alignment strategy is preferred.
- Computational efficiency is important.

### Consider Harmony when:

- Batch-associated variation needs to be addressed in a dimensional reduction.
- A Harmony-compatible workflow is appropriate.
- The relevant batch variables are accurately recorded.

### Consider analysing datasets separately when:

- Biological systems are substantially different.
- There is insufficient shared biological structure.
- The datasets cannot be meaningfully aligned.
- Integration may obscure important differences.

### Decision principle

Choose the method according to:

- Experimental design.
- Biological similarity.
- Technical differences.
- Research question.
- Preservation of meaningful variation.
- Computational requirements.

Do not select a method only because it produces the most attractive UMAP.

---

## 15. Common problems and troubleshooting

### Problem 1: All batches appear completely mixed

Possible causes:

- Successful correction.
- Overcorrection.
- A weak batch effect.
- An embedding that hides remaining differences.

Solution:

Examine biological markers, cell-type conservation and quantitative metrics.

### Problem 2: Cells still separate by batch

Possible causes:

- Strong technical differences.
- Incorrect batch labels.
- Inadequate shared populations.
- Inappropriate integration parameters.

Solution:

Inspect metadata, sample quality and the biological overlap between datasets.

### Problem 3: Expected cell populations disappear

Possible causes:

- Overcorrection.
- Poor-quality cells.
- Inadequate representation of rare populations.
- Inappropriate filtering or clustering.

Solution:

Review the original data, marker expression and cell-level quality-control metrics.

### Problem 4: Different tissues are forced into a shared structure

Possible cause:

The integration strategy attempts to align populations that are not biologically equivalent.

Solution:

Consider tissue-specific analysis or integrate only biologically comparable populations.

### Problem 5: Integrated data produce unexpected differential expression results

Possible causes:

- Incorrect assay selection.
- Use of integrated values as original expression measurements.
- Inadequate biological replication.
- Incorrect statistical design.

Solution:

Review the expression assay and use an appropriate sample-aware differential expression method.

### Problem 6: Rare populations are missing

Possible causes:

- Low cell recovery.
- Filtering.
- Integration-related alignment.
- Inadequate sampling.

Solution:

Inspect the unintegrated data and review the biological plausibility of the population before deciding whether it should be retained.

---

## 16. Practical exercise

Use an integrated Seurat object from a multi-sample experiment.

### Part A: Inspect metadata

```r
head(combined@meta.data)
```

```r
table(combined$batch)
```

```r
table(combined$condition)
```

### Part B: Inspect available assays and reductions

```r
Assays(combined)
```

```r
Reductions(combined)
```

### Part C: Visualise by batch

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "batch"
)
```

### Part D: Visualise by condition

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "condition"
)
```

### Part E: Examine cell types

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "cell_type",
    label = TRUE
)
```

### Part F: Examine marker expression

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

### Part G: Write an interpretation

Record:

1. Whether batch-associated differences remain.
2. Whether biological cell populations are preserved.
3. Whether expected markers remain detectable.
4. Whether rare populations are present.
5. Whether overcorrection is a possibility.
6. Which additional checks are needed before downstream analysis.

Do not assume that a particular result will occur. Interpret the output generated by the actual dataset.

---

## 17. Integration reporting checklist

A reproducible integration report should include:

### Dataset information

- Number of datasets.
- Number of samples.
- Biological conditions.
- Biological replicates.
- Sequencing platforms.
- Technical batches.

### Preprocessing

- Quality-control procedure.
- Filtering thresholds.
- Normalisation method.
- Feature selection.
- Dimensionality reduction.

### Integration

- Integration method.
- Package and version.
- Batch variables.
- Integration parameters.
- Dimensionality used.
- Any excluded datasets or populations.

### Evaluation

- Batch mixing.
- Biological conservation.
- Marker expression.
- Rare population preservation.
- Comparison with unintegrated data.
- Quantitative integration metrics, where appropriate.

### Limitations

- Confounded variables.
- Unequal sample representation.
- Limited biological replication.
- Missing metadata.
- Potential overcorrection or undercorrection.

---

## 18. Best practices

- Do not assume that more mixing means better integration.
- Avoid correcting biological conditions without a clear justification.
- Inspect experimental metadata before integration.
- Preserve original expression data and unintegrated representations.
- Do not force unrelated populations together.
- Investigate rare and sample-specific populations.
- Compare batch and biological group distributions.
- Use marker genes to assess biological conservation.
- Use quantitative metrics alongside visual inspection.
- Use an appropriate assay for downstream expression analysis.
- Account for biological replicates in differential expression.
- Record integration parameters and package versions.
- Report limitations transparently.

---

## 19. Self-assessment questions

1. What is undercorrection?
2. What is overcorrection?
3. Why can excessive integration remove meaningful biological information?
4. Why should unrelated cell populations not be forced together?
5. Why is UMAP mixing insufficient to establish successful integration?
6. How can incorrect metadata affect integration?
7. Why should rare cell populations be examined carefully?
8. Why are integrated expression values not automatically suitable for differential expression?
9. What is the difference between iLISI and cLISI?
10. Why should integrated and unintegrated representations be compared?
11. What information should be included in an integration report?
12. When might analysing datasets separately be preferable?

---

## 20. Key points to remember

- Undercorrection leaves unwanted technical variation.
- Overcorrection removes meaningful biological variation.
- Good integration balances batch correction with biological conservation.
- Not every cell population must be shared across datasets.
- UMAP plots alone cannot establish integration quality.
- Rare populations may contain important biological information.
- Integrated representations should not automatically replace original expression measurements.
- Quantitative metrics provide additional evidence but have limitations.
- Integration methods should be selected according to experimental design and research objectives.
- Reproducible reporting is essential for reliable interpretation.

---

## 21. References and further reading

1. Luecken MD et al. (2022). Benchmarking atlas-level data integration in single-cell genomics. *Nature Methods*.
   https://doi.org/10.1038/s41592-021-01336-8

2. Korsunsky I et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods*.
   https://doi.org/10.1038/s41592-019-0619-0

3. Tran HTN et al. (2020). A benchmark of batch-effect correction methods for single-cell RNA sequencing data. *Genome Biology*.
   https://doi.org/10.1186/s13059-019-1850-9

4. Squair JW et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications*.
   https://doi.org/10.1038/s41467-021-25960-2

5. Seurat integration documentation:
   https://satijalab.org/seurat/articles/integration_introduction

6. Harmony GitHub repository:
   https://github.com/immunogenomics/harmony
