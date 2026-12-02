
# 8. Batch Effects, Biological Conditions and Confounding in Single-Cell Integration

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Distinguish technical batch effects from biological variation.
- Understand the difference between sample, batch, condition and replicate.
- Identify confounding in experimental designs.
- Understand why correcting every metadata variable can be harmful.
- Select appropriate variables for integration.
- Recognise when batch correction may remove genuine biological signals.
- Evaluate integration in experiments involving control and treatment groups.
- Understand the importance of biological replication.
- Document confounding and its limitations in a research report.

---

## 2. Introduction

Single-cell RNA-seq experiments often involve multiple biological samples and experimental conditions.

For example, a study may compare:

- Healthy and diseased tissue.
- Control and treatment groups.
- Early and late developmental stages.
- Wild-type and knockout samples.

However, differences between samples can arise from two broad sources:

1. Genuine biological differences.
2. Technical differences introduced during sample processing and sequencing.

Integration methods aim to reduce unwanted technical variation.

The challenge is distinguishing technical variation from biological variation.

If an integration method removes both, important biological information may be lost.

### Example

Suppose a study compares control and treatment samples.

The treatment may genuinely alter the expression of genes involved in cell proliferation.

However, if control and treatment samples were processed in different sequencing batches, their expression profiles may also differ because of technical effects.

The analysis must distinguish these two sources of variation as far as the experimental design allows.

---

## 3. Technical variation versus biological variation

### 3.1 Technical variation

Technical variation is introduced by experimental or computational procedures.

Examples include:

- Different sequencing runs.
- Different library preparation batches.
- Different processing dates.
- Different reagent lots.
- Different sequencing platforms.
- Differences in sequencing depth.
- Differences in sample handling.

Technical variation may create expression differences that are unrelated to the biological question.

### 3.2 Biological variation

Biological variation reflects genuine differences between cells, samples or experimental groups.

Examples include:

- Control versus treatment.
- Healthy versus diseased tissue.
- Wild-type versus knockout.
- Different developmental stages.
- Different cell states.
- Donor-to-donor biological differences.

Biological variation is often the main signal researchers want to investigate.

### Comparison

| Feature | Technical variation | Biological variation |
|---|---|---|
| Source | Experimental or technical procedures | Biological differences |
| Example | Sequencing batch | Treatment condition |
| Main concern | Can obscure biological patterns | Often represents the research question |
| Integration objective | Usually reduce unwanted effects | Usually preserve meaningful differences |

### Important

Not every difference between samples is a batch effect.

A sample-specific expression pattern may reflect genuine biology.

---

## 4. Understanding sample, batch, condition and replicate

These terms are related but should not be used interchangeably.

### 4.1 Sample

A sample is a biological material or experimental specimen used to generate data.

Example:

- Sample_1.
- Sample_2.
- Sample_3.

### 4.2 Batch

A batch is a technical grouping associated with a particular processing or measurement procedure.

Example:

- Batch_1: samples processed on Monday.
- Batch_2: samples processed on Friday.

### 4.3 Condition

A condition represents the biological or experimental group being studied.

Example:

- Control.
- Treatment.

### 4.4 Biological replicate

A biological replicate is an independent biological unit used to represent biological variation.

Examples:

- Independent animals.
- Independent patients.
- Independently collected tissue specimens.
- Independent biological cultures, when the experimental design defines them as biological replicates.

### Example metadata table

| Sample | Batch | Condition | Biological replicate |
|---|---|---|---|
| Sample_1 | Batch_1 | Control | Replicate_1 |
| Sample_2 | Batch_1 | Control | Replicate_2 |
| Sample_3 | Batch_2 | Treatment | Replicate_1 |
| Sample_4 | Batch_2 | Treatment | Replicate_2 |

### Why is this distinction important?

If sample, batch and condition are stored in the same metadata field, it becomes difficult to determine which differences are technical and which are biological.

Use separate metadata columns.

---

## 5. Understanding confounding

Confounding occurs when two or more variables are associated in a way that makes their individual effects difficult or impossible to distinguish.

In single-cell experiments, batch and biological condition can become confounded.

### Example 1: Balanced experimental design

Suppose both control and treatment samples are distributed across two batches.

| Sample | Batch | Condition |
|---|---|---|
| Sample_1 | Batch_1 | Control |
| Sample_2 | Batch_1 | Treatment |
| Sample_3 | Batch_2 | Control |
| Sample_4 | Batch_2 | Treatment |

Here, both conditions are represented in both batches.

This design provides an opportunity to distinguish batch-associated variation from condition-associated variation.

### Example 2: Confounded experimental design

Suppose all control samples are processed in Batch 1 and all treatment samples are processed in Batch 2.

| Sample | Batch | Condition |
|---|---|---|
| Sample_1 | Batch_1 | Control |
| Sample_2 | Batch_1 | Control |
| Sample_3 | Batch_2 | Treatment |
| Sample_4 | Batch_2 | Treatment |

Now batch and condition are perfectly associated.

If expression differs between the groups, it is difficult to determine whether the difference is caused by:

- Treatment.
- Batch.
- Both.

### Why is this a problem?

An integration method may align the two batches by removing variation associated with the batch variable.

However, because batch and condition are confounded, the correction may also remove genuine treatment-associated variation.

### Important

No computational integration method can reliably recover information that the experimental design does not provide.

The best solution is to prevent confounding during experimental planning.

---

## 6. Checking metadata and experimental balance in R

Before integration, inspect the metadata.

Assume the Seurat object contains:

- `sample_id`
- `batch`
- `condition`
- `replicate`

### Check sample distribution

```r
table(combined$sample_id)
```

### Check batch distribution

```r
table(combined$batch)
```

### Check condition distribution

```r
table(combined$condition)
```

### Compare batch and condition

```r
table(
    combined$batch,
    combined$condition
)
```

### Compare sample and condition

```r
table(
    combined$sample_id,
    combined$condition
)
```

### Compare sample and batch

```r
table(
    combined$sample_id,
    combined$batch
)
```

### Why use these tables?

They help identify:

- Samples assigned to incorrect batches.
- Missing conditions.
- Unequal cell representation.
- Conditions represented in only one batch.
- Potential confounding.

### Important

Cell counts in these tables are not the same as biological replicate counts.

A sample containing thousands of cells is still one biological sample.

---

## 7. Choosing variables for batch correction

The variable supplied to an integration method should represent the technical effect that needs to be addressed.

### Example: Harmony

```r
combined <- RunHarmony(
    object = combined,
    group.by.vars = "batch",
    reduction = "pca",
    dims.use = 1:30
)
```

Here, `batch` identifies the technical grouping.

### Avoid automatically correcting condition

For example:

```r
combined <- RunHarmony(
    object = combined,
    group.by.vars = "condition"
)
```

This is not automatically appropriate.

If the biological question is to identify differences between control and treatment, correcting condition may remove the signal of interest.

### When might condition correction be considered?

There may be specific situations where condition-associated variation is not the biological objective and the analysis is designed to align samples across that variable.

However, this requires a clear scientific justification.

### General principle

Correct unwanted technical variation.

Preserve meaningful biological variation.

---

## 8. Multiple technical variables

Some experiments contain several technical variables.

For example:

- Sequencing batch.
- Processing date.
- Library preparation batch.
- Experimental site.

Harmony can accept more than one covariate.

```r
combined <- RunHarmony(
    object = combined,
    group.by.vars = c(
        "sequencing_batch",
        "processing_day"
    ),
    reduction = "pca",
    dims.use = 1:30
)
```

### Before correcting multiple variables

Check:

1. Whether each variable represents a genuine technical effect.
2. Whether the variables are strongly associated with condition.
3. Whether the variables overlap with each other.
4. Whether the experimental design supports separating their effects.
5. Whether correcting them could remove biological signals.

### Important

Adding more correction variables does not necessarily improve integration.

It may increase the risk of overcorrection.

---

## 9. Biological replication and single-cell data

A major issue in single-cell analysis is the difference between the number of cells and the number of biological replicates.

### Example

Suppose an experiment contains:

- Three control animals.
- Three treatment animals.

Each animal contributes 5,000 cells.

The experiment contains 30,000 cells but only six biological replicates.

The cells are not 30,000 independent biological replicates.

### Why does this matter?

Cells from the same biological sample share biological and experimental characteristics.

Treating every cell as an independent replicate can underestimate uncertainty and produce misleading statistical significance.

### Appropriate approaches

Depending on the question, researchers may use:

- Pseudobulk differential expression.
- Mixed-effects models.
- Sample-aware statistical methods.
- Replicate-level cell-type proportion analysis.

### Pseudobulk concept

Pseudobulk analysis groups cells from the same biological sample and cell type.

Their raw counts are summed to generate a sample-level expression profile.

This allows differential expression methods to account for biological replication.

---

## 10. Cell-type abundance and condition-associated differences

Integration may be used to identify cell populations shared across samples.

However, biological conditions may also alter the abundance of cell populations.

### Example

A treatment may increase the proportion of a particular immune-cell population.

If integration is performed without considering the biological question, the analysis may obscure important sample or condition differences.

### Examine cell-type distribution

After annotation:

```r
table(
    combined$cell_type,
    combined$condition
)
```

Examine sample-level distributions:

```r
table(
    combined$cell_type,
    combined$sample_id
)
```

### Important

Differences in cell numbers should not automatically be interpreted as biological abundance changes.

Consider:

- Total cells captured per sample.
- Cell recovery efficiency.
- Quality-control filtering.
- Sampling depth.
- Biological replication.

For formal cell-type abundance testing, use an appropriate sample-level statistical method.

---

## 11. Evaluating biological conservation

After integration, check whether important biological differences remain.

### 11.1 Visualise by condition

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "condition"
)
```

### 11.2 Visualise by sample

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "sample_id"
)
```

### 11.3 Visualise by cell type

```r
DimPlot(
    combined,
    reduction = "umap",
    group.by = "cell_type",
    label = TRUE
)
```

### 11.4 Examine marker genes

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

### 11.5 Compare before and after integration

Ask:

- Were shared cell populations aligned?
- Were condition-associated differences retained?
- Were rare cell populations preserved?
- Were known marker genes still detectable?
- Did the integration remove an expected biological pattern?

### Important

A good integration should not force all conditions to become indistinguishable.

---

## 12. Strategies for reducing confounding

The best strategy is to prevent confounding during experimental design.

### 12.1 Balance samples across batches

Where possible, distribute control and treatment samples across technical batches.

### 12.2 Randomise sample processing

Randomisation can reduce systematic associations between experimental conditions and processing order.

### 12.3 Use biological replicates

Include independent biological replicates in each condition.

### 12.4 Record detailed metadata

Record:

- Sample identity.
- Biological replicate.
- Condition.
- Processing date.
- Sequencing batch.
- Library preparation batch.
- Sequencing platform.

### 12.5 Examine the experimental design before integration

Use contingency tables and experimental-design information to identify confounded variables.

### 12.6 Avoid unnecessary correction

Only correct variables that represent unwanted technical variation and can be meaningfully separated from the biological question.

---

## 13. Common problems and troubleshooting

### Problem 1: Batch and condition are completely confounded

Possible cause:

All control samples were processed in one batch and all treatment samples in another.

Solution:

- Report the limitation.
- Avoid claiming that batch and condition effects have been separated.
- Consider additional balanced experiments.
- Interpret condition-associated findings cautiously.

### Problem 2: Integration removes condition-associated differences

Possible causes:

- Condition was used as a correction variable.
- Batch and condition were confounded.
- The integration method overcorrected the data.

Solution:

Review the correction variables and compare integrated and unintegrated representations.

### Problem 3: One sample dominates a cluster

Possible causes:

- Sample-specific biology.
- Technical effects.
- Unequal cell recovery.
- Contamination.
- Poor-quality cells.

Solution:

Inspect sample metadata, marker expression and quality-control metrics.

Do not automatically classify sample-specific populations as technical noise.

### Problem 4: Different conditions have unequal cell numbers

Possible causes:

- Different cell recovery.
- Biological changes in cell abundance.
- Different filtering rates.
- Sampling variation.

Solution:

Review sample-level cell recovery and use suitable statistical methods for abundance comparisons.

### Problem 5: Too few biological replicates

Possible cause:

Insufficient independent samples.

Solution:

Interpret statistical results cautiously.

Increasing the number of cells from the same sample does not replace independent biological replication.

---

## 14. Practical exercise

Consider a study comparing control and treatment samples across two sequencing batches.

### Part A: Create metadata

Create a metadata table containing:

- Sample ID.
- Batch.
- Condition.
- Biological replicate.

### Part B: Examine the design

Run:

```r
table(
    combined$batch,
    combined$condition
)
```

Identify whether both conditions are represented in each batch.

### Part C: Apply integration

Use Harmony to correct the technical batch variable.

```r
combined <- RunHarmony(
    object = combined,
    group.by.vars = "batch",
    reduction = "pca",
    dims.use = 1:30
)
```

### Part D: Evaluate the results

Visualise the data by:

- Batch.
- Condition.
- Sample.
- Cell type.

### Part E: Interpret the results

Answer:

1. Are cells better aligned across batches?
2. Are control and treatment populations still distinguishable?
3. Are marker genes preserved?
4. Are sample-specific populations present?
5. Is batch confounded with condition?
6. Can the biological effect be separated from the technical effect?

### Part F: Compare two experimental designs

Design A:

- Control and treatment samples are distributed across both batches.

Design B:

- All control samples are in Batch 1.
- All treatment samples are in Batch 2.

Explain why Design A is more suitable for separating technical and biological variation.

---

## 15. Best practices

- Keep sample, batch, condition and replicate metadata separate.
- Inspect experimental balance before integration.
- Correct technical variables rather than automatically correcting biological conditions.
- Avoid integrating away the research question.
- Use biological replicates appropriately.
- Distinguish cell numbers from biological replicate numbers.
- Examine cell-type abundance across samples.
- Compare integrated and unintegrated results.
- Preserve marker-gene expression and meaningful cell states.
- Document confounding and experimental limitations.
- Avoid making causal conclusions from an integration plot alone.

---

## 16. Self-assessment questions

1. What is technical variation?
2. What is biological variation?
3. How does a sample differ from a batch?
4. What is a biological replicate?
5. What is confounding?
6. Why is a balanced experimental design important?
7. Why should condition not automatically be used as a batch-correction variable?
8. What happens when batch and condition are perfectly confounded?
9. How can multiple technical variables be represented in Harmony?
10. Why are thousands of cells not equivalent to thousands of biological replicates?
11. What is pseudobulk analysis?
12. Why should cell-type abundance be evaluated at the sample level?
13. How can overcorrection affect biological interpretation?
14. What metadata should be recorded before integration?

---

## 17. Key points to remember

- Technical and biological variation are different.
- Sample, batch, condition and biological replicate must be distinguished.
- Confounding makes it difficult to separate the effects of different variables.
- Batch and condition should ideally be balanced during experimental design.
- Correcting a biological condition may remove the signal of interest.
- Harmony can use multiple technical covariates, but they should be selected carefully.
- Cells from the same sample are not independent biological replicates.
- Pseudobulk analysis can account for biological replication in differential expression.
- Cell-type abundance changes should be evaluated using sample-aware methods.
- Integration cannot repair fundamental experimental-design problems.
- Good integration preserves meaningful biological variation.

---

## 18. References and further reading

1. Korsunsky I et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods*.
   https://doi.org/10.1038/s41592-019-0619-0

2. Luecken MD et al. (2022). Benchmarking atlas-level data integration in single-cell genomics. *Nature Methods*.
   https://doi.org/10.1038/s41592-021-01336-8

3. Squair JW et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications*.
   https://doi.org/10.1038/s41467-021-25960-2

4. Zimmerman KD, Espeland MA and Langefeld CD (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nature Communications*.
   https://doi.org/10.1038/s41467-021-21038-1

5. Seurat integration documentation:
   https://satijalab.org/seurat/articles/integration_introduction

6. Harmony GitHub repository:
   https://github.com/immunogenomics/harmony
