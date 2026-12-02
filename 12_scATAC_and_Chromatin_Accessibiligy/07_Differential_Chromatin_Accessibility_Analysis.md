
# Chapter 07: Differential Chromatin Accessibility Analysis

## 1. Introduction

After identifying accessible chromatin regions and examining their associated transcription factor motifs, the next step is to determine whether chromatin accessibility differs between cell populations or experimental conditions.

This is called **differential chromatin accessibility analysis**.

It identifies genomic regions that show differences in accessibility between two or more groups.

For example, researchers may compare:

- Stem cells and differentiated cells.
- Control and treated cells.
- Healthy and diseased tissue.
- Early and late developmental stages.
- Different cell types within the same tissue.

Differential accessibility analysis helps identify regulatory regions that may contribute to changes in cell identity, differentiation and gene regulation.

This chapter covers:

- Differential accessibility concepts.
- Peak-by-cell matrices.
- Defining comparison groups.
- Statistical methods.
- Differential accessibility using Signac.
- Pseudobulk approaches.
- Interpretation and visualisation.
- Biological replicates and confounding.
- Integration with gene expression.
- Troubleshooting and reproducibility.

---

## 2. What Is Differential Chromatin Accessibility?

Chromatin accessibility refers to how easily regulatory proteins and molecular machinery can access DNA.

Accessible regions are often associated with regulatory elements such as:

- Promoters.
- Enhancers.
- Insulators.
- Transcription factor binding regions.
- Other regulatory DNA elements.

Accessibility can differ between cell types and conditions.

For example:

```text
Cell Type A:

Peak 1: High accessibility
Peak 2: Low accessibility
Peak 3: High accessibility

Cell Type B:

Peak 1: Low accessibility
Peak 2: High accessibility
Peak 3: Low accessibility
```

These differences suggest that the two cell types have different patterns of accessible chromatin.

Differential accessibility analysis identifies genomic regions where these differences are statistically supported.

### Why is this important?

Changes in chromatin accessibility can indicate changes in the regulatory landscape of a cell.

They may help explain:

- Cell-type-specific gene regulation.
- Developmental transitions.
- Responses to signalling pathways.
- Disease-associated regulatory changes.
- Changes in transcription factor activity.

However, an accessibility difference does not automatically demonstrate a change in gene expression.

---

## 3. Understanding the Peak-by-Cell Matrix

Differential accessibility analysis commonly begins with a peak-by-cell matrix.

This matrix contains:

- Rows: Genomic peaks.
- Columns: Individual cells.
- Values: Accessibility measurements, often fragment counts.

Example:

| Peak | Cell 1 | Cell 2 | Cell 3 | Cell 4 |
|---|---:|---:|---:|---:|
| Peak 1 | 10 | 12 | 2 | 1 |
| Peak 2 | 0 | 1 | 8 | 9 |
| Peak 3 | 5 | 4 | 3 | 2 |

The values represent the number of fragments overlapping each peak in each cell.

In practice, the matrix is usually sparse because most genomic regions are not accessible in every cell.

### 3.1 What does a high count mean?

A higher fragment count indicates more observed ATAC-seq fragments overlapping that region.

However, counts are influenced by:

- Sequencing depth.
- Cell quality.
- Library complexity.
- Technical variation.
- Biological accessibility.

Therefore, raw counts should not be interpreted without considering these factors.

### 3.2 Why compare peaks rather than individual fragments?

Individual fragments are sequencing observations.

The peak-by-cell matrix summarises these observations at defined genomic regions, allowing researchers to compare accessibility patterns across cells.

---

## 4. Defining Comparison Groups

Before running differential accessibility analysis, define the biological comparison.

Examples:

```text
Comparison 1:
Cell Type A vs Cell Type B

Comparison 2:
Treatment vs Control

Comparison 3:
Early Development vs Late Development

Comparison 4:
Disease vs Healthy
```

The comparison determines which cells or samples are included in each group.

### 4.1 Cell-type comparison

This identifies regions that differ between cell populations.

Example:

```text
Trophoblast cells vs Epiblast cells
```

This can help identify regulatory regions associated with different developmental cell identities.

### 4.2 Condition comparison

This identifies regions that differ between experimental conditions.

Example:

```text
Treated trophoblast cells vs Control trophoblast cells
```

For this comparison, the analysis should be performed within the relevant cell type to avoid confusing cell-composition differences with within-cell-type regulatory changes.

### 4.3 Developmental-stage comparison

This identifies accessibility changes associated with developmental progression.

Example:

```text
Early-stage cells vs Late-stage cells
```

Such analyses can reveal candidate regulatory regions associated with cell fate transitions.

### Important

A comparison should be biologically meaningful.

Do not combine unrelated cell populations or experimental conditions simply because they are available in the dataset.

---

## 5. Requirements Before Differential Accessibility Analysis

Check the following before starting:

| Requirement | Why it matters |
|---|---|
| High-quality cells | Reduces technical noise |
| Reliable peak set | Defines comparable genomic regions |
| Peak-by-cell matrix | Provides accessibility measurements |
| Cell metadata | Defines comparison groups |
| Biological replicate information | Supports valid statistical inference |
| Consistent genome assembly | Prevents coordinate mismatches |
| Appropriate statistical design | Reduces confounding |

### 5.1 Check the Seurat object

Assume the integrated or processed scATAC-seq object is named:

```r
seurat_obj
```

Inspect its assays:

```r
Assays(seurat_obj)
```

Check metadata:

```r
head(seurat_obj@meta.data)
```

Check the number of cells:

```r
ncol(seurat_obj)
```

Check the number of peaks:

```r
nrow(seurat_obj[["peaks"]])
```

Check available cell types:

```r
table(seurat_obj$cell_type)
```

Check sample identities:

```r
table(seurat_obj$sample_id)
```

The metadata columns used in these examples must exist in the actual object.

---

## 6. Differential Accessibility Using Signac

Signac provides functions for analysing chromatin accessibility in Seurat objects.

One commonly used function is:

```r
FindMarkers()
```

It can compare accessibility between cell groups using the chromatin assay.

### 6.1 Set the chromatin assay

```r
DefaultAssay(seurat_obj) <- "peaks"
```

This specifies that the analysis should use the peak accessibility assay.

### 6.2 Set cell identities

For example, if cell types are stored in a metadata column:

```r
Idents(seurat_obj) <- "cell_type"
```

Check the identities:

```r
levels(Idents(seurat_obj))
```

### 6.3 Compare two cell populations

```r
da_results <- FindMarkers(
  object = seurat_obj,
  ident.1 = "CellType_A",
  ident.2 = "CellType_B",
  assay = "peaks",
  test.use = "LR",
  min.pct = 0.05,
  latent.vars = "nCount_peaks"
)
```

This is an illustrative cell-level comparison.

The logistic regression method tests whether peak accessibility differs between the selected groups while accounting for the specified latent variable.

Here:

- `ident.1` is the first comparison group.
- `ident.2` is the second comparison group.
- `assay` specifies the peak accessibility assay.
- `test.use = "LR"` selects logistic regression.
- `min.pct` filters features based on detection frequency.
- `latent.vars` includes a technical variable in the model.

### 6.4 Understand the results

Inspect the result:

```r
head(da_results)
```

Check column names:

```r
colnames(da_results)
```

Common output columns may include:

| Column | Meaning |
|---|---|
| p_val | Unadjusted P-value |
| avg_log2FC | Average log2 fold change |
| pct.1 | Fraction of cells with detectable accessibility in group 1 |
| pct.2 | Fraction of cells with detectable accessibility in group 2 |
| p_val_adj | Adjusted P-value |

The exact columns depend on the software version and test method.

### 6.5 Identify significant peaks

For example:

```r
significant_peaks <- da_results[
  da_results$p_val_adj < 0.05,
]
```

This selects peaks with an adjusted P-value below 0.05.

If the results include fold changes, positive and negative values can help identify the direction of the difference.

For example:

```r
more_accessible_in_A <- da_results[
  da_results$p_val_adj < 0.05 &
  da_results$avg_log2FC > 0,
]

more_accessible_in_B <- da_results[
  da_results$p_val_adj < 0.05 &
  da_results$avg_log2FC < 0,
]
```

Confirm the fold-change convention for the installed software version and the order of the comparison groups before interpreting direction.

---

## 7. Understanding Logistic Regression

Logistic regression is commonly used to compare whether a genomic peak is accessible or detectable in different cell groups.

For each peak, the model evaluates the relationship between accessibility detection and group identity.

A simplified model is:

```text
Accessibility ~ Group + Technical Covariates
```

Where:

- Accessibility represents the observed peak signal or detection.
- Group represents the biological comparison.
- Technical covariates account for measurable technical differences.

For example:

```text
Peak accessibility ~ Cell type + Total peak fragments
```

The model estimates whether group identity is associated with differences in accessibility after accounting for the included covariates.

### Why include latent variables?

Cells can have different sequencing depths.

A cell with more sequenced fragments may show more detected peaks even if its underlying biological accessibility is similar.

Including an appropriate technical covariate can help reduce this bias.

However, covariates should be selected carefully.

Do not include variables that are strongly confounded with the biological condition without understanding the consequences.

---

## 8. Differential Accessibility Between Experimental Conditions

Suppose an experiment compares treated and control cells.

The objective is to identify peaks with altered accessibility following treatment.

Example metadata:

| Cell | Cell type | Condition | Sample |
|---|---|---|---|
| Cell 1 | Trophoblast | Control | Sample_1 |
| Cell 2 | Trophoblast | Control | Sample_1 |
| Cell 3 | Trophoblast | Treatment | Sample_2 |
| Cell 4 | Trophoblast | Treatment | Sample_2 |

First, subset the cell population:

```r
trophoblast <- subset(
  seurat_obj,
  subset = cell_type == "Trophoblast"
)
```

Set the condition as the identity:

```r
Idents(trophoblast) <- "condition"
```

Perform an illustrative cell-level comparison:

```r
trophoblast_da <- FindMarkers(
  object = trophoblast,
  ident.1 = "Treatment",
  ident.2 = "Control",
  assay = "peaks",
  test.use = "LR",
  min.pct = 0.05,
  latent.vars = "nCount_peaks"
)
```

This can be useful for exploratory analysis.

However, the example has an important limitation: if all treatment cells come from one biological sample and all control cells come from another, condition and sample are confounded.

The many cells do not replace independent biological replicates.

For replicated experiments, sample-aware analysis is generally preferred.

---

## 9. Why Biological Replicates Matter

A biological replicate is an independently collected biological sample representing the biological system being studied.

Examples include:

- Different animals.
- Independent human donors.
- Independently prepared biological samples.
- Separate biological experiments.

Individual cells from the same sample are not independent biological replicates.

### 9.1 Pseudoreplication

Pseudoreplication occurs when individual cells are treated as independent biological samples even though they come from a smaller number of biological replicates.

For example:

```text
Control:
Sample 1 -> 1,000 cells
Sample 2 -> 1,200 cells

Treatment:
Sample 3 -> 1,100 cells
Sample 4 -> 900 cells
```

The biological replicate count is:

```text
Control: 2 samples
Treatment: 2 samples
```

It is not 2,000 or 2,100 independent biological replicates.

Treating every cell as an independent replicate can produce overly small P-values and exaggerated confidence.

### 9.2 Why sample-level analysis is useful

Sample-level analysis:

- Preserves biological replicate information.
- Reduces pseudoreplication.
- Allows sample-to-sample variability to be modelled.
- Supports more reliable condition comparisons.

---

## 10. Pseudobulk Differential Accessibility

Pseudobulk analysis combines accessibility counts from cells belonging to the same biological sample and cell type.

Instead of treating each cell as an independent replicate, the method produces one aggregated count profile per sample and cell population.

### 10.1 Conceptual example

Suppose there are four samples:

```text
Control:
Sample 1 -> 500 trophoblast cells
Sample 2 -> 450 trophoblast cells

Treatment:
Sample 3 -> 480 trophoblast cells
Sample 4 -> 520 trophoblast cells
```

For each sample, fragment counts are aggregated across its trophoblast cells.

The resulting pseudobulk matrix looks like:

| Peak | Control_1 | Control_2 | Treatment_1 | Treatment_2 |
|---|---:|---:|---:|---:|
| Peak 1 | 120 | 110 | 240 | 230 |
| Peak 2 | 200 | 190 | 100 | 90 |
| Peak 3 | 80 | 75 | 85 | 90 |

Each column represents one biological sample.

### 10.2 General workflow

```text
Single-cell accessibility matrix
             |
             v
Select a cell population
             |
             v
Group cells by biological sample
             |
             v
Aggregate peak counts
             |
             v
Create pseudobulk count matrix
             |
             v
Normalise counts
             |
             v
Fit a sample-level statistical model
             |
             v
Identify differential accessibility
```

### 10.3 Important considerations

- Use the same peak definitions across samples.
- Retain sample and condition metadata.
- Avoid combining unrelated cell populations.
- Check sample-level library sizes.
- Include appropriate covariates.
- Ensure that the design is not confounded.

Pseudobulk methods are particularly useful when comparing experimental conditions across biological replicates.

---

## 11. Differential Accessibility Using edgeR

edgeR is an R package designed for differential analysis of sequencing count data.

It can be used to analyse pseudobulk peak counts.

The following example assumes that a pseudobulk peak count matrix has already been generated.

Rows represent peaks, and columns represent biological samples.

### 11.1 Load packages

```r
library(edgeR)
```

### 11.2 Prepare the count matrix

Assume the matrix is named:

```r
peak_counts
```

Example structure:

```text
              Control_1 Control_2 Treatment_1 Treatment_2
Peak_1              120       110         240         230
Peak_2              200       190         100          90
Peak_3               80        75          85          90
```

These are illustrative values.

Do not use these values as real experimental results.

### 11.3 Prepare sample metadata

```r
sample_metadata <- data.frame(
  sample = colnames(peak_counts),
  condition = factor(
    c("Control", "Control", "Treatment", "Treatment"),
    levels = c("Control", "Treatment")
  )
)
```

Check the sample order:

```r
sample_metadata
```

Ensure that the metadata order exactly matches the count matrix columns.

### 11.4 Create the DGEList object

```r
dge <- DGEList(
  counts = peak_counts,
  samples = sample_metadata
)
```

### 11.5 Filter low-count peaks

```r
keep <- filterByExpr(
  dge,
  group = sample_metadata$condition
)

dge <- dge[keep, , keep.lib.sizes = FALSE]
```

This removes peaks with insufficient counts for reliable testing.

### 11.6 Normalise the libraries

```r
dge <- calcNormFactors(dge)
```

This calculates normalisation factors to account for differences in library composition.

### 11.7 Create the design matrix

```r
design <- model.matrix(
  ~ condition,
  data = sample_metadata
)
```

Inspect it:

```r
design
```

### 11.8 Estimate dispersion

```r
dge <- estimateDisp(
  dge,
  design
)
```

### 11.9 Fit the model

```r
fit <- glmQLFit(
  dge,
  design
)
```

### 11.10 Test the condition effect

```r
qlf <- glmQLFTest(
  fit,
  coef = "conditionTreatment"
)
```

### 11.11 Extract results

```r
da_edgeR <- topTags(
  qlf,
  n = Inf
)$table
```

Inspect:

```r
head(da_edgeR)
```

### 11.12 Identify significant peaks

```r
significant_peaks <- da_edgeR[
  da_edgeR$FDR < 0.05,
]
```

The `FDR` column represents the false discovery rate-adjusted significance measure.

### Important statistical limitation

Two biological replicates per condition provide very limited information about biological variability.

Although the code illustrates the workflow, a real study should use a design with sufficient independent biological replicates and appropriate statistical power.

For paired, donor-matched or multi-factor experiments, the design matrix must reflect the actual experimental structure.

---

## 12. Visualising Differential Accessibility

Visualisation helps researchers understand the magnitude, direction and distribution of accessibility differences.

Common visualisations include:

- Volcano plots.
- Heatmaps.
- Coverage plots.
- Accessibility tracks.
- Peak-level comparisons.

### 12.1 Volcano plot

A volcano plot displays:

- X-axis: Log2 fold change.
- Y-axis: Negative log10 adjusted or unadjusted P-value.

It helps identify peaks with large accessibility differences and strong statistical evidence.

Example:

```r
library(ggplot2)

da_edgeR$peak <- rownames(da_edgeR)

ggplot(
  da_edgeR,
  aes(
    x = logFC,
    y = -log10(FDR)
  )
) +
  geom_point(alpha = 0.5) +
  theme_classic() +
  labs(
    x = "Log2 Fold Change",
    y = "-Log10 FDR",
    title = "Differential Chromatin Accessibility"
  )
```

Check for zero or missing FDR values before plotting because `-log10(0)` is undefined.

### 12.2 Heatmap

A heatmap displays accessibility patterns across selected peaks and samples or cells.

It can reveal:

- Peaks with higher accessibility in one group.
- Clustering of samples.
- Similarity between experimental conditions.
- Potential sample outliers.

Example:

```r
library(pheatmap)

pheatmap(
  normalised_peak_matrix,
  scale = "row"
)
```

The example assumes that `normalised_peak_matrix` contains an appropriately transformed matrix.

Do not apply row scaling to raw counts without first considering library normalisation and suitable transformation.

### 12.3 Coverage plots

Coverage plots show sequencing fragment coverage across a genomic region.

They help compare accessibility patterns at individual loci.

With Signac:

```r
CoveragePlot(
  object = seurat_obj,
  region = "GENE_NAME",
  group.by = "condition"
)
```

Replace `GENE_NAME` with a gene or genomic region available in the annotation.

Coverage plots can help visually inspect whether a candidate peak shows a consistent difference between groups.

---

## 13. Interpreting Differential Accessibility Results

A statistically significant peak indicates that accessibility differs between the comparison groups under the specified model.

It does not automatically identify the gene or biological mechanism responsible for the difference.

### 13.1 Positive fold change

If the comparison is:

```text
Treatment vs Control
```

A positive log2 fold change generally indicates greater accessibility in Treatment.

### 13.2 Negative fold change

A negative log2 fold change generally indicates greater accessibility in Control.

Always confirm the reference group and software-specific fold-change convention.

### 13.3 Adjusted P-value

Many peaks are tested simultaneously.

Multiple-testing correction reduces the chance of identifying false positives simply because many hypotheses were tested.

An adjusted P-value below 0.05 is a commonly used threshold, but it should not replace biological interpretation.

### 13.4 Biological interpretation

A differentially accessible peak may be associated with:

- A promoter becoming more accessible.
- An enhancer becoming more accessible.
- Loss of accessibility at a regulatory element.
- Changes in transcription factor-associated regulatory regions.
- Cell-type-specific regulatory programmes.

The functional consequences must be investigated using additional evidence.

---

## 14. Linking Differentially Accessible Peaks to Genes

Differential accessibility results become more biologically useful when candidate peaks are linked to genes.

### 14.1 Peak annotation

Peaks can be annotated according to their genomic location.

For example:

```r
Annotation(seurat_obj[["peaks"]])
```

Possible categories include:

- Promoter.
- Intron.
- Exon.
- Intergenic region.
- Transcription start site-associated region.

### 14.2 Nearest-gene annotation

A peak near a gene may be associated with that gene as an initial candidate.

However, nearest-gene assignment is not definitive.

### 14.3 Peak-to-gene linking

Methods such as Signac's `LinkPeaks()` can investigate relationships between chromatin accessibility and gene expression.

Example:

```r
links <- LinkPeaks(
  object = seurat_obj,
  peak.assay = "peaks",
  expression.assay = "RNA"
)
```

This requires an appropriate object containing both chromatin accessibility and gene expression measurements.

The method identifies candidate associations between peaks and genes.

It does not prove direct enhancer-promoter interactions.

### 14.4 Integrated interpretation

A stronger hypothesis may be supported when:

1. A peak shows differential accessibility.
2. The peak contains a relevant transcription factor motif.
3. The associated transcription factor is expressed.
4. The peak is linked to a candidate gene.
5. The candidate gene shows a compatible expression pattern.

Independent experimental validation may still be required.

---

## 15. Differential Accessibility and Differential Gene Expression

Chromatin accessibility and gene expression provide different types of information.

| Chromatin accessibility | Gene expression |
|---|---|
| Measures accessibility of genomic regions | Measures RNA abundance |
| Helps identify potential regulatory regions | Shows transcriptional output |
| Can reveal regulatory changes | Can reveal expression changes |
| Does not prove gene activation | Does not identify every regulatory mechanism |

### Example

Suppose a treatment produces:

```text
Promoter accessibility: Increased
Gene expression: Increased
```

This is consistent with a possible relationship between promoter accessibility and increased gene expression.

However, the relationship is not automatically causal.

Another possible result is:

```text
Enhancer accessibility: Increased
Gene expression: Unchanged
```

This may reflect:

- A primed regulatory state.
- A delayed transcriptional response.
- A regulatory region affecting another gene.
- Additional regulatory requirements.

Therefore, accessibility and expression should be interpreted together rather than assumed to change in parallel.

---

## 16. Important Confounding Factors

Differential accessibility analysis can be affected by several sources of variation.

### 16.1 Sequencing depth

Samples with more sequenced fragments may have more detected accessible regions.

### 16.2 Cell quality

Low-quality cells can produce unreliable accessibility measurements.

### 16.3 Batch effects

Different experimental batches may show technical differences.

### 16.4 Cell composition

A condition may contain different proportions of cell types.

If all cell types are analysed together, apparent accessibility differences may reflect cell-composition changes rather than within-cell-type regulatory changes.

### 16.5 Biological variation

Different donors or animals may have naturally different accessibility profiles.

### 16.6 Confounding

If every control sample is processed in one batch and every treated sample in another, it may be impossible to separate batch effects from condition effects.

A statistical model cannot reliably resolve perfect confounding.

---

## 17. Common Problems and Troubleshooting

### Problem 1: Very few differentially accessible peaks

Possible causes:

- Weak biological differences.
- Low sequencing depth.
- Poor peak quality.
- Small sample size.
- Inappropriate comparison groups.
- High biological variability.

Possible solutions:

- Review quality control results.
- Check peak-calling consistency.
- Inspect sample-level accessibility.
- Confirm the statistical design.
- Consider whether the study has adequate power.

### Problem 2: Too many significant peaks

Possible causes:

- Technical differences between groups.
- Incorrect model specification.
- Pseudoreplication.
- Inadequate multiple-testing correction.
- Strong batch or sample confounding.

Possible solutions:

- Review biological replicate information.
- Use sample-aware statistical analysis.
- Check covariates.
- Examine normalisation.
- Inspect representative peaks visually.

### Problem 3: Fold changes are difficult to interpret

Possible causes:

- Unclear comparison order.
- Incorrect reference group.
- Different software conventions.
- Low accessibility in both groups.

Possible solutions:

```r
levels(Idents(seurat_obj))
```

Confirm the comparison:

```r
table(Idents(seurat_obj))
```

Inspect the output columns:

```r
colnames(da_results)
```

Always state which group is the reference when reporting fold changes.

### Problem 4: Differential accessibility does not match gene expression

Possible causes:

- The peak regulates a different gene.
- The region is a distal enhancer.
- Accessibility changes precede expression changes.
- Additional regulatory factors are required.
- The peak is not functionally active.

Possible solutions:

- Annotate the peak.
- Examine peak-to-gene links.
- Inspect nearby and distal genes.
- Compare transcription factor information.
- Consider independent validation.

### Problem 5: Signac returns errors

Check the assay:

```r
Assays(seurat_obj)
```

Check identities:

```r
table(Idents(seurat_obj))
```

Check metadata:

```r
head(seurat_obj@meta.data)
```

Check the peak matrix:

```r
dim(seurat_obj[["peaks"]])
```

Check installed versions:

```r
packageVersion("Seurat")
packageVersion("Signac")
```

Make sure that the selected identities and metadata columns exist.

---

## 18. Best Practices

1. Define a biologically meaningful comparison before analysis.
2. Use high-quality cells and reliable peak sets.
3. Confirm that all samples use compatible genome coordinates.
4. Inspect sample-level metadata before testing.
5. Account for sequencing depth and relevant technical variables.
6. Preserve biological replicate information.
7. Avoid treating cells from the same sample as independent biological replicates.
8. Prefer sample-aware or pseudobulk approaches for replicated condition comparisons.
9. Apply appropriate normalisation and multiple-testing correction.
10. Interpret fold changes using the correct reference group.
11. Examine significant peaks using coverage plots.
12. Link peaks to genes cautiously.
13. Integrate accessibility results with gene expression and motif analysis.
14. Report the statistical model and all relevant covariates.
15. Validate important biological conclusions independently.

---

## 19. Practical Exercise: Interpreting Differential Accessibility

Consider the following hypothetical results:

| Peak | Log2FC (Treatment vs Control) | Adjusted P-value |
|---|---:|---:|
| Peak 1 | 2.0 | 0.001 |
| Peak 2 | -1.5 | 0.004 |
| Peak 3 | 0.3 | 0.450 |
| Peak 4 | -2.2 | 0.020 |

### Questions

1. Which peaks show significant differential accessibility at an adjusted P-value threshold of 0.05?
2. Which peaks are more accessible in Treatment?
3. Which peaks are more accessible in Control?
4. Why should Peak 3 not be considered statistically significant?
5. Does a positive fold change prove that a nearby gene is upregulated?
6. Why should biological replicates be considered?

### Suggested interpretation

- Peaks 1, 2 and 4 are significant.
- Peak 1 is more accessible in Treatment.
- Peaks 2 and 4 are more accessible in Control.
- Peak 3 is not significant at the selected threshold.
- A positive fold change does not prove that a nearby gene is upregulated.
- Biological replicates are needed to estimate biological variability and support reliable condition-level conclusions.

These values are hypothetical and are intended for practice only.

---

## 20. Practical Exercise: Plan a Differential Accessibility Analysis

Imagine an experiment comparing control and treated embryos.

The dataset contains:

- scATAC-seq fragment files.
- Peak coordinates.
- Cell barcodes.
- Cell-type annotations.
- Sample identifiers.
- Treatment information.

Write down how you would perform the analysis.

Your plan should include:

1. Check cell-level quality control.
2. Confirm the peak set and genome assembly.
3. Inspect sample and condition metadata.
4. Select the cell population of interest.
5. Generate or obtain a peak-by-cell matrix.
6. Inspect biological replicate numbers.
7. Aggregate counts by sample and cell type when appropriate.
8. Perform differential accessibility analysis.
9. Apply multiple-testing correction.
10. Visualise significant peaks.
11. Annotate candidate regulatory regions.
12. Integrate motif and gene-expression information.
13. Report limitations and reproducibility details.

---

## 21. Reproducibility Checklist

Before reporting differential accessibility analysis, record:

```text
[ ] Genome assembly
[ ] Peak-calling method
[ ] Peak set used
[ ] Number of cells included
[ ] Cell filtering criteria
[ ] Biological replicate numbers
[ ] Sample and condition metadata
[ ] Comparison groups
[ ] Accessibility assay
[ ] Statistical test
[ ] Normalisation method
[ ] Covariates included
[ ] Multiple-testing correction
[ ] Fold-change convention
[ ] Significant peak threshold
[ ] Software versions
[ ] Peak annotation method
[ ] Peak-to-gene linking method
```

For pseudobulk analysis, additionally record:

```text
[ ] Cell population used
[ ] Sample-level aggregation method
[ ] Minimum cell count per sample
[ ] Count filtering method
[ ] Library normalisation
[ ] Statistical design formula
[ ] Biological replicate structure
```

---

## 22. Key Takeaways

- Differential chromatin accessibility analysis identifies genomic regions with different accessibility between groups.
- The peak-by-cell matrix provides the basis for comparing accessibility.
- Signac supports differential accessibility analysis using functions such as `FindMarkers()`.
- Logistic regression can compare peak accessibility while accounting for specified covariates.
- Biological replicates are essential for reliable condition-level inference.
- Pseudobulk analysis aggregates counts by biological sample and cell type.
- edgeR can analyse pseudobulk peak counts using count-based statistical models.
- Volcano plots, heatmaps and coverage plots help interpret results.
- Differentially accessible peaks may represent promoters, enhancers or other regulatory regions.
- Peak-to-gene associations are hypotheses, not automatic proof of regulation.
- Chromatin accessibility and gene expression provide complementary information.
- Strong conclusions require careful statistical design and biological validation.

---

## 23. References and Documentation

1. Signac Documentation: https://stuartlab.org/signac/
2. Seurat Documentation: https://satijalab.org/seurat/
3. edgeR Bioconductor Documentation: https://bioconductor.org/packages/edgeR/
4. Bioconductor: https://www.bioconductor.org/
5. Signac differential accessibility documentation: https://stuartlab.org/signac/articles/
6. chromVAR Documentation: https://greenleaflab.github.io/chromVAR/
7. Schep AN et al. (2017). chromVAR: Inferring transcription-factor-associated accessibility from single-cell epigenomic data. *Nature Methods*.
8. Lun ATL and Marioni JC (2017). Overcoming confounding plate effects in differential expression analyses of single-cell RNA-seq data. *Biostatistics*. The sample-aware principles are relevant more broadly, although the paper focuses on RNA-seq.
9. Chen H et al. (2018). Differential ATAC-seq analysis using edgeR. Consult the relevant software and method documentation when selecting a count-based model for a particular experimental design.
