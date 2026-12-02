
# 03. Cell Filtering and Low-Quality Cell Identification

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why cell filtering is performed in single-cell RNA-seq.
- Identify common characteristics of low-quality cells.
- Understand the difference between low-quality cells and genuine biological outliers.
- Select filtering criteria using QC metrics.
- Understand lower and upper filtering thresholds.
- Apply cell filtering in Seurat and Scanpy.
- Compare datasets before and after filtering.
- Record filtering decisions for reproducibility.
- Recognise the limitations of threshold-based filtering.

---

## 2. Introduction to cell filtering

After calculating and visualising quality-control metrics, the next step is to evaluate which cells should be retained for downstream analysis.

**Cell filtering** is the process of excluding selected cell profiles that do not meet justified quality criteria.

The purpose is to reduce the influence of unreliable expression profiles.

Common reasons for excluding cells include:

- Extremely low gene detection.
- Very low total RNA counts.
- High mitochondrial RNA percentage.
- Evidence of poor RNA quality.
- Empty droplets incorrectly included as cells.
- Other experimental or technical problems.

However, not every unusual cell is necessarily poor quality.

For example:

- A small cell may naturally contain fewer RNA molecules.
- A metabolically active cell may have a relatively high mitochondrial percentage.
- A large cell may have high total RNA counts.
- A rare cell population may express fewer genes than the majority population.

Therefore, filtering must be based on the dataset and biological question rather than arbitrary universal thresholds.

---

## 3. Why is cell filtering necessary?

Poor-quality cell profiles can affect downstream analysis.

### 3.1 Effects on gene-expression analysis

Low-quality cells may have incomplete or distorted expression profiles.

This can affect the detection of marker genes and the interpretation of gene-expression patterns.

### 3.2 Effects on dimensionality reduction

Dimensionality-reduction methods such as PCA use patterns of variation in gene expression.

Poor-quality cells may introduce unwanted variation and influence the resulting representation.

### 3.3 Effects on clustering

Clustering methods group cells according to similarities in their expression profiles.

Technical artefacts may cause cells to form misleading clusters.

### 3.4 Effects on cell-type annotation

Incorrect expression profiles can make cell-type identification difficult.

For example, damaged cells may show altered expression of stress-associated genes.

### 3.5 Effects on differential expression analysis

Poor-quality cells may influence estimates of gene expression between groups.

This can complicate biological interpretation.

---

## 4. Characteristics of low-quality cells

Several QC metrics can help identify cells that may be unsuitable.

### 4.1 Low number of detected genes

A cell with very few detected genes may have:

- Low RNA content.
- Poor RNA capture.
- Degraded RNA.
- Low sequencing coverage.
- Cell damage.

However, genuine cell types may naturally have fewer detected genes.

### 4.2 Low total RNA counts

Low total counts may indicate:

- Poor RNA capture.
- Low cellular RNA content.
- Low sequencing depth.
- Poor-quality material.

Total counts should be interpreted in relation to sequencing depth and the characteristics of the sample.

### 4.3 High mitochondrial percentage

A high proportion of mitochondrial counts may be associated with:

- Cell damage.
- Loss of cytoplasmic RNA.
- Cellular stress.
- Particular biological cell states.

A high mitochondrial percentage is not sufficient by itself to prove that a cell is low quality.

### 4.4 Unusually high gene detection and counts

Cells with unusually high gene counts and total counts may represent:

- Genuine large or transcriptionally active cells.
- Cells with high RNA content.
- Potential doublets.

Additional doublet-detection methods may be required.

---

## 5. Lower and upper filtering thresholds

Filtering commonly uses lower and upper limits for selected QC metrics.

### 5.1 Lower thresholds

A lower threshold excludes cells with values below a specified limit.

Examples:

- Very few detected genes.
- Very low total counts.

Conceptually:

```text
Retain cells with detected genes >= selected minimum
```

### 5.2 Upper thresholds

An upper threshold excludes cells with values above a specified limit.

Examples:

- Extremely high total counts.
- Extremely high detected-gene counts.
- High mitochondrial percentage, when justified by the dataset.

Conceptually:

```text
Retain cells with mitochondrial percentage <= selected maximum
```

### 5.3 Combining thresholds

Multiple criteria can be combined.

For example:

```text
Retain cells if:

Detected genes >= lower limit

AND

Detected genes <= upper limit

AND

Total counts >= lower limit

AND

Mitochondrial percentage <= selected maximum
```

The limits must be determined from the actual dataset.

They should not be copied automatically from another study.

---

## 6. Choosing filtering thresholds

There is no single set of thresholds that works for every single-cell dataset.

Threshold selection depends on:

- Tissue type.
- Cell type.
- Organism.
- Experimental condition.
- Cell isolation method.
- Sequencing chemistry.
- Sequencing depth.
- Sample quality.
- Research objective.

### 6.1 Examine QC distributions

Before filtering, inspect:

- Violin plots.
- Histograms.
- Scatter plots.
- Sample-level QC distributions.

Look for unusual values and potential groups of poor-quality cells.

### 6.2 Compare samples

If multiple samples are present, compare their QC metrics.

One sample may have a different distribution because of sample preparation or biological differences.

### 6.3 Use biological knowledge

Consider whether a cell population naturally has unusual RNA characteristics.

For example, a cell type with high mitochondrial activity may have a different mitochondrial percentage from other populations.

### 6.4 Document the reasoning

Record:

- Which metrics were used.
- Which thresholds were selected.
- Why the thresholds were selected.
- How many cells were excluded.
- How many cells remained.

This information is important for reproducibility.

---

## 7. Illustrative filtering example

Consider a hypothetical dataset with the following cell-level QC measurements.

| Cell | Detected genes | Total counts | Mitochondrial percentage |
|---|---:|---:|---:|
| Cell A | 1,500 | 4,000 | 5% |
| Cell B | 100 | 200 | 40% |
| Cell C | 3,000 | 8,000 | 6% |
| Cell D | 5,800 | 20,000 | 4% |
| Cell E | 800 | 1,500 | 12% |
| Cell F | 1,900 | 5,000 | 8% |

These values are illustrative and are not recommended universal thresholds.

Suppose the researcher decides, after examining the full dataset, to investigate cells with:

- Fewer than 200 detected genes.
- Very low total counts.
- Mitochondrial percentage above a dataset-specific limit.

Cell B would be a strong candidate for further investigation because it has low gene detection, low counts and a high mitochondrial percentage.

Cell D should not automatically be removed because its high counts and gene detection may reflect genuine biology or a doublet.

The final decision requires additional evidence.

---

## 8. Filtering cells using Seurat

Seurat provides the `subset()` function for selecting cells based on metadata values.

### 8.1 Inspect the QC metadata

```r
head(seurat_object@meta.data)

summary(seurat_object$nFeature_RNA)

summary(seurat_object$nCount_RNA)

summary(seurat_object$percent.mt)
```

### 8.2 Apply illustrative filtering criteria

The following thresholds are examples only.

Replace them with criteria justified by your dataset.

```r
filtered_object <- subset(
    seurat_object,
    subset =
        nFeature_RNA >= 200 &
        nFeature_RNA <= 6000 &
        nCount_RNA >= 500 &
        percent.mt <= 20
)
```

The expression uses logical AND (`&`).

A cell must satisfy all the conditions to be retained.

### 8.3 Inspect the filtered object

```r
filtered_object
```

Check the number of cells:

```r
ncol(seurat_object)

ncol(filtered_object)
```

Check the number of genes:

```r
nrow(seurat_object)

nrow(filtered_object)
```

### 8.4 Compare QC distributions before and after filtering

Before filtering:

```r
VlnPlot(
    seurat_object,
    features = c(
        "nFeature_RNA",
        "nCount_RNA",
        "percent.mt"
    ),
    ncol = 3
)
```

After filtering:

```r
VlnPlot(
    filtered_object,
    features = c(
        "nFeature_RNA",
        "nCount_RNA",
        "percent.mt"
    ),
    ncol = 3
)
```

Compare the distributions to assess the effect of filtering.

### 8.5 Preserve the original object

Do not overwrite the original object immediately.

Keep separate objects for the original and filtered data:

```r
original_object <- seurat_object

filtered_object <- subset(
    original_object,
    subset =
        nFeature_RNA >= 200 &
        percent.mt <= 20
)
```

The thresholds remain illustrative.

Preserving the original object makes it easier to review and revise filtering decisions.

---

## 9. Filtering cells using Scanpy

Scanpy provides functions for filtering cells using gene counts and total counts.

### 9.1 Inspect QC metadata

```python
print(adata.obs.head())

print(adata.obs["n_genes_by_counts"].describe())

print(adata.obs["total_counts"].describe())

print(adata.obs["pct_counts_mt"].describe())
```

### 9.2 Apply illustrative filtering criteria

The following example uses hypothetical thresholds.

```python
adata_filtered = adata[
    (adata.obs["n_genes_by_counts"] >= 200) &
    (adata.obs["n_genes_by_counts"] <= 6000) &
    (adata.obs["total_counts"] >= 500) &
    (adata.obs["pct_counts_mt"] <= 20)
].copy()
```

The `.copy()` method creates an independent AnnData object.

This helps avoid accidental modification of the original object through a view.

### 9.3 Inspect the filtered dataset

```python
print(adata_filtered)
```

Check the number of cells:

```python
print("Original cells:", adata.n_obs)

print("Filtered cells:", adata_filtered.n_obs)
```

Check the number of genes:

```python
print("Original genes:", adata.n_vars)

print("Filtered genes:", adata_filtered.n_vars)
```

### 9.4 Compare QC metrics

Before filtering:

```python
sc.pl.violin(
    adata,
    [
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt"
    ],
    multi_panel=True
)
```

After filtering:

```python
sc.pl.violin(
    adata_filtered,
    [
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt"
    ],
    multi_panel=True
)
```

---

## 10. Filtering cells using individual QC criteria

It is useful to understand how each filtering condition works separately.

### 10.1 Filter by detected genes in Seurat

```r
filtered_genes <- subset(
    seurat_object,
    subset = nFeature_RNA >= 200
)
```

### 10.2 Filter by total counts in Seurat

```r
filtered_counts <- subset(
    seurat_object,
    subset = nCount_RNA >= 500
)
```

### 10.3 Filter by mitochondrial percentage in Seurat

```r
filtered_mito <- subset(
    seurat_object,
    subset = percent.mt <= 20
)
```

These are separate examples. They each start from the original object.

### 10.4 Filter by detected genes in Scanpy

```python
adata_gene_filtered = adata[
    adata.obs["n_genes_by_counts"] >= 200
].copy()
```

### 10.5 Filter by total counts in Scanpy

```python
adata_count_filtered = adata[
    adata.obs["total_counts"] >= 500
].copy()
```

### 10.6 Filter by mitochondrial percentage in Scanpy

```python
adata_mito_filtered = adata[
    adata.obs["pct_counts_mt"] <= 20
].copy()
```

These examples demonstrate the filtering syntax, not recommended universal limits.

---

## 11. Removing genes detected in very few cells

Cell filtering and gene filtering are different operations.

Cell filtering removes selected cell profiles.

Gene filtering removes selected genes from the expression matrix.

A gene may be removed if it is detected in very few cells and is not relevant to the analysis.

However, rare genes may be biologically important, particularly when studying rare cell populations or specific developmental processes.

### 11.1 In Seurat

```r
filtered_object <- subset(
    filtered_object,
    features = rownames(filtered_object)[
        Matrix::rowSums(
            GetAssayData(
                filtered_object,
                assay = "RNA",
                layer = "counts"
            ) > 0
        ) >= 3
    ]
)
```

This example retains genes detected in at least three cells.

The threshold is illustrative.

### 11.2 In Scanpy

```python
sc.pp.filter_genes(
    adata_filtered,
    min_cells=3
)
```

This removes genes detected in fewer than three cells.

The appropriate threshold depends on the study.

---

## 12. Measuring filtering efficiency

After filtering, calculate how many cells were retained and excluded.

### 12.1 In R

```r
original_cells <- ncol(seurat_object)

remaining_cells <- ncol(filtered_object)

removed_cells <- original_cells - remaining_cells

retained_percentage <- (
    remaining_cells / original_cells
) * 100

removed_percentage <- (
    removed_cells / original_cells
) * 100

cat("Original cells:", original_cells, "\n")

cat("Remaining cells:", remaining_cells, "\n")

cat("Removed cells:", removed_cells, "\n")

cat("Retained percentage:", retained_percentage, "\n")

cat("Removed percentage:", removed_percentage, "\n")
```

### 12.2 In Python

```python
original_cells = adata.n_obs

remaining_cells = adata_filtered.n_obs

removed_cells = original_cells - remaining_cells

retained_percentage = (
    remaining_cells / original_cells
) * 100

removed_percentage = (
    removed_cells / original_cells
) * 100

print("Original cells:", original_cells)

print("Remaining cells:", remaining_cells)

print("Removed cells:", removed_cells)

print("Retained percentage:", retained_percentage)

print("Removed percentage:", removed_percentage)
```

These calculations help quantify the impact of filtering.

A high percentage of removed cells should prompt investigation into sample quality and threshold selection.

---

## 13. Comparing filtering across samples

When a study contains multiple samples, examine the number of retained cells in each sample.

A filtering procedure may affect samples differently.

For example, one sample may lose a substantially larger proportion of cells than another.

This could indicate:

- Differences in sample quality.
- Different tissue composition.
- Different processing conditions.
- Unequal sequencing depth.
- Overly restrictive filtering.

### In Seurat

If sample identity is stored in `orig.ident`:

```r
table(seurat_object$orig.ident)

table(filtered_object$orig.ident)
```

### In Scanpy

If sample identity is stored in `adata.obs["sample"]`:

```python
print(adata.obs["sample"].value_counts())

print(adata_filtered.obs["sample"].value_counts())
```

The metadata column name must match the dataset.

For rigorous comparison, calculate both retained and removed proportions for every sample.

---

## 14. Filtering and biological interpretation

Filtering can improve data quality, but excessive filtering can remove meaningful biological information.

This is particularly important when studying rare cell populations.

### Example: rare cell populations

Suppose a dataset contains:

- 90% common cell populations.
- 10% rare cell populations.

The rare population may naturally have different RNA characteristics.

If filtering thresholds are selected based only on the dominant population, genuine rare cells may be removed.

### Example: developmental samples

Different developmental stages may contain cells with different transcriptional activity and RNA content.

Applying one threshold without considering developmental biology may introduce bias.

### Important principle

Filtering should remove unreliable measurements, not simply make every cell look similar.

Retain genuine biological heterogeneity whenever possible.

---

## 15. Common mistakes during cell filtering

### Mistake 1: Applying arbitrary thresholds

Using thresholds without examining the dataset can remove valid cells.

**Correction:** Examine QC distributions and justify each threshold.

### Mistake 2: Removing every cell with high mitochondrial percentage

Some cell types naturally show higher mitochondrial expression.

**Correction:** Consider cell identity, tissue biology and other QC measurements.

### Mistake 3: Removing all cells with high total counts

High RNA content does not automatically indicate a doublet.

**Correction:** Use dedicated doublet-detection methods.

### Mistake 4: Ignoring sample-specific filtering effects

A filtering rule may remove many more cells from one sample.

**Correction:** Compare retention rates across samples and conditions.

### Mistake 5: Overwriting the original expression object

This makes it difficult to investigate alternative filtering criteria.

**Correction:** Preserve the original object and create a separate filtered object.

### Mistake 6: Removing rare populations without investigation

Rare populations may be biologically meaningful.

**Correction:** Examine unusual populations before excluding them.

### Mistake 7: Reporting only the final number of cells

The number of retained cells alone does not explain the filtering procedure.

**Correction:** Report the metrics, thresholds, rationale and number of excluded cells.

---

## 16. Practical exercise

Use a single-cell dataset in Seurat or Scanpy.

### Part A: Inspect the original dataset

Record:

- Number of cells.
- Number of genes.
- Distribution of detected genes.
- Distribution of total counts.
- Distribution of mitochondrial percentage.

### Part B: Select filtering criteria

After examining the QC distributions, identify:

- A justified lower limit for detected genes.
- Whether an upper limit for detected genes is needed.
- A justified lower limit for total counts, if appropriate.
- Whether mitochondrial filtering is justified.

Write down why you selected each criterion.

### Part C: Apply filtering

Create a new filtered object.

Do not overwrite the original object.

### Part D: Evaluate the result

Record:

- Original cell count.
- Retained cell count.
- Removed cell count.
- Retained percentage.
- Removed percentage.

Compare the QC distributions before and after filtering.

### Part E: Evaluate sample representation

If multiple samples are present:

- Compare cell counts before filtering.
- Compare cell counts after filtering.
- Identify samples with unusually high cell loss.
- Consider possible biological and technical explanations.

---

## 17. Self-assessment questions

1. What is cell filtering?
2. Why is cell filtering performed before downstream analysis?
3. What is the difference between a lower and an upper threshold?
4. Why should filtering thresholds be dataset-specific?
5. What does a low number of detected genes indicate?
6. Why should high mitochondrial percentage be interpreted carefully?
7. Why are unusually high counts not sufficient to identify doublets?
8. What is the difference between cell filtering and gene filtering?
9. Why should the original dataset be preserved?
10. Why should filtering outcomes be compared across samples?
11. How can aggressive filtering affect rare cell populations?
12. What information should be included when reporting filtering decisions?

---

## 18. Key points to remember

- Cell filtering excludes selected cell profiles based on justified quality criteria.
- Low detected genes and low total counts may indicate poor-quality profiles.
- High mitochondrial percentage may indicate cellular stress or damage, but is not conclusive.
- High counts may reflect genuine biology or potential doublets.
- Filtering can use lower and upper thresholds.
- Thresholds must be selected according to the dataset and biological question.
- Seurat uses `subset()` for metadata-based cell filtering.
- Scanpy supports filtering through AnnData indexing and QC functions.
- Cell filtering and gene filtering are separate operations.
- Filtering should be evaluated across samples.
- Excessive filtering can remove genuine rare populations.
- Preserve original data and document every filtering decision.

---

## 19. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.  
   https://doi.org/10.15252/msb.20188746

2. Amezquita RA et al. (2020). Orchestrating single-cell analysis with Bioconductor. *Nature Methods*.  
   https://doi.org/10.1038/s41592-019-0654-x

3. Wolf FA, Angerer P, Theis FJ. (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology*.  
   https://doi.org/10.1186/s13059-017-1382-0

4. Seurat documentation.  
   https://satijalab.org/seurat/

5. Scanpy documentation — Preprocessing.  
   https://scanpy.readthedocs.io/en/stable/api/index.html

6. 10x Genomics support — Single Cell Gene Expression.  
   https://www.10xgenomics.com/support
