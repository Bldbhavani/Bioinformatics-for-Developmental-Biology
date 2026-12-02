
# 07. Gene Filtering and Feature-Level Quality Control

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why gene-level QC is performed in single-cell RNA-seq.
- Understand the difference between cell filtering and gene filtering.
- Identify genes detected in very few cells.
- Understand gene detection frequency and expression counts.
- Explain why lowly detected genes may be removed.
- Recognise when lowly expressed genes may still be biologically important.
- Apply gene filtering using Seurat and Scanpy.
- Understand mitochondrial, ribosomal and other gene categories.
- Compare gene-level information before and after filtering.
- Document gene-filtering decisions.

---

## 2. Introduction to gene-level quality control

After cell-level QC and filtering, the expression matrix may still contain genes that provide limited information for the intended analysis.

For example:

- Genes detected in only one cell.
- Genes detected in very few cells.
- Features with extremely low total counts.
- Uninformative features that add computational complexity.

**Gene filtering** is the process of excluding selected genes or features from an expression matrix according to defined criteria.

The purpose is to reduce unnecessary features while retaining biologically meaningful information.

Gene filtering is different from cell filtering.

- Cell filtering removes selected cells or barcodes.
- Gene filtering removes selected genes or features.

Both operations can influence downstream analysis.

---

## 3. Why is gene filtering necessary?

### 3.1 Remove genes with very limited detection

Some genes may be detected in only one or two cells.

Depending on the study, these genes may contribute little information to broad downstream analyses.

### 3.2 Reduce computational complexity

Large expression matrices contain thousands of genes.

Removing features that are not useful for the intended analysis can reduce the size of the data being processed.

### 3.3 Reduce noise from very low detection

Genes detected in very few cells may contribute unstable measurements.

Filtering can help focus analysis on genes with sufficient detection.

### 3.4 Improve downstream analysis

The inclusion of extremely low-detection genes may affect some analyses, particularly when feature selection or statistical modelling is involved.

However, gene filtering is not guaranteed to improve every analysis.

The filtering strategy should match the analytical objective.

---

## 4. Understanding gene detection frequency

Gene detection frequency describes the number or proportion of cells in which a gene is detected.

For example, consider a hypothetical dataset containing 1,000 cells.

| Gene | Number of cells with detected expression |
|---|---:|
| Gene A | 850 |
| Gene B | 420 |
| Gene C | 25 |
| Gene D | 3 |
| Gene E | 1 |

Gene A is detected in most cells.

Gene E is detected in only one cell.

A researcher may decide to remove genes detected in fewer than a selected number of cells.

However, low detection frequency does not automatically mean that a gene is unimportant.

A rare cell population may express a biologically important gene in only a small number of cells.

---

## 5. Gene expression counts and detection

Two related measurements are useful for gene-level QC.

### 5.1 Total counts per gene

This is the total number of observed counts for a gene across all cells.

For example:

```text
Gene A:

Cell 1 = 5 counts
Cell 2 = 3 counts
Cell 3 = 0 counts
Cell 4 = 7 counts

Total counts = 15
```

### 5.2 Number of cells expressing a gene

This is the number of cells in which the gene has a non-zero count.

Using the same example:

```text
Gene A:

Cell 1 = 5 counts
Cell 2 = 3 counts
Cell 3 = 0 counts
Cell 4 = 7 counts

Number of expressing cells = 3
```

These measurements are related but not identical.

A gene may have:

- High total counts in a small number of cells.
- Low counts across many cells.
- Low total counts and low detection frequency.

Both measurements can help guide filtering decisions.

---

## 6. Common categories of genes examined during QC

### 6.1 Mitochondrial genes

Mitochondrial genes encode components associated with mitochondrial function.

Their expression is commonly used to calculate the proportion of mitochondrial counts per cell.

Mitochondrial genes are generally not removed automatically simply because they are mitochondrial.

Their expression can provide useful biological information.

### 6.2 Ribosomal genes

Ribosomal genes encode components of ribosomes.

They are often examined because their expression may contribute substantially to total RNA counts.

Ribosomal genes can also be biologically informative.

Do not remove them automatically without considering the analysis.

### 6.3 Haemoglobin genes

In blood-related samples, haemoglobin-associated genes may be highly expressed.

Their presence can reflect genuine biological composition or sample-specific contamination.

Interpret them according to the tissue and study.

### 6.4 Sex-linked genes

Genes on sex chromosomes may be useful for studying sex-specific expression.

They should not be removed automatically.

### 6.5 Stress-associated genes

Some genes are associated with stress responses caused by tissue processing or cellular damage.

Their expression may help identify sample-preparation effects.

However, stress responses may also be genuine biological phenomena.

---

## 7. Selecting gene-filtering thresholds

There is no universal threshold for removing lowly detected genes.

Threshold selection depends on:

- Number of cells.
- Sequencing depth.
- Tissue type.
- Cell populations.
- Experimental design.
- Research question.
- Downstream analytical method.

### 7.1 Minimum number of cells

A common strategy is to retain genes detected in at least a specified number of cells.

For example:

```text
Retain genes detected in at least 3 cells.
```

The value is illustrative, not universal.

### 7.2 Minimum detection proportion

Another strategy is to retain genes detected in at least a specified proportion of cells.

For example:

```text
Retain genes detected in at least 1% of cells.
```

This approach scales with dataset size.

However, a proportion-based threshold may remove genes expressed only in rare cell populations.

### 7.3 Minimum total counts

Genes may also be filtered according to their total counts across all cells.

For example:

```text
Retain genes with total counts >= 10.
```

Again, this is only an illustrative threshold.

### Important consideration

A gene detected in a small number of cells may be a useful marker of a rare population.

Filtering decisions should not be based only on how frequently a gene is detected.

---

## 8. Gene filtering in Seurat

Seurat stores expression data in an assay.

The raw count matrix can be accessed using `GetAssayData()`.

### 8.1 Inspect the expression matrix

```r
library(Seurat)

counts_matrix <- GetAssayData(
    seurat_object,
    assay = "RNA",
    layer = "counts"
)
```

The matrix generally has:

```text
Rows    = genes
Columns = cells
```

### 8.2 Calculate the number of cells expressing each gene

```r
gene_detection <- Matrix::rowSums(
    counts_matrix > 0
)
```

This calculates how many cells have a non-zero count for each gene.

### 8.3 Inspect detection frequency

```r
head(gene_detection)
```

Summarise the values:

```r
summary(gene_detection)
```

### 8.4 Retain genes detected in at least three cells

This is an illustrative threshold.

```r
keep_genes <- gene_detection >= 3

filtered_counts <- counts_matrix[
    keep_genes,
]
```

### 8.5 Create a filtered Seurat object

```r
filtered_object <- CreateSeuratObject(
    counts = filtered_counts,
    project = "Gene_Filtered_Data"
)
```

This creates a new object containing the retained genes.

The original object should be preserved.

### 8.6 Compare the number of genes

```r
cat(
    "Original genes:",
    nrow(counts_matrix),
    "\n"
)

cat(
    "Retained genes:",
    nrow(filtered_counts),
    "\n"
)

cat(
    "Removed genes:",
    nrow(counts_matrix) - nrow(filtered_counts),
    "\n"
)
```

---

## 9. Gene filtering in Scanpy

Scanpy provides `sc.pp.filter_genes()` for filtering genes according to their detection frequency or total counts.

### 9.1 Inspect the AnnData object

```python
import scanpy as sc

print(adata)
```

In AnnData:

```text
Rows    = cells
Columns = genes
```

### 9.2 Calculate gene detection frequency

```python
import numpy as np

gene_detection = np.asarray(
    (adata.X > 0).sum(axis=0)
).ravel()
```

This calculates the number of cells in which each gene is detected.

### 9.3 Inspect the detection values

```python
print(gene_detection[:10])

print(gene_detection.min())

print(gene_detection.max())
```

### 9.4 Filter genes detected in at least three cells

Create a copy before filtering:

```python
adata_gene_filtered = adata.copy()

sc.pp.filter_genes(
    adata_gene_filtered,
    min_cells=3
)
```

The threshold is illustrative.

### 9.5 Inspect the filtered object

```python
print("Original shape:", adata.shape)

print("Filtered shape:", adata_gene_filtered.shape)
```

The shape is reported as:

```text
(number of cells, number of genes)
```

### 9.6 Alternative: filter using total counts

```python
adata_count_filtered = adata.copy()

sc.pp.filter_genes(
    adata_count_filtered,
    min_counts=10
)
```

This retains genes with at least ten total counts across the dataset.

The value is illustrative and should be selected according to the dataset.

---

## 10. Filtering genes versus selecting highly variable genes

These are two different procedures.

### Gene filtering

Gene filtering removes genes that do not meet basic criteria.

Examples:

- Genes detected in fewer than three cells.
- Genes with extremely low total counts.

### Highly variable gene selection

Highly variable gene selection identifies genes showing relatively high variation across cells.

These genes may be useful for:

- PCA.
- Clustering.
- Dimensionality reduction.
- Identification of cell populations.

### Comparison

| Feature | Gene filtering | Highly variable gene selection |
|---|---|---|
| Main purpose | Remove selected low-information genes | Identify informative variable genes |
| Main criterion | Detection frequency or total counts | Expression variability |
| Typical result | Reduced feature set | Selected subset of variable genes |
| Example | `filter_genes()` | `FindVariableFeatures()` or `highly_variable_genes()` |

A gene can pass basic filtering but not be selected as highly variable.

Similarly, a gene important for a specific biological question may not be highly variable across the entire dataset.

---

## 11. Visualising gene-level QC

Visualisation helps assess how gene filtering affects the expression matrix.

### 11.1 Distribution of genes detected per cell

This is a cell-level metric, but it can help assess the overall dataset before and after gene filtering.

In Seurat:

```r
VlnPlot(
    seurat_object,
    features = "nFeature_RNA"
)
```

In Scanpy:

```python
sc.pl.violin(
    adata,
    keys="n_genes_by_counts"
)
```

### 11.2 Distribution of gene detection frequency

In R:

```r
hist(
    gene_detection,
    breaks = 50,
    main = "Gene Detection Frequency",
    xlab = "Number of Cells Detecting Each Gene"
)
```

In Python:

```python
import matplotlib.pyplot as plt

plt.hist(
    gene_detection,
    bins=50
)

plt.xlabel("Number of Cells Detecting Each Gene")

plt.ylabel("Number of Genes")

plt.title("Gene Detection Frequency")

plt.show()
```

These plots help examine how many genes are detected in very few cells.

### 11.3 Compare the number of retained genes

Record:

- Number of genes before filtering.
- Number of genes after filtering.
- Number of genes removed.

Do not assume that removing more genes always improves the analysis.

---

## 12. Special considerations for rare cell populations

Gene filtering can affect rare cell populations.

Consider a dataset containing:

- 9,000 common cells.
- 500 cells from a rare population.

A marker gene expressed in all 500 rare cells may be important even though it is detected in only a small proportion of the full dataset.

A strict global detection threshold could remove this gene.

This may affect:

- Rare-cell identification.
- Cell-type annotation.
- Marker-gene analysis.
- Differential expression.
- Biological interpretation.

### Practical recommendation

Before applying strict gene filters:

1. Consider the number of cells in rare populations.
2. Identify genes that may be important for the research question.
3. Check whether the filtering strategy removes those genes.
4. Preserve the original expression matrix.
5. Document the criteria.

---

## 13. Important considerations for downstream analysis

Gene filtering should be performed according to the analytical workflow.

### 13.1 Normalisation

Normalisation is used to make expression measurements more comparable across cells.

Gene filtering may be performed before or as part of a preprocessing workflow, depending on the method.

### 13.2 Highly variable gene selection

Basic gene filtering commonly occurs before highly variable gene selection.

The exact order depends on the workflow.

### 13.3 Differential expression

For differential-expression analysis, retain genes that may be relevant to the comparison.

Some methods also apply their own expression and statistical filtering.

### 13.4 Cell-type annotation

Do not remove known marker genes simply because they are detected in a small number of cells.

### 13.5 Pathway analysis

A gene that is rare in the full dataset may still be important in a specific cell population or biological pathway.

---

## 14. Common mistakes and troubleshooting

### Mistake 1: Removing all lowly detected genes without considering biology

Rare cell markers may be removed.

**Correction:** Consider the biological objective and rare populations before selecting thresholds.

### Mistake 2: Confusing gene filtering with highly variable gene selection

These methods have different objectives.

**Correction:** Perform basic filtering and variable-gene selection as separate steps.

### Mistake 3: Applying the same threshold to every dataset

Different datasets have different numbers of cells and sequencing depths.

**Correction:** Select thresholds according to the dataset.

### Mistake 4: Filtering mitochondrial genes automatically

Mitochondrial genes can contain biologically useful information.

**Correction:** Retain them unless there is a specific reason to exclude them from a particular analysis.

### Mistake 5: Confusing total counts with detection frequency

A gene may have high total counts in a few cells or low counts across many cells.

**Correction:** Understand both measurements.

### Mistake 6: Overwriting the original expression matrix

This makes it difficult to review filtering decisions.

**Correction:** Create a separate filtered object.

### Mistake 7: Assuming fewer genes always means better data

Excessive filtering may remove useful biological signals.

**Correction:** Evaluate the effect of filtering rather than maximising the number of removed genes.

---

## 15. Practical exercise

Use a filtered single-cell RNA-seq dataset.

### Part A: Inspect the expression matrix

Record:

- Number of cells.
- Number of genes.
- Matrix orientation.
- Data layer used for gene filtering.

Use raw counts for the basic detection-frequency calculations in this exercise.

### Part B: Calculate gene detection frequency

In R:

```r
counts_matrix <- GetAssayData(
    seurat_object,
    assay = "RNA",
    layer = "counts"
)

gene_detection <- Matrix::rowSums(
    counts_matrix > 0
)

summary(gene_detection)
```

In Python:

```python
gene_detection = np.asarray(
    (adata.X > 0).sum(axis=0)
).ravel()

print(gene_detection[:10])
```

Make sure the matrix contains raw counts rather than normalised or scaled values.

### Part C: Visualise the distribution

Create a histogram of gene detection frequency.

Identify genes detected in very few cells.

### Part D: Apply gene filtering

Use an illustrative minimum detection threshold of three cells.

Create a separate filtered object.

### Part E: Compare the results

Record:

- Original number of genes.
- Number of retained genes.
- Number of removed genes.
- Percentage of genes retained.

### Part F: Evaluate biological impact

Consider whether the filtering may remove:

- Rare cell markers.
- Developmentally important genes.
- Lowly expressed transcription factors.
- Genes associated with specific cell populations.

Explain why the threshold is appropriate or whether it should be revised.

---

## 16. Self-assessment questions

1. What is gene-level QC?
2. How does gene filtering differ from cell filtering?
3. What is gene detection frequency?
4. What is the difference between total counts per gene and the number of cells expressing a gene?
5. Why might genes detected in very few cells be removed?
6. Why can rare cell markers be affected by strict filtering?
7. What does `min_cells` do in Scanpy?
8. How can gene detection frequency be calculated in Seurat?
9. How does gene filtering differ from highly variable gene selection?
10. Why should mitochondrial genes not automatically be removed?
11. Why should raw counts be used for basic detection-frequency calculations?
12. Why should the original expression matrix be preserved?

---

## 17. Key points to remember

- Gene filtering removes selected genes from the expression matrix.
- Cell filtering and gene filtering are different operations.
- Gene detection frequency measures how many cells express a gene.
- Total counts per gene measure the total observed counts across cells.
- Lowly detected genes may provide limited information for some analyses.
- Rare cell markers may be biologically important even when detected in few cells.
- Seurat and Scanpy provide functions for gene filtering.
- Basic gene filtering is different from highly variable gene selection.
- Mitochondrial, ribosomal and other gene categories should be interpreted biologically.
- Thresholds should be selected according to the dataset and research objective.
- Preserve original expression data and document filtering decisions.

---

## 18. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.  
   https://doi.org/10.15252/msb.20188746

2. Amezquita RA et al. (2020). Orchestrating single-cell analysis with Bioconductor. *Nature Methods*.  
   https://doi.org/10.1038/s41592-019-0654-x

3. Wolf FA, Angerer P, Theis FJ. (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology*.  
   https://doi.org/10.1186/s13059-017-1382-0

4. Seurat documentation.  
   https://satijalab.org/seurat/

5. Scanpy documentation — Preprocessing.  
   https://scanpy.readthedocs.io/en/stable/api/pp.html

