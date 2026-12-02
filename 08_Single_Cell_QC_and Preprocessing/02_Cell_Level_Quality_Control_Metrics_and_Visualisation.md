
# 02. Cell-Level Quality Control Metrics and Visualisation

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the major cell-level quality-control metrics in scRNA-seq.
- Calculate the number of detected genes per cell.
- Calculate total RNA counts per cell.
- Calculate mitochondrial gene expression percentages.
- Understand ribosomal gene expression metrics.
- Identify unusual cell profiles using QC measurements.
- Generate violin plots, scatter plots, histograms and density plots.
- Interpret relationships between different QC metrics.
- Perform initial cell-level QC using Seurat and Scanpy.
- Understand why QC thresholds should be selected according to the dataset.

---

## 2. Introduction to cell-level quality control

Cell-level quality control evaluates the reliability of individual cell-expression profiles.

During single-cell RNA-seq experiments, some cells may produce incomplete or unreliable gene-expression measurements.

Possible reasons include:

- Cell damage.
- Cell death.
- RNA degradation.
- Low RNA capture efficiency.
- Unequal sequencing depth.
- High background RNA.
- Doublet formation.

Cell-level QC uses measurable characteristics of each cell to identify profiles that require further investigation.

The most commonly examined metrics are:

1. Number of detected genes per cell.
2. Total RNA counts per cell.
3. Percentage of mitochondrial counts.
4. Percentage of ribosomal counts, where relevant.
5. Percentage of counts from selected gene categories.

These metrics are usually stored as cell-level metadata.

---

## 3. Understanding the expression matrix

Before calculating QC metrics, it is important to understand the expression matrix.

A simplified gene-expression matrix looks like this:

| Gene | Cell_1 | Cell_2 | Cell_3 |
|---|---:|---:|---:|
| Gene_A | 5 | 0 | 2 |
| Gene_B | 3 | 4 | 0 |
| Gene_C | 0 | 2 | 7 |
| Gene_D | 8 | 1 | 3 |

Each row represents a gene, and each column represents a cell.

The values represent recorded expression counts.

For a typical UMI-based dataset, these are counts of observed unique molecular identifiers assigned to genes.

Most entries in a single-cell expression matrix are zero because individual cells express only a subset of all measured genes.

QC metrics are calculated from these expression measurements.

---

## 4. Number of detected genes per cell

### 4.1 Definition

The number of detected genes per cell represents how many genes have at least one recorded count in an individual cell.

A gene is considered detected when its expression count is greater than zero.

For a cell:

\[
\text{Detected genes} =
\sum_{i=1}^{G} I(x_i > 0)
\]

Where:

- \(G\) = total number of genes.
- \(x_i\) = expression count for gene \(i\).
- \(I\) = indicator function that equals 1 when the condition is true.

### 4.2 Example

Consider the following expression profile:

| Gene | Cell_1 |
|---|---:|
| Gene_A | 5 |
| Gene_B | 0 |
| Gene_C | 3 |
| Gene_D | 0 |
| Gene_E | 2 |

Three genes have non-zero counts.

Therefore:

\[
\text{Detected genes} = 3
\]

### 4.3 Biological interpretation

A low number of detected genes may indicate:

- Low RNA content.
- Poor RNA capture.
- Cell damage.
- RNA degradation.
- Low sequencing depth.

However, some genuine cell types naturally express fewer genes.

An unusually high number of detected genes may indicate:

- High RNA content.
- A transcriptionally active cell.
- A larger cell.
- A potential doublet.

The metric should therefore be interpreted alongside other QC measurements.

### 4.4 In Seurat

Seurat automatically records the number of detected features when a standard expression object is created.

```r
seurat_object$nFeature_RNA
```

View the first few values:

```r
head(seurat_object$nFeature_RNA)
```

Calculate the summary:

```r
summary(seurat_object$nFeature_RNA)
```

### 4.5 In Scanpy

After calculating QC metrics:

```python
adata.obs["n_genes_by_counts"]
```

View the first few values:

```python
adata.obs["n_genes_by_counts"].head()
```

Generate summary statistics:

```python
adata.obs["n_genes_by_counts"].describe()
```

---

## 5. Total RNA counts per cell

### 5.1 Definition

Total counts per cell represent the sum of recorded expression counts across all genes in that cell.

\[
\text{Total counts per cell} =
\sum_{i=1}^{G} x_i
\]

Where:

- \(G\) = total number of genes.
- \(x_i\) = count assigned to gene \(i\).

### 5.2 Example

Consider the following expression profile:

| Gene | Cell_1 |
|---|---:|
| Gene_A | 5 |
| Gene_B | 3 |
| Gene_C | 0 |
| Gene_D | 8 |
| Gene_E | 2 |

The total count is:

\[
5 + 3 + 0 + 8 + 2 = 18
\]

Therefore:

\[
\text{Total counts} = 18
\]

### 5.3 Biological interpretation

Low total counts may indicate:

- Low RNA content.
- Poor capture efficiency.
- Cell damage.
- Low sequencing depth.

High total counts may indicate:

- High RNA content.
- Large cells.
- Transcriptionally active cells.
- Potential doublets.

Total counts are also influenced by technical factors such as sequencing depth and library preparation.

### 5.4 In Seurat

```r
seurat_object$nCount_RNA
```

Inspect the summary:

```r
summary(seurat_object$nCount_RNA)
```

### 5.5 In Scanpy

```python
adata.obs["total_counts"]
```

Inspect the summary:

```python
adata.obs["total_counts"].describe()
```

---

## 6. Mitochondrial gene expression percentage

### 6.1 What are mitochondrial genes?

Mitochondrial genes are genes encoded by mitochondrial DNA.

Mitochondria are involved in cellular energy metabolism and several other cellular processes.

Mitochondrial transcripts are commonly examined during single-cell QC because their relative abundance can provide information about cell condition.

### 6.2 Definition

Mitochondrial percentage represents the proportion of total counts assigned to mitochondrial genes.

\[
\text{Mitochondrial percentage} =
\frac{\text{Mitochondrial counts}}
{\text{Total counts}}
\times 100
\]

### 6.3 Example

Suppose a cell has:

- Total counts = 1,000.
- Mitochondrial counts = 150.

Then:

\[
\frac{150}{1000} \times 100 = 15\%
\]

The mitochondrial percentage is 15%.

### 6.4 Why is mitochondrial percentage examined?

In some experimental settings, damaged or stressed cells may show an increased proportion of mitochondrial transcripts.

This can occur when cytoplasmic RNA is lost or degraded while mitochondrial transcripts remain relatively abundant.

However, mitochondrial percentage varies naturally between tissues and cell types.

It is not a universal indicator of cell quality.

### 6.5 Calculate mitochondrial percentage in Seurat

For human gene symbols:

```r
seurat_object[["percent.mt"]] <- PercentageFeatureSet(
    seurat_object,
    pattern = "^MT-"
)
```

For mouse gene symbols:

```r
seurat_object[["percent.mt"]] <- PercentageFeatureSet(
    seurat_object,
    pattern = "^mt-"
)
```

Inspect the values:

```r
head(seurat_object$percent.mt)
```

### 6.6 Calculate mitochondrial percentage in Scanpy

Identify mitochondrial genes:

```python
adata.var["mt"] = adata.var_names.str.startswith("MT-")
```

For mouse gene symbols, use:

```python
adata.var["mt"] = adata.var_names.str.startswith("mt-")
```

Calculate QC metrics:

```python
sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    inplace=True
)
```

Inspect the percentage:

```python
adata.obs["pct_counts_mt"].head()
```

---

## 7. Ribosomal gene expression percentage

### 7.1 What are ribosomal genes?

Ribosomal genes encode proteins that form part of ribosomes.

Ribosomes are responsible for protein synthesis.

Ribosomal gene expression may provide information about cellular activity and RNA composition.

### 7.2 Why examine ribosomal expression?

Ribosomal gene expression can vary between:

- Cell types.
- Cell-cycle states.
- Developmental stages.
- Cellular conditions.

It may be useful as an additional descriptive QC metric.

However, high or low ribosomal expression is not automatically evidence of poor cell quality.

### 7.3 Ribosomal percentage

A general calculation is:

\[
\text{Ribosomal percentage} =
\frac{\text{Ribosomal gene counts}}
{\text{Total counts}}
\times 100
\]

### 7.4 In Seurat

For many human and mouse gene-symbol datasets, ribosomal protein genes commonly begin with `RPL` or `RPS` in uppercase human notation.

A simplified calculation is:

```r
seurat_object[["percent.ribo"]] <- PercentageFeatureSet(
    seurat_object,
    pattern = "^RP[LS]"
)
```

For mouse gene symbols, which commonly use an initial uppercase letter followed by lowercase letters:

```r
seurat_object[["percent.ribo"]] <- PercentageFeatureSet(
    seurat_object,
    pattern = "^Rp[ls]"
)
```

Always inspect gene names before applying these patterns.

### 7.5 In Scanpy

For human gene symbols:

```python
adata.var["ribo"] = adata.var_names.str.startswith(
    ("RPL", "RPS")
)
```

For mouse gene symbols:

```python
adata.var["ribo"] = adata.var_names.str.startswith(
    ("Rpl", "Rps")
)
```

Calculate QC metrics:

```python
sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt", "ribo"],
    inplace=True
)
```

Inspect the resulting metadata:

```python
print(
    adata.obs[
        ["pct_counts_mt", "pct_counts_ribo"]
    ].head()
)
```

---

## 8. Other useful cell-level metrics

Depending on the experiment, additional measurements may be useful.

### 8.1 Percentage of counts in highly expressed genes

This describes the proportion of total counts contributed by the most highly expressed genes.

A very large contribution from a small number of genes may affect the distribution of expression counts.

### 8.2 Percentage of counts in selected gene categories

Researchers may calculate the percentage of counts associated with:

- Mitochondrial genes.
- Ribosomal genes.
- Haemoglobin genes.
- Stress-associated genes.
- Other tissue-specific gene sets.

These measurements should be selected according to the research question.

For example, haemoglobin-associated expression may be relevant when evaluating blood contamination in certain tissue preparations.

### 8.3 Doublet scores

Some doublet-detection tools assign each cell a score or classification indicating the likelihood that it is a doublet.

These scores are not direct measures of cell viability.

They should be interpreted separately from standard QC metrics.

---

## 9. Visualisation of QC metrics

Visualisation helps identify unusual distributions and relationships between cell-level measurements.

Common plots include:

1. Violin plots.
2. Histograms.
3. Density plots.
4. Scatter plots.
5. Box plots.

Each plot provides a different view of the data.

---

## 10. Violin plots

### 10.1 Purpose

A violin plot displays the distribution of a measurement.

It combines information about the spread of values and their density.

Violin plots are useful for examining:

- Detected genes per cell.
- Total counts per cell.
- Mitochondrial percentage.
- Ribosomal percentage.

### 10.2 Seurat example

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

If ribosomal percentage has been calculated:

```r
VlnPlot(
    seurat_object,
    features = c(
        "nFeature_RNA",
        "nCount_RNA",
        "percent.mt",
        "percent.ribo"
    ),
    ncol = 4
)
```

### 10.3 Scanpy example

```python
sc.pl.violin(
    adata,
    [
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt"
    ],
    jitter=0.4,
    multi_panel=True
)
```

### 10.4 Interpretation

Look for:

- Wide variation between cells.
- Unusually low values.
- Long tails.
- Separate distributions.
- Differences between samples or experimental groups.

A violin plot helps describe the data but does not independently identify poor-quality cells.

---

## 11. Histograms

### 11.1 Purpose

A histogram displays how frequently values occur within different intervals.

It is useful for examining the distribution of:

- Detected genes.
- Total counts.
- Mitochondrial percentage.

### 11.2 Seurat and R example

```r
hist(
    seurat_object$nFeature_RNA,
    breaks = 50,
    main = "Detected genes per cell",
    xlab = "Number of detected genes"
)
```

For total counts:

```r
hist(
    seurat_object$nCount_RNA,
    breaks = 50,
    main = "Total counts per cell",
    xlab = "Total counts"
)
```

For mitochondrial percentage:

```r
hist(
    seurat_object$percent.mt,
    breaks = 50,
    main = "Mitochondrial percentage",
    xlab = "Mitochondrial percentage"
)
```

### 11.3 Scanpy and Python example

```python
import matplotlib.pyplot as plt

plt.hist(
    adata.obs["n_genes_by_counts"],
    bins=50
)

plt.xlabel("Number of detected genes")
plt.ylabel("Number of cells")
plt.title("Detected genes per cell")

plt.show()
```

For mitochondrial percentage:

```python
plt.hist(
    adata.obs["pct_counts_mt"],
    bins=50
)

plt.xlabel("Mitochondrial percentage")
plt.ylabel("Number of cells")
plt.title("Mitochondrial percentage")

plt.show()
```

### 11.4 Interpretation

A histogram helps identify:

- Skewed distributions.
- Multiple peaks.
- Long tails.
- Unusual groups of cells.
- Extreme observations.

A multimodal distribution may reflect genuine differences between cell populations rather than a technical problem.

---

## 12. Scatter plots

### 12.1 Purpose

Scatter plots help investigate relationships between two QC metrics.

They are particularly useful for identifying unusual cell profiles.

### 12.2 Detected genes versus total counts

A relationship is generally expected because cells with more recorded RNA counts often have more detected genes.

Seurat:

```r
FeatureScatter(
    seurat_object,
    feature1 = "nCount_RNA",
    feature2 = "nFeature_RNA"
)
```

Scanpy:

```python
sc.pl.scatter(
    adata,
    x="total_counts",
    y="n_genes_by_counts"
)
```

Interpretation:

- Cells with low counts and few detected genes may require investigation.
- Cells with unusually high counts and gene numbers may require doublet assessment.
- Different cell populations may show different distributions.

### 12.3 Total counts versus mitochondrial percentage

Seurat:

```r
FeatureScatter(
    seurat_object,
    feature1 = "nCount_RNA",
    feature2 = "percent.mt"
)
```

Scanpy:

```python
sc.pl.scatter(
    adata,
    x="total_counts",
    y="pct_counts_mt"
)
```

Interpretation:

This plot helps examine whether mitochondrial percentage changes with total counts.

A group of cells with high mitochondrial percentages may deserve further investigation.

### 12.4 Detected genes versus mitochondrial percentage

Seurat:

```r
FeatureScatter(
    seurat_object,
    feature1 = "nFeature_RNA",
    feature2 = "percent.mt"
)
```

Scanpy:

```python
sc.pl.scatter(
    adata,
    x="n_genes_by_counts",
    y="pct_counts_mt"
)
```

This can help identify cells combining low gene detection with high mitochondrial percentages.

---

## 13. Comparing QC metrics across samples

When a dataset contains multiple biological samples, QC metrics should also be examined by sample.

For example, one sample may have substantially lower detected genes than another.

This could reflect:

- Differences in sample quality.
- Differences in tissue composition.
- Differences in RNA content.
- Different processing conditions.
- Different sequencing depth.

### 13.1 Seurat

If sample identity is stored in metadata:

```r
VlnPlot(
    seurat_object,
    features = c(
        "nFeature_RNA",
        "nCount_RNA",
        "percent.mt"
    ),
    group.by = "orig.ident",
    ncol = 3
)
```

### 13.2 Scanpy

If sample identity is stored in `adata.obs["sample"]`:

```python
sc.pl.violin(
    adata,
    [
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt"
    ],
    groupby="sample",
    rotation=45
)
```

The metadata column name must match the actual dataset.

### Why is this important?

If one sample has consistently poor QC metrics, it may affect comparisons between experimental conditions.

Examining QC by sample helps identify potential sample-level problems before downstream analysis.

---

## 14. Creating a QC summary table

A summary table provides a quick overview of the distribution of QC metrics.

### 14.1 In R

```r
qc_summary <- data.frame(
    Metric = c(
        "Detected genes",
        "Total counts",
        "Mitochondrial percentage"
    ),
    Mean = c(
        mean(seurat_object$nFeature_RNA),
        mean(seurat_object$nCount_RNA),
        mean(seurat_object$percent.mt)
    ),
    Median = c(
        median(seurat_object$nFeature_RNA),
        median(seurat_object$nCount_RNA),
        median(seurat_object$percent.mt)
    ),
    Minimum = c(
        min(seurat_object$nFeature_RNA),
        min(seurat_object$nCount_RNA),
        min(seurat_object$percent.mt)
    ),
    Maximum = c(
        max(seurat_object$nFeature_RNA),
        max(seurat_object$nCount_RNA),
        max(seurat_object$percent.mt)
    )
)

qc_summary
```

### 14.2 In Python

```python
qc_summary = adata.obs[
    [
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt"
    ]
].describe()

print(qc_summary)
```

The summary helps describe the dataset before applying filtering criteria.

---

## 15. Interpreting QC metrics together

Individual QC metrics should not be interpreted in isolation.

Consider these hypothetical cell profiles:

| Cell | Detected genes | Total counts | Mitochondrial percentage |
|---|---:|---:|---:|
| Cell A | 1,500 | 4,000 | 5% |
| Cell B | 120 | 250 | 35% |
| Cell C | 5,500 | 18,000 | 4% |
| Cell D | 2,000 | 5,000 | 28% |

These values are illustrative.

### Cell A

- Moderate gene detection.
- Moderate total counts.
- Relatively low mitochondrial percentage.

No obvious concern is apparent from these three metrics alone.

### Cell B

- Very low gene detection.
- Low total counts.
- High mitochondrial percentage.

This profile may indicate a low-quality cell and deserves investigation.

### Cell C

- High gene detection.
- High total counts.
- Low mitochondrial percentage.

This could represent a genuine high-RNA-content cell or a potential doublet.

Additional evidence is needed.

### Cell D

- Moderate gene detection.
- Moderate total counts.
- High mitochondrial percentage.

This cell requires further investigation, but high mitochondrial percentage alone is insufficient to establish poor quality.

---

## 16. Practical QC workflow using Seurat

The following example combines common cell-level QC calculations and visualisation.

```r
library(Seurat)

# Inspect the dataset
seurat_object

# Calculate mitochondrial percentage
seurat_object[["percent.mt"]] <- PercentageFeatureSet(
    seurat_object,
    pattern = "^MT-"
)

# Calculate ribosomal percentage
seurat_object[["percent.ribo"]] <- PercentageFeatureSet(
    seurat_object,
    pattern = "^RP[LS]"
)

# Inspect metadata
head(seurat_object@meta.data)

# Generate violin plots
VlnPlot(
    seurat_object,
    features = c(
        "nFeature_RNA",
        "nCount_RNA",
        "percent.mt",
        "percent.ribo"
    ),
    ncol = 4
)

# Generate scatter plots
FeatureScatter(
    seurat_object,
    feature1 = "nCount_RNA",
    feature2 = "nFeature_RNA"
)

FeatureScatter(
    seurat_object,
    feature1 = "nCount_RNA",
    feature2 = "percent.mt"
)

# Generate a summary
summary(seurat_object@meta.data)
```

For mouse data, check the mitochondrial and ribosomal gene naming patterns before using them.

---

## 17. Practical QC workflow using Scanpy

```python
import scanpy as sc
import matplotlib.pyplot as plt

# Identify mitochondrial genes
adata.var["mt"] = adata.var_names.str.startswith("MT-")

# Identify ribosomal genes
adata.var["ribo"] = adata.var_names.str.startswith(
    ("RPL", "RPS")
)

# Calculate QC metrics
sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt", "ribo"],
    inplace=True
)

# Inspect metadata
print(adata.obs.head())

# Generate violin plots
sc.pl.violin(
    adata,
    [
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt",
        "pct_counts_ribo"
    ],
    jitter=0.4,
    multi_panel=True
)

# Generate scatter plots
sc.pl.scatter(
    adata,
    x="total_counts",
    y="n_genes_by_counts"
)

sc.pl.scatter(
    adata,
    x="total_counts",
    y="pct_counts_mt"
)

# Generate a summary table
print(
    adata.obs[
        [
            "n_genes_by_counts",
            "total_counts",
            "pct_counts_mt",
            "pct_counts_ribo"
        ]
    ].describe()
)
```

For mouse data, adjust the gene-name patterns accordingly.

---

## 18. Common mistakes during cell-level QC

### Mistake 1: Treating high mitochondrial percentage as automatic evidence of poor quality

Mitochondrial expression varies naturally between biological populations.

Correction: Interpret mitochondrial percentage alongside other metrics and tissue biology.

### Mistake 2: Assuming high gene counts always indicate good-quality cells

Some high-count profiles may represent doublets.

Correction: Examine total counts, gene detection and dedicated doublet scores.

### Mistake 3: Ignoring sample-level differences

One sample may have substantially different QC distributions from another.

Correction: Compare QC metrics across samples and processing batches.

### Mistake 4: Applying filtering thresholds before visualising the data

Arbitrary thresholds may remove genuine cell populations.

Correction: Examine the distributions and understand the biological context first.

### Mistake 5: Confusing mitochondrial and ribosomal percentages

These metrics represent different gene categories.

Correction: Calculate and interpret them separately.

### Mistake 6: Assuming QC plots identify the exact cause of a problem

A scatter plot can reveal unusual patterns but cannot independently establish their cause.

Correction: Combine visual evidence with experimental records and additional analyses.

---

## 19. Practical exercise

Use an existing single-cell dataset imported into Seurat or Scanpy.

Complete the following tasks:

### Part A: Calculate QC metrics

1. Calculate detected genes per cell.
2. Calculate total counts per cell.
3. Calculate mitochondrial percentage.
4. Calculate ribosomal percentage if appropriate.
5. Inspect the resulting metadata.

### Part B: Generate visualisations

1. Generate a violin plot for detected genes.
2. Generate a violin plot for total counts.
3. Generate a violin plot for mitochondrial percentage.
4. Generate a scatter plot of total counts versus detected genes.
5. Generate a scatter plot of total counts versus mitochondrial percentage.
6. Generate a histogram of detected genes.

### Part C: Interpret the results

Answer the following questions:

1. What is the distribution of detected genes?
2. Are there cells with unusually low total counts?
3. Are there cells with unusually high mitochondrial percentages?
4. Do high-count cells also have high detected-gene counts?
5. Are there differences in QC metrics between samples?
6. Which cell profiles require further investigation?
7. What additional information would help explain unusual profiles?

Record the actual results from your dataset.

Do not invent values or apply filtering thresholds simply to complete the exercise.

---

## 20. Key points to remember

- Cell-level QC evaluates individual cell-expression profiles.
- Detected genes measure the number of genes with non-zero counts.
- Total counts measure the sum of recorded expression counts per cell.
- Mitochondrial percentage measures the proportion of counts assigned to mitochondrial genes.
- Ribosomal percentage describes the contribution of ribosomal genes.
- Violin plots show distributions and density.
- Histograms show the frequency of values across intervals.
- Scatter plots help investigate relationships between QC metrics.
- QC metrics should also be compared across samples.
- Individual measurements should not be interpreted in isolation.
- Unusual cell profiles require investigation rather than automatic removal.
- Filtering decisions should be based on data quality, experimental context and biological objectives.

---

## 21. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.  
   https://doi.org/10.15252/msb.20188746

2. Amezquita RA et al. (2020). Orchestrating single-cell analysis with Bioconductor. *Nature Methods*.  
   https://doi.org/10.1038/s41592-019-0654-x

3. Wolf FA, Angerer P, Theis FJ. (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology*.  
   https://doi.org/10.1186/s13059-017-1382-0

4. Seurat documentation — QC and filtering.  
   https://satijalab.org/seurat/

5. Scanpy documentation — Quality control.  
   https://scanpy.readthedocs.io/en/stable/

6. 10x Genomics — Single Cell Gene Expression documentation.  
   https://www.10xgenomics.com/support
