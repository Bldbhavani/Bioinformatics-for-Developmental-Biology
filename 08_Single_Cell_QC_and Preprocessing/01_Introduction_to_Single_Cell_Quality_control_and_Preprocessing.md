
# 01. Introduction to Single-Cell Quality Control and Preprocessing

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why quality control is necessary in single-cell RNA-seq analysis.
- Understand the major sources of technical variation in single-cell datasets.
- Identify common quality-control metrics.
- Understand the difference between cell-level and gene-level quality control.
- Recognise low-quality cells, empty droplets and potential doublets.
- Understand ambient RNA contamination.
- Explain the purpose of filtering and preprocessing.
- Distinguish between quality control, filtering and normalisation.
- Understand why quality-control decisions must consider biological context.

---

## 2. Introduction

Single-cell RNA sequencing generates gene-expression measurements from individual cells.

However, not every captured cell produces a reliable expression profile.

During tissue collection, cell isolation, library preparation, sequencing and computational processing, different technical problems can affect the resulting data.

Examples include:

- Damaged or dying cells.
- Empty droplets.
- Low-quality RNA.
- Ambient RNA contamination.
- Doublets and multiplets.
- Sequencing-related errors.
- Differences in RNA content between cell types.

These problems can influence clustering, cell-type identification and differential expression analysis.

**Quality control (QC)** is the process of evaluating the quality of single-cell data and identifying cells or features that may be unsuitable for downstream analysis.

**Preprocessing** refers to the computational steps used to prepare the data for further analysis.

A typical preprocessing workflow may include:

1. Quality assessment.
2. Cell filtering.
3. Gene filtering.
4. Doublet detection.
5. Normalisation.
6. Feature selection.
7. Data transformation.

The exact workflow depends on the experimental platform and research question.

---

## 3. Why is quality control important?

Single-cell datasets can contain thousands of cells, but some may have unreliable expression profiles.

If poor-quality cells are retained without investigation, they may affect downstream analysis.

### 3.1 Effects of poor-quality cells

Poor-quality cells may:

- Show unusually low gene detection.
- Have low total RNA counts.
- Contain a high proportion of mitochondrial transcripts.
- Express stress-associated genes.
- Contain substantial background RNA.
- Produce misleading clusters.

### 3.2 Effects on downstream analysis

| Problem | Possible consequence |
|---|---|
| Low-quality cells | Unreliable expression profiles |
| Empty droplets | Background signal mistaken for cellular expression |
| Doublets | Artificial mixed expression profiles |
| Ambient RNA | Incorrect detection of genes in cells |
| Low sequencing depth | Reduced transcript detection |
| Unbalanced sample quality | Misleading comparisons between samples |

Quality control helps identify these problems before biological interpretation.

However, QC should not be treated as simply removing every unusual cell.

Some unusual expression patterns may represent genuine biological differences.

---

## 4. Sources of variation in single-cell RNA-seq

Variation in single-cell datasets can arise from biological or technical sources.

### 4.1 Biological variation

Biological variation reflects genuine differences between cells or samples.

Examples include:

- Different cell types.
- Different developmental stages.
- Different cell-cycle states.
- Differences in gene expression between individuals.
- Responses to treatment.
- Cellular differentiation.

Biological variation is often the main subject of a single-cell experiment.

### 4.2 Technical variation

Technical variation arises from experimental or computational procedures.

Examples include:

- Differences in cell isolation.
- Cell damage during dissociation.
- Variation in RNA capture efficiency.
- Differences in library preparation.
- Sequencing depth variation.
- Batch effects.
- Ambient RNA contamination.

### 4.3 Biological versus technical variation

| Feature | Biological variation | Technical variation |
|---|---|---|
| Origin | Genuine biological differences | Experimental or computational processes |
| Example | Different cell identities | Unequal RNA capture |
| Main concern | Understanding biology | Avoiding misleading measurements |
| Management | Preserve and interpret | Assess, minimise or correct where appropriate |

An important goal of preprocessing is to reduce unwanted technical variation without removing meaningful biological information.

---

## 5. Common quality-control metrics

Several measurements are commonly used to evaluate individual cells.

The main metrics include:

1. Number of detected genes per cell.
2. Total RNA counts per cell.
3. Mitochondrial RNA percentage.
4. Ribosomal RNA or ribosomal gene expression, where relevant.
5. Number of cells expressing each gene.
6. Doublet scores.
7. Sample-level quality metrics.

These metrics should be interpreted together rather than independently.

### 5.1 Number of detected genes per cell

This metric measures how many genes have at least one detected count in a cell.

In Seurat:

```r
nFeature_RNA
```

In Scanpy:

```python
n_genes_by_counts
```

A cell with very few detected genes may have:

- Low RNA content.
- Poor RNA quality.
- Low capture efficiency.
- Cell damage.

An unusually high number of detected genes may indicate a potential doublet.

However, some genuine cell types naturally contain more RNA and express more genes than others.

### 5.2 Total RNA counts per cell

This metric measures the total number of recorded RNA counts for each cell.

In Seurat:

```r
nCount_RNA
```

In Scanpy:

```python
total_counts
```

Low counts may indicate:

- Low RNA content.
- Poor capture efficiency.
- Low-quality cells.

High counts may indicate:

- High RNA content.
- Large or transcriptionally active cells.
- Potential doublets.

Total counts are also influenced by sequencing depth and library preparation.

### 5.3 Mitochondrial RNA percentage

Mitochondrial percentage measures the proportion of total counts assigned to mitochondrial genes.

In Seurat, it is commonly calculated as:

```r
seurat_object[["percent.mt"]] <- PercentageFeatureSet(
    seurat_object,
    pattern = "^MT-"
)
```

In Scanpy:

```python
adata.var["mt"] = adata.var_names.str.startswith("MT-")

sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    inplace=True
)
```

The resulting Scanpy metric is commonly stored as:

```python
adata.obs["pct_counts_mt"]
```

A high mitochondrial percentage can be associated with:

- Cell stress.
- Cell damage.
- Loss of cytoplasmic RNA.
- Certain biological cell states.

However, mitochondrial RNA levels vary across tissues and cell types.

A high percentage is not automatically evidence that a cell is poor quality.

### 5.4 Ribosomal gene expression

Ribosomal genes encode components of ribosomes.

Their expression can provide information about cellular activity and RNA composition.

Ribosomal gene expression may be examined using gene sets appropriate for the organism and dataset.

It should not be used as a universal standalone filtering criterion.

---

## 6. Cell-level and gene-level quality control

Quality control can be performed at different levels.

### 6.1 Cell-level QC

Cell-level QC evaluates the quality of individual cell profiles.

Common metrics include:

- Detected genes per cell.
- Total counts per cell.
- Mitochondrial percentage.
- Doublet scores.

The purpose is to identify cells that may be unsuitable for downstream analysis.

### 6.2 Gene-level QC

Gene-level QC evaluates the features measured across the dataset.

Common considerations include:

- Genes detected in very few cells.
- Features with zero counts.
- Uninformative or unwanted features.
- Features with inconsistent identifiers.

Genes detected in very few cells may contribute little useful information to some downstream analyses.

However, rare genes may be biologically important.

Filtering should therefore consider the study objective.

### 6.3 Comparison

| Feature | Cell-level QC | Gene-level QC |
|---|---|---|
| Unit being assessed | Individual cells | Individual genes |
| Common metric | Genes detected per cell | Cells expressing each gene |
| Main purpose | Identify poor-quality cells | Identify uninformative features |
| Possible action | Remove unsuitable cells | Remove selected genes |

---

## 7. Common technical problems in single-cell datasets

### 7.1 Empty droplets

Droplet-based platforms partition material into droplets.

Not every droplet contains a cell.

Some droplets may contain only ambient RNA or background material.

These are called empty droplets.

Empty droplets can contribute background expression signals.

Cell-calling algorithms attempt to distinguish cell-containing droplets from background droplets.

### 7.2 Ambient RNA contamination

Ambient RNA refers to RNA molecules present outside intact cells.

It can be released from damaged or lysed cells during sample preparation.

Other droplets may capture these free RNA molecules.

As a result, genes may appear to be expressed in cells that do not genuinely express them.

This can complicate cell-type annotation and marker-gene interpretation.

Tools such as SoupX and DecontX can help estimate and correct ambient RNA contamination.

### 7.3 Doublets

A doublet occurs when two cells are captured together but are interpreted as one cell.

A doublet may contain gene-expression patterns associated with two different cell types.

This can lead to:

- Artificial cell clusters.
- Mixed marker-gene expression.
- Incorrect cell-type annotation.
- Distorted downstream analysis.

Potential doublets can be identified using tools such as:

- DoubletFinder.
- Scrublet.
- scDblFinder.

### 7.4 Low-quality cells

Low-quality cells may have:

- Low detected gene counts.
- Low total RNA counts.
- High mitochondrial percentages.
- Signs of RNA degradation.

These features can indicate poor data quality, but no single metric should determine cell removal in every dataset.

---

## 8. What is preprocessing?

Preprocessing prepares the expression data for downstream analysis.

It usually involves several steps.

### 8.1 Quality assessment

Evaluate the initial dataset using quality-control metrics and plots.

### 8.2 Filtering

Remove cells or genes that fail justified quality criteria.

### 8.3 Doublet detection

Identify potential doublets using suitable computational methods.

### 8.4 Normalisation

Adjust expression measurements to account for differences in library size or sequencing depth.

Normalisation makes expression measurements more comparable across cells, subject to the assumptions of the selected method.

### 8.5 Feature selection

Select informative genes for downstream analysis.

Highly variable gene selection is a common approach.

### 8.6 Transformation and scaling

Transform or scale expression measurements when required by the downstream analysis.

For example, log transformation and scaling may be used before PCA in some workflows.

Not every analysis requires every preprocessing step.

---

## 9. Quality control versus filtering versus normalisation

These terms describe different processes.

| Process | Meaning | Example |
|---|---|---|
| Quality control | Evaluate data quality | Calculate mitochondrial percentage |
| Filtering | Remove selected cells or genes | Exclude cells failing QC criteria |
| Normalisation | Adjust expression measurements | Correct for differences in library size |
| Feature selection | Select informative genes | Identify highly variable genes |
| Scaling | Adjust expression values | Centre and scale gene expression |

### Example

Suppose a dataset contains 5,000 cell profiles.

The researcher first examines:

- Detected genes per cell.
- Total counts per cell.
- Mitochondrial percentage.

After evaluating these metrics, the researcher identifies a group of low-quality cells and applies justified filtering criteria.

The remaining data can then be normalised before dimensionality reduction and clustering.

The numbers in this example are illustrative.

---

## 10. General single-cell QC workflow

A simplified quality-control workflow is:

```text
Processed expression matrix
          |
          v
Inspect matrix and metadata
          |
          v
Calculate QC metrics
          |
          v
Visualise QC distributions
          |
          v
Identify possible low-quality cells
          |
          v
Evaluate empty droplets and ambient RNA
          |
          v
Detect potential doublets
          |
          v
Apply justified filtering
          |
          v
Reassess retained cells
          |
          v
Normalisation
          |
          v
Feature selection
          |
          v
Downstream analysis
```

The order of individual steps can vary depending on the platform and analysis strategy.

For example, doublet detection may be performed before or after certain filtering steps.

Ambient RNA correction may be performed using the raw matrix and additional background information, rather than only the filtered matrix.

---

## 11. Why universal QC thresholds should be avoided

A common mistake is to apply the same QC thresholds to every single-cell dataset.

For example, a researcher may decide to remove every cell with mitochondrial percentage above a fixed value.

However, different tissues and cell populations can have different expression characteristics.

Factors influencing QC metrics include:

- Tissue type.
- Cell size.
- Cell type.
- Biological condition.
- Developmental stage.
- Sample preparation.
- Sequencing chemistry.
- Sequencing depth.

A threshold suitable for one dataset may remove genuine biological populations from another.

### Better approach

1. Calculate the QC metrics.
2. Examine their distributions.
3. Generate violin and scatter plots.
4. Investigate unusual populations.
5. Consider tissue-specific biology.
6. Select thresholds based on the dataset.
7. Record the reasoning behind filtering decisions.
8. Reassess the data after filtering.

---

## 12. Practical overview using Seurat

The following commands demonstrate how QC metrics can be calculated in an existing Seurat object.

```r
library(Seurat)

# Inspect the object
seurat_object

# Calculate mitochondrial percentage
seurat_object[["percent.mt"]] <- PercentageFeatureSet(
    seurat_object,
    pattern = "^MT-"
)

# Inspect metadata
head(seurat_object@meta.data)

# Visualise QC metrics
VlnPlot(
    seurat_object,
    features = c(
        "nFeature_RNA",
        "nCount_RNA",
        "percent.mt"
    ),
    ncol = 3
)

# Examine relationships between metrics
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
```

These commands evaluate the dataset.

They do not automatically establish which cells should be removed.

Filtering criteria must be selected after examining the results.

---

## 13. Practical overview using Scanpy

The equivalent initial QC workflow in Scanpy is:

```python
import scanpy as sc

# Inspect the AnnData object
print(adata)

# Identify mitochondrial genes
adata.var["mt"] = adata.var_names.str.startswith("MT-")

# Calculate QC metrics
sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    inplace=True
)

# Inspect cell-level metadata
print(adata.obs.head())

# Visualise QC metrics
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

# Visualise relationships between metrics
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
```

This workflow calculates and visualises quality-control metrics.

Filtering and additional preprocessing will be covered in subsequent chapters.

---

## 14. Common mistakes during single-cell QC

### Mistake 1: Removing cells using only one metric

A high mitochondrial percentage does not automatically mean a cell is poor quality.

**Correction:** Examine multiple QC metrics and biological context.

### Mistake 2: Applying identical thresholds to every tissue

Different tissues and cell types can have different RNA characteristics.

**Correction:** Select thresholds according to the dataset.

### Mistake 3: Treating all high-count cells as doublets

Some genuine cells naturally contain more RNA.

**Correction:** Use dedicated doublet-detection methods and supporting evidence.

### Mistake 4: Ignoring ambient RNA

Background RNA can create misleading gene-expression signals.

**Correction:** Assess whether ambient RNA contamination is relevant and consider appropriate correction methods.

### Mistake 5: Confusing QC with normalisation

Calculating QC metrics does not normalise gene expression.

**Correction:** Understand the purpose of each preprocessing step.

### Mistake 6: Deleting the original dataset

Keeping only the filtered dataset makes it harder to investigate filtering decisions.

**Correction:** Preserve the original imported object and save the filtered object separately.

### Mistake 7: Ignoring biological variation

Aggressive filtering may remove genuine cell populations.

**Correction:** Consider tissue-specific and condition-specific biology before removing cells.

---

## 15. Practical exercise

Use a single-cell dataset imported into Seurat or Scanpy.

Complete the following tasks:

1. Inspect the expression matrix.
2. Record the number of cells and genes.
3. Calculate detected genes per cell.
4. Calculate total counts per cell.
5. Calculate mitochondrial percentage.
6. Generate violin plots.
7. Generate scatter plots.
8. Identify unusual cell populations.
9. Consider possible technical explanations.
10. Write down which additional information would be needed before filtering.

### Questions

1. What is the purpose of single-cell quality control?
2. What is the difference between biological and technical variation?
3. What does the detected-gene metric measure?
4. What does total RNA count measure?
5. Why is mitochondrial percentage examined?
6. What is ambient RNA?
7. What is an empty droplet?
8. What is a doublet?
9. What is the difference between quality control and filtering?
10. Why should universal QC thresholds be avoided?

---

## 16. Key points to remember

- Not every captured cell produces a reliable expression profile.
- Quality control evaluates the reliability of single-cell data.
- Biological and technical variation must be distinguished.
- Detected genes, total counts and mitochondrial percentage are common QC metrics.
- Cell-level and gene-level QC assess different aspects of the dataset.
- Empty droplets can contain background RNA.
- Ambient RNA can produce misleading expression signals.
- Doublets may contain expression from multiple cells.
- Filtering removes selected cells or genes based on justified criteria.
- Normalisation adjusts expression measurements and is different from filtering.
- QC thresholds should reflect the tissue, assay and biological objective.
- Original data and filtering decisions should be preserved for reproducibility.

---

## 17. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.  
   https://doi.org/10.15252/msb.20188746

2. Amezquita RA et al. (2020). Orchestrating single-cell analysis with Bioconductor. *Nature Methods*.  
   https://doi.org/10.1038/s41592-019-0654-x

3. Young MD, Behjati S. (2020). SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. *GigaScience*.  
   https://doi.org/10.1093/gigascience/giaa151

4. Wolock SL, Lopez R, Klein AM. (2019). Scrublet: Computational Identification of Cell Doublets in Single-Cell Transcriptomic Data. *Cell Systems*.  
   https://doi.org/10.1016/j.cels.2018.11.005

5. Seurat documentation.  
   https://satijalab.org/seurat/

6. Scanpy documentation.  
   https://scanpy.readthedocs.io/

7. Bioconductor documentation.  
   https://bioconductor.org/
