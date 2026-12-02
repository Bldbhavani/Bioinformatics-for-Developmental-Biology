
# 05. Doublet Detection and Removal

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Define a doublet in single-cell RNA-seq.
- Distinguish singlets from doublets and higher-order multiplets.
- Understand how doublets form during cell capture.
- Recognise common characteristics of doublets.
- Explain why doublets affect downstream analysis.
- Understand the difference between homotypic and heterotypic doublets.
- Describe computational doublet-detection methods.
- Understand the principles of DoubletFinder and Scrublet.
- Perform basic doublet detection using Seurat and Scanpy.
- Interpret doublet scores and classifications.
- Understand the limitations of computational doublet detection.

---

## 2. Introduction to doublets

In an ideal single-cell RNA-seq experiment, each barcode should represent one cell.

However, during droplet-based cell capture, more than one cell can occasionally enter the same droplet.

When two cells are captured together and associated with the same barcode, the resulting expression profile may represent a mixture of their transcripts.

This is called a **doublet**.

If more than two cells are captured together, the resulting barcode may be classified as a higher-order multiplet.

### Important terms

| Term | Meaning |
|---|---|
| Singlet | A barcode associated with one cell |
| Doublet | A barcode associated with two cells |
| Triplet | A barcode associated with three cells |
| Multiplet | A barcode associated with multiple cells |
| Homotypic doublet | Two cells from the same or a similar cell population |
| Heterotypic doublet | Two cells from different cell populations |

Doublets are technical artefacts because the expression profile does not represent a single isolated cell.

However, the biological transcripts within a doublet are real. The problem is that they originate from multiple cells assigned to one barcode.

---

## 3. How do doublets form?

Doublets commonly arise during cell encapsulation.

In droplet-based methods, cells and barcoded beads are combined in a microfluidic system.

The aim is to encapsulate individual cells, but capture is not perfectly controlled.

A droplet may contain:

- One cell and one barcode-associated bead.
- Two cells and one bead.
- More than two cells.
- No cell.

### Simplified example

```text
Droplet 1:

[Cell A] + [Bead]
        |
        v
     Singlet


Droplet 2:

[Cell A] + [Cell B] + [Bead]
        |
        v
     Doublet


Droplet 3:

[Cell A] + [Cell B] + [Cell C] + [Bead]
        |
        v
     Higher-order multiplet
```

When two cells share a barcode, their captured RNA molecules may be combined into one expression profile.

---

## 4. Why do doublets occur?

The probability of doublet formation depends on several experimental factors.

### 4.1 Cell loading concentration

A higher concentration of cells entering the capture system can increase the probability that multiple cells enter the same droplet.

### 4.2 Number of recovered cells

The expected number of doublets generally increases as the number of recovered cells increases.

The exact relationship depends on the platform and loading conditions.

### 4.3 Sample preparation

Cell aggregates may increase the likelihood of multiple cells entering the same droplet.

Poorly prepared suspensions can therefore contribute to doublet formation.

### 4.4 Cell clumping

Cells that remain attached or form clusters may be captured together.

### 4.5 Experimental platform

Different single-cell technologies have different capture characteristics and expected multiplet rates.

Always consult the platform-specific documentation.

---

## 5. Characteristics of doublets

Doublets may display unusual expression characteristics compared with typical singlets.

Common indicators include:

- High total RNA counts.
- High numbers of detected genes.
- Expression of markers associated with different cell populations.
- Unusual combinations of lineage-specific genes.
- Expression profiles that do not fit a known cell population.

However, none of these characteristics alone proves that a barcode is a doublet.

### 5.1 High gene counts

A doublet may contain transcripts from two cells.

As a result, it may have more detected genes than a typical singlet.

For example:

- Cell A expresses 1,500 detected genes.
- Cell B expresses 1,700 detected genes.
- A combined barcode may contain transcripts from both cells.

The resulting profile may show unusually high gene detection.

However, gene counts are not necessarily additive because some genes may be expressed in both cells.

### 5.2 High total counts

A doublet may also contain more total UMIs than a typical singlet.

But large or highly transcriptionally active cells can naturally have high counts.

Therefore, high counts should be treated as a warning sign rather than definitive evidence.

### 5.3 Mixed marker expression

A heterotypic doublet may express markers associated with two different cell populations.

For example, a barcode may contain:

- T-cell-associated markers.
- Epithelial-cell-associated markers.

Such a combination may indicate a possible doublet.

However, genuine biological states and technical contamination can also produce mixed expression patterns.

---

## 6. Homotypic and heterotypic doublets

Understanding these two categories is important for interpreting doublet-detection results.

### 6.1 Homotypic doublets

A homotypic doublet contains two cells from the same or a similar cell population.

Example:

```text
Cell A: T cell

Cell B: T cell

Combined barcode: T-cell + T-cell
```

These doublets may have higher RNA counts but retain a similar expression pattern to genuine T cells.

They can therefore be difficult to distinguish computationally.

### 6.2 Heterotypic doublets

A heterotypic doublet contains cells from different populations.

Example:

```text
Cell A: T cell

Cell B: Epithelial cell

Combined barcode: T-cell + Epithelial-cell transcripts
```

These doublets may produce mixed marker expression and unusual transcriptional profiles.

They are often easier to identify than homotypic doublets.

### Comparison

| Feature | Homotypic doublet | Heterotypic doublet |
|---|---|---|
| Cell populations | Same or similar | Different |
| Expression profile | May resemble one cell type | May show mixed markers |
| Detection difficulty | Often more difficult | Often easier |
| Main challenge | Similarity to genuine singlets | Distinguishing mixed profiles from real biology |

---

## 7. Why is doublet detection important?

Doublets can influence several downstream analyses.

### 7.1 Clustering

A doublet may have an intermediate expression profile between two cell populations.

This can create an artificial cluster or affect the boundaries between existing clusters.

### 7.2 Cell-type annotation

A doublet may express markers from two different cell types.

This can lead to incorrect cell-type assignment.

### 7.3 Differential gene expression

Doublets can introduce genes from multiple cell populations into one barcode.

This may distort gene-expression comparisons.

### 7.4 Marker identification

A doublet may appear to express an unusual combination of markers.

This can complicate the identification of genuine cell-type-specific markers.

### 7.5 Biological interpretation

In developmental and tissue studies, incorrect interpretation of doublets may suggest cell populations or transcriptional states that are not actually present as individual cells.

---

## 8. Experimental and computational doublet detection

Doublets can be addressed through experimental procedures and computational analysis.

### 8.1 Experimental approaches

Experimental measures may include:

- Preparing a well-dissociated single-cell suspension.
- Reducing cell clumping.
- Using appropriate cell loading concentrations.
- Applying platform-specific quality-control procedures.

Some experimental methods use cell hashing or sample multiplexing to identify certain multiplets.

### 8.2 Computational approaches

Computational methods analyse expression profiles to identify barcodes that may represent multiple cells.

Examples include:

- DoubletFinder.
- Scrublet.
- scDblFinder.
- Solo.

These methods use different algorithms and assumptions.

They generally identify suspected doublets rather than directly proving that a barcode contains multiple cells.

---

## 9. How computational doublet detection works

Many computational methods follow a similar conceptual strategy.

### Step 1: Start with a cell-called expression matrix

The input should contain barcodes identified as cells.

Basic cell-level QC is usually performed before doublet detection.

### Step 2: Generate artificial doublets

Some methods combine expression profiles from pairs of cells to simulate doublet-like profiles.

### Step 3: Compare real and artificial profiles

The method evaluates how closely each real barcode resembles simulated doublets.

### Step 4: Calculate doublet scores

Each barcode receives a score indicating how strongly it resembles a doublet.

### Step 5: Classify suspected doublets

A threshold or statistical procedure is used to identify barcodes likely to represent doublets.

### Step 6: Review and retain appropriate cells

The researcher examines the results and decides how to handle suspected doublets.

This is a simplified description. Different tools use different computational approaches.

---

## 10. DoubletFinder

DoubletFinder is an R package commonly used with Seurat objects.

It identifies potential doublets using artificial doublet generation and classification.

### 10.1 Principle of DoubletFinder

The general workflow is:

1. Generate artificial doublets by combining real cell profiles.
2. Combine real and artificial profiles.
3. Perform dimensionality reduction.
4. Calculate the proportion of artificial neighbours for each cell.
5. Assign doublet scores.
6. Classify likely doublets using an estimated expected doublet number.

### 10.2 Install DoubletFinder

Run in R:

```r
install.packages("remotes")

remotes::install_github("chris-mcginnis-ucsf/DoubletFinder")
```

### 10.3 Load the packages

```r
library(Seurat)
library(DoubletFinder)
```

### 10.4 Prepare the Seurat object

DoubletFinder is generally applied after basic preprocessing and dimensionality reduction.

For example:

```r
seurat_object <- NormalizeData(seurat_object)

seurat_object <- FindVariableFeatures(
    seurat_object
)

seurat_object <- ScaleData(seurat_object)

seurat_object <- RunPCA(
    seurat_object,
    npcs = 30
)
```

Run neighbourhood analysis:

```r
seurat_object <- FindNeighbors(
    seurat_object,
    dims = 1:20
)
```

Run clustering if required by the selected workflow:

```r
seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5
)
```

The number of dimensions and clustering resolution should be selected according to the dataset.

### 10.5 Understand the DoubletFinder parameters

Important parameters include:

| Parameter | Meaning |
|---|---|
| `PCs` | Principal components used |
| `pN` | Proportion of artificial doublets |
| `pK` | Neighbourhood-size parameter |
| `nExp` | Expected number of doublets |
| `reuse.pANN` | Reuses previously calculated artificial-neighbour information |

The appropriate parameters depend on the dataset and analysis.

### 10.6 Estimate the expected doublet rate

The expected doublet rate should be informed by:

- Platform documentation.
- Number of cells loaded.
- Number of cells recovered.
- Experimental conditions.
- Sample multiplexing design.

Do not assume that every dataset has the same doublet rate.

### 10.7 Parameter selection

DoubletFinder includes a parameter-sweep approach that can help evaluate candidate `pK` values.

For example:

```r
sweep.res.list <- paramSweep(
    seurat_object,
    PCs = 1:20,
    sct = FALSE
)

sweep.stats <- summarizeSweep(
    sweep.res.list,
    GT = FALSE
)

bcmvn <- find.pK(sweep.stats)

head(bcmvn)
```

The selected parameter should be evaluated rather than copied blindly from another dataset.

### 10.8 Run DoubletFinder

The following illustrates the function structure.

```r
seurat_object <- doubletFinder(
    seurat_object,
    PCs = 1:20,
    pN = 0.25,
    pK = selected_pK,
    nExp = expected_doublets,
    reuse.pANN = FALSE,
    sct = FALSE
)
```

`selected_pK` and `expected_doublets` must be replaced with values determined for the dataset.

The function signature and parameter names can vary across DoubletFinder versions. Check the installed package documentation before running the workflow.

### 10.9 Inspect the results

DoubletFinder adds metadata columns to the Seurat object.

These commonly include:

- Artificial-neighbour information (`pANN`).
- A predicted classification (`Singlet` or `Doublet`).

Inspect the metadata:

```r
head(seurat_object@meta.data)
```

Identify the classification column created by the function.

The column name may contain parameter information.

### 10.10 Retain predicted singlets

After identifying the correct classification column:

```r
singlet_object <- subset(
    seurat_object,
    subset = DF.classifications == "Singlet"
)
```

In this example, `DF.classifications` is illustrative.

Use the actual metadata column name created by your DoubletFinder run.

Preserve the original object before removing suspected doublets.

---

## 11. Scrublet

Scrublet is a Python-based method for detecting doublets in single-cell RNA-seq data.

It uses simulated doublets to estimate how similar real cell profiles are to doublet profiles.

It is commonly used with Scanpy and AnnData.

### 11.1 Install Scrublet

Run in the Ubuntu terminal:

```bash
pip install scrublet
```

If you use a dedicated Python environment, activate it before installing.

### 11.2 Import the packages

```python
import scanpy as sc
import scrublet as scr
import numpy as np
```

### 11.3 Load the filtered matrix

```python
adata = sc.read_10x_mtx(
    "path/to/filtered_feature_bc_matrix/",
    var_names="gene_symbols"
)
```

### 11.4 Prepare the count matrix

Scrublet should be applied to an appropriate raw count matrix rather than a log-normalised expression matrix.

For example:

```python
counts_matrix = adata.X.copy()
```

Check the matrix and ensure it contains the intended count data.

Do not run Scrublet on already normalised and log-transformed expression values.

### 11.5 Initialise Scrublet

```python
scrub = scr.Scrublet(
    counts_matrix,
    expected_doublet_rate=0.06
)
```

The value `0.06` is an illustrative expected doublet rate, not a universal rate.

Select this parameter using the experimental platform and loading conditions.

### 11.6 Run doublet detection

```python
doublet_scores, predicted_doublets = scrub.scrub_doublets()
```

The method returns:

- A doublet score for each barcode.
- A predicted doublet classification.

### 11.7 Add results to AnnData

```python
adata.obs["doublet_score"] = doublet_scores

adata.obs["predicted_doublet"] = predicted_doublets
```

### 11.8 Inspect the results

```python
print(adata.obs["predicted_doublet"].value_counts())
```

Calculate the number of predicted doublets:

```python
print(
    "Predicted doublets:",
    adata.obs["predicted_doublet"].sum()
)
```

### 11.9 Visualise doublet scores

```python
sc.pl.violin(
    adata,
    keys="doublet_score"
)
```

A score is not a direct probability that a barcode is a doublet.

Interpret it in the context of the method, its threshold and the dataset.

### 11.10 Retain predicted singlets

```python
adata_singlets = adata[
    ~adata.obs["predicted_doublet"]
].copy()
```

The `~` operator means logical NOT.

This selects cells that were not classified as predicted doublets.

---

## 12. Comparing DoubletFinder and Scrublet

| Feature | DoubletFinder | Scrublet |
|---|---|---|
| Programming language | R | Python |
| Common data object | Seurat | AnnData |
| Main approach | Artificial doublets and neighbourhood analysis | Simulated doublets and score-based classification |
| Output | Doublet scores and classifications | Doublet scores and predicted classifications |
| Common use | Seurat workflows | Scanpy workflows |

Both methods are computational approaches.

Their results may differ because they use different algorithms, parameter settings and assumptions.

Do not expect every tool to identify exactly the same barcodes.

---

## 13. scDblFinder: An alternative method

scDblFinder is a Bioconductor package for detecting doublets in single-cell RNA-seq datasets.

It provides another computational approach that can be used in R-based workflows.

### Install the package

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("scDblFinder")
```

### Load the package

```r
library(scDblFinder)
library(SingleCellExperiment)
```

### Convert or prepare the input

scDblFinder works with a `SingleCellExperiment` object.

For example, if an appropriate object is already available:

```r
sce <- as.SingleCellExperiment(seurat_object)
```

Check the object:

```r
sce
```

### Run scDblFinder

```r
sce <- scDblFinder(sce)
```

### Inspect classifications

```r
table(sce$scDblFinder.class)
```

### Inspect scores

```r
summary(sce$scDblFinder.score)
```

The package adds classification and score information to the object.

Check the current package documentation for input requirements, parameter choices and supported workflows.

---

## 14. Interpreting doublet-detection results

A computational doublet score should not be interpreted in isolation.

Consider the following evidence together:

- Doublet score.
- Predicted classification.
- Total RNA counts.
- Number of detected genes.
- Marker-gene expression.
- Cluster identity.
- Sample information.
- Expected doublet rate.

### Example

Suppose a barcode has:

- High total counts.
- High gene detection.
- Markers from two unrelated cell populations.
- A high doublet score.

Together, these findings provide stronger evidence of a possible heterotypic doublet than any one metric alone.

However, unusual biological states should still be considered before removing the barcode.

### Important distinction

A predicted doublet is not automatically a confirmed doublet.

Computational methods estimate the likelihood of a barcode representing multiple cells.

Their predictions should be reviewed in the context of the experiment.

---

## 15. Doublet detection in multiplexed experiments

Some studies combine cells from different samples before sequencing.

Sample multiplexing methods can help identify certain doublets.

For example, cell hashing assigns distinguishable tags to cells from different samples.

If a barcode contains tags from two different samples, it may indicate a cross-sample doublet.

However, two cells from the same sample may carry the same tag.

Therefore, same-sample doublets may not be identified through sample hashing alone.

Multiplexing information can complement computational doublet-detection methods.

---

## 16. Common mistakes and troubleshooting

### Mistake 1: Treating high gene counts as proof of a doublet

Some genuine cells naturally express many genes.

**Correction:** Combine QC metrics with computational scores and biological interpretation.

### Mistake 2: Running doublet detection on an unsuitable expression matrix

Some methods require raw count data.

**Correction:** Check the input requirements of the selected tool and avoid using log-normalised values when raw counts are required.

### Mistake 3: Using an arbitrary expected doublet rate

The expected rate varies across platforms and experimental loading conditions.

**Correction:** Use experimental information and platform-specific guidance.

### Mistake 4: Removing every barcode with a high score

High scores indicate similarity to doublet profiles, not absolute proof.

**Correction:** Review classifications and expression patterns before removal.

### Mistake 5: Ignoring homotypic doublets

Homotypic doublets can resemble genuine cells.

**Correction:** Understand that computational methods may have reduced sensitivity for these doublets.

### Mistake 6: Running doublet detection without sufficient QC

Extremely poor-quality profiles can interfere with downstream analysis.

**Correction:** Perform appropriate initial cell-level QC before doublet detection.

### Mistake 7: Overwriting the original dataset

Removing predicted doublets without retaining the original object makes the analysis difficult to review.

**Correction:** Create a separate singlet-only object.

### Mistake 8: Assuming different tools produce identical results

Different algorithms may classify different barcodes.

**Correction:** Understand the assumptions and parameters of each method.

---

## 17. Practical exercise

Use a filtered single-cell RNA-seq dataset.

Choose either DoubletFinder or Scrublet for the exercise.

### Part A: Inspect the dataset

Record:

- Number of cells.
- Number of genes.
- Distribution of total counts.
- Distribution of detected genes.
- Sample information, if available.

### Part B: Run doublet detection

For DoubletFinder:

- Prepare the Seurat object.
- Perform the required dimensionality reduction.
- Estimate the expected number of doublets.
- Evaluate the parameter settings.
- Run DoubletFinder.

For Scrublet:

- Load the raw count matrix.
- Initialise Scrublet.
- Set an experimentally justified expected doublet rate.
- Run `scrub_doublets()`.

### Part C: Inspect the output

Record:

- Number of predicted singlets.
- Number of predicted doublets.
- Doublet-score distribution.
- Parameters used.

### Part D: Compare QC metrics

Investigate whether predicted doublets show differences in:

- Total counts.
- Detected genes.
- Marker-gene expression.

Do not assume that every predicted doublet will have unusually high counts.

### Part E: Create a singlet-only object

Preserve the original dataset.

Create a separate object containing the cells retained after doublet classification.

### Part F: Document the workflow

Record:

- Tool and version.
- Input matrix or object.
- Expected doublet rate.
- Parameters.
- Number of predicted doublets.
- Number of retained singlets.
- Any limitations.

---

## 18. Self-assessment questions

1. What is a doublet in single-cell RNA-seq?
2. How do doublets form during droplet encapsulation?
3. What is the difference between a singlet and a multiplet?
4. What is a homotypic doublet?
5. What is a heterotypic doublet?
6. Why may heterotypic doublets be easier to identify?
7. Why are high gene counts not sufficient evidence of a doublet?
8. What is the basic principle of DoubletFinder?
9. What is Scrublet?
10. Why should the expected doublet rate be selected carefully?
11. Why should doublet scores be interpreted alongside biological information?
12. Why may homotypic doublets be difficult to detect?
13. How can cell hashing help identify doublets?
14. Why should the original dataset be preserved?

---

## 19. Key points to remember

- A doublet occurs when two cells are associated with one barcode.
- Higher-order multiplets contain more than two cells.
- Homotypic doublets contain similar cell populations.
- Heterotypic doublets contain different cell populations.
- Doublets can affect clustering, annotation and differential expression.
- High gene counts and high total counts may indicate doublets but are not definitive evidence.
- DoubletFinder is commonly used in Seurat-based R workflows.
- Scrublet is commonly used in Scanpy-based Python workflows.
- scDblFinder is another option available through Bioconductor.
- Expected doublet rates should be informed by experimental conditions.
- Computational doublet detection is an estimation process.
- Preserve the original dataset and document the filtering decisions.

---

## 20. References and further reading

1. McGinnis CS, Murrow LM, Gartner ZJ. (2019). DoubletFinder: Doublet Detection in Single-Cell RNA Sequencing Data Using Artificial Nearest Neighbors. *Cell Systems*.  
   https://doi.org/10.1016/j.cels.2019.03.003

2. Wolock SL, Lopez R, Klein AM. (2019). Scrublet: Computational Identification of Cell Doublets in Single-Cell Transcriptomic Data. *Cell Systems*.  
   https://doi.org/10.1016/j.cels.2018.11.005

3. Germain PL et al. (2021). Doublet identification in single-cell sequencing data using scDblFinder. *F1000Research*.  
   https://doi.org/10.12688/f1000research.73600.2

4. DoubletFinder GitHub repository.  
   https://github.com/chris-mcginnis-ucsf/DoubletFinder

5. Scrublet GitHub repository.  
   https://github.com/swolock/scrublet

6. scDblFinder Bioconductor documentation.  
   https://bioconductor.org/packages/scDblFinder

7. 10x Genomics documentation.  
   https://www.10xgenomics.com/support
