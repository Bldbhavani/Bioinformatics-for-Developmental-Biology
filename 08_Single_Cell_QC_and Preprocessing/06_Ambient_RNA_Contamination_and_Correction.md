
# 06. Ambient RNA Contamination and Correction

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Define ambient RNA contamination.
- Explain how ambient RNA enters single-cell RNA-seq experiments.
- Distinguish ambient RNA contamination from empty droplets and doublets.
- Understand how ambient RNA affects gene-expression profiles.
- Identify possible signs of ambient RNA contamination.
- Understand the principles of ambient RNA correction.
- Describe the functions of SoupX and DecontX.
- Perform basic ambient RNA correction using R.
- Understand the importance of raw and filtered count matrices.
- Evaluate corrected expression data.
- Recognise the limitations of contamination-correction methods.

---

## 2. Introduction to ambient RNA contamination

During single-cell RNA-seq sample preparation, some cells may become damaged or rupture.

When this happens, RNA molecules are released into the surrounding solution.

These free-floating RNA molecules are called **ambient RNA**.

During droplet formation, ambient RNA can be captured together with RNA from genuine cells.

As a result, a cell barcode may contain transcripts that did not originate from the cell associated with that barcode.

This is known as **ambient RNA contamination**.

### Simplified example

Consider a sample containing:

- T cells.
- Epithelial cells.
- Macrophages.

Suppose some epithelial cells are damaged during tissue dissociation.

They release epithelial-associated RNA into the surrounding solution.

A genuine T cell may capture some of these free-floating epithelial RNA molecules.

The resulting T-cell expression profile may contain a small number of epithelial-associated transcripts.

These transcripts may not represent genuine gene expression in the T cell.

---

## 3. How does ambient RNA contamination occur?

Ambient RNA contamination can arise at several stages of sample preparation.

### 3.1 Cell damage

Cells may be damaged during:

- Tissue dissociation.
- Mechanical processing.
- Enzymatic digestion.
- Cell isolation.
- Sample handling.
- Storage and transport.

### 3.2 RNA release

Damaged or lysed cells release intracellular RNA into the surrounding solution.

This RNA becomes part of the ambient RNA pool.

### 3.3 Droplet formation

During droplet-based capture, the surrounding solution enters droplets along with cells and beads.

Some ambient RNA molecules may be captured and associated with the barcode of a genuine cell.

### 3.4 Sequencing

The captured RNA is converted into sequencing libraries.

After sequencing, ambient RNA-derived molecules may be counted as part of the expression profile of a cell.

### Simplified workflow

```text
Cell damage
    |
    v
RNA released into surrounding solution
    |
    v
Ambient RNA pool
    |
    v
Droplet formation
    |
    v
Ambient RNA captured with cellular RNA
    |
    v
Contaminated cell-expression profile
```

---

## 4. Ambient RNA versus empty droplets and doublets

These three problems are related to sample preparation but represent different issues.

| Feature | Empty droplets | Doublets | Ambient RNA |
|---|---|---|---|
| Main issue | Droplet contains no cell | Multiple cells share one barcode | Free RNA contaminates a cell-associated barcode |
| Cell present? | No | Yes, usually two or more | Yes |
| Source of signal | Background RNA | RNA from multiple cells | RNA released from damaged cells |
| Main concern | Incorrectly treating empty barcodes as cells | Mixed expression profiles | Incorrect attribution of transcripts |
| Common approach | Cell calling | Doublet detection | Ambient RNA correction |

### Important distinction

Removing empty droplets does not automatically remove ambient RNA contamination.

A filtered matrix may contain genuine cells whose expression profiles are still contaminated by ambient RNA.

Similarly, doublet detection does not solve ambient RNA contamination.

These problems require different analytical approaches.

---

## 5. Why is ambient RNA contamination a problem?

Ambient RNA can affect the interpretation of gene-expression data.

### 5.1 False-positive gene expression

A cell may appear to express a gene that was actually released by another cell type.

For example, a T cell may contain transcripts associated with epithelial cells because of ambient RNA contamination.

### 5.2 Incorrect cell-type annotation

Cell-type annotation often uses marker genes.

Contaminating transcripts may create misleading marker-gene expression.

### 5.3 Distorted marker-gene analysis

Genes that are abundant in the ambient RNA pool may appear in multiple cell populations.

This can make cell-type-specific markers less distinctive.

### 5.4 Effects on clustering

Ambient RNA can introduce unwanted similarities between cells.

This may influence clustering and the interpretation of transcriptional profiles.

### 5.5 Effects on differential expression

Contaminating transcripts may influence gene-expression comparisons between cell populations or experimental groups.

The extent of the effect depends on contamination levels and the genes involved.

---

## 6. Characteristics of ambient RNA contamination

Ambient RNA contamination does not always produce an obvious pattern.

However, several observations may suggest its presence.

### 6.1 Unexpected marker-gene expression

A cell population may show low-level expression of genes normally associated with another cell type.

For example:

- T cells showing low-level epithelial-associated transcripts.
- Epithelial cells showing low-level transcripts from damaged immune cells.

### 6.2 Expression of highly abundant genes

Genes released from abundant or fragile cell populations may appear across multiple cell types.

These genes may be highly represented in the ambient RNA pool.

### 6.3 Similar contamination patterns across unrelated cell populations

If a particular gene appears at low levels in several unrelated cell populations, ambient RNA may be one possible explanation.

### 6.4 Low-level expression

Ambient RNA often contributes relatively low numbers of transcripts to genuine cell profiles.

However, contamination levels can vary substantially.

Low expression alone does not prove contamination.

### Important caution

Unexpected gene expression may also reflect:

- Genuine biological expression.
- Cell-state transitions.
- Rare cell populations.
- Doublets.
- Technical artefacts unrelated to ambient RNA.

Do not classify every unexpected transcript as contamination.

---

## 7. Ambient RNA profile or soup

The collection of free-floating RNA molecules in the sample is often described as the ambient RNA pool or RNA soup.

Its composition depends on the sample.

For example, if a tissue contains many damaged epithelial cells, the ambient RNA pool may contain a high proportion of epithelial-associated transcripts.

The ambient profile can be estimated using information from empty droplets.

### Why empty droplets are useful

Empty droplets do not contain a genuine cell, but they can capture ambient RNA.

Therefore, their expression profiles provide information about the background RNA present in the sample.

This information can help estimate the ambient RNA composition.

### Important principle

Empty droplets are useful for estimating ambient RNA, but they should not be confused with genuine cell-containing droplets.

---

## 8. Ambient RNA correction methods

Several computational tools have been developed to estimate and reduce ambient RNA contamination.

Common methods include:

- SoupX.
- DecontX.
- CellBender.

These methods use different approaches and assumptions.

They generally estimate how much of the observed expression profile may originate from contamination and adjust the expression counts accordingly.

### Comparison

| Tool | Environment | General approach |
|---|---|---|
| SoupX | R | Estimates ambient RNA composition and contamination levels |
| DecontX | R / Bioconductor | Uses a Bayesian approach to estimate contamination |
| CellBender | Python | Uses a probabilistic model to identify and remove background RNA |

The methods are not interchangeable in every situation.

Choose a method based on the data type, available input files and analytical requirements.

---

## 9. SoupX

SoupX is an R package designed to estimate and remove ambient RNA contamination from droplet-based single-cell RNA-seq data.

It uses the expression information from cell-containing droplets and empty droplets.

### 9.1 Principle of SoupX

The general workflow is:

1. Load the raw count matrix.
2. Load the filtered cell-associated count matrix.
3. Estimate the ambient RNA profile from the raw data.
4. Estimate the contamination level.
5. Identify genes that may indicate contamination.
6. Adjust the expression counts.
7. Produce a corrected count matrix.

### 9.2 Install SoupX

Run in R:

```r
install.packages("SoupX")
```

### 9.3 Load the package

```r
library(SoupX)
```

### 9.4 Load raw and filtered matrices

SoupX generally requires both:

- Raw feature-barcode counts.
- Filtered cell-associated counts.

Example:

```r
raw_counts <- Read10X(
    data.dir = "path/to/raw_feature_bc_matrix/"
)

filtered_counts <- Read10X(
    data.dir = "path/to/filtered_feature_bc_matrix/"
)
```

Replace the example paths with the actual dataset directories.

### 9.5 Create a SoupChannel object

```r
sc <- SoupChannel(
    tod = raw_counts,
    toc = filtered_counts
)
```

Here:

- `tod` represents the table of droplets, including background barcodes.
- `toc` represents the table of cell-associated barcodes.

The raw and filtered matrices should correspond to the same sample and processing run.

### 9.6 Estimate the ambient RNA profile

SoupX uses the raw droplet data to estimate the ambient RNA composition.

```r
sc <- estimateSoup(sc)
```

Inspect the estimated soup profile:

```r
head(sc$soupProfile)
```

The profile contains information about the estimated background contribution of genes.

### 9.7 Add preliminary cell information

SoupX can use cell clustering and gene-expression information to estimate contamination.

A Seurat object can provide cluster assignments.

For example:

```r
library(Seurat)

seurat_object <- CreateSeuratObject(
    counts = filtered_counts
)

seurat_object <- NormalizeData(seurat_object)

seurat_object <- FindVariableFeatures(
    seurat_object
)

seurat_object <- ScaleData(seurat_object)

seurat_object <- RunPCA(seurat_object)

seurat_object <- FindNeighbors(
    seurat_object,
    dims = 1:20
)

seurat_object <- FindClusters(
    seurat_object,
    resolution = 0.5
)
```

The clustering workflow is included to illustrate how cell-group information can be generated.

The exact preprocessing choices should be appropriate for the dataset.

### 9.8 Add cluster information to SoupX

```r
sc <- setClusters(
    sc,
    setNames(
        Idents(seurat_object),
        colnames(seurat_object)
    )
)
```

The cell names must match between the SoupChannel object and the Seurat object.

### 9.9 Estimate contamination

```r
sc <- autoEstCont(sc)
```

This estimates the contamination fraction using the available expression information.

The estimation depends on the dataset and the assumptions of the method.

### 9.10 Inspect the contamination estimate

```r
sc$metaData
```

Review the estimated contamination information.

Do not assume that every sample will have the same contamination level.

### 9.11 Correct the counts

```r
corrected_counts <- adjustCounts(sc)
```

This produces an adjusted count matrix.

### 9.12 Create a corrected Seurat object

```r
corrected_object <- CreateSeuratObject(
    counts = corrected_counts,
    project = "Ambient_RNA_Corrected"
)
```

The corrected object can then be used for appropriate downstream analysis.

### Important note

SoupX workflows and function options may vary with package version.

Check the current package documentation, particularly for cluster information and contamination estimation.

---

## 10. DecontX

DecontX is a method for estimating and removing contamination in single-cell RNA-seq data.

It is available through the Bioconductor package `celda`.

### 10.1 Principle of DecontX

DecontX uses a Bayesian mixture-model approach to estimate contamination.

It considers the expression patterns of cells and their cell populations.

The method estimates the proportion of counts in a cell that may originate from other cells or background sources.

### 10.2 Install the package

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("celda")
```

### 10.3 Load the packages

```r
library(celda)
library(SingleCellExperiment)
```

### 10.4 Prepare a SingleCellExperiment object

For example, if a Seurat object is available:

```r
sce <- as.SingleCellExperiment(seurat_object)
```

Inspect the object:

```r
sce
```

### 10.5 Run DecontX

```r
sce <- decontX(sce)
```

DecontX estimates contamination using the expression data and its modelling assumptions.

### 10.6 Inspect contamination estimates

```r
head(colData(sce)$decontX_contamination)
```

This provides estimated contamination information for individual cells.

### 10.7 Inspect corrected counts

```r
assayNames(sce)
```

DecontX stores corrected expression information in the resulting object.

Inspect the available assays rather than assuming a particular assay name across all package versions.

### 10.8 Use corrected data

Use the corrected count assay according to the package documentation and the requirements of the downstream analysis.

Preserve the original counts for comparison and reproducibility.

---

## 11. CellBender

CellBender is a Python-based tool for removing background RNA from single-cell data.

It uses a probabilistic model to distinguish cell-associated expression from background contamination.

### 11.1 General principle

CellBender models the observed RNA counts and estimates the contribution of background RNA.

It can produce a corrected expression matrix for downstream analysis.

### 11.2 Typical workflow

The general workflow involves:

1. Preparing an appropriate raw count matrix.
2. Running the CellBender remove-background workflow.
3. Reviewing the output and diagnostic information.
4. Loading the corrected matrix.
5. Comparing the corrected and original data.

### 11.3 Installation

CellBender installation can involve specific Python and PyTorch requirements.

Follow the official installation instructions:

https://cellbender.readthedocs.io/

Do not install an arbitrary PyTorch version without checking compatibility with your operating system and hardware.

### 11.4 Example command structure

A typical command has the following structure:

```bash
cellbender remove-background \
    --input raw_feature_bc_matrix.h5 \
    --output cellbender_output.h5 \
    --cuda
```

This is an example command structure.

The input must be a supported raw count file, and the required options should be selected according to the CellBender version and available hardware.

For CPU-only execution, consult the installed version's documentation and omit GPU-specific options as appropriate.

### 11.5 Inspect the output

CellBender produces an output file containing corrected expression information and associated model results.

Review the output and diagnostics before using the corrected matrix.

---

## 12. Comparing expression before and after correction

After correction, examine whether the estimated contamination has been reduced.

Do not assume that corrected counts must be lower for every gene or every cell.

### 12.1 Compare selected genes

Choose genes that are suspected to be abundant in the ambient RNA pool.

Compare their expression before and after correction.

### 12.2 Examine marker expression

Check whether unexpected low-level marker expression has been reduced.

### 12.3 Preserve biological signals

Correction should not remove genuine biological expression.

A method may incorrectly reduce real expression if its assumptions are unsuitable for the dataset.

### 12.4 Compare cell populations

Examine whether the correction changes:

- Marker-gene patterns.
- Cluster-level expression.
- Cell-type annotation.
- Differential-expression results.

Use biological knowledge when interpreting these changes.

---

## 13. Ambient RNA correction versus doublet removal

These are different analytical procedures.

| Feature | Ambient RNA correction | Doublet removal |
|---|---|---|
| Main problem | RNA from outside the cell is assigned to a cell barcode | Multiple cells share one barcode |
| Expression pattern | Usually background contamination | Combined transcripts from multiple cells |
| Common tools | SoupX, DecontX, CellBender | DoubletFinder, Scrublet, scDblFinder |
| Main objective | Estimate and reduce contaminating counts | Identify suspected multiplets |
| Output | Corrected expression counts | Singlet/doublet classifications |

Both procedures may be useful in a single-cell preprocessing workflow.

However, neither automatically replaces the other.

---

## 14. Important considerations when choosing a correction method

Before applying an ambient RNA correction method, consider:

### 14.1 Input requirements

Some tools require both raw and filtered matrices.

Others have different input requirements.

Check the official documentation.

### 14.2 Availability of empty droplets

Empty droplets can provide useful information about the ambient RNA profile.

If they are unavailable, some methods may be unsuitable or require alternative inputs.

### 14.3 Cell population information

Some approaches use cluster or cell-type information.

Incorrect or overly coarse clustering may influence contamination estimates.

### 14.4 Biological context

A gene detected in an unexpected cell type may represent:

- Ambient RNA contamination.
- Genuine low-level expression.
- A transitional biological state.
- A rare cell population.

Interpret the data carefully.

### 14.5 Computational requirements

Some methods require substantial memory or specialised hardware.

Check the requirements before processing large datasets.

### 14.6 Reproducibility

Record:

- Software and version.
- Input files.
- Parameters.
- Estimated contamination.
- Output files.
- Any changes made during preprocessing.

---

## 15. Common mistakes and troubleshooting

### Mistake 1: Assuming filtered matrices are contamination-free

Cell calling does not remove every ambient RNA molecule from genuine cells.

**Correction:** Evaluate whether ambient RNA correction is necessary after cell calling.

### Mistake 2: Confusing ambient RNA with doublets

Ambient RNA comes from free-floating molecules, while doublets contain transcripts from multiple captured cells.

**Correction:** Select the method according to the actual problem.

### Mistake 3: Using only filtered matrices when a method requires raw data

Some methods estimate the ambient profile from empty droplets.

**Correction:** Check the input requirements before starting.

### Mistake 4: Removing every unexpected marker transcript

Some unexpected expression may be biologically genuine.

**Correction:** Combine computational results with biological evidence.

### Mistake 5: Applying correction without checking the output

A correction method may remove genuine expression or fail to reduce contamination sufficiently.

**Correction:** Compare selected genes and cell populations before and after correction.

### Mistake 6: Ignoring sample-specific contamination

Different samples may have different levels and compositions of ambient RNA.

**Correction:** Evaluate samples individually and use a workflow appropriate for each sample.

### Mistake 7: Overwriting original count data

This makes it difficult to compare corrected and uncorrected expression.

**Correction:** Preserve original counts and store corrected counts separately.

---

## 16. Practical exercise

Use a droplet-based single-cell RNA-seq dataset containing raw and filtered matrices.

### Part A: Inspect the matrices

Identify:

- Raw feature-barcode matrix.
- Filtered feature-barcode matrix.
- Number of barcodes in each matrix.

### Part B: Understand the background

Explain why empty droplets can provide information about the ambient RNA pool.

### Part C: Run a correction method

Choose SoupX or DecontX.

For SoupX:

- Load raw counts.
- Load filtered counts.
- Create a SoupChannel object.
- Estimate the ambient RNA profile.
- Estimate contamination.
- Generate corrected counts.

For DecontX:

- Prepare a suitable SingleCellExperiment object.
- Run `decontX()`.
- Inspect contamination estimates.
- Identify the corrected expression assay.

### Part D: Compare the results

Examine:

- Selected marker genes.
- Unexpected low-level gene expression.
- Contamination estimates.
- Expression patterns before and after correction.

### Part E: Document the analysis

Record:

- Tool and version.
- Input matrices.
- Parameters.
- Contamination estimates.
- Output object.
- Important observations.

Do not assume that correction will produce identical results across different datasets or methods.

---

## 17. Self-assessment questions

1. What is ambient RNA?
2. How does ambient RNA enter a single-cell RNA-seq experiment?
3. What is the difference between ambient RNA contamination and an empty droplet?
4. Why can a filtered matrix still contain ambient RNA contamination?
5. How can ambient RNA affect cell-type annotation?
6. What is an ambient RNA profile or soup?
7. Why are empty droplets useful for estimating ambient RNA?
8. What is the purpose of SoupX?
9. What is the general principle of DecontX?
10. What is CellBender used for?
11. How does ambient RNA correction differ from doublet removal?
12. Why should expression be compared before and after correction?
13. Why should original count data be preserved?
14. Why should unexpected marker expression not automatically be classified as contamination?

---

## 18. Key points to remember

- Ambient RNA consists of free RNA molecules present in the sample environment.
- It can originate from damaged or lysed cells.
- Genuine cell-containing droplets may capture ambient RNA.
- Empty droplets and ambient RNA contamination are related but different problems.
- A filtered matrix may still contain contaminated cell profiles.
- Ambient RNA can affect marker-gene interpretation and cell-type annotation.
- SoupX estimates the ambient RNA profile and contamination level.
- DecontX uses a Bayesian approach to estimate contamination.
- CellBender uses probabilistic modelling to estimate background RNA.
- Ambient RNA correction and doublet removal address different problems.
- Always compare original and corrected expression data.
- Preserve original counts and document the correction procedure.

---

## 19. References and further reading

1. Young MD, Behjati S. (2020). SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. *GigaScience*.  
   https://doi.org/10.1093/gigascience/giaa151

2. Yang S et al. (2020). Decontamination of ambient RNA in single-cell RNA-seq with DecontX. *Genome Biology*.  
   https://doi.org/10.1186/s13059-020-1950-6

3. Fleming SJ et al. (2023). CellBender remove-background: a deep generative model for removing background noise from single-cell RNA sequencing datasets. *Nature Methods*.  
   https://doi.org/10.1038/s41592-023-01943-7

4. SoupX GitHub repository.  
   https://github.com/constantAmateur/SoupX

5. DecontX and celda documentation.  
   https://bioconductor.org/packages/celda

6. CellBender documentation.  
   https://cellbender.readthedocs.io/

7. 10x Genomics documentation.  
   https://www.10xgenomics.com/support
