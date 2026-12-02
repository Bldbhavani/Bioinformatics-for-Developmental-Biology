
# 04. Empty Droplet Detection and Cell Calling

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain how droplet-based single-cell RNA-seq captures cells.
- Understand the difference between empty droplets and cell-containing droplets.
- Explain what cell calling means.
- Understand why empty droplets can contain RNA.
- Distinguish raw and filtered feature-barcode matrices.
- Understand the role of barcode-associated UMI counts.
- Describe how cell-calling algorithms identify cell-containing droplets.
- Understand the basic principles of EmptyDrops.
- Inspect Cell Ranger output files.
- Load raw and filtered matrices using Seurat and Scanpy.

---

## 2. Introduction to cell calling

In droplet-based single-cell RNA sequencing, individual cells are encapsulated in small droplets together with barcoded beads.

However, not every droplet contains a cell.

Some droplets contain:

- One cell.
- More than one cell.
- No cell at all.

A droplet without a cell is called an **empty droplet**.

Empty droplets may still contain RNA molecules released from damaged or lysed cells during sample preparation.

Therefore, simply detecting RNA in a droplet does not prove that the droplet contains a cell.

**Cell calling** is the process of identifying which barcodes are likely to represent genuine cell-containing droplets.

This step is important because downstream analysis should generally use barcodes associated with cells rather than empty droplets.

---

## 3. How droplet-based single-cell RNA-seq works

A simplified droplet-based workflow involves the following steps:

1. A suspension of cells is prepared.
2. Cells enter a microfluidic system.
3. Barcoded beads are introduced.
4. Cells and beads are encapsulated in droplets.
5. RNA molecules are captured and associated with barcode sequences.
6. RNA is converted into sequencing libraries.
7. Sequencing produces reads associated with cell barcodes and molecular identifiers.

Each bead carries barcode sequences that help identify the droplet from which captured molecules originated.

### Important molecular identifiers

Two important identifiers are used in droplet-based single-cell RNA-seq.

**Cell barcode**

A sequence used to identify the droplet or cell-associated barcode.

It allows sequencing reads to be assigned to a particular barcode.

**Unique Molecular Identifier (UMI)**

A short sequence used to distinguish individual captured RNA molecules.

UMIs help reduce amplification-related counting bias by allowing reads derived from the same original molecule to be identified.

### Why this matters for cell calling

A barcode with many detected UMIs may be associated with a cell-containing droplet.

A barcode with very few UMIs may represent an empty droplet containing ambient RNA.

However, the number of UMIs alone does not always provide enough information to classify a barcode correctly.

---

## 4. What are empty droplets?

An empty droplet is a droplet that does not contain an intact cell.

It may nevertheless contain RNA molecules from the surrounding solution.

### 4.1 Sources of RNA in empty droplets

RNA can enter the surrounding solution when:

- Cells are damaged during tissue dissociation.
- Cells rupture during sample preparation.
- Fragile cells break during handling.
- RNA is released from dead or dying cells.

This released RNA is often referred to as **ambient RNA**.

Empty droplets can capture some of these molecules.

### 4.2 Why empty droplets matter

If empty droplets are mistakenly treated as cells, they can affect downstream analysis.

Potential consequences include:

- Artificially increasing the number of cells.
- Introducing misleading expression profiles.
- Increasing background gene detection.
- Complicating cell-type identification.
- Affecting clustering and downstream interpretation.

Empty droplets and ambient RNA contamination are related, but they are not identical problems.

Removing empty droplets does not automatically remove ambient RNA contamination from genuine cell-containing droplets.

Ambient RNA correction is a separate analytical step.

---

## 5. Raw and filtered feature-barcode matrices

Single-cell datasets commonly contain two important matrix types.

### 5.1 Raw feature-barcode matrix

The raw matrix contains a broader collection of detected barcodes.

It may include:

- Genuine cell-containing droplets.
- Empty droplets.
- Barcodes with low RNA content.
- Other barcode-associated background signals.

The raw matrix is useful for examining barcode-level RNA distributions and performing cell calling.

### 5.2 Filtered feature-barcode matrix

The filtered matrix contains barcodes identified by the processing pipeline as cell-associated.

It is generally the starting point for downstream cell-level analysis.

However, a filtered matrix is not guaranteed to contain only perfect-quality cells.

Some called cells may still have:

- Low RNA content.
- High mitochondrial percentages.
- Poor-quality expression profiles.
- Potential doublets.

These cells require additional QC.

### 5.3 Comparison

| Feature | Raw matrix | Filtered matrix |
|---|---|---|
| Barcode content | Broad set of detected barcodes | Barcodes called as cells |
| Empty droplets | May be included | Generally excluded |
| Cell calling | Can be performed or examined | Already performed by upstream pipeline |
| Typical use | Barcode-level analysis and cell calling | Downstream cell-level analysis |
| Additional QC | Required | Still required |

**Important:** A filtered matrix is not the same as a fully quality-controlled dataset.

---

## 6. Understanding barcode rank plots

A barcode rank plot helps visualise the distribution of RNA counts across barcodes.

The plot generally displays:

- Barcodes ranked according to their total UMI counts.
- Total UMI counts on a logarithmic scale.
- A transition between high-count and low-count barcode populations.

### 6.1 Typical pattern

Cell-containing droplets often have relatively high UMI counts.

Empty droplets generally have lower UMI counts.

A barcode rank plot may show:

- A high-count region associated with probable cells.
- A transition or inflection region.
- A low-count region dominated by background barcodes.

### 6.2 Why the transition matters

The transition between high-count and low-count barcodes can provide information about the likely boundary between cell-containing droplets and empty droplets.

However, this boundary is not always obvious.

Some datasets contain:

- Low-RNA cell types.
- Fragile cells.
- High ambient RNA backgrounds.
- Similar RNA counts between some empty and cell-containing droplets.

Therefore, cell calling may require statistical methods rather than a simple fixed UMI threshold.

---

## 7. What is cell calling?

Cell calling is the classification of barcodes into categories such as:

- Cell-associated barcodes.
- Background or empty-droplet barcodes.

A cell-calling algorithm uses information from the barcode-associated expression data to estimate which barcodes are likely to represent cells.

Common approaches include:

- UMI-count-based thresholds.
- Barcode rank-based approaches.
- Statistical cell-calling methods.
- Methods that account for the expression profile of the ambient background.

The exact approach depends on the processing software and dataset.

---

## 8. Cell Ranger and cell calling

Cell Ranger is a commonly used 10x Genomics processing pipeline.

For gene-expression data, the `cellranger count` workflow processes sequencing reads and produces feature-barcode matrices.

Its processing includes:

1. Read processing.
2. Barcode identification.
3. UMI processing.
4. Alignment to a reference transcriptome.
5. Gene-expression quantification.
6. Cell calling.
7. Feature-barcode matrix generation.

### 8.1 Important output folders

A typical Cell Ranger output structure includes:

```text
outs/
├── filtered_feature_bc_matrix/
│   ├── barcodes.tsv.gz
│   ├── features.tsv.gz
│   └── matrix.mtx.gz
│
├── raw_feature_bc_matrix/
│   ├── barcodes.tsv.gz
│   ├── features.tsv.gz
│   └── matrix.mtx.gz
│
├── analysis/
│   └── ...
│
├── web_summary.html
└── metrics_summary.csv
```

The exact output structure may vary with Cell Ranger version and analysis configuration.

### 8.2 Filtered matrix

The filtered matrix contains cell-associated barcodes identified by Cell Ranger.

For many downstream analyses, this is the appropriate matrix to load first.

### 8.3 Raw matrix

The raw matrix includes the broader set of detected barcodes.

It is useful when examining cell calling or applying alternative cell-calling methods.

### 8.4 Web summary

The `web_summary.html` file provides a summary of the processing run.

It may contain information such as:

- Estimated number of cells.
- Sequencing metrics.
- Mapping information.
- Median genes per cell.
- Median UMI counts per cell.
- Sequencing saturation.
- Other run-specific metrics.

The exact metrics depend on the pipeline and assay.

---

## 9. Understanding EmptyDrops

EmptyDrops is a statistical method for identifying cell-containing droplets.

It was developed to improve cell calling when genuine cells have low RNA counts or when the distinction between cells and empty droplets is not obvious.

### 9.1 Why simple UMI thresholds can fail

Consider two hypothetical barcodes:

- Barcode A has 100 UMIs and represents a genuine low-RNA cell.
- Barcode B has 100 UMIs and represents an empty droplet containing ambient RNA.

A simple UMI threshold cannot distinguish these barcodes because they have the same total count.

However, their gene-expression profiles may differ.

### 9.2 Principle of EmptyDrops

EmptyDrops examines the expression profile of each barcode and compares it with the ambient RNA background.

The method uses a statistical approach to determine whether a barcode has an expression profile that differs significantly from the background.

A barcode may be identified as cell-associated when its expression profile provides sufficient evidence that it is not simply a sample of ambient RNA.

### 9.3 Why it is useful

EmptyDrops can help identify:

- Genuine low-RNA cells.
- Cell-containing droplets near the background boundary.
- Barcodes that may be missed by simple count thresholds.

### 9.4 Important limitation

Statistical cell calling does not guarantee that every identified barcode represents a healthy, intact cell.

Further QC and biological interpretation remain necessary.

---

## 10. Cell calling using DropletUtils

The Bioconductor package `DropletUtils` provides tools for analysing droplet-based single-cell RNA-seq data.

It includes the `emptyDrops()` function.

### 10.1 Install the package

Run in R:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("DropletUtils")
```

### 10.2 Load the package

```r
library(DropletUtils)
```

### 10.3 Read a raw count matrix

Cell calling requires the broader barcode-level count information.

A raw feature-barcode matrix can be read using a suitable matrix import workflow.

For example, if a 10x raw matrix directory is available:

```r
library(DropletUtils)

raw_counts <- read10xCounts(
    "path/to/raw_feature_bc_matrix",
    col.names = TRUE
)
```

Replace the example path with the actual directory.

### 10.4 Run EmptyDrops

```r
set.seed(100)

e.out <- emptyDrops(
    counts(raw_counts),
    lower = 100
)
```

The `lower` parameter defines a lower UMI-count limit used by the method when estimating the ambient profile and testing barcodes.

The value shown is illustrative, not a universal setting.

Review the package documentation and dataset characteristics before selecting parameters.

### 10.5 Inspect the results

```r
head(e.out)
```

The output includes information such as:

- Total counts.
- Log-likelihood information.
- P-values.
- Adjusted P-values.
- Whether a barcode was identified as a cell.

### 10.6 Identify called cells

A common approach is to inspect the `FDR` column.

For example:

```r
called_cells <- !is.na(e.out$FDR) &
                e.out$FDR <= 0.001
```

The false discovery rate threshold should be selected and justified for the analysis.

### 10.7 Count identified cells

```r
sum(called_cells)
```

This gives the number of barcodes passing the selected cell-calling criterion.

### 10.8 Important note

The exact workflow may require additional steps depending on:

- The input matrix format.
- The package version.
- The assay.
- Whether the matrix contains all relevant barcodes.

Always check the installed package documentation.

---

## 11. Inspecting Cell Ranger matrices in Ubuntu

If Cell Ranger output files are available, inspect the raw and filtered matrix directories.

### 11.1 Navigate to the output folder

```bash
cd /path/to/outs
```

Replace the path with the actual location.

### 11.2 Inspect the output directories

```bash
ls
```

### 11.3 Inspect the raw matrix

```bash
ls raw_feature_bc_matrix/
```

### 11.4 Inspect the filtered matrix

```bash
ls filtered_feature_bc_matrix/
```

### 11.5 Count barcode entries

```bash
zcat raw_feature_bc_matrix/barcodes.tsv.gz | wc -l
```

```bash
zcat filtered_feature_bc_matrix/barcodes.tsv.gz | wc -l
```

These commands count the barcodes listed in each matrix.

The raw matrix generally contains more barcode entries than the filtered matrix.

However, do not interpret the difference as the exact number of poor-quality cells. Most additional raw barcodes may be empty droplets.

### 11.6 Inspect feature information

```bash
zcat filtered_feature_bc_matrix/features.tsv.gz | head
```

### 11.7 Inspect matrix dimensions

The Matrix Market file begins with a header containing the matrix dimensions and number of stored non-zero entries.

Run:

```bash
zcat filtered_feature_bc_matrix/matrix.mtx.gz | head
```

The dimensions are reported as:

```text
number_of_features number_of_barcodes number_of_nonzero_entries
```

For a typical 10x gene-expression matrix:

- Rows represent features.
- Columns represent barcodes.
- Non-zero entries represent detected feature-barcode counts.

---

## 12. Loading raw and filtered matrices in Seurat

Seurat can import 10x feature-barcode matrices.

### 12.1 Load the filtered matrix

```r
library(Seurat)

filtered_counts <- Read10X(
    data.dir = "path/to/filtered_feature_bc_matrix"
)

seurat_object <- CreateSeuratObject(
    counts = filtered_counts,
    project = "SingleCell_Analysis"
)
```

### 12.2 Load the raw matrix

```r
raw_counts <- Read10X(
    data.dir = "path/to/raw_feature_bc_matrix"
)
```

The raw matrix can be used for barcode-level examination or additional cell-calling analysis.

Be aware that creating a standard Seurat object from the raw matrix does not automatically classify empty droplets.

### 12.3 Compare the dimensions

```r
dim(raw_counts)

dim(filtered_counts)
```

For a standard gene-expression matrix:

```text
Rows    = genes/features
Columns = barcodes
```

The raw matrix generally contains more barcode columns.

---

## 13. Loading raw and filtered matrices in Scanpy

Scanpy can read 10x-formatted matrices using `read_10x_mtx()`.

### 13.1 Load the filtered matrix

```python
import scanpy as sc

adata_filtered = sc.read_10x_mtx(
    "path/to/filtered_feature_bc_matrix/",
    var_names="gene_symbols",
    cache=True
)
```

### 13.2 Load the raw matrix

```python
adata_raw = sc.read_10x_mtx(
    "path/to/raw_feature_bc_matrix/",
    var_names="gene_symbols",
    cache=True
)
```

### 13.3 Compare the dimensions

```python
print("Raw matrix:", adata_raw.shape)

print("Filtered matrix:", adata_filtered.shape)
```

In AnnData:

```text
Rows    = cells/barcodes
Columns = genes/features
```

This is different from the usual orientation of a 10x Matrix Market file and the matrix representation commonly used in Seurat.

### 13.4 Important consideration

Loading a raw matrix into Scanpy does not automatically perform cell calling.

The barcodes still need to be evaluated using an appropriate cell-calling method if the raw matrix is being analysed directly.

---

## 14. Cell calling versus cell-level quality control

These are related but separate processes.

| Feature | Cell calling | Cell-level QC |
|---|---|---|
| Main question | Does this barcode represent a cell? | Is this called cell of acceptable quality? |
| Input | Broad barcode collection | Usually cell-called matrix |
| Main concern | Empty droplets and background RNA | Low-quality cell profiles |
| Common information | Barcode-level UMI counts and expression profiles | Genes per cell, counts and mitochondrial percentage |
| Example methods | Cell Ranger cell calling, EmptyDrops | QC metrics and filtering |

### Example workflow

```text
Sequencing data
       |
       v
Read processing and gene quantification
       |
       v
Raw feature-barcode matrix
       |
       v
Cell calling
       |
       v
Filtered feature-barcode matrix
       |
       v
Cell-level QC
       |
       v
Cell filtering
       |
       v
Downstream analysis
```

This is a simplified workflow. Some pipelines combine several of these steps internally.

---

## 15. Common mistakes and troubleshooting

### Mistake 1: Treating every barcode as a cell

The raw matrix can contain many empty droplets.

**Correction:** Use an appropriate cell-calling method before treating barcodes as cells.

### Mistake 2: Assuming empty droplets contain no RNA

Empty droplets can contain ambient RNA released from damaged cells.

**Correction:** Understand that empty droplets may contain detectable RNA molecules.

### Mistake 3: Assuming the filtered matrix contains only healthy cells

Cell calling identifies likely cell-containing droplets. It does not guarantee good cell quality.

**Correction:** Perform additional cell-level QC.

### Mistake 4: Confusing cell calling with ambient RNA correction

Cell calling identifies cell-containing droplets. Ambient RNA correction attempts to reduce contamination in expression profiles.

**Correction:** Treat these as separate analytical steps.

### Mistake 5: Using an arbitrary UMI threshold

A simple count threshold may exclude genuine low-RNA cells.

**Correction:** Examine barcode rank plots and consider statistical cell-calling methods.

### Mistake 6: Loading the raw matrix and immediately performing downstream clustering

The raw matrix may contain many empty droplets.

**Correction:** Establish which barcodes represent cells before interpreting the dataset as a cell-level expression matrix.

### Mistake 7: Confusing matrix orientation

10x Matrix Market files and downstream analysis objects may use different orientations.

**Correction:** Check the dimensions and object structure after importing data.

---

## 16. Practical exercise

Use a 10x Genomics single-cell RNA-seq dataset that provides both raw and filtered feature-barcode matrices.

### Part A: Inspect the files

In Ubuntu:

```bash
ls raw_feature_bc_matrix/

ls filtered_feature_bc_matrix/
```

Identify:

- `barcodes.tsv.gz`
- `features.tsv.gz`
- `matrix.mtx.gz`

### Part B: Compare barcode counts

```bash
zcat raw_feature_bc_matrix/barcodes.tsv.gz | wc -l

zcat filtered_feature_bc_matrix/barcodes.tsv.gz | wc -l
```

Record the counts.

### Part C: Compare matrix dimensions

In R:

```r
raw_counts <- Read10X(
    "raw_feature_bc_matrix/"
)

filtered_counts <- Read10X(
    "filtered_feature_bc_matrix/"
)

dim(raw_counts)

dim(filtered_counts)
```

### Part D: Understand the results

Answer:

1. Which matrix contains more barcodes?
2. Why does the raw matrix contain additional barcodes?
3. Why should additional raw barcodes not automatically be treated as cells?
4. What is the purpose of cell calling?
5. Why is further QC necessary after cell calling?

### Part E: Explore EmptyDrops

If the required Bioconductor package and raw matrix are available:

- Load the raw matrix.
- Run `emptyDrops()`.
- Inspect the result table.
- Identify the FDR column.
- Count the barcodes passing the selected criterion.

Do not assume that your result must match another dataset or tutorial.

---

## 17. Self-assessment questions

1. What is an empty droplet?
2. Why can empty droplets contain RNA?
3. What is cell calling?
4. What is the difference between raw and filtered feature-barcode matrices?
5. What is a cell barcode?
6. What is a UMI?
7. What information does a barcode rank plot provide?
8. Why can a simple UMI threshold fail?
9. What is the purpose of EmptyDrops?
10. What does the FDR value represent in cell calling?
11. Why does a filtered matrix still require cell-level QC?
12. How does cell calling differ from ambient RNA correction?

---

## 18. Key points to remember

- Not every droplet in droplet-based single-cell RNA-seq contains a cell.
- Empty droplets may contain ambient RNA.
- Cell calling identifies barcodes likely to represent genuine cells.
- Cell barcodes identify droplet-associated expression profiles.
- UMIs help identify individual captured RNA molecules.
- Raw feature-barcode matrices contain a broad set of detected barcodes.
- Filtered feature-barcode matrices contain barcodes called as cells.
- Barcode rank plots help examine the distribution of RNA counts across barcodes.
- EmptyDrops uses statistical evidence to distinguish cell-associated profiles from ambient background.
- Cell Ranger produces raw and filtered feature-barcode matrices.
- Cell calling does not replace cell-level QC.
- Ambient RNA correction is a separate step.

---

## 19. References and further reading

1. Lun ATL et al. (2019). EmptyDrops: distinguishing cells from empty droplets in droplet-based single-cell RNA sequencing data. *Genome Biology*.  
   https://doi.org/10.1186/s13059-019-1662-y

2. Zheng GXY et al. (2017). Massively parallel digital transcriptional profiling of single cells. *Nature Communications*.  
   https://doi.org/10.1038/ncomms14049

3. 10x Genomics documentation — Cell Ranger.  
   https://www.10xgenomics.com/support/software/cell-ranger

4. DropletUtils Bioconductor documentation.  
   https://bioconductor.org/packages/DropletUtils

5. Seurat documentation.  
   https://satijalab.org/seurat/

6. Scanpy documentation.  
   https://scanpy.readthedocs.io/

