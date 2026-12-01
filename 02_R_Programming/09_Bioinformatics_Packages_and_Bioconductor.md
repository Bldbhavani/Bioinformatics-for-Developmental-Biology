
# 09. Bioinformatics Packages and Bioconductor

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Understand the role of packages in R.
- Distinguish between CRAN and Bioconductor.
- Install, load and update R packages.
- Understand package dependencies.
- Explore package documentation.
- Identify commonly used bioinformatics packages.
- Understand specialised Bioconductor data structures.
- Work with genomic ranges and biological annotations.
- Understand how R packages support different bioinformatics workflows.
- Maintain a reproducible R environment.

---

## 2. Introduction to R Packages

R provides many built-in functions for mathematical operations, statistics, data manipulation and visualisation.

However, bioinformatics analyses often require specialised tools that are not included in base R.

An R package is a collection of functions, datasets, documentation and other resources designed to perform specific tasks.

For example:

| Package | Main application |
|---|---|
| ggplot2 | Data visualisation |
| dplyr | Data manipulation |
| readxl | Excel file import |
| data.table | Efficient data processing |
| Biostrings | DNA, RNA and protein sequences |
| DESeq2 | Bulk RNA-seq differential expression |
| edgeR | RNA-seq differential expression |
| Seurat | Single-cell genomics |
| SingleCellExperiment | Single-cell data representation |
| GenomicRanges | Genomic intervals and coordinates |
| clusterProfiler | Functional enrichment analysis |

Packages allow researchers to use established methods rather than writing every analytical function from scratch.

---

## 3. Understanding Package Repositories

A package repository is a location where software packages are stored and distributed.

Two major repositories used in R bioinformatics are:

1. CRAN.
2. Bioconductor.

### 3.1 CRAN

CRAN stands for Comprehensive R Archive Network.

It is the main repository for general R packages.

Examples:

- ggplot2.
- dplyr.
- tidyr.
- readxl.
- data.table.
- writexl.

Website:

https://cran.r-project.org/

### 3.2 Bioconductor

Bioconductor is an open-source project that develops and distributes software for bioinformatics and computational biology.

It provides packages for:

- Genomics.
- Transcriptomics.
- RNA sequencing.
- Single-cell analysis.
- Epigenomics.
- Proteomics.
- Genome annotation.
- Biological sequence analysis.
- Statistical analysis of high-throughput data.

Website:

https://bioconductor.org/

### 3.3 CRAN Versus Bioconductor

| Feature | CRAN | Bioconductor |
|---|---|---|
| Main focus | General R computing | Bioinformatics and computational biology |
| Package examples | ggplot2, dplyr | DESeq2, edgeR |
| Installation | `install.packages()` | `BiocManager::install()` |
| Release system | CRAN package releases | Coordinated Bioconductor releases |
| Documentation | Package manuals and vignettes | Package manuals, vignettes and workflows |

Both repositories are important for bioinformatics research.

---

## 4. Installing CRAN Packages

### 4.1 Install a Package

Use `install.packages()`.

```r
install.packages("ggplot2")
```

This downloads and installs the package and its required dependencies.

### 4.2 Install Multiple Packages

```r
install.packages(
    c(
        "ggplot2",
        "dplyr",
        "tidyr",
        "readxl",
        "data.table"
    )
)
```

### 4.3 Load an Installed Package

Installation and loading are two different operations.

After installation, use `library()` to load a package into the current R session.

```r
library(ggplot2)
```

### 4.4 Check Whether a Package Is Installed

```r
"ggplot2" %in% rownames(
    installed.packages()
)
```

Expected output:

```text
TRUE
```

### 4.5 Check the Package Version

```r
packageVersion("ggplot2")
```

### 4.6 View Installed Packages

```r
installed.packages()
```

To display only package names:

```r
rownames(
    installed.packages()
)
```

---

## 5. Installing Bioconductor Packages

Bioconductor packages are generally installed using `BiocManager`.

### 5.1 Install BiocManager

```r
install.packages("BiocManager")
```

### 5.2 Load BiocManager

```r
library(BiocManager)
```

### 5.3 Check the Bioconductor Version

```r
BiocManager::version()
```

### 5.4 Install a Bioconductor Package

Example: Biostrings.

```r
BiocManager::install("Biostrings")
```

Example: DESeq2.

```r
BiocManager::install("DESeq2")
```

Example: GenomicRanges.

```r
BiocManager::install("GenomicRanges")
```

### 5.5 Install Multiple Bioconductor Packages

```r
BiocManager::install(
    c(
        "Biostrings",
        "GenomicRanges",
        "DESeq2",
        "edgeR"
    )
)
```

### 5.6 Load Bioconductor Packages

```r
library(Biostrings)

library(GenomicRanges)

library(DESeq2)

library(edgeR)
```

Only load the packages needed for the current analysis.

---

## 6. Understanding Package Dependencies

A package may depend on other packages to perform its functions.

These are called dependencies.

For example, a visualisation package may require other packages for data manipulation or graphics.

When installing a package, R usually attempts to install the required dependencies automatically.

### 6.1 View Package Dependencies

```r
packageDescription("ggplot2")
```

### 6.2 Check Package Requirements

```r
packageDescription(
    "ggplot2"
)$Depends
```

### 6.3 Check Imported Packages

```r
packageDescription(
    "ggplot2"
)$Imports
```

### 6.4 Why Dependencies Matter

Package installation problems can occur because of:

- Missing dependencies.
- Incompatible R versions.
- Incompatible package versions.
- Missing system libraries.
- Network problems.
- Installation permissions.

When troubleshooting, inspect the error message before reinstalling everything.

---

## 7. Loading Packages and Using Functions

There are different ways to access package functions.

### 7.1 Using library()

```r
library(ggplot2)

ggplot()
```

The package is loaded into the current R session.

### 7.2 Using the Double Colon Operator

The `::` operator accesses a function from a package without attaching the entire package.

Example:

```r
ggplot2::ggplot()
```

Another example:

```r
dplyr::filter()
```

This is useful when:

- You want to make the function's origin explicit.
- Two packages contain functions with the same name.
- You want to avoid attaching unnecessary packages.

### 7.3 Package Function Conflicts

Different packages may contain functions with identical names.

For example, several packages provide a function called `filter()`.

To avoid ambiguity, specify the package:

```r
dplyr::filter()
```

or:

```r
stats::filter()
```

The correct function depends on the task.

---

## 8. Exploring Package Documentation

Documentation explains how package functions work and how to use them correctly.

### 8.1 Open Help for a Function

```r
?mean
```

For a package function:

```r
?ggplot2::ggplot
```

### 8.2 Use help()

```r
help("mean")
```

### 8.3 Search Documentation

```r
help.search("RNA sequencing")
```

### 8.4 List Package Vignettes

A vignette is a longer document that explains how to use a package through examples and workflows.

```r
browseVignettes("DESeq2")
```

For another package:

```r
browseVignettes("Seurat")
```

### 8.5 View Available Vignettes

```r
vignette(package = "DESeq2")
```

### 8.6 View Package Information

```r
packageDescription("DESeq2")
```

Important information may include:

- Package version.
- Authors.
- Description.
- Dependencies.
- Publication information.
- Package website.

**Best practice:** Read the documentation for the version installed in your R environment. Online examples may use newer or older versions.

---

## 9. Important Bioconductor Packages for Bioinformatics

Bioconductor contains many specialised packages.

The appropriate package depends on the biological question and data type.

### 9.1 Sequence Analysis

| Package | Application |
|---|---|
| Biostrings | DNA, RNA and protein sequence analysis |
| ShortRead | High-throughput sequencing reads |
| GenomicRanges | Genomic intervals |
| Rsamtools | SAM/BAM file access |
| rtracklayer | Genome annotation import and export |

### 9.2 Bulk RNA-seq Analysis

| Package | Application |
|---|---|
| DESeq2 | Differential expression analysis |
| edgeR | Differential expression using count data |
| limma | Linear modelling and differential expression |
| tximport | Import transcript-level quantification |
| GenomicFeatures | Gene and transcript annotation |

### 9.3 Single-Cell Analysis

| Package | Application |
|---|---|
| Seurat | Single-cell data analysis |
| SingleCellExperiment | Single-cell data structure |
| scater | Single-cell quality control and visualisation |
| scran | Normalisation and single-cell analysis |
| scDblFinder | Doublet detection |
| SingleR | Cell-type annotation |

### 9.4 Functional Enrichment

| Package | Application |
|---|---|
| clusterProfiler | Functional enrichment |
| ReactomePA | Reactome pathway analysis |
| org.Hs.eg.db | Human gene annotation |
| org.Mm.eg.db | Mouse gene annotation |
| AnnotationDbi | Annotation database access |

### 9.5 Epigenomics

| Package | Application |
|---|---|
| minfi | DNA methylation array analysis |
| ChIPseeker | ChIP-seq peak annotation |
| DiffBind | Differential binding analysis |
| chromVAR | Chromatin accessibility variation |

These are examples of commonly used packages, not a complete list.

---

## 10. Understanding Bioconductor Data Structures

Bioconductor provides specialised data structures designed for biological datasets.

These structures help organise measurements together with biological information.

### 10.1 Why Specialised Data Structures Are Needed

A typical biological dataset may contain:

- Gene identifiers.
- Expression counts.
- Sample information.
- Experimental conditions.
- Genomic coordinates.
- Feature annotations.
- Quality-control measurements.

A basic data frame can store tabular information, but complex biological analyses often require more specialised structures.

### 10.2 SummarizedExperiment

`SummarizedExperiment` stores experimental measurements together with row and column metadata.

It is widely used in bulk genomics workflows.

A simplified structure:

```text
SummarizedExperiment
|
|-- assays
|   |-- count matrix
|   |-- other measurement matrices
|
|-- rowData
|   |-- gene information
|
|-- colData
    |-- sample information
```

Important components:

- `assays`: measurement matrices.
- `rowData`: information about rows, such as genes.
- `colData`: information about columns, such as samples.

### 10.3 SingleCellExperiment

`SingleCellExperiment` extends the SummarizedExperiment framework for single-cell data.

It can store:

- Gene-expression matrices.
- Cell-level metadata.
- Gene-level metadata.
- Reduced-dimensional representations.
- Alternative experiments.

It is commonly used in Bioconductor single-cell workflows.

### 10.4 Seurat Objects

Seurat is a widely used framework for single-cell analysis.

A Seurat object organises:

- Expression assays.
- Cell metadata.
- Feature metadata.
- Dimensionality-reduction results.
- Graphs and clustering information.
- Analysis-related information.

Seurat and SingleCellExperiment use different object systems, although data can be converted between supported representations.

---

## 11. Practical: Create a SummarizedExperiment Object

We will create a small artificial gene-expression dataset.

### 11.1 Install Required Packages

```r
BiocManager::install(
    c(
        "SummarizedExperiment",
        "S4Vectors"
    )
)
```

### 11.2 Load Packages

```r
library(SummarizedExperiment)

library(S4Vectors)
```

### 11.3 Create a Count Matrix

```r
counts <- matrix(
    c(
        100, 120, 150, 160,
        80, 90, 110, 130,
        60, 70, 85, 95,
        200, 220, 250, 270
    ),
    nrow = 4,
    byrow = TRUE
)

rownames(counts) <- c(
    "LAMA3",
    "MKI67",
    "SOX2",
    "POU5F1"
)

colnames(counts) <- c(
    "Control_1",
    "Control_2",
    "Treated_1",
    "Treated_2"
)

print(counts)
```

These are artificial counts for demonstrating the data structure.

### 11.4 Create Gene Metadata

```r
gene_metadata <- DataFrame(
    gene_id = rownames(counts),
    gene_type = c(
        "Protein_coding",
        "Protein_coding",
        "Protein_coding",
        "Protein_coding"
    )
)

rownames(gene_metadata) <- rownames(counts)
```

### 11.5 Create Sample Metadata

```r
sample_metadata <- DataFrame(
    condition = factor(
        c(
            "Control",
            "Control",
            "Treated",
            "Treated"
        )
    ),
    replicate = c(
        1, 2, 1, 2
    )
)

rownames(sample_metadata) <- colnames(counts)
```

### 11.6 Create the SummarizedExperiment Object

```r
se <- SummarizedExperiment(
    assays = list(
        counts = counts
    ),
    rowData = gene_metadata,
    colData = sample_metadata
)

print(se)
```

### 11.7 Inspect the Object

```r
assay(se)

rowData(se)

colData(se)

dim(se)
```

### 11.8 Extract the Count Matrix

```r
count_matrix <- assay(
    se,
    "counts"
)

print(count_matrix)
```

### 11.9 Extract Sample Metadata

```r
colData(se)
```

### 11.10 Extract Gene Metadata

```r
rowData(se)
```

**Important:** This is a small demonstration object. It is not sufficient for a valid differential-expression experiment. Real RNA-seq analysis requires suitable biological replication, experimental design and appropriate count-based statistical methods.

---

## 12. Introduction to GenomicRanges

GenomicRanges is a Bioconductor framework for representing genomic intervals.

A genomic interval describes a region on a chromosome or another reference sequence.

For example:

- A gene may occupy a region of a chromosome.
- An exon may occupy a smaller region within a gene.
- A sequencing peak may overlap a regulatory region.
- A genetic variant may occur at a specific genomic position.

### 12.1 Install and Load GenomicRanges

```r
BiocManager::install("GenomicRanges")
```

```r
library(GenomicRanges)
```

### 12.2 Create Genomic Ranges

```r
gr <- GRanges(
    seqnames = c(
        "chr1",
        "chr1",
        "chr2"
    ),
    ranges = IRanges(
        start = c(
            1000,
            2000,
            3000
        ),
        end = c(
            1500,
            2500,
            3500
        )
    ),
    strand = c(
        "+",
        "-",
        "+"
    )
)

print(gr)
```

### 12.3 Inspect Genomic Ranges

```r
seqnames(gr)

ranges(gr)

start(gr)

end(gr)

strand(gr)

width(gr)
```

### 12.4 Add Feature Metadata

```r
mcols(gr)$gene_name <- c(
    "Gene_A",
    "Gene_B",
    "Gene_C"
)

print(gr)
```

### 12.5 Find Overlapping Genomic Regions

```r
query_ranges <- GRanges(
    seqnames = "chr1",
    ranges = IRanges(
        start = 1200,
        end = 2200
    )
)

findOverlaps(
    query_ranges,
    gr
)
```

This identifies genomic intervals that overlap the query region.

GenomicRanges is useful in:

- RNA-seq annotation.
- Variant analysis.
- ChIP-seq.
- ATAC-seq.
- DNA methylation analysis.
- Genome interval comparisons.

**Important:** Genomic coordinates must refer to the same genome assembly and coordinate convention before performing meaningful comparisons.

---

## 13. Working with Annotation Packages

Gene identifiers are often stored in different formats.

Examples include:

- Ensembl gene IDs.
- Entrez Gene IDs.
- Gene symbols.
- RefSeq identifiers.

Annotation packages help connect these identifiers with biological information.

### 13.1 Install a Human Annotation Package

```r
BiocManager::install("org.Hs.eg.db")
```

For mouse:

```r
BiocManager::install("org.Mm.eg.db")
```

### 13.2 Load Human Annotation

```r
library(org.Hs.eg.db)

library(AnnotationDbi)
```

### 13.3 Explore Available Annotation Keys

```r
keytypes(org.Hs.eg.db)
```

### 13.4 Explore Available Columns

```r
columns(org.Hs.eg.db)
```

### 13.5 Convert Gene Symbols to Entrez IDs

```r
gene_symbols <- c(
    "SOX2",
    "MKI67",
    "LAMA3"
)

gene_annotations <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = gene_symbols,
    keytype = "SYMBOL",
    columns = c(
        "SYMBOL",
        "ENTREZID",
        "ENSEMBL"
    )
)

print(gene_annotations)
```

The result may contain missing identifiers or multiple mappings.

Always inspect the mapping results rather than assuming every gene symbol has exactly one corresponding identifier.

### 13.6 Why Annotation Matters

Annotation is important because biological analysis frequently involves comparing datasets and interpreting gene-level results.

For example:

- RNA-seq produces gene or transcript identifiers.
- Pathway analysis may require Entrez IDs or other supported identifiers.
- Genome browsers use genomic coordinates.
- Published datasets may use different annotation versions.

Keep track of the organism, genome assembly and annotation release used in an analysis.

---

## 14. Updating and Managing Packages

Packages receive updates that may include:

- Bug fixes.
- New features.
- Performance improvements.
- Compatibility changes.
- Updated biological annotations.

### 14.1 Update CRAN Packages

```r
update.packages(
    ask = TRUE,
    checkBuilt = TRUE
)
```

### 14.2 Update Bioconductor Packages

```r
BiocManager::install(
    update = TRUE,
    ask = TRUE
)
```

### 14.3 Check for Bioconductor Version Problems

```r
BiocManager::valid()
```

This checks whether installed Bioconductor packages are consistent with the current Bioconductor release.

### 14.4 Remove a Package

```r
remove.packages("package_name")
```

Replace `package_name` with the actual package name.

Do not remove packages simply to solve an installation problem without first understanding the cause.

---

## 15. Reproducibility and Package Version Management

Computational analyses should be reproducible.

The same analysis may produce different results if package versions, software environments or input data change.

### 15.1 Record R Version

```r
R.version.string
```

### 15.2 Record Session Information

```r
sessionInfo()
```

This reports:

- R version.
- Operating system information.
- Loaded packages.
- Package versions.
- Locale information.

### 15.3 Record Package Versions

```r
packageVersion("DESeq2")

packageVersion("ggplot2")

packageVersion("Seurat")
```

Run these commands only for packages that are installed.

### 15.4 Why Record Versions?

Recording software versions helps researchers:

- Reproduce previous analyses.
- Identify package-related changes.
- Troubleshoot differences between environments.
- Document computational methods.
- Share analysis workflows.

### 15.5 Use renv for Project Environments

`renv` helps manage project-specific R package environments.

Install:

```r
install.packages("renv")
```

Load:

```r
library(renv)
```

Initialise a project environment:

```r
renv::init()
```

Save the current package environment:

```r
renv::snapshot()
```

Restore packages from a saved project lockfile:

```r
renv::restore()
```

The `renv.lock` file records package versions used by the project.

This is particularly useful when maintaining long-term bioinformatics projects.

---

## 16. Common Errors and Troubleshooting

### 16.1 Package Not Found

Possible error:

```text
there is no package called 'ggplot2'
```

Solution:

```r
install.packages("ggplot2")

library(ggplot2)
```

### 16.2 Package Installation Fails

Possible causes:

- Network connection problems.
- Missing system dependencies.
- Incompatible R version.
- Package repository problems.
- Insufficient installation permissions.

Read the full installation error before attempting a solution.

### 16.3 Bioconductor Package Is Not Available

Check:

```r
BiocManager::version()

R.version.string
```

Some packages are only available for particular Bioconductor releases or may have been removed from current releases.

Consult the package's Bioconductor page for compatibility information.

### 16.4 Function Not Found

Possible error:

```text
could not find function "some_function"
```

Possible solutions:

Load the relevant package:

```r
library(package_name)
```

Or use the package namespace:

```r
package_name::some_function()
```

### 16.5 Conflicting Functions

When two packages contain functions with the same name, specify the package:

```r
dplyr::filter()
```

### 16.6 Package Requires a Different R Version

Check the package documentation and the supported R version.

Update R or use a compatible package release where appropriate.

Do not assume that installing the latest package version is always the correct solution for an existing project.

---

## 17. Practical Exercise: Explore Bioinformatics Packages

Complete the following exercise to practise package management.

### Step 1: Check Your R Version

```r
R.version.string
```

### Step 2: Install a CRAN Package

```r
install.packages("ggplot2")
```

### Step 3: Load the Package

```r
library(ggplot2)
```

### Step 4: Check Its Version

```r
packageVersion("ggplot2")
```

### Step 5: Install a Bioconductor Package

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("Biostrings")
```

### Step 6: Load the Package

```r
library(Biostrings)
```

### Step 7: Explore Its Documentation

```r
?Biostrings

browseVignettes("Biostrings")
```

### Step 8: Record Session Information

```r
sessionInfo()
```

### Step 9: Check Bioconductor Package Validity

```r
BiocManager::valid()
```

### Step 10: Explore Installed Packages

```r
installed.packages()
```

This exercise introduces the basic process of installing, loading, exploring and documenting bioinformatics packages.

---

## 18. Best Practices

1. Install packages from trusted repositories.
2. Use CRAN for general R packages.
3. Use Bioconductor for specialised bioinformatics packages.
4. Check package documentation before using unfamiliar functions.
5. Record package versions.
6. Avoid installing unnecessary packages.
7. Keep track of package dependencies.
8. Use `package::function()` when function names conflict.
9. Check compatibility between R and Bioconductor versions.
10. Keep project environments reproducible.
11. Read package vignettes for complete workflows.
12. Check the organism and genome assembly used by annotation packages.
13. Do not assume that different packages use identical data structures.
14. Document the software used in research analyses.
15. Test workflows using small datasets before processing large biological datasets.

---

## 19. Key Takeaways

- R packages extend the functionality of base R.
- CRAN distributes general R packages.
- Bioconductor specialises in computational biology and bioinformatics.
- `install.packages()` installs CRAN packages.
- `BiocManager::install()` installs Bioconductor packages.
- `library()` loads packages.
- `package::function()` accesses a function without attaching the package.
- Package documentation and vignettes explain how software works.
- Bioconductor provides specialised biological data structures.
- SummarizedExperiment stores measurements and associated metadata.
- SingleCellExperiment supports single-cell data.
- GenomicRanges represents genomic intervals.
- Annotation packages connect biological identifiers with gene information.
- `sessionInfo()` records software and package information.
- `renv` helps maintain reproducible project environments.

---

## 20. References and Further Reading

1. CRAN: https://cran.r-project.org/
2. Bioconductor: https://bioconductor.org/
3. Bioconductor Installation Guide: https://bioconductor.org/install/
4. Bioconductor Workflows: https://bioconductor.org/help/workflows/
5. Biostrings: https://bioconductor.org/packages/Biostrings/
6. SummarizedExperiment: https://bioconductor.org/packages/SummarizedExperiment/
7. GenomicRanges: https://bioconductor.org/packages/GenomicRanges/
8. DESeq2: https://bioconductor.org/packages/DESeq2/
9. Seurat: https://satijalab.org/seurat/
10. renv: https://rstudio.github.io/renv/
