
# Chapter 01 — Introduction to Gene Co-expression Network Analysis

## 1. Introduction

Gene co-expression network analysis is a computational approach used to identify genes that show similar expression patterns across multiple biological samples.

Genes with correlated expression patterns may participate in related biological processes, respond to similar regulatory signals or belong to the same cellular programme.

Instead of analysing each gene independently, co-expression analysis examines relationships between genes across a dataset.

It can help identify:

- Groups of genes with similar expression patterns.
- Gene modules associated with biological conditions.
- Candidate hub genes.
- Potential regulatory relationships.
- Molecular pathways associated with development, disease or treatment responses.

One widely used approach is **Weighted Gene Co-expression Network Analysis (WGCNA)**.

WGCNA constructs gene networks using correlations between gene-expression profiles and identifies groups of highly interconnected genes called modules.

---

## 2. What Is Gene Co-expression?

Gene co-expression occurs when two or more genes show similar expression patterns across a collection of samples.

Consider three genes measured across four samples:

| Sample | Gene A | Gene B | Gene C |
|---|---:|---:|---:|
| Sample 1 | 5 | 6 | 2 |
| Sample 2 | 10 | 11 | 3 |
| Sample 3 | 15 | 16 | 8 |
| Sample 4 | 20 | 21 | 4 |

Gene A and Gene B increase together across the samples.

Their expression profiles are strongly positively correlated.

Gene C does not follow the same pattern as consistently.

This suggests that Gene A and Gene B may belong to a co-expression group.

However, co-expression does not prove that the genes directly regulate one another.

Their expression may be influenced by:

- A shared transcription factor.
- The same signalling pathway.
- A common developmental programme.
- Similar environmental conditions.
- Changes in cell-type composition.

Co-expression identifies statistical relationships that can generate biological hypotheses.

---

## 3. Why Perform Co-expression Network Analysis?

Traditional differential expression analysis identifies genes whose expression differs between conditions.

For example:

- Control versus treatment.
- Healthy versus diseased tissue.
- Early versus late developmental stages.
- Stem cells versus differentiated cells.

However, differential expression does not directly describe how genes behave together.

Co-expression analysis addresses a different question:

**Which genes show coordinated expression patterns across the samples?**

### 3.1 Differential expression versus co-expression

| Feature | Differential expression | Co-expression analysis |
|---|---|---|
| Main objective | Identify genes with different expression between conditions | Identify genes with correlated expression patterns |
| Main comparison | Biological groups | Gene-expression profiles across samples |
| Typical output | Differentially expressed genes | Gene modules and network relationships |
| Common statistical approach | Negative binomial or linear models | Correlation-based network construction |
| Biological interpretation | Condition-associated expression changes | Coordinated gene-expression programmes |
| Common tools | DESeq2, edgeR, limma | WGCNA |

Both methods can complement each other.

For example, differential expression may identify genes altered during embryonic development, while co-expression analysis may reveal groups of genes associated with particular developmental stages.

---

## 4. What Is a Gene Co-expression Network?

A gene co-expression network represents relationships between genes.

In a network:

- Genes are represented as nodes.
- Connections between genes are represented as edges.
- Stronger connections represent stronger relationships.

A simplified network might look like:

```text
       Gene A
       /   \
      /     \
  Gene B---Gene C
      \     /
       \   /
       Gene D

              Gene E
                |
              Gene F
```

Genes A–D form a closely connected group.

Genes E and F form a smaller group.

In a real co-expression network, the relationships are calculated from gene-expression measurements across samples.

### 4.1 Nodes

A node represents an individual gene.

Each gene has an expression profile across the samples.

### 4.2 Edges

An edge represents the relationship between two genes.

For example, if Gene A and Gene B have highly similar expression patterns, they may receive a strong connection.

### 4.3 Edge weights

In a weighted network, connections have numerical values.

These values represent the strength of the relationship between genes.

A stronger connection indicates a stronger expression correlation after network transformation.

Unlike an unweighted network, where connections are simply present or absent, weighted networks retain information about connection strength.

---

## 5. Understanding Gene Expression Correlation

Correlation is used to measure how two genes vary together across samples.

Two common correlation methods are:

1. Pearson correlation.
2. Spearman correlation.

### 5.1 Pearson correlation

Pearson correlation measures the strength and direction of a linear relationship between two variables.

Its correlation coefficient ranges from -1 to +1.

| Correlation | Interpretation |
|---:|---|
| +1 | Perfect positive linear correlation |
| 0 | No linear correlation |
| -1 | Perfect negative linear correlation |

Examples:

- Positive correlation: both genes tend to increase or decrease together.
- Negative correlation: one gene tends to increase when the other decreases.
- Near-zero correlation: no clear linear relationship.

### 5.2 Spearman correlation

Spearman correlation measures the strength of a monotonic relationship using ranked values.

It can identify relationships that are not necessarily linear.

It may be useful when expression measurements contain outliers or do not satisfy assumptions appropriate for Pearson correlation.

### 5.3 Calculate correlation in R

Create an example dataset:

```r
expression_data <- data.frame(
  Gene_A = c(5, 10, 15, 20, 25),
  Gene_B = c(6, 11, 16, 21, 26),
  Gene_C = c(20, 15, 18, 10, 5)
)

expression_data
```

Calculate Pearson correlation:

```r
cor(
  expression_data$Gene_A,
  expression_data$Gene_B,
  method = "pearson"
)
```

Calculate Spearman correlation:

```r
cor(
  expression_data$Gene_A,
  expression_data$Gene_C,
  method = "spearman"
)
```

Calculate a complete correlation matrix:

```r
correlation_matrix <- cor(
  expression_data,
  method = "pearson"
)

correlation_matrix
```

The correlation matrix contains pairwise relationships between all genes in the dataset.

For actual RNA-seq analysis, use an appropriately normalised expression matrix rather than raw sequencing counts.

---

## 6. What Is Weighted Gene Co-expression Network Analysis (WGCNA)?

WGCNA is an R-based framework for constructing and analysing weighted gene co-expression networks.

It identifies groups of genes that have similar expression patterns across samples.

These groups are called **modules**.

WGCNA can also identify genes that are highly connected within a module.

Such genes are often investigated as candidate hub genes.

### 6.1 Main objectives of WGCNA

WGCNA is commonly used to:

1. Identify co-expressed gene modules.
2. Calculate relationships between modules and biological traits.
3. Identify highly connected genes.
4. Prioritise candidate genes for further investigation.
5. Explore relationships between gene-expression programmes and biological conditions.

### 6.2 Why use a weighted network?

A simple network may classify gene relationships as either connected or not connected.

A weighted network retains the strength of the relationship.

For example:

| Gene pair | Correlation | Network interpretation |
|---|---:|---|
| Gene A–Gene B | 0.95 | Strong positive relationship |
| Gene A–Gene C | 0.70 | Moderate positive relationship |
| Gene A–Gene D | 0.15 | Weak positive relationship |
| Gene A–Gene E | -0.85 | Strong negative relationship |

WGCNA transforms correlations into network connection strengths.

The transformation depends on the selected network type and parameters.

---

## 7. What Is a Gene Module?

A module is a group of genes with similar expression patterns across samples.

WGCNA identifies modules by examining network connectivity and clustering genes according to their relationships.

Modules are commonly assigned colour labels.

Examples include:

- Turquoise module.
- Blue module.
- Brown module.
- Yellow module.
- Green module.

These colours are identifiers used to distinguish modules.

They do not represent biological functions.

For example, a turquoise module could contain genes associated with cell proliferation, while a blue module could contain genes associated with extracellular matrix organisation.

The biological function must be investigated using downstream analysis.

### 7.1 Why are modules useful?

Analysing thousands of genes individually can be difficult.

Modules summarise coordinated expression patterns into smaller groups.

For example:

```text
RNA-seq expression matrix
          |
          v
Gene correlation analysis
          |
          v
Network construction
          |
          v
Gene clustering
          |
          v
Co-expression modules
          |
          v
Module-trait analysis
          |
          v
Functional interpretation
```

This approach can help identify biological programmes that are associated with specific conditions.

---

## 8. What Is a Module Eigengene?

A module eigengene is a representative expression profile for a gene module.

It is generally calculated as the first principal component of the standardised expression profiles of genes within that module.

It summarises the major expression pattern shared by the module.

For example, suppose a module contains 100 genes.

Rather than comparing all 100 genes individually with a biological trait, the module eigengene provides a single representative value for each sample.

This simplifies module-level analysis.

### 8.1 Module eigengene interpretation

A module eigengene can be used to:

- Compare module expression patterns across samples.
- Calculate module-trait correlations.
- Identify modules associated with developmental stages.
- Identify modules associated with disease or treatment.

The sign of a principal component is mathematically arbitrary.

Therefore, eigengene direction should be interpreted in relation to the expression profiles and trait coding.

---

## 9. What Is Module-Trait Relationship Analysis?

After identifying modules, WGCNA can examine whether their expression patterns are associated with biological traits.

Traits may include:

- Treatment condition.
- Developmental stage.
- Age.
- Disease status.
- Tissue type.
- Cell differentiation state.
- Clinical measurements.

For example, a developmental dataset may contain samples from:

- Early embryonic stage.
- Intermediate embryonic stage.
- Late embryonic stage.

A module may show increasing expression across developmental stages.

This could indicate that the genes in that module participate in biological processes associated with developmental progression.

### 9.1 Example module-trait correlation table

| Module | Developmental stage correlation | Interpretation |
|---|---:|---|
| Turquoise | 0.82 | Strong positive association |
| Blue | -0.65 | Negative association |
| Brown | 0.10 | Weak association |

These values are illustrative.

They are not experimental results.

### 9.2 Important distinction

A module-trait correlation indicates an association.

It does not prove that the module causes the trait or that every gene in the module has the same biological function.

---

## 10. What Are Hub Genes?

Hub genes are genes with high connectivity within a co-expression network or module.

They have strong relationships with many other genes.

Hub genes can be useful candidates for further investigation because they occupy highly connected positions in the network.

### 10.1 Intramodular connectivity

Intramodular connectivity describes how strongly a gene is connected to other genes within its module.

Genes with high intramodular connectivity are often considered candidate hub genes.

### 10.2 Module membership

Module membership, also called eigengene-based connectivity or kME, measures how strongly a gene's expression pattern is related to its module eigengene.

A high absolute module membership value indicates that a gene closely follows the overall expression pattern of the module.

### 10.3 Gene significance

Gene significance measures the relationship between an individual gene's expression and a biological trait.

A gene may have:

- High module membership.
- High gene significance.
- High intramodular connectivity.

Such genes may be prioritised for further biological investigation.

However, a highly connected gene is not automatically a master regulator or causal driver.

Experimental validation is required to establish its biological role.

---

## 11. Input Data Required for WGCNA

WGCNA is commonly applied to gene-expression matrices generated from bulk RNA-seq or microarray experiments.

### 11.1 Expression matrix

The expression matrix should contain:

- Genes in rows.
- Samples in columns.
- Normalised expression values in the cells.

Example:

| Gene | Sample 1 | Sample 2 | Sample 3 | Sample 4 |
|---|---:|---:|---:|---:|
| Gene_A | 5.2 | 6.1 | 7.0 | 8.2 |
| Gene_B | 4.8 | 5.7 | 6.5 | 7.9 |
| Gene_C | 9.1 | 3.2 | 8.4 | 2.7 |
| Gene_D | 2.1 | 2.5 | 3.0 | 3.8 |

The values are illustrative.

### 11.2 Sample metadata

Metadata describes the biological characteristics of each sample.

Example:

| Sample | Condition | Stage | Batch |
|---|---|---|---|
| Sample_1 | Control | Early | Batch_1 |
| Sample_2 | Control | Early | Batch_2 |
| Sample_3 | Treatment | Late | Batch_1 |
| Sample_4 | Treatment | Late | Batch_2 |

Metadata allows the resulting modules to be compared with biological characteristics.

### 11.3 Recommended expression inputs

For bulk RNA-seq, commonly used inputs include:

- Variance-stabilising transformed counts.
- Regularised log-transformed counts.
- Log-transformed normalised expression values.
- Other appropriately normalised continuous expression measurements.

WGCNA should generally not be performed directly on unnormalised raw RNA-seq counts.

Raw counts are affected by sequencing depth and other technical factors.

### 11.4 Why use transformed expression values?

Transformation helps make expression measurements more suitable for correlation-based analysis.

For example, RNA-seq counts often have a mean-dependent variance.

Variance-stabilising transformations reduce this dependence.

The transformation does not remove all biological or technical confounding.

---

## 12. Sample Size and Experimental Design

WGCNA depends on correlations calculated across samples.

Therefore, the number and diversity of samples are important.

A network built from very few samples may contain unstable correlations.

### 12.1 Biological replication

Samples should represent independent biological observations.

Examples:

- Independent animal samples.
- Independent patient samples.
- Independent biological cultures.
- Independent embryo collections.

Technical replicates should not automatically be treated as independent samples.

### 12.2 Sample-size considerations

WGCNA is generally more reliable when an adequate number of biologically representative samples are available.

The appropriate sample size depends on:

- Number of genes.
- Expected correlation strengths.
- Biological variability.
- Network complexity.
- Number of traits.
- Desired reproducibility.

Small datasets can produce unstable networks.

A commonly used practical recommendation is to aim for at least 15–20 independent samples where possible, with larger datasets generally providing more stable correlation estimates.

This is guidance rather than a universal statistical threshold.

### 12.3 Avoid confounding

Consider a dataset where all control samples were processed in Batch 1 and all treatment samples in Batch 2.

In this situation, condition and batch are completely confounded.

A module associated with treatment may actually reflect batch-related expression differences.

Always inspect:

- Batch distribution.
- Sequencing platform.
- Sample source.
- Tissue composition.
- Biological condition.
- Other relevant covariates.

---

## 13. Bulk RNA-seq and Single-cell Co-expression Analysis

Co-expression analysis can be applied to different types of expression datasets, but the interpretation depends on the data structure.

### 13.1 Bulk RNA-seq

Bulk RNA-seq measures gene expression across a mixture of cells in a sample.

WGCNA is commonly used with bulk RNA-seq expression matrices.

Modules may represent coordinated expression programmes across tissues, samples or conditions.

### 13.2 Single-cell RNA-seq

Single-cell RNA-seq measures expression at the individual-cell level.

However, applying conventional bulk WGCNA directly to thousands of individual cells can create statistical problems.

Cells from the same biological sample are not independent biological replicates.

Cell-level variation can also reflect:

- Dropout.
- Library size.
- Cell-cycle state.
- Cell-type composition.
- Technical noise.

For condition-level network analysis, sample-level pseudobulk expression or other replicate-aware approaches may be more appropriate.

### 13.3 Important distinction

A network built across individual cells may represent cell-state variation.

A network built across biological samples may represent sample-level co-expression patterns.

These are different biological questions and should not be interpreted interchangeably.

---

## 14. Common Applications in Developmental Biology

Gene co-expression analysis is particularly useful for exploring coordinated molecular changes during development.

### 14.1 Embryonic development

Expression profiles from different developmental stages can be used to identify modules associated with:

- Cell proliferation.
- Differentiation.
- Morphogenesis.
- Cell migration.
- Tissue organisation.
- Cell-fate specification.

### 14.2 Stem-cell differentiation

Co-expression modules may identify groups of genes associated with:

- Pluripotency.
- Lineage commitment.
- Differentiation.
- Cell-cycle regulation.
- Metabolic changes.

### 14.3 Implantation and endometrial biology

Co-expression analysis may help investigate gene programmes associated with:

- Endometrial receptivity.
- Stromal cell differentiation.
- Extracellular matrix remodelling.
- Cell adhesion.
- Immune signalling.
- Hormonal responses.

### 14.4 Pregnancy complications

Networks can be constructed using expression profiles from different clinical groups to identify modules associated with particular biological conditions.

However, differences in tissue composition, clinical characteristics and sample collection can influence the resulting networks.

These factors should be evaluated before biological interpretation.

---

## 15. Introduction to the WGCNA R Package

WGCNA is available as an R package.

Official documentation:

https://cran.r-project.org/package=WGCNA

The package provides functions for:

- Network construction.
- Soft-threshold selection.
- Gene clustering.
- Module identification.
- Module merging.
- Module-trait analysis.
- Hub-gene identification.
- Network visualisation.

### 15.1 Install WGCNA

```r
install.packages("WGCNA")
```

Load the package:

```r
library(WGCNA)
```

Check the installed version:

```r
packageVersion("WGCNA")
```

### 15.2 Enable multiple threads

WGCNA can use multiple processing threads for supported operations.

```r
allowWGCNAThreads()
```

The exact threading behaviour depends on the installed package version and operating system.

### 15.3 Check available functions

```r
help(package = "WGCNA")
```

Open documentation for an individual function:

```r
?blockwiseModules
```

---

## 16. Basic R Example: Understanding Co-expression

Before constructing a complete WGCNA network, it is useful to understand the expression matrix and gene correlations.

Create an example expression matrix:

```r
expression_matrix <- matrix(
  c(
    5, 10, 15, 20, 25,
    6, 11, 16, 21, 26,
    20, 15, 18, 10, 5,
    3, 6, 9, 12, 15
  ),
  nrow = 4,
  byrow = TRUE
)

rownames(expression_matrix) <- c(
  "Gene_A",
  "Gene_B",
  "Gene_C",
  "Gene_D"
)

colnames(expression_matrix) <- paste0(
  "Sample_",
  1:5
)

expression_matrix
```

The matrix contains:

- Four genes.
- Five samples.

Genes are stored in rows and samples in columns.

### 16.1 Calculate gene correlations

R's `cor()` function expects variables in columns.

Transpose the matrix so genes become columns:

```r
gene_correlation <- cor(
  t(expression_matrix),
  method = "pearson"
)

gene_correlation
```

### 16.2 Visualise the correlation matrix

```r
heatmap(
  gene_correlation,
  main = "Gene Co-expression Correlation"
)
```

The heatmap provides a visual representation of pairwise gene correlations.

This small example demonstrates correlation only.

It is not sufficient to construct a reliable biological co-expression network.

---

## 17. Limitations of Co-expression Analysis

Co-expression analysis is useful, but it has important limitations.

### 17.1 Correlation does not prove causation

Two genes may be strongly correlated without directly regulating one another.

### 17.2 Shared biological responses

Genes may show similar expression because they respond to the same upstream signal.

### 17.3 Cell-composition effects

In bulk tissue, a change in cell-type proportions can produce apparent gene co-expression.

For example, genes expressed predominantly in stromal cells may increase together when the proportion of stromal cells increases.

This does not necessarily mean that those genes are co-regulated within individual stromal cells.

### 17.4 Small sample sizes

Correlation estimates can be unstable when the number of samples is limited.

### 17.5 Outliers

One unusual sample can substantially affect gene correlations and network structure.

### 17.6 Batch effects

Technical variation can create artificial relationships between genes.

### 17.7 Network instability

Different filtering thresholds, transformations and network parameters can produce different network structures.

Assess network stability and biological reproducibility before interpreting modules.

---

## 18. Best Practices

1. Use appropriately normalised expression data.
2. Check sample quality before network construction.
3. Remove genes with very low expression or little informative variation.
4. Inspect outliers and sample relationships.
5. Record biological and technical covariates.
6. Use sufficient independent biological samples.
7. Choose correlation and network parameters carefully.
8. Avoid interpreting modules based only on their colour labels.
9. Validate module-trait relationships.
10. Distinguish candidate hub genes from experimentally established regulators.
11. Check whether cell composition influences bulk expression patterns.
12. Document software versions and analysis parameters.
13. Where possible, validate findings in an independent dataset.

---

## 19. Key Concepts to Remember

| Term | Meaning |
|---|---|
| Gene co-expression | Similar gene-expression patterns across samples |
| Correlation | Statistical measure of the relationship between expression profiles |
| Node | A gene represented in a network |
| Edge | A connection between two genes |
| Edge weight | Strength of the connection |
| Weighted network | Network that retains connection strengths |
| Module | Group of genes with similar expression patterns |
| Module eigengene | First principal component representing a module's expression pattern |
| Module-trait relationship | Association between a module and a biological trait |
| Hub gene | Highly connected gene within a network or module |
| Module membership | Relationship between a gene and its module eigengene |
| Gene significance | Association between a gene's expression and a trait |
| WGCNA | Weighted Gene Co-expression Network Analysis |

---

## 20. Chapter Summary

Gene co-expression network analysis identifies groups of genes that show coordinated expression patterns across biological samples.

In this chapter, we covered:

1. The concept of gene co-expression.
2. Differences between differential expression and co-expression analysis.
3. Nodes, edges and weighted networks.
4. Pearson and Spearman correlation.
5. WGCNA and its main objectives.
6. Gene modules and module eigengenes.
7. Module-trait relationships.
8. Hub genes and module membership.
9. Expression matrices and sample metadata.
10. Sample-size and experimental-design considerations.
11. Bulk RNA-seq and single-cell co-expression.
12. Applications in developmental and reproductive biology.
13. Introduction to the WGCNA R package.
14. Basic correlation analysis in R.
15. Limitations and best practices.

The key principle is that co-expression analysis identifies coordinated expression patterns, not direct regulatory interactions.

WGCNA provides a framework for organising these relationships into modules and prioritising genes for further biological investigation.

---

## 21. References and Documentation

### Main software

- WGCNA: https://cran.r-project.org/package=WGCNA
- WGCNA documentation: https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/
- R Project: https://www.r-project.org/

### Important publication

- Langfelder P, Horvath S. (2008). WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics*, 9, 559.
  https://doi.org/10.1186/1471-2105-9-559

### Additional reading

- Zhang B, Horvath S. (2005). A general framework for weighted gene co-expression network analysis. *Statistical Applications in Genetics and Molecular Biology*, 4(1).
  https://doi.org/10.2202/1544-6115.1128
