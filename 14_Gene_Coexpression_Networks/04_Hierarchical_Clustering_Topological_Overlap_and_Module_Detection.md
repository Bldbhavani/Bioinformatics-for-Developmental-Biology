
# Chapter 04 — Hierarchical Clustering, Topological Overlap and Gene Module Detection

## 1. Introduction

After constructing a weighted gene co-expression network, the next step is to identify groups of genes that have similar network relationships.

These groups are called **gene co-expression modules**.

WGCNA identifies modules by examining the similarity of genes within the network and grouping closely related genes together.

The main steps are:

1. Calculate topological overlap between genes.
2. Convert topological overlap into a dissimilarity measure.
3. Perform hierarchical clustering.
4. Visualise the gene dendrogram.
5. Identify modules using dynamic tree cutting.
6. Merge modules with similar expression patterns.
7. Assign module colours.
8. Examine the final module assignments.

---

## 2. What Is Gene Clustering?

Gene clustering is the process of grouping genes according to their similarity.

In WGCNA, genes are grouped based on their network relationships.

Genes with similar expression patterns and network neighbourhoods are more likely to be placed in the same module.

For example:

```text
All genes
    |
    v
Network relationships
    |
    v
Topological overlap
    |
    v
Hierarchical clustering
    |
    v
Gene dendrogram
    |
    v
Dynamic tree cutting
    |
    v
Gene co-expression modules
```

The resulting modules represent groups of genes with related expression patterns across samples.

---

## 3. Review Topological Overlap

Topological overlap measures how similar the network neighbourhoods of two genes are.

It considers:

- The direct connection between two genes.
- The number and strength of their shared network connections.

Two genes may have a strong direct connection and also share many neighbouring genes.

Such genes may have high topological overlap.

### 3.1 Why is topological overlap useful?

Correlation alone describes the direct relationship between two genes.

Topological overlap also considers their broader network relationships.

This can help identify groups of genes that occupy similar positions within the network.

### 3.2 Topological overlap matrix

A topological overlap matrix contains the pairwise topological overlap values for all genes.

For example:

| | Gene A | Gene B | Gene C |
|---|---:|---:|---:|
| Gene A | 1.00 | 0.85 | 0.20 |
| Gene B | 0.85 | 1.00 | 0.25 |
| Gene C | 0.20 | 0.25 | 1.00 |

Gene A and Gene B have high topological overlap.

Gene C has lower overlap with both genes.

These values are illustrative.

---

## 4. Convert Topological Overlap into Dissimilarity

Clustering algorithms commonly use a distance or dissimilarity matrix.

WGCNA uses topological overlap dissimilarity.

The calculation is:

\[
D_{ij} = 1 - TOM_{ij}
\]

Where:

- \(D_{ij}\) = topological overlap dissimilarity.
- \(TOM_{ij}\) = topological overlap between genes i and j.

### 4.1 Interpretation

| TOM value | Dissimilarity | Interpretation |
|---:|---:|---|
| 1.00 | 0.00 | Very similar network neighbourhoods |
| 0.80 | 0.20 | High similarity |
| 0.50 | 0.50 | Intermediate similarity |
| 0.20 | 0.80 | Low similarity |
| 0.00 | 1.00 | No topological overlap |

Genes with low dissimilarity are more similar and are more likely to cluster together.

### 4.2 Calculate TOM dissimilarity in R

If the TOM was generated in Chapter 03:

```r
dissTOM <- 1 - TOM
```

Check the matrix:

```r
dim(dissTOM)
```

Inspect a small section:

```r
dissTOM[1:5, 1:5]
```

The dissimilarity matrix should contain values between 0 and 1.

---

## 5. What Is Hierarchical Clustering?

Hierarchical clustering is a method for grouping genes based on their similarity.

In WGCNA, hierarchical clustering is commonly performed using the topological overlap dissimilarity matrix.

The clustering process creates a tree-like structure called a **dendrogram**.

### 5.1 How hierarchical clustering works

The general process is:

1. Each gene initially forms its own cluster.
2. The most similar genes or clusters are joined.
3. The process continues by joining increasingly dissimilar clusters.
4. A hierarchical tree is created.

This tree represents relationships between genes.

### 5.2 What is a dendrogram?

A dendrogram is a tree diagram that represents hierarchical clustering.

In a gene dendrogram:

- Each leaf represents a gene.
- Branches represent relationships between genes.
- Branch height represents dissimilarity at the point where clusters are joined.

Genes that join at lower heights have more similar network neighbourhoods.

### 5.3 Example

```text
                   |
          ----------|----------
          |                   |
       -------             -------
       |     |             |     |
     Gene A Gene B       Gene C Gene D
```

This simplified dendrogram shows two groups:

- Gene A and Gene B.
- Gene C and Gene D.

In a real WGCNA analysis, the dendrogram may contain thousands of genes.

---

## 6. Perform Hierarchical Clustering in R

First, load the network results generated in Chapter 03.

```r
network_data <- readRDS(
  "results/WGCNA_network_construction.rds"
)

datExpr <- network_data$expression

TOM <- network_data$TOM

dissTOM <- network_data$dissTOM
```

Check the dimensions:

```r
dim(datExpr)

dim(TOM)

dim(dissTOM)
```

The TOM and dissimilarity matrices should correspond to the same genes and ordering as the expression matrix.

### 6.1 Perform hierarchical clustering

Use the `hclust()` function:

```r
gene_tree <- hclust(
  as.dist(dissTOM),
  method = "average"
)
```

Arguments:

| Argument | Purpose |
|---|---|
| `as.dist(dissTOM)` | Converts the dissimilarity matrix into a distance object |
| `method = "average"` | Uses average linkage clustering |

Average linkage calculates the average distance between members of two clusters.

### 6.2 Inspect the dendrogram

```r
plot(
  gene_tree,
  main = "Gene Clustering Dendrogram",
  xlab = "",
  sub = "",
  cex = 0.4
)
```

The dendrogram displays the hierarchical relationships between genes.

For a large dataset, individual gene labels are usually omitted because they would make the plot difficult to read.

---

## 7. Understanding the Clustering Method

Different hierarchical clustering methods use different definitions of distance between clusters.

Common methods include:

| Method | Description |
|---|---|
| Single linkage | Uses the shortest distance between clusters |
| Complete linkage | Uses the largest distance between clusters |
| Average linkage | Uses the average distance between clusters |
| Ward's method | Minimises increases in within-cluster variation |

WGCNA commonly uses average linkage clustering on topological overlap dissimilarity.

This allows genes with similar network neighbourhoods to be grouped together.

The clustering method should be documented because it influences the resulting dendrogram.

---

## 8. What Is Dynamic Tree Cutting?

A dendrogram provides a hierarchical structure, but it does not automatically define the final gene modules.

A cutting method is required to identify separate clusters.

WGCNA commonly uses the **dynamicTreeCut** approach.

Dynamic tree cutting identifies clusters by examining the shape and structure of the dendrogram.

It can identify clusters with different sizes and shapes without requiring one fixed dendrogram height for all modules.

### 8.1 Why use dynamic tree cutting?

A simple fixed-height cut divides a dendrogram at one selected height.

However, biological co-expression modules may have different structures and sizes.

Dynamic tree cutting can adapt to the local structure of the dendrogram.

### 8.2 Important parameters

| Parameter | Purpose |
|---|---|
| `deepSplit` | Controls sensitivity when identifying clusters |
| `minClusterSize` | Sets the minimum number of genes allowed in a module |
| `pamRespectsDendro` | Controls how PAM refinement respects the dendrogram |
| `distM` | Supplies the dissimilarity matrix |
| `cutHeight` | Sets the maximum height for the dynamic cut |

The exact behaviour depends on the dynamicTreeCut version and selected method.

---

## 9. Identify Initial Modules Using cutreeDynamic()

The `cutreeDynamic()` function is available through the dynamicTreeCut package.

WGCNA commonly makes this package available as a dependency.

Load the package:

```r
library(dynamicTreeCut)
```

Apply dynamic tree cutting:

```r
dynamic_modules <- cutreeDynamic(
  dendro = gene_tree,
  distM = dissTOM,
  deepSplit = 2,
  pamRespectsDendro = FALSE,
  minClusterSize = 30
)
```

### 9.1 Understanding the parameters

**`dendro`**

The hierarchical clustering tree.

**`distM`**

The topological overlap dissimilarity matrix.

**`deepSplit`**

Controls how sensitively the algorithm identifies clusters.

A larger value generally allows more detailed cluster detection.

**`pamRespectsDendro`**

Controls whether the PAM refinement step must respect the original dendrogram structure.

**`minClusterSize`**

Sets the minimum number of genes required for a module.

The value 30 is an example, not a universal biological threshold.

### 9.2 Inspect the initial modules

```r
table(dynamic_modules)
```

The output shows the number of genes assigned to each cluster.

In the dynamic tree-cut output, label 0 generally represents genes that were not assigned to a module.

Other integer labels represent identified clusters.

These initial numeric labels are not final biological module identities.

---

## 10. Assign Module Colours

WGCNA commonly represents modules using colour labels.

This makes it easier to visualise and compare modules.

Examples include:

- Turquoise.
- Blue.
- Brown.
- Yellow.
- Green.
- Red.

These colours are arbitrary identifiers.

They do not indicate the biological function of a module.

### 10.1 Convert dynamic module labels into colours

Use the `labels2colors()` function:

```r
module_colors <- labels2colors(
  dynamic_modules
)
```

Inspect the colour assignments:

```r
table(module_colors)
```

Create a gene-to-module data frame:

```r
gene_module_assignment <- data.frame(
  Gene = colnames(datExpr),
  Module = module_colors
)
```

Inspect the assignments:

```r
head(gene_module_assignment)
```

This table records the module colour assigned to each gene.

---

## 11. Understand the Grey Module

Genes that cannot be confidently assigned to a detected module are commonly assigned to the grey module.

The grey module represents unassigned genes.

It is not a biologically meaningful co-expression module.

### 11.1 Why are genes assigned to grey?

Possible reasons include:

- Weak network relationships.
- Lack of strong similarity to other genes.
- Insufficient evidence for module assignment.
- Small isolated clusters that do not meet the minimum module size.

### 11.2 Should grey genes be removed?

Grey genes should generally be excluded from module-level biological interpretation.

However, they should not automatically be deleted from the original expression dataset.

They may be useful for future analyses or alternative network parameter settings.

---

## 12. Visualise Initial Module Assignments

The `plotDendroAndColors()` function displays the gene dendrogram alongside module colours.

```r
plotDendroAndColors(
  gene_tree,
  module_colors,
  groupLabels = "Initial Modules",
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05,
  main = "Gene Dendrogram and Initial Module Assignments"
)
```

### 12.1 How to interpret the plot

The dendrogram shows the hierarchical structure of gene relationships.

The colour bar below the dendrogram indicates module assignments.

Genes assigned the same colour belong to the same initial module.

The plot helps examine whether the detected modules correspond to distinct groups in the dendrogram.

---

## 13. Why Merge Similar Modules?

Dynamic tree cutting may identify several modules with highly similar expression patterns.

For example:

- A turquoise module.
- A blue module.
- A brown module.

Some of these modules may have similar expression profiles across samples.

Merging similar modules can produce a more concise network structure.

WGCNA uses module eigengenes to evaluate similarity between modules.

### 13.1 Module eigengene

A module eigengene is the first principal component of the expression matrix for the genes within a module.

It summarises the dominant expression pattern of that module.

For example, a module containing 100 genes can be represented by one eigengene profile across all samples.

This allows module-level comparisons without examining every gene separately.

### 13.2 Why compare module eigengenes?

If two modules have highly similar eigengene profiles, they may represent closely related expression patterns.

They may therefore be candidates for merging.

---

## 14. Calculate Module Eigengenes

Use the `moduleEigengenes()` function.

```r
ME_list <- moduleEigengenes(
  datExpr,
  colors = module_colors
)
```

Extract the eigengene matrix:

```r
MEs <- ME_list$eigengenes
```

Inspect the matrix:

```r
head(MEs)
```

Each row represents a sample.

Each column represents a module eigengene.

### 14.1 Calculate eigengene correlations

```r
ME_cor <- cor(
  MEs,
  use = "pairwise.complete.obs"
)
```

Inspect the matrix:

```r
ME_cor
```

High positive correlations between module eigengenes indicate similar expression patterns.

---

## 15. Calculate Module Eigengene Dissimilarity

Module eigengene dissimilarity can be calculated as:

\[
D_{ME} = 1 - cor(ME_i, ME_j)
\]

Where:

- \(D_{ME}\) = module eigengene dissimilarity.
- \(cor(ME_i, ME_j)\) = correlation between two module eigengenes.

For example:

| Eigengene correlation | Dissimilarity |
|---:|---:|
| 0.95 | 0.05 |
| 0.90 | 0.10 |
| 0.75 | 0.25 |
| 0.50 | 0.50 |
| 0.00 | 1.00 |

A low dissimilarity indicates that the module eigengenes are highly correlated.

---

## 16. Merge Similar Modules Using mergeCloseModules()

WGCNA provides the `mergeCloseModules()` function.

This function merges modules with sufficiently similar eigengene profiles.

### 16.1 Run module merging

```r
merge_result <- mergeCloseModules(
  datExpr,
  module_colors,
  cutHeight = 0.25,
  verbose = 3
)
```

### 16.2 Understand cutHeight

The `cutHeight` parameter controls the eigengene dissimilarity threshold for merging.

For example:

```r
cutHeight = 0.25
```

means that modules with sufficiently low eigengene dissimilarity may be merged at the selected threshold.

A smaller cut height is more conservative.

A larger cut height can merge more modules.

The value 0.25 is an example, not a universal standard.

### 16.3 Extract merged module colours

```r
merged_colors <- merge_result$colors
```

Extract the updated module eigengenes:

```r
merged_MEs <- merge_result$newMEs
```

Inspect the final module sizes:

```r
table(merged_colors)
```

### 16.4 Why compare initial and merged modules?

Module merging can reduce redundancy.

However, excessive merging can combine biologically distinct expression patterns.

Compare the initial and merged module assignments before deciding whether the merging threshold is appropriate.

---

## 17. Visualise Module Merging

Plot the original module assignments and the merged modules.

```r
plotDendroAndColors(
  gene_tree,
  cbind(
    module_colors,
    merged_colors
  ),
  groupLabels = c(
    "Initial Modules",
    "Merged Modules"
  ),
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05,
  main = "Comparison of Initial and Merged Modules"
)
```

This plot helps show how module assignments changed after merging.

---

## 18. Compare Module Sizes Before and After Merging

Calculate initial module sizes:

```r
initial_module_sizes <- sort(
  table(module_colors),
  decreasing = TRUE
)

initial_module_sizes
```

Calculate merged module sizes:

```r
merged_module_sizes <- sort(
  table(merged_colors),
  decreasing = TRUE
)

merged_module_sizes
```

Compare the number of modules:

```r
length(
  unique(module_colors)
)

length(
  unique(merged_colors)
)
```

Remember that grey represents unassigned genes and should be considered separately when reporting the number of biological modules.

---

## 19. Create the Final Gene-to-Module Table

After merging, create a table containing the final module assignment for each gene.

```r
final_gene_modules <- data.frame(
  Gene = colnames(datExpr),
  Module = merged_colors
)
```

Inspect the table:

```r
head(final_gene_modules)
```

Save the module assignments:

```r
write.csv(
  final_gene_modules,
  "results/final_gene_module_assignments.csv",
  row.names = FALSE
)
```

Save the final module eigengenes:

```r
write.csv(
  merged_MEs,
  "results/final_module_eigengenes.csv"
)
```

These files will be useful for downstream module-trait analysis.

---

## 20. Complete Module Detection Workflow

The following script combines hierarchical clustering, dynamic tree cutting and module merging.

It assumes that a full TOM and dissimilarity matrix have already been calculated and saved in Chapter 03.

```r
# ==========================================
# WGCNA Module Detection
# ==========================================

# 1. Load packages

library(WGCNA)
library(dynamicTreeCut)

options(stringsAsFactors = FALSE)

# 2. Load network results

network_data <- readRDS(
  "results/WGCNA_network_construction.rds"
)

datExpr <- network_data$expression

TOM <- network_data$TOM

dissTOM <- network_data$dissTOM

# 3. Perform hierarchical clustering

gene_tree <- hclust(
  as.dist(dissTOM),
  method = "average"
)

# 4. Plot gene dendrogram

png(
  "plots/gene_clustering_dendrogram.png",
  width = 1600,
  height = 1000,
  res = 150
)

plot(
  gene_tree,
  main = "Gene Clustering Dendrogram",
  xlab = "",
  sub = "",
  cex = 0.4
)

dev.off()

# 5. Identify initial modules

dynamic_modules <- cutreeDynamic(
  dendro = gene_tree,
  distM = dissTOM,
  deepSplit = 2,
  pamRespectsDendro = FALSE,
  minClusterSize = 30
)

# 6. Convert labels to colours

module_colors <- labels2colors(
  dynamic_modules
)

# 7. Calculate initial module eigengenes

ME_list <- moduleEigengenes(
  datExpr,
  colors = module_colors
)

MEs <- ME_list$eigengenes

# 8. Merge similar modules

merge_result <- mergeCloseModules(
  datExpr,
  module_colors,
  cutHeight = 0.25,
  verbose = 3
)

# 9. Extract final modules

merged_colors <- merge_result$colors

merged_MEs <- merge_result$newMEs

# 10. Plot initial and merged modules

png(
  "plots/module_merging_dendrogram.png",
  width = 1800,
  height = 1000,
  res = 150
)

plotDendroAndColors(
  gene_tree,
  cbind(
    module_colors,
    merged_colors
  ),
  groupLabels = c(
    "Initial Modules",
    "Merged Modules"
  ),
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05,
  main = "Module Detection and Merging"
)

dev.off()

# 11. Create gene-to-module table

final_gene_modules <- data.frame(
  Gene = colnames(datExpr),
  Module = merged_colors
)

# 12. Save final module assignments

write.csv(
  final_gene_modules,
  "results/final_gene_module_assignments.csv",
  row.names = FALSE
)

# 13. Save module eigengenes

write.csv(
  merged_MEs,
  "results/final_module_eigengenes.csv"
)

# 14. Save module sizes

module_sizes <- table(
  merged_colors
)

write.csv(
  as.data.frame(module_sizes),
  "results/final_module_sizes.csv",
  row.names = FALSE
)

# 15. Save analysis objects

saveRDS(
  list(
    gene_tree = gene_tree,
    initial_modules = module_colors,
    final_modules = merged_colors,
    module_eigengenes = merged_MEs,
    TOM = TOM,
    dissTOM = dissTOM
  ),
  "results/WGCNA_module_detection.rds"
)
```

**Important:** This is a full-matrix teaching workflow. For large datasets, avoid loading a complete TOM matrix if memory is limited. The blockwise approach introduced in a later chapter is more suitable for large-scale analysis.

---

## 21. Understanding Module Detection Parameters

Module detection depends on several parameters.

| Parameter | Role | Effect of changing it |
|---|---|---|
| `deepSplit` | Controls cluster detection sensitivity | Higher values generally identify more detailed clusters |
| `minClusterSize` | Minimum number of genes per module | Higher values prevent smaller modules |
| `pamRespectsDendro` | Controls PAM refinement | Changes how refinement relates to dendrogram structure |
| `cutHeight` | Controls module merging threshold | Higher values can merge more modules |
| `networkType` | Determines how correlations are converted into network connections | Changes the relationships represented in the network |
| `TOMType` | Determines topological overlap calculation | Influences network neighbourhood similarity |

These parameters should be selected carefully and documented.

Different parameter combinations can produce different module structures.

---

## 22. Common Errors and Troubleshooting

| Problem | Possible reason | Solution |
|---|---|---|
| Dendrogram is too large to plot clearly | Too many genes | Disable labels and use a larger plotting device |
| `cutreeDynamic()` reports an error | Incorrect dendrogram or distance matrix | Check matrix dimensions and gene ordering |
| Too many small modules | Cluster detection is too sensitive or minimum size is too small | Review `deepSplit` and `minClusterSize` |
| Very few modules detected | Clustering parameters may be too conservative | Review `deepSplit`, `minClusterSize` and network structure |
| Most genes are assigned to grey | Many genes lack sufficiently strong module relationships | Inspect filtering, network parameters and dataset quality |
| Too many modules merge | Eigengene dissimilarity threshold may be too high | Consider a smaller `cutHeight` |
| No modules merge | Modules may have distinct eigengene profiles or the threshold may be too conservative | Inspect module eigengene correlations |
| Module colours do not match the expected biological pattern | Colour labels are arbitrary | Interpret modules using gene content and functional analysis |
| Module assignment table has incorrect gene names | Gene ordering differs from the expression matrix | Check column names and module vector ordering |

---

## 23. Best Practices

1. Use topological overlap dissimilarity for gene clustering.
2. Check that gene ordering is consistent across the expression, TOM and dissimilarity matrices.
3. Use hierarchical clustering to examine gene relationships.
4. Apply dynamic tree cutting to identify initial modules.
5. Choose minimum module size according to dataset characteristics.
6. Examine module assignments visually.
7. Calculate module eigengenes after initial module identification.
8. Merge modules only when their expression patterns are sufficiently similar.
9. Compare module structures before and after merging.
10. Treat grey genes as unassigned rather than as a biological module.
11. Record clustering and merging parameters.
12. Save the final gene-to-module assignment table.
13. Avoid interpreting module colours as biological functions.

---

## 24. Key Concepts to Remember

| Term | Meaning |
|---|---|
| Hierarchical clustering | Grouping genes according to their similarity |
| Dendrogram | Tree representing hierarchical clustering |
| Topological overlap | Similarity between gene network neighbourhoods |
| TOM dissimilarity | One minus topological overlap |
| Dynamic tree cutting | Method for identifying clusters from a dendrogram |
| `deepSplit` | Parameter controlling cluster detection sensitivity |
| `minClusterSize` | Minimum permitted module size |
| Module colour | Identifier assigned to a gene module |
| Grey module | Group of genes not assigned to a detected biological module |
| Module eigengene | First principal component representing a module |
| Module merging | Combining modules with similar eigengene profiles |
| `cutHeight` | Threshold controlling eigengene-based module merging |

---

## 25. Chapter Summary

This chapter explained how WGCNA identifies gene co-expression modules from a weighted network.

The main topics included:

1. Topological overlap and its role in network clustering.
2. TOM dissimilarity.
3. Hierarchical clustering.
4. Gene dendrograms.
5. Dynamic tree cutting.
6. Initial module identification.
7. Module colour assignment.
8. The grey module.
9. Module eigengenes.
10. Module eigengene similarity.
11. Merging similar modules.
12. Final gene-to-module assignments.
13. Saving module results.
14. Troubleshooting and best practices.

The key principle is that genes are grouped into modules according to their network relationships.

The next stage is to investigate whether these modules are associated with biological characteristics such as developmental stage, treatment condition or disease status.

---

## 26. References and Documentation

### Software documentation

- WGCNA:
  https://cran.r-project.org/package=WGCNA

- Dynamic Tree Cut:
  https://cran.r-project.org/package=dynamicTreeCut

- WGCNA tutorials:
  https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/

### Important publications

- Langfelder P, Horvath S. (2008). WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics*, 9, 559.
  https://doi.org/10.1186/1471-2105-9-559

- Zhang B, Horvath S. (2005). A general framework for weighted gene co-expression network analysis. *Statistical Applications in Genetics and Molecular Biology*, 4(1).
  https://doi.org/10.2202/1544-6115.1128
