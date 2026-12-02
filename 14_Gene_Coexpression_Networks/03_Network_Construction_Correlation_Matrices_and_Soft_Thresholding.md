
# Chapter 03 — Network Construction, Correlation Matrices and Soft-Thresholding

## 1. Introduction

After preparing the RNA-seq expression matrix, the next step in WGCNA is to construct a gene co-expression network.

Network construction involves identifying relationships between genes using their expression patterns across samples.

The main steps are:

1. Calculate pairwise gene-expression correlations.
2. Convert correlations into network connection strengths.
3. Select a soft-thresholding power.
4. Construct an adjacency matrix.
5. Calculate topological overlap.
6. Prepare the network for gene clustering and module identification.

The objective is to transform an expression matrix into a network that represents relationships between genes.

---

## 2. Input Required for Network Construction

WGCNA uses the processed expression matrix generated in Chapter 02.

The matrix must have:

- Rows representing biological samples.
- Columns representing genes.
- Numeric expression values.
- No unexplained missing values.
- No genes with zero variance.

Example:

| Sample | Gene_A | Gene_B | Gene_C | Gene_D |
|---|---:|---:|---:|---:|
| Sample_1 | 5.2 | 6.1 | 3.0 | 8.5 |
| Sample_2 | 6.4 | 7.0 | 4.2 | 7.3 |
| Sample_3 | 7.1 | 8.3 | 5.0 | 6.1 |
| Sample_4 | 8.5 | 9.2 | 6.3 | 5.4 |
| Sample_5 | 9.1 | 10.2 | 7.1 | 4.2 |

These values are illustrative.

Load the processed data:

```r
processed_data <- readRDS(
  "results/processed_WGCNA_data.rds"
)

datExpr <- processed_data$expression

sample_metadata <- processed_data$metadata
```

Check the dimensions:

```r
dim(datExpr)
```

Inspect the matrix:

```r
head(datExpr[, 1:5])
```

Confirm the orientation:

```r
nrow(datExpr)
ncol(datExpr)
```

Remember:

- `nrow(datExpr)` = number of samples.
- `ncol(datExpr)` = number of genes.

---

## 3. What Is a Gene Co-expression Network?

A co-expression network represents relationships between genes.

Each gene is represented as a node.

Connections between genes are represented as edges.

For example:

```text
       Gene A
       /    \
      /      \
  Gene B----Gene C
      \      /
       \    /
       Gene D
```

In this network, Gene A, Gene B, Gene C and Gene D are connected.

The connections represent relationships calculated from their expression profiles.

In WGCNA, these relationships are represented using numerical connection strengths.

### 3.1 Why construct a network?

A network allows us to investigate:

- Which genes have similar expression patterns.
- Which genes are strongly connected.
- Which genes belong to the same network neighbourhood.
- Which genes form highly interconnected groups.
- Which genes may be important within a biological module.

---

## 4. Calculate the Gene Correlation Matrix

The first major step is calculating pairwise correlations between genes.

WGCNA commonly uses Pearson or biweight midcorrelation.

### 4.1 Pearson correlation

Pearson correlation measures the strength and direction of a linear relationship.

The coefficient ranges from -1 to +1.

| Value | Interpretation |
|---:|---|
| +1 | Perfect positive correlation |
| 0 | No linear correlation |
| -1 | Perfect negative correlation |

For example:

- Gene A and Gene B may increase together.
- Gene C may decrease as Gene A increases.
- Gene D may show little relationship with Gene A.

### 4.2 Biweight midcorrelation

Biweight midcorrelation, often abbreviated as bicor, is a robust correlation method.

It reduces the influence of extreme observations.

This can be useful when a dataset contains outliers.

However, robust correlation does not eliminate the need for sample quality control.

The choice between Pearson and bicor should depend on the dataset and the intended analysis.

### 4.3 Calculate Pearson correlation in R

Load WGCNA:

```r
library(WGCNA)
```

Calculate the correlation matrix:

```r
cor_matrix <- cor(
  datExpr,
  use = "pairwise.complete.obs",
  method = "pearson"
)
```

Inspect the matrix:

```r
dim(cor_matrix)
```

Display the first few rows and columns:

```r
cor_matrix[1:5, 1:5]
```

Each entry represents the correlation between two genes.

The diagonal contains values of 1 because each gene is perfectly correlated with itself.

### 4.4 Calculate biweight midcorrelation

```r
bicor_matrix <- bicor(
  datExpr,
  use = "pairwise.complete.obs"
)
```

Inspect the result:

```r
bicor_matrix[1:5, 1:5]
```

For datasets with missing values, investigate why they are present rather than relying on pairwise deletion as a substitute for data quality control.

---

## 5. Visualise the Correlation Matrix

A correlation heatmap helps identify groups of genes with similar expression patterns.

For a small example:

```r
library(pheatmap)

pheatmap(
  cor_matrix[1:30, 1:30],
  main = "Gene Correlation Matrix"
)
```

This displays correlations among the first 30 genes.

For a large dataset, plotting the complete correlation matrix may be computationally expensive and visually difficult to interpret.

A smaller subset or a selected group of genes is often more useful for visual inspection.

### 5.1 Interpreting the heatmap

- Strong positive correlations indicate genes with similar expression patterns.
- Strong negative correlations indicate genes with opposing expression patterns.
- Correlations near zero indicate weak linear relationships.

A heatmap is an exploratory visualisation.

It does not establish direct gene regulation.

---

## 6. From Correlation to Adjacency

A correlation matrix describes the relationships between genes.

However, WGCNA constructs a network using an adjacency matrix.

The adjacency matrix converts correlation coefficients into connection strengths.

This transformation is called **soft-thresholding**.

### 6.1 What is soft-thresholding?

Soft-thresholding raises the absolute correlation values to a selected power.

The selected power is usually represented by the symbol beta (β).

For a signed network:

\[
a_{ij} = \left(\frac{1+r_{ij}}{2}\right)^\beta
\]

For an unsigned network:

\[
a_{ij} = |r_{ij}|^\beta
\]

Where:

- \(a_{ij}\) = adjacency between genes i and j.
- \(r_{ij}\) = correlation between genes i and j.
- \(\beta\) = soft-thresholding power.

The transformation changes the relative strength of gene connections.

### 6.2 Why use a power?

Suppose two gene pairs have correlations of:

- 0.9
- 0.3

If the power is 1, their relative connection strengths remain unchanged.

If the power is increased, weaker correlations are reduced more strongly.

For example, using beta = 6:

\[
0.9^6 = 0.531
\]

\[
0.3^6 = 0.000729
\]

The stronger relationship retains a much larger adjacency value.

This helps emphasise stronger correlations while reducing weaker ones.

### 6.3 Why is it called soft-thresholding?

A hard threshold would classify connections as either present or absent.

For example:

- Correlation above 0.7 = connected.
- Correlation below 0.7 = not connected.

Soft-thresholding instead assigns continuous connection strengths.

This preserves more information about the relationships between genes.

---

## 7. Signed, Unsigned and Signed Hybrid Networks

WGCNA supports different network types.

The network type influences how positive and negative correlations are represented.

### 7.1 Unsigned network

In an unsigned network:

\[
a_{ij} = |r_{ij}|^\beta
\]

Both positive and negative correlations can produce strong connections.

For example:

| Correlation | Interpretation | Network connection |
|---:|---|---|
| +0.9 | Strong positive | Strong |
| -0.9 | Strong negative | Strong |
| +0.1 | Weak positive | Weak |
| -0.1 | Weak negative | Weak |

Unsigned networks group genes that show strongly related expression patterns, regardless of whether they move in the same or opposite directions.

### 7.2 Signed network

In a signed network:

\[
a_{ij} = \left(\frac{1+r_{ij}}{2}\right)^\beta
\]

Strong positive correlations receive high connection strengths.

Negative correlations are progressively reduced.

For example:

| Correlation | Interpretation | Network connection |
|---:|---|---|
| +0.9 | Strong positive | Strong |
| +0.5 | Moderate positive | Intermediate |
| 0 | No correlation | Reduced |
| -0.5 | Negative | Very weak |
| -0.9 | Strong negative | Extremely weak |

This network type emphasises genes with similar expression patterns.

### 7.3 Signed hybrid network

A signed hybrid network treats positive and negative correlations differently.

Positive correlations are transformed into connection strengths.

Negative correlations are assigned zero adjacency.

Conceptually:

\[
a_{ij} =
\begin{cases}
r_{ij}^{\beta}, & r_{ij}>0\\
0, & r_{ij}\leq 0
\end{cases}
\]

### 7.4 Comparison

| Network type | Positive correlations | Negative correlations |
|---|---|---|
| Unsigned | Retained | Retained through absolute values |
| Signed | Emphasised | Strongly reduced |
| Signed hybrid | Retained | Set to zero |

### 7.5 Which network type should be used?

A signed network is commonly chosen when the objective is to group genes with similar expression patterns.

An unsigned network may be useful when strongly correlated genes are of interest regardless of correlation direction.

A signed hybrid network may be appropriate when only positive co-expression relationships should be retained.

The choice should be based on the biological question.

Do not select a network type simply because it produces more modules or a more attractive dendrogram.

---

## 8. What Is Soft-Thresholding Power?

The soft-thresholding power controls how strongly the correlation values are transformed into network connection strengths.

It is one of the most important parameters in WGCNA.

A small beta value retains more moderate correlations.

A larger beta value reduces weaker connections more strongly.

### 8.1 Example

Consider a correlation of 0.8.

Different powers produce:

| Beta | Adjacency: \(0.8^\beta\) |
|---:|---:|
| 1 | 0.8000 |
| 2 | 0.6400 |
| 4 | 0.4096 |
| 6 | 0.2621 |
| 8 | 0.1678 |

Now consider a weaker correlation of 0.3.

| Beta | Adjacency: \(0.3^\beta\) |
|---:|---:|
| 1 | 0.3000 |
| 2 | 0.0900 |
| 4 | 0.0081 |
| 6 | 0.0007 |
| 8 | 0.0001 |

As beta increases, weaker relationships become much smaller relative to stronger relationships.

---

## 9. Why Select an Appropriate Soft-Thresholding Power?

An inappropriate power can affect the network structure.

### 9.1 Power too low

A low power may retain many weak connections.

This can produce a dense network.

### 9.2 Power too high

A very high power may reduce too many connections.

This can produce a sparse network.

### 9.3 Desired network structure

WGCNA commonly uses a scale-free topology criterion to help select a suitable power.

The objective is not to maximise the power.

It is to select a reasonable value that balances network connectivity and approximate scale-free topology.

---

## 10. What Is Scale-Free Topology?

A scale-free network is a network in which the number of connections per node follows an approximate power-law distribution.

In simple terms:

- Many nodes have relatively few connections.
- A small number of nodes have many connections.

These highly connected nodes are often called hubs.

Biological networks are sometimes described as having scale-free-like properties.

However, not every biological network is perfectly scale-free.

The scale-free topology assumption should be treated as a modelling criterion rather than a universal biological law.

### 10.1 Connectivity distribution

The connectivity of a gene is the total strength of its connections to other genes.

In a scale-free-like network, many genes have relatively low connectivity, while a smaller number have high connectivity.

This produces a characteristic distribution.

### 10.2 Scale-free topology fit

WGCNA calculates a scale-free topology fit statistic for different soft-thresholding powers.

This helps assess how closely the network resembles the expected scale-free pattern.

A higher fit statistic generally indicates a closer fit.

However, the fit statistic alone should not determine the final power.

Mean connectivity and biological interpretability should also be considered.

---

## 11. Select the Soft-Thresholding Power Using pickSoftThreshold()

WGCNA provides the function `pickSoftThreshold()` to evaluate candidate powers.

It calculates network properties for different values of beta.

The results help identify a reasonable soft-thresholding power.

### 11.1 Prepare the input matrix

```r
library(WGCNA)

options(stringsAsFactors = FALSE)

datExpr <- as.data.frame(datExpr)
```

Check the matrix:

```r
dim(datExpr)
```

Run a quality check:

```r
gsg <- goodSamplesGenes(
  datExpr,
  verbose = 3
)

if (!gsg$allOK) {
  datExpr <- datExpr[
    gsg$goodSamples,
    gsg$goodGenes
  ]
}
```

### 11.2 Define candidate powers

```r
powers <- c(
  1:10,
  seq(12, 20, by = 2)
)
```

This tests powers from 1 to 10 and then 12, 14, 16, 18 and 20.

The range is an example and can be adjusted.

### 11.3 Run pickSoftThreshold()

```r
sft <- pickSoftThreshold(
  datExpr,
  powerVector = powers,
  networkType = "signed",
  corFnc = "bicor",
  verbose = 5
)
```

The important arguments are:

| Argument | Purpose |
|---|---|
| `datExpr` | Expression matrix |
| `powerVector` | Candidate soft-thresholding powers |
| `networkType` | Network type |
| `corFnc` | Correlation method |
| `verbose` | Amount of progress information |

The correlation method used during power selection should be consistent with the method intended for network construction.

For example, if the analysis uses biweight midcorrelation, use bicor when evaluating candidate powers.

### 11.4 Inspect the results

```r
sft$fitIndices
```

This table contains statistics for the candidate powers.

Important columns include:

- `Power`
- `SFT.R.sq`
- `slope`
- `mean.k`
- `median.k`
- `max.k`

The exact output structure can vary with package versions and settings.

---

## 12. Plot Scale-Free Topology Fit

The first diagnostic plot shows the relationship between soft-thresholding power and scale-free topology fit.

```r
plot(
  sft$fitIndices[, 1],
  -sign(sft$fitIndices[, 3]) *
    sft$fitIndices[, 2],
  xlab = "Soft-thresholding power",
  ylab = "Scale-free topology fit (signed R²)",
  type = "n",
  main = "Scale Independence"
)

text(
  sft$fitIndices[, 1],
  -sign(sft$fitIndices[, 3]) *
    sft$fitIndices[, 2],
  labels = sft$fitIndices[, 1]
)

abline(
  h = 0.80,
  col = "red",
  lty = 2
)
```

### 12.1 Interpret the plot

The horizontal axis represents candidate powers.

The vertical axis represents scale-free topology fit.

As the power increases, the fit may improve and eventually level off.

A commonly used reference is a fit value around 0.80.

However, this is a heuristic rather than a mandatory threshold.

A suitable power should also retain enough network connectivity.

---

## 13. Plot Mean Connectivity

The second diagnostic plot shows how average network connectivity changes with the soft-thresholding power.

```r
plot(
  sft$fitIndices[, 1],
  sft$fitIndices[, 5],
  xlab = "Soft-thresholding power",
  ylab = "Mean connectivity",
  type = "n",
  main = "Mean Connectivity"
)

text(
  sft$fitIndices[, 1],
  sft$fitIndices[, 5],
  labels = sft$fitIndices[, 1]
)
```

### 13.1 Interpret the plot

Mean connectivity generally decreases as beta increases.

This happens because weaker gene relationships are reduced more strongly.

When selecting a power, consider both:

- Scale-free topology fit.
- Mean connectivity.

Do not automatically select the first power that reaches the reference fit value if the resulting network becomes excessively sparse.

---

## 14. Choose the Final Soft-Thresholding Power

The final power should be selected by examining the diagnostic plots and the overall network behaviour.

For example, a hypothetical analysis may show:

| Power | Scale-free fit | Mean connectivity |
|---:|---:|---:|
| 4 | 0.55 | 45 |
| 6 | 0.72 | 24 |
| 8 | 0.81 | 13 |
| 10 | 0.86 | 7 |
| 12 | 0.89 | 3 |

These numbers are illustrative only.

They are not actual WGCNA results.

A power of 8 might be considered a candidate because the fit is reasonably high while mean connectivity remains higher than at powers 10 and 12.

The final choice should be based on the actual dataset and the biological question.

### 14.1 Record the selected power

For example:

```r
softPower <- 8
```

Do not copy this value automatically.

Replace it with the value selected from your own `pickSoftThreshold()` results.

### 14.2 Save the power-selection results

```r
write.csv(
  sft$fitIndices,
  "results/soft_threshold_power_results.csv",
  row.names = FALSE
)
```

This makes the parameter-selection process reproducible.

---

## 15. Construct the Adjacency Matrix

After selecting the soft-thresholding power, calculate the adjacency matrix.

The adjacency matrix contains the connection strength between every pair of genes.

### 15.1 Using adjacency()

For a signed network using biweight midcorrelation:

```r
adjacency_matrix <- adjacency(
  datExpr,
  power = softPower,
  type = "signed",
  corFnc = "bicor"
)
```

Inspect the matrix:

```r
dim(adjacency_matrix)
```

View a small section:

```r
adjacency_matrix[1:5, 1:5]
```

The matrix contains values representing connection strengths.

For a signed network, stronger positive correlations produce higher adjacency values.

Negative correlations are strongly reduced.

### 15.2 What does the adjacency matrix represent?

For a network containing 1,000 genes, the adjacency matrix contains 1,000 rows and 1,000 columns.

Each entry represents a relationship between two genes.

The diagonal represents each gene's relationship with itself.

Self-connections are generally not used as meaningful biological edges.

### 15.3 Why can adjacency matrices be large?

The number of matrix entries increases approximately with the square of the number of genes.

For example:

| Number of genes | Number of matrix entries |
|---:|---:|
| 1,000 | 1 million |
| 5,000 | 25 million |
| 10,000 | 100 million |
| 20,000 | 400 million |

A full adjacency matrix can require substantial memory.

For large datasets, WGCNA provides blockwise approaches that avoid constructing one enormous full network matrix.

---

## 16. Calculate Gene Connectivity

Connectivity describes how strongly a gene is connected to other genes.

For a weighted network, connectivity is calculated from the adjacency values.

### 16.1 Calculate connectivity using WGCNA

```r
gene_connectivity <- softConnectivity(
  datExpr,
  power = softPower,
  type = "signed",
  corFnc = "bicor"
)
```

Inspect the first values:

```r
head(gene_connectivity)
```

Create a data frame:

```r
connectivity_df <- data.frame(
  Gene = names(gene_connectivity),
  Connectivity = as.numeric(gene_connectivity)
)
```

Sort genes by connectivity:

```r
connectivity_df <- connectivity_df[
  order(
    connectivity_df$Connectivity,
    decreasing = TRUE
  ),
]
```

Display the most connected genes:

```r
head(connectivity_df, 10)
```

These genes are candidate highly connected genes.

At this stage, module membership has not yet been calculated because the modules have not yet been identified.

Therefore, do not call these genes confirmed intramodular hub genes.

---

## 17. What Is Topological Overlap?

Topological overlap measures how similar the network neighbourhoods of two genes are.

It considers:

1. The direct connection between two genes.
2. Their shared connections with other genes.

Two genes may have a strong direct correlation.

However, they may also be connected to many of the same genes.

Topological overlap captures this shared network neighbourhood.

### 17.1 Why use topological overlap?

Genes that share similar network neighbourhoods are often more likely to belong to the same biological module.

Topological overlap can help identify groups of genes with similar connectivity patterns.

### 17.2 Adjacency versus topological overlap

| Feature | Adjacency | Topological overlap |
|---|---|---|
| Main information | Direct gene connection | Direct connection and shared neighbours |
| Input | Gene correlations | Adjacency network |
| Purpose | Describe pairwise network strength | Describe similarity of network neighbourhoods |
| Used for | Network construction | Network clustering and module identification |

### 17.3 Calculate topological overlap

For a small or moderate network:

```r
TOM <- TOMsimilarity(
  adjacency_matrix,
  TOMType = "signed"
)
```

Inspect the dimensions:

```r
dim(TOM)
```

Calculate topological overlap dissimilarity:

```r
dissTOM <- 1 - TOM
```

The dissimilarity matrix is used in the next stage of network clustering.

### 17.4 Important computational consideration

A full TOM matrix can be very large.

Avoid calculating it for an unnecessarily large number of genes when memory is limited.

For larger datasets, `blockwiseModules()` can perform network construction and module detection using blocks of genes.

---

## 18. Visualise Topological Overlap

A TOM heatmap can help visualise groups of genes with similar network neighbourhoods.

For a small network:

```r
TOM_small <- TOM[
  1:50,
  1:50
]

dissTOM_small <- 1 - TOM_small

heatmap(
  dissTOM_small,
  main = "Topological Overlap Dissimilarity"
)
```

In real analysis, genes are generally reordered according to hierarchical clustering before interpreting the heatmap.

The next chapter will cover gene clustering and module identification.

---

## 19. Complete Network Construction Workflow

The following script summarises the main steps.

It assumes that the processed WGCNA expression matrix from Chapter 02 is available.

```r
# ==========================================
# WGCNA Network Construction
# ==========================================

# 1. Load package

library(WGCNA)

options(stringsAsFactors = FALSE)

# 2. Load prepared expression data

processed_data <- readRDS(
  "results/processed_WGCNA_data.rds"
)

datExpr <- processed_data$expression

# 3. Check data

stopifnot(
  is.matrix(datExpr) || is.data.frame(datExpr),
  all(is.finite(as.matrix(datExpr)))
)

# 4. Check gene and sample quality

gsg <- goodSamplesGenes(
  datExpr,
  verbose = 3
)

if (!gsg$allOK) {
  datExpr <- datExpr[
    gsg$goodSamples,
    gsg$goodGenes
  ]
}

# 5. Evaluate candidate soft powers

powers <- c(
  1:10,
  seq(12, 20, by = 2)
)

sft <- pickSoftThreshold(
  datExpr,
  powerVector = powers,
  networkType = "signed",
  corFnc = "bicor",
  verbose = 5
)

# 6. Save power-selection results

write.csv(
  sft$fitIndices,
  "results/soft_threshold_power_results.csv",
  row.names = FALSE
)

# 7. Select power after inspecting diagnostic plots

softPower <- 8

# Replace 8 with the value selected
# from the actual diagnostic plots.

# 8. Construct adjacency matrix

adjacency_matrix <- adjacency(
  datExpr,
  power = softPower,
  type = "signed",
  corFnc = "bicor"
)

# 9. Calculate connectivity

gene_connectivity <- softConnectivity(
  datExpr,
  power = softPower,
  type = "signed",
  corFnc = "bicor"
)

# 10. Calculate topological overlap

TOM <- TOMsimilarity(
  adjacency_matrix,
  TOMType = "signed"
)

# 11. Calculate TOM dissimilarity

dissTOM <- 1 - TOM

# 12. Save results

saveRDS(
  list(
    expression = datExpr,
    softPower = softPower,
    softThresholdResults = sft,
    adjacency = adjacency_matrix,
    connectivity = gene_connectivity,
    TOM = TOM,
    dissTOM = dissTOM
  ),
  "results/WGCNA_network_construction.rds"
)
```

**Important:** The example uses a full adjacency and TOM matrix. For large gene sets, use the blockwise network construction workflow introduced in later chapters rather than attempting to allocate these full matrices in memory.

The illustrative `softPower <- 8` must be replaced with a value selected from the actual diagnostic results.

---

## 20. Common Errors and Troubleshooting

| Problem | Possible reason | Solution |
|---|---|---|
| `pickSoftThreshold()` reports an invalid input | Incorrect matrix orientation or data type | Check that samples are rows and genes are columns |
| Correlation matrix contains missing values | Missing expression measurements or constant genes | Investigate missing values and remove zero-variance genes |
| Scale-free fit remains low | Dataset may not show a strong scale-free pattern | Inspect sample size, expression filtering and candidate powers |
| Mean connectivity becomes very low | Soft-thresholding power may be too high | Evaluate a lower power |
| Adjacency matrix uses too much memory | Too many genes for full matrix construction | Use blockwise analysis |
| TOM calculation is slow | Network is too large | Reduce the gene set using a justified strategy or use `blockwiseModules()` |
| Signed and unsigned results differ | Negative correlations are treated differently | Select the network type based on the biological question |
| Outliers influence correlation | Unusual samples or technical variation | Reassess sample quality |
| Power-selection plots are difficult to interpret | Fit and connectivity have not been considered together | Examine both diagnostic plots |

---

## 21. Best Practices

1. Confirm the expression matrix orientation before network construction.
2. Use an appropriate correlation method.
3. Select signed, unsigned or signed hybrid networks according to the biological objective.
4. Evaluate several candidate soft-thresholding powers.
5. Consider both scale-free topology fit and mean connectivity.
6. Do not select a power solely because it reaches a particular fit threshold.
7. Record the selected power and the reasoning behind it.
8. Avoid building full adjacency and TOM matrices for unnecessarily large datasets.
9. Check whether the resulting network retains sufficient connectivity.
10. Use the same correlation and network settings consistently throughout the workflow.
11. Investigate outliers and batch effects before interpreting network structure.
12. Document all parameters and software versions.

---

## 22. Key Concepts to Remember

| Term | Meaning |
|---|---|
| Correlation matrix | Matrix of pairwise gene-expression correlations |
| Adjacency matrix | Matrix of weighted gene-to-gene connections |
| Soft-thresholding | Transformation of correlations into network connection strengths |
| Beta (β) | Soft-thresholding power |
| Unsigned network | Network retaining strong positive and negative correlations |
| Signed network | Network emphasising positive correlations |
| Signed hybrid network | Network retaining positive correlations and setting negative connections to zero |
| Scale-free topology | Network structure with many low-connectivity nodes and fewer highly connected nodes |
| Mean connectivity | Average network connection strength |
| Gene connectivity | Total connection strength of a gene |
| Topological overlap | Similarity of two genes' network neighbourhoods |
| TOM | Topological overlap matrix |
| TOM dissimilarity | One minus the topological overlap value |

---

## 23. Chapter Summary

In this chapter, we learned how to convert a prepared RNA-seq expression matrix into a weighted gene co-expression network.

The main topics included:

1. Calculating gene-expression correlations.
2. Understanding Pearson and biweight midcorrelation.
3. Converting correlations into adjacency values.
4. Understanding soft-thresholding.
5. Comparing signed, unsigned and signed hybrid networks.
6. Understanding scale-free topology.
7. Selecting a soft-thresholding power using `pickSoftThreshold()`.
8. Evaluating scale-free topology fit and mean connectivity.
9. Constructing an adjacency matrix.
10. Calculating gene connectivity.
11. Understanding topological overlap.
12. Calculating TOM and TOM dissimilarity.
13. Saving network construction results.
14. Troubleshooting common problems.

The key principle is that soft-thresholding converts gene correlations into weighted network connections.

These connections form the basis for identifying co-expression modules in the next stage.

---

## 24. References and Documentation

### WGCNA documentation

- WGCNA package:
  https://cran.r-project.org/package=WGCNA

- Official WGCNA tutorials:
  https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/

- WGCNA function documentation:
  https://rdrr.io/cran/WGCNA/

### Important publications

- Langfelder P, Horvath S. (2008). WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics*, 9, 559.
  https://doi.org/10.1186/1471-2105-9-559

- Zhang B, Horvath S. (2005). A general framework for weighted gene co-expression network analysis. *Statistical Applications in Genetics and Molecular Biology*, 4(1).
  https://doi.org/10.2202/1544-6115.1128
