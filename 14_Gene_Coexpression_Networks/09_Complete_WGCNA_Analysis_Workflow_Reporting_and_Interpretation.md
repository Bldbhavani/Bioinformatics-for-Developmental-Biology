
# Chapter 09 — Complete WGCNA Analysis Workflow, Reporting and Interpretation

## 1. Introduction

Weighted Gene Co-expression Network Analysis (WGCNA) is used to identify groups of genes with similar expression patterns across biological samples.

The previous chapters introduced the individual stages of WGCNA:

1. Preparing RNA-seq expression data.
2. Constructing a weighted co-expression network.
3. Selecting a soft-thresholding power.
4. Calculating adjacency and topological overlap.
5. Detecting gene modules.
6. Relating modules to biological traits.
7. Performing functional enrichment.
8. Identifying candidate hub genes.
9. Validating network findings.

This chapter combines these steps into a complete analysis workflow.

The objective is to understand how the different stages connect and how to organise the analysis so that it can be repeated and reported.

---

## 2. Overview of the Complete WGCNA Workflow

The general workflow is:

```text
RNA-seq count data
        |
        v
Sample metadata
        |
        v
Expression data preparation
        |
        v
Normalisation and transformation
        |
        v
Gene filtering
        |
        v
Sample and gene quality control
        |
        v
Sample clustering
        |
        v
Soft-thresholding power selection
        |
        v
Adjacency matrix calculation
        |
        v
Topological overlap matrix (TOM)
        |
        v
Hierarchical clustering
        |
        v
Gene module detection
        |
        v
Module eigengene calculation
        |
        v
Module-trait relationship analysis
        |
        v
Functional enrichment
        |
        v
Hub gene identification
        |
        v
Network visualisation
        |
        v
Validation and interpretation
        |
        v
Final report
```

Each stage has a specific purpose.

Errors in early stages can affect every downstream result.

---

## 3. Input Data Requirements

WGCNA requires an expression matrix and corresponding sample metadata.

### 3.1 Expression matrix

The expression matrix contains gene expression measurements across samples.

For WGCNA:

- Rows represent samples.
- Columns represent genes.
- Values represent appropriately normalised and transformed expression measurements.

Example:

| Sample | Gene_A | Gene_B | Gene_C |
|---|---:|---:|---:|
| Sample_1 | 8.2 | 5.4 | 7.1 |
| Sample_2 | 9.1 | 5.8 | 6.7 |
| Sample_3 | 7.8 | 4.9 | 8.2 |

These are illustrative values.

### 3.2 Sample metadata

Metadata contains information about each sample.

Example:

| Sample | Condition | Batch | Developmental_stage |
|---|---|---|---|
| Sample_1 | Control | Batch_1 | Stage_A |
| Sample_2 | Control | Batch_1 | Stage_A |
| Sample_3 | Treatment | Batch_2 | Stage_B |

Metadata may contain:

- Experimental condition.
- Treatment status.
- Developmental stage.
- Age.
- Sex.
- Tissue type.
- Batch.
- Biological replicate information.

The sample identifiers must match the expression matrix.

### 3.3 Input file formats

Common formats include:

- CSV.
- TSV.
- RDS.
- DESeq2 objects.
- Normalised expression matrices.

The format is less important than correct gene identifiers, sample identifiers and data orientation.

---

## 4. Prepare the R Environment

Install the required packages if they are not already available.

```r
install.packages(
  c(
    "WGCNA",
    "ggplot2",
    "dplyr",
    "readr",
    "igraph"
  )
)
```

Load the packages:

```r
library(WGCNA)
library(ggplot2)
library(dplyr)
library(readr)
library(igraph)
```

Enable multithreading where supported:

```r
allowWGCNAThreads()
```

The exact threading function and behaviour can vary by WGCNA version. Check the installed package documentation if this command is unavailable.

Check package information:

```r
packageVersion("WGCNA")
```

---

## 5. Load Expression Data and Metadata

Load the prepared expression matrix:

```r
datExpr <- read.csv(
  "data/normalised_expression_matrix.csv",
  row.names = 1,
  check.names = FALSE
)
```

Load metadata:

```r
sample_metadata <- read.csv(
  "data/sample_metadata.csv",
  row.names = 1
)
```

Check dimensions:

```r
dim(datExpr)

dim(sample_metadata)
```

The expression matrix should have samples in rows and genes in columns.

If the original matrix has genes in rows and samples in columns, transpose it:

```r
datExpr <- t(datExpr)
```

Check identifiers:

```r
head(rownames(datExpr))

head(colnames(datExpr))

head(rownames(sample_metadata))
```

Align metadata:

```r
sample_metadata <- sample_metadata[
  rownames(datExpr),
  ,
  drop = FALSE
]
```

Verify alignment:

```r
stopifnot(
  identical(
    rownames(datExpr),
    rownames(sample_metadata)
  )
)
```

Check for duplicate identifiers:

```r
anyDuplicated(rownames(datExpr))

anyDuplicated(colnames(datExpr))
```

Duplicate gene identifiers should be resolved using an explicit and biologically defensible strategy before network construction.

Do not silently combine duplicated genes without checking what they represent.

---

## 6. Prepare the Expression Matrix

WGCNA is commonly performed using normalised, variance-stabilised or otherwise appropriately transformed expression data.

Raw RNA-seq counts should not be used directly for ordinary correlation-based WGCNA.

For example, a DESeq2 variance-stabilising transformation can be used:

```r
library(DESeq2)

dds <- DESeqDataSetFromMatrix(
  countData = raw_counts,
  colData = sample_metadata,
  design = ~ Condition
)

vsd <- vst(
  dds,
  blind = FALSE
)

expression_matrix <- assay(vsd)
```

Transpose the matrix:

```r
datExpr <- t(expression_matrix)
```

This example assumes that:

- `raw_counts` contains raw gene-level integer counts.
- Columns correspond to samples.
- Sample identifiers match metadata.
- The design is appropriate for the experiment.

Include additional covariates in the design when justified and estimable.

Variance stabilisation does not automatically remove batch effects.

### 6.1 Filter low-expression genes

For raw counts, `edgeR::filterByExpr()` can be used before transformation.

```r
library(edgeR)

y <- DGEList(
  counts = raw_counts
)

keep <- filterByExpr(
  y,
  group = sample_metadata$Condition
)

filtered_counts <- raw_counts[
  keep,
  ,
  drop = FALSE
]
```

The grouping or design supplied to `filterByExpr()` should represent the experimental structure.

After filtering, perform the chosen normalisation and transformation.

### 6.2 Select variable genes

Genes with little variation across samples provide limited information for correlation-based network construction.

Calculate variance:

```r
gene_variance <- apply(
  datExpr,
  2,
  var,
  na.rm = TRUE
)
```

Inspect:

```r
summary(gene_variance)
```

Remove genes with zero variance:

```r
datExpr <- datExpr[
  ,
  gene_variance > 0,
  drop = FALSE
]
```

If selecting a subset of highly variable genes, document the selection method and the number retained.

Do not select genes only because they are differentially expressed if the goal is to discover broader co-expression relationships. Such selection can bias the network towards the tested condition.

---

## 7. Check Data Quality

Use WGCNA quality checks:

```r
gsg <- goodSamplesGenes(
  datExpr,
  verbose = 3
)

gsg$allOK
```

If some samples or genes fail:

```r
datExpr <- datExpr[
  gsg$goodSamples,
  gsg$goodGenes,
  drop = FALSE
]
```

Update metadata:

```r
sample_metadata <- sample_metadata[
  rownames(datExpr),
  ,
  drop = FALSE
]
```

Verify:

```r
stopifnot(
  identical(
    rownames(datExpr),
    rownames(sample_metadata)
  )
)
```

### 7.1 Cluster samples

```r
sample_tree <- hclust(
  dist(datExpr),
  method = "average"
)

plot(
  sample_tree,
  main = "Sample Clustering",
  xlab = "",
  sub = ""
)
```

Investigate unusual samples using independent quality metrics.

Do not remove samples based on clustering alone.

---

## 8. Select the Soft-Thresholding Power

The soft-thresholding power determines how correlations are transformed into connection strengths.

Calculate candidate powers:

```r
powers <- c(
  1:10,
  seq(12, 30, by = 2)
)
```

Run:

```r
sft <- pickSoftThreshold(
  datExpr,
  powerVector = powers,
  networkType = "signed",
  verbose = 5
)
```

Inspect:

```r
sft$fitIndices
```

Plot scale-free topology fit:

```r
plot(
  sft$fitIndices[, 1],
  sft$fitIndices[, 2],
  type = "b",
  xlab = "Soft Thresholding Power",
  ylab = "Scale-Free Topology Fit"
)
```

Plot mean connectivity:

```r
plot(
  sft$fitIndices[, 1],
  sft$fitIndices[, 5],
  type = "b",
  xlab = "Soft Thresholding Power",
  ylab = "Mean Connectivity"
)
```

Check column names:

```r
colnames(sft$fitIndices)
```

Choose a power by considering both network fit and connectivity.

Do not treat a particular power as universally correct.

Record the selected value:

```r
softPower <- 8
```

This is an illustrative value. Replace it with the power justified by the actual dataset.

---

## 9. Construct the Co-expression Network

The adjacency matrix represents weighted connections between genes.

For a signed network, negative correlations are treated differently from positive correlations.

Calculate adjacency:

```r
adjacency_matrix <- adjacency(
  datExpr,
  power = softPower,
  type = "signed",
  corFnc = "bicor"
)
```

Check:

```r
dim(adjacency_matrix)
```

The matrix should contain one row and one column for every gene.

**Important:** Check the installed WGCNA version for the supported `corFnc` argument syntax. Use the same correlation settings consistently throughout network construction.

### 9.1 Calculate the topological overlap matrix

```r
TOM <- TOMsimilarity(
  adjacency_matrix,
  TOMType = "signed"
)
```

Check:

```r
dim(TOM)
```

TOM captures both direct connections and shared network neighbours.

For large datasets, a full TOM matrix can require substantial memory. Consider WGCNA's blockwise workflow when a full matrix is impractical.

---

## 10. Detect Gene Modules

Calculate dissimilarity:

```r
dissTOM <- 1 - TOM
```

Perform hierarchical clustering:

```r
gene_tree <- hclust(
  as.dist(dissTOM),
  method = "average"
)
```

Plot:

```r
plot(
  gene_tree,
  main = "Gene Clustering",
  xlab = "",
  sub = "",
  labels = FALSE
)
```

Detect modules:

```r
dynamic_modules <- cutreeDynamic(
  dendro = gene_tree,
  distM = dissTOM,
  deepSplit = 2,
  pamRespectsDendro = FALSE,
  minClusterSize = 30
)
```

The settings are illustrative.

Convert module labels into colours:

```r
module_colors <- labels2colors(
  dynamic_modules
)
```

Visualise:

```r
plotDendroAndColors(
  gene_tree,
  module_colors,
  "Dynamic Tree Cut",
  dendroLabels = FALSE,
  hang = 0.03
)
```

### 10.1 Merge similar modules

Calculate module eigengenes:

```r
ME_list <- moduleEigengenes(
  datExpr,
  colors = module_colors
)

MEs <- orderMEs(
  ME_list$eigengenes
)
```

Merge modules with similar eigengene profiles:

```r
merge_result <- mergeCloseModules(
  datExpr,
  module_colors,
  cutHeight = 0.25,
  verbose = 3
)
```

Extract final assignments:

```r
module_colors <- merge_result$colors

MEs <- orderMEs(
  merge_result$newMEs
)
```

The merge threshold should be justified for the analysis.

The grey category represents genes not assigned to a detected module.

---

## 11. Examine Module Sizes

Create a table:

```r
module_size_table <- as.data.frame(
  table(module_colors)
)

colnames(module_size_table) <- c(
  "Module",
  "Gene_Count"
)
```

Inspect:

```r
module_size_table
```

Plot module sizes:

```r
ggplot(
  module_size_table,
  aes(
    x = reorder(Module, Gene_Count),
    y = Gene_Count
  )
) +
  geom_col() +
  coord_flip() +
  labs(
    title = "WGCNA Module Sizes",
    x = "Module",
    y = "Number of Genes"
  ) +
  theme_minimal()
```

This helps identify large and small modules.

A large module is not automatically more biologically important than a small one.

---

## 12. Analyse Module-Trait Relationships

Calculate module eigengenes:

```r
MEs <- orderMEs(
  moduleEigengenes(
    datExpr,
    colors = module_colors
  )$eigengenes
)
```

Encode a binary condition:

```r
sample_metadata$Treatment_status <- ifelse(
  sample_metadata$Condition == "Treatment",
  1,
  0
)
```

Create a trait matrix:

```r
traitData <- data.frame(
  Treatment_status = sample_metadata$Treatment_status
)

rownames(traitData) <- rownames(sample_metadata)
```

Calculate correlations:

```r
module_trait_cor <- cor(
  MEs,
  traitData,
  use = "pairwise.complete.obs"
)
```

Calculate approximate p-values:

```r
module_trait_pvalue <- corPvalueStudent(
  module_trait_cor,
  nSamples = nrow(datExpr)
)
```

For a simple dataset without missing observations, this uses the same sample count for each correlation.

If different pairs have different numbers of complete observations, calculate pair-specific sample sizes or use an appropriate model.

### 12.1 Visualise module-trait relationships

```r
labeledHeatmap(
  Matrix = module_trait_cor,
  xLabels = colnames(traitData),
  yLabels = rownames(module_trait_cor),
  ySymbols = rownames(module_trait_cor),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = signif(
    module_trait_cor,
    2
  ),
  setStdMargins = FALSE,
  cex.text = 0.7,
  main = "Module-Trait Relationships"
)
```

Apply multiple-testing correction when interpreting multiple module-trait tests.

For example:

```r
module_trait_fdr <- matrix(
  p.adjust(
    as.vector(module_trait_pvalue),
    method = "BH"
  ),
  nrow = nrow(module_trait_pvalue),
  dimnames = dimnames(module_trait_pvalue)
)
```

---

## 13. Select a Biologically Relevant Module

Suppose the turquoise module is associated with the treatment condition.

Select:

```r
selected_module <- "turquoise"
```

Identify genes:

```r
module_genes <- colnames(datExpr)[
  module_colors == selected_module
]
```

Check the number of genes:

```r
length(module_genes)
```

Save the gene list:

```r
write.table(
  module_genes,
  "results/turquoise_module_genes.txt",
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE
)
```

Do not select a module only because it has the strongest correlation.

Consider:

- Statistical evidence.
- Biological relevance.
- Module size.
- Potential confounding.
- Functional enrichment.
- Independent validation.

---

## 14. Perform Functional Enrichment

Functional enrichment helps interpret the biological processes represented by module genes.

Common resources include:

- Gene Ontology.
- KEGG.
- Reactome.

For example, human gene symbols can be converted to Entrez identifiers using `clusterProfiler`.

```r
library(clusterProfiler)
library(org.Hs.eg.db)
```

Convert identifiers:

```r
gene_conversion <- bitr(
  module_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
```

Run GO Biological Process enrichment:

```r
go_results <- enrichGO(
  gene = unique(gene_conversion$ENTREZID),
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)
```

Visualise:

```r
dotplot(
  go_results,
  showCategory = 15
)
```

Use an appropriate background gene universe.

Ideally, the background should represent genes that were eligible for network construction and enrichment, after consistent identifier mapping.

The example uses human annotation. Use the correct organism-specific annotation package for other species.

Functional enrichment identifies overrepresented annotations. It does not demonstrate pathway activation or causal regulation.

---

## 15. Identify Candidate Hub Genes

Calculate module membership:

```r
module_membership <- cor(
  datExpr,
  MEs,
  use = "pairwise.complete.obs"
)
```

Extract the selected module eigengene:

```r
selected_ME <- paste0(
  "ME",
  selected_module
)
```

Check:

```r
selected_ME %in% colnames(MEs)
```

Calculate intramodular connectivity using the adjacency matrix:

```r
intramodular_connectivity <- intramodularConnectivity(
  adjacency_matrix,
  colors = module_colors
)
```

Create a connectivity table:

```r
connectivity_table <- data.frame(
  Gene = colnames(datExpr),
  intramodular_connectivity
)
```

Combine measurements:

```r
hub_candidates <- data.frame(
  Gene = module_genes,
  Module = selected_module,
  kME = module_membership[
    module_genes,
    selected_ME
  ],
  kWithin = connectivity_table$kWithin[
    match(
      module_genes,
      connectivity_table$Gene
    )
  ]
)
```

Rank candidates:

```r
hub_candidates <- hub_candidates[
  order(
    -abs(hub_candidates$kME),
    -hub_candidates$kWithin
  ),
]
```

Inspect:

```r
head(hub_candidates, 20)
```

These are candidate hub genes, not experimentally confirmed regulators.

---

## 16. Visualise the Network

Extract the module adjacency matrix:

```r
module_adjacency <- adjacency_matrix[
  module_genes,
  module_genes
]
```

Remove self-connections:

```r
diag(module_adjacency) <- 0
```

Choose a documented threshold:

```r
edge_threshold <- 0.10
```

The threshold is illustrative and should be assessed against the distribution of connection weights.

Filter weak edges:

```r
edge_matrix <- module_adjacency

edge_matrix[
  edge_matrix < edge_threshold
] <- 0
```

Create an edge list:

```r
edge_indices <- which(
  upper.tri(edge_matrix) &
    edge_matrix > 0,
  arr.ind = TRUE
)

edge_list <- data.frame(
  Gene1 = rownames(edge_matrix)[
    edge_indices[, 1]
  ],
  Gene2 = colnames(edge_matrix)[
    edge_indices[, 2]
  ],
  Weight = edge_matrix[
    edge_indices
  ]
)
```

Create the graph:

```r
library(igraph)

if (nrow(edge_list) > 0) {

  gene_graph <- graph_from_data_frame(
    edge_list,
    directed = FALSE
  )

  plot(
    gene_graph,
    vertex.size = 5,
    vertex.label = NA,
    edge.width = E(gene_graph)$Weight * 3,
    main = paste(
      selected_module,
      "Gene Network"
    )
  )

} else {

  message(
    "No connections passed the selected threshold."
  )

}
```

The graph is a thresholded representation of the weighted network.

Its degree and connectivity depend on the threshold.

---

## 17. Validate the Network

Validation should be considered an important part of the workflow rather than an optional final decoration.

### 17.1 Parameter sensitivity

Repeat selected analyses using reasonable alternative parameters.

Compare:

- Module sizes.
- Module gene membership.
- Module-trait relationships.
- Enriched biological processes.
- Hub gene rankings.

### 17.2 Independent dataset validation

Where possible, use an independent dataset with compatible:

- Tissue.
- Biological stage.
- Experimental conditions.
- Gene identifiers.
- Expression measurements.

Assess module preservation or validate module-associated expression patterns.

### 17.3 Hub gene validation

Candidate genes may be investigated using:

- Independent RNA-seq datasets.
- qRT-PCR.
- Protein-level measurements.
- Immunofluorescence.
- Functional perturbation experiments.

Validation should address the actual biological hypothesis.

---

## 18. Save Analysis Results

Save important objects:

```r
saveRDS(
  datExpr,
  "results/WGCNA_expression_matrix.rds"
)

saveRDS(
  adjacency_matrix,
  "results/WGCNA_adjacency_matrix.rds"
)

saveRDS(
  module_colors,
  "results/WGCNA_module_assignments.rds"
)

saveRDS(
  MEs,
  "results/WGCNA_module_eigengenes.rds"
)

saveRDS(
  module_trait_cor,
  "results/WGCNA_module_trait_correlations.rds"
)

saveRDS(
  hub_candidates,
  "results/WGCNA_hub_candidates.rds"
)
```

Save tables:

```r
write.csv(
  module_size_table,
  "results/WGCNA_module_sizes.csv",
  row.names = FALSE
)

write.csv(
  hub_candidates,
  "results/WGCNA_hub_candidates.csv",
  row.names = FALSE
)

write.csv(
  module_trait_cor,
  "results/WGCNA_module_trait_correlations.csv"
)
```

Save session information:

```r
writeLines(
  capture.output(sessionInfo()),
  "results/WGCNA_sessionInfo.txt"
)
```

For large datasets, avoid saving full adjacency or TOM matrices unless necessary. They can occupy substantial disk space.

---

## 19. Reporting WGCNA Results

A scientific report should explain what was analysed, how the network was constructed and what the findings mean.

### 19.1 Methods section

Include:

- Dataset source.
- Number of biological samples.
- Experimental groups.
- Expression data preparation.
- Normalisation and transformation.
- Gene filtering.
- Outlier assessment.
- Correlation method.
- Network type.
- Soft-thresholding power.
- TOM type.
- Module detection method.
- Minimum module size.
- Module merging threshold.
- Module-trait analysis.
- Multiple-testing correction.
- Functional enrichment method.
- Hub gene prioritisation.
- Validation strategy.
- Software versions.

### 19.2 Results section

Report:

- Number of genes analysed.
- Number of modules identified.
- Number of unassigned genes.
- Module sizes.
- Relevant module-trait relationships.
- Adjusted p-values.
- Enriched biological processes.
- Candidate hub genes.
- Network validation results.

### 19.3 Figure suggestions

| Figure | Suggested content |
|---|---|
| Figure 1 | WGCNA analysis workflow |
| Figure 2 | Sample clustering dendrogram |
| Figure 3 | Soft-thresholding power selection |
| Figure 4 | Gene dendrogram and module colours |
| Figure 5 | Module-trait correlation heatmap |
| Figure 6 | Functional enrichment dot plot |
| Figure 7 | Hub gene connectivity plot |
| Figure 8 | Module-specific gene network |
| Figure 9 | Module preservation results |

Only include figures that answer a clear scientific question.

### 19.4 Example results wording

The following is a writing template, not a claim about an actual analysis:

"Weighted gene co-expression network analysis identified [number] gene modules from [number] genes. The [module name] module showed an association with [biological trait] (correlation = [value], adjusted p-value = [value]). Functional enrichment analysis identified overrepresented terms related to [biological processes]. Genes with high module membership and intramodular connectivity were prioritised as candidate hub genes. The stability of the module was evaluated using [validation method]."

Replace every bracketed item with actual results.

---

## 20. Common Problems in Complete WGCNA Workflows

| Problem | Possible cause | Solution |
|---|---|---|
| Network construction uses excessive memory | Too many genes or full TOM calculation | Use blockwise WGCNA or reduce eligible genes with a justified filtering strategy |
| Too few modules are detected | Module detection settings or gene correlations | Examine the dendrogram, parameters and expression data |
| Most genes are assigned to grey | Weak or insufficiently structured correlations | Investigate data quality, sample size and network settings |
| Module-trait correlations are weak | Limited power, confounding or weak association | Check design and sample size |
| Enrichment returns no significant terms | Small module, identifier problems or unsuitable background | Check mapping, gene universe and annotation |
| Hub genes change between runs | Parameter or sample sensitivity | Compare connectivity rankings and module overlap |
| Network graph is too dense | Too many connections retained | Use a justified display threshold |
| Validation dataset has few common genes | Different annotation or filtering | Harmonise identifiers and report overlap |
| Results are difficult to reproduce | Incomplete parameter records | Save scripts, inputs, package versions and analysis settings |

---

## 21. Important Limitations of WGCNA

WGCNA is useful for identifying gene co-expression patterns, but it has limitations.

### 21.1 Sample size

Correlation estimates can be unstable with small numbers of biological samples.

There is no universal sample-size threshold that guarantees reliable WGCNA results.

Power depends on effect sizes, network structure, noise, biological heterogeneity and study design.

### 21.2 Correlation does not establish causality

Two genes may show correlated expression without directly regulating one another.

A network edge does not establish a physical interaction or regulatory direction.

### 21.3 Confounding factors

Batch effects, tissue composition, developmental stage and other covariates can influence expression correlations.

The biological interpretation should account for these factors.

### 21.4 Bulk tissue composition

In bulk RNA-seq, co-expression may reflect changes in cell-type proportions rather than regulation within individual cells.

For example, genes expressed in the same cell population may appear correlated because the abundance of that population changes between samples.

### 21.5 Module stability

Modules can change depending on gene selection, sample composition and network parameters.

Independent validation is important where possible.

### 21.6 Functional interpretation

Enrichment results depend on annotation databases and the selected background gene universe.

They should be treated as biological clues rather than proof of pathway activation.

---

## 22. Best Practices

1. Start with a well-characterised expression dataset.
2. Use an appropriate normalisation and transformation method.
3. Keep samples in rows and genes in columns.
4. Align metadata using sample identifiers.
5. Investigate outliers before removing them.
6. Document gene filtering.
7. Justify the soft-thresholding power.
8. Keep correlation and network settings consistent.
9. Inspect module sizes and eigengene patterns.
10. Correct for multiple testing in module-trait analysis.
11. Use an appropriate gene universe for enrichment.
12. Prioritise hub genes using multiple measurements.
13. Validate important findings independently.
14. Save intermediate objects and final results.
15. Report all important parameters.
16. Interpret co-expression as association, not causation.

---

## 23. Complete Workflow Checklist

### Input preparation

- [ ] Expression matrix loaded.
- [ ] Sample metadata loaded.
- [ ] Sample identifiers aligned.
- [ ] Gene identifiers checked.
- [ ] Expression values transformed appropriately.
- [ ] Low-expression genes filtered.
- [ ] Zero-variance genes checked.

### Network construction

- [ ] Sample quality assessed.
- [ ] Soft-thresholding power examined.
- [ ] Network type selected.
- [ ] Adjacency calculated.
- [ ] TOM calculated or generated using a blockwise workflow.
- [ ] Gene modules detected.
- [ ] Similar modules evaluated for merging.

### Biological interpretation

- [ ] Module eigengenes calculated.
- [ ] Module-trait relationships assessed.
- [ ] Multiple testing considered.
- [ ] Relevant modules selected.
- [ ] Functional enrichment performed.
- [ ] Candidate hub genes prioritised.

### Validation and reporting

- [ ] Parameter sensitivity considered.
- [ ] Independent validation considered.
- [ ] Module preservation assessed when suitable data are available.
- [ ] Important candidate genes investigated.
- [ ] Figures and tables saved.
- [ ] Software versions recorded.
- [ ] Analysis parameters documented.
- [ ] Limitations reported.

---

## 24. Chapter Summary

This chapter brought together the complete WGCNA workflow.

The major stages are:

1. Expression data preparation.
2. Quality control.
3. Soft-thresholding power selection.
4. Network construction.
5. TOM calculation.
6. Gene module detection.
7. Module-trait analysis.
8. Functional enrichment.
9. Hub gene identification.
10. Network visualisation.
11. Validation.
12. Scientific reporting and reproducibility.

The main objective of WGCNA is to identify groups of genes with coordinated expression patterns and explore their relationships with biological traits.

A complete analysis should combine statistical network construction, biological interpretation, validation and transparent reporting.

---

## 25. References and Documentation

### Software documentation

- WGCNA:
  https://cran.r-project.org/package=WGCNA

- WGCNA tutorials:
  https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/

- DESeq2:
  https://bioconductor.org/packages/DESeq2/

- edgeR:
  https://bioconductor.org/packages/edgeR/

- clusterProfiler:
  https://bioconductor.org/packages/clusterProfiler/

- igraph:
  https://r.igraph.org/

### Important publications

- Zhang B, Horvath S. (2005). A general framework for weighted gene co-expression network analysis. *Statistical Applications in Genetics and Molecular Biology*, 4(1).
  https://doi.org/10.2202/1544-6115.1128

- Langfelder P, Horvath S. (2008). WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics*, 9, 559.
  https://doi.org/10.1186/1471-2105-9-559

- Langfelder P, Luo R, Oldham MC, Horvath S. (2011). Is my network module preserved and reproducible? *PLoS Computational Biology*, 7(1), e1001057.
  https://doi.org/10.1371/journal.pcbi.1001057
