
# Chapter 10 — Practical WGCNA Exercises and Developmental Biology Case Studies

## 1. Introduction

The previous chapters introduced the theory and practical workflow of Weighted Gene Co-expression Network Analysis (WGCNA).

This chapter provides practical exercises to consolidate those concepts.

The exercises cover:

1. Preparing an expression matrix.
2. Checking sample and gene quality.
3. Selecting a soft-thresholding power.
4. Constructing a co-expression network.
5. Detecting gene modules.
6. Identifying module-trait relationships.
7. Performing functional enrichment.
8. Identifying candidate hub genes.
9. Visualising gene networks.
10. Interpreting developmental biology case studies.

The examples use illustrative datasets and generic gene identifiers.

No biological findings or statistical results are assumed in advance. The purpose is to practise the workflow and learn how to interpret actual outputs.

---

## 2. Practical Exercise 1 — Prepare an Expression Matrix

### Objective

Understand the structure of an expression matrix required for WGCNA.

### Background

WGCNA uses expression measurements across multiple samples to calculate gene-gene correlations.

The expected orientation is:

- Rows: samples.
- Columns: genes.
- Values: normalised and transformed expression measurements.

### Step 1: Create a small example dataset

```r
set.seed(123)

expression_matrix <- matrix(
  rnorm(20 * 100, mean = 5, sd = 1),
  nrow = 20,
  ncol = 100
)

rownames(expression_matrix) <- paste0(
  "Sample_",
  1:20
)

colnames(expression_matrix) <- paste0(
  "Gene_",
  1:100
)
```

This creates:

- 20 samples.
- 100 genes.

The values are simulated for practice. They are not real RNA-seq measurements.

Convert to a data frame:

```r
expression_data <- as.data.frame(
  expression_matrix
)
```

Inspect:

```r
dim(expression_data)

head(expression_data)
```

### Step 2: Check matrix orientation

```r
nrow(expression_data)

ncol(expression_data)
```

Expected interpretation:

- Number of rows = number of samples.
- Number of columns = number of genes.

### Step 3: Create sample metadata

```r
sample_metadata <- data.frame(
  Sample = rownames(expression_data),
  Condition = rep(
    c("Control", "Treatment"),
    each = 10
  )
)

rownames(sample_metadata) <- sample_metadata$Sample
```

Inspect:

```r
head(sample_metadata)

table(sample_metadata$Condition)
```

### Step 4: Verify sample alignment

```r
stopifnot(
  identical(
    rownames(expression_data),
    rownames(sample_metadata)
  )
)
```

### Exercise questions

1. Why does WGCNA require samples in rows and genes in columns?
2. What happens if sample order does not match metadata?
3. Why should raw RNA-seq counts not be used directly for ordinary correlation-based WGCNA?
4. What is the difference between a count matrix and a transformed expression matrix?

---

## 3. Practical Exercise 2 — Introduce Co-expression Patterns

### Objective

Understand how correlated genes can form groups with similar expression patterns.

### Step 1: Create correlated gene groups

```r
set.seed(123)

n_samples <- 30

pattern_1 <- rnorm(
  n_samples,
  mean = 0,
  sd = 1
)

pattern_2 <- rnorm(
  n_samples,
  mean = 0,
  sd = 1
)
```

Generate genes that follow these patterns:

```r
gene_1 <- pattern_1 + rnorm(n_samples, sd = 0.2)

gene_2 <- pattern_1 + rnorm(n_samples, sd = 0.3)

gene_3 <- pattern_1 + rnorm(n_samples, sd = 0.4)

gene_4 <- pattern_2 + rnorm(n_samples, sd = 0.2)

gene_5 <- pattern_2 + rnorm(n_samples, sd = 0.3)

gene_6 <- pattern_2 + rnorm(n_samples, sd = 0.4)
```

Combine the genes:

```r
toy_expression <- data.frame(
  Gene_1 = gene_1,
  Gene_2 = gene_2,
  Gene_3 = gene_3,
  Gene_4 = gene_4,
  Gene_5 = gene_5,
  Gene_6 = gene_6
)
```

### Step 2: Calculate gene correlations

```r
gene_correlations <- cor(
  toy_expression
)
```

Inspect:

```r
round(
  gene_correlations,
  2
)
```

### Step 3: Visualise correlations

```r
heatmap(
  gene_correlations,
  main = "Gene Co-expression Correlation Matrix"
)
```

### Interpretation

Genes generated from the same underlying pattern are expected to show stronger positive correlations than genes generated from independent patterns.

This illustrates the principle behind co-expression module detection.

### Exercise questions

1. Why do Gene 1, Gene 2 and Gene 3 tend to be correlated?
2. Why might Gene 1 and Gene 5 show weaker correlation?
3. Does a positive correlation prove that two genes regulate one another?
4. How could biological variation affect these correlations?

---

## 4. Practical Exercise 3 — Quality Control Before WGCNA

### Objective

Perform basic sample and gene quality checks.

Use the expression matrix created in Exercise 1.

### Step 1: Load WGCNA

```r
library(WGCNA)
```

### Step 2: Check missing values

```r
sum(is.na(expression_data))
```

Check by sample:

```r
rowSums(is.na(expression_data))
```

Check by gene:

```r
colSums(is.na(expression_data))
```

### Step 3: Check gene variation

```r
gene_variance <- apply(
  expression_data,
  2,
  var
)

summary(gene_variance)
```

Identify zero-variance genes:

```r
names(
  gene_variance[
    gene_variance == 0
  ]
)
```

### Step 4: Run WGCNA quality checks

```r
gsg <- goodSamplesGenes(
  expression_data,
  verbose = 3
)

gsg$allOK
```

### Step 5: Cluster samples

```r
sample_tree <- hclust(
  dist(expression_data),
  method = "average"
)

plot(
  sample_tree,
  main = "Sample Clustering",
  xlab = "",
  sub = ""
)
```

### Interpretation

Quality control helps identify:

- Missing values.
- Genes with no variation.
- Unusual samples.
- Potential technical problems.

An unusual sample should be investigated using independent evidence before removal.

### Exercise questions

1. Why are zero-variance genes unsuitable for correlation analysis?
2. What does `goodSamplesGenes()` examine?
3. Why should a sample not be removed solely because it forms a separate cluster?
4. How can sequencing quality metrics help investigate sample outliers?

---

## 5. Practical Exercise 4 — Select the Soft-Thresholding Power

### Objective

Understand how to examine candidate powers for network construction.

### Step 1: Define candidate powers

```r
powers <- c(
  1:10,
  seq(12, 30, by = 2)
)
```

### Step 2: Run soft-threshold selection

```r
sft <- pickSoftThreshold(
  expression_data,
  powerVector = powers,
  networkType = "signed",
  verbose = 5
)
```

### Step 3: Inspect results

```r
head(sft$fitIndices)

colnames(sft$fitIndices)
```

### Step 4: Plot scale-free topology fit

```r
plot(
  sft$fitIndices[, 1],
  sft$fitIndices[, 2],
  type = "b",
  xlab = "Soft Thresholding Power",
  ylab = "Scale-Free Topology Fit"
)
```

### Step 5: Plot mean connectivity

```r
plot(
  sft$fitIndices[, 1],
  sft$fitIndices[, 5],
  type = "b",
  xlab = "Soft Thresholding Power",
  ylab = "Mean Connectivity"
)
```

### Interpretation

A suitable power should provide a reasonable balance between:

- Scale-free topology fit.
- Mean connectivity.
- Network interpretability.

The simulated dataset in this exercise may not produce a biologically meaningful scale-free network.

Do not force the data to meet a particular fit threshold.

### Exercise questions

1. What does the soft-thresholding power control?
2. What happens to weak correlations as the power increases?
3. Why should mean connectivity also be examined?
4. Why is scale-free topology treated as a heuristic rather than proof of network validity?

---

## 6. Practical Exercise 5 — Construct an Adjacency Matrix

### Objective

Calculate weighted connections between genes.

### Step 1: Select an illustrative power

```r
softPower <- 6
```

This is an example setting, not a recommended universal value.

### Step 2: Calculate adjacency

```r
adjacency_matrix <- adjacency(
  expression_data,
  power = softPower,
  type = "signed",
  corFnc = "bicor"
)
```

Check dimensions:

```r
dim(adjacency_matrix)
```

### Step 3: Inspect adjacency values

```r
summary(
  as.vector(adjacency_matrix)
)
```

### Step 4: Calculate TOM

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

### Interpretation

The adjacency matrix represents weighted direct connections.

The TOM matrix also incorporates shared neighbourhood information.

A higher TOM similarity indicates greater topological similarity in the network.

---

## 7. Practical Exercise 6 — Detect Gene Modules

### Objective

Identify groups of genes with similar network relationships.

### Step 1: Calculate TOM dissimilarity

```r
dissTOM <- 1 - TOM
```

### Step 2: Perform hierarchical clustering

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
  main = "Gene Clustering Dendrogram",
  labels = FALSE
)
```

### Step 3: Detect modules

```r
dynamic_modules <- cutreeDynamic(
  dendro = gene_tree,
  distM = dissTOM,
  deepSplit = 2,
  pamRespectsDendro = FALSE,
  minClusterSize = 10
)
```

The minimum cluster size is deliberately small for this toy example. It is not a general recommendation for real datasets.

### Step 4: Convert module labels to colours

```r
module_colors <- labels2colors(
  dynamic_modules
)
```

### Step 5: Visualise modules

```r
plotDendroAndColors(
  gene_tree,
  module_colors,
  "Detected Modules",
  dendroLabels = FALSE,
  hang = 0.03
)
```

### Step 6: Count genes in each module

```r
table(module_colors)
```

### Interpretation

Genes assigned to the same module have similar network relationships.

Module colours are arbitrary identifiers.

The grey category represents genes not assigned to a detected module.

### Exercise questions

1. What does hierarchical clustering group together?
2. What information does TOM provide beyond direct adjacency?
3. Why are module colours not biological classifications?
4. What does the grey module represent?

---

## 8. Practical Exercise 7 — Calculate Module Eigengenes

### Objective

Summarise module expression patterns using principal component analysis.

### Step 1: Calculate module eigengenes

```r
ME_list <- moduleEigengenes(
  expression_data,
  colors = module_colors
)

MEs <- orderMEs(
  ME_list$eigengenes
)
```

Inspect:

```r
head(MEs)

colnames(MEs)
```

### Step 2: Visualise an eigengene

Select an existing module:

```r
selected_module <- setdiff(
  unique(module_colors),
  "grey"
)[1]
```

Find the corresponding eigengene:

```r
selected_ME <- paste0(
  "ME",
  selected_module
)
```

Plot:

```r
plot(
  MEs[[selected_ME]],
  type = "b",
  xlab = "Sample",
  ylab = "Module Eigengene",
  main = paste(
    selected_module,
    "Module Eigengene"
  )
)
```

### Interpretation

The module eigengene is the first principal component of the standardised expression profiles of genes in that module.

It summarises the dominant expression pattern across samples.

Its sign is arbitrary.

### Exercise questions

1. What is a module eigengene?
2. Why is the first principal component used?
3. Does every gene in a module have an identical expression pattern?
4. Why can an eigengene's sign be reversed without changing its underlying interpretation?

---

## 9. Practical Exercise 8 — Identify Module-Trait Relationships

### Objective

Examine whether module eigengenes are associated with an experimental condition.

### Step 1: Create a numeric trait

```r
traitData <- data.frame(
  Treatment_status = ifelse(
    sample_metadata$Condition == "Treatment",
    1,
    0
  )
)

rownames(traitData) <- rownames(
  sample_metadata
)
```

### Step 2: Align metadata

```r
traitData <- traitData[
  rownames(expression_data),
  ,
  drop = FALSE
]
```

Verify:

```r
stopifnot(
  identical(
    rownames(expression_data),
    rownames(traitData)
  )
)
```

### Step 3: Calculate correlations

```r
module_trait_cor <- cor(
  MEs,
  traitData,
  use = "pairwise.complete.obs"
)
```

### Step 4: Calculate approximate p-values

```r
module_trait_pvalue <- corPvalueStudent(
  module_trait_cor,
  nSamples = nrow(expression_data)
)
```

### Step 5: Visualise relationships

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
  main = "Module-Trait Relationships"
)
```

### Interpretation

The heatmap displays the correlation between module eigengenes and the selected trait.

For binary traits, the correlation depends on which condition is encoded as 1.

The analysis is exploratory when performed on a small simulated dataset.

The approximate p-values should not be interpreted as strong evidence with only 20 samples.

### Exercise questions

1. What does a positive module-trait correlation indicate?
2. Why does binary trait encoding matter?
3. Why should multiple-testing correction be considered?
4. Why does a module-trait correlation not establish causality?

---

## 10. Practical Exercise 9 — Identify Candidate Hub Genes

### Objective

Prioritise genes using module membership and intramodular connectivity.

### Step 1: Calculate module membership

```r
module_membership <- cor(
  expression_data,
  MEs,
  use = "pairwise.complete.obs"
)
```

### Step 2: Calculate intramodular connectivity

```r
intramodular_connectivity <- intramodularConnectivity(
  adjacency_matrix,
  colors = module_colors
)
```

Check:

```r
colnames(intramodular_connectivity)
```

### Step 3: Create a gene-level table

```r
connectivity_table <- data.frame(
  Gene = colnames(expression_data),
  Module = module_colors,
  kWithin = intramodular_connectivity$kWithin
)
```

### Step 4: Select one module

```r
selected_module <- setdiff(
  unique(module_colors),
  "grey"
)[1]
```

### Step 5: Extract module genes

```r
module_genes <- colnames(expression_data)[
  module_colors == selected_module
]
```

### Step 6: Create candidate table

```r
selected_ME <- paste0(
  "ME",
  selected_module
)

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

### Step 7: Rank candidates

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
head(hub_candidates)
```

### Interpretation

Genes with high absolute module membership and high intramodular connectivity may be prioritised.

These are candidate hub genes.

Network position alone does not establish that a gene is a regulator or master controller.

### Exercise questions

1. What is the difference between kME and kWithin?
2. Why might a gene have high kME but moderate kWithin?
3. Why should hub gene identification use multiple measurements?
4. How could independent experiments validate a candidate hub gene?

---

## 11. Practical Exercise 10 — Export a Module Network

### Objective

Extract a module-specific network and prepare it for visualisation.

### Step 1: Extract module adjacency

```r
module_adjacency <- adjacency_matrix[
  module_genes,
  module_genes
]
```

### Step 2: Remove self-connections

```r
diag(module_adjacency) <- 0
```

### Step 3: Choose a display threshold

```r
edge_threshold <- 0.10
```

This is illustrative.

Inspect the edge-weight distribution before choosing a threshold for real data.

### Step 4: Filter edges

```r
edge_matrix <- module_adjacency

edge_matrix[
  edge_matrix < edge_threshold
] <- 0
```

### Step 5: Create an edge list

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

### Step 6: Export

```r
write.csv(
  edge_list,
  "results/module_edge_list.csv",
  row.names = FALSE
)
```

### Step 7: Visualise using igraph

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
    main = "Module Gene Network"
  )

} else {

  message(
    "No edges passed the selected threshold."
  )

}
```

### Exercise questions

1. What information is contained in an edge list?
2. Why are self-connections removed?
3. How does thresholding affect network visualisation?
4. Why is the thresholded graph not identical to the complete weighted network?

---

# PART II — DEVELOPMENTAL BIOLOGY CASE STUDIES

## 12. Case Study 1 — Identifying Gene Modules Associated with Embryonic Development

### Biological background

Early embryonic development involves coordinated changes in gene expression.

Processes include:

- Cell proliferation.
- Cell differentiation.
- Cell adhesion.
- Cell fate specification.
- Morphogenesis.
- Developmental signalling.

Genes involved in related developmental processes may show coordinated expression across samples.

WGCNA can help identify groups of genes associated with developmental stages.

### Research question

Can WGCNA identify co-expression modules associated with different embryonic developmental stages?

### Experimental design

Suppose RNA-seq data are available from three developmental stages:

- Stage 1.
- Stage 2.
- Stage 3.

Each stage should have independent biological replicates.

The number of replicates should be determined using study-specific power and design considerations.

### Analysis workflow

1. Obtain gene-level RNA-seq counts.
2. Check sample quality.
3. Normalise and transform expression data.
4. Filter unsuitable genes.
5. Construct a co-expression network.
6. Detect gene modules.
7. Encode developmental stage appropriately.
8. Examine module-trait relationships.
9. Perform functional enrichment.
10. Investigate candidate hub genes.

### Trait encoding

Developmental stages are categorical biological conditions.

Avoid automatically coding them as:

```r
Stage_1 = 1
Stage_2 = 2
Stage_3 = 3
```

This assumes an equally spaced numerical relationship.

For an unordered or non-linear developmental-stage comparison, use indicator variables:

```r
traitData <- model.matrix(
  ~ 0 + Stage,
  data = sample_metadata
)
```

Align the rows:

```r
rownames(traitData) <- rownames(
  sample_metadata
)
```

### Interpretation

A module may show different relationships with different developmental stages.

For example, one module may be associated with an earlier stage, while another may be associated with a later stage.

These patterns can generate hypotheses about coordinated developmental gene expression.

They do not prove that the module causes a developmental transition.

### Further investigation

Examine whether enriched processes involve:

- Cell fate decisions.
- Gastrulation.
- Axis formation.
- Tissue morphogenesis.
- Cell adhesion.
- Developmental signalling.

---

## 13. Case Study 2 — Embryo–Endometrium Interaction

### Biological background

Successful implantation requires coordinated communication between the developing embryo and the endometrium.

Relevant biological processes include:

- Cell adhesion.
- Extracellular matrix remodelling.
- Cytokine signalling.
- Growth factor signalling.
- Cell migration.
- Immune and stromal responses.

### Research question

Can WGCNA identify endometrial gene modules associated with receptive and non-receptive states?

### Example experimental design

Suppose endometrial tissue RNA-seq data are available from:

- Receptive samples.
- Non-receptive samples.

The study should account for relevant biological and clinical variables, where available.

Potential variables include:

- Menstrual cycle stage.
- Hormonal treatment.
- Age.
- Tissue composition.
- Batch.
- Clinical characteristics.

### Analysis workflow

1. Prepare the RNA-seq expression matrix.
2. Align metadata.
3. Perform quality control.
4. Construct the WGCNA network.
5. Identify modules.
6. Relate modules to receptivity status.
7. Perform GO and pathway enrichment.
8. Identify candidate hub genes.
9. Validate findings in an independent dataset.

### Biological interpretation

A module associated with receptivity may contain genes involved in:

- Cell adhesion.
- Extracellular matrix organisation.
- Stromal cell differentiation.
- Cytokine responses.
- Tissue remodelling.

However, bulk endometrial expression profiles reflect multiple cell populations.

A module may represent changes in the proportions of stromal, epithelial, endothelial or immune cells rather than coordinated regulation within one cell type.

### Further investigation

Consider integrating WGCNA findings with:

- Single-cell RNA-seq.
- Spatial transcriptomics.
- Protein expression.
- Immunofluorescence.
- Independent endometrial datasets.

The purpose is to understand which cell populations and biological processes contribute to the observed co-expression patterns.

---

## 14. Case Study 3 — Pregnancy Loss and Altered Gene Co-expression

### Biological background

Pregnancy loss can involve several biological mechanisms, including:

- Abnormal embryonic development.
- Chromosomal abnormalities.
- Altered implantation.
- Endometrial dysfunction.
- Immune dysregulation.
- Placental development abnormalities.
- Vascular and extracellular matrix changes.

### Research question

Can WGCNA identify gene modules associated with pregnancy loss?

### Example experimental design

Suppose gene expression data are available from:

- Control samples.
- Samples from pregnancies affected by pregnancy loss.

The tissue source must be clearly defined.

For example:

- Endometrial tissue.
- Decidual tissue.
- Placental tissue.
- Products of conception.

These tissues represent different biological contexts and should not be treated as interchangeable.

### Analysis workflow

1. Define the tissue and biological question.
2. Confirm sample quality and clinical metadata.
3. Prepare transformed expression data.
4. Construct a co-expression network.
5. Detect modules.
6. Examine module-trait associations.
7. Perform functional enrichment.
8. Prioritise candidate hub genes.
9. Evaluate possible confounding.
10. Validate results independently.

### Important confounding factors

Interpretation should consider:

- Gestational age.
- Tissue collection time.
- Maternal age.
- Chromosomal status, where available.
- Treatment history.
- Tissue composition.
- Sample handling.
- Batch effects.

### Interpretation

A module associated with pregnancy loss may contain genes involved in immune responses, tissue remodelling, cell proliferation or developmental pathways.

However, an association does not establish that the module caused the pregnancy loss.

The expression pattern may be a consequence of the condition or reflect differences in tissue composition.

### Further investigation

Candidate modules can be examined using:

- Independent pregnancy-loss datasets.
- Cell-type-specific transcriptomic analysis.
- Differential expression analysis.
- Protein-level validation.
- Functional studies.

---

## 15. Case Study 4 — Stem Cell Differentiation and Cell Fate

### Biological background

Stem cell differentiation involves coordinated changes in gene expression as cells acquire specialised identities.

Relevant processes include:

- Pluripotency maintenance.
- Cell fate specification.
- Lineage commitment.
- Transcriptional regulation.
- Developmental signalling.
- Chromatin remodelling.

### Research question

Can WGCNA identify modules associated with stem cell differentiation?

### Example experimental design

Suppose RNA-seq data are available from:

- Undifferentiated stem cells.
- Early differentiation.
- Intermediate differentiation.
- Mature differentiated cells.

### Analysis workflow

1. Prepare gene expression data.
2. Check sample quality.
3. Construct a co-expression network.
4. Detect gene modules.
5. Relate modules to differentiation stages.
6. Perform enrichment analysis.
7. Identify candidate hub genes.
8. Compare findings with known lineage markers.
9. Validate important candidates.

### Biological interpretation

Different modules may represent:

- Pluripotency-associated expression.
- Early lineage commitment.
- Cell-cycle changes.
- Differentiation-associated signalling.
- Mature cell identity.

### Important considerations

Cell culture experiments should account for:

- Biological replicate identity.
- Differentiation batch.
- Passage number.
- Culture conditions.
- Cell composition.
- Differentiation efficiency.

Repeated measurements from the same culture or cell line should not automatically be treated as independent biological replicates.

### Further investigation

Combine WGCNA with:

- Single-cell RNA-seq.
- Chromatin accessibility.
- Transcription factor motif analysis.
- Perturbation experiments.
- Protein expression measurements.

---

# PART III — EXERCISES AND INTERPRETATION

## 16. Exercise Set A — Conceptual Questions

Answer the following questions.

1. What is WGCNA?
2. What is a weighted co-expression network?
3. What is the difference between correlation and adjacency?
4. What is the purpose of soft-thresholding?
5. What is topological overlap?
6. What does a gene module represent?
7. What is a module eigengene?
8. What is module membership?
9. What is gene significance?
10. What is intramodular connectivity?
11. What is a hub gene?
12. What does module preservation measure?
13. Why is independent validation important?
14. Why does co-expression not establish causality?
15. What are the limitations of WGCNA with bulk RNA-seq?

---

## 17. Exercise Set B — Practical Interpretation

Consider the following hypothetical results.

A WGCNA analysis identifies three modules:

| Module | Number of genes | Correlation with treatment | Adjusted p-value |
|---|---:|---:|---:|
| Turquoise | 450 | 0.72 | 0.002 |
| Blue | 280 | -0.65 | 0.008 |
| Brown | 120 | 0.18 | 0.420 |

These are hypothetical values for interpretation practice.

### Questions

1. Which module has the strongest positive association with treatment?
2. Which module has the strongest negative association?
3. Which module has the weakest statistical evidence of association?
4. What does a negative correlation indicate?
5. Does the turquoise module necessarily contain the most biologically important genes?
6. What additional analyses would help interpret the turquoise module?

### Interpretation guidance

The turquoise module has the strongest positive association in this example.

The blue module has a negative association.

The brown module does not show strong statistical evidence of association based on the supplied adjusted p-value.

These findings should still be interpreted alongside sample size, experimental design, confounding and biological context.

---

## 18. Exercise Set C — Hub Gene Ranking

Consider the following hypothetical results from one module:

| Gene | Absolute kME | kWithin | Absolute GS |
|---|---:|---:|---:|
| Gene_A | 0.95 | 32 | 0.81 |
| Gene_B | 0.88 | 48 | 0.25 |
| Gene_C | 0.79 | 20 | 0.90 |
| Gene_D | 0.91 | 40 | 0.76 |

These values are illustrative.

### Questions

1. Which gene has the highest absolute module membership?
2. Which gene has the highest intramodular connectivity?
3. Which gene has the highest absolute gene significance?
4. Which genes have strong values across all three measurements?
5. Why should these genes be described as candidate hub genes?

### Interpretation guidance

Gene_A has the highest absolute kME.

Gene_B has the highest kWithin.

Gene_C has the highest absolute GS.

Gene_D has relatively high values across all three measurements.

Gene_D may be prioritised for further investigation, but this does not establish that it is a causal regulator.

---

## 19. Exercise Set D — Troubleshooting Scenarios

### Scenario 1

Most genes are assigned to the grey category.

Possible explanations:

- Weak co-expression structure.
- Poor sample quality.
- Inappropriate network settings.
- Insufficient variation.
- Unstable correlations.

Suggested investigation:

1. Check sample quality.
2. Inspect expression distributions.
3. Review the selected power.
4. Examine TOM and gene clustering.
5. Assess sensitivity to module detection parameters.

### Scenario 2

The same dataset produces different module assignments after changing the minimum module size.

Suggested investigation:

1. Compare module gene lists.
2. Calculate Jaccard similarity.
3. Compare module eigengene patterns.
4. Examine module-trait relationships.
5. Determine whether the biological conclusions remain similar.

### Scenario 3

A module is strongly associated with treatment but has no significant enrichment terms.

Possible explanations:

- Module genes have diverse functions.
- The module is small.
- Annotation coverage is incomplete.
- Gene identifiers were not mapped correctly.
- The enrichment background was inappropriate.

Suggested investigation:

1. Check gene identifier conversion.
2. Confirm the organism annotation.
3. Review the background gene universe.
4. Examine individual genes.
5. Consider alternative pathway databases.

### Scenario 4

Hub genes differ between discovery and validation datasets.

Possible explanations:

- Different sample composition.
- Different experimental conditions.
- Different gene filtering.
- Different network parameters.
- Genuine biological differences.

Suggested investigation:

1. Confirm gene overlap.
2. Harmonise preprocessing.
3. Compare module preservation.
4. Compare connectivity rankings.
5. Investigate differences in biological context.

---

## 20. Exercise Set E — Design a WGCNA Study

Design a hypothetical WGCNA study around one of the following research questions:

- Embryonic development.
- Endometrial receptivity.
- Pregnancy loss.
- Stem cell differentiation.
- Placental development.

Write a short study plan addressing:

### A. Research question

What biological relationship are you investigating?

### B. Experimental design

- What tissue or cell type will be studied?
- What are the experimental groups?
- How many independent biological samples are available?
- What metadata should be collected?

### C. Expression data preparation

- What sequencing data are required?
- How will gene expression be normalised?
- Which genes will be retained?

### D. Network construction

- Which correlation method will be used?
- Will the network be signed or unsigned?
- How will soft-thresholding power be selected?
- How will modules be detected?

### E. Biological interpretation

- Which module-trait relationships will be investigated?
- Which enrichment databases will be used?
- How will candidate hub genes be prioritised?

### F. Validation

- Is an independent dataset available?
- Can module preservation be assessed?
- What experimental methods could validate candidate genes?

### G. Limitations

Identify at least three limitations of the proposed study.

---

## 21. Important Lessons from the Case Studies

The same WGCNA workflow can be applied to different biological questions.

However, the interpretation must reflect the specific experimental design.

| Research area | Potential biological questions |
|---|---|
| Embryonic development | Which modules vary across developmental stages? |
| Endometrial receptivity | Which modules associate with receptive states? |
| Pregnancy loss | Which expression modules associate with the studied pregnancy-loss tissue or condition? |
| Stem cell differentiation | Which modules change during lineage commitment? |
| Placental development | Which modules associate with placental developmental stages or conditions? |

WGCNA can identify coordinated expression patterns, but it cannot independently establish the mechanisms responsible for those patterns.

---

## 22. Final WGCNA Knowledge Checklist

After completing this folder, you should be able to explain:

### Fundamentals

- [ ] What gene co-expression means.
- [ ] What a weighted network represents.
- [ ] The difference between correlation and adjacency.
- [ ] The purpose of soft-thresholding.
- [ ] The meaning of signed and unsigned networks.

### Network construction

- [ ] How to prepare an expression matrix.
- [ ] How to select a soft-thresholding power.
- [ ] How to calculate adjacency.
- [ ] How to calculate TOM.
- [ ] How to detect gene modules.
- [ ] How to merge similar modules.

### Biological interpretation

- [ ] How to calculate module eigengenes.
- [ ] How to perform module-trait analysis.
- [ ] How to interpret module-trait correlations.
- [ ] How to perform functional enrichment.
- [ ] How to identify candidate hub genes.

### Network validation

- [ ] How to assess module preservation.
- [ ] How to compare module assignments.
- [ ] How to examine hub gene stability.
- [ ] Why independent validation matters.
- [ ] Why co-expression does not establish causality.

### Reporting

- [ ] How to save analysis objects.
- [ ] How to record parameters.
- [ ] How to report network construction.
- [ ] How to present module-trait results.
- [ ] How to communicate limitations.

---

## 23. Chapter Summary

This chapter consolidated WGCNA concepts through practical exercises and developmental biology case studies.

The exercises covered:

1. Expression matrix preparation.
2. Gene correlation.
3. Data quality assessment.
4. Soft-thresholding power selection.
5. Network construction.
6. Module detection.
7. Module eigengenes.
8. Module-trait relationships.
9. Hub gene identification.
10. Network visualisation.

The case studies demonstrated how WGCNA can be used to investigate:

- Embryonic development.
- Embryo–endometrium interaction.
- Pregnancy loss.
- Stem cell differentiation.

The most important lesson is that WGCNA is a tool for discovering coordinated gene expression patterns and generating biological hypotheses.

Reliable interpretation requires appropriate experimental design, careful data processing, statistical evaluation, independent validation and transparent reporting.

---

## 24. References and Documentation

### Software documentation

- WGCNA:
  https://cran.r-project.org/package=WGCNA

- WGCNA tutorials:
  https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/

- DESeq2:
  https://bioconductor.org/packages/DESeq2/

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
