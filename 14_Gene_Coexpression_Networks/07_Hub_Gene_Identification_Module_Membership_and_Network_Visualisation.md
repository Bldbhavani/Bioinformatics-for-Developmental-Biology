
# Chapter 07 — Hub Gene Identification, Module Membership and Network Visualisation

## 1. Introduction

After identifying biologically relevant modules and examining their enriched functions, the next step is to investigate individual genes within those modules.

Some genes have stronger connections with other genes in a co-expression network.

These genes are often called **hub genes**.

Hub gene identification helps prioritise genes for further investigation.

For example, a WGCNA module associated with embryonic development may contain genes involved in:

- Cell differentiation.
- Cell adhesion.
- Developmental signalling.
- Transcriptional regulation.
- Extracellular matrix organisation.

Within this module, some genes may show particularly strong module membership and high network connectivity.

These genes may be useful candidates for further experimental validation.

The main steps are:

1. Understand module membership.
2. Understand gene significance.
3. Calculate intramodular connectivity.
4. Identify highly connected genes.
5. Rank candidate hub genes.
6. Examine relationships between module membership and gene significance.
7. Extract network connections.
8. Visualise gene networks.
9. Export candidate hub genes for downstream investigation.

---

## 2. What Is a Hub Gene?

A hub gene is a gene with a relatively high level of connectivity within a network.

In a gene co-expression network, connectivity describes the strength of a gene's connections with other genes.

A highly connected gene may be associated with many genes in the same module.

These genes are often prioritised because they may occupy important positions in the network.

However, high connectivity does not prove that a gene regulates other genes or controls a biological process.

### 2.1 Intramodular hub genes

An intramodular hub gene is highly connected to other genes within its own module.

For example:

```text
             Gene A
                |
        -----------------
        |       |       |
      Gene B  Gene C  Gene D
        |       |       |
      Gene E  Gene F  Gene G
```

Gene A is shown as having several connections.

This is a simplified illustration, not an actual WGCNA network.

### 2.2 Why identify hub genes?

Hub gene analysis can help:

- Prioritise genes within biologically relevant modules.
- Identify genes for experimental validation.
- Explore possible regulatory relationships.
- Connect network results with known biological mechanisms.
- Generate hypotheses for future research.

---

## 3. Understand Module Membership (kME)

Module membership is also called kME.

It measures the correlation between the expression profile of an individual gene and the eigengene of a module.

The module eigengene represents the dominant expression pattern of that module.

A high absolute kME indicates that a gene follows the expression pattern represented by the module eigengene.

### 3.1 Interpretation

| kME value | Interpretation |
|---:|---|
| +1.0 | Very strong positive association |
| +0.8 | Strong positive association |
| +0.5 | Moderate positive association |
| 0.0 | Little or no linear association |
| -0.8 | Strong negative association |
| -1.0 | Very strong negative association |

The absolute value indicates the strength of association.

The sign indicates the direction relative to the module eigengene.

### 3.2 Important distinction

A gene with a high positive kME follows the module eigengene in the same direction.

A gene with a high negative kME follows it in the opposite direction.

Both can show a strong relationship with the module eigengene.

However, the direction of the module eigengene itself is arbitrary because principal component signs can be reversed without changing the underlying component.

---

## 4. Understand Gene Significance (GS)

Gene significance measures the association between an individual gene's expression and a biological trait.

For example, if the trait is treatment status:

- A positive GS indicates that gene expression tends to increase with the treatment indicator.
- A negative GS indicates that gene expression tends to decrease with the treatment indicator.

The interpretation depends on how the trait was encoded.

### 4.1 Module membership versus gene significance

| Measure | Main question |
|---|---|
| Module membership (kME) | How strongly is the gene associated with a module eigengene? |
| Gene significance (GS) | How strongly is the gene associated with a biological trait? |

These measurements provide different information.

A gene may have:

- High kME and high GS.
- High kME and low GS.
- Low kME and high GS.
- Low kME and low GS.

Genes with high absolute values for both measures may be useful candidates for further investigation.

---

## 5. Load WGCNA Results

This chapter continues from the previous chapters.

Load the expression matrix and final module assignments:

```r
library(WGCNA)

network_data <- readRDS(
  "results/WGCNA_network_construction.rds"
)

module_data <- readRDS(
  "results/WGCNA_module_detection.rds"
)

datExpr <- network_data$expression

module_colors <- module_data$final_modules
```

Check the data:

```r
dim(datExpr)

length(module_colors)

table(module_colors)
```

Create a gene-to-module table:

```r
final_gene_modules <- data.frame(
  Gene = colnames(datExpr),
  Module = module_colors
)
```

Load sample metadata:

```r
sample_metadata <- read.csv(
  "metadata/sample_metadata.csv",
  row.names = 1
)
```

Align the metadata:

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

---

## 6. Calculate Module Eigengenes

Module eigengenes are required for calculating module membership.

Calculate eigengenes using the final module assignments:

```r
ME_list <- moduleEigengenes(
  datExpr,
  colors = module_colors
)

MEs <- orderMEs(
  ME_list$eigengenes
)
```

Inspect the module eigengenes:

```r
head(MEs)

colnames(MEs)
```

Each row represents a sample.

Each column represents a module eigengene.

---

## 7. Calculate Module Membership (kME)

Use the `cor()` function to calculate the correlation between each gene and each module eigengene.

```r
module_membership <- cor(
  datExpr,
  MEs,
  use = "pairwise.complete.obs",
  method = "pearson"
)
```

Inspect the results:

```r
head(module_membership)
```

The resulting matrix contains:

- Rows: genes.
- Columns: module eigengenes.
- Values: module membership correlations.

### 7.1 Calculate kME p-values

WGCNA provides `corPvalueStudent()` for approximate correlation p-values.

```r
nSamples <- nrow(datExpr)

module_membership_pvalue <- corPvalueStudent(
  module_membership,
  nSamples
)
```

Inspect:

```r
head(module_membership_pvalue)
```

These p-values are approximate and assume an appropriate correlation model and independent observations.

They should not be interpreted as independent evidence that a gene is a biological regulator.

---

## 8. Extract Module Membership for a Selected Module

Suppose the turquoise module is associated with the treatment condition.

Select the module:

```r
selected_module <- "turquoise"
```

Identify its eigengene:

```r
selected_ME_name <- paste0(
  "ME",
  selected_module
)
```

Check that the eigengene exists:

```r
selected_ME_name %in% colnames(MEs)
```

Extract its module membership:

```r
turquoise_kME <- module_membership[
  ,
  selected_ME_name
]
```

Create a table:

```r
turquoise_kME_table <- data.frame(
  Gene = names(turquoise_kME),
  kME = as.numeric(turquoise_kME)
)
```

Filter genes belonging to the turquoise module:

```r
turquoise_kME_table <- turquoise_kME_table[
  final_gene_modules$Module == selected_module,
]
```

Sort by absolute module membership:

```r
turquoise_kME_table <- turquoise_kME_table[
  order(
    abs(turquoise_kME_table$kME),
    decreasing = TRUE
  ),
]
```

Inspect the top genes:

```r
head(turquoise_kME_table, 20)
```

These genes have the strongest absolute association with the turquoise module eigengene.

---

## 9. Calculate Intramodular Connectivity

Module membership and network connectivity are related but different concepts.

Intramodular connectivity measures the total connection strength of a gene with other genes in the same module.

For gene \(i\):

\[
k_{Within,i} = \sum_{j \in M,\ j \ne i} a_{ij}
\]

Where:

- \(k_{Within,i}\) is intramodular connectivity.
- \(M\) is the module containing gene \(i\).
- \(a_{ij}\) is the adjacency between genes \(i\) and \(j\).

A gene with high intramodular connectivity has strong connections with many genes in its module.

### 9.1 Calculate adjacency

If the adjacency matrix from Chapter 03 was saved:

```r
adjacency_matrix <- network_data$adjacency
```

Check dimensions:

```r
dim(adjacency_matrix)
```

If it was not saved, calculate it again using the same network settings.

For example:

```r
adjacency_matrix <- adjacency(
  datExpr,
  power = 8,
  type = "signed",
  corFnc = "bicor"
)
```

**Important:** The power and network type must match the network used for module detection. The value 8 is illustrative, not a universal setting. Check the installed WGCNA documentation for the supported correlation-function arguments.

### 9.2 Calculate intramodular connectivity

Use `intramodularConnectivity()`:

```r
intramodular_connectivity <- intramodularConnectivity(
  adjacency_matrix,
  colors = module_colors
)
```

Inspect:

```r
head(intramodular_connectivity)
```

The returned data frame generally includes connectivity measurements such as:

- `kTotal`: total connectivity.
- `kWithin`: connectivity within the assigned module.
- `kOut`: connectivity outside the assigned module.

Check the actual column names:

```r
colnames(intramodular_connectivity)
```

### 9.3 Combine connectivity with gene identifiers

```r
connectivity_table <- data.frame(
  Gene = colnames(datExpr),
  intramodular_connectivity
)
```

Inspect:

```r
head(connectivity_table)
```

This table connects gene identifiers with their network connectivity measurements.

---

## 10. Identify Candidate Hub Genes

Candidate hub genes can be identified by examining intramodular connectivity and module membership.

For example, genes with:

- High absolute kME.
- High kWithin.
- Strong biological relevance.

may be prioritised.

There is no universal numerical threshold that defines a hub gene.

Thresholds depend on:

- Dataset size.
- Network density.
- Module size.
- Network construction parameters.
- Research question.

### 10.1 Rank genes by intramodular connectivity

```r
selected_module <- "turquoise"

module_connectivity <- connectivity_table[
  connectivity_table$Module == selected_module,
]
```

If the connectivity table does not contain a `Module` column, add it:

```r
connectivity_table$Module <- module_colors
```

Sort by kWithin:

```r
module_connectivity <- module_connectivity[
  order(
    module_connectivity$kWithin,
    decreasing = TRUE
  ),
]
```

Inspect the top genes:

```r
head(module_connectivity, 20)
```

### 10.2 Rank genes by module membership

```r
turquoise_kME_table <- turquoise_kME_table[
  order(
    abs(turquoise_kME_table$kME),
    decreasing = TRUE
  ),
]
```

Compare the top-ranked genes from both approaches.

Genes consistently ranking highly across multiple measures may be stronger candidate hub genes.

---

## 11. Calculate Gene Significance

For this example, use treatment status as the biological trait.

Encode the condition:

```r
sample_metadata$Treatment_status <- ifelse(
  sample_metadata$Condition == "Treatment",
  1,
  0
)
```

Calculate gene significance:

```r
gene_significance <- cor(
  datExpr,
  sample_metadata["Treatment_status"],
  use = "pairwise.complete.obs",
  method = "pearson"
)
```

Calculate approximate p-values:

```r
gene_significance_pvalue <- corPvalueStudent(
  gene_significance,
  nSamples = nrow(datExpr)
)
```

Create a gene-level table:

```r
gene_significance_table <- data.frame(
  Gene = rownames(gene_significance),
  GS = as.numeric(gene_significance[, 1]),
  GS_pvalue = as.numeric(
    gene_significance_pvalue[, 1]
  )
)
```

Inspect:

```r
head(gene_significance_table)
```

### Important

These calculations assume that the selected trait is numeric and appropriately encoded.

For a binary trait, the sign depends on which condition was coded as 1.

For continuous traits, the correlation describes a linear association.

For complex experimental designs, consider a model that includes relevant covariates and accounts for the experimental structure.

---

## 12. Combine Module Membership, Gene Significance and Connectivity

Combining several measurements provides a more complete picture of each gene.

Create a combined table:

```r
hub_gene_candidates <- data.frame(
  Gene = colnames(datExpr),
  Module = module_colors,
  kME = module_membership[
    ,
    "MEturquoise"
  ],
  GS = as.numeric(gene_significance[, 1]),
  GS_pvalue = as.numeric(
    gene_significance_pvalue[, 1]
  ),
  kWithin = intramodular_connectivity$kWithin
)
```

Filter to the selected module:

```r
hub_gene_candidates <- hub_gene_candidates[
  hub_gene_candidates$Module == "turquoise",
]
```

Rank candidate genes:

```r
hub_gene_candidates <- hub_gene_candidates[
  order(
    -abs(hub_gene_candidates$kME),
    -hub_gene_candidates$kWithin
  ),
]
```

Inspect the top candidates:

```r
head(hub_gene_candidates, 20)
```

### Interpretation

| Measurement | What it tells us |
|---|---|
| kME | Relationship between gene and module eigengene |
| GS | Relationship between gene and selected trait |
| kWithin | Strength of connections within the module |
| GS p-value | Statistical evidence for gene-trait correlation |

A strong candidate may show high module membership, high intramodular connectivity and a meaningful association with the biological trait.

These measures are correlated in some network settings, so they should not be treated as completely independent evidence.

**Technical note:** This example assumes the eigengene `MEturquoise` exists and that the connectivity output is in the same gene order as `datExpr`. Check these assumptions before combining the objects.

---

## 13. Visualise Module Membership and Gene Significance

A scatterplot can help identify genes with both high module membership and high gene significance.

For the turquoise module:

```r
selected_module <- "turquoise"

module_genes <- module_colors == selected_module

kME_values <- module_membership[
  module_genes,
  paste0("ME", selected_module)
]

GS_values <- gene_significance[
  module_genes,
  1
]

plot(
  abs(kME_values),
  abs(GS_values),
  xlab = "Absolute Module Membership",
  ylab = "Absolute Gene Significance",
  main = "Module Membership vs Gene Significance"
)
```

### Interpretation

The upper-right region contains genes with:

- High absolute module membership.
- High absolute gene significance.

These genes may be useful candidates for further investigation.

The scatterplot does not demonstrate causal regulation.

---

## 14. Visualise Gene Networks

A gene network can be represented as a graph.

In a network graph:

- Nodes represent genes.
- Edges represent connections between genes.
- Edge weights represent connection strength.
- Highly connected nodes may represent candidate hubs.

For WGCNA, adjacency values can be used as edge weights.

A network graph can help explore relationships within a selected module.

### 14.1 Why visualise a module?

Network visualisation helps:

- Examine highly connected genes.
- Explore local network structure.
- Identify groups of connected genes.
- Communicate network relationships.
- Prioritise genes for further investigation.

Large networks can become difficult to interpret.

It is often more useful to visualise a selected module or a smaller subnetwork.

---

## 15. Extract a Module-Specific Adjacency Matrix

Select the turquoise module:

```r
selected_module <- "turquoise"

module_genes <- colnames(datExpr)[
  module_colors == selected_module
]
```

Extract the corresponding adjacency matrix:

```r
module_adjacency <- adjacency_matrix[
  module_genes,
  module_genes
]
```

Check dimensions:

```r
dim(module_adjacency)
```

The matrix now contains only genes assigned to the selected module.

### 15.1 Remove self-connections

The diagonal contains self-connections.

Set them to zero:

```r
diag(module_adjacency) <- 0
```

### 15.2 Inspect connection strengths

```r
summary(
  as.vector(module_adjacency)
)
```

This helps understand the distribution of edge weights.

---

## 16. Select Strong Network Connections

Visualising every connection may produce a very dense graph.

A threshold can be used to retain stronger connections.

For example:

```r
edge_threshold <- 0.10
```

This is an illustrative value.

Create an edge matrix:

```r
edge_matrix <- module_adjacency

edge_matrix[
  edge_matrix < edge_threshold
] <- 0
```

Count retained connections:

```r
sum(edge_matrix > 0)
```

The selected threshold changes the network structure.

It should be documented and should not be chosen only to make a visually attractive graph.

### Important

A thresholded network is a simplified representation of the original weighted network.

Weak connections are omitted from the display, not necessarily removed from the underlying WGCNA analysis.

---

## 17. Create an Edge List

An edge list contains pairs of genes and their connection weights.

```r
edge_indices <- which(
  upper.tri(edge_matrix) &
    edge_matrix > 0,
  arr.ind = TRUE
)
```

Create the edge table:

```r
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

Inspect:

```r
head(edge_list)
```

Sort by connection strength:

```r
edge_list <- edge_list[
  order(
    edge_list$Weight,
    decreasing = TRUE
  ),
]
```

Inspect the strongest connections:

```r
head(edge_list, 20)
```

Each row represents an undirected gene-gene connection.

---

## 18. Visualise Networks Using igraph

The `igraph` package can represent gene networks.

Install if necessary:

```r
install.packages("igraph")
```

Load:

```r
library(igraph)
```

Create a graph from the edge list:

```r
gene_graph <- graph_from_data_frame(
  edge_list,
  directed = FALSE
)
```

Inspect:

```r
gene_graph
```

### 18.1 Calculate graph-level properties

```r
vcount(gene_graph)

ecount(gene_graph)

components(gene_graph)
```

Where:

- `vcount()` returns the number of nodes.
- `ecount()` returns the number of edges.
- `components()` identifies connected components.

### 18.2 Calculate node degree

Degree counts the number of connections associated with a node.

```r
node_degree <- degree(
  gene_graph
)
```

Inspect the most connected nodes:

```r
sort(
  node_degree,
  decreasing = TRUE
)[1:20]
```

### Important distinction

Degree counts connections in the displayed graph.

If the graph was created using a thresholded edge list, degree depends on the selected threshold.

It is not identical to weighted WGCNA connectivity.

---

## 19. Calculate Weighted Network Strength

Weighted network strength is the sum of edge weights connected to each node.

```r
node_strength <- strength(
  gene_graph,
  weights = E(gene_graph)$Weight
)
```

Inspect:

```r
sort(
  node_strength,
  decreasing = TRUE
)[1:20]
```

This measurement accounts for connection weights rather than simply counting edges.

However, it still depends on the network representation and any thresholding applied before graph construction.

For network-level hub identification in WGCNA, intramodular connectivity calculated from the original adjacency matrix is often preferable.

---

## 20. Visualise the Gene Network

Plot the selected module:

```r
set.seed(123)

plot(
  gene_graph,
  vertex.size = 5,
  vertex.label = NA,
  edge.width = E(gene_graph)$Weight * 3,
  main = "Turquoise Module Gene Network"
)
```

This displays:

- Nodes as genes.
- Edges as co-expression connections.
- Edge widths proportional to connection strength.

The layout is a visual arrangement, not a biological coordinate system.

Different plotting layouts may produce different visual appearances without changing the underlying network.

### 20.1 Label highly connected genes

For a small network, gene labels may be useful.

```r
plot(
  gene_graph,
  vertex.size = 6,
  vertex.label.cex = 0.6,
  edge.width = E(gene_graph)$Weight * 3,
  main = "Gene Network with Labels"
)
```

For large modules, displaying all gene labels can make the graph unreadable.

---

## 21. Export Network Files

Save the edge list:

```r
write.csv(
  edge_list,
  "results/turquoise_module_edge_list.csv",
  row.names = FALSE
)
```

Save candidate hub genes:

```r
write.csv(
  hub_gene_candidates,
  "results/turquoise_hub_gene_candidates.csv",
  row.names = FALSE
)
```

Save the adjacency matrix:

```r
write.csv(
  module_adjacency,
  "results/turquoise_module_adjacency.csv"
)
```

Save the graph:

```r
saveRDS(
  gene_graph,
  "results/turquoise_module_network.rds"
)
```

These outputs can be used for downstream network analysis and visualisation.

---

## 22. Cytoscape Network Visualisation

Cytoscape is a software platform for visualising and analysing molecular interaction networks.

It can be used to display WGCNA networks exported from R.

### 22.1 Why use Cytoscape?

Cytoscape provides:

- Interactive network exploration.
- Node and edge styling.
- Network filtering.
- Hub gene visualisation.
- Network annotations.
- Publication-quality figures.

### 22.2 Export network files

The edge list created earlier can be exported as a CSV file.

```r
write.csv(
  edge_list,
  "results/cytoscape_edges.csv",
  row.names = FALSE
)
```

Create a node annotation table:

```r
node_table <- data.frame(
  Gene = module_genes,
  Module = selected_module
)
```

Add intramodular connectivity:

```r
node_table$kWithin <- connectivity_table$kWithin[
  match(
    node_table$Gene,
    connectivity_table$Gene
  )
]
```

Add module membership:

```r
node_table$kME <- module_membership[
  node_table$Gene,
  paste0("ME", selected_module)
]
```

Save the node table:

```r
write.csv(
  node_table,
  "results/cytoscape_nodes.csv",
  row.names = FALSE
)
```

### 22.3 Import into Cytoscape

1. Open Cytoscape.
2. Select File.
3. Choose Import.
4. Select Network from File.
5. Import `cytoscape_edges.csv`.
6. Import `cytoscape_nodes.csv` as node table data.
7. Map the gene identifiers to the node names.
8. Apply a suitable network layout.
9. Style nodes using module membership or connectivity.
10. Export the network figure.

### 22.4 Suggested visual encoding

| Network element | Possible visual representation |
|---|---|
| Node size | Intramodular connectivity |
| Node colour | Gene significance |
| Edge width | Adjacency weight |
| Node label | Gene symbol |
| Module identity | Module colour |

Keep visual encoding consistent and explain it in figure legends.

---

## 23. Hub Gene Identification: Important Limitations

A hub gene is a candidate based on network structure.

It is not automatically:

- A master regulator.
- A transcription factor.
- A causal gene.
- A drug target.
- A validated biomarker.

Co-expression networks are based on statistical relationships in gene expression.

They do not directly establish regulatory direction or molecular interaction.

A highly connected gene may be a consequence of a biological response rather than its cause.

### 23.1 Validation approaches

Candidate hub genes can be investigated using:

- Independent RNA-seq datasets.
- qRT-PCR.
- Protein expression analysis.
- Immunofluorescence.
- Functional perturbation experiments.
- CRISPR-based experiments.
- Relevant developmental or disease models.

Validation should be designed around the biological hypothesis.

---

## 24. Complete Hub Gene Identification Workflow

This example combines module membership, gene significance, intramodular connectivity and network export.

It assumes that:

- The expression matrix has samples in rows and genes in columns.
- Final module assignments correspond to expression matrix columns.
- The selected module is turquoise.
- Treatment status is present in the metadata.
- The adjacency matrix can be reconstructed using the original network settings.

```r
# ==========================================
# WGCNA Hub Gene Identification
# ==========================================

# 1. Load packages

library(WGCNA)
library(igraph)

# 2. Load saved results

network_data <- readRDS(
  "results/WGCNA_network_construction.rds"
)

module_data <- readRDS(
  "results/WGCNA_module_detection.rds"
)

datExpr <- network_data$expression

module_colors <- module_data$final_modules

# 3. Check gene assignments

stopifnot(
  length(module_colors) == ncol(datExpr)
)

# 4. Create gene-module table

final_gene_modules <- data.frame(
  Gene = colnames(datExpr),
  Module = module_colors
)

# 5. Calculate module eigengenes

ME_list <- moduleEigengenes(
  datExpr,
  colors = module_colors
)

MEs <- orderMEs(
  ME_list$eigengenes
)

# 6. Calculate module membership

module_membership <- cor(
  datExpr,
  MEs,
  use = "pairwise.complete.obs"
)

# 7. Load metadata

sample_metadata <- read.csv(
  "metadata/sample_metadata.csv",
  row.names = 1
)

sample_metadata <- sample_metadata[
  rownames(datExpr),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(datExpr),
    rownames(sample_metadata)
  )
)

# 8. Encode treatment status

sample_metadata$Treatment_status <- ifelse(
  sample_metadata$Condition == "Treatment",
  1,
  0
)

# 9. Calculate gene significance

gene_significance <- cor(
  datExpr,
  sample_metadata["Treatment_status"],
  use = "pairwise.complete.obs"
)

gene_significance_pvalue <- corPvalueStudent(
  gene_significance,
  nSamples = nrow(datExpr)
)

# 10. Reconstruct adjacency using original settings

adjacency_matrix <- adjacency(
  datExpr,
  power = 8,
  type = "signed",
  corFnc = "bicor"
)

# 11. Calculate intramodular connectivity

intramodular_connectivity <- intramodularConnectivity(
  adjacency_matrix,
  colors = module_colors
)

connectivity_table <- data.frame(
  Gene = colnames(datExpr),
  intramodular_connectivity
)

# 12. Select module

selected_module <- "turquoise"

selected_ME_name <- paste0(
  "ME",
  selected_module
)

stopifnot(
  selected_ME_name %in% colnames(MEs)
)

# 13. Extract genes in selected module

module_genes <- colnames(datExpr)[
  module_colors == selected_module
]

# 14. Create candidate table

hub_gene_candidates <- data.frame(
  Gene = module_genes,
  Module = selected_module,
  kME = module_membership[
    module_genes,
    selected_ME_name
  ],
  GS = gene_significance[
    module_genes,
    1
  ],
  GS_pvalue = gene_significance_pvalue[
    module_genes,
    1
  ],
  kWithin = connectivity_table$kWithin[
    match(
      module_genes,
      connectivity_table$Gene
    )
  ]
)

# 15. Rank candidate genes

hub_gene_candidates <- hub_gene_candidates[
  order(
    -abs(hub_gene_candidates$kME),
    -hub_gene_candidates$kWithin
  ),
]

# 16. Save hub gene candidates

write.csv(
  hub_gene_candidates,
  "results/turquoise_hub_gene_candidates.csv",
  row.names = FALSE
)

# 17. Extract module adjacency

module_adjacency <- adjacency_matrix[
  module_genes,
  module_genes
]

diag(module_adjacency) <- 0

# 18. Select stronger connections

edge_threshold <- 0.10

edge_matrix <- module_adjacency

edge_matrix[
  edge_matrix < edge_threshold
] <- 0

# 19. Create edge list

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

# 20. Export edge list

write.csv(
  edge_list,
  "results/turquoise_module_edge_list.csv",
  row.names = FALSE
)

# 21. Create graph if edges are available

if (nrow(edge_list) > 0) {

  gene_graph <- graph_from_data_frame(
    edge_list,
    directed = FALSE
  )

  saveRDS(
    gene_graph,
    "results/turquoise_module_network.rds"
  )

} else {

  message(
    "No edges passed the selected threshold."
  )
}

# 22. Save complete analysis objects

saveRDS(
  list(
    module_membership = module_membership,
    gene_significance = gene_significance,
    connectivity = connectivity_table,
    hub_gene_candidates = hub_gene_candidates,
    module_adjacency = module_adjacency,
    edge_list = edge_list
  ),
  "results/WGCNA_hub_gene_analysis.rds"
)
```

**Important:** The adjacency settings in this example must match the network construction settings used in earlier chapters. Do not automatically reuse `power = 8` or `type = "signed"` unless those are the settings selected for the actual network. Also verify that the installed WGCNA version supports the chosen correlation arguments.

---

## 25. Common Errors and Troubleshooting

| Problem | Possible reason | Solution |
|---|---|---|
| Module membership contains missing values | Missing expression values or problematic eigengenes | Inspect the expression matrix and module assignments |
| Selected eigengene does not exist | Module is absent or named differently | Inspect `colnames(MEs)` |
| Connectivity calculation fails | Incorrect adjacency matrix or dimensions | Check gene ordering and matrix dimensions |
| Too many genes appear as hubs | Ranking threshold is too permissive | Compare kME and kWithin distributions |
| Network graph is too dense | Too many edges retained | Examine edge-weight distribution and justify thresholding |
| Network graph is empty | Threshold is too stringent or module has weak connections | Inspect adjacency values and threshold |
| Gene labels do not match nodes | Different gene ordering or identifiers | Match genes using explicit identifiers |
| Graph contains isolated nodes or components | Network is disconnected after thresholding | Examine connected components and threshold sensitivity |
| Hub rankings differ between analyses | Different network settings or sample composition | Record and compare network parameters |
| Cytoscape cannot map node attributes | Node identifiers do not match | Use identical gene identifiers in both files |

---

## 26. Best Practices

1. Calculate module membership using final module assignments.
2. Distinguish kME from intramodular connectivity.
3. Calculate gene significance using clearly defined biological traits.
4. Check sample and gene ordering before combining results.
5. Rank genes using more than one network measurement.
6. Avoid using one arbitrary cutoff to define every hub gene.
7. Use the original adjacency matrix for connectivity calculations.
8. Document any edge threshold used for visualisation.
9. Use module-specific networks when whole-network plots are too dense.
10. Treat hub genes as candidates rather than validated regulators.
11. Validate important candidates in independent datasets.
12. Keep network settings consistent across chapters and analyses.
13. Save node and edge tables for reproducibility.
14. Report the network definition used to identify hubs.

---

## 27. Key Concepts to Remember

| Term | Meaning |
|---|---|
| Hub gene | Gene with relatively high network connectivity |
| Module membership | Correlation between a gene and a module eigengene |
| kME | Abbreviation for module membership |
| Gene significance | Association between gene expression and a biological trait |
| Intramodular connectivity | Total connection strength within a module |
| kWithin | Within-module connectivity |
| Adjacency matrix | Matrix representing gene-gene connection weights |
| Edge | Connection between two network nodes |
| Node | Gene represented in a network |
| Degree | Number of connections associated with a node |
| Strength | Sum of edge weights connected to a node |
| Edge list | Table containing pairs of connected genes |
| Cytoscape | Software for network visualisation and analysis |

---

## 28. Chapter Summary

This chapter explained how to identify candidate hub genes and visualise gene co-expression networks.

The main topics included:

1. Hub gene concepts.
2. Module membership.
3. Gene significance.
4. Intramodular connectivity.
5. Candidate hub gene ranking.
6. Network adjacency.
7. Module-specific network extraction.
8. Edge thresholding.
9. Edge list generation.
10. Network visualisation using igraph.
11. Network export to Cytoscape.
12. Hub gene validation and interpretation.

The key principle is that highly connected genes within a biologically relevant module can be prioritised for further investigation.

However, network connectivity alone does not establish regulatory function or causality.

---

## 29. References and Documentation

### Software documentation

- WGCNA:
  https://cran.r-project.org/package=WGCNA

- igraph:
  https://r.igraph.org/

- Cytoscape:
  https://cytoscape.org/

- Cytoscape tutorials:
  https://tutorials.cytoscape.org/

### Important publications

- Langfelder P, Horvath S. (2008). WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics*, 9, 559.
  https://doi.org/10.1186/1471-2105-9-559

- Zhang B, Horvath S. (2005). A general framework for weighted gene co-expression network analysis. *Statistical Applications in Genetics and Molecular Biology*, 4(1).
  https://doi.org/10.2202/1544-6115.1128
