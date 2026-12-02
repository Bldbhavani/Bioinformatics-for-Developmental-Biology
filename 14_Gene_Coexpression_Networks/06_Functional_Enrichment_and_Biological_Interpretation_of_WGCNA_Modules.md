
# Chapter 06 — Functional Enrichment and Biological Interpretation of WGCNA Modules

## 1. Introduction

After identifying gene co-expression modules and determining their relationships with biological traits, the next step is to investigate their biological functions.

A WGCNA module may contain hundreds of genes. Examining every gene individually is time-consuming.

Functional enrichment analysis helps identify biological processes, molecular functions, cellular components and pathways that are overrepresented among the genes in a module.

For example, a module associated with embryonic developmental stage may contain genes involved in:

- Cell differentiation.
- Cell adhesion.
- Wnt signalling.
- BMP signalling.
- Extracellular matrix organisation.
- Cell migration.

These findings can help generate hypotheses about the biological processes represented by the module.

The main steps are:

1. Select a biologically relevant module.
2. Extract its genes.
3. Convert gene identifiers if necessary.
4. Perform Gene Ontology enrichment.
5. Perform pathway enrichment.
6. Correct for multiple testing.
7. Visualise enrichment results.
8. Interpret enriched functions in biological context.
9. Compare enrichment across modules.
10. Save reproducible results.

---

## 2. What Is Functional Enrichment Analysis?

Functional enrichment analysis identifies biological annotations that occur more frequently in a selected gene list than expected under a defined statistical background.

For example, suppose a module contains 200 genes.

Among these genes:

- 40 are associated with cell adhesion.
- 25 are associated with extracellular matrix organisation.
- 20 are associated with cell migration.

If these annotations occur more frequently than expected relative to an appropriate background, they may be considered enriched.

Enrichment analysis helps answer:

- What biological processes are represented in this module?
- Which signalling pathways are associated with the module?
- Are the genes related to a particular cellular function?
- Do the results support a biological hypothesis?

### Important distinction

Functional enrichment does not prove that a pathway is activated or inhibited.

It identifies overrepresentation of annotations among the selected genes.

---

## 3. Gene Ontology (GO)

Gene Ontology is a structured system for describing gene functions.

It contains three main categories.

### 3.1 Biological Process (BP)

Describes biological processes involving multiple molecular activities.

Examples:

- Cell differentiation.
- Cell migration.
- DNA repair.
- Embryonic development.
- Angiogenesis.
- Cell proliferation.

### 3.2 Molecular Function (MF)

Describes the molecular activities performed by gene products.

Examples:

- DNA binding.
- ATP binding.
- Receptor activity.
- Protein kinase activity.
- Transcription factor binding.

### 3.3 Cellular Component (CC)

Describes the cellular locations where gene products are found.

Examples:

- Nucleus.
- Cytoplasm.
- Plasma membrane.
- Mitochondrial matrix.
- Extracellular matrix.
- Endoplasmic reticulum.

### 3.4 Summary

| GO category | Main question | Example |
|---|---|---|
| Biological Process | What biological process is involved? | Cell migration |
| Molecular Function | What molecular activity is performed? | DNA binding |
| Cellular Component | Where does the gene product act? | Plasma membrane |

The three categories provide complementary information about gene function.

---

## 4. What Is GO Enrichment?

GO enrichment analysis examines whether a GO term is represented more frequently in a selected gene list than expected by chance.

For example:

A module contains 150 genes.

Suppose 30 genes are annotated to extracellular matrix organisation.

The enrichment method compares this proportion with the proportion of genes annotated to the same term in the background gene universe.

If the term is overrepresented, it may receive a significant enrichment p-value.

### 4.1 Overrepresentation analysis

A common approach is overrepresentation analysis (ORA).

ORA typically uses a statistical test such as the hypergeometric test.

The analysis asks whether the overlap between:

- The selected module genes.
- The genes annotated to a particular GO term.

is larger than expected under the null hypothesis.

### 4.2 Hypergeometric test

The hypergeometric test evaluates the probability of observing at least a particular number of overlapping genes by chance.

The calculation depends on:

- Total number of genes in the background.
- Number of genes associated with the GO term.
- Number of genes in the selected module.
- Number of overlapping genes.

The p-value is then adjusted for multiple testing.

---

## 5. Select a WGCNA Module

Functional enrichment is usually performed separately for each module.

For example, suppose the turquoise module has a strong association with treatment.

First, load the module assignments:

```r
module_data <- readRDS(
  "results/WGCNA_module_detection.rds"
)

module_colors <- module_data$final_modules

network_data <- readRDS(
  "results/WGCNA_network_construction.rds"
)

datExpr <- network_data$expression
```

Create a gene-to-module table:

```r
final_gene_modules <- data.frame(
  Gene = colnames(datExpr),
  Module = module_colors
)
```

Inspect module sizes:

```r
table(final_gene_modules$Module)
```

Select a module:

```r
selected_module <- "turquoise"
```

Extract its genes:

```r
module_genes <- final_gene_modules$Gene[
  final_gene_modules$Module == selected_module
]
```

Inspect the genes:

```r
head(module_genes)

length(module_genes)
```

These genes will be used for functional enrichment.

### Important

The selected module should be chosen based on the biological question and the module-trait results.

Do not select modules only because they contain many genes.

---

## 6. Understand Gene Identifiers

Functional enrichment tools require recognised gene identifiers.

Common identifier types include:

| Identifier | Description |
|---|---|
| Gene symbol | Common gene name, such as TP53 |
| Ensembl Gene ID | Stable identifier, such as ENSG00000141510 |
| Entrez Gene ID | NCBI Gene identifier |
| UniProt ID | Protein database identifier |

The identifier type depends on the organism and annotation resource.

For example:

- Human: `org.Hs.eg.db`
- Mouse: `org.Mm.eg.db`
- Rat: `org.Rn.eg.db`

### 6.1 Why identifier conversion is necessary

Some enrichment tools use Entrez Gene IDs as their default identifier type.

If the original expression matrix contains gene symbols or Ensembl IDs, conversion may be necessary.

### 6.2 Check the input identifiers

```r
head(module_genes)
```

Determine whether they represent:

- Gene symbols.
- Ensembl Gene IDs.
- Transcript IDs.
- Another identifier type.

Do not assume that every identifier is a gene-level identifier.

Transcript IDs may need to be mapped to their corresponding gene IDs before enrichment.

---

## 7. Install and Load Required R Packages

This chapter uses:

- `clusterProfiler` for functional enrichment.
- `org.Hs.eg.db` for human gene annotation.
- `org.Mm.eg.db` for mouse gene annotation.
- `enrichplot` for enrichment visualisation.
- `AnnotationDbi` for identifier mapping.

Install packages if necessary:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(
  c(
    "clusterProfiler",
    "enrichplot",
    "AnnotationDbi",
    "org.Hs.eg.db",
    "org.Mm.eg.db"
  )
)
```

Load the packages:

```r
library(clusterProfiler)
library(enrichplot)
library(AnnotationDbi)
```

For human data:

```r
library(org.Hs.eg.db)
```

For mouse data:

```r
library(org.Mm.eg.db)
```

Use the annotation package corresponding to the organism being studied.

Do not use human annotation for mouse genes or vice versa.

---

## 8. Convert Gene Symbols into Entrez IDs

The following example assumes that the selected module contains human gene symbols.

Use `bitr()` from clusterProfiler.

```r
gene_conversion <- bitr(
  module_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
```

Inspect the conversion:

```r
head(gene_conversion)
```

Check the number of successfully mapped genes:

```r
nrow(gene_conversion)

length(unique(gene_conversion$ENTREZID))
```

Extract unique Entrez IDs:

```r
entrez_genes <- unique(
  gene_conversion$ENTREZID
)
```

### 8.1 Understand identifier mapping

Not every gene symbol will necessarily map successfully.

Possible reasons include:

- Outdated gene symbols.
- Incorrect identifiers.
- Species mismatch.
- Missing annotation.
- Ambiguous mappings.
- Transcript-level identifiers supplied instead of gene-level identifiers.

Record the number of genes before and after conversion.

Do not silently discard mapping failures without reporting them.

### 8.2 Check mapping rate

```r
mapping_summary <- data.frame(
  Total_module_genes = length(module_genes),
  Successfully_mapped_symbols = length(
    unique(gene_conversion$SYMBOL)
  ),
  Unique_Entrez_IDs = length(entrez_genes)
)

mapping_summary
```

A high mapping rate is useful, but it does not guarantee that the input identifiers are biologically correct.

---

## 9. Define the Background Gene Universe

The background gene universe is the set of genes that could reasonably have been selected into the module.

This is an important part of enrichment analysis.

### 9.1 Why is the background important?

Suppose the original RNA-seq experiment measured 20,000 genes.

However, after expression filtering and network preparation, only 8,000 genes were included in WGCNA.

The module genes were selected from those 8,000 genes.

Using all genes in the genome as the background may introduce bias because genes that were never eligible for module assignment are included in the comparison.

### 9.2 Recommended background

For a WGCNA module, a defensible background is generally the set of genes that passed preprocessing and were eligible for module assignment.

If the network used 8,000 genes, the background should generally represent those 8,000 genes after appropriate identifier mapping.

### 9.3 Convert background genes

```r
background_genes <- colnames(datExpr)
```

For human gene symbols:

```r
background_conversion <- bitr(
  background_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
```

Extract unique background Entrez IDs:

```r
background_entrez <- unique(
  background_conversion$ENTREZID
)
```

Check the background size:

```r
length(background_entrez)
```

### Important

The selected module genes should be contained within the background universe.

```r
all(
  entrez_genes %in% background_entrez
)
```

If the result is `FALSE`, investigate the identifier mapping and gene filtering before continuing.

---

## 10. Perform GO Biological Process Enrichment

Use the `enrichGO()` function from clusterProfiler.

Example:

```r
ego_BP <- enrichGO(
  gene = entrez_genes,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)
```

### 10.1 Understand the arguments

| Argument | Purpose |
|---|---|
| `gene` | Selected module genes |
| `universe` | Background genes |
| `OrgDb` | Organism annotation database |
| `keyType` | Identifier type |
| `ont` | GO category |
| `pAdjustMethod` | Multiple-testing correction |
| `pvalueCutoff` | P-value threshold |
| `qvalueCutoff` | Q-value threshold |
| `readable` | Converts Entrez IDs into readable gene symbols where supported |

### 10.2 Select GO categories

The `ont` argument can be:

```r
ont = "BP"
```

For biological processes.

```r
ont = "MF"
```

For molecular functions.

```r
ont = "CC"
```

For cellular components.

```r
ont = "ALL"
```

For all three categories.

### 10.3 Inspect enrichment results

```r
head(
  as.data.frame(ego_BP)
)
```

Check whether any terms were enriched:

```r
if (is.null(ego_BP)) {
  message("No GO enrichment object was returned.")
} else {
  nrow(as.data.frame(ego_BP))
}
```

An empty result does not mean that the module has no biological function.

It may indicate that no term passed the selected statistical thresholds.

---

## 11. Perform GO Enrichment for All Three Categories

Run separate analyses for BP, MF and CC.

```r
ego_BP <- enrichGO(
  gene = entrez_genes,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)

ego_MF <- enrichGO(
  gene = entrez_genes,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)

ego_CC <- enrichGO(
  gene = entrez_genes,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)
```

Inspect the number of enriched terms:

```r
nrow(as.data.frame(ego_BP))

nrow(as.data.frame(ego_MF))

nrow(as.data.frame(ego_CC))
```

These are separate enrichment analyses.

When interpreting results across multiple modules and ontology categories, consider the overall multiple-testing burden rather than treating every analysis as an isolated experiment.

---

## 12. Understand GO Enrichment Results

The enrichment result generally contains columns such as:

| Column | Meaning |
|---|---|
| `ID` | GO term identifier |
| `Description` | GO term description |
| `GeneRatio` | Proportion of selected genes associated with the term |
| `BgRatio` | Proportion of background genes associated with the term |
| `pvalue` | Raw enrichment p-value |
| `p.adjust` | Multiple-testing adjusted p-value |
| `qvalue` | Estimated false discovery rate measure |
| `geneID` | Genes associated with the term |
| `Count` | Number of selected genes associated with the term |

Exact columns can depend on package version and analysis settings.

### 12.1 Inspect the result table

```r
GO_results <- as.data.frame(ego_BP)

head(GO_results)
```

Sort by adjusted p-value:

```r
GO_results <- GO_results[
  order(GO_results$p.adjust),
]
```

Inspect the strongest enriched terms:

```r
head(GO_results, 10)
```

### 12.2 Interpret GeneRatio

Suppose a module contains 100 successfully mapped genes.

If 20 genes are associated with a GO term, the GeneRatio may be represented as:

```text
20/100
```

This describes the proportion of selected genes associated with the term.

The actual denominator depends on the genes eligible for the enrichment calculation.

### 12.3 Interpret Count

Count indicates how many selected genes are associated with a particular GO term.

A large count does not automatically mean that the term is the most statistically enriched.

Interpret Count together with GeneRatio, background frequency and adjusted p-value.

---

## 13. Visualise GO Enrichment

Enrichment results are easier to interpret using graphical summaries.

The `enrichplot` package provides several useful visualisation functions.

### 13.1 Dot plot

```r
dotplot(
  ego_BP,
  showCategory = 15,
  title = "GO Biological Process Enrichment"
)
```

A dot plot commonly displays:

- GO term descriptions.
- Gene ratio.
- Number of genes.
- Adjusted significance.

The exact visual encoding depends on the plotting method and package version.

### 13.2 Bar plot

```r
barplot(
  ego_BP,
  showCategory = 15,
  title = "GO Biological Process Enrichment"
)
```

The bar plot provides a summary of the most enriched terms.

### 13.3 Save the plots

```r
png(
  "plots/turquoise_GO_BP_dotplot.png",
  width = 1400,
  height = 1000,
  res = 150
)

print(
  dotplot(
    ego_BP,
    showCategory = 15,
    title = "GO Biological Process Enrichment"
  )
)

dev.off()
```

### 13.4 Important visualisation note

If no GO terms pass the selected thresholds, the plotting functions may not produce a useful graph.

Inspect the result table first.

Avoid changing statistical thresholds simply to obtain a plot.

---

## 14. What Is KEGG Pathway Enrichment?

The Kyoto Encyclopedia of Genes and Genomes (KEGG) is a resource containing information about biological pathways.

KEGG enrichment analysis identifies pathways that are overrepresented among the selected genes.

Examples include:

- Wnt signalling pathway.
- MAPK signalling pathway.
- PI3K-Akt signalling pathway.
- TGF-beta signalling pathway.
- Cell cycle.
- Apoptosis.
- Focal adhesion.

Pathway enrichment can help identify biological systems represented within a module.

### 14.1 Perform KEGG enrichment

For human gene data:

```r
ekegg <- enrichKEGG(
  gene = entrez_genes,
  universe = background_entrez,
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20
)
```

For mouse data, the KEGG organism code is:

```r
organism = "mmu"
```

Check the current KEGG organism codes before analysing other species.

### 14.2 Inspect the results

```r
KEGG_results <- as.data.frame(ekegg)

head(KEGG_results)
```

Sort by adjusted p-value:

```r
KEGG_results <- KEGG_results[
  order(KEGG_results$p.adjust),
]
```

### 14.3 Visualise KEGG enrichment

```r
dotplot(
  ekegg,
  showCategory = 15,
  title = "KEGG Pathway Enrichment"
)
```

### Important considerations

KEGG access and organism support may change.

Gene identifiers must match the expected KEGG identifier format.

Check the current package documentation and pathway resource availability.

---

## 15. Reactome Pathway Enrichment

Reactome is another pathway database containing curated biological pathways.

It includes pathways related to:

- Signal transduction.
- DNA replication.
- Cell cycle.
- Metabolism.
- Immune system.
- Developmental biology.
- Cell-cell communication.

The `ReactomePA` package can be used for Reactome enrichment.

Install the package:

```r
BiocManager::install("ReactomePA")
```

Load it:

```r
library(ReactomePA)
```

Perform enrichment for human genes:

```r
reactome_results <- enrichPathway(
  gene = entrez_genes,
  universe = background_entrez,
  organism = "human",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)
```

Inspect results:

```r
head(
  as.data.frame(reactome_results)
)
```

Visualise:

```r
dotplot(
  reactome_results,
  showCategory = 15,
  title = "Reactome Pathway Enrichment"
)
```

The organism and identifier requirements should be checked against the installed ReactomePA version.

---

## 16. Compare Functional Enrichment Across Modules

Different WGCNA modules may represent different biological processes.

For example:

| Module | Possible biological interpretation |
|---|---|
| Turquoise | Cell adhesion and extracellular matrix |
| Blue | Metabolism and energy production |
| Brown | Cell cycle and proliferation |
| Yellow | Immune-related processes |

These are hypothetical examples, not predetermined meanings of module colours.

### 16.1 Repeat enrichment analysis for multiple modules

Create a list of modules:

```r
modules_to_analyse <- c(
  "turquoise",
  "blue",
  "brown"
)
```

Extract the genes for each module:

```r
module_gene_lists <- lapply(
  modules_to_analyse,
  function(module) {
    final_gene_modules$Gene[
      final_gene_modules$Module == module
    ]
  }
)

names(module_gene_lists) <- modules_to_analyse
```

Inspect the gene lists:

```r
lengths(module_gene_lists)
```

Each module should be analysed independently using the same appropriate background universe.

### 16.2 Why compare modules?

Comparing modules can reveal:

- Distinct biological processes.
- Shared pathways.
- Complementary functions.
- Potentially related developmental mechanisms.
- Different responses to treatment or developmental stage.

A module associated positively with treatment may represent a different biological process from one associated negatively with treatment.

---

## 17. Biological Interpretation of Enrichment Results

Enrichment results should be interpreted using biological knowledge and experimental context.

Consider a hypothetical module associated with embryonic developmental stage.

Suppose its enriched terms include:

- Cell adhesion.
- Extracellular matrix organisation.
- Cell migration.
- Regulation of cell differentiation.

These terms may suggest that the module is associated with tissue organisation and developmental remodelling.

However, enrichment does not prove that these processes are directly activated.

### 17.1 A systematic interpretation approach

For each module:

1. Identify its associated biological trait.
2. Examine its strongest enriched GO terms.
3. Examine relevant pathway results.
4. Identify genes contributing to the enriched terms.
5. Check whether several enriched terms describe related biology.
6. Compare results with known biology.
7. Identify unexpected findings.
8. Formulate testable hypotheses.

### 17.2 Avoid overinterpreting GO terms

GO databases contain hierarchical and overlapping annotations.

Several enriched terms may describe closely related biological processes.

For example:

- Cell adhesion.
- Biological adhesion.
- Cell-cell adhesion.
- Regulation of cell adhesion.

These terms may share many of the same genes.

They should not automatically be interpreted as four independent biological discoveries.

---

## 18. Examine Genes Contributing to Enriched Pathways

The `geneID` column identifies the genes associated with each enriched term.

For example:

```r
GO_results <- as.data.frame(ego_BP)

GO_results[
  ,
  c(
    "Description",
    "Count",
    "p.adjust",
    "geneID"
  )
]
```

Select a particular term:

```r
selected_GO_term <- GO_results[1, ]
```

Inspect its contributing genes:

```r
selected_GO_genes <- strsplit(
  selected_GO_term$geneID,
  "/"
)[[1]]

selected_GO_genes
```

If `readable = TRUE` was used, the identifiers may be gene symbols.

Otherwise, they may be Entrez IDs.

### Why examine contributing genes?

This helps determine whether the biological interpretation is supported by:

- Several genes with relevant functions.
- A small number of genes with broad annotations.
- Genes that are also highly associated with the module eigengene.
- Genes with independent evidence from previous studies.

Do not assume that every gene in a module contributes to every enriched term.

---

## 19. Reduce Redundant GO Terms

GO enrichment may return many overlapping terms.

Redundant terms make interpretation difficult.

The `simplify()` function can reduce redundancy among GO terms in a clusterProfiler enrichment result.

Example:

```r
ego_BP_simplified <- simplify(
  ego_BP,
  cutoff = 0.7,
  by = "p.adjust",
  select_fun = min,
  measure = "Wang"
)
```

### 19.1 Understand the parameters

| Parameter | Purpose |
|---|---|
| `cutoff` | Similarity threshold for removing redundant terms |
| `by` | Statistic used to select representative terms |
| `select_fun` | Function used to select the representative term |
| `measure` | Semantic similarity measure |

The value 0.7 is an example and should be assessed for the dataset.

The `simplify()` function is designed for GO enrichment objects.

It should not be applied indiscriminately to KEGG or Reactome results.

### 19.2 Plot simplified results

```r
dotplot(
  ego_BP_simplified,
  showCategory = 15,
  title = "Simplified GO Biological Process Enrichment"
)
```

The simplified output can be easier to interpret, but the original enrichment results should also be retained.

---

## 20. Export Functional Enrichment Results

Save the GO enrichment tables:

```r
write.csv(
  as.data.frame(ego_BP),
  "results/turquoise_GO_BP_enrichment.csv",
  row.names = FALSE
)

write.csv(
  as.data.frame(ego_MF),
  "results/turquoise_GO_MF_enrichment.csv",
  row.names = FALSE
)

write.csv(
  as.data.frame(ego_CC),
  "results/turquoise_GO_CC_enrichment.csv",
  row.names = FALSE
)
```

Save KEGG results:

```r
write.csv(
  as.data.frame(ekegg),
  "results/turquoise_KEGG_enrichment.csv",
  row.names = FALSE
)
```

Save Reactome results:

```r
write.csv(
  as.data.frame(reactome_results),
  "results/turquoise_Reactome_enrichment.csv",
  row.names = FALSE
)
```

Save enrichment objects:

```r
saveRDS(
  list(
    GO_BP = ego_BP,
    GO_MF = ego_MF,
    GO_CC = ego_CC,
    KEGG = ekegg,
    Reactome = reactome_results
  ),
  "results/turquoise_functional_enrichment.rds"
)
```

Keeping the original objects allows later inspection without repeating the enrichment calculations.

---

## 21. Complete Functional Enrichment Workflow

The following example assumes:

- The organism is human.
- Module identifiers are gene symbols.
- The WGCNA expression matrix contains gene symbols as column names.
- The selected module is turquoise.
- The selected module and background genes can be mapped to Entrez IDs.

For mouse data, replace the annotation database and KEGG organism code accordingly.

```r
# ==========================================
# WGCNA Functional Enrichment
# ==========================================

# 1. Load packages

library(WGCNA)
library(clusterProfiler)
library(enrichplot)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(ReactomePA)

# 2. Load WGCNA results

network_data <- readRDS(
  "results/WGCNA_network_construction.rds"
)

module_data <- readRDS(
  "results/WGCNA_module_detection.rds"
)

datExpr <- network_data$expression

module_colors <- module_data$final_modules

# 3. Create gene-module table

final_gene_modules <- data.frame(
  Gene = colnames(datExpr),
  Module = module_colors
)

# 4. Select module

selected_module <- "turquoise"

module_genes <- final_gene_modules$Gene[
  final_gene_modules$Module == selected_module
]

# 5. Define background

background_genes <- colnames(datExpr)

# 6. Convert module gene symbols

gene_conversion <- bitr(
  module_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

entrez_genes <- unique(
  gene_conversion$ENTREZID
)

# 7. Convert background gene symbols

background_conversion <- bitr(
  background_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

background_entrez <- unique(
  background_conversion$ENTREZID
)

# 8. Restrict module genes to mapped background

entrez_genes <- intersect(
  entrez_genes,
  background_entrez
)

# 9. Check mapped gene counts

cat(
  "Original module genes:",
  length(module_genes),
  "\n"
)

cat(
  "Mapped module genes:",
  length(entrez_genes),
  "\n"
)

cat(
  "Mapped background genes:",
  length(background_entrez),
  "\n"
)

# 10. GO Biological Process

ego_BP <- enrichGO(
  gene = entrez_genes,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)

# 11. GO Molecular Function

ego_MF <- enrichGO(
  gene = entrez_genes,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)

# 12. GO Cellular Component

ego_CC <- enrichGO(
  gene = entrez_genes,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)

# 13. KEGG enrichment

ekegg <- enrichKEGG(
  gene = entrez_genes,
  universe = background_entrez,
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20
)

# 14. Reactome enrichment

reactome_results <- enrichPathway(
  gene = entrez_genes,
  universe = background_entrez,
  organism = "human",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)

# 15. Convert results into data frames

GO_BP_table <- as.data.frame(ego_BP)

GO_MF_table <- as.data.frame(ego_MF)

GO_CC_table <- as.data.frame(ego_CC)

KEGG_table <- as.data.frame(ekegg)

Reactome_table <- as.data.frame(reactome_results)

# 16. Save result tables

write.csv(
  GO_BP_table,
  "results/turquoise_GO_BP.csv",
  row.names = FALSE
)

write.csv(
  GO_MF_table,
  "results/turquoise_GO_MF.csv",
  row.names = FALSE
)

write.csv(
  GO_CC_table,
  "results/turquoise_GO_CC.csv",
  row.names = FALSE
)

write.csv(
  KEGG_table,
  "results/turquoise_KEGG.csv",
  row.names = FALSE
)

write.csv(
  Reactome_table,
  "results/turquoise_Reactome.csv",
  row.names = FALSE
)

# 17. Save enrichment objects

saveRDS(
  list(
    GO_BP = ego_BP,
    GO_MF = ego_MF,
    GO_CC = ego_CC,
    KEGG = ekegg,
    Reactome = reactome_results
  ),
  "results/turquoise_enrichment_objects.rds"
)

# 18. Plot GO BP results when terms are available

if (!is.null(ego_BP) && nrow(GO_BP_table) > 0) {

  png(
    "plots/turquoise_GO_BP_dotplot.png",
    width = 1400,
    height = 1000,
    res = 150
  )

  print(
    dotplot(
      ego_BP,
      showCategory = 15,
      title = "Turquoise Module GO Biological Processes"
    )
  )

  dev.off()
}

# 19. Plot KEGG results when pathways are available

if (!is.null(ekegg) && nrow(KEGG_table) > 0) {

  png(
    "plots/turquoise_KEGG_dotplot.png",
    width = 1400,
    height = 1000,
    res = 150
  )

  print(
    dotplot(
      ekegg,
      showCategory = 15,
      title = "Turquoise Module KEGG Pathways"
    )
  )

  dev.off()
}
```

**Important:** This is an example workflow, not a guarantee that every enrichment database will return results. It assumes human gene symbols and suitable annotation coverage. For other organisms, use the correct annotation resources. Check the installed package versions and current database support before running the analysis.

---

## 22. Common Errors and Troubleshooting

| Problem | Possible reason | Solution |
|---|---|---|
| No genes map to Entrez IDs | Wrong identifier type or organism | Check gene identifiers and annotation database |
| Many genes fail identifier conversion | Outdated or ambiguous symbols | Inspect unmapped genes and annotation versions |
| No GO terms are enriched | Small module or weak enrichment | Examine module size, mapping and statistical power |
| KEGG returns an error | Identifier or online resource issue | Check Entrez IDs, organism code and current service availability |
| Enrichment results contain many similar terms | GO hierarchy and overlapping annotations | Use semantic similarity reduction |
| Unexpected pathways appear | Incorrect gene mapping or background selection | Review identifiers and background universe |
| Enrichment results differ between runs | Updated annotation databases or package versions | Record software and annotation versions |
| Plotting fails | No enriched terms or incompatible result object | Inspect the result table and package documentation |
| Background size is unexpectedly small | Many background genes failed mapping | Check identifier types and annotation coverage |

---

## 23. Best Practices

1. Perform enrichment separately for each selected module.
2. Use the correct organism annotation database.
3. Confirm gene identifier types before conversion.
4. Record identifier mapping success and failure.
5. Use an appropriate background gene universe.
6. Correct for multiple testing.
7. Examine gene counts and gene ratios alongside adjusted p-values.
8. Interpret GO, KEGG and Reactome results together.
9. Reduce redundant GO terms when necessary.
10. Examine the genes contributing to enriched terms.
11. Consider module-trait relationships when interpreting functions.
12. Avoid assigning biological meaning based only on module colour.
13. Do not equate enrichment with pathway activation.
14. Record package versions and annotation resources.
15. Validate important findings using independent datasets or experiments.

---

## 24. Key Concepts to Remember

| Term | Meaning |
|---|---|
| Functional enrichment | Identifying overrepresented biological annotations |
| Gene Ontology | Structured vocabulary describing gene functions |
| Biological Process | Biological activity or process |
| Molecular Function | Molecular activity performed by a gene product |
| Cellular Component | Cellular location of a gene product |
| ORA | Overrepresentation analysis |
| Hypergeometric test | Statistical test used in overrepresentation analysis |
| Background universe | Genes eligible for selection into the analysed gene list |
| Entrez ID | NCBI gene identifier |
| KEGG | Biological pathway database |
| Reactome | Curated biological pathway database |
| GeneRatio | Proportion of selected genes associated with an annotation |
| FDR | False discovery rate |
| Semantic similarity | Similarity between biological terms |
| Redundant GO terms | Overlapping or closely related annotations |

---

## 25. Chapter Summary

This chapter explained how to interpret WGCNA modules using functional enrichment analysis.

The main topics included:

1. Selecting biologically relevant modules.
2. Understanding gene identifiers.
3. Converting gene symbols into Entrez IDs.
4. Defining the background gene universe.
5. Gene Ontology enrichment.
6. Biological Process, Molecular Function and Cellular Component.
7. KEGG pathway enrichment.
8. Reactome pathway enrichment.
9. Interpreting enrichment results.
10. Visualising enriched terms.
11. Comparing modules.
12. Reducing redundant GO terms.
13. Examining genes contributing to enriched pathways.
14. Saving reproducible results.

The key principle is that functional enrichment helps translate a list of co-expressed genes into testable biological hypotheses.

Enrichment results provide functional clues, not direct evidence of pathway activation or causal regulation.

---

## 26. References and Documentation

### Software documentation

- clusterProfiler:
  https://bioconductor.org/packages/clusterProfiler/

- enrichplot:
  https://bioconductor.org/packages/enrichplot/

- ReactomePA:
  https://bioconductor.org/packages/ReactomePA/

- AnnotationDbi:
  https://bioconductor.org/packages/AnnotationDbi/

- Gene Ontology:
  https://geneontology.org/

- KEGG:
  https://www.genome.jp/kegg/

- Reactome:
  https://reactome.org/

### Important publications

- Yu G, Wang LG, Han Y, He QY. (2012). clusterProfiler: an R package for comparing biological themes among gene clusters. *OMICS: A Journal of Integrative Biology*, 16(5), 284–287.
  https://doi.org/10.1089/omi.2011.0118

- The Gene Ontology Consortium. (2021). The Gene Ontology resource: enriching a GOld mine. *Nucleic Acids Research*, 49(D1), D325–D334.
  https://doi.org/10.1093/nar/gkaa1113

- Fabregat A, et al. (2018). The Reactome Pathway Knowledgebase. *Nucleic Acids Research*, 46(D1), D649–D655.
  https://doi.org/10.1093/nar/gkx1132
