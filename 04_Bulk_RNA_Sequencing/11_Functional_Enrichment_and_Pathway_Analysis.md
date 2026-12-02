
# 11. Functional Enrichment and Pathway Analysis

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why functional enrichment analysis is performed after differential gene expression analysis.
- Understand Gene Ontology (GO), KEGG and Reactome databases.
- Distinguish Over-Representation Analysis (ORA) from Gene Set Enrichment Analysis (GSEA).
- Prepare upregulated and downregulated gene lists for enrichment analysis.
- Select an appropriate background gene universe.
- Convert gene identifiers for functional analysis.
- Perform GO enrichment analysis using clusterProfiler.
- Perform KEGG pathway enrichment analysis.
- Perform GSEA using ranked gene lists.
- Visualise enriched biological processes and pathways.
- Interpret enrichment results without overclaiming biological conclusions.
- Export pathway analysis results for further investigation.

---

## 2. Introduction to functional enrichment analysis

In Chapter 09, we identified differentially expressed genes using DESeq2.

In Chapter 10, we interpreted and visualised those genes.

The next question is:

**What biological functions or pathways are represented by these differentially expressed genes?**

For example, suppose an RNA-seq experiment identifies several genes associated with:

- Cell proliferation.
- Cell migration.
- Cell adhesion.
- Apoptosis.
- Immune response.
- Metabolism.
- Developmental signalling.

Instead of investigating every gene individually, functional enrichment analysis helps identify biological processes and pathways that are statistically over-represented or show coordinated changes.

### Overall workflow

```text
RNA-seq data
      |
      v
Differential expression analysis
      |
      v
DESeq2 results
      |
      v
Select or rank genes
      |
      v
Gene identifier conversion
      |
      v
Functional enrichment analysis
      |
      +----------------------+
      |                      |
      v                      v
Over-Representation      Gene Set Enrichment
Analysis (ORA)           Analysis (GSEA)
      |                      |
      v                      v
GO / KEGG / Reactome     GO / KEGG / Reactome
      |                      |
      +----------+-----------+
                 |
                 v
        Visualisation
                 |
                 v
      Biological interpretation
```

---

## 3. What is functional enrichment analysis?

Functional enrichment analysis is a statistical approach used to determine whether a particular biological function, process or pathway contains more genes from a selected gene list than would be expected by chance.

For example:

Suppose an RNA-seq experiment identifies 200 differentially expressed genes.

Among these genes:

- 35 are associated with cell-cycle regulation.
- 25 are associated with cell adhesion.
- 20 are associated with inflammatory signalling.

We can investigate whether these biological functions contain more genes than expected relative to an appropriate background gene set.

If a pathway contains more selected genes than expected, it may be statistically enriched.

### Why is this useful?

Functional enrichment analysis helps:

1. Summarise large gene lists.
2. Identify biological processes associated with an experimental condition.
3. Generate hypotheses about molecular mechanisms.
4. Compare biological responses between conditions.
5. Identify pathways for further experimental investigation.

### Important

Enrichment analysis does not prove that a pathway is activated, inhibited or directly responsible for a phenotype.

It identifies statistical relationships between the submitted genes and annotated biological functions.

---

## 4. Understanding Gene Ontology (GO)

Gene Ontology is a structured system used to describe gene products according to their biological roles.

GO contains three main categories.

### 4.1 Biological Process (BP)

Describes biological processes in which a gene product participates.

Examples:

- Cell proliferation.
- Cell differentiation.
- Apoptotic signalling.
- Embryonic development.
- Angiogenesis.
- Wound healing.
- Immune response.

### 4.2 Molecular Function (MF)

Describes the molecular activity of a gene product.

Examples:

- DNA binding.
- Protein kinase activity.
- Receptor binding.
- ATP binding.
- Transcription factor activity.

### 4.3 Cellular Component (CC)

Describes the cellular location or structure associated with a gene product.

Examples:

- Nucleus.
- Cytoplasm.
- Plasma membrane.
- Mitochondrial membrane.
- Extracellular matrix.
- Ribosome.

### Summary

| GO category | Main question | Example |
|---|---|---|
| BP | What biological process? | Cell migration |
| MF | What molecular activity? | Protein binding |
| CC | Where does it act? | Plasma membrane |

### Why analyse all three?

A gene may participate in a biological process, perform a particular molecular function and be located in a specific cellular component.

Using all three categories provides different perspectives on the same gene set.

---

## 5. Understanding pathway databases

Functional enrichment can be performed using different biological annotation resources.

### 5.1 Gene Ontology

GO describes biological processes, molecular functions and cellular components.

Website:

https://geneontology.org/

### 5.2 KEGG

KEGG (Kyoto Encyclopedia of Genes and Genomes) provides biological pathway information.

Examples include:

- Cell cycle.
- Apoptosis.
- Wnt signalling.
- MAPK signalling.
- PI3K-Akt signalling.
- Metabolic pathways.
- Cytokine signalling.

Website:

https://www.genome.jp/kegg/

### 5.3 Reactome

Reactome is a curated pathway database that describes biological reactions and pathways.

Examples include:

- Signal transduction.
- Cell-cycle regulation.
- DNA repair.
- Immune system pathways.
- Developmental signalling.

Website:

https://reactome.org/

### Comparison

| Database | Main focus |
|---|---|
| GO | Biological processes, molecular functions and cellular components |
| KEGG | Biological and metabolic pathways |
| Reactome | Curated biological reactions and pathways |

### Important

Different databases may contain overlapping pathways or use different pathway definitions.

A biological process may appear under several related terms.

Therefore, enrichment results should be interpreted using the underlying gene members and database definitions, not only the pathway name.

---

## 6. Two major approaches to enrichment analysis

There are two commonly used approaches:

1. Over-Representation Analysis (ORA).
2. Gene Set Enrichment Analysis (GSEA).

They answer related but different questions.

### 6.1 Over-Representation Analysis (ORA)

ORA investigates whether a selected group of genes contains more members of a particular biological category than expected by chance.

For example:

```text
All genes tested
       |
       v
Select significantly differentially expressed genes
       |
       v
Separate upregulated and downregulated genes
       |
       v
Test whether biological pathways
contain more selected genes than expected
```

ORA usually requires a selected gene list.

Example selection:

```r
padj < 0.05
```

It is useful when the analysis has a clearly defined gene-selection threshold.

### 6.2 Gene Set Enrichment Analysis (GSEA)

GSEA evaluates whether genes belonging to a biological pathway tend to occur near the top or bottom of a ranked gene list.

Unlike ORA, GSEA does not require selecting only significant genes before the analysis.

It uses a ranked list containing genes across the tested dataset.

For example:

```text
Highest positive statistical scores
          |
          v
Genes with positive changes
          |
          v
Genes with small or intermediate scores
          |
          v
Genes with negative changes
          |
          v
Lowest negative statistical scores
```

GSEA can detect coordinated changes across a group of genes even when individual genes do not pass a strict differential expression threshold.

### ORA versus GSEA

| Feature | ORA | GSEA |
|---|---|---|
| Input | Selected gene list | Ranked gene list |
| Requires significant-gene threshold | Usually yes | No |
| Uses gene ranking | No | Yes |
| Considers coordinated gene-set patterns | Through gene-set overlap | Through positions in ranked list |
| Common functions | `enrichGO()`, `enrichKEGG()` | `gseGO()`, `gseKEGG()` |

### When should you use each?

Use ORA when:

- You have a clearly defined list of significant genes.
- You want to examine upregulated and downregulated genes separately.
- You want to identify over-represented biological categories.

Use GSEA when:

- You want to use the complete ranked gene list.
- Many genes show modest expression changes.
- You do not want to rely only on a significance threshold.
- You want to investigate coordinated gene-set changes.

Both approaches can provide complementary information.

---

## 7. Understanding the background gene universe

One of the most important parts of ORA is selecting the correct background gene set.

The background gene universe is the set of genes that could reasonably have been selected in the experiment.

For RNA-seq, this is generally based on genes that were successfully tested for differential expression, rather than every gene in the genome.

### Example

Suppose:

- 20,000 genes were tested by DESeq2.
- 1,000 genes were identified as significantly differentially expressed.
- 200 genes are associated with a particular pathway.

The enrichment analysis should compare the selected genes against an appropriate background.

Using all genes in the genome when many were never measured or tested can introduce bias.

### Recommended approach

Use the genes that passed the relevant expression filtering and were included in the differential expression testing, then account for successful identifier mapping and annotation.

For the following examples, we will use the genes tested by DESeq2 as the starting background.

### Important

The background should reflect the genes that had a realistic opportunity to appear in the selected list.

The choice of background can substantially affect enrichment results.

---

## 8. Preparing the R environment

We will use the following R packages:

| Package | Purpose |
|---|---|
| `DESeq2` | Differential expression results |
| `clusterProfiler` | Functional enrichment and GSEA |
| `org.Hs.eg.db` | Human gene annotation |
| `enrichplot` | Visualisation of enrichment results |
| `AnnotationDbi` | Gene identifier annotation |
| `ggplot2` | Custom plots |
| `ReactomePA` | Reactome pathway analysis |

### Install BiocManager

```r
if (!require("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
```

### Install the required packages

```r
BiocManager::install(c(
    "DESeq2",
    "clusterProfiler",
    "org.Hs.eg.db",
    "enrichplot",
    "AnnotationDbi",
    "ReactomePA"
))
```

### Load the packages

```r
library(DESeq2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(AnnotationDbi)
library(ReactomePA)
library(ggplot2)
```

### Check package versions

```r
packageVersion("clusterProfiler")
packageVersion("DESeq2")
packageVersion("org.Hs.eg.db")
```

### Important: Organism-specific annotation

The examples in this chapter use human gene annotation.

For mouse experiments, use:

```r
BiocManager::install("org.Mm.eg.db")
```

Then load:

```r
library(org.Mm.eg.db)
```

Use an annotation database that matches the organism in your experiment.

---

## 9. Loading differential expression results

We will use the DESeq2 object generated in Chapter 09.

Set the working directory:

```r
setwd("~/Embryo_RNAseq")
```

Load the DESeq2 object:

```r
dds <- readRDS(
    "results/differential_expression/DESeq2_object.rds"
)
```

Extract the differential expression results:

```r
res <- results(
    dds,
    contrast = c("Condition", "Treated", "Control")
)
```

Convert the results into a data frame:

```r
res_df <- as.data.frame(res)
```

Inspect the data:

```r
head(res_df)
```

Check the column names:

```r
colnames(res_df)
```

Check the number of genes:

```r
nrow(res_df)
```

The results should contain columns such as:

```text
baseMean
log2FoldChange
lfcSE
stat
pvalue
padj
```

### Important

The examples assume:

- The condition column is named `Condition`.
- The control group is named `Control`.
- The treatment group is named `Treated`.

Change these names if your experimental metadata uses different labels.

---

## 10. Selecting upregulated and downregulated genes

For ORA, we first select genes based on the differential expression results.

### Upregulated genes

```r
upregulated <- subset(
    res_df,
    !is.na(padj) &
    padj < 0.05 &
    log2FoldChange > 0
)
```

### Downregulated genes

```r
downregulated <- subset(
    res_df,
    !is.na(padj) &
    padj < 0.05 &
    log2FoldChange < 0
)
```

### All significant genes

```r
significant_genes <- subset(
    res_df,
    !is.na(padj) &
    padj < 0.05
)
```

Check the number of genes:

```r
nrow(upregulated)
nrow(downregulated)
nrow(significant_genes)
```

### Important

Upregulated and downregulated genes should generally be analysed separately when the objective is to understand the direction of the experimental response.

Combining both groups into one ORA gene list can hide opposing biological patterns.

---

## 11. Converting gene identifiers

Many enrichment tools use Entrez Gene IDs as their default input.

However, RNA-seq results may contain Ensembl gene identifiers.

Example:

```text
ENSG00000141510
ENSG00000171862
ENSG00000139618
```

We need to convert these identifiers into the format required by the annotation database.

### Step 1: Inspect the identifiers

```r
head(rownames(res_df))
```

### Step 2: Remove Ensembl version suffixes if present

For example:

```text
ENSG00000141510.18
```

becomes:

```text
ENSG00000141510
```

Use:

```r
res_df$ENSEMBL <- sub(
    "\\.[0-9]+$",
    "",
    rownames(res_df)
)
```

### Step 3: Convert Ensembl IDs to Entrez IDs

```r
gene_mapping <- bitr(
    unique(res_df$ENSEMBL),
    fromType = "ENSEMBL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
)
```

Inspect the mapping:

```r
head(gene_mapping)
```

### Step 4: Check mapping success

```r
nrow(gene_mapping)
```

Calculate the proportion of identifiers mapped:

```r
mapping_rate <- nrow(gene_mapping) /
    length(unique(res_df$ENSEMBL))

mapping_rate
```

This is a simple mapping-rate estimate. If identifiers map to multiple Entrez IDs, the numerator can exceed the number of unique input identifiers.

### Important

Not every identifier will map successfully.

Possible reasons include:

- Outdated gene identifiers.
- Incorrect organism annotation.
- Version suffixes.
- Retired gene identifiers.
- Missing database annotations.
- Different identifier systems.

Always inspect mapping results before enrichment analysis.

---

## 12. Preparing the gene lists and background universe

We now need to connect the differential expression results to the converted Entrez identifiers.

### Step 1: Add Entrez identifiers to the results

```r
res_df$ENSEMBL <- sub(
    "\\.[0-9]+$",
    "",
    rownames(res_df)
)
```

Merge the mapping table:

```r
res_annotated <- merge(
    res_df,
    gene_mapping,
    by = "ENSEMBL",
    all = FALSE
)
```

Inspect:

```r
head(res_annotated)
```

### Step 2: Prepare the background gene universe

Use the Entrez IDs of genes that were included in the DESeq2 results and successfully mapped.

```r
gene_universe <- unique(
    res_annotated$ENTREZID
)
```

### Step 3: Prepare the upregulated gene list

```r
upregulated_entrez <- unique(
    res_annotated$ENTREZID[
        !is.na(res_annotated$padj) &
        res_annotated$padj < 0.05 &
        res_annotated$log2FoldChange > 0
    ]
)
```

### Step 4: Prepare the downregulated gene list

```r
downregulated_entrez <- unique(
    res_annotated$ENTREZID[
        !is.na(res_annotated$padj) &
        res_annotated$padj < 0.05 &
        res_annotated$log2FoldChange < 0
    ]
)
```

Check the sizes:

```r
length(gene_universe)
length(upregulated_entrez)
length(downregulated_entrez)
```

### Important: Duplicate mappings

Some gene identifiers can map to more than one annotation record.

For a standard ORA workflow, use unique Entrez IDs in the selected lists and background.

For GSEA, duplicate identifiers require additional care because the ranked vector must contain one score per identifier.

Do not simply remove duplicates without checking how the mapping was generated.

---

## 13. Gene Ontology enrichment analysis using ORA

We will now perform GO enrichment analysis using `enrichGO()` from clusterProfiler.

The function supports:

- Biological Process (BP).
- Molecular Function (MF).
- Cellular Component (CC).

### 13.1 Biological Process enrichment

```r
ego_bp_up <- enrichGO(
    gene = upregulated_entrez,
    universe = gene_universe,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    minGSSize = 10,
    maxGSSize = 500,
    readable = TRUE
)
```

Inspect the results:

```r
head(as.data.frame(ego_bp_up))
```

### 13.2 Molecular Function enrichment

```r
ego_mf_up <- enrichGO(
    gene = upregulated_entrez,
    universe = gene_universe,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "MF",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    readable = TRUE
)
```

### 13.3 Cellular Component enrichment

```r
ego_cc_up <- enrichGO(
    gene = upregulated_entrez,
    universe = gene_universe,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "CC",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    readable = TRUE
)
```

### 13.4 Analyse downregulated genes

The same analysis can be performed using the downregulated gene list.

```r
ego_bp_down <- enrichGO(
    gene = downregulated_entrez,
    universe = gene_universe,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    readable = TRUE
)
```

### Interpretation

The output contains enriched biological terms and statistics describing the overlap between the submitted genes and the annotated gene sets.

A significant GO term indicates that the submitted gene list contains more genes associated with that term than expected under the selected statistical background.

It does not demonstrate that the biological process is necessarily activated.

---

## 14. Understanding GO enrichment result columns

Convert the result object into a data frame:

```r
ego_df <- as.data.frame(ego_bp_up)
```

Inspect:

```r
head(ego_df)
```

Important columns include:

| Column | Meaning |
|---|---|
| `ID` | GO identifier |
| `Description` | Biological term |
| `GeneRatio` | Proportion of submitted genes associated with the term |
| `BgRatio` | Proportion of background genes associated with the term |
| `pvalue` | Unadjusted enrichment p-value |
| `p.adjust` | Multiple-testing adjusted p-value |
| `qvalue` | Estimated q-value |
| `geneID` | Genes contributing to the enrichment |
| `Count` | Number of submitted genes associated with the term |

### Understanding GeneRatio

Suppose:

```text
GeneRatio = 10/100
```

This means that 10 of the 100 submitted genes are associated with the biological term.

### Understanding BgRatio

Suppose:

```text
BgRatio = 200/15000
```

This means that 200 of the 15,000 background genes are associated with that term.

### Why are both important?

GeneRatio describes the proportion within the selected gene list.

BgRatio describes the proportion within the background.

Enrichment testing evaluates whether the observed overlap is greater than expected.

### Important

A pathway with a large gene count is not automatically more statistically significant or more biologically important.

Consider the adjusted p-value, gene ratio, background ratio, pathway size and contributing genes together.

---

## 15. KEGG pathway enrichment analysis

KEGG enrichment identifies pathways that contain more genes from the selected list than expected.

We will use `enrichKEGG()`.

### Important

The following example uses human Entrez identifiers and the KEGG organism code `hsa`.

Other organisms require their corresponding supported KEGG organism code.

### 15.1 Analyse upregulated genes

```r
ekegg_up <- enrichKEGG(
    gene = upregulated_entrez,
    universe = gene_universe,
    organism = "hsa",
    keyType = "ncbi-geneid",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    minGSSize = 10,
    maxGSSize = 500
)
```

Inspect the results:

```r
head(as.data.frame(ekegg_up))
```

### 15.2 Analyse downregulated genes

```r
ekegg_down <- enrichKEGG(
    gene = downregulated_entrez,
    universe = gene_universe,
    organism = "hsa",
    keyType = "ncbi-geneid",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05
)
```

Inspect:

```r
head(as.data.frame(ekegg_down))
```

### Interpretation

KEGG results may identify pathways related to:

- Cell cycle.
- Apoptosis.
- MAPK signalling.
- Wnt signalling.
- PI3K-Akt signalling.
- Metabolism.
- Immune signalling.

These are examples of pathway categories, not expected results from every experiment.

### Important

KEGG annotations and identifier mappings may change over time.

Record the analysis date, package version and organism used.

---

## 16. Gene Set Enrichment Analysis (GSEA)

ORA requires a selected gene list.

GSEA instead uses a ranked list containing genes across the dataset.

This allows the analysis to examine whether genes belonging to a pathway tend to occur towards one end of the ranked list.

### Why use GSEA?

Imagine a biological pathway containing 100 genes.

Only a few genes may pass the adjusted p-value threshold, but many pathway genes may show small expression changes in the same direction.

ORA may not identify the pathway because too few genes passed the selection threshold.

GSEA can detect coordinated patterns across the ranked genes.

### GSEA workflow

```text
DESeq2 results
      |
      v
Select a ranking statistic
      |
      v
Rank all tested genes
      |
      v
Match genes to pathway annotations
      |
      v
Calculate enrichment score
      |
      v
Assess statistical significance
      |
      v
Adjust for multiple testing
      |
      v
Interpret enriched gene sets
```

---

## 17. Preparing a ranked gene list for GSEA

GSEA requires a named numeric vector.

The names should be gene identifiers and the values should be ranking statistics.

For DESeq2, the Wald test statistic (`stat`) is commonly used.

It includes information about both the estimated effect and its uncertainty.

### Step 1: Prepare the ranked data

```r
gsea_df <- res_annotated[
    !is.na(res_annotated$stat) &
    !is.na(res_annotated$ENTREZID),
]
```

### Step 2: Sort by absolute test statistic

When multiple Ensembl identifiers map to the same Entrez identifier, retain one representative record.

Here, we retain the record with the largest absolute Wald statistic.

```r
gsea_df <- gsea_df[
    order(
        abs(gsea_df$stat),
        decreasing = TRUE
    ),
]
```

Remove duplicated Entrez identifiers:

```r
gsea_df <- gsea_df[
    !duplicated(gsea_df$ENTREZID),
]
```

### Step 3: Create the ranked vector

```r
gene_list <- gsea_df$stat

names(gene_list) <- gsea_df$ENTREZID
```

Sort in decreasing order:

```r
gene_list <- sort(
    gene_list,
    decreasing = TRUE
)
```

Inspect:

```r
head(gene_list)
tail(gene_list)
```

### Important

- Positive Wald statistics generally indicate higher expression in the first condition of the contrast.
- Negative Wald statistics generally indicate lower expression in the first condition.
- The ranked vector must be numeric.
- The names must contain valid gene identifiers.
- Each identifier should appear only once.

Do not rank genes alphabetically or use the adjusted p-value alone as the GSEA ranking statistic.

---

## 18. Performing GSEA using Gene Ontology

We will use `gseGO()`.

### Run Biological Process GSEA

```r
gsea_go_bp <- gseGO(
    geneList = gene_list,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    minGSSize = 10,
    maxGSSize = 500,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    verbose = FALSE
)
```

Inspect:

```r
head(as.data.frame(gsea_go_bp))
```

### Run Molecular Function GSEA

```r
gsea_go_mf <- gseGO(
    geneList = gene_list,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "MF",
    minGSSize = 10,
    maxGSSize = 500,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    verbose = FALSE
)
```

### Run Cellular Component GSEA

```r
gsea_go_cc <- gseGO(
    geneList = gene_list,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "CC",
    minGSSize = 10,
    maxGSSize = 500,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    verbose = FALSE
)
```

### Understanding GSEA results

Important columns include:

| Column | Meaning |
|---|---|
| `ID` | Gene set identifier |
| `Description` | Biological term |
| `setSize` | Number of genes in the tested gene set |
| `enrichmentScore` | Enrichment score |
| `NES` | Normalised enrichment score |
| `pvalue` | Unadjusted p-value |
| `p.adjust` | Adjusted p-value |
| `qvalue` | Estimated q-value |
| `core_enrichment` | Leading-edge genes contributing to the enrichment |

### Understanding NES

NES stands for Normalised Enrichment Score.

It adjusts the enrichment score to account for differences in gene-set size and other aspects of the permutation-based null distribution.

In a ranked list where positive statistics represent higher expression in Treated:

- Positive NES indicates enrichment towards the positive end of the ranked list.
- Negative NES indicates enrichment towards the negative end.

The interpretation depends on the direction of the original contrast and ranking statistic.

### Important

A positive NES does not automatically prove that a pathway is activated.

It indicates that genes in the set tend to be enriched towards the positive end of the ranking.

---

## 19. KEGG pathway analysis using GSEA

We can also perform GSEA using KEGG pathways.

```r
gsea_kegg <- gseKEGG(
    geneList = gene_list,
    organism = "hsa",
    keyType = "ncbi-geneid",
    minGSSize = 10,
    maxGSSize = 500,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    verbose = FALSE
)
```

Inspect:

```r
head(as.data.frame(gsea_kegg))
```

The result can be used to identify pathways whose genes tend to occur towards the positive or negative ends of the ranked list.

---

## 20. Reactome pathway enrichment analysis

Reactome is another pathway resource that can be used to investigate biological reactions and pathways.

We will use `ReactomePA`.

### Install and load the package

```r
BiocManager::install("ReactomePA")
```

```r
library(ReactomePA)
```

### ORA using upregulated genes

```r
reactome_up <- enrichPathway(
    gene = upregulated_entrez,
    universe = gene_universe,
    organism = "human",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    readable = TRUE
)
```

Inspect:

```r
head(as.data.frame(reactome_up))
```

### ORA using downregulated genes

```r
reactome_down <- enrichPathway(
    gene = downregulated_entrez,
    universe = gene_universe,
    organism = "human",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    readable = TRUE
)
```

### Interpretation

Reactome can provide a more detailed view of curated biological reactions and pathways.

It can be particularly useful when investigating:

- Signal transduction.
- Cell-cycle regulation.
- DNA repair.
- Immune signalling.
- Developmental pathways.
- Metabolic reactions.

---

## 21. Visualising enrichment results

Enrichment analysis produces tables, but visualisation makes it easier to compare biological terms.

The `enrichplot` package provides several visualisation functions.

### 21.1 Bar plot

A bar plot displays the most enriched terms.

```r
barplot(
    ego_bp_up,
    showCategory = 15,
    title = "Top enriched biological processes"
)
```

Interpretation:

- Each bar represents an enriched biological term.
- Bar length commonly represents the number of genes associated with the term.
- The plot displays the selected top categories.

### 21.2 Dot plot

A dot plot displays enrichment statistics and gene counts.

```r
dotplot(
    ego_bp_up,
    showCategory = 15,
    title = "GO Biological Process Enrichment"
)
```

Common visual elements:

- Y-axis: biological terms.
- X-axis: gene ratio.
- Dot size: number of genes.
- Dot colour: adjusted p-value.

The exact visual mapping depends on the plotting function and its settings.

### 21.3 Visualise downregulated gene enrichment

```r
dotplot(
    ego_bp_down,
    showCategory = 15,
    title = "Downregulated Gene Enrichment"
)
```

### 21.4 Visualise KEGG enrichment

```r
dotplot(
    ekegg_up,
    showCategory = 15,
    title = "KEGG Pathway Enrichment"
)
```

### 21.5 Visualise GSEA results

```r
dotplot(
    gsea_go_bp,
    showCategory = 15,
    title = "GO GSEA Results"
)
```

---

## 22. Enrichment map and pathway relationships

Several enriched terms may be biologically related.

For example:

- Cell migration.
- Regulation of cell motility.
- Cell-substrate adhesion.
- Extracellular matrix organisation.

These terms may share many genes.

An enrichment map helps visualise relationships between enriched terms.

### Create an enrichment map

```r
ego_bp_up <- pairwise_termsim(
    ego_bp_up
)
```

Generate the map:

```r
emapplot(
    ego_bp_up,
    showCategory = 30
)
```

### Interpretation

In an enrichment map:

- Each node represents an enriched term.
- Connections represent similarity between terms.
- Closely connected terms may share genes or related annotations.
- Clusters may represent broader biological themes.

### Important

Closely related GO terms are not necessarily independent biological discoveries.

Interpret clusters as related annotations rather than automatically counting each term as a separate mechanism.

---

## 23. GSEA enrichment plots

GSEA enrichment plots show how genes from a selected gene set are distributed across the ranked gene list.

Select an enriched pathway from the results:

```r
gsea_results_df <- as.data.frame(gsea_go_bp)

head(gsea_results_df)
```

Choose a pathway identifier from the actual results:

```r
pathway_id <- gsea_results_df$ID[1]
```

Generate the enrichment plot:

```r
gseaplot2(
    gsea_go_bp,
    geneSetID = pathway_id,
    title = gsea_results_df$Description[1]
)
```

### Understanding the plot

A typical GSEA plot contains:

1. Enrichment score curve.
2. Positions of genes belonging to the selected gene set.
3. Ranked gene-list metric.

The enrichment score curve indicates whether the gene set is concentrated towards the positive or negative end of the ranked list.

The leading-edge genes are the subset that contributes most strongly to the enrichment signal.

### Important

The first result is not automatically the most biologically important pathway.

Inspect the adjusted p-value, NES, gene-set size and contributing genes.

---

## 24. Understanding multiple-testing correction

Functional enrichment analysis may test hundreds or thousands of biological terms.

This creates a multiple-testing problem.

If many pathways are tested, some may appear significant by chance.

Therefore, adjusted p-values are important.

A common method is the Benjamini-Hochberg procedure.

In clusterProfiler:

```r
pAdjustMethod = "BH"
```

This controls the false discovery rate under the assumptions of the procedure.

### Common interpretation

```text
p.adjust < 0.05
```

indicates that the enrichment term passes the selected adjusted p-value threshold.

### Important

Do not report only the unadjusted p-value.

Always inspect and report the adjusted p-value used in the analysis.

---

## 25. Reducing redundant enrichment terms

GO enrichment can return many related biological terms.

For example, a list may contain several terms associated with:

- Cell migration.
- Regulation of cell migration.
- Positive regulation of cell migration.
- Regulation of cell motility.

These terms may overlap substantially.

The `simplify()` function can help reduce redundant GO terms.

```r
ego_bp_simplified <- simplify(
    ego_bp_up,
    cutoff = 0.7,
    by = "p.adjust",
    select_fun = min
)
```

Inspect:

```r
head(as.data.frame(ego_bp_simplified))
```

Visualise:

```r
dotplot(
    ego_bp_simplified,
    showCategory = 15
)
```

### Important

Simplification removes redundant terms based on semantic similarity.

It should not be interpreted as proof that the remaining terms are the only biologically relevant processes.

Retain the original enrichment results for transparency.

---

## 26. Comparing upregulated and downregulated pathways

Analysing upregulated and downregulated genes separately can help identify differences in biological patterns.

For example:

| Gene group | Possible enriched processes |
|---|---|
| Upregulated genes | Cell proliferation, DNA replication |
| Downregulated genes | Cell differentiation, metabolic processes |

These are illustrative examples, not predetermined results.

### Compare the two result tables

```r
up_go_results <- as.data.frame(
    ego_bp_up
)

down_go_results <- as.data.frame(
    ego_bp_down
)
```

Inspect the top terms:

```r
head(up_go_results)
head(down_go_results)
```

### Important

A pathway enriched among upregulated genes and a pathway enriched among downregulated genes may have related names but represent different gene-level patterns.

Do not assume that the pathway is activated or inhibited solely from the enrichment result.

Inspect the contributing genes and their expression directions.

---

## 27. Exporting enrichment results

Save enrichment results as CSV files.

### Export GO Biological Process results

```r
write.csv(
    as.data.frame(ego_bp_up),
    "results/enrichment/GO_BP_upregulated.csv",
    row.names = FALSE
)
```

### Export downregulated GO results

```r
write.csv(
    as.data.frame(ego_bp_down),
    "results/enrichment/GO_BP_downregulated.csv",
    row.names = FALSE
)
```

### Export KEGG results

```r
write.csv(
    as.data.frame(ekegg_up),
    "results/enrichment/KEGG_upregulated.csv",
    row.names = FALSE
)
```

### Export GSEA results

```r
write.csv(
    as.data.frame(gsea_go_bp),
    "results/enrichment/GSEA_GO_BP.csv",
    row.names = FALSE
)
```

### Save enrichment objects

Saving the R objects allows us to inspect and visualise the results again without repeating the enrichment calculations.

```r
saveRDS(
    ego_bp_up,
    "results/enrichment/GO_BP_upregulated.rds"
)
```

```r
saveRDS(
    gsea_go_bp,
    "results/enrichment/GSEA_GO_BP.rds"
)
```

---

## 28. Saving enrichment plots

### Save a GO dot plot

```r
p <- dotplot(
    ego_bp_up,
    showCategory = 15,
    title = "GO Biological Process Enrichment"
)

ggsave(
    "results/enrichment/GO_BP_dotplot.pdf",
    plot = p,
    width = 9,
    height = 7
)
```

### Save a KEGG dot plot

```r
p_kegg <- dotplot(
    ekegg_up,
    showCategory = 15,
    title = "KEGG Pathway Enrichment"
)

ggsave(
    "results/enrichment/KEGG_dotplot.pdf",
    plot = p_kegg,
    width = 9,
    height = 7
)
```

### Save a GSEA plot

```r
pdf(
    "results/enrichment/GSEA_enrichment_plot.pdf",
    width = 9,
    height = 7
)

gseaplot2(
    gsea_go_bp,
    geneSetID = pathway_id,
    title = gsea_results_df$Description[1]
)

dev.off()
```

---

## 29. Complete functional enrichment analysis script

Save the following script as:

```text
scripts/Functional_enrichment_analysis.R
```

This example assumes human Ensembl gene identifiers and a two-condition DESeq2 analysis.

For another organism, change the annotation package and identifier settings accordingly.

```r
# --------------------------------------------------
# Functional Enrichment and Pathway Analysis
# --------------------------------------------------


# 1. Set working directory

setwd("~/Embryo_RNAseq")


# 2. Load packages

library(DESeq2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(AnnotationDbi)
library(ReactomePA)
library(ggplot2)


# 3. Create output directory

dir.create(
    "results/enrichment",
    recursive = TRUE,
    showWarnings = FALSE
)


# 4. Load DESeq2 object

dds <- readRDS(
    "results/differential_expression/DESeq2_object.rds"
)


# 5. Extract differential expression results

res <- results(
    dds,
    contrast = c("Condition", "Treated", "Control")
)

res_df <- as.data.frame(res)


# 6. Add Ensembl identifiers

res_df$ENSEMBL <- sub(
    "\\.[0-9]+$",
    "",
    rownames(res_df)
)


# 7. Convert Ensembl IDs to Entrez IDs

gene_mapping <- bitr(
    unique(res_df$ENSEMBL),
    fromType = "ENSEMBL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
)


# 8. Merge annotation with DESeq2 results

res_annotated <- merge(
    res_df,
    gene_mapping,
    by = "ENSEMBL",
    all = FALSE
)


# 9. Prepare background gene universe

gene_universe <- unique(
    res_annotated$ENTREZID
)


# 10. Identify upregulated genes

upregulated_entrez <- unique(
    res_annotated$ENTREZID[
        !is.na(res_annotated$padj) &
        res_annotated$padj < 0.05 &
        res_annotated$log2FoldChange > 0
    ]
)


# 11. Identify downregulated genes

downregulated_entrez <- unique(
    res_annotated$ENTREZID[
        !is.na(res_annotated$padj) &
        res_annotated$padj < 0.05 &
        res_annotated$log2FoldChange < 0
    ]
)


# 12. Check gene-list sizes

cat("Background genes:", length(gene_universe), "\n")

cat("Upregulated genes:", length(upregulated_entrez), "\n")

cat("Downregulated genes:", length(downregulated_entrez), "\n")


# 13. GO Biological Process enrichment
# Upregulated genes

ego_bp_up <- enrichGO(
    gene = upregulated_entrez,
    universe = gene_universe,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    readable = TRUE
)


# 14. GO Biological Process enrichment
# Downregulated genes

ego_bp_down <- enrichGO(
    gene = downregulated_entrez,
    universe = gene_universe,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    readable = TRUE
)


# 15. KEGG enrichment
# Upregulated genes

ekegg_up <- enrichKEGG(
    gene = upregulated_entrez,
    universe = gene_universe,
    organism = "hsa",
    keyType = "ncbi-geneid",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05
)


# 16. Prepare ranked list for GSEA

gsea_df <- res_annotated[
    !is.na(res_annotated$stat) &
    !is.na(res_annotated$ENTREZID),
]

gsea_df <- gsea_df[
    order(
        abs(gsea_df$stat),
        decreasing = TRUE
    ),
]

gsea_df <- gsea_df[
    !duplicated(gsea_df$ENTREZID),
]


gene_list <- gsea_df$stat

names(gene_list) <- gsea_df$ENTREZID

gene_list <- sort(
    gene_list,
    decreasing = TRUE
)


# 17. GO GSEA

gsea_go_bp <- gseGO(
    geneList = gene_list,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    minGSSize = 10,
    maxGSSize = 500,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    verbose = FALSE
)


# 18. KEGG GSEA

gsea_kegg <- gseKEGG(
    geneList = gene_list,
    organism = "hsa",
    keyType = "ncbi-geneid",
    minGSSize = 10,
    maxGSSize = 500,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    verbose = FALSE
)


# 19. Export enrichment tables

write.csv(
    as.data.frame(ego_bp_up),
    "results/enrichment/GO_BP_upregulated.csv",
    row.names = FALSE
)

write.csv(
    as.data.frame(ego_bp_down),
    "results/enrichment/GO_BP_downregulated.csv",
    row.names = FALSE
)

write.csv(
    as.data.frame(ekegg_up),
    "results/enrichment/KEGG_upregulated.csv",
    row.names = FALSE
)

write.csv(
    as.data.frame(gsea_go_bp),
    "results/enrichment/GSEA_GO_BP.csv",
    row.names = FALSE
)

write.csv(
    as.data.frame(gsea_kegg),
    "results/enrichment/GSEA_KEGG.csv",
    row.names = FALSE
)


# 20. Save enrichment objects

saveRDS(
    ego_bp_up,
    "results/enrichment/GO_BP_upregulated.rds"
)

saveRDS(
    ego_bp_down,
    "results/enrichment/GO_BP_downregulated.rds"
)

saveRDS(
    gsea_go_bp,
    "results/enrichment/GSEA_GO_BP.rds"
)


# 21. Generate GO dot plot

p_go <- dotplot(
    ego_bp_up,
    showCategory = 15,
    title = "GO Biological Process Enrichment"
)

ggsave(
    "results/enrichment/GO_BP_dotplot.pdf",
    plot = p_go,
    width = 9,
    height = 7
)


# 22. Generate KEGG dot plot

p_kegg <- dotplot(
    ekegg_up,
    showCategory = 15,
    title = "KEGG Pathway Enrichment"
)

ggsave(
    "results/enrichment/KEGG_dotplot.pdf",
    plot = p_kegg,
    width = 9,
    height = 7
)


# 23. Generate GSEA dot plot

p_gsea <- dotplot(
    gsea_go_bp,
    showCategory = 15,
    title = "GO GSEA Results"
)

ggsave(
    "results/enrichment/GSEA_GO_BP_dotplot.pdf",
    plot = p_gsea,
    width = 9,
    height = 7
)


# 24. Save the ranked gene list

write.csv(
    data.frame(
        ENTREZID = names(gene_list),
        Ranking_statistic = as.numeric(gene_list)
    ),
    "results/enrichment/GSEA_ranked_gene_list.csv",
    row.names = FALSE
)


# --------------------------------------------------
# End of functional enrichment analysis
# --------------------------------------------------
```

### Before running the complete script

Confirm that:

- Chapter 09 DESeq2 analysis has been completed.
- The DESeq2 object exists.
- The organism annotation package matches your experiment.
- The gene identifiers are compatible with the annotation database.
- The experimental condition names match the contrast.
- The required packages are installed.
- The output directory can be created.

If the analysis returns no enriched terms, inspect the number of mapped genes, the selected gene-list size, the background universe and the gene-set size limits before changing statistical thresholds.

---

## 30. Common errors and troubleshooting

### Error 1: No gene IDs are mapped

Possible causes:

- Incorrect identifier type.
- Wrong organism annotation.
- Ensembl version suffixes.
- Outdated identifiers.

Check:

```r
head(rownames(res_df))
```

Check supported key types:

```r
keytypes(org.Hs.eg.db)
```

### Error 2: No enriched terms are returned

Possible causes:

- Too few selected genes.
- No overlap with the annotation database.
- Incorrect background universe.
- Identifier mapping problems.
- Gene-set size restrictions.
- No terms pass the selected statistical thresholds.

Inspect:

```r
length(upregulated_entrez)
length(gene_universe)
```

### Error 3: GSEA returns no significant pathways

Check:

- Whether the ranked vector is numeric.
- Whether gene identifiers are valid.
- Whether identifiers are duplicated.
- Whether the gene list is sorted.
- Whether enough genes overlap with the pathway database.
- Whether the gene-set size limits are appropriate.

Inspect:

```r
head(gene_list)
tail(gene_list)
```

Check duplicate identifiers:

```r
anyDuplicated(names(gene_list))
```

### Error 4: Incorrect organism mapping

If the experiment uses mouse genes, do not use human annotation.

Use the appropriate organism database.

For example:

```r
library(org.Mm.eg.db)
```

### Error 5: Too many related GO terms

Use:

```r
simplify()
```

to reduce redundant GO terms.

Retain the original results as well.

### Error 6: Enrichment results are difficult to interpret

Inspect the genes contributing to each enriched term.

For example:

```r
head(as.data.frame(ego_bp_up)$geneID)
```

Look at the gene members, their expression changes and their known biological functions.

Do not interpret a pathway based only on its name.

---

## 31. Best practices for functional enrichment analysis

1. Use the correct organism-specific annotation database.
2. Check gene identifier formats before analysis.
3. Retain original stable gene identifiers.
4. Use an appropriate background gene universe.
5. Analyse upregulated and downregulated genes separately when using ORA.
6. Consider GSEA when a complete ranked gene list is available.
7. Use adjusted p-values when reporting enriched terms.
8. Record the annotation database and software versions.
9. Inspect genes contributing to each enriched pathway.
10. Avoid interpreting enrichment as direct evidence of pathway activation.
11. Check for redundant or overlapping biological terms.
12. Retain the original enrichment results before simplification.
13. Avoid selecting pathways solely because their names appear relevant to the research question.
14. Compare findings with independent biological evidence.
15. Report the method, background, thresholds and identifier mapping procedure.

---

## 32. Recommended project organisation

After completing functional enrichment analysis, organise the results as follows:

```text
Bulk_RNA_Seq/
│
├── data/
│   └── ...
│
├── results/
│   │
│   ├── differential_expression/
│   │   ├── DESeq2_all_results.csv
│   │   ├── DESeq2_significant_genes.csv
│   │   └── DESeq2_object.rds
│   │
│   └── enrichment/
│       │
│       ├── GO_BP_upregulated.csv
│       ├── GO_BP_downregulated.csv
│       ├── KEGG_upregulated.csv
│       ├── GSEA_GO_BP.csv
│       ├── GSEA_KEGG.csv
│       ├── GSEA_ranked_gene_list.csv
│       │
│       ├── GO_BP_upregulated.rds
│       ├── GO_BP_downregulated.rds
│       ├── GSEA_GO_BP.rds
│       │
│       ├── GO_BP_dotplot.pdf
│       ├── KEGG_dotplot.pdf
│       └── GSEA_GO_BP_dotplot.pdf
│
└── scripts/
    ├── DESeq2_analysis.R
    ├── DGE_results_visualisation.R
    └── Functional_enrichment_analysis.R
```

---

## 33. Chapter summary

In this chapter, we covered:

- Functional enrichment analysis.
- Gene Ontology and its three categories.
- KEGG and Reactome pathway databases.
- Over-Representation Analysis (ORA).
- Gene Set Enrichment Analysis (GSEA).
- Background gene universe selection.
- Gene identifier conversion.
- GO enrichment analysis.
- KEGG pathway enrichment.
- GSEA using ranked gene lists.
- Enrichment plots and pathway visualisation.
- Redundant GO term reduction.
- Interpretation of enrichment statistics.
- Exporting and organising enrichment results.

The main outcome is the ability to interpret large differential expression gene lists in terms of biological functions and pathways.

---

## 34. References and documentation

1. clusterProfiler — Official Bioconductor package:
   https://bioconductor.org/packages/release/bioc/html/clusterProfiler.html

2. clusterProfiler — Official documentation and book:
   https://yulab-smu.top/biomedical-knowledge-mining-book/

3. Yu, G., Wang, L. G., Han, Y., and He, Q. Y. (2012). clusterProfiler: an R package for comparing biological themes among gene clusters. *OMICS*, 16(5), 284–287.
   https://doi.org/10.1089/omi.2011.0118

4. Gene Ontology Consortium:
   https://geneontology.org/

5. KEGG:
   https://www.genome.jp/kegg/

6. Reactome:
   https://reactome.org/

7. ReactomePA — Bioconductor:
   https://bioconductor.org/packages/release/bioc/html/ReactomePA.html

8. org.Hs.eg.db — Human annotation:
   https://bioconductor.org/packages/release/data/annotation/html/org.Hs.eg.db.html

---

**End of Chapter 11**
