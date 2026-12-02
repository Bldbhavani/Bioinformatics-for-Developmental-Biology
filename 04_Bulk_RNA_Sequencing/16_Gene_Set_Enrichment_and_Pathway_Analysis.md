
# 16. Gene Set Enrichment Analysis and Pathway Analysis

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why pathway analysis is performed after differential gene expression analysis.
- Understand the difference between GO enrichment, KEGG pathway analysis and GSEA.
- Explain over-representation analysis (ORA).
- Understand ranked gene lists and enrichment scores.
- Perform GO enrichment analysis using clusterProfiler.
- Perform KEGG pathway analysis.
- Understand how to interpret enrichment results.
- Recognise common limitations and sources of bias in pathway analysis.

---

## 2. Introduction

Differential gene expression analysis identifies genes whose expression differs between experimental conditions.

For example, DESeq2 may identify:

- Genes with increased expression.
- Genes with decreased expression.
- Genes with statistically significant expression changes.

However, a list of differentially expressed genes does not automatically explain the biological processes responsible for these changes.

Pathway analysis helps interpret gene expression results at a biological level.

Instead of examining every gene individually, pathway analysis examines whether groups of genes are associated with particular biological functions or pathways.

### Example

Imagine that an RNA-seq experiment identifies several differentially expressed genes associated with:

- Cell proliferation.
- Apoptosis.
- DNA repair.
- Inflammatory signalling.
- Extracellular matrix organisation.

These genes may collectively indicate changes in particular biological processes.

Pathway analysis helps identify and organise such patterns.

---

## 3. What is gene set enrichment analysis?

Gene set enrichment analysis examines whether a group of genes is associated with a particular biological function, process or pathway.

A gene set is a collection of genes grouped according to a shared biological feature.

Examples include:

- Genes involved in cell cycle regulation.
- Genes associated with Wnt signalling.
- Genes involved in apoptosis.
- Genes associated with DNA repair.
- Genes involved in extracellular matrix organisation.

Gene sets are commonly obtained from biological databases.

### Common biological databases

| Database | Information provided |
|---|---|
| Gene Ontology (GO) | Biological processes, molecular functions and cellular components |
| KEGG | Biological pathways |
| Reactome | Curated biological pathways |
| MSigDB | Curated gene sets and molecular signatures |
| WikiPathways | Community-curated biological pathways |

---

## 4. Types of pathway analysis

Two major approaches are commonly used.

1. Over-representation analysis (ORA).
2. Gene Set Enrichment Analysis (GSEA).

Although both methods investigate biological enrichment, they use gene expression results differently.

### 4.1 Over-representation analysis (ORA)

ORA determines whether a particular biological pathway contains more differentially expressed genes than expected by chance.

It generally uses a selected list of genes.

For example:

```text
Differentially expressed genes
          |
          v
Select genes using a threshold
          |
          v
Compare with known gene sets
          |
          v
Identify over-represented pathways
```

A typical gene selection criterion could be:

```r
padj < 0.05
```

The exact threshold should be justified by the analysis.

### 4.2 Gene Set Enrichment Analysis (GSEA)

GSEA examines whether genes belonging to a particular gene set tend to occur near the top or bottom of a ranked gene list.

Unlike ORA, traditional GSEA does not require selecting only statistically significant genes before analysis.

Instead, it uses a ranked list containing many or all tested genes.

For example:

```text
Gene A    +5.2
Gene B    +4.1
Gene C    +3.8
Gene D    +1.2
Gene E    -0.8
Gene F    -2.5
Gene G    -4.3
```

Genes are ranked according to a suitable statistic.

GSEA then examines whether members of a biological gene set are concentrated towards one end of the ranked list.

### ORA versus GSEA

| Feature | ORA | GSEA |
|---|---|---|
| Input | Selected gene list | Ranked gene list |
| Requires significant gene selection | Usually yes | No |
| Uses information across the ranked list | No | Yes |
| Main purpose | Identify over-represented gene sets | Identify coordinated enrichment patterns |
| Common method | Hypergeometric test | Enrichment score and permutation-based significance |

Both approaches can provide useful but different biological information.

---

## 5. Understanding Gene Ontology (GO)

Gene Ontology provides a structured vocabulary for describing gene functions.

It contains three major categories.

### 5.1 Biological Process (BP)

Describes biological processes in which genes participate.

Examples:

- Cell proliferation.
- Apoptotic signalling.
- DNA repair.
- Angiogenesis.
- Embryonic development.

### 5.2 Molecular Function (MF)

Describes the molecular activity of a gene product.

Examples:

- DNA binding.
- Protein kinase activity.
- ATP binding.
- Receptor binding.
- Transcription factor activity.

### 5.3 Cellular Component (CC)

Describes where a gene product is located.

Examples:

- Nucleus.
- Cytoplasm.
- Plasma membrane.
- Mitochondrion.
- Extracellular matrix.

### Summary

| GO category | Main question |
|---|---|
| BP | What biological process is involved? |
| MF | What molecular activity does it perform? |
| CC | Where does it function? |

A gene can be associated with multiple GO terms.

GO terms are also hierarchical, meaning that related terms can share genes.

---

## 6. Preparing DESeq2 results for enrichment analysis

Pathway analysis commonly begins with the results obtained from differential expression analysis.

For this chapter, assume that the DESeq2 results are available in an R object named:

```r
res
```

Convert the results into a data frame:

```r
res_df <- as.data.frame(res)
```

Add gene identifiers:

```r
res_df$gene_id <- rownames(res_df)
```

Inspect the results:

```r
head(res_df)
```

Check the column names:

```r
colnames(res_df)
```

Important columns include:

- `gene_id`
- `log2FoldChange`
- `pvalue`
- `padj`

### Select significant genes

```r
sig_genes <- subset(
    res_df,
    !is.na(padj) & padj < 0.05
)
```

Extract gene identifiers:

```r
gene_list <- sig_genes$gene_id
```

Check the number of selected genes:

```r
length(gene_list)
```

This list can be used for over-representation analysis.

**Important:** The gene identifiers must be compatible with the annotation database used for enrichment analysis.

---

## 7. Gene identifier types

Biological databases use different gene identifier systems.

Common identifier types include:

| Identifier | Description |
|---|---|
| Ensembl ID | Stable identifier assigned by Ensembl |
| Entrez ID | NCBI Gene identifier |
| Gene Symbol | Common gene name |
| RefSeq ID | NCBI reference sequence identifier |

Example:

```text
Ensembl ID: ENSG00000141510
Gene symbol: TP53
```

A pathway database may require Entrez identifiers, while a count matrix may contain Ensembl identifiers.

Therefore, gene identifier conversion may be necessary.

### Why is identifier conversion important?

Incorrect identifiers can lead to:

- Genes not being recognised.
- Reduced enrichment results.
- Missing biological annotations.
- Incorrect pathway membership.

Always inspect the identifier type before beginning enrichment analysis.

---

## 8. Installing enrichment analysis packages

The clusterProfiler package is widely used for functional enrichment analysis in R.

It is part of Bioconductor.

Install the required packages:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install(c(
    "clusterProfiler",
    "org.Hs.eg.db",
    "enrichplot"
))
```

Load the packages:

```r
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
```

### Understanding the packages

| Package | Purpose |
|---|---|
| clusterProfiler | Functional enrichment and pathway analysis |
| org.Hs.eg.db | Human gene annotation |
| enrichplot | Visualisation of enrichment results |
| AnnotationDbi | Access to annotation databases |

**Important:** `org.Hs.eg.db` is for human genes. Other organisms require the appropriate organism-specific annotation package.

---

## 9. Converting gene identifiers

Suppose the gene list contains human Ensembl identifiers.

Use `bitr()` to convert identifiers.

```r
gene_conversion <- bitr(
    gene_list,
    fromType = "ENSEMBL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
)
```

Inspect the converted identifiers:

```r
head(gene_conversion)
```

Extract Entrez IDs:

```r
entrez_genes <- unique(
    gene_conversion$ENTREZID
)
```

Check the number of converted genes:

```r
length(entrez_genes)
```

### Important considerations

- Use the correct organism database.
- Confirm the original identifier type.
- Check how many genes were successfully converted.
- Avoid assuming that every identifier will have a match.
- Remove duplicate identifiers where appropriate.

If your original identifiers are already Entrez IDs, conversion may not be necessary.

---

## 10. Performing GO enrichment analysis

The `enrichGO()` function performs Gene Ontology over-representation analysis.

Example:

```r
ego <- enrichGO(
    gene = entrez_genes,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    readable = TRUE
)
```

### Understanding the parameters

| Parameter | Meaning |
|---|---|
| `gene` | Selected gene identifiers |
| `OrgDb` | Organism annotation database |
| `keyType` | Identifier type |
| `ont` | GO category |
| `pAdjustMethod` | Multiple-testing correction method |
| `pvalueCutoff` | P-value threshold |
| `qvalueCutoff` | Q-value threshold |
| `readable` | Convert identifiers to gene symbols where supported |

The `ont` parameter can be:

```r
"BP"
```

for Biological Process.

```r
"MF"
```

for Molecular Function.

```r
"CC"
```

for Cellular Component.

To inspect the results:

```r
head(as.data.frame(ego))
```

### Run all three GO categories

```r
ego_bp <- enrichGO(
    gene = entrez_genes,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH"
)

ego_mf <- enrichGO(
    gene = entrez_genes,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "MF",
    pAdjustMethod = "BH"
)

ego_cc <- enrichGO(
    gene = entrez_genes,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "CC",
    pAdjustMethod = "BH"
)
```

These analyses examine different aspects of gene function.

---

## 11. Understanding GO enrichment results

A typical enrichment result contains:

| Column | Meaning |
|---|---|
| ID | GO term identifier |
| Description | Biological term description |
| GeneRatio | Proportion of input genes associated with the term |
| BgRatio | Proportion of background genes associated with the term |
| pvalue | Unadjusted enrichment p-value |
| p.adjust | Multiple-testing-adjusted p-value |
| qvalue | False discovery rate estimate |
| geneID | Genes associated with the enriched term |
| Count | Number of input genes associated with the term |

### GeneRatio

GeneRatio represents the proportion of input genes associated with a GO term.

For example:

```text
GeneRatio = 5/100
```

This means that 5 of the 100 input genes are associated with that GO term.

### BgRatio

BgRatio represents the proportion of background genes associated with the same term.

The background provides the reference against which enrichment is evaluated.

### Adjusted p-value

Multiple GO terms are tested during enrichment analysis.

Therefore, multiple-testing correction is important.

A commonly used threshold is:

```r
p.adjust < 0.05
```

However, the significance threshold should be considered alongside the size of the gene set, background definition and biological relevance.

---

## 12. Visualising GO enrichment results

The `enrichplot` package provides several visualisation methods.

### 12.1 Dot plot

```r
dotplot(
    ego,
    showCategory = 15
)
```

A dot plot commonly displays:

- Enriched GO terms.
- Gene ratio.
- Number of genes.
- Adjusted p-value.

### 12.2 Bar plot

```r
barplot(
    ego,
    showCategory = 15
)
```

A bar plot displays selected enriched terms.

### 12.3 Enrichment map

```r
emapplot(
    pairwise_termsim(ego),
    showCategory = 20
)
```

An enrichment map groups related terms based on their gene overlap or similarity.

### 12.4 Gene-concept network

```r
cnetplot(
    ego,
    showCategory = 5,
    circular = FALSE
)
```

This visualisation connects genes to enriched biological terms.

### Why use multiple visualisations?

Different plots highlight different aspects of enrichment results.

For example:

- Dot plots are useful for comparing enrichment statistics.
- Bar plots are useful for displaying selected terms.
- Enrichment maps help identify groups of related terms.
- Gene-concept networks show which genes contribute to each term.

---

## 13. Performing KEGG pathway analysis

KEGG is a biological database that contains curated pathway information.

Examples include:

- Cell cycle.
- Apoptosis.
- Wnt signalling pathway.
- MAPK signalling pathway.
- PI3K-Akt signalling pathway.
- TGF-beta signalling pathway.

The `enrichKEGG()` function can be used to perform KEGG over-representation analysis.

Example:

```r
ekegg <- enrichKEGG(
    gene = entrez_genes,
    organism = "hsa",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH"
)
```

Here:

```text
hsa
```

refers to Homo sapiens.

Inspect the results:

```r
head(as.data.frame(ekegg))
```

### Visualise KEGG results

```r
dotplot(
    ekegg,
    showCategory = 15
)
```

### Important considerations

- KEGG uses organism-specific identifiers.
- The selected organism code must be correct.
- Online annotation availability can change.
- Record the analysis date and relevant package versions.
- Check whether all input genes were recognised.

---

## 14. Gene Set Enrichment Analysis (GSEA)

Unlike ORA, GSEA uses a ranked list of genes.

The goal is to determine whether genes belonging to a particular gene set are concentrated near the top or bottom of the ranked list.

### 14.1 Preparing a ranked gene list

For a DESeq2 analysis, a suitable ranking statistic is often the Wald statistic.

```r
res_df <- as.data.frame(res)

res_df$gene_id <- rownames(res_df)
```

Remove missing statistics:

```r
ranked_df <- res_df[
    !is.na(res_df$stat),
]
```

Remove duplicated identifiers if necessary:

```r
ranked_df <- ranked_df[
    !duplicated(ranked_df$gene_id),
]
```

Create the ranked vector:

```r
gene_ranks <- ranked_df$stat

names(gene_ranks) <- ranked_df$gene_id
```

Sort from highest to lowest:

```r
gene_ranks <- sort(
    gene_ranks,
    decreasing = TRUE
)
```

### Why use the Wald statistic?

The Wald statistic incorporates the estimated effect relative to its uncertainty.

It can therefore provide a useful ranking that considers both the direction and statistical strength of the estimated change.

The interpretation of positive and negative values depends on the contrast used in DESeq2.

---

## 15. Converting the ranked list for GSEA

For the example below, assume that the ranked list contains Ensembl identifiers.

Convert them into Entrez identifiers.

```r
rank_conversion <- bitr(
    names(gene_ranks),
    fromType = "ENSEMBL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
)
```

Match the converted identifiers to the ranking statistics:

```r
ranked_conversion <- merge(
    rank_conversion,
    data.frame(
        ENSEMBL = names(gene_ranks),
        statistic = as.numeric(gene_ranks)
    ),
    by = "ENSEMBL"
)
```

Resolve duplicated Entrez identifiers by retaining one entry per identifier.

For example:

```r
ranked_conversion <- ranked_conversion[
    order(
        abs(ranked_conversion$statistic),
        decreasing = TRUE
    ),
]

ranked_conversion <- ranked_conversion[
    !duplicated(ranked_conversion$ENTREZID),
]
```

Create the final ranked vector:

```r
gene_ranks_entrez <- ranked_conversion$statistic

names(gene_ranks_entrez) <- ranked_conversion$ENTREZID

gene_ranks_entrez <- sort(
    gene_ranks_entrez,
    decreasing = TRUE
)
```

**Important:** Identifier conversion can introduce ambiguity. Record the number of genes before and after conversion, and explain how duplicate mappings were handled.

---

## 16. Running GSEA using clusterProfiler

The `gseGO()` function performs Gene Ontology GSEA.

Example:

```r
gsea_go <- gseGO(
    geneList = gene_ranks_entrez,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    minGSSize = 10,
    maxGSSize = 500,
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    verbose = FALSE
)
```

### Understanding important parameters

| Parameter | Meaning |
|---|---|
| `geneList` | Ranked gene vector |
| `OrgDb` | Organism annotation database |
| `keyType` | Gene identifier type |
| `ont` | GO category |
| `minGSSize` | Minimum gene set size |
| `maxGSSize` | Maximum gene set size |
| `pvalueCutoff` | Significance threshold |
| `pAdjustMethod` | Multiple-testing correction |

Inspect results:

```r
head(as.data.frame(gsea_go))
```

### Interpreting the Normalized Enrichment Score

GSEA commonly reports:

- Enrichment score (ES).
- Normalized enrichment score (NES).
- Nominal p-value.
- Adjusted p-value.

The NES helps compare enrichment scores across gene sets while accounting for gene set size and the null distribution.

A positive NES indicates enrichment towards the top of the ranked list.

A negative NES indicates enrichment towards the bottom.

The biological direction must be interpreted using the original DESeq2 contrast.

---

## 17. Visualising GSEA results

### 17.1 Dot plot

```r
dotplot(
    gsea_go,
    showCategory = 15
)
```

### 17.2 Enrichment plot

Select an enriched pathway from the results.

```r
gsea_results <- as.data.frame(gsea_go)

head(gsea_results)
```

Use a valid pathway identifier from the results:

```r
gseaplot2(
    gsea_go,
    geneSetID = 1
)
```

The enrichment plot displays how the enrichment score changes as the ranked gene list is traversed.

### Understanding the enrichment plot

Important features include:

1. Running enrichment score.
2. Position of genes belonging to the selected gene set.
3. Ranked gene list.
4. Leading-edge genes contributing most strongly to enrichment.

The leading-edge subset can help identify the genes that contribute most strongly to the enrichment signal.

---

## 18. Choosing the background gene universe

The background gene universe is an important part of ORA.

It represents the genes that could reasonably have been selected as differentially expressed in the experiment.

Using an inappropriate background can distort enrichment results.

For RNA-seq, the background should generally reflect the genes that were tested and eligible for differential expression analysis.

For example, using every gene in the genome may be inappropriate if many genes were not expressed or were excluded before testing.

### Example

Suppose:

- 20,000 genes are present in the genome.
- 15,000 genes were tested in the RNA-seq analysis.
- 500 genes were selected as significant.

The background should generally be based on the 15,000 tested genes rather than automatically using all 20,000 genomic genes.

### Supplying a background to enrichGO

```r
background_genes <- rownames(dds)

background_conversion <- bitr(
    background_genes,
    fromType = "ENSEMBL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
)

background_entrez <- unique(
    background_conversion$ENTREZID
)
```

Then:

```r
ego <- enrichGO(
    gene = entrez_genes,
    universe = background_entrez,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH"
)
```

The background should be defined consistently with the genes that could have entered the selected list.

---

## 19. Interpreting pathway results biologically

A significant pathway does not automatically establish that the pathway is activated or inhibited.

Enrichment indicates an association between the selected genes and a biological gene set.

For example:

```text
Enriched pathway:
Wnt signalling pathway
```

This does not automatically mean that Wnt signalling is activated.

To interpret the result, examine:

- Which genes contribute to enrichment?
- Are those genes upregulated or downregulated?
- Are changes consistent across the pathway?
- Are the genes involved in activating or inhibiting components?
- Does the result agree with the experimental context?
- Is there supporting evidence from previous studies?

### Example of cautious interpretation

Suppose several genes associated with Wnt signalling are differentially expressed.

A suitable interpretation would be:

"Genes associated with Wnt signalling were enriched among the differentially expressed genes, suggesting that this pathway may be involved in the observed transcriptional response."

A stronger statement such as "Wnt signalling was activated" would require additional evidence.

Pathway enrichment alone does not establish pathway activity.

---

## 20. Comparing ORA and GSEA results

Using both methods can provide complementary evidence.

| Question | ORA | GSEA |
|---|---|---|
| Are selected significant genes over-represented in a pathway? | Yes | Not its primary question |
| Are pathway genes concentrated near one end of a ranked list? | No | Yes |
| Does it require a threshold-selected gene list? | Usually | No |
| Can it detect coordinated changes across many genes? | Limited | Yes |
| Does it identify pathway activation directly? | No | No |

If both approaches identify related biological processes, this can provide complementary support for the interpretation.

However, the results are not independent experimental validations.

---

## 21. Common mistakes in pathway analysis

| Mistake | Why it is problematic | Better approach |
|---|---|---|
| Using the wrong organism database | Genes may not map correctly | Select the correct organism |
| Using incompatible identifiers | Genes may be lost during conversion | Check identifier types |
| Ignoring the background universe | Enrichment may be biased | Use tested genes as background |
| Using only the top few genes for GSEA | Important ranking information is lost | Use a suitable full ranked list |
| Treating enrichment as pathway activation | Enrichment does not measure activity directly | Examine contributing genes and direction |
| Ignoring multiple testing | False-positive terms may be reported | Use adjusted p-values |
| Reporting only pathway names | Biological evidence is unclear | Report genes and enrichment statistics |
| Treating related GO terms as independent discoveries | GO terms often overlap | Examine term similarity and shared genes |

---

## 22. Saving enrichment results

Save GO results:

```r
go_results <- as.data.frame(ego)

write.csv(
    go_results,
    "GO_enrichment_results.csv",
    row.names = FALSE
)
```

Save KEGG results:

```r
kegg_results <- as.data.frame(ekegg)

write.csv(
    kegg_results,
    "KEGG_enrichment_results.csv",
    row.names = FALSE
)
```

Save GSEA results:

```r
gsea_results <- as.data.frame(gsea_go)

write.csv(
    gsea_results,
    "GSEA_GO_results.csv",
    row.names = FALSE
)
```

Save a visualisation:

```r
pdf(
    "GO_dotplot.pdf",
    width = 10,
    height = 7
)

print(
    dotplot(
        ego,
        showCategory = 15
    )
)

dev.off()
```

Organise the files in a dedicated output directory:

```text
results/
    09_pathway_analysis/
        GO_BP_results.csv
        GO_MF_results.csv
        GO_CC_results.csv
        KEGG_results.csv
        GSEA_results.csv
        GO_dotplot.pdf
```

---

## 23. Chapter summary

Pathway analysis helps interpret differential gene expression results by examining groups of genes associated with shared biological functions.

The main approaches covered are:

- Over-representation analysis.
- Gene Set Enrichment Analysis.
- Gene Ontology enrichment.
- KEGG pathway analysis.

Important concepts include:

- Biological Process.
- Molecular Function.
- Cellular Component.
- Gene identifiers.
- GeneRatio and BgRatio.
- Multiple-testing correction.
- Ranked gene lists.
- Enrichment scores.
- Normalized enrichment scores.
- Background gene universes.
- Leading-edge genes.

The most important principle is that pathway enrichment provides evidence of association, not direct proof of biological activation or inhibition.

Biological interpretation requires examination of the genes contributing to the pathway and their expression patterns.

---

## 24. Further reading and documentation

- [clusterProfiler Bioconductor](https://bioconductor.org/packages/clusterProfiler/)
- [clusterProfiler documentation](https://yulab-smu.top/biomedical-knowledge-mining-book/)
- [Gene Ontology](https://geneontology.org/)
- [KEGG](https://www.genome.jp/kegg/)
- [Reactome](https://reactome.org/)
- [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/)
- [GSEA documentation](https://www.gsea-msigdb.org/gsea/index.jsp)

---

## 25. Completion checklist

- [ ] Understand the purpose of pathway analysis.
- [ ] Explain the difference between ORA and GSEA.
- [ ] Understand GO biological process, molecular function and cellular component.
- [ ] Identify gene identifier types.
- [ ] Convert Ensembl identifiers to Entrez identifiers.
- [ ] Perform GO enrichment using clusterProfiler.
- [ ] Perform KEGG enrichment.
- [ ] Prepare a ranked gene list.
- [ ] Perform GSEA.
- [ ] Interpret GeneRatio, BgRatio and adjusted p-values.
- [ ] Understand the importance of the background gene universe.
- [ ] Interpret enrichment without assuming pathway activation.
- [ ] Save enrichment results and visualisations.
