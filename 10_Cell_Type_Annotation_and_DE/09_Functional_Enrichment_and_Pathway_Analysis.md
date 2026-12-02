
# 09. Functional Enrichment and Pathway Analysis

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain functional enrichment analysis.
- Understand why pathway analysis is performed after differential expression.
- Distinguish Gene Ontology, pathway databases and gene-set enrichment analysis.
- Prepare gene lists for enrichment analysis.
- Understand over-representation analysis (ORA).
- Understand Gene Set Enrichment Analysis (GSEA).
- Perform functional enrichment using R.
- Perform pathway enrichment using Python.
- Interpret enrichment results.
- Visualise enriched biological processes and pathways.
- Recognise limitations and common interpretation errors.

---

## 2. Introduction to functional enrichment analysis

Differential-expression analysis identifies genes whose expression differs between experimental conditions.

However, a list of differentially expressed genes does not always explain the underlying biological changes.

Functional enrichment analysis helps identify biological processes, molecular functions, cellular components and pathways that are overrepresented or associated with a gene list.

### Example

Suppose differential-expression analysis identifies the following genes in fibroblasts:

```text
COL1A1
COL1A2
COL3A1
FN1
POSTN
MMP2
```

Several of these genes are associated with extracellular matrix biology.

Instead of interpreting every gene independently, enrichment analysis can help identify broader biological themes such as:

- Extracellular matrix organisation.
- Collagen formation.
- Cell adhesion.
- Tissue remodelling.

These themes provide a biological summary of the gene-expression changes.

### General workflow

```text
Single-cell RNA-seq dataset
          |
          v
Cell-type annotation
          |
          v
Differential expression
          |
          v
Ranked genes or selected gene list
          |
          v
Functional enrichment analysis
          |
          v
Identify enriched biological processes
          |
          v
Visualise and interpret pathways
          |
          v
Biological conclusions
```

---

## 3. Why perform functional enrichment analysis?

Differential-expression analysis may identify hundreds or thousands of genes.

Interpreting each gene separately can be difficult.

Functional enrichment analysis helps researchers:

1. Identify groups of genes involved in similar biological functions.
2. Discover biological processes associated with a treatment or disease.
3. Identify pathways that may be activated or suppressed.
4. Summarise large gene lists.
5. Generate hypotheses for further experiments.
6. Connect gene-expression changes with biological mechanisms.

### Example

Suppose treatment-associated differential expression in epithelial cells identifies 150 genes.

Some of these genes may be involved in:

- Cell adhesion.
- Epithelial differentiation.
- Inflammatory signalling.
- Cell-cycle regulation.

Functional enrichment can help identify which biological themes are represented more strongly than expected.

### Important

An enriched pathway does not automatically mean that the pathway is activated.

Enrichment indicates an association between the submitted gene set and the genes annotated to a particular biological category.

Activation or inhibition requires additional interpretation of expression direction, pathway structure and biological context.

---

## 4. Understanding gene annotation databases

Functional enrichment analysis relies on databases that connect genes with biological functions and pathways.

Common resources include:

### 4.1 Gene Ontology (GO)

Gene Ontology provides structured descriptions of gene functions.

It contains three major categories.

**A. Biological Process (BP)**

Describes biological processes involving genes or gene products.

Examples:

- Cell differentiation.
- Cell migration.
- Apoptotic signalling.
- Extracellular matrix organisation.
- DNA repair.

**B. Molecular Function (MF)**

Describes the molecular activities of gene products.

Examples:

- DNA binding.
- ATP binding.
- Receptor activity.
- Protein kinase activity.
- Transcription factor binding.

**C. Cellular Component (CC)**

Describes the cellular locations where gene products act.

Examples:

- Nucleus.
- Cytoplasm.
- Plasma membrane.
- Mitochondrion.
- Extracellular matrix.

### 4.2 KEGG

KEGG is a pathway database containing information about biological pathways and molecular interactions.

Examples:

- Cell cycle.
- Apoptosis.
- MAPK signalling.
- Wnt signalling.
- TGF-beta signalling.
- Metabolic pathways.

Website:

https://www.genome.jp/kegg/

### 4.3 Reactome

Reactome is a curated pathway database.

It contains information about biological reactions and pathways.

Examples:

- Signal transduction.
- Extracellular matrix organisation.
- Immune system pathways.
- DNA replication.
- Programmed cell death.

Website:

https://reactome.org/

### 4.4 MSigDB

The Molecular Signatures Database contains curated gene sets for enrichment analysis.

It includes:

- Hallmark gene sets.
- Gene Ontology gene sets.
- Curated pathway collections.
- Regulatory target gene sets.
- Cell-type-related gene sets.

Website:

https://www.gsea-msigdb.org/gsea/msigdb/

### Comparison

| Database | Main purpose |
|---|---|
| Gene Ontology | Biological processes, molecular functions and cellular components |
| KEGG | Biological and metabolic pathways |
| Reactome | Curated molecular pathways and reactions |
| MSigDB | Collections of gene sets for enrichment analysis |

Different databases provide complementary biological information.

---

## 5. Preparing gene lists for enrichment analysis

Before enrichment analysis, prepare the gene list carefully.

The input gene identifiers must match those expected by the enrichment tool.

### 5.1 Common gene identifiers

Examples include:

| Identifier | Example |
|---|---|
| Gene symbol | TP53 |
| Ensembl gene ID | ENSG00000141510 |
| Entrez Gene ID | 7157 |
| UniProt ID | P04637 |

Different tools and databases may require different identifiers.

### 5.2 Use the correct species

The organism must be specified correctly.

Examples:

- Homo sapiens — human.
- Mus musculus — mouse.
- Rattus norvegicus — rat.

A human gene annotation database should not be used directly for mouse gene symbols without appropriate mapping.

### 5.3 Remove duplicated identifiers

Duplicated genes can affect enrichment results.

Check for duplicates:

```r
anyDuplicated(gene_list)
```

Remove duplicates where appropriate:

```r
gene_list <- unique(gene_list)
```

### 5.4 Remove missing identifiers

Check for missing values:

```r
sum(is.na(gene_list))
```

Remove missing entries:

```r
gene_list <- gene_list[
    !is.na(gene_list) &
    gene_list != ""
]
```

### 5.5 Separate upregulated and downregulated genes

For over-representation analysis, it is often useful to analyse the two directions separately.

Example:

```r
upregulated_genes <- rownames(
    significant_genes[
        significant_genes$log2FoldChange > 0,
        ,
        drop = FALSE
    ]
)

downregulated_genes <- rownames(
    significant_genes[
        significant_genes$log2FoldChange < 0,
        ,
        drop = FALSE
    ]
)
```

This allows researchers to identify biological categories associated with higher or lower expression separately.

### Important

Do not combine upregulated and downregulated genes into one ORA list if the objective is to distinguish biological direction.

---

## 6. Understanding the background gene set

The background gene set, also called the universe, is the collection of genes eligible to be selected in the experiment.

This is important because enrichment analysis compares the submitted gene list with a reference set.

### Example

Suppose:

- 10,000 genes were detected and tested.
- 500 genes were identified as differentially expressed.
- 50 genes from the submitted list belong to a particular pathway.

The appropriate background is generally the set of genes that could have been selected as differentially expressed in that analysis.

It is not automatically the entire genome.

### Why does the background matter?

Using an inappropriate background can bias enrichment results.

For example, genes that were never detected or tested should not automatically be treated as equally eligible for selection.

### Recommended practice

Use the genes that passed the relevant expression and testing filters as the background whenever possible.

For a pseudobulk DESeq2 analysis, this is generally the set of genes that entered the differential-expression testing after filtering.

Document the background used.

---

## 7. Over-representation analysis (ORA)

Over-representation analysis determines whether a selected gene list contains more genes from a particular functional category than expected by chance.

It is commonly used with a filtered list of significant genes.

### Example

Suppose:

- 500 genes are differentially expressed.
- 40 of them are associated with collagen organisation.
- Only 100 of the 10,000 background genes are associated with collagen organisation.

ORA evaluates whether the representation of these genes in the submitted list is greater than expected.

### Basic workflow

```text
Differential-expression results
          |
          v
Select significant genes
          |
          v
Prepare gene identifiers
          |
          v
Define background genes
          |
          v
Perform enrichment analysis
          |
          v
Calculate enrichment statistics
          |
          v
Apply multiple-testing correction
          |
          v
Identify enriched categories
```

### Important terms

| Term | Meaning |
|---|---|
| Gene set | Group of genes associated with a biological category |
| Query gene list | Genes submitted for enrichment |
| Background | Genes eligible for selection |
| Gene ratio | Proportion of submitted genes belonging to a category |
| p-value | Statistical evidence for enrichment |
| Adjusted p-value | Multiple-testing-corrected p-value |
| Over-representation | More genes from a category than expected |

### Advantages

- Easy to interpret.
- Works with a selected gene list.
- Useful for identifying broad biological themes.
- Available in many analysis packages.

### Limitations

- Depends on the chosen significance threshold.
- Does not use the complete ranking of genes.
- May miss coordinated changes involving genes with modest individual effects.
- Results depend on the background gene set.

---

## 8. Gene Set Enrichment Analysis (GSEA)

Gene Set Enrichment Analysis evaluates whether genes belonging to a predefined biological set tend to occur toward the top or bottom of a ranked gene list.

Unlike ORA, GSEA does not require selecting only significant genes before analysis.

### Basic principle

Instead of submitting only a small list of significant genes, the researcher submits a ranked list containing genes from the differential-expression analysis.

Genes may be ranked by:

- Wald statistic.
- Signed test statistic.
- Signal-to-noise score.
- Another appropriate measure of differential-expression evidence and direction.

### Example

Suppose a differential-expression analysis produces a ranked list:

```text
Gene_A
Gene_B
Gene_C
Gene_D
Gene_E
Gene_F
...
```

A pathway contains:

```text
Gene_A
Gene_C
Gene_F
Gene_J
Gene_M
```

GSEA evaluates whether the pathway's genes are concentrated near the top or bottom of the ranked list.

### Enrichment score

GSEA calculates an enrichment score (ES) based on the positions of genes belonging to the selected gene set in the ranked list.

A positive enrichment score indicates enrichment toward the top of the ranking.

A negative enrichment score indicates enrichment toward the bottom.

The interpretation depends on how the ranked list was constructed.

### Normalised enrichment score

The normalised enrichment score (NES) accounts for differences in gene-set size and other properties of the permutation procedure.

### False discovery rate

GSEA commonly reports an FDR q-value to account for testing multiple gene sets.

### GSEA workflow

```text
Complete differential-expression results
          |
          v
Rank all eligible genes
          |
          v
Prepare gene-set database
          |
          v
Run GSEA
          |
          v
Calculate enrichment scores
          |
          v
Normalise enrichment scores
          |
          v
Apply multiple-testing correction
          |
          v
Interpret enriched gene sets
```

### ORA versus GSEA

| Feature | ORA | GSEA |
|---|---|---|
| Input | Selected gene list | Ranked gene list |
| Requires significance filtering first | Yes, commonly | No |
| Uses gene ranking | No | Yes |
| Main question | Are particular categories overrepresented? | Are pathway genes concentrated toward one end of the ranking? |
| Sensitivity to significance threshold | High | Lower dependence on a hard cutoff |
| Typical output | Enriched categories | Enrichment score, NES and FDR |

Both approaches can provide useful and complementary information.

---

## 9. Functional enrichment using R and clusterProfiler

`clusterProfiler` is a Bioconductor package for functional enrichment analysis.

It supports:

- GO enrichment.
- KEGG enrichment.
- GSEA.
- Gene identifier conversion.
- Enrichment visualisation.

### Step 1: Install clusterProfiler

```r
if (!requireNamespace(
    "BiocManager",
    quietly = TRUE
)) {
    install.packages("BiocManager")
}

BiocManager::install("clusterProfiler")
```

Install the human gene annotation database if required:

```r
BiocManager::install("org.Hs.eg.db")
```

For mouse studies, use the appropriate mouse annotation package, such as:

```r
BiocManager::install("org.Mm.eg.db")
```

### Step 2: Load packages

```r
library(clusterProfiler)
library(org.Hs.eg.db)
```

The example assumes human gene symbols.

### Step 3: Prepare the upregulated gene list

```r
upregulated_genes <- rownames(
    significant_genes[
        significant_genes$log2FoldChange > 0,
        ,
        drop = FALSE
    ]
)
```

Remove missing and duplicated entries:

```r
upregulated_genes <- unique(
    upregulated_genes[
        !is.na(upregulated_genes) &
        upregulated_genes != ""
    ]
)
```

### Step 4: Convert gene symbols to Entrez IDs

```r
gene_conversion <- bitr(
    upregulated_genes,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
)
```

Inspect the conversion:

```r
head(gene_conversion)
```

Extract unique Entrez IDs:

```r
entrez_genes <- unique(
    gene_conversion$ENTREZID
)
```

### Step 5: Perform Gene Ontology enrichment

```r
go_results <- enrichGO(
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

The `ont` parameter specifies the GO category.

Available options include:

- `"BP"` — Biological Process.
- `"MF"` — Molecular Function.
- `"CC"` — Cellular Component.
- `"ALL"` — All three categories.

### Step 6: Examine results

```r
head(as.data.frame(go_results))
```

Important result columns include:

- `ID`
- `Description`
- `GeneRatio`
- `BgRatio`
- `pvalue`
- `p.adjust`
- `qvalue`
- `geneID`
- `Count`

### Step 7: Perform enrichment for downregulated genes

```r
downregulated_genes <- rownames(
    significant_genes[
        significant_genes$log2FoldChange < 0,
        ,
        drop = FALSE
    ]
)
```

Convert the gene symbols:

```r
down_conversion <- bitr(
    downregulated_genes,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
)
```

Perform GO enrichment:

```r
go_down <- enrichGO(
    gene = unique(down_conversion$ENTREZID),
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    readable = TRUE
)
```

### Step 8: Define the background gene set

For a more appropriate analysis, use the genes that were eligible for differential-expression testing.

```r
background_symbols <- rownames(
    res_df[
        !is.na(res_df$padj),
        ,
        drop = FALSE
    ]
)
```

Convert the background:

```r
background_conversion <- bitr(
    background_symbols,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
)
```

Perform enrichment with the background:

```r
go_results_background <- enrichGO(
    gene = entrez_genes,
    universe = unique(
        background_conversion$ENTREZID
    ),
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH"
)
```

This example uses genes with non-missing adjusted p-values as the background. Check that this corresponds to the genes actually eligible for testing in the analysis.

### Important

Gene identifiers must be consistent between the submitted gene list and the background.

Check how many identifiers successfully map before interpreting the enrichment results.

---

## 10. KEGG pathway enrichment using clusterProfiler

KEGG enrichment identifies pathways associated with the submitted genes.

Example:

```r
kegg_results <- enrichKEGG(
    gene = entrez_genes,
    organism = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05
)
```

Here:

```text
hsa = Homo sapiens
```

For mouse:

```text
mmu = Mus musculus
```

Inspect the results:

```r
head(as.data.frame(kegg_results))
```

Convert identifiers to readable gene symbols:

```r
kegg_readable <- setReadable(
    kegg_results,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID"
)
```

### Important

KEGG annotation availability and access can change.

Check the current clusterProfiler documentation if the analysis returns an API or database-access error.

---

## 11. Gene Set Enrichment Analysis using clusterProfiler

GSEA uses a ranked gene list rather than only significant genes.

### Step 1: Prepare the ranked list

For a DESeq2 result, the Wald statistic is one suitable ranking measure.

```r
ranked_genes <- res_df$stat
names(ranked_genes) <- rownames(res_df)
```

Remove missing values:

```r
ranked_genes <- ranked_genes[
    !is.na(ranked_genes)
]
```

Sort in decreasing order:

```r
ranked_genes <- sort(
    ranked_genes,
    decreasing = TRUE
)
```

Check the ranking:

```r
head(ranked_genes)
```

### Step 2: Convert gene symbols to Entrez IDs

```r
ranked_conversion <- bitr(
    names(ranked_genes),
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
)
```

Map the statistics to Entrez IDs:

```r
ranked_data <- data.frame(
    SYMBOL = names(ranked_genes),
    statistic = as.numeric(ranked_genes)
)
```

```r
ranked_merged <- merge(
    ranked_data,
    ranked_conversion,
    by = "SYMBOL"
)
```

### Step 3: Handle duplicated Entrez identifiers

Multiple gene symbols may map to the same Entrez identifier.

Resolve duplicated identifiers using a predefined and documented rule.

For example, retain the entry with the largest absolute test statistic:

```r
ranked_merged <- ranked_merged[
    order(
        abs(ranked_merged$statistic),
        decreasing = TRUE
    ),
]

ranked_merged <- ranked_merged[
    !duplicated(ranked_merged$ENTREZID),
]
```

### Step 4: Create the ranked vector

```r
gene_rank <- ranked_merged$statistic

names(gene_rank) <- ranked_merged$ENTREZID

gene_rank <- sort(
    gene_rank,
    decreasing = TRUE
)
```

### Step 5: Run GO GSEA

```r
gsea_go <- gseGO(
    geneList = gene_rank,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    minGSSize = 10,
    maxGSSize = 500,
    pAdjustMethod = "BH"
)
```

### Step 6: Inspect results

```r
head(as.data.frame(gsea_go))
```

Important output fields include:

- `Description`
- `setSize`
- `enrichmentScore`
- `NES`
- `pvalue`
- `p.adjust`
- `qvalue`
- `core_enrichment`

### Interpretation

- Positive NES: gene set enriched near the top of the ranked list.
- Negative NES: gene set enriched near the bottom.
- Adjusted p-value: statistical evidence after multiple-testing correction.

The biological interpretation depends on how the ranking direction was defined.

---

## 12. Functional enrichment using Python and GSEApy

GSEApy is a Python package that supports enrichment analysis and GSEA.

It can use online gene-set libraries or locally prepared gene-set files.

### Step 1: Install GSEApy

```bash
pip install gseapy
```

### Step 2: Import packages

```python
import pandas as pd
import gseapy as gp
```

### Step 3: Load differential-expression results

```python
de_results = pd.read_csv(
    "fibroblast_pseudobulk_DESeq2_results.csv",
    index_col=0
)
```

Inspect:

```python
print(de_results.head())
```

### Step 4: Select significant genes

```python
significant_genes = de_results[
    de_results["padj"] < 0.05
]
```

### Step 5: Separate upregulated and downregulated genes

```python
upregulated = significant_genes[
    significant_genes["log2FoldChange"] > 0
].index.tolist()
```

```python
downregulated = significant_genes[
    significant_genes["log2FoldChange"] < 0
].index.tolist()
```

### Step 6: Perform ORA

Example using a supported Enrichr gene-set library:

```python
enrich_results = gp.enrichr(
    gene_list=upregulated,
    gene_sets="GO_Biological_Process_2023",
    organism="Human",
    outdir=None
)
```

Inspect the results:

```python
print(
    enrich_results.results.head()
)
```

Repeat for downregulated genes:

```python
down_enrich_results = gp.enrichr(
    gene_list=downregulated,
    gene_sets="GO_Biological_Process_2023",
    organism="Human",
    outdir=None
)
```

### Important

The availability and names of Enrichr libraries can change.

Check the current supported libraries before running the analysis.

If using a mouse dataset, select an appropriate organism and ensure that gene identifiers match the database requirements.

### Step 7: Perform GSEA

GSEA requires a ranked gene list.

For a DESeq2 result, use the Wald statistic.

```python
ranked = de_results[
    "stat"
].dropna().sort_values(
    ascending=False
)
```

Save the ranked list:

```python
ranked.to_csv(
    "fibroblast_ranked_genes.rnk",
    sep="\t",
    header=False
)
```

Run preranked GSEA:

```python
pre_res = gp.prerank(
    rnk=ranked,
    gene_sets="GO_Biological_Process_2023",
    min_size=10,
    max_size=500,
    permutation_num=1000,
    outdir=None,
    seed=42
)
```

Inspect the results:

```python
print(pre_res.res2d.head())
```

### Important

A ranked list should contain valid, consistently formatted gene identifiers.

Resolve duplicated identifiers before running GSEA.

---

## 13. Visualising enrichment results

Visualisation helps summarise the enriched biological categories.

### 13.1 Dot plot

A dot plot can display:

- Enriched biological terms.
- Gene ratio.
- Adjusted p-value.
- Number of genes associated with each term.

Using clusterProfiler:

```r
dotplot(
    go_results,
    showCategory = 15
)
```

### 13.2 Bar plot

```r
barplot(
    go_results,
    showCategory = 15
)
```

### 13.3 Enrichment map

An enrichment map displays relationships between enriched terms.

```r
emapplot(
    pairwise_termsim(go_results)
)
```

This can help identify groups of related biological processes.

### 13.4 GSEA enrichment plot

```r
gseaplot2(
    gsea_go,
    geneSetID = 1
)
```

This displays the enrichment profile of a selected gene set.

Check that the selected result exists before plotting.

### 13.5 Export enrichment results

```r
write.csv(
    as.data.frame(go_results),
    "GO_enrichment_results.csv",
    row.names = FALSE
)
```

```r
write.csv(
    as.data.frame(kegg_results),
    "KEGG_enrichment_results.csv",
    row.names = FALSE
)
```

---

## 14. Interpreting enrichment results

Enrichment results should be interpreted using several factors.

### 14.1 Biological relevance

Does the pathway relate to the tissue, cell type or experimental condition?

For example:

- Extracellular matrix organisation may be relevant to fibroblasts.
- Cell adhesion may be relevant to epithelial cells.
- Immune activation may be relevant to immune populations.

### 14.2 Adjusted p-value

An adjusted p-value helps assess statistical evidence after multiple testing.

A commonly used threshold is:

```text
Adjusted p-value < 0.05
```

However, thresholds should be selected and reported consistently.

### 14.3 Gene ratio

Gene ratio describes the proportion of the submitted gene list associated with an enriched category.

A larger gene ratio means a greater fraction of the submitted genes belongs to that category.

### 14.4 Gene membership

Review the actual genes contributing to the enrichment.

A pathway may appear significant because of a small number of genes shared with several related categories.

### 14.5 Direction of change

For ORA, analyse upregulated and downregulated gene lists separately when direction is important.

For GSEA, examine the sign of the normalised enrichment score.

### 14.6 Redundant pathways

Several enrichment terms may describe related biological processes.

For example:

- Collagen fibril organisation.
- Extracellular matrix organisation.
- Extracellular structure organisation.

These categories may share many genes.

Do not interpret them automatically as three independent biological discoveries.

---

## 15. Important limitations of enrichment analysis

### 15.1 Gene annotation is incomplete

Not every gene has a known function or pathway annotation.

This can influence the results.

### 15.2 Database bias

Well-studied genes and pathways may have more annotations than less-studied genes.

### 15.3 Gene-list threshold dependence

ORA depends on the threshold used to select the input genes.

Different cutoffs may produce different results.

### 15.4 Background selection

An inappropriate background can bias enrichment statistics.

### 15.5 Gene identifier mapping

Incorrect or incomplete mapping can reduce the number of genes included in the analysis.

### 15.6 Pathway overlap

Different pathways often contain overlapping genes.

This can create multiple related enrichment results.

### 15.7 Enrichment does not establish causality

An enriched pathway does not prove that the pathway caused the observed biological effect.

### 15.8 Enrichment does not prove pathway activation

A pathway may contain both upregulated and downregulated genes.

Interpretation requires examination of gene-level direction and pathway structure.

### 15.9 Small gene lists

Very small input lists may produce unstable or uninformative enrichment results.

Consider whether the analysis has sufficient genes and appropriate statistical power.

---

## 16. Applying enrichment analysis to cell-type-specific results

In single-cell studies, enrichment analysis can be performed separately for each cell type.

### Example

Suppose a treatment comparison identifies differentially expressed genes in three cell types.

| Cell type | Possible enriched biological themes |
|---|---|
| Fibroblasts | Extracellular matrix organisation |
| Epithelial cells | Cell adhesion and epithelial differentiation |
| Endothelial cells | Vascular development and signalling |

These are illustrative examples, not actual results.

### Recommended workflow

1. Perform replicate-aware differential expression within a cell type.
2. Extract genes passing the selected criteria.
3. Separate upregulated and downregulated genes.
4. Prepare the background gene set.
5. Perform GO or pathway enrichment.
6. Run GSEA using a ranked gene list.
7. Review the genes contributing to each pathway.
8. Compare results across cell types.
9. Interpret pathways in the context of the experiment.

### Comparing pathways across cell types

Look for:

- Shared enriched processes.
- Cell-type-specific processes.
- Opposite expression patterns.
- Related pathways involving common genes.

A pathway being significant in one cell type but not another does not automatically prove that the pathway response differs between those cell types.

A formal comparison of effects may be required.

---

## 17. Practical exercise

Use the pseudobulk differential-expression results from Chapter 08.

### Part A: Prepare gene lists

Identify:

- Significant genes.
- Upregulated genes.
- Downregulated genes.
- Genes tested in the differential-expression analysis.

### Part B: Check identifiers

Determine whether the gene identifiers are:

- Gene symbols.
- Ensembl IDs.
- Entrez IDs.

Convert them if required.

### Part C: Perform GO enrichment

Run:

- Biological Process enrichment.
- Molecular Function enrichment.
- Cellular Component enrichment.

### Part D: Perform pathway enrichment

Run KEGG or Reactome enrichment where suitable.

### Part E: Perform GSEA

Prepare a complete ranked gene list using the DESeq2 Wald statistic.

Run GSEA and record:

- Enrichment score.
- Normalised enrichment score.
- Adjusted p-value.
- Core enrichment genes.

### Part F: Visualise

Generate:

- GO dot plot.
- GO bar plot.
- GSEA enrichment plot.

### Part G: Interpret

Identify:

- Most relevant biological processes.
- Pathways associated with higher expression.
- Pathways associated with lower expression.
- Genes contributing to each enriched term.
- Potentially redundant pathways.

### Part H: Save outputs

```text
Functional_Enrichment/
|
|-- Gene_Lists/
|   |-- upregulated_genes.txt
|   |-- downregulated_genes.txt
|   |-- background_genes.txt
|
|-- GO/
|   |-- GO_BP_results.csv
|   |-- GO_MF_results.csv
|   |-- GO_CC_results.csv
|
|-- Pathways/
|   |-- KEGG_results.csv
|   |-- Reactome_results.csv
|
|-- GSEA/
|   |-- ranked_genes.rnk
|   |-- GSEA_results.csv
|
|-- Figures/
    |-- GO_dotplot.png
    |-- GO_barplot.png
    |-- GSEA_enrichment_plot.png
```

---

## 18. Recommended reporting format

For each enrichment analysis, report:

| Field | Description |
|---|---|
| Cell type | Population analysed |
| Comparison | Experimental contrast |
| Differential-expression method | Statistical approach |
| Input gene list | Upregulated, downregulated or ranked genes |
| Background | Genes eligible for selection |
| Species | Organism analysed |
| Identifier type | Gene symbols, Entrez IDs or Ensembl IDs |
| Database | GO, KEGG, Reactome or MSigDB |
| Analysis type | ORA or GSEA |
| Statistical correction | Multiple-testing method |
| Significant terms | Enriched categories |
| Interpretation | Biological relevance |
| Limitations | Relevant analytical constraints |

Also document:

- Database version or access date.
- Package versions.
- Gene identifier conversion rate.
- Gene-list filtering criteria.
- Enrichment parameters.

---

## 19. Self-assessment questions

1. What is functional enrichment analysis?
2. Why is enrichment analysis useful after differential expression?
3. What are the three major Gene Ontology categories?
4. What is the difference between GO and KEGG?
5. What is the purpose of Reactome?
6. Why must gene identifiers match the annotation database?
7. What is a background gene set?
8. What is over-representation analysis?
9. What is Gene Set Enrichment Analysis?
10. What is the difference between ORA and GSEA?
11. What does a positive normalised enrichment score indicate?
12. Why should upregulated and downregulated genes sometimes be analysed separately?
13. Why can multiple enriched terms share many genes?
14. Does an enriched pathway automatically indicate pathway activation?
15. Why is gene identifier conversion important?
16. Why should enrichment results be interpreted using biological context?

---

## 20. Key points to remember

- Functional enrichment analysis identifies biological themes associated with a gene list.
- Gene Ontology contains Biological Process, Molecular Function and Cellular Component categories.
- KEGG and Reactome provide pathway information.
- ORA analyses selected gene lists.
- GSEA analyses ranked gene lists.
- The background gene set should represent genes eligible for selection in the experiment.
- Gene identifiers and species must match the annotation database.
- Upregulated and downregulated genes can be analysed separately.
- GSEA uses enrichment scores and normalised enrichment scores.
- Adjusted p-values account for multiple testing.
- Several enriched terms may share the same genes.
- Enrichment does not establish causality or automatically prove pathway activation.
- Biological interpretation should consider gene-level results, cell type and experimental context.

---

## 21. References and further reading

1. Yu G et al. (2012). clusterProfiler: an R package for comparing biological themes among gene clusters. *OMICS*.
   https://doi.org/10.1089/omi.2011.0118

2. Subramanian A et al. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *PNAS*.
   https://doi.org/10.1073/pnas.0506580102

3. Gene Ontology Consortium:
   https://geneontology.org/

4. KEGG:
   https://www.genome.jp/kegg/

5. Reactome:
   https://reactome.org/

6. Molecular Signatures Database:
   https://www.gsea-msigdb.org/gsea/msigdb/

7. clusterProfiler documentation:
   https://bioconductor.org/packages/clusterProfiler/

8. GSEApy documentation:
   https://gseapy.readthedocs.io/

9. DESeq2 documentation:
   https://bioconductor.org/packages/DESeq2/
