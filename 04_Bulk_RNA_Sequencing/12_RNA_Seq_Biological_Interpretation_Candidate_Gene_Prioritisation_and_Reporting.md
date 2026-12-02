
# 12. RNA-seq Biological Interpretation, Candidate Gene Prioritisation and Reporting

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Integrate differential expression and functional enrichment results.
- Interpret RNA-seq findings in the context of a biological question.
- Distinguish observed results from biological hypotheses.
- Prioritise candidate genes using multiple sources of evidence.
- Examine relationships between genes and enriched pathways.
- Identify limitations of bulk RNA-seq experiments.
- Understand the difference between association and causation.
- Prepare a reproducible record of the analysis.
- Create summary tables and figures for research reports.
- Communicate RNA-seq findings clearly and accurately.

---

## 2. Introduction: From computational results to biological conclusions

A bulk RNA-seq workflow generates several types of output.

From the previous chapters, we have learned how to:

1. Obtain sequencing data.
2. Perform quality control.
3. Trim and filter sequencing reads.
4. Align reads to a reference genome.
5. Quantify gene-level expression.
6. Prepare a count matrix and sample metadata.
7. Perform differential expression analysis using DESeq2.
8. Visualise expression differences.
9. Perform functional enrichment and pathway analysis.

These steps generate statistical results and biological annotations.

However, a list of differentially expressed genes or enriched pathways is not yet a complete biological interpretation.

We need to connect the results to the original research question.

### Overall interpretation workflow

```text
RNA-seq data
      |
      v
Quality control and quantification
      |
      v
Differential expression analysis
      |
      v
Significant gene identification
      |
      v
Functional enrichment analysis
      |
      v
Examine contributing genes
      |
      v
Candidate gene prioritisation
      |
      v
Compare with existing biological evidence
      |
      v
Identify limitations and alternative explanations
      |
      v
Prepare research report
```

### Example research question

Suppose an experiment investigates how a treatment affects gene expression in a particular tissue.

The analysis identifies changes in genes associated with:

- Cell proliferation.
- Extracellular matrix organisation.
- Cell migration.
- Inflammatory signalling.
- Apoptosis.

The biological interpretation should investigate whether these findings are consistent with the expected response to the treatment.

It should not simply state that all these pathways are activated.

The direction, gene-level evidence, experimental design and biological context must be considered.

---

## 3. Revisit the original biological question

Before interpreting results, return to the research question.

A useful research question should identify:

- The biological system.
- The experimental condition.
- The comparison group.
- The biological process being investigated.
- The expected or possible response.

### Example

```text
Research question:

How does Treatment A affect gene expression
in a particular cell type compared with Control?
```

The analysis should address:

1. Which genes differ between the conditions?
2. What is the direction of each expression change?
3. Which biological processes are represented?
4. Are the results consistent across biological replicates?
5. Do the findings support the original hypothesis?
6. What alternative explanations should be considered?

### Important

Do not change the biological question after seeing the results simply to make the findings appear more convincing.

Exploratory findings can generate new hypotheses, but they should be distinguished from the original research hypothesis.

---

## 4. Integrating differential expression and enrichment results

Differential expression analysis and functional enrichment analysis provide complementary information.

### Differential expression analysis

Identifies individual genes with evidence of expression differences between conditions.

Example output:

| Gene | log2FC | Adjusted p-value |
|---|---:|---:|
| Gene_A | 2.0 | 0.001 |
| Gene_B | -1.5 | 0.004 |
| Gene_C | 1.2 | 0.02 |

### Functional enrichment analysis

Identifies biological terms or pathways that contain more genes from the selected gene list than expected.

Example output:

| Biological term | Adjusted p-value |
|---|---:|
| Cell migration | 0.002 |
| Extracellular matrix organisation | 0.01 |
| Cell adhesion | 0.03 |

These values are illustrative.

### How to integrate the results

A useful interpretation process is:

1. Identify statistically supported genes.
2. Examine their expression direction and effect sizes.
3. Identify enriched biological terms.
4. Examine which genes contribute to each enriched term.
5. Check whether those genes show consistent expression patterns.
6. Compare the findings with the original biological question.
7. Review existing literature and independent evidence.

### Important

An enriched pathway does not mean every gene in that pathway is differentially expressed.

It also does not establish that the pathway is activated or inhibited.

The individual contributing genes and their expression directions must be examined.

---

## 5. Building a candidate gene evidence table

Candidate genes should not be selected using adjusted p-values alone.

A structured evidence table makes the selection process more transparent.

### Recommended information

| Evidence | What to examine |
|---|---|
| Differential expression | Adjusted p-value and log2 fold change |
| Expression level | Normalised expression across samples |
| Replicate consistency | Whether the pattern is consistent across biological replicates |
| Functional annotation | Known molecular or cellular role |
| Pathway membership | Whether the gene contributes to an enriched term |
| Literature evidence | Previous findings in related biological systems |
| Independent support | Evidence from other datasets or experiments |
| Technical reliability | Gene-counting and annotation quality |

### Example evidence table

| Gene | log2FC | padj | Pathway association | Evidence to investigate |
|---|---:|---:|---|---|
| Gene_A | 2.1 | 0.001 | Cell migration | Expression consistency |
| Gene_B | -1.8 | 0.004 | Cell adhesion | Independent evidence |
| Gene_C | 0.9 | 0.02 | Signalling pathway | Functional relevance |

The table is illustrative and does not represent actual experimental results.

### Why use an evidence table?

It helps distinguish:

- Genes with strong statistical evidence.
- Genes with large estimated expression changes.
- Genes with relevant biological functions.
- Genes supported by independent experiments.
- Genes that require further investigation.

A gene may be an interesting candidate even if it is not the most statistically significant gene.

However, the reason for prioritising it should be documented.

---

## 6. Creating a candidate gene prioritisation workflow

Candidate gene prioritisation is a decision-making process.

It is not a statistical test that automatically identifies the most important gene.

### Step 1: Identify statistically supported genes

For example:

```r
significant_genes <- subset(
    res_df,
    !is.na(padj) &
    padj < 0.05
)
```

### Step 2: Examine effect sizes

```r
significant_genes <- significant_genes[
    order(
        abs(significant_genes$log2FoldChange),
        decreasing = TRUE
    ),
]
```

### Step 3: Examine average expression

```r
head(
    significant_genes[
        order(
            significant_genes$baseMean,
            decreasing = TRUE
        ),
    ]
)
```

Average expression should be considered alongside uncertainty and replicate-level patterns.

### Step 4: Examine biological relevance

Investigate whether the genes are associated with:

- The tissue being studied.
- The experimental treatment.
- The biological process of interest.
- Relevant molecular pathways.
- Previously reported phenotypes.

### Step 5: Examine independent evidence

Where possible, compare the candidates with:

- Published research.
- Publicly available expression datasets.
- Proteomic studies.
- Functional experiments.
- Genetic studies.
- Independent RNA-seq experiments.

### Step 6: Record the reason for prioritisation

For each candidate, document why it was selected.

For example:

```text
Candidate gene:

Reason for prioritisation:
- Statistically supported expression difference.
- Consistent pattern across biological replicates.
- Member of a relevant enriched biological process.
- Previous evidence in a related experimental system.

Further investigation:
- Confirm expression using an independent method.
- Examine protein-level evidence.
- Investigate the potential functional role.
```

This is an evidence-recording template, not a statement about a particular gene.

---

## 7. Understanding gene-level and pathway-level evidence

A pathway may contain several genes that contribute to the enrichment result.

It is important to examine these genes individually.

### Example

Suppose an enriched biological term contains:

```text
Gene_A
Gene_B
Gene_C
Gene_D
Gene_E
```

The differential expression results show:

| Gene | log2FC | Direction |
|---|---:|---|
| Gene_A | 1.8 | Upregulated |
| Gene_B | 1.2 | Upregulated |
| Gene_C | -1.5 | Downregulated |
| Gene_D | 0.2 | Small positive change |
| Gene_E | -0.1 | Small negative change |

These values are illustrative.

The pathway contains genes with different expression directions.

Therefore, it would be inaccurate to conclude that the entire pathway is activated.

### Inspect genes contributing to GO enrichment

```r
go_results <- as.data.frame(ego_bp_up)

head(go_results)
```

The `geneID` column contains genes associated with each enriched term.

Extract the genes from the first term:

```r
first_term_genes <- strsplit(
    go_results$geneID[1],
    "/"
)[[1]]

first_term_genes
```

Depending on the enrichment settings, these identifiers may be gene symbols or another identifier type.

### Compare contributing genes with DESeq2 results

If the enrichment object uses readable gene symbols, prepare a results table containing matching gene symbols before joining.

For example, if `res_annotated` contains a `SYMBOL` column:

```r
pathway_genes <- merge(
    data.frame(
        SYMBOL = first_term_genes
    ),
    res_annotated,
    by = "SYMBOL",
    all.x = TRUE
)

pathway_genes
```

Inspect:

- Gene-level log2 fold changes.
- Adjusted p-values.
- Average expression.
- Functional annotations.

### Important

The gene identifiers used by the enrichment object must match the identifiers used in the differential expression table.

Do not assume that Ensembl IDs, Entrez IDs and gene symbols are interchangeable.

---

## 8. Understanding the limitations of bulk RNA-seq

Bulk RNA-seq measures gene expression across a population of cells or tissue material.

The resulting expression profile represents an aggregate signal.

This creates important interpretational limitations.

### 8.1 Changes in cell composition

Suppose a tissue contains:

- Cell type A.
- Cell type B.
- Cell type C.

If the proportion of these cell types changes between conditions, the bulk RNA-seq profile may change even when expression within each individual cell type remains similar.

For example, an increase in immune-cell abundance may increase the expression of immune-associated genes in the tissue-level dataset.

This does not necessarily mean that the original resident cells increased expression of those genes.

### 8.2 Cannot directly identify individual cell populations

Bulk RNA-seq does not directly show which individual cell type expresses a particular gene.

Additional information may be needed, such as:

- Single-cell RNA-seq.
- Spatial transcriptomics.
- Cell sorting.
- Immunostaining.
- In situ hybridisation.
- Cell-type-specific experiments.

### 8.3 RNA abundance is not protein abundance

An increase in mRNA does not necessarily produce an equivalent increase in protein.

Protein abundance may be affected by:

- Translation.
- Protein degradation.
- Post-translational modification.
- Protein localisation.
- Protein stability.

### 8.4 Association is not causation

A gene may be differentially expressed because it responds to a treatment.

This does not establish that the gene causes the phenotype.

Functional experiments are required to investigate causality.

### 8.5 Temporal information may be limited

A single RNA-seq time point provides a snapshot of expression.

It may not reveal:

- Which changes occurred first.
- Which changes are temporary.
- Which changes are sustained.
- Whether one gene regulates another over time.

Time-course experiments can provide additional information.

---

## 9. Distinguishing observations, interpretations and hypotheses

A strong research report separates what the analysis directly shows from what is inferred.

### Observation

A statement directly supported by the analysis.

Example:

```text
The analysis identified a set of genes with
adjusted p-values below the selected threshold.
```

### Interpretation

An explanation of what the observed results may indicate.

Example:

```text
The expression pattern may be consistent with
a change in cellular migration-associated processes.
```

### Hypothesis

A proposed explanation that requires further investigation.

Example:

```text
The treatment may influence tissue remodelling
through changes in migration-associated signalling.
```

### Why is this distinction important?

It prevents an exploratory computational result from being presented as a confirmed biological mechanism.

A good interpretation acknowledges uncertainty and alternative explanations.

---

## 10. Comparing RNA-seq findings with published research

Literature comparison helps establish whether the observed findings are consistent with existing knowledge.

### Questions to investigate

1. Has the gene been reported in the same tissue?
2. Has it been associated with a similar biological condition?
3. Does its reported function agree with the observed expression direction?
4. Have similar pathways been identified in independent datasets?
5. Are there contradictory findings?
6. Were the previous studies performed in comparable experimental systems?

### Recommended literature search process

For each candidate gene:

1. Search using the official gene symbol.
2. Confirm the organism.
3. Review gene function and annotation.
4. Search for studies involving the relevant tissue.
5. Search for studies involving the experimental condition.
6. Review primary research papers.
7. Record the supporting evidence and its limitations.

### Example search structure

```text
"GENE_SYMBOL" AND tissue
"GENE_SYMBOL" AND experimental condition
"GENE_SYMBOL" AND biological process
"GENE_SYMBOL" AND RNA-seq
```

Replace `GENE_SYMBOL` with the actual gene symbol.

### Important

Do not use a paper discussing a gene in a completely different biological system as direct proof of its role in your experiment.

Related studies can support a hypothesis, but the experimental context must be considered.

---

## 11. Independent validation of RNA-seq findings

Computational analysis can identify candidate genes, but important findings may need independent validation.

### 11.1 Quantitative PCR (qPCR)

qPCR can be used to examine the expression of selected genes in independent biological samples.

It is commonly used to validate RNA-level expression patterns.

Important considerations include:

- Primer specificity.
- Reference gene selection.
- Biological replication.
- Technical replication.
- RNA quality.
- Appropriate normalisation.

### 11.2 Western blotting

Western blotting can investigate protein abundance.

It provides evidence at the protein level, which may not directly correspond to mRNA expression.

### 11.3 Immunofluorescence

Immunofluorescence can investigate:

- Protein localisation.
- Spatial distribution.
- Expression in specific tissue regions.
- Differences between cell populations.

### 11.4 In situ hybridisation

In situ hybridisation can identify where particular RNA transcripts are expressed within a tissue.

### 11.5 Functional experiments

Depending on the biological question, functional experiments may include:

- Gene knockdown.
- Gene knockout.
- Overexpression.
- CRISPR-based perturbation.
- Pharmacological inhibition.
- Cell migration assays.
- Cell proliferation assays.
- Differentiation assays.

### Important

Validation should be selected according to the biological claim being investigated.

For example:

- qPCR can support an RNA-expression finding.
- Western blotting can support a protein-abundance finding.
- Functional perturbation can help investigate whether a gene contributes to a phenotype.

No single validation method answers every biological question.

---

## 12. Preparing a final candidate gene table

A final candidate gene table should bring together statistical, functional and biological information.

Recommended columns:

| Column | Description |
|---|---|
| Gene ID | Stable gene identifier |
| Gene symbol | Official gene symbol |
| baseMean | Average normalised expression |
| log2FC | Estimated expression change |
| padj | Adjusted p-value |
| Direction | Upregulated or downregulated |
| Biological process | Relevant GO annotation |
| Pathway | Relevant pathway annotation |
| Literature evidence | Relevant published findings |
| Validation status | Whether independent validation is available |

### Create a direction column

```r
res_annotated$Direction <- ifelse(
    is.na(res_annotated$padj),
    "Not assessed",
    ifelse(
        res_annotated$padj < 0.05 &
        res_annotated$log2FoldChange > 0,
        "Upregulated",
        ifelse(
            res_annotated$padj < 0.05 &
            res_annotated$log2FoldChange < 0,
            "Downregulated",
            "Not significant"
        )
    )
)
```

### Select significant genes

```r
candidate_table <- subset(
    res_annotated,
    !is.na(padj) &
    padj < 0.05
)
```

### Sort by adjusted p-value

```r
candidate_table <- candidate_table[
    order(candidate_table$padj),
]
```

### Export the table

```r
write.csv(
    candidate_table,
    "results/final_report/Candidate_gene_table.csv",
    row.names = FALSE
)
```

### Important

This produces a statistically selected candidate table.

It does not automatically establish biological priority.

Add pathway, literature and validation evidence through a documented annotation process.

---

## 13. Creating a final analysis summary

A final RNA-seq summary should communicate the main findings without reproducing every intermediate result.

A useful summary includes:

### 13.1 Experimental overview

Describe:

- Organism.
- Tissue or cell type.
- Experimental conditions.
- Number of biological replicates.
- Sequencing strategy.
- Reference genome and annotation version.

### 13.2 Data quality

Summarise:

- Raw read quality.
- Trimming results.
- Alignment rates.
- Mapping quality.
- Read-count distribution.
- Any samples requiring investigation.

### 13.3 Differential expression

Report:

- Statistical method.
- Design formula.
- Contrast.
- Multiple-testing correction.
- Number of genes tested.
- Number of significant genes.
- Number of upregulated genes.
- Number of downregulated genes.

### 13.4 Functional enrichment

Report:

- Databases used.
- ORA or GSEA.
- Background gene universe.
- Identifier mapping method.
- Adjusted p-value threshold.
- Important enriched terms.
- Genes contributing to the findings.

### 13.5 Biological interpretation

Discuss:

- How the findings relate to the original research question.
- Which results are supported by multiple sources of evidence.
- Which findings are exploratory.
- Alternative explanations.
- Limitations.
- Further experiments required.

---

## 14. Writing the results section

A research results section should present findings in a logical order.

### Suggested structure

**Paragraph 1: Sequencing and data quality**

Describe the sequencing dataset and quality-control outcomes.

**Paragraph 2: Differential expression**

Report the number of genes identified and summarise the major expression patterns.

**Paragraph 3: Visualisation**

Describe relevant PCA, volcano plots, heatmaps or individual gene-expression plots.

**Paragraph 4: Functional enrichment**

Describe the main enriched biological processes and pathways.

**Paragraph 5: Candidate genes**

Highlight selected genes and explain the evidence supporting their prioritisation.

### Example reporting template

The following is a writing template. Replace the bracketed text with actual analysis results.

```text
Differential expression analysis was performed
using DESeq2 to compare [experimental condition]
with [control condition].

A total of [number] genes were tested, of which
[number] genes met the selected adjusted
p-value threshold.

Among these genes, [number] showed higher
expression in [condition], while [number]
showed lower expression.

Functional enrichment analysis was performed
using [database and method]. The analysis
identified enriched terms associated with
[biological processes].

Genes contributing to these terms were examined
using their differential expression statistics,
expression patterns and functional annotations.

Based on the combined evidence, [candidate genes]
were prioritised for further investigation.

These findings suggest [carefully qualified
interpretation]. Additional experiments are
required to determine the functional significance
of the observed expression changes.
```

### Important

Never insert invented gene counts, p-values or pathway results into a research report.

Every reported result should be traceable to the actual analysis output.

---

## 15. Preparing a reproducibility record

A reproducible analysis should allow another researcher to understand how the results were generated.

Record the following information.

### Experimental information

- Sample identifiers.
- Experimental conditions.
- Biological replicate numbers.
- Sample collection details.
- Relevant experimental metadata.

### Computational information

- Reference genome.
- Genome annotation release.
- Software versions.
- Package versions.
- Analysis parameters.
- Statistical design formula.
- Differential expression contrast.
- Filtering criteria.
- Enrichment database.
- Gene identifier conversion method.

### File information

- Input file names.
- Output file names.
- Script names.
- File formats.
- Data source or accession.
- Date of analysis.

### Record R package versions

```r
sessionInfo()
```

Save the session information:

```r
writeLines(
    capture.output(sessionInfo()),
    "results/final_report/sessionInfo.txt"
)
```

### Save analysis parameters

```r
analysis_parameters <- list(
    organism = "Human",
    contrast = c(
        "Condition",
        "Treated",
        "Control"
    ),
    adjusted_pvalue_threshold = 0.05,
    enrichment_method = "ORA",
    enrichment_background = "Genes tested by DESeq2",
    gene_identifier = "Entrez ID"
)

saveRDS(
    analysis_parameters,
    "results/final_report/analysis_parameters.rds"
)
```

These values are examples and must be changed to match the actual experiment.

---

## 16. Recommended final project structure

After completing the bulk RNA-seq workflow, organise the project as follows:

```text
Embryo_RNAseq/
│
├── data/
│   ├── raw/
│   ├── trimmed/
│   └── reference/
│
├── metadata/
│   └── sample_metadata.csv
│
├── results/
│   │
│   ├── quality_control/
│   │
│   ├── alignment/
│   │
│   ├── quantification/
│   │
│   ├── differential_expression/
│   │   ├── DESeq2_all_results.csv
│   │   ├── DESeq2_significant_genes.csv
│   │   ├── DESeq2_upregulated_genes.csv
│   │   ├── DESeq2_downregulated_genes.csv
│   │   ├── DESeq2_object.rds
│   │   ├── Volcano_plot.pdf
│   │   ├── PCA_plot.pdf
│   │   └── Expression_heatmap.pdf
│   │
│   ├── enrichment/
│   │   ├── GO_BP_upregulated.csv
│   │   ├── GO_BP_downregulated.csv
│   │   ├── KEGG_upregulated.csv
│   │   ├── GSEA_GO_BP.csv
│   │   └── GO_BP_dotplot.pdf
│   │
│   └── final_report/
│       ├── Candidate_gene_table.csv
│       ├── analysis_parameters.rds
│       └── sessionInfo.txt
│
├── scripts/
│   ├── quality_control.sh
│   ├── trimming.sh
│   ├── alignment.sh
│   ├── quantification.sh
│   ├── DESeq2_analysis.R
│   ├── DGE_results_visualisation.R
│   ├── Functional_enrichment_analysis.R
│   └── Final_RNAseq_summary.R
│
└── README.md
```

The exact directory structure may differ depending on the tools and workflow used.

---

## 17. Common mistakes during biological interpretation

### Mistake 1: Treating every differentially expressed gene as a causal gene

Differential expression demonstrates an association with the experimental condition.

It does not prove causality.

### Mistake 2: Interpreting enrichment as pathway activation

Enrichment indicates over-representation or coordinated ranking of genes.

It does not automatically establish activation or inhibition.

### Mistake 3: Ignoring cell composition

Bulk RNA-seq measures a mixture of cell populations.

Changes in cell abundance can influence the observed expression profile.

### Mistake 4: Ignoring biological replicates

A result influenced by one unusual sample should be investigated before drawing conclusions.

### Mistake 5: Selecting candidates using p-values alone

Consider expression magnitude, uncertainty, replicate consistency and biological relevance.

### Mistake 6: Treating RNA expression as protein activity

Transcript abundance and protein abundance are related but are not interchangeable.

### Mistake 7: Overstating literature evidence

Findings from a different organism, tissue or experimental condition may not directly apply.

### Mistake 8: Reporting only significant findings

Also report the analysis design, relevant quality-control findings and limitations.

### Mistake 9: Failing to preserve analysis parameters

Without software versions, reference information and parameters, reproducing the analysis becomes difficult.

---

## 18. Final bulk RNA-seq workflow checklist

Use this checklist to review a completed bulk RNA-seq analysis.

### Data acquisition and preparation

- [ ] Raw sequencing data obtained.
- [ ] Sample metadata prepared.
- [ ] Reference genome and annotation selected.
- [ ] Input files organised.

### Quality control

- [ ] Raw read quality assessed.
- [ ] Adapter and quality trimming performed where required.
- [ ] Post-trimming quality assessed.
- [ ] Alignment quality examined.
- [ ] Unexpected samples investigated.

### Quantification and differential expression

- [ ] Gene-level counts generated.
- [ ] Count matrix prepared.
- [ ] Sample metadata matched to count-matrix columns.
- [ ] Low-information genes filtered appropriately.
- [ ] DESeq2 design formula specified.
- [ ] Appropriate contrast selected.
- [ ] Differential expression results generated.
- [ ] Adjusted p-values examined.
- [ ] Effect sizes reviewed.

### Visualisation

- [ ] Volcano plot generated.
- [ ] MA plot generated.
- [ ] PCA plot generated.
- [ ] Heatmap generated.
- [ ] Individual gene expression inspected.
- [ ] Biological replicates examined.

### Functional enrichment

- [ ] Gene identifiers checked.
- [ ] Annotation database matched to the organism.
- [ ] Background gene universe selected.
- [ ] ORA performed where appropriate.
- [ ] GSEA performed where appropriate.
- [ ] Adjusted p-values examined.
- [ ] Contributing genes inspected.
- [ ] Enrichment plots generated.

### Biological interpretation

- [ ] Results connected to the research question.
- [ ] Candidate genes prioritised transparently.
- [ ] Alternative explanations considered.
- [ ] Bulk RNA-seq limitations acknowledged.
- [ ] Association distinguished from causation.
- [ ] Independent validation considered.

### Reporting and reproducibility

- [ ] Final result tables exported.
- [ ] Figures saved.
- [ ] Software and package versions recorded.
- [ ] Reference genome and annotation recorded.
- [ ] Analysis parameters saved.
- [ ] Results and scripts organised.

---

## 19. Chapter summary

In this chapter, we covered:

- Integrating differential expression and enrichment results.
- Building candidate gene evidence tables.
- Prioritising genes using multiple sources of evidence.
- Examining pathway-contributing genes.
- Understanding bulk RNA-seq limitations.
- Distinguishing observations, interpretations and hypotheses.
- Comparing findings with published research.
- Independent validation methods.
- Preparing final candidate gene tables.
- Writing a research results section.
- Recording analysis parameters.
- Organising a reproducible RNA-seq project.
- Reviewing the complete bulk RNA-seq workflow.

The main outcome is the ability to move from computational RNA-seq outputs to a careful, evidence-based biological interpretation.

---

## 20. References and further reading

1. Conesa, A. et al. (2016). A survey of best practices for RNA-seq data analysis. *Genome Biology*, 17, 13.
   https://doi.org/10.1186/s13059-016-0881-8

2. Love, M. I., Huber, W., and Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15, 550.
   https://doi.org/10.1186/s13059-014-0550-8

3. Yu, G., Wang, L. G., Han, Y., and He, Q. Y. (2012). clusterProfiler: an R package for comparing biological themes among gene clusters. *OMICS*, 16(5), 284–287.
   https://doi.org/10.1089/omi.2011.0118

4. Gene Ontology Consortium:
   https://geneontology.org/

5. Reactome:
   https://reactome.org/

6. Bioconductor:
   https://www.bioconductor.org/

7. DESeq2 documentation:
   https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html

8. clusterProfiler documentation:
   https://yulab-smu.top/biomedical-knowledge-mining-book/

---

**End of Chapter 12**
