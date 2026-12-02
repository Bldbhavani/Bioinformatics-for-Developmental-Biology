

# Chapter 09 — DNA Methylation Analysis in Developmental Biology: Case Studies and Interpretation

## 1. Introduction

DNA methylation is an important epigenetic mechanism involved in development, cellular differentiation, genomic stability and gene regulation.

During development, cells with essentially the same genome acquire different identities.

For example:

- Embryonic stem cells can differentiate into multiple cell types.
- Cells of the developing nervous system acquire specialised functions.
- Mesodermal progenitors develop into muscle, blood and other tissues.
- Extraembryonic cells contribute to structures that support embryonic development.
- Germ cells undergo extensive epigenetic reprogramming.

DNA methylation patterns can change during these processes.

Studying these changes helps researchers investigate how epigenetic regulation is associated with developmental transitions and disease.

This chapter focuses on applying DNA methylation analysis to developmental biology questions.

We will cover:

1. DNA methylation during early embryonic development.
2. Epigenetic reprogramming.
3. DNA methylation during stem-cell differentiation.
4. Imprinting and allele-specific methylation.
5. Placental and extraembryonic development.
6. Implantation and endometrial biology.
7. Miscarriage and pregnancy-loss research.
8. Developmental epigenomics experimental design.
9. Practical analysis of a hypothetical developmental dataset.
10. Interpretation, limitations and reporting.

---

## 2. DNA Methylation During Early Embryonic Development

Early embryonic development involves major changes in the epigenetic landscape.

After fertilisation, the parental genomes undergo extensive epigenetic reprogramming.

DNA methylation patterns are altered as the embryo progresses through early developmental stages.

### 2.1 Fertilisation and early development

The early developmental sequence includes:

```text
Oocyte
  |
  v
Fertilisation
  |
  v
One-cell zygote
  |
  v
Two-cell embryo
  |
  v
Four-cell embryo
  |
  v
Eight-cell embryo
  |
  v
Morula
  |
  v
Blastocyst
```

During these stages, the embryo undergoes changes in:

- DNA methylation.
- Histone modifications.
- Chromatin organisation.
- Gene expression.
- Transcriptional activity.
- Cell identity.

These processes are coordinated rather than independent.

### 2.2 Global DNA methylation reprogramming

Following fertilisation, extensive changes in DNA methylation occur.

In many mammalian species, the paternal and maternal genomes undergo different early demethylation dynamics.

The mechanisms and timing vary between species.

Broadly, DNA methylation is reduced during early development, while certain genomic regions retain methylation or are protected from complete erasure.

Later, DNA methylation patterns are re-established during development.

This process contributes to the establishment of cell-specific epigenetic states.

### 2.3 Why study methylation during embryogenesis?

Researchers may investigate:

- Whether methylation changes accompany embryonic genome activation.
- How epigenetic states differ between developmental stages.
- Whether specific regulatory regions change methylation.
- How methylation patterns relate to cell-fate specification.
- Whether abnormal epigenetic patterns are associated with developmental defects.

A methylation difference between two embryo stages does not automatically establish that methylation caused a developmental transition.

It may be a consequence, a contributing mechanism, or a correlated feature.

---

## 3. Epigenetic Reprogramming

Epigenetic reprogramming describes changes in epigenetic information that occur during particular biological processes.

Two important contexts are:

1. Early embryonic development.
2. Germ-cell development.

### 3.1 Reprogramming after fertilisation

Following fertilisation, the parental genomes undergo extensive epigenetic changes.

These changes help establish the epigenetic environment required for early development.

Researchers can compare methylation profiles across stages such as:

- Oocyte.
- Zygote.
- Two-cell embryo.
- Four-cell embryo.
- Morula.
- Blastocyst.

### 3.2 Reprogramming during germ-cell development

Primordial germ cells undergo extensive epigenetic reprogramming.

This includes changes in DNA methylation and the erasure of many inherited methylation patterns.

Later, sex-specific methylation patterns are established during gamete development.

These processes are important for understanding genomic imprinting and inheritance.

### 3.3 Experimental considerations

Embryonic and germ-cell samples may contain very small amounts of DNA.

Therefore, experimental design must consider:

- Low-input DNA requirements.
- Sample amplification.
- Sequencing depth.
- Biological replication.
- Developmental-stage accuracy.
- Cell composition.
- Technical batch effects.

Low-input methods can introduce biases.

The limitations of the assay must be considered before comparing methylation profiles.

---

## 4. DNA Methylation and Stem-Cell Differentiation

Stem-cell differentiation involves changes in gene expression and cellular identity.

Epigenetic mechanisms help establish and maintain these cell-specific states.

DNA methylation is one component of this regulation.

### 4.1 Stem-cell maintenance

Pluripotent stem cells can differentiate into multiple cell types.

Their molecular state is maintained by coordinated transcriptional and epigenetic regulatory networks.

Researchers may examine genes associated with pluripotency, including:

- POU5F1 (OCT4).
- SOX2.
- NANOG.
- KLF4.
- ESRRB, depending on the species and pluripotent state.

The methylation state of regulatory regions associated with these genes may change during differentiation.

However, gene expression and methylation should be measured rather than inferred from one another.

### 4.2 Differentiation into specialised cell types

Consider a hypothetical experiment in which pluripotent stem cells are differentiated into a specialised cell type.

The experiment collects samples at three stages:

```text
Pluripotent stem cells
          |
          v
Early differentiation
          |
          v
Intermediate differentiation
          |
          v
Mature cell population
```

Researchers may investigate:

- Changes in promoter methylation.
- Changes in enhancer-associated methylation.
- Methylation of lineage-associated genes.
- Changes in cell-type-specific regulatory regions.

### 4.3 Example research question

**Research question:**

Do DNA methylation changes accompany the transition from pluripotency to a specialised cell state?

Possible analyses:

1. Compare methylation between pluripotent and differentiated cells.
2. Identify differentially methylated positions.
3. Identify differentially methylated regions.
4. Annotate DMRs relative to genes and regulatory elements.
5. Compare methylation changes with RNA-seq expression.
6. Validate selected regions using targeted methylation assays.

### 4.4 Important interpretation

If a pluripotency-associated promoter becomes more methylated during differentiation, this may be consistent with reduced transcriptional activity.

However, the conclusion requires supporting expression and regulatory evidence.

A promoter methylation change alone does not prove that the associated gene has been switched off.

---

## 5. Genomic Imprinting and DNA Methylation

Genomic imprinting is an epigenetic process in which gene expression depends on whether an allele was inherited from the mother or the father.

For some imprinted genes, one parental allele is preferentially expressed while the other is silenced or expressed at a different level.

DNA methylation is involved in regulating many imprinted regions.

### 5.1 Parent-of-origin effects

An individual inherits one copy of most autosomal genes from each parent.

For an imprinted gene, the two parental copies may not contribute equally to expression.

```text
Maternal allele
      |
      v
Parent-specific epigenetic state
      |
      v
Gene expression pattern

Paternal allele
      |
      v
Different parent-specific epigenetic state
      |
      v
Different gene expression pattern
```

The actual expression pattern depends on the imprinted locus.

### 5.2 Imprinting control regions

Imprinting control regions are genomic regions involved in regulating parent-specific expression.

Many contain differentially methylated regions established during gamete development.

These methylation patterns can be maintained after fertilisation.

### 5.3 Examples of imprinted genes

Examples include:

- H19.
- IGF2.
- SNRPN.
- KCNQ1OT1.
- PEG3.

These genes are involved in different biological processes, including growth and development.

### 5.4 Why imprinting matters in methylation analysis

A bulk methylation value near 50% does not necessarily indicate that half of the cells are methylated.

At an imprinted locus, approximately 50% methylation may reflect methylation of one parental allele and lack of methylation of the other.

Interpretation therefore requires consideration of:

- Parent-of-origin information.
- Allele-specific methylation.
- Genetic variation.
- Sample composition.
- Sequencing read coverage.

### 5.5 Allele-specific methylation

Allele-specific methylation analysis investigates whether methylation differs between the two parental or genetic alleles.

This generally requires informative genetic variants and sequencing reads that can be assigned to the relevant alleles.

Ordinary bulk methylation analysis cannot automatically distinguish maternal and paternal methylation.

---

## 6. DNA Methylation in Placental and Extraembryonic Development

The placenta is a specialised organ that supports fetal development.

It contributes to:

- Nutrient exchange.
- Gas exchange.
- Waste removal.
- Hormone production.
- Maternal-fetal communication.
- Immunological regulation.

Placental development involves specialised cell populations and dynamic gene-regulatory programmes.

DNA methylation can contribute to the regulation of these processes.

### 6.1 Placental cell populations

The placenta contains multiple cell types, including trophoblast populations.

Examples include:

- Cytotrophoblasts.
- Syncytiotrophoblasts.
- Extravillous trophoblasts.

Different cell populations have distinct molecular characteristics.

Their DNA methylation profiles may also differ.

### 6.2 Research questions

Researchers may investigate:

- How methylation changes during trophoblast differentiation.
- Whether placental DMRs differ between developmental stages.
- Whether specific regulatory regions show altered methylation in pregnancy complications.
- Whether methylation changes are associated with altered gene expression.

### 6.3 Cell composition as a major consideration

Placental tissue is heterogeneous.

A difference in bulk methylation between two placental samples may reflect:

1. A true methylation change within a cell type.
2. A change in the proportion of cell types.
3. Both processes occurring together.

For example, if one sample contains more of a trophoblast population with a distinct methylation profile, the average methylation level may change.

Possible approaches include:

- Purifying specific cell populations.
- Estimating cell composition.
- Including relevant covariates.
- Using cell-resolved molecular assays.

### 6.4 Placental sampling considerations

Record:

- Gestational age.
- Sampling location.
- Tissue processing method.
- Maternal tissue contamination.
- Cell composition.
- Clinical characteristics.
- Storage conditions.

These factors can influence molecular measurements and comparisons.

---

## 7. DNA Methylation in Implantation and Endometrial Biology

Implantation involves communication between the developing embryo and the receptive endometrium.

The process requires coordinated changes in:

- Endometrial epithelial cells.
- Stromal cells.
- Immune cells.
- Vascular cells.
- Embryonic and trophoblast-associated cell populations.

Epigenetic regulation may contribute to the establishment of endometrial receptivity and decidualisation.

### 7.1 Endometrial receptivity

The endometrium undergoes cyclic changes during the menstrual cycle.

During the receptive phase, the tissue becomes suitable for embryo attachment and implantation.

Researchers may investigate whether DNA methylation changes are associated with:

- Endometrial differentiation.
- Hormonal responses.
- Cell adhesion.
- Tissue remodelling.
- Immune regulation.
- Receptivity-associated gene expression.

### 7.2 Decidualisation

Decidualisation is the differentiation of endometrial stromal cells into specialised decidual cells.

It involves changes in gene expression, cellular morphology and tissue function.

A possible research design is:

```text
Endometrial stromal cells
          |
          v
Untreated condition
          |
          | Decidualisation stimulus
          v
Decidualised cells
          |
          v
DNA methylation analysis
          |
          v
RNA-seq analysis
          |
          v
Integrated interpretation
```

### 7.3 Example research questions

- Are methylation changes associated with decidualisation?
- Do promoter-associated DMRs overlap genes involved in cell adhesion?
- Are methylation changes accompanied by altered expression?
- Do different endometrial cell populations show distinct methylation profiles?

### 7.4 Important limitation

A methylation difference in endometrial tissue cannot automatically be attributed to altered embryo-endometrium communication.

The embryo may not have been included in the experiment.

The experimental design must support the biological question being asked.

---

## 8. DNA Methylation in Miscarriage and Pregnancy-Loss Research

Pregnancy loss is biologically complex and can involve genetic, developmental, placental, immunological, hormonal and other factors.

DNA methylation analysis may help investigate epigenetic differences associated with pregnancy loss.

### 8.1 Potential research questions

Researchers may ask:

- Do pregnancy-loss samples show different methylation profiles from comparison samples?
- Are specific placental or embryonic regulatory regions differentially methylated?
- Are methylation changes associated with altered expression of developmental genes?
- Do methylation patterns differ between clinically defined subgroups?

### 8.2 Experimental design

A possible study could compare appropriately characterised tissue samples from two clinical groups.

The exact tissue and comparison depend on the research question.

Important information includes:

- Clinical classification.
- Gestational age.
- Sample source.
- Tissue composition.
- Maternal characteristics relevant to the study.
- Genetic findings, where available.
- Sample processing.
- Biological replicate numbers.

### 8.3 Confounding factors

Pregnancy-loss studies require particular attention to confounding.

Potential confounders include:

- Gestational age.
- Maternal age.
- Fetal chromosomal abnormalities.
- Tissue composition.
- Maternal cell contamination.
- Placental pathology.
- Sample storage and processing.
- Clinical heterogeneity.

A methylation difference between clinical groups does not establish that the difference caused pregnancy loss.

It may be a consequence of the condition or reflect differences in the sampled tissue.

### 8.4 Interpreting candidate genes

Suppose a DMR is associated with a gene involved in cell adhesion.

A careful interpretation would be:

"The DMR overlaps a regulatory region associated with a cell-adhesion gene. This suggests a candidate epigenetic association that could be investigated alongside gene-expression and functional data."

Avoid stating:

"The methylation change caused defective implantation."

The second statement makes a causal claim that requires additional evidence.

---

## 9. Designing a Developmental DNA Methylation Experiment

Good analysis begins with appropriate experimental design.

### 9.1 Define the biological question

The research question should determine:

- Sample type.
- Developmental stage.
- Sequencing method.
- Number of biological replicates.
- Statistical model.
- Required validation.

Example:

"Which genomic regions show different DNA methylation patterns during stem-cell differentiation?"

### 9.2 Select the methylation assay

Different technologies measure different aspects of DNA methylation.

| Method | Main measurement | Important consideration |
|---|---|---|
| Whole-genome bisulfite sequencing (WGBS) | Genome-wide cytosine methylation | High sequencing and analysis requirements |
| Reduced representation bisulfite sequencing (RRBS) | Methylation in selected CpG-rich regions | Does not provide uniform genome-wide coverage |
| Targeted bisulfite sequencing | Methylation at selected regions | Requires predefined target regions |
| Array-based methylation profiling | Methylation at predefined probes | Limited to represented sites |
| Nanopore-based approaches | Direct DNA modification signals | Depends on validated modification-calling models and assay configuration |

### 9.3 Select biological replicates

Biological replicates represent independent biological units.

Examples:

- Independent embryo collections.
- Independently derived cell cultures.
- Different biological donors.
- Independent animal samples.

Repeated sequencing of the same DNA sample is not equivalent to independent biological replication.

The required number of replicates depends on biological variability, effect size, statistical power and study design.

### 9.4 Record metadata

A sample metadata table may contain:

```text
sample_id
condition
developmental_stage
tissue
biological_replicate
batch
sex
gestational_age
sequencing_run
```

Only include variables relevant to the actual study.

A sample metadata table can be created in R:

```r
sample_metadata <- data.frame(
  sample_id = c(
    "Control_1",
    "Control_2",
    "Treatment_1",
    "Treatment_2"
  ),
  condition = c(
    "Control",
    "Control",
    "Treatment",
    "Treatment"
  ),
  developmental_stage = c(
    "Stage_A",
    "Stage_A",
    "Stage_A",
    "Stage_A"
  ),
  batch = c(
    "Batch_1",
    "Batch_2",
    "Batch_1",
    "Batch_2"
  )
)

sample_metadata
```

This is an illustrative metadata structure, not a recommended universal sample size.

### 9.5 Avoid confounding between condition and batch

Suppose all control samples are processed in Batch 1 and all treatment samples in Batch 2.

```text
Control   -> Batch 1
Treatment -> Batch 2
```

The biological condition and technical batch are completely confounded.

A statistical model cannot reliably separate their effects.

A better design distributes both conditions across processing batches where possible.

For example:

```text
Batch 1:
Control and Treatment samples

Batch 2:
Control and Treatment samples
```

Randomisation and balanced processing help reduce technical bias.

---

## 10. Practical Analysis: Comparing Methylation Across Developmental Stages

This section demonstrates how to inspect and summarise methylation measurements across stages.

The example is illustrative and uses a small artificial dataset.

It is not a substitute for statistical differential methylation testing using biological replicates.

### 10.1 Create an example dataset

```r
developmental_methylation <- data.frame(
  region = rep(
    c("Region_A", "Region_B", "Region_C"),
    each = 4
  ),
  sample = rep(
    c("Stage1_1", "Stage1_2",
      "Stage2_1", "Stage2_2"),
    times = 3
  ),
  stage = rep(
    c("Stage1", "Stage1",
      "Stage2", "Stage2"),
    times = 3
  ),
  methylation = c(
    0.20, 0.24, 0.70, 0.74,
    0.75, 0.78, 0.30, 0.34,
    0.40, 0.42, 0.45, 0.47
  )
)

developmental_methylation
```

Each row represents one region measured in one sample.

The methylation values are proportions between 0 and 1.

### 10.2 Calculate group means

```r
aggregate(
  methylation ~ region + stage,
  data = developmental_methylation,
  FUN = mean
)
```

This summarises average methylation by region and developmental stage.

### 10.3 Calculate methylation differences

```r
stage_summary <- aggregate(
  methylation ~ region + stage,
  data = developmental_methylation,
  FUN = mean
)

stage1 <- subset(
  stage_summary,
  stage == "Stage1"
)

stage2 <- subset(
  stage_summary,
  stage == "Stage2"
)

comparison <- merge(
  stage1,
  stage2,
  by = "region",
  suffixes = c("_Stage1", "_Stage2")
)

comparison$methylation_difference <-
  comparison$methylation_Stage2 -
  comparison$methylation_Stage1

comparison
```

Interpretation:

- Positive difference: higher average methylation in Stage 2.
- Negative difference: lower average methylation in Stage 2.
- Difference near zero: similar average methylation.

These summaries are descriptive.

They do not provide statistical evidence of differential methylation.

### 10.4 Visualise developmental methylation patterns

```r
install.packages("ggplot2")

library(ggplot2)

ggplot(
  developmental_methylation,
  aes(
    x = stage,
    y = methylation,
    group = region,
    colour = region
  )
) +
  geom_point(
    position = position_jitter(width = 0.05),
    size = 2
  ) +
  geom_line(
    stat = "summary",
    fun = mean,
    aes(group = region)
  ) +
  labs(
    title = "DNA Methylation Across Developmental Stages",
    x = "Developmental stage",
    y = "Methylation proportion"
  ) +
  theme_classic()
```

The plot displays sample-level observations and group means.

The small example is intended to demonstrate visualisation, not to establish a developmental methylation trend.

### 10.5 Why this example is not differential methylation testing

The example calculates averages and differences.

A proper differential methylation analysis must account for:

- Biological replication.
- Sequencing coverage.
- Methylated and unmethylated read counts.
- Biological variability.
- Experimental design.
- Multiple testing.

For sequencing-based methylation analysis, use an appropriate statistical method such as DSS or methylKit, with inputs and models suited to the assay.

Do not apply an ordinary t-test to every CpG and treat the resulting P-values as a complete methylation analysis.

---

## 11. Integrating Developmental Methylation with Gene Expression

Combining methylation and RNA-seq can help investigate whether epigenetic changes are associated with transcriptional changes during development.

### 11.1 Define the integration unit

Before integration, decide whether the comparison is based on:

- A promoter associated with a gene.
- A gene-body region.
- An enhancer linked to a gene.
- A broader regulatory region.

The mapping strategy should be established before examining the expression results.

### 11.2 Prepare an example integration table

```r
integrated_results <- data.frame(
  gene = c(
    "Gene_A",
    "Gene_B",
    "Gene_C"
  ),
  methylation_difference = c(
    0.35,
    -0.25,
    0.10
  ),
  log2FoldChange = c(
    -1.2,
    1.0,
    0.2
  ),
  adjusted_pvalue = c(
    0.01,
    0.03,
    0.40
  )
)

integrated_results
```

The values are illustrative.

### 11.3 Classify the direction of changes

```r
integrated_results$methylation_direction <-
  ifelse(
    integrated_results$methylation_difference > 0,
    "Increased methylation",
    ifelse(
      integrated_results$methylation_difference < 0,
      "Decreased methylation",
      "No change"
    )
  )

integrated_results$expression_direction <-
  ifelse(
    integrated_results$log2FoldChange > 0,
    "Increased expression",
    ifelse(
      integrated_results$log2FoldChange < 0,
      "Decreased expression",
      "No change"
    )
  )

integrated_results
```

This classification is descriptive.

It does not determine whether a gene is functionally activated or repressed.

### 11.4 Interpret cautiously

For promoter-associated DMRs, an increase in methylation accompanied by reduced expression may be consistent with transcriptional repression.

For gene-body or enhancer-associated DMRs, the relationship may be more complex.

A strong interpretation considers:

- DMR location.
- Methylation effect size.
- Gene-expression effect size.
- Statistical support in both datasets.
- Sample matching.
- Cell composition.
- Regulatory evidence.

### 11.5 Use matched biological samples

If methylation and RNA-seq are generated from different samples, sample-level correlations may not be meaningful.

For matched samples, the analysis should preserve the pairing between measurements.

For unmatched datasets, integration should be presented as a cross-dataset comparison rather than direct sample-level correlation.

---

## 12. Interpreting Developmental DNA Methylation Results

A useful interpretation separates observation, association and causation.

### 12.1 Observation

Example:

"A DMR was identified in a promoter-associated region, with higher methylation in the treatment group."

This describes the measured result.

### 12.2 Association

Example:

"The promoter-associated DMR overlapped a gene that also showed reduced expression in the treatment group."

This describes a relationship between two measured features.

### 12.3 Mechanistic hypothesis

Example:

"The methylation change may contribute to altered transcriptional regulation of the associated gene."

This proposes a possible mechanism.

### 12.4 Causal conclusion

A causal conclusion requires additional evidence.

Possible approaches include:

- Targeted epigenome editing.
- Functional perturbation.
- Reporter assays.
- Targeted methylation manipulation.
- Rescue experiments.
- Appropriate developmental model systems.

A cross-sectional methylation comparison alone cannot establish causality.

---

## 13. Common Analytical Challenges in Developmental Studies

### 13.1 Small sample availability

Early embryos and specialised developmental cell populations may be difficult to obtain in large numbers.

Possible consequences:

- Limited statistical power.
- Low DNA input.
- Greater sensitivity to technical variation.
- Difficulty estimating biological variability.

Use appropriate low-input methods and avoid treating technical replicates as biological replicates.

### 13.2 Developmental-stage heterogeneity

Two samples labelled with the same broad developmental stage may differ in their precise developmental timing.

This can influence methylation and gene-expression measurements.

Use clear staging criteria and record developmental timing.

### 13.3 Cell-type heterogeneity

Bulk tissue contains multiple cell populations.

Differences in cell proportions can affect average methylation.

Where possible, use purified populations or include cell-composition information.

### 13.4 Species differences

Epigenetic reprogramming and developmental timing differ between species.

For example, developmental timing and embryonic genome activation are not identical between mouse and human embryos.

Do not directly transfer stage-specific conclusions from one species to another without considering these differences.

### 13.5 Assay-specific limitations

Bisulfite-based sequencing does not distinguish 5-methylcytosine (5mC) from 5-hydroxymethylcytosine (5hmC).

Both can be read as protected cytosines in standard bisulfite sequencing.

This is particularly relevant in developmental systems where 5hmC may be biologically important.

If distinguishing these modifications is necessary, use an appropriate modification-specific method.

---

## 14. Reporting a Developmental DNA Methylation Study

A clear report should include the following.

### 14.1 Biological information

- Biological question.
- Species.
- Tissue or cell type.
- Developmental stage.
- Experimental conditions.
- Number of biological replicates.

### 14.2 Sequencing and analysis information

- DNA methylation assay.
- Sequencing platform.
- Reference genome assembly.
- Read alignment method.
- Methylation-calling method.
- Coverage filtering.
- Differential methylation method.
- DMR-calling parameters.

### 14.3 Annotation information

- Gene annotation database.
- CpG island annotation source.
- Promoter definition.
- DMR-to-gene mapping strategy.
- Functional enrichment method.
- Background gene universe.

### 14.4 Biological interpretation

- Number of significant DMRs.
- Distribution of methylation changes.
- Genomic feature annotation.
- Candidate genes.
- Enriched biological processes.
- Relationship with gene expression.
- Potential confounding factors.
- Validation experiments.
- Limitations.

---

## 15. Practical Checklist for Developmental DNA Methylation Analysis

Before analysis:

- [ ] Define the biological question.
- [ ] Confirm species and reference genome.
- [ ] Select the appropriate methylation assay.
- [ ] Identify biological replicates.
- [ ] Record developmental stage.
- [ ] Record tissue and cell-type information.
- [ ] Plan balanced sample processing.
- [ ] Prepare sample metadata.

During analysis:

- [ ] Perform sequencing quality control.
- [ ] Align reads using a suitable method.
- [ ] Extract methylation counts.
- [ ] Apply coverage filtering.
- [ ] Perform differential methylation analysis.
- [ ] Identify DMRs.
- [ ] Apply multiple-testing correction.
- [ ] Inspect effect sizes and coverage.
- [ ] Annotate genomic regions.

During interpretation:

- [ ] Distinguish observations from hypotheses.
- [ ] Consider cell composition.
- [ ] Consider developmental timing.
- [ ] Consider species-specific biology.
- [ ] Integrate RNA-seq where appropriate.
- [ ] Avoid unsupported causal claims.
- [ ] Identify suitable validation experiments.

---

## 16. Key Concepts to Remember

| Concept | Main point |
|---|---|
| Epigenetic reprogramming | Changes in epigenetic states during development |
| Embryonic methylation | DNA methylation changes across early developmental stages |
| Germ-cell reprogramming | Epigenetic resetting during germ-cell development |
| Stem-cell differentiation | Acquisition of specialised cellular identity |
| Genomic imprinting | Parent-of-origin-dependent gene regulation |
| Allele-specific methylation | Different methylation patterns between alleles |
| Placental methylation | Epigenetic patterns in placental cell populations |
| Endometrial methylation | Methylation associated with endometrial biology |
| Cell composition | Proportions of different cell types in a sample |
| Matched multi-omics | Molecular measurements from corresponding biological samples |
| Causal validation | Experiments testing whether a molecular change contributes to a phenotype |

---

## 17. Chapter Summary

DNA methylation analysis can be applied to many developmental biology questions.

In this chapter, we explored:

1. DNA methylation changes during early embryonic development.
2. Epigenetic reprogramming after fertilisation and during germ-cell development.
3. DNA methylation during stem-cell differentiation.
4. Genomic imprinting and allele-specific methylation.
5. Placental and extraembryonic development.
6. Endometrial receptivity and decidualisation.
7. Potential applications in pregnancy-loss research.
8. Experimental design for developmental methylation studies.
9. Practical comparison of methylation values across developmental stages.
10. Integration of DNA methylation with RNA-seq.
11. Common challenges in developmental epigenomics.
12. Appropriate interpretation and reporting.

The central principle is that DNA methylation is part of a broader regulatory system.

Its biological significance depends on genomic location, developmental stage, cell type, gene expression and other molecular mechanisms.

A methylation difference is an important observation, but functional experiments and independent evidence are needed to establish its biological role.

---

## 18. References and Further Reading

- National Center for Biotechnology Information (NCBI): https://www.ncbi.nlm.nih.gov/
- ENCODE Project: https://www.encodeproject.org/
- Roadmap Epigenomics Project: https://www.roadmapepigenomics.org/
- International Human Epigenome Consortium: https://ihec-epigenomes.org/
- Bioconductor: https://bioconductor.org/
- DSS: https://bioconductor.org/packages/DSS/
- methylKit: https://bioconductor.org/packages/methylKit/
- bsseq: https://bioconductor.org/packages/bsseq/
- ChIPseeker: https://bioconductor.org/packages/ChIPseeker/
- GEO Gene Expression Omnibus: https://www.ncbi.nlm.nih.gov/geo/
- UCSC Genome Browser: https://genome.ucsc.edu/
