
# 01. Introduction to Bulk RNA Sequencing

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Define bulk RNA sequencing (bulk RNA-seq).
- Explain how RNA-seq measures gene expression.
- Understand the biological principles behind transcriptome profiling.
- Distinguish bulk RNA-seq from microarray and single-cell RNA-seq.
- Understand the major stages of a bulk RNA-seq experiment.
- Identify common sequencing data formats.
- Understand gene expression count matrices.
- Recognise the difference between gene expression quantification and differential expression analysis.
- Identify the major software tools used in bulk RNA-seq.

---

## 2. What is RNA sequencing?

RNA sequencing (RNA-seq) is a high-throughput sequencing technique used to study RNA molecules present in a biological sample.

It allows researchers to investigate which genes are expressed and estimate their expression levels.

RNA-seq can be used to study:

- Gene expression.
- Differential gene expression.
- Alternative splicing.
- Transcript isoforms.
- Gene fusions.
- Non-coding RNA expression.
- Changes in gene expression during development.
- Molecular responses to disease, drugs or environmental conditions.

### 2.1 What is the transcriptome?

The transcriptome is the complete collection of RNA transcripts present in a cell, tissue or biological sample at a particular time and under particular conditions.

It includes different types of RNA:

| RNA type | Biological role |
|---|---|
| mRNA | Carries protein-coding information |
| rRNA | Forms part of the ribosome |
| tRNA | Delivers amino acids during translation |
| lncRNA | Long non-coding RNA involved in various regulatory processes |
| miRNA | Small regulatory RNA that can influence gene expression |
| snRNA | Involved in RNA splicing |
| snoRNA | Involved in RNA processing and modification |

The RNA molecules detected depend on the sample preparation and library preparation method.

For example, poly(A) selection enriches for many mature polyadenylated mRNAs, whereas rRNA depletion can retain a broader range of RNA species.

### 2.2 Why study the transcriptome?

DNA contains the genetic instructions of an organism, but not every gene is active in every cell.

Gene expression changes depending on:

- Cell type.
- Tissue type.
- Developmental stage.
- Environmental conditions.
- Disease state.
- Drug treatment.
- Cellular signalling.
- Stress and other biological stimuli.

Studying the transcriptome helps researchers understand how cells respond to different biological conditions.

**Example:**

Consider two groups of cells:

- Control cells.
- Treatment-exposed cells.

The treatment may activate some genes and suppress others.

RNA-seq can help identify these changes by comparing gene expression between the two groups.

---

## 3. What is bulk RNA-seq?

Bulk RNA-seq measures RNA expression from a population of cells or a tissue sample collectively.

RNA is extracted from the entire sample, converted into a sequencing library and sequenced.

The resulting data represent the combined RNA expression profile of the cells present in that sample.

### 3.1 What does bulk RNA-seq measure?

Bulk RNA-seq provides an overall expression measurement for each gene across the sample.

For example:

| Gene | Control sample | Treatment sample |
|---|---:|---:|
| Gene A | 120 | 350 |
| Gene B | 500 | 180 |
| Gene C | 80 | 95 |
| Gene D | 250 | 600 |

These are illustrative raw count values.

They represent the number of sequencing fragments assigned to each gene, not direct measurements of absolute RNA molecules.

The values are influenced by sequencing depth, library composition and other technical factors.

### 3.2 What does bulk mean?

The term bulk refers to the fact that RNA is measured from a mixture of cells rather than from individual cells separately.

For example, a tissue sample may contain:

- Epithelial cells.
- Fibroblasts.
- Endothelial cells.
- Immune cells.
- Other specialised cell populations.

Bulk RNA-seq measures the combined expression profile of these cells.

It does not directly reveal which individual cell type produced a particular RNA transcript.

### 3.3 Biological interpretation

Suppose a treatment increases the expression of an inflammatory gene in a tissue.

Bulk RNA-seq may detect an increase in that gene's expression.

However, this increase could result from:

1. Increased expression within existing cells.
2. An increase in the number of cells expressing that gene.
3. A change in the proportions of different cell populations.
4. A combination of these effects.

This is an important limitation when interpreting bulk tissue data.

---

## 4. Principle of bulk RNA-seq

The basic principle is to convert RNA molecules into complementary DNA (cDNA), prepare sequencing libraries and determine the sequences of the resulting DNA fragments.

The sequencing reads are then analysed computationally to estimate gene or transcript expression.

### 4.1 Overview of the experimental principle

```text
Biological sample
       |
       v
RNA extraction
       |
       v
RNA quality assessment
       |
       v
RNA selection or depletion
       |
       v
RNA fragmentation
       |
       v
cDNA synthesis
       |
       v
Library preparation
       |
       v
High-throughput sequencing
       |
       v
Raw sequencing reads
       |
       v
Computational analysis
       |
       v
Gene expression estimates
```

### 4.2 RNA extraction

Total RNA is isolated from the biological sample.

The extracted RNA contains different RNA species, including:

- mRNA.
- rRNA.
- tRNA.
- Other non-coding RNAs.

The RNA is assessed for concentration, purity and integrity before library preparation.

### 4.3 RNA selection or depletion

A library preparation method is selected according to the research question.

Two commonly used approaches are:

**A. Poly(A) selection**

- Uses oligo-dT sequences to capture polyadenylated RNA.
- Enriches for many mature mRNA transcripts.
- Reduces the proportion of ribosomal RNA.
- May not capture non-polyadenylated transcripts efficiently.

**B. rRNA depletion**

- Removes ribosomal RNA from the total RNA sample.
- Retains a broader range of RNA molecules.
- Can be useful when studying non-coding RNA or partially degraded RNA, depending on the depletion method.

The choice depends on the biological objective and the type of RNA being investigated.

### 4.4 RNA fragmentation

RNA molecules may be fragmented into shorter pieces.

Fragmentation helps produce fragments suitable for sequencing library preparation.

Fragmentation can occur before or after cDNA synthesis, depending on the library preparation protocol.

### 4.5 cDNA synthesis

RNA is converted into complementary DNA (cDNA) using reverse transcriptase.

The resulting cDNA can be used for sequencing library preparation.

### 4.6 Library preparation

The cDNA fragments are prepared for sequencing.

Typical steps include:

- End repair.
- Adapter ligation.
- Index or barcode addition.
- Library amplification, when required.
- Library purification.
- Library quality assessment.

The exact procedure depends on the library preparation kit and sequencing platform.

### 4.7 Sequencing

Prepared libraries are sequenced using a high-throughput sequencing platform.

Illumina sequencing is commonly used for bulk RNA-seq.

The sequencing instrument generates short DNA sequence reads, which are usually provided as FASTQ files.

---

## 5. Bulk RNA-seq versus microarray

Both RNA-seq and microarray technologies can be used to measure gene expression, but their underlying principles differ.

### 5.1 Microarray

A microarray contains many immobilised DNA probes.

RNA from a sample is converted into labelled material that hybridises to complementary probes on the array.

The resulting signal intensity provides an estimate of expression for the represented transcripts.

### 5.2 RNA sequencing

RNA-seq uses sequencing to identify and quantify RNA-derived sequence fragments.

It does not depend on the same predefined probe set used by a microarray.

### 5.3 Comparison

| Feature | Microarray | Bulk RNA-seq |
|---|---|---|
| Principle | Probe hybridisation | High-throughput sequencing |
| Measurement | Signal intensity | Sequencing-based expression estimates |
| Known transcripts | Primarily predefined probes | Can detect annotated and potentially novel transcripts |
| Dynamic range | Generally more limited | Generally broader |
| Background | Probe cross-hybridisation may occur | Sequencing and mapping biases may occur |
| Data output | Probe intensity matrix | Read data and gene/transcript counts or abundance estimates |
| Discovery | Limited by probe design | Can support transcript discovery, depending on the workflow |

Neither method is free from technical bias.

The appropriate method depends on the research question, available resources and experimental design.

---

## 6. Bulk RNA-seq versus single-cell RNA-seq

Bulk RNA-seq and single-cell RNA-seq answer different biological questions.

### 6.1 Bulk RNA-seq

- Measures RNA from a population of cells collectively.
- Provides an average expression profile across the sample.
- Is useful for comparing tissues, treatments or experimental conditions.
- Does not directly identify the expression profile of each individual cell.

### 6.2 Single-cell RNA-seq

- Measures gene expression at the individual-cell level.
- Helps identify different cell populations.
- Can reveal cellular heterogeneity.
- Can identify rare cell populations.
- Requires specialised experimental and computational workflows.

### 6.3 Comparison

| Feature | Bulk RNA-seq | Single-cell RNA-seq |
|---|---|---|
| Input | Tissue or cell population | Individual cells or nuclei |
| Measurement | Combined expression profile | Expression profile for each cell |
| Cellular heterogeneity | Not directly resolved | Can be investigated |
| Rare cell populations | May be masked | Can potentially be identified |
| Data structure | Gene-by-sample count matrix | Gene-by-cell count matrix |
| Typical tools | DESeq2, edgeR | Seurat, Scanpy |
| Main objective | Compare overall expression | Investigate cellular expression heterogeneity |

### 6.4 Example: developmental biology

Consider an experiment investigating gene expression during early tissue development.

Two approaches could be used:

**Bulk RNA-seq**

Collect tissue samples at different developmental stages and compare their overall expression profiles.

This can identify genes that change during development.

**Single-cell RNA-seq**

Analyse individual cells from the developing tissue.

This can help identify different cell populations and investigate how gene expression varies between them.

The two approaches provide complementary information.

---

## 7. What is differential gene expression analysis?

Differential gene expression (DGE) analysis identifies genes whose expression levels differ between experimental conditions.

For example:

- Control versus treatment.
- Healthy versus diseased tissue.
- Wild-type versus knockout.
- Before versus after drug exposure.
- Early versus late developmental stages.

### 7.1 Example

Imagine an experiment comparing control and treatment samples.

| Gene | Control | Treatment | Possible interpretation |
|---|---:|---:|---|
| Gene A | 100 | 450 | Increased expression |
| Gene B | 500 | 150 | Decreased expression |
| Gene C | 200 | 210 | Similar expression |
| Gene D | 50 | 500 | Increased expression |

These values are illustrative.

A statistical method is needed to determine whether an observed difference is supported by the biological replicate data.

A difference in raw counts alone does not establish statistical significance.

### 7.2 What does differential expression analysis provide?

Common results include:

- Gene identifier.
- Mean expression estimate.
- Log2 fold change.
- Standard error.
- Test statistic.
- p-value.
- Adjusted p-value.

These values help researchers evaluate the magnitude and statistical evidence for changes in gene expression.

### 7.3 Common tools

| Tool | Main purpose |
|---|---|
| DESeq2 | Differential expression analysis using negative binomial models |
| edgeR | Differential expression analysis of count data |
| limma-voom | Linear modelling of transformed RNA-seq count data |
| clusterProfiler | Functional enrichment and pathway analysis |

These tools are used at different stages of the analysis.

---

## 8. The complete bulk RNA-seq computational workflow

After sequencing, computational analysis converts raw sequencing reads into biological information.

### 8.1 Overall workflow

```text
Raw sequencing data
        |
        v
FASTQ files
        |
        v
Initial quality control
        |
        v
Read trimming and filtering
        |
        v
Post-trimming quality control
        |
        v
Reference genome alignment
        |
        v
Alignment quality control
        |
        v
Gene-level quantification
        |
        v
Raw count matrix
        |
        v
Count quality assessment
        |
        v
Normalisation and exploratory analysis
        |
        v
Differential expression analysis
        |
        v
Visualisation
        |
        v
Functional enrichment analysis
        |
        v
Biological interpretation
```

This is a common alignment-based workflow. Alternative quantification approaches can estimate transcript abundance directly from FASTQ files without producing conventional genome-aligned BAM files.

### 8.2 Major workflow stages

| Stage | Purpose | Example tools |
|---|---|---|
| Raw data acquisition | Obtain sequencing reads | SRA Toolkit, ENA |
| Initial QC | Assess read quality | FastQC |
| QC summary | Combine multiple QC reports | MultiQC |
| Trimming | Remove adapters and low-quality bases when needed | Cutadapt, Trimmomatic, fastp |
| Alignment | Map reads to a reference genome | STAR, HISAT2 |
| BAM processing | Sort, index and inspect alignments | SAMtools |
| Quantification | Count reads assigned to genes | featureCounts, HTSeq |
| Normalisation | Account for differences in sequencing depth and composition | DESeq2, edgeR |
| Differential expression | Identify expression changes | DESeq2, edgeR, limma-voom |
| Visualisation | Explore and communicate results | ggplot2, pheatmap |
| Functional analysis | Investigate biological processes and pathways | clusterProfiler |

The choice of software depends on the data type, research objective and analysis strategy.

---

## 9. Important input and output file formats

Bulk RNA-seq uses several file formats at different stages.

| File format | Description | Typical use |
|---|---|---|
| FASTQ | Sequence reads with quality scores | Raw sequencing data |
| FASTA | Nucleotide or protein sequences | Reference genome |
| GTF | Gene and transcript annotation | Gene quantification |
| GFF/GFF3 | Genomic feature annotation | Genome annotation |
| SAM | Sequence alignment information | Read alignment |
| BAM | Binary form of SAM | Alignment storage |
| BAI | BAM index | Random access to BAM |
| CSV | Comma-separated tabular data | Metadata and results |
| TSV | Tab-separated tabular data | Count matrices |
| RDS | R serialised object | Saving R objects |

### 9.1 FASTQ

FASTQ stores nucleotide sequences and their associated quality scores.

A FASTQ record generally contains four lines:

```text
@READ_ID
ATGCGTACGTAGCTAG
+
FFFFFFFFFFFFFFFF
```

The four lines represent:

1. Read identifier.
2. Nucleotide sequence.
3. Separator.
4. Base quality scores.

### 9.2 FASTA

FASTA stores biological sequences.

Example:

```text
>chr1
ATGCGTACGTAGCTAGCTAG
>chr2
CGTAGCTAGCTAGGCTAGCA
```

FASTA files do not contain the per-base quality scores found in FASTQ.

### 9.3 GTF

GTF files contain gene and transcript annotation.

They describe features such as:

- Gene coordinates.
- Transcript coordinates.
- Exon locations.
- Gene identifiers.
- Transcript identifiers.
- Gene biotypes.

These annotations are important when assigning aligned reads to genes.

### 9.4 SAM and BAM

SAM and BAM files contain information about the alignment of sequencing reads to a reference.

- SAM is a text-based format.
- BAM is its compressed binary equivalent.

BAM files are commonly used for downstream alignment processing and quality assessment.

### 9.5 Count matrix

A count matrix contains gene-level read counts across multiple samples.

Example:

| Gene ID | Control_1 | Control_2 | Treatment_1 | Treatment_2 |
|---|---:|---:|---:|---:|
| ENSG000001 | 120 | 135 | 310 | 325 |
| ENSG000002 | 450 | 470 | 210 | 195 |
| ENSG000003 | 80 | 90 | 95 | 100 |

Rows represent genes.

Columns represent samples.

Values represent raw counts assigned to each gene.

This matrix is commonly used as input for differential expression analysis.

---

## 10. Important experimental design concepts

A reliable bulk RNA-seq analysis begins with a suitable experimental design.

### 10.1 Biological replicates

Biological replicates are independent biological samples representing the same experimental condition.

For example:

- Control_1
- Control_2
- Control_3
- Treatment_1
- Treatment_2
- Treatment_3

These samples provide information about biological variability.

Biological replication is essential for estimating variability and performing statistical comparisons.

### 10.2 Technical replicates

Technical replicates are repeated measurements of the same biological material.

They help assess technical variation but do not replace independent biological replicates.

### 10.3 Sample size

The number of biological replicates should be determined using the experimental objectives, expected variability, effect sizes and statistical power.

Three replicates per group are commonly used in introductory examples, but this is not a universal requirement or guarantee of sufficient statistical power.

### 10.4 Controls

A control group provides a reference for comparison.

Examples include:

- Untreated cells.
- Vehicle-treated cells.
- Wild-type samples.
- Healthy tissue.
- Baseline developmental stage.

The appropriate control depends on the biological question.

### 10.5 Batch effects

Batch effects are technical differences introduced during sample processing, library preparation or sequencing.

For example:

- Samples prepared on different dates.
- Different reagent batches.
- Different sequencing runs.
- Different operators.
- Different laboratory conditions.

If batch effects are associated with the experimental condition, they can confound biological interpretation.

Randomisation and balanced experimental design help reduce this risk.

---

## 11. Example bulk RNA-seq experiment

Consider an experiment investigating the effect of a treatment on gene expression in cultured cells.

### Research question

Does the treatment alter gene expression compared with untreated control cells?

### Experimental design

| Group | Number of samples | Description |
|---|---:|---|
| Control | 3 | Untreated cells |
| Treatment | 3 | Treatment-exposed cells |

Total biological samples: 6.

### Expected data

After sequencing and gene-level quantification, the analysis produces a count matrix.

Example:

| Gene | Control_1 | Control_2 | Control_3 | Treatment_1 | Treatment_2 | Treatment_3 |
|---|---:|---:|---:|---:|---:|---:|
| Gene A | 100 | 110 | 105 | 350 | 370 | 360 |
| Gene B | 450 | 470 | 460 | 150 | 160 | 155 |
| Gene C | 200 | 210 | 195 | 205 | 215 | 200 |
| Gene D | 50 | 55 | 45 | 500 | 520 | 490 |

These are hypothetical raw counts.

### Possible analysis

1. Assess raw read quality.
2. Trim adapters or low-quality bases if necessary.
3. Align reads to the reference genome.
4. Perform alignment quality control.
5. Quantify gene-level expression.
6. Construct a gene count matrix.
7. Check sample relationships and count distributions.
8. Perform differential expression analysis.
9. Visualise expression changes.
10. Investigate enriched biological pathways.

The analysis should use the biological replicate information rather than comparing only the group averages.

---

## 12. Important limitations of bulk RNA-seq

Bulk RNA-seq is a powerful approach, but its results must be interpreted carefully.

### 12.1 Cellular heterogeneity

Bulk RNA-seq combines expression from multiple cell populations.

Changes in cell composition can influence measured gene expression.

### 12.2 Relative expression measurements

Standard RNA-seq count data are influenced by sequencing depth and RNA composition.

Normalisation methods address important technical differences, but they do not automatically provide absolute RNA molecule counts per cell.

### 12.3 Transcript ambiguity

Some reads may map to multiple genes or transcripts.

This can make transcript-level quantification difficult, particularly for highly similar sequences.

### 12.4 Limited biological replication

Too few biological replicates can reduce the ability to estimate biological variability and detect meaningful changes.

### 12.5 Technical biases

Potential biases include:

- RNA degradation.
- GC-content bias.
- PCR amplification bias.
- Sequencing depth differences.
- Mapping bias.
- Library preparation differences.
- Batch effects.

These factors should be considered during quality control and interpretation.

---

## 13. Key takeaways

- Bulk RNA-seq measures the combined RNA expression profile of a population of cells.
- The transcriptome represents the RNA molecules present in a biological sample.
- RNA is generally converted into cDNA before sequencing library preparation.
- Poly(A) selection and rRNA depletion are two common RNA enrichment strategies.
- Sequencing generates reads that are commonly stored in FASTQ files.
- Computational analysis converts sequencing reads into gene or transcript expression estimates.
- Gene-level count matrices are commonly used for differential expression analysis.
- Biological replicates are essential for estimating biological variability.
- Bulk RNA-seq does not directly resolve expression in individual cells.
- Experimental design, quality control and correct statistical analysis are essential for reliable biological interpretation.

---

## 14. References and further reading

1. Conesa, A. et al. (2016). A survey of best practices for RNA-seq data analysis. *Genome Biology*, 17, 13.  
   https://doi.org/10.1186/s13059-016-0881-8

2. Stark, R., Grzelak, M. and Hadfield, J. (2019). RNA sequencing: the teenage years. *Nature Reviews Genetics*, 20, 631–656.  
   https://doi.org/10.1038/s41576-019-0150-2

3. Love, M. I., Huber, W. and Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15, 550.  
   https://doi.org/10.1186/s13059-014-0550-8

4. Bioconductor: DESeq2 documentation.  
   https://bioconductor.org/packages/DESeq2/

5. Bioconductor RNA-seq workflow.  
   https://bioconductor.org/help/course-materials/

6. ENCODE RNA-seq data standards and processing pipelines.  
   https://www.encodeproject.org/

---

**End of Chapter 01**
