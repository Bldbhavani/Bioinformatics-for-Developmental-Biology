
# 02. Bulk RNA-seq vs Single-Cell RNA-seq

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the principles of bulk RNA sequencing and single-cell RNA sequencing.
- Understand how RNA is collected and measured in each method.
- Compare their experimental workflows.
- Understand the differences between bulk and single-cell expression matrices.
- Explain how cellular heterogeneity affects gene-expression measurements.
- Identify the strengths and limitations of each approach.
- Understand when to select bulk RNA-seq or scRNA-seq.
- Recognise situations where combining both methods is useful.

---

## 2. Introduction

RNA sequencing (RNA-seq) is used to study gene expression by sequencing RNA-derived molecules.

It helps researchers identify:

- Which genes are expressed.
- Differences in gene expression between experimental conditions.
- Changes in biological pathways.
- Molecular responses to treatments.
- Genes associated with particular biological processes.

However, the way RNA is collected and analysed determines the type of information obtained.

Two widely used approaches are:

1. Bulk RNA sequencing.
2. Single-cell RNA sequencing.

The main difference is the level at which gene expression is measured.

- Bulk RNA-seq measures RNA from a collection of cells together.
- Single-cell RNA-seq measures RNA associated with individual cells.

Understanding this distinction is important when selecting an appropriate sequencing method.

---

## 3. Bulk RNA sequencing

### 3.1 What is bulk RNA-seq?

Bulk RNA sequencing measures gene expression using RNA extracted from a population of cells or a tissue sample.

RNA from the contributing cells is pooled before sequencing.

As a result, the expression profile represents the combined RNA contribution of the sample.

For example, consider a tissue containing:

- Epithelial cells.
- Fibroblasts.
- Endothelial cells.
- Immune cells.

When RNA is extracted from the entire tissue, RNA from these different populations is combined.

The sequencing result therefore represents their collective expression profile.

### 3.2 Basic workflow

```text
Biological tissue or cell population
             |
             v
         RNA extraction
             |
             v
       RNA quality control
             |
             v
     RNA library preparation
             |
             v
     High-throughput sequencing
             |
             v
      Read quality control
             |
             v
       Read alignment
             |
             v
        Gene counting
             |
             v
    Gene-expression matrix
             |
             v
  Differential gene expression
             |
             v
    Biological interpretation
```

### 3.3 What information does bulk RNA-seq provide?

Bulk RNA-seq can be used to investigate:

- Overall gene-expression changes.
- Differentially expressed genes.
- Treatment-associated transcriptional responses.
- Biological pathway enrichment.
- Alternative splicing.
- Transcript abundance.
- Gene-expression differences between tissues or experimental groups.

### 3.4 Example

Suppose researchers compare control and treated tissue samples.

They identify the following expression values:

| Gene | Control | Treated |
|---|---:|---:|
| Gene_A | 100 | 250 |
| Gene_B | 300 | 280 |
| Gene_C | 50 | 120 |

Interpretation:

- Gene_A shows higher expression in the treated sample.
- Gene_B shows a small decrease.
- Gene_C shows higher expression.

These values are illustrative and are not results from a real experiment.

In an actual differential expression analysis, statistical testing must account for biological replicates, sequencing depth and other sources of variation.

---

## 4. Single-cell RNA sequencing

### 4.1 What is scRNA-seq?

Single-cell RNA sequencing measures gene expression at the individual-cell level.

Instead of combining RNA from all cells before measurement, the method associates captured RNA molecules with individual cells using cell barcodes.

This allows researchers to investigate differences between cells within the same sample.

### 4.2 Basic workflow

```text
Biological tissue or cell population
             |
             v
       Tissue dissociation
             |
             v
    Individual cell isolation
             |
             v
          RNA capture
             |
             v
 Cell barcode and UMI assignment
             |
             v
       Reverse transcription
             |
             v
       Library preparation
             |
             v
     High-throughput sequencing
             |
             v
       Read processing
             |
             v
      Cell-by-gene matrix
             |
             v
       Quality control
             |
             v
     Normalisation and analysis
             |
             v
      Clustering and annotation
             |
             v
      Biological interpretation
```

### 4.3 What information does scRNA-seq provide?

Single-cell RNA-seq can help identify:

- Different cell populations.
- Rare cell types.
- Cell-specific gene expression.
- Cellular heterogeneity.
- Developmental cell states.
- Treatment-associated changes in particular populations.
- Potential cellular differentiation trajectories.

### 4.4 Example

Imagine that a tissue contains two cell populations.

| Gene | Cell population A | Cell population B |
|---|---:|---:|
| Gene_A | 100 | 10 |
| Gene_B | 15 | 120 |
| Gene_C | 80 | 75 |

Interpretation:

- Gene_A is more highly expressed in population A.
- Gene_B is more highly expressed in population B.
- Gene_C has relatively similar expression in both populations.

This information helps researchers distinguish the molecular characteristics of different cell populations.

The values are illustrative.

---

## 5. Why can bulk RNA-seq hide cellular differences?

One major limitation of bulk RNA-seq is that different cell populations contribute to the same expression measurement.

Consider a tissue containing two cell populations.

- Population A expresses Gene_X at a high level.
- Population B expresses Gene_X at a low level.

Bulk RNA-seq combines RNA from both populations.

The final measurement reflects their combined contribution.

This can make it difficult to determine which cell population is responsible for the observed expression.

### Example: A change in cell composition

Suppose a control tissue contains:

- 80% Cell_A.
- 20% Cell_B.

A treated tissue contains:

- 30% Cell_A.
- 70% Cell_B.

Assume Gene_X is expressed at:

- 100 arbitrary units per Cell_A.
- 10 arbitrary units per Cell_B.

The average expression contribution is:

Control:

\[
(0.8 \times 100) + (0.2 \times 10) = 82
\]

Treated:

\[
(0.3 \times 100) + (0.7 \times 10) = 37
\]

The bulk measurement decreases from 82 to 37.

However, the expression level within each cell population has not changed.

The observed decrease is caused entirely by a change in cell composition.

This is an important distinction:

**A change in bulk gene expression may reflect a change in cell composition, a change in expression within cells, or both.**

Single-cell analysis can help separate these possibilities.

---

## 6. Differences in data structure

The data generated by bulk RNA-seq and scRNA-seq are organised differently.

### 6.1 Bulk RNA-seq expression matrix

In bulk RNA-seq:

- Rows represent genes.
- Columns represent biological samples.
- Values represent gene counts or expression measurements.

Example:

| Gene | Sample_1 | Sample_2 | Sample_3 |
|---|---:|---:|---:|
| Gene_A | 120 | 150 | 100 |
| Gene_B | 250 | 220 | 280 |
| Gene_C | 80 | 90 | 75 |

Each column represents one sample.

### 6.2 Single-cell expression matrix

In scRNA-seq:

- Rows represent genes.
- Columns represent individual cells.
- Values usually represent UMI counts in UMI-based assays.

Example:

| Gene | Cell_1 | Cell_2 | Cell_3 | Cell_4 |
|---|---:|---:|---:|---:|
| Gene_A | 10 | 0 | 5 | 2 |
| Gene_B | 0 | 8 | 3 | 0 |
| Gene_C | 4 | 2 | 0 | 6 |

Each column represents an individual cell.

### 6.3 Main distinction

| Feature | Bulk RNA-seq | scRNA-seq |
|---|---|---|
| Matrix columns | Samples | Cells |
| Matrix rows | Genes | Genes |
| Typical matrix size | Smaller | Much larger |
| Zero values | May occur | Very common |
| Main unit of analysis | Biological sample | Cell, with sample-level replication still essential |

**Important:** Individual cells from the same biological sample are not independent biological replicates. Statistical comparisons between conditions should account for the biological sample from which each cell originated.

---

## 7. Comparing experimental design

Experimental design is important for both methods.

### 7.1 Bulk RNA-seq experimental design

A typical bulk RNA-seq experiment includes:

1. Define control and experimental groups.
2. Collect independent biological samples.
3. Extract RNA.
4. Assess RNA quality.
5. Prepare sequencing libraries.
6. Sequence samples.
7. Perform quality control and differential expression analysis.

Example:

| Group | Biological samples |
|---|---|
| Control | Control_1, Control_2, Control_3 |
| Treatment | Treatment_1, Treatment_2, Treatment_3 |

Each sample should represent an independent biological replicate where possible.

### 7.2 scRNA-seq experimental design

A typical scRNA-seq experiment includes:

1. Define the biological question.
2. Select appropriate biological samples.
3. Decide between whole-cell and nucleus-based profiling.
4. Optimise tissue dissociation or nuclei isolation.
5. Select a suitable single-cell technology.
6. Prepare sequencing libraries.
7. Sequence samples.
8. Perform cell-level and sample-level quality control.
9. Analyse cell populations and gene expression.

Example:

| Biological sample | Condition | Cells recovered |
|---|---|---:|
| Sample_1 | Control | 2,000 |
| Sample_2 | Control | 1,800 |
| Sample_3 | Treatment | 2,200 |
| Sample_4 | Treatment | 2,100 |

These are illustrative cell numbers.

Having thousands of cells does not replace the need for independent biological replicates.

### 7.3 Why biological replicates matter

Biological replicates help researchers distinguish genuine biological differences from variation between individual samples.

For example, sequencing 10,000 cells from one treated animal does not provide 10,000 independent biological replicates.

The cells are nested within the same biological sample.

For condition-level comparisons, the biological sample is generally the appropriate unit of replication.

---

## 8. Statistical analysis: bulk versus single-cell

The statistical approaches differ because the data structures differ.

### 8.1 Bulk RNA-seq

Common tools include:

- DESeq2.
- edgeR.
- limma-voom.

These tools are used to identify differentially expressed genes across biological samples.

The analysis generally includes:

1. Gene-count matrix preparation.
2. Sample metadata preparation.
3. Filtering of low-count genes.
4. Normalisation.
5. Statistical modelling.
6. Differential expression testing.
7. Multiple-testing correction.

### 8.2 scRNA-seq

Common tools and packages include:

- Seurat.
- Scanpy.
- SingleCellExperiment.
- scater.
- scran.

These tools support:

- Cell quality control.
- Normalisation.
- Feature selection.
- Dimensionality reduction.
- Clustering.
- Cell annotation.
- Differential expression.
- Integration of datasets.

### 8.3 Pseudobulk analysis

Pseudobulk analysis is an approach that aggregates single-cell counts within groups of cells from the same biological sample.

For example, counts may be summed across all cells assigned to a particular cell type within each sample.

This produces a sample-level expression profile for that cell type.

The resulting pseudobulk count matrix can be analysed using established bulk RNA-seq methods such as DESeq2 or edgeR, with an appropriate experimental design.

Why is this useful?

It helps account for biological replication and avoids treating every cell as an independent biological replicate.

**Important:** Pseudobulk analysis is not the same as simply combining all cells from all samples. Sample identity and cell-type identity must be retained.

---

## 9. Advantages and limitations

### 9.1 Bulk RNA-seq

Advantages:

- Generally less expensive than large-scale single-cell experiments.
- Established analysis workflows.
- Suitable for comparing gene expression across biological samples.
- Can provide good transcript coverage depending on library preparation and sequencing depth.
- Useful for differential expression and transcript-level analyses.

Limitations:

- Does not directly resolve individual cell populations.
- Cell-specific expression differences can be masked.
- Changes in cell composition can influence the results.
- Rare cell populations may contribute very little to the overall signal.

### 9.2 Single-cell RNA-seq

Advantages:

- Provides cell-level expression information.
- Helps identify distinct cellular populations.
- Can detect rare populations.
- Allows investigation of cellular heterogeneity.
- Supports analysis of developmental and differentiation states.

Limitations:

- More expensive and computationally demanding in many experimental settings.
- RNA capture is incomplete.
- Dropout events are common.
- Doublets can affect results.
- Tissue dissociation can introduce artefacts.
- Results can be influenced by batch effects.
- Requires careful consideration of biological replication.

---

## 10. When should you choose each method?

The choice depends on the research question.

| Research question | Suitable approach |
|---|---|
| Which genes change expression after treatment in a tissue? | Bulk RNA-seq |
| Which cell populations are present in a tissue? | scRNA-seq |
| Which cell type expresses a particular gene? | scRNA-seq |
| What are the overall transcriptional changes between conditions? | Bulk RNA-seq |
| Are rare cell populations present? | scRNA-seq |
| How does gene expression change within a specific cell type? | scRNA-seq with an appropriate sample-level statistical design |
| How does alternative splicing change across tissue samples? | Bulk RNA-seq can be suitable |
| How do cell populations change during development? | scRNA-seq |
| How do cell-specific molecular states change during disease progression? | scRNA-seq |

Neither method is universally better.

The most appropriate method is the one that can answer the biological question reliably.

---

## 11. Combining bulk RNA-seq and scRNA-seq

In some studies, both approaches are used.

They provide complementary information.

### Example workflow

A researcher wants to investigate gene-expression changes during tissue development.

They perform:

**Step 1: Bulk RNA-seq**

Identify genes that show changes in expression across developmental stages.

**Step 2: scRNA-seq**

Identify the cell populations present at each stage.

**Step 3: Cell-type-specific analysis**

Investigate which cell populations express the genes identified through bulk RNA-seq.

**Step 4: Biological interpretation**

Combine the results to understand both overall tissue-level changes and cell-specific expression patterns.

### Why combine them?

Bulk RNA-seq provides an overall expression profile.

Single-cell RNA-seq helps identify which cellular populations may contribute to that profile.

Combining both approaches can provide a more complete understanding of tissue biology.

---

## 12. Practical interpretation exercise

Consider the following hypothetical experiment.

Researchers compare control and treated tissues.

Bulk RNA-seq identifies an increase in Gene_X expression after treatment.

They then perform scRNA-seq and identify two cell populations.

| Cell population | Control expression | Treated expression |
|---|---:|---:|
| Cell_A | 20 | 80 |
| Cell_B | 100 | 100 |

### Questions

1. Which cell population shows increased Gene_X expression?
2. Does Gene_X expression change in Cell_B?
3. Could the bulk RNA-seq result be explained by Cell_A?
4. Why is single-cell analysis useful in this experiment?

### Answers

1. Cell_A shows increased expression.
2. No. Expression remains unchanged in Cell_B.
3. Yes. Increased expression in Cell_A could contribute to the overall increase observed in bulk RNA-seq.
4. Single-cell analysis helps identify the cell population responsible for the expression change.

---

## 13. Important points to remember

- Bulk RNA-seq measures gene expression across a collection of cells.
- scRNA-seq measures gene expression associated with individual cells.
- Bulk expression values can be influenced by changes in cell composition.
- Single-cell data can help identify different cell populations and cellular states.
- Bulk RNA-seq produces a gene-by-sample matrix.
- scRNA-seq produces a gene-by-cell matrix.
- Single-cell datasets are usually sparse.
- Thousands of cells from one sample do not represent thousands of biological replicates.
- Pseudobulk analysis can support sample-level statistical comparisons.
- Both approaches can complement each other.

---

## 14. Self-assessment questions

1. What is the main difference between bulk RNA-seq and scRNA-seq?
2. Why can bulk RNA-seq hide differences between cell populations?
3. What does each column represent in a bulk RNA-seq expression matrix?
4. What does each column represent in a single-cell expression matrix?
5. What is cellular heterogeneity?
6. Why is biological replication important in scRNA-seq?
7. What is pseudobulk analysis?
8. Give two advantages of bulk RNA-seq.
9. Give two limitations of scRNA-seq.
10. Why might a researcher combine bulk RNA-seq and scRNA-seq?

### Answers

1. Bulk RNA-seq measures pooled RNA from a sample, whereas scRNA-seq measures RNA associated with individual cells.
2. RNA from different cell populations is combined, producing an overall expression measurement.
3. Each column represents a biological sample.
4. Each column represents an individual cell.
5. It refers to differences between cells within a biological sample or tissue.
6. It allows biological variation between independent samples to be assessed correctly.
7. It aggregates counts from cells belonging to a defined group within each biological sample to create sample-level expression profiles.
8. It is generally less expensive and provides an established workflow for comparing expression across samples.
9. It can be expensive and computationally demanding, and it is affected by dropout, doublets and sample-preparation artefacts.
10. Bulk RNA-seq identifies overall expression changes, while scRNA-seq helps identify the cell populations contributing to those changes.

---

## 15. References and further reading

1. Hwang B, Lee JH, Bang D. (2018). Single-cell RNA sequencing technologies and bioinformatics pipelines. *Experimental & Molecular Medicine*.  
   https://doi.org/10.1038/s12276-018-0071-8

2. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.  
   https://doi.org/10.15252/msb.20188746

3. Squair JW et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications*.  
   https://doi.org/10.1038/s41467-021-25960-2

4. 10x Genomics — Single Cell Gene Expression documentation.  
   https://www.10xgenomics.com/support

5. Seurat — Guided Clustering Tutorial.  
   https://satijalab.org/seurat/articles/pbmc3k_tutorial
