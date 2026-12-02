
# 4. scATAC-seq Quality Control and Cell Filtering

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand why quality control is essential in scATAC-seq.
- Identify the major quality-control metrics.
- Understand fragments per cell and unique fragments.
- Interpret transcription start site (TSS) enrichment.
- Understand nucleosome signal and fragment-size distribution.
- Interpret fraction of reads in peaks (FRiP).
- Identify low-quality cells and potential technical problems.
- Understand cell filtering and barcode selection.
- Perform basic QC calculations and visualisation using R.
- Understand why universal filtering thresholds should be avoided.

---

## 2. Introduction to scATAC-seq quality control

scATAC-seq generates chromatin accessibility information at single-cell resolution.

However, not every barcode represents a high-quality cell or nucleus.

Some barcodes may contain:

- Too few usable fragments.
- High background signal.
- Damaged nuclei.
- Excessive mitochondrial reads.
- Poor enrichment around transcription start sites.
- High levels of duplicate fragments.

These issues can affect downstream analysis.

Quality control (QC) helps identify cells with reliable accessibility information.

### Why is QC important?

Poor-quality cells can:

- Increase background noise.
- Reduce clustering accuracy.
- Distort cell-type identification.
- Affect differential accessibility analysis.
- Produce misleading biological interpretations.

The objective is to retain high-quality cells while avoiding unnecessary removal of biologically meaningful populations.

---

## 3. Overview of the QC workflow

A general scATAC-seq QC workflow is:

```text
Raw Sequencing Data
       |
       v
Read Processing and Alignment
       |
       v
Fragment Generation
       |
       v
Cell Barcode Identification
       |
       v
Calculate QC Metrics
       |
       v
Visualise QC Distributions
       |
       v
Identify Low-Quality Cells
       |
       v
Apply Filtering Criteria
       |
       v
Retained High-Quality Cells
       |
       v
Downstream Analysis
```

QC metrics should be evaluated together rather than independently.

---

## 4. Fragments per cell

Fragments per cell is one of the important measurements in scATAC-seq.

It represents the number of usable DNA fragments associated with an individual cell barcode.

### Why is it important?

A cell with very few fragments may provide insufficient information about chromatin accessibility.

This can result in:

- Poor peak detection.
- Weak accessibility profiles.
- Unreliable cell clustering.
- Increased sparsity.

### Low fragment counts

Possible causes include:

- Poor nuclei quality.
- Low transposition efficiency.
- Low sequencing depth.
- Poor library complexity.
- Inefficient cell recovery.

### High fragment counts

A high fragment count may indicate a well-represented cell.

However, it does not automatically mean that the cell is high quality.

For example, a barcode associated with multiple nuclei may have an unusually high number of fragments.

This is one reason fragment counts should be evaluated alongside other metrics.

---

## 5. Unique fragments and duplicate fragments

Sequencing libraries can contain repeated observations of the same original DNA fragment.

These are called PCR or sequencing duplicates, depending on their origin and the processing method used.

### Why do duplicates occur?

Possible causes include:

- PCR amplification.
- Limited starting material.
- Low library complexity.
- Repeated sequencing of the same molecules.

### Unique fragments

Unique fragments represent distinct genomic fragments after duplicate handling.

They provide information about the diversity of the accessibility data.

### Duplicate fraction

Duplicate fraction describes the proportion of observations classified as duplicates by the relevant processing pipeline.

A high duplicate fraction may indicate limited library complexity.

### Important

Duplicate handling differs between software pipelines.

Always check how the software defines and counts duplicates.

Do not assume that all repeated coordinates have the same biological interpretation.

---

## 6. Transcription start site enrichment

TSS stands for Transcription Start Site.

It is the genomic location where transcription begins.

Promoters around active genes are often accessible to regulatory proteins and transcription machinery.

Therefore, ATAC-seq signal is frequently enriched around transcription start sites.

### What is TSS enrichment?

TSS enrichment measures the concentration of accessibility signal around transcription start sites relative to surrounding background regions.

A stronger enrichment pattern generally indicates a more informative accessibility signal.

### Why is it useful?

It helps assess:

- Chromatin accessibility signal quality.
- Library quality.
- Nuclei preparation.
- Overall data enrichment.

### Understanding the TSS enrichment profile

A typical TSS enrichment profile shows:

- Lower signal away from the transcription start site.
- Increased signal near the transcription start site.
- A peak around the TSS.

```text
Accessibility
Signal
  |
  |                 /\
  |                /  \
  |               /    \
  |______________/      \____________
  |
  +-----------------------------------
              TSS position
```

This is a conceptual illustration, not a measured dataset.

### Low TSS enrichment

Possible explanations include:

- Poor nuclei quality.
- High background signal.
- Insufficient sequencing depth.
- Weak accessibility enrichment.
- Technical problems during library preparation.

### Important

TSS enrichment is a quality indicator, not a direct measurement of gene expression.

---

## 7. Nucleosome signal

DNA is organised around histone proteins to form nucleosomes.

ATAC-seq fragment lengths can provide information about nucleosome organisation.

### Common fragment patterns

ATAC-seq libraries may contain:

1. Short fragments associated with nucleosome-free regions.
2. Mononucleosome-sized fragments.
3. Dinucleosome-sized fragments.
4. Larger nucleosome-associated fragments.

### What is nucleosome signal?

Nucleosome signal is a metric used to assess the relative contribution of nucleosome-associated fragments compared with shorter fragments.

The exact calculation depends on the software.

### Why is it important?

A strong nucleosome-associated fragment pattern can indicate that chromatin structure has been preserved sufficiently to produce interpretable accessibility data.

An unusually high nucleosome signal may indicate poor data quality, although biological context also matters.

### Fragment-size distribution

A fragment-size distribution plot can help visualise the pattern.

```text
Number of
Fragments
  |
  |      /\ 
  |     /  \          /\ 
  |    /    \        /  \       /\
  |___/______\______/____\_____/__\____
  |
  +------------------------------------
             Fragment length
```

This is a conceptual representation.

Actual distributions vary with sample type and experimental conditions.

---

## 8. Fraction of reads in peaks (FRiP)

FRiP stands for Fraction of Reads in Peaks.

It measures the proportion of usable sequencing reads or fragments overlapping identified accessible regions, according to the pipeline's definition.

### Formula

\[
FRiP = \frac{\text{Reads or fragments in peaks}}{\text{Total usable reads or fragments}}
\]

### Example

Suppose a dataset contains:

- 100,000 usable fragments.
- 60,000 fragments overlapping called peaks.

Then:

\[
FRiP = \frac{60,000}{100,000}
\]

\[
FRiP = 0.60
\]

\[
FRiP = 60\%
\]

This is an illustrative calculation.

### Interpretation

A higher FRiP value can indicate stronger enrichment of fragments within accessible regions.

A low value may indicate:

- High background.
- Weak accessibility enrichment.
- Poor library quality.
- Inappropriate peak calling.

### Important

FRiP depends on the peak set and the calculation method.

Comparisons should use consistent processing and peak definitions.

---

## 9. Mitochondrial reads

Mitochondrial DNA is separate from nuclear genomic DNA.

Depending on the sample and experimental workflow, sequencing reads may align to mitochondrial DNA.

A high proportion of mitochondrial reads can sometimes indicate:

- Damaged nuclei.
- Contamination with cellular material.
- Poor sample preparation.
- Excessive mitochondrial DNA representation.

### Mitochondrial read fraction

A simplified calculation is:

\[
\text{Mitochondrial fraction} =
\frac{\text{Mitochondrial reads}}{\text{Total mapped reads}}
\]

### Important

The interpretation of mitochondrial reads depends on the assay and sample type.

Some workflows handle mitochondrial reads differently.

Do not automatically apply an scRNA-seq mitochondrial percentage threshold to scATAC-seq data.

---

## 10. Blacklist regions

Some genomic regions show unusually high sequencing signal that may not reflect meaningful biological accessibility.

These regions are commonly referred to as blacklist regions.

They can be associated with:

- Repetitive sequences.
- Mapping artefacts.
- Unusual genomic composition.
- Technical background signal.

### Why are blacklist regions important?

They may distort:

- Peak calling.
- Accessibility measurements.
- Motif analysis.
- Genomic interpretation.

### Blacklist filtering

Some analysis workflows exclude reads or peaks overlapping recognised blacklist regions.

The appropriate blacklist file depends on the reference genome assembly.

### Important

Use a blacklist compatible with the genome build used for alignment.

---

## 11. Cell calling and barcode identification

Single-cell sequencing may produce barcodes that do not represent genuine cells.

Some barcodes may originate from:

- Empty partitions.
- Background fragments.
- Low-quality nuclei.
- Technical noise.

Cell calling attempts to distinguish genuine cell-associated barcodes from background barcodes.

### Why is cell calling necessary?

Without appropriate cell calling, background barcodes may be included in the analysis.

This can increase noise and distort downstream results.

### Cell calling versus QC filtering

These are related but different processes.

| Process | Purpose |
|---|---|
| Cell calling | Identifies barcodes likely to represent cells or nuclei |
| QC filtering | Removes low-quality cells from the identified cell population |

A barcode may pass cell calling but still fail later QC filtering.

---

## 12. Important scATAC-seq QC metrics

The following table summarises the main metrics.

| Metric | What it measures | Potential concern |
|---|---|---|
| Fragments per cell | Number of usable fragments per barcode | Very low values |
| Unique fragments | Diversity of distinct fragments | Low complexity |
| Duplicate fraction | Repeated observations | Excessive duplication |
| TSS enrichment | Accessibility enrichment around TSS | Weak enrichment |
| Nucleosome signal | Relative nucleosome-associated signal | Unusual fragment pattern |
| FRiP | Fraction of reads/fragments in peaks | Low enrichment |
| Mitochondrial fraction | Proportion of mitochondrial alignments | Excessive mitochondrial signal |
| Blacklist overlap | Signal overlapping problematic regions | High artefactual signal |

No single metric should determine whether a cell is retained.

---

## 13. Visualising QC metrics

Visualisation helps identify distributions, unusual values and potential filtering boundaries.

Common plots include:

- Histogram of fragments per cell.
- Violin plot of TSS enrichment.
- Scatter plot of fragments versus TSS enrichment.
- Histogram of nucleosome signal.
- Scatter plot of FRiP versus fragment count.
- QC metric distributions grouped by sample.

### Why use multiple plots?

A cell with a high fragment count may still have poor TSS enrichment.

A cell with moderate fragment counts may have a strong accessibility profile.

Using multiple metrics provides a more complete assessment.

---

## 14. Practical QC analysis using R

This section introduces basic QC exploration using a small example dataset.

The values are simulated for practice and are not experimental results.

### Step 1: Open RStudio

Create a new R script:

```text
scATAC_QC_practice.R
```

### Step 2: Create an example QC dataset

```r
qc_data <- data.frame(
  cell = paste0("Cell_", 1:10),

  fragments = c(
    500, 1200, 2500, 3000, 4500,
    6000, 8000, 10000, 15000, 20000
  ),

  TSS_enrichment = c(
    2.1, 3.0, 4.2, 5.0, 6.5,
    7.2, 8.0, 9.1, 10.0, 11.2
  ),

  nucleosome_signal = c(
    3.5, 3.0, 2.8, 2.5, 2.2,
    2.0, 1.8, 1.6, 1.5, 1.3
  ),

  FRiP = c(
    0.10, 0.15, 0.20, 0.25, 0.30,
    0.35, 0.40, 0.45, 0.50, 0.55
  )
)
```

### Step 3: Inspect the dataset

```r
head(qc_data)
```

Check the structure:

```r
str(qc_data)
```

Obtain summary statistics:

```r
summary(qc_data)
```

### Step 4: Visualise fragments per cell

```r
hist(
  qc_data$fragments,
  main = "Fragments per Cell",
  xlab = "Number of Fragments",
  ylab = "Number of Cells"
)
```

### Step 5: Visualise TSS enrichment

```r
hist(
  qc_data$TSS_enrichment,
  main = "TSS Enrichment Distribution",
  xlab = "TSS Enrichment",
  ylab = "Number of Cells"
)
```

### Step 6: Visualise nucleosome signal

```r
hist(
  qc_data$nucleosome_signal,
  main = "Nucleosome Signal Distribution",
  xlab = "Nucleosome Signal",
  ylab = "Number of Cells"
)
```

### Step 7: Visualise FRiP

```r
hist(
  qc_data$FRiP,
  main = "FRiP Distribution",
  xlab = "Fraction of Reads in Peaks",
  ylab = "Number of Cells"
)
```

### Step 8: Compare fragments and TSS enrichment

```r
plot(
  qc_data$fragments,
  qc_data$TSS_enrichment,
  main = "Fragments vs TSS Enrichment",
  xlab = "Fragments per Cell",
  ylab = "TSS Enrichment",
  pch = 19
)
```

### Step 9: Compare fragments and nucleosome signal

```r
plot(
  qc_data$fragments,
  qc_data$nucleosome_signal,
  main = "Fragments vs Nucleosome Signal",
  xlab = "Fragments per Cell",
  ylab = "Nucleosome Signal",
  pch = 19
)
```

### Step 10: Identify potential low-quality cells

For practice only, create an example filtering rule:

```r
filtered_cells <- subset(
  qc_data,
  fragments >= 2500 &
    TSS_enrichment >= 4
)
```

Inspect the retained cells:

```r
filtered_cells
```

Count the original and retained cells:

```r
nrow(qc_data)
nrow(filtered_cells)
```

### Important

The filtering values in this exercise are arbitrary teaching examples.

They are not recommended universal scATAC-seq thresholds.

Real filtering decisions should be based on:

- Platform-specific recommendations.
- Tissue and cell type.
- Experimental quality.
- QC distributions.
- Biological replicate consistency.

---

## 15. Understanding QC filtering decisions

Filtering should be based on the combined behaviour of multiple metrics.

### Example interpretation

| Cell | Fragments | TSS enrichment | Possible interpretation |
|---|---:|---:|---|
| Cell_A | Very low | Low | Potentially low quality |
| Cell_B | High | Low | Requires further investigation |
| Cell_C | Moderate | High | Potentially good quality |
| Cell_D | High | High | Potentially good quality |

These are conceptual examples.

### Why avoid filtering using only fragment counts?

Some cell types may naturally have different accessibility profiles.

A strict fragment-count threshold could remove genuine biological populations.

### Why avoid filtering using only TSS enrichment?

TSS enrichment is useful but does not capture every aspect of data quality.

Other metrics may reveal problems that are not obvious from the TSS profile.

---

## 16. QC thresholds and biological variation

There is no single universal set of thresholds suitable for every scATAC-seq experiment.

Thresholds can vary according to:

- Sequencing platform.
- Tissue type.
- Cell type.
- Sample preparation.
- Sequencing depth.
- Library complexity.
- Biological condition.

### Recommended approach

1. Calculate QC metrics for all candidate cells.
2. Visualise each metric.
3. Examine distributions by sample.
4. Identify unusual values.
5. Compare metrics together.
6. Review platform-specific recommendations.
7. Apply justified filtering criteria.
8. Record the number of retained and removed cells.

### Avoid over-filtering

Over-filtering may remove:

- Rare cell populations.
- Genuine biological subtypes.
- Cells with naturally lower accessibility.
- Cells affected by biological conditions rather than technical failure.

Filtering should improve data reliability without unnecessarily removing biological variation.

---

## 17. Sample-level QC

QC should also be performed at the sample level.

A dataset may contain several biological samples or experimental conditions.

Compare:

- Number of recovered cells.
- Median fragments per cell.
- Median TSS enrichment.
- Median nucleosome signal.
- FRiP.
- Duplicate fraction.
- Proportion of cells retained after filtering.

### Why is sample-level QC important?

One sample may have substantially poorer quality than the others.

If sample-level problems are not identified, downstream comparisons may reflect technical differences rather than biological effects.

### Example sample summary

| Sample | Cells before QC | Cells after QC | Median fragments |
|---|---:|---:|---:|
| Sample_1 | 2,000 | 1,700 | 8,000 |
| Sample_2 | 2,200 | 1,850 | 9,000 |
| Sample_3 | 1,800 | 900 | 3,000 |

These values are illustrative.

Sample_3 would require further investigation because it has fewer retained cells and a lower median fragment count.

---

## 18. Biological replicates and QC

Biological replicates represent independent biological samples.

They are important for distinguishing reproducible biological patterns from sample-specific effects.

### Why should replicates be examined separately?

Combining samples too early can hide differences in sample quality.

Assessing each replicate independently helps identify:

- Sample-specific technical problems.
- Unequal sequencing depth.
- Differences in cell recovery.
- Inconsistent accessibility profiles.

### Important

Cells from one biological sample are not independent biological replicates.

For condition-level statistical comparisons, biological replication must be considered.

---

## 19. Common QC problems and troubleshooting

### Problem 1: Very low fragments per cell

Possible causes:

- Low sequencing depth.
- Poor nuclei quality.
- Inefficient transposition.
- Low library complexity.

Suggested checks:

- Review sequencing depth.
- Inspect nuclei preparation records.
- Examine fragment distributions.
- Compare with other biological replicates.

### Problem 2: Low TSS enrichment

Possible causes:

- Weak accessibility signal.
- Damaged nuclei.
- High background.
- Insufficient usable sequencing reads.

Suggested checks:

- Inspect TSS enrichment profiles.
- Compare fragment counts.
- Review library quality.
- Check sample preparation.

### Problem 3: High nucleosome signal

Possible causes:

- Altered fragment-size distribution.
- Poor nuclei preparation.
- Increased background.
- Biological differences.

Suggested checks:

- Inspect fragment-size distributions.
- Compare QC metrics.
- Review the experimental protocol.

### Problem 4: Low FRiP

Possible causes:

- Weak peak enrichment.
- High background.
- Inappropriate peak calling.
- Insufficient sequencing depth.

Suggested checks:

- Inspect peak quality.
- Confirm the peak set.
- Review fragment alignment.
- Compare FRiP across samples.

### Problem 5: Large differences between samples

Possible causes:

- Unequal sample quality.
- Different sequencing depths.
- Different nuclei recovery.
- Batch effects.

Suggested checks:

- Compare sample-level QC summaries.
- Examine technical processing records.
- Review biological replicate consistency.

---

## 20. Reporting scATAC-seq QC

A QC report should clearly document the quality of the original and filtered datasets.

Recommended information includes:

### Experimental information

- Sample identifiers.
- Tissue or cell source.
- Biological condition.
- Number of biological replicates.
- Experimental platform.
- Reference genome.

### QC measurements

- Total number of candidate barcodes.
- Number of called cells.
- Median fragments per cell.
- TSS enrichment.
- Nucleosome signal.
- FRiP.
- Duplicate fraction.
- Mitochondrial read fraction, where relevant.

### Filtering information

- Filtering metrics.
- Thresholds used.
- Number of cells removed.
- Number of cells retained.
- Reasons for filtering decisions.

### Reproducibility information

- Software versions.
- Reference genome version.
- Analysis parameters.
- Processing date.
- Pipeline details.

---

## 21. Best practices

- Evaluate multiple QC metrics together.
- Inspect QC distributions before applying filters.
- Examine samples individually.
- Use platform-specific guidance.
- Consider biological differences between cell types.
- Avoid arbitrary universal thresholds.
- Avoid excessive filtering.
- Record filtering decisions.
- Preserve original unfiltered data.
- Compare biological replicates.
- Document software versions and reference genomes.
- Report both pre-filtering and post-filtering cell numbers.

---

## 22. Self-assessment questions

1. Why is QC necessary in scATAC-seq?
2. What does fragments per cell measure?
3. What are unique fragments?
4. What is a duplicate fragment?
5. What does TSS enrichment indicate?
6. Why are transcription start sites often accessible?
7. What is nucleosome signal?
8. What information can fragment-size distributions provide?
9. What does FRiP measure?
10. Why can mitochondrial reads be a QC concern?
11. What are blacklist regions?
12. What is the difference between cell calling and QC filtering?
13. Why should multiple QC metrics be considered together?
14. Why should biological replicates be examined separately?
15. Why should universal filtering thresholds be avoided?

---

## 23. Key points to remember

- QC identifies potential technical problems in scATAC-seq data.
- Fragments per cell measures the number of usable fragments associated with each barcode.
- TSS enrichment assesses accessibility signal around transcription start sites.
- Nucleosome signal provides information about nucleosome-associated fragments.
- FRiP measures the proportion of usable reads or fragments overlapping called peaks.
- Mitochondrial reads and blacklist regions may contribute to unwanted signal.
- Cell calling identifies likely cell-associated barcodes.
- QC filtering removes cells that do not meet justified quality criteria.
- Multiple metrics should be interpreted together.
- Filtering thresholds depend on the experimental context.
- Sample-level QC and biological replicate assessment are essential.

---

## 24. References and further reading

1. Buenrostro JD et al. (2015). Single-cell chromatin accessibility reveals principles of regulatory variation. *Nature*.
   https://doi.org/10.1038/nature14590

2. Corces MR et al. (2017). Lineage-specific and single-cell chromatin accessibility charts human hematopoiesis and leukemia evolution. *Nature Genetics*.
   https://doi.org/10.1038/ng.3646

3. Satpathy AT et al. (2019). Massively parallel single-cell chromatin landscapes of human immune cell development and intratumoral T cell exhaustion. *Nature Biotechnology*.
   https://doi.org/10.1038/s41587-019-0206-z

4. 10x Genomics Cell Ranger ATAC documentation:
   https://www.10xgenomics.com/support/software/cell-ranger-atac

5. Signac quality-control and data analysis documentation:
   https://stuartlab.org/signac/

6. ENCODE Project:
   https://www.encodeproject.org/
