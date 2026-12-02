
# 5. Peak Calling and Chromatin Accessibility Analysis

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the purpose of peak calling in scATAC-seq.
- Explain how sequencing fragments are used to identify accessible regions.
- Understand the relationship between peaks and chromatin accessibility.
- Identify common peak-calling tools.
- Understand pseudo-bulk peak calling.
- Recognise the differences between bulk and single-cell peak calling.
- Understand peak coordinates and peak sets.
- Interpret peak-calling results.
- Understand how peaks are used to construct accessibility matrices.
- Identify limitations and common problems in peak analysis.

---

## 2. Introduction to peak calling

After sequencing and processing scATAC-seq data, genomic fragments are available for individual cells.

However, individual fragments do not directly define all the accessible genomic regions.

Peak calling is the computational process used to identify genomic regions where sequencing fragments are enriched.

These regions are called accessibility peaks.

### Why is peak calling important?

Peak calling helps identify genomic regions that may contain:

- Active promoters.
- Enhancers.
- Other regulatory elements.
- Accessible regions associated with transcription factors.
- Regulatory regions involved in cell identity and differentiation.

### Basic concept

```text
Sequencing Fragments
        |
        v
Genomic Alignment
        |
        v
Fragment Coordinates
        |
        v
Identify Regions of Enrichment
        |
        v
Peak Calling
        |
        v
Accessible Genomic Regions
```

Peak calling converts fragment-level information into genomic regions that can be investigated biologically.

---

## 3. What is an accessibility peak?

An accessibility peak is a genomic interval showing enrichment of ATAC-seq signal.

A peak indicates that the DNA region was relatively accessible to Tn5 transposase in the analysed sample.

### Example

Consider the following genomic region:

```text
Chromosome 1

|------------------------------------------|
       Accessible genomic region
             [ PEAK ]
```

A peak may contain many overlapping fragments.

The accumulation of fragments provides evidence of accessibility.

### Example peak coordinates

```text
chr1    100000    100500
chr1    250000    250400
chr2    500000    500600
```

Each row represents an accessible genomic interval.

These are illustrative coordinates.

### Important distinction

A peak does not automatically represent:

- A gene.
- A promoter.
- An enhancer.
- An active transcriptional region.

Additional annotation and functional evidence are required.

---

## 4. How peak calling works

Peak-calling methods identify regions where fragment coverage is higher than expected relative to background.

### General workflow

1. Start with aligned sequencing reads or processed fragments.
2. Identify genomic positions containing fragment signal.
3. Calculate local accessibility enrichment.
4. Compare observed signal with an appropriate background model.
5. Identify statistically supported enriched regions.
6. Generate a peak file containing genomic coordinates.

### Conceptual representation

```text
Fragment Coverage

High
Signal
  |
  |          ███████
  |          ███████
  |     ███████████████
  |_____|_____________|_____________
  |
  +----------------------------------
             Genomic Position

              PEAK
```

The enriched region is identified as a candidate accessible region.

### What determines whether a region becomes a peak?

Depending on the algorithm, peak calling may consider:

- Fragment coverage.
- Local background signal.
- Statistical significance.
- Genomic region characteristics.
- Duplicate handling.
- Blacklist regions.

Different tools use different statistical models and parameters.

---

## 5. Bulk peak calling versus single-cell peak calling

Peak calling can be performed using bulk ATAC-seq or single-cell ATAC-seq data.

### Bulk ATAC-seq peak calling

In bulk ATAC-seq, fragments from many cells are pooled.

Peak calling identifies accessible regions across the combined sample.

### Single-cell ATAC-seq peak calling

Single-cell ATAC-seq preserves cell barcode information.

However, individual cells often contain relatively sparse accessibility information.

Calling peaks independently in every cell is therefore generally not practical.

Instead, fragments from cells or groups of cells may be aggregated.

### Comparison

| Feature | Bulk ATAC-seq | scATAC-seq |
|---|---|---|
| Input | Pooled fragments | Cell-associated fragments |
| Cell identity | Usually not retained | Retained through barcodes |
| Signal | Aggregated across cells | Sparse at individual-cell level |
| Peak calling | Usually sample-level | Often aggregated or pseudo-bulk |
| Downstream analysis | Sample-level accessibility | Cell-level accessibility |

### Important

Peak calling and cell-level accessibility quantification are related but separate operations.

---

## 6. Pseudo-bulk peak calling

Pseudo-bulk peak calling is commonly used in single-cell chromatin accessibility analysis.

The general idea is to combine fragments from multiple cells to create an aggregated accessibility profile.

### Why is pseudo-bulk useful?

Individual cells may have limited numbers of detected fragments.

Combining fragments increases the available signal for peak identification.

### General workflow

```text
Individual Cells
       |
       v
Cell-associated Fragments
       |
       v
Aggregate Fragments
       |
       v
Pseudo-bulk Accessibility Profile
       |
       v
Peak Calling
       |
       v
Common Peak Set
```

### Example

Suppose a dataset contains three cell populations:

- Cell population A.
- Cell population B.
- Cell population C.

Fragments can be aggregated within each population or sample to identify accessible regions.

### Advantages

- Increases the number of fragments available for peak detection.
- Helps identify shared accessible regions.
- Supports construction of a common peak set.
- Can improve peak detection in sparse single-cell data.

### Limitations

Aggregation may obscure accessibility differences between rare cell types or individual cells.

A peak present only in a small population may be missed if the aggregation strategy is inappropriate.

### Important

The grouping strategy should reflect the biological question.

Do not automatically combine every sample and condition into one pseudo-bulk profile.

---

## 7. Peak-calling tools

Several tools are used for ATAC-seq peak identification.

### 7.1 MACS2

MACS2 stands for Model-based Analysis of ChIP-Seq.

It was originally developed for ChIP-seq analysis but is also widely used for ATAC-seq peak calling.

It identifies enriched genomic regions using a statistical background model.

### 7.2 MACS3

MACS3 is a later version of the MACS software.

It provides peak-calling functionality for different sequencing applications, including ATAC-seq.

### 7.3 Cell Ranger ATAC

Cell Ranger ATAC is provided by 10x Genomics.

It processes supported single-cell ATAC-seq data and includes peak identification as part of its workflow.

### 7.4 Signac

Signac is an R package for single-cell chromatin accessibility analysis.

It provides functions for:

- Creating chromatin accessibility objects.
- Working with fragment files.
- Identifying peaks.
- Quantifying accessibility.
- Integrating ATAC-seq with other single-cell data.

### Tool comparison

| Tool | Main role |
|---|---|
| MACS2 | Peak calling |
| MACS3 | Peak calling |
| Cell Ranger ATAC | Processing 10x single-cell ATAC data |
| Signac | Single-cell chromatin accessibility analysis |

### Important

These tools are not interchangeable in every workflow.

Choose tools according to the experimental platform, input format and analysis requirements.

---

## 8. MACS2 peak calling concept

MACS2 is commonly used for identifying enriched genomic regions.

For ATAC-seq, the software can analyse fragment or alignment information using ATAC-seq-specific settings.

A typical command may look like:

```bash
macs2 callpeak \
  -t sample.bam \
  -f BAMPE \
  -g hs \
  -n sample_ATAC \
  --outdir peaks/
```

### Understanding the parameters

| Parameter | Meaning |
|---|---|
| `callpeak` | Runs peak calling |
| `-t` | Treatment or experimental input |
| `-f BAMPE` | Paired-end BAM input |
| `-g hs` | Effective genome size for human |
| `-n` | Output name |
| `--outdir` | Output directory |

This is an illustrative command.

Before using it, verify that:

- The BAM file contains suitable paired-end alignments.
- The software version supports the selected options.
- The correct genome size is used.
- The input has been processed appropriately.
- The command matches the workflow recommended for the dataset.

### Why use paired-end information?

Paired-end sequencing provides both ends of a DNA fragment.

This helps the software infer fragment boundaries.

### Human and mouse genome sizes

MACS2 commonly provides predefined genome-size shortcuts such as:

- `hs`: Human.
- `mm`: Mouse.

The appropriate genome-size setting depends on the organism and analysis.

---

## 9. Understanding peak-calling output files

Peak-calling software may generate several output files.

Common examples include:

| File | Purpose |
|---|---|
| NarrowPeak | Genomic coordinates and peak-related statistics |
| BroadPeak | Broad enriched genomic regions |
| XLS | Tabular peak information in some MACS versions |
| Summits BED | Peak summit positions |
| Log file | Processing information and warnings |

The exact output files depend on the software and parameters.

### NarrowPeak format

NarrowPeak is a BED-like format commonly used for narrow enriched regions.

It generally contains ten columns.

| Column | Information |
|---|---|
| 1 | Chromosome |
| 2 | Start |
| 3 | End |
| 4 | Peak name |
| 5 | Score |
| 6 | Strand |
| 7 | Signal value |
| 8 | p-value in transformed form |
| 9 | q-value in transformed form |
| 10 | Peak summit offset |

### Example

```text
chr1    100000    100500    Peak_1    500    .    8.5    30.0    25.0    250
```

The final column represents the summit position relative to the beginning of the peak.

### Important

Peak-file columns and score definitions should be checked against the output specification of the software used.

---

## 10. Peak summits

A peak summit represents the position of maximum signal within a called peak.

### Example

```text
Peak region

Start                            End
 |--------------------------------|
              ^
              |
            Summit
```

The summit helps identify the central position of the enriched signal.

### Why are summits useful?

They can help with:

- Locating the strongest accessibility signal.
- Motif enrichment analysis.
- Comparing peak positions.
- Identifying potential transcription factor binding regions.

### Important

A peak summit is not necessarily the exact binding site of a transcription factor.

It represents the location of maximum signal within the called region.

---

## 11. Peak sets

A peak set is a collection of genomic intervals identified as accessible regions.

A peak set may be generated from:

- One sample.
- Multiple samples.
- Aggregated cell populations.
- Pseudo-bulk profiles.
- Combined experimental conditions.

### Why create a common peak set?

When comparing accessibility across cells, a shared set of genomic regions is useful.

It provides a common feature space for quantifying accessibility.

### Example

Suppose:

Sample A identifies:

```text
chr1    100000    100500
chr1    250000    250400
```

Sample B identifies:

```text
chr1    100100    100600
chr2    500000    500500
```

These peak sets overlap in part.

A common peak set can be constructed by merging or otherwise harmonising genomic intervals.

### Important

Peak merging should be performed carefully.

Overly broad merged intervals may combine distinct regulatory elements.

The peak-merging strategy should match the biological question and downstream analysis.

---

## 12. Peak reproducibility across biological replicates

Biological replicates are independent biological samples from the same experimental condition.

Peak reproducibility helps determine whether accessible regions are consistently detected across replicates.

### Why is reproducibility important?

A peak detected in only one replicate may represent:

- A genuine sample-specific biological feature.
- A technical artefact.
- A low-frequency accessible region.
- A difference in sequencing depth or library quality.

### General approach

1. Call peaks separately for each biological replicate.
2. Compare peak coordinates.
3. Identify shared and replicate-specific peaks.
4. Evaluate signal strength and consistency.
5. Define an appropriate peak set for downstream analysis.

### Important

Do not assume that every replicate-specific peak is false.

Biological variation can produce genuine differences between samples.

---

## 13. Building a cell-by-peak accessibility matrix

After defining a peak set, accessibility can be quantified for each cell.

This produces a cell-by-peak matrix.

### Basic structure

| Peak | Cell_001 | Cell_002 | Cell_003 |
|---|---:|---:|---:|
| Peak_1 | 1 | 0 | 1 |
| Peak_2 | 0 | 1 | 1 |
| Peak_3 | 1 | 1 | 0 |

Rows represent peaks and columns represent cells in this example.

The values may represent fragment counts or another accessibility measurement.

### How is the matrix generated?

1. Define the peak intervals.
2. Retrieve cell-associated fragments.
3. Identify fragments overlapping each peak.
4. Count overlaps for each cell.
5. Store the values in a matrix.

### Why is this important?

The matrix becomes the main feature representation for many downstream single-cell accessibility analyses.

It can be used for:

- Dimensionality reduction.
- Clustering.
- Cell-type identification.
- Differential accessibility analysis.
- Integration with scRNA-seq.

---

## 14. Peak annotation

After peak calling, peaks can be assigned genomic annotations.

The objective is to understand where accessible regions are located relative to genes and other genomic features.

Common annotations include:

- Promoter regions.
- Gene bodies.
- Intronic regions.
- Exonic regions.
- Intergenic regions.
- Distal regulatory regions.

### Promoter-associated peaks

Promoters are generally located near transcription start sites.

An accessible promoter may indicate a regulatory region associated with transcriptional activity.

### Intronic peaks

Introns are non-coding regions within genes.

Some intronic regions contain enhancers or other regulatory elements.

### Intergenic peaks

Intergenic regions are located between annotated genes.

Some contain distal regulatory elements such as enhancers.

### Important

Peak annotation provides genomic context.

It does not prove that a peak regulates the nearest gene.

---

## 15. Peak calling limitations

Peak calling is affected by several factors.

### 15.1 Sequencing depth

Insufficient sequencing depth may reduce the ability to detect weakly accessible regions.

### 15.2 Sparse single-cell data

Individual cells may have too few fragments to support reliable peak detection.

### 15.3 Cell population composition

A peak present in a rare cell population may be missed during broad aggregation.

### 15.4 Background signal

High background can reduce the distinction between accessible and inaccessible regions.

### 15.5 Peak-calling parameters

Different settings can produce different peak sets.

### 15.6 Reference genome

Incorrect genome assembly or chromosome naming can affect downstream annotation.

### 15.7 Biological heterogeneity

Different cell types may have distinct accessibility profiles.

A single peak set may not capture every cell-type-specific regulatory region.

---

## 16. Practical exercise: understanding peak files

This exercise uses a small artificial BED file.

The data are created for learning and are not experimental results.

### Step 1: Create a practice directory

```bash
mkdir -p ~/scATAC_practice/peak_calling
cd ~/scATAC_practice/peak_calling
```

### Step 2: Create an example peak file

```bash
cat > example_peaks.bed << 'EOF'
chr1	100000	100500	Peak_1	500	.
chr1	250000	250400	Peak_2	350	.
chr2	500000	500600	Peak_3	700	.
chr3	700000	700350	Peak_4	400	.
chr3	800000	800450	Peak_5	450	.
EOF
```

### Step 3: Inspect the peak file

```bash
cat example_peaks.bed
```

### Step 4: Count the peaks

```bash
wc -l example_peaks.bed
```

Expected result:

```text
5 example_peaks.bed
```

### Step 5: Inspect chromosome distribution

```bash
cut -f1 example_peaks.bed | sort | uniq -c
```

This counts the number of peaks associated with each chromosome.

### Step 6: Calculate peak widths

```bash
awk 'BEGIN {OFS="\t"} {print $1, $2, $3, $3-$2}' example_peaks.bed
```

The fourth output column represents peak width in base pairs.

### Step 7: Sort the peak file

```bash
sort -k1,1 -k2,2n example_peaks.bed > example_peaks_sorted.bed
```

Inspect the sorted file:

```bash
cat example_peaks_sorted.bed
```

### Step 8: Compare peak widths

Consider:

- Which peak is the widest?
- Which peak is the narrowest?
- Why might peak widths differ?
- Does a wider peak necessarily indicate stronger accessibility?

The final question is important: peak width and accessibility strength are different measurements.

---

## 17. Practical exercise: MACS2 software inspection

If MACS2 is installed in your Ubuntu environment, check its version:

```bash
macs2 --version
```

If the command is unavailable, the software is not accessible through your current environment.

Do not install it solely for this introductory exercise.

To inspect the available peak-calling options:

```bash
macs2 callpeak --help
```

Review:

- Input file options.
- Paired-end settings.
- Genome-size options.
- Significance thresholds.
- Output formats.

Do not run peak calling using an arbitrary BAM file.

Use a properly processed, suitable paired-end alignment file and follow the protocol for your dataset.

---

## 18. Common peak-calling problems

### Problem 1: Too few peaks

Possible causes:

- Low sequencing depth.
- Poor library quality.
- Weak accessibility enrichment.
- Incorrect peak-calling parameters.

Suggested checks:

- Review QC metrics.
- Inspect fragment counts.
- Check alignment quality.
- Review peak-calling settings.

### Problem 2: Too many peaks

Possible causes:

- High background signal.
- Inappropriate significance settings.
- Poorly controlled input data.
- Excessively fragmented signal.

Suggested checks:

- Review FRiP.
- Inspect blacklist overlap.
- Examine peak widths.
- Compare replicate results.

### Problem 3: Inconsistent peaks between replicates

Possible causes:

- Biological variation.
- Unequal sequencing depth.
- Different library quality.
- Technical batch effects.

Suggested checks:

- Compare sample-level QC.
- Compare peak signal.
- Review replicate metadata.
- Examine biological context.

### Problem 4: Peak annotation fails

Possible causes:

- Genome-build mismatch.
- Chromosome naming inconsistency.
- Incorrect file format.
- Invalid genomic coordinates.

Suggested checks:

- Verify the reference genome.
- Inspect BED columns.
- Check chromosome naming.
- Confirm coordinate conventions.

### Problem 5: Rare-cell-type peaks are missing

Possible causes:

- Low abundance of the cell population.
- Insufficient sequencing depth.
- Broad pseudo-bulk aggregation.
- Inadequate cell-type-specific analysis.

Suggested checks:

- Examine cell population sizes.
- Compare cell-type-specific accessibility.
- Consider appropriate group-specific peak calling.

---

## 19. Best practices

- Check QC before peak calling.
- Use an appropriate peak-calling method.
- Consider pseudo-bulk aggregation for sparse single-cell data.
- Choose aggregation groups according to the biological question.
- Preserve sample and cell barcode information.
- Compare peaks across biological replicates.
- Use consistent reference genome assemblies.
- Check chromosome naming conventions.
- Exclude problematic regions when appropriate.
- Avoid interpreting every peak as a functional enhancer.
- Build a suitable common peak set for accessibility quantification.
- Record software versions and peak-calling parameters.

---

## 20. Self-assessment questions

1. What is peak calling?
2. What is an accessibility peak?
3. Why are peaks identified from sequencing fragments?
4. What is the difference between bulk and single-cell peak calling?
5. Why is pseudo-bulk peak calling useful?
6. What is MACS2?
7. What is the purpose of a NarrowPeak file?
8. What is a peak summit?
9. What is a peak set?
10. Why should biological replicates be examined separately?
11. Why is a common peak set useful?
12. What is peak annotation?
13. Why does a promoter-associated peak not automatically prove gene expression?
14. How can broad aggregation affect rare cell populations?
15. Why should peak-calling parameters be documented?

---

## 21. Key points to remember

- Peak calling identifies genomic regions enriched for accessibility signal.
- Peaks represent accessible genomic intervals, not automatically confirmed regulatory elements.
- Single-cell ATAC-seq data are sparse, so pseudo-bulk peak calling is commonly used.
- MACS2 and MACS3 are widely used peak-calling tools.
- Cell Ranger ATAC and Signac provide additional single-cell analysis workflows.
- Peak summits represent positions of maximum signal within peaks.
- Peak sets provide a common genomic feature space.
- Biological replicates help evaluate reproducibility.
- Peak annotation provides genomic context.
- A cell-by-peak matrix quantifies accessibility across individual cells.
- Peak-calling decisions affect downstream biological interpretation.

---

## 22. References and further reading

1. Zhang Y et al. (2008). Model-based analysis of ChIP-Seq (MACS). *Genome Biology*.
   https://doi.org/10.1186/gb-2008-9-9-r137

2. Buenrostro JD et al. (2015). Single-cell chromatin accessibility reveals principles of regulatory variation. *Nature*.
   https://doi.org/10.1038/nature14590

3. Corces MR et al. (2017). Lineage-specific and single-cell chromatin accessibility charts human hematopoiesis and leukemia evolution. *Nature Genetics*.
   https://doi.org/10.1038/ng.3646

4. MACS3 documentation:
   https://macs3-project.github.io/MACS/

5. 10x Genomics Cell Ranger ATAC documentation:
   https://www.10xgenomics.com/support/software/cell-ranger-atac

6. Signac documentation:
   https://stuartlab.org/signac/

7. ENCODE Project:
   https://www.encodeproject.org/
