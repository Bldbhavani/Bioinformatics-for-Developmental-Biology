
# 2. scATAC-seq Experimental Workflow and Data Generation

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the experimental workflow of scATAC-seq.
- Explain how cells and nuclei are prepared for accessibility analysis.
- Understand the importance of nuclei isolation.
- Explain the role of Tn5 transposase in library preparation.
- Understand barcode and sequencing adapter insertion.
- Identify the major steps involved in library amplification.
- Understand how sequencing reads are generated.
- Recognise the main output files produced by scATAC-seq experiments.
- Understand the relationship between sequencing reads, fragments and accessibility peaks.
- Identify common experimental quality-control measurements.

---

## 2. Overview of the scATAC-seq experimental workflow

scATAC-seq involves several experimental steps before computational analysis can begin.

The general workflow is:

```text
Biological Sample
       |
       v
Cell Preparation
       |
       v
Nuclei Isolation
       |
       v
Tn5 Transposition
       |
       v
Adapter and Barcode Insertion
       |
       v
Library Amplification
       |
       v
Sequencing Library Preparation
       |
       v
Next-Generation Sequencing
       |
       v
Raw Sequencing Reads
       |
       v
Read Processing and Alignment
       |
       v
Fragment File Generation
       |
       v
Peak Identification
       |
       v
Cell-by-Peak Matrix
```

The exact experimental procedure depends on the platform and library preparation kit.

For example, 10x Genomics Chromium Single Cell ATAC uses a particular barcoding and partitioning workflow. Other scATAC-seq methods use different approaches.

---

## 3. Starting biological material

scATAC-seq begins with a biological sample.

Possible sample types include:

- Cultured cells.
- Fresh tissue.
- Frozen tissue.
- Isolated cell populations.
- Developmental tissues.
- Tumour samples.
- Immune-cell populations.

The sample must be processed to obtain suitable cells or nuclei.

### Why is sample quality important?

Poor-quality starting material can affect:

- Nuclei integrity.
- Chromatin structure.
- Tn5 accessibility.
- Library complexity.
- Sequencing quality.
- Cell recovery.

Sample preparation is therefore an important determinant of downstream data quality.

### Fresh versus frozen samples

Fresh and frozen samples may require different preparation procedures.

Factors to consider include:

- Tissue type.
- Storage conditions.
- Nuclei integrity.
- Sample handling.
- Compatibility with the chosen experimental platform.

Do not assume that every sample type can be processed using the same protocol.

---

## 4. Cell preparation

The first experimental stage involves preparing cells from the biological sample.

For tissue samples, this may require tissue dissociation.

### Common steps

1. Collect the biological sample.
2. Process the tissue into a suitable cell suspension.
3. Remove unwanted debris.
4. Assess cell quality.
5. Prepare the sample for nuclei isolation.

### Important considerations

Tissue dissociation can affect cellular integrity.

Some cell types are more sensitive to mechanical or enzymatic processing than others.

For scATAC-seq, the objective is to obtain nuclei with preserved chromatin structure.

### Why avoid excessive processing?

Harsh sample preparation can damage nuclei or alter chromatin-associated properties.

This may affect the accessibility profile detected during the experiment.

---

## 5. Nuclei isolation

Nuclei isolation is an important step in many scATAC-seq workflows.

The objective is to separate nuclei from the surrounding cellular material while maintaining their integrity.

### Why isolate nuclei?

Chromatin is located inside the nucleus.

Isolating nuclei provides access to the genomic DNA and its associated chromatin structure.

Nuclei preparation can also reduce interference from cytoplasmic components.

### General workflow

```text
Cell Suspension
      |
      v
Cell Membrane Disruption
      |
      v
Release of Nuclei
      |
      v
Nuclei Separation
      |
      v
Nuclei Washing
      |
      v
Nuclei Quality Assessment
```

### Nuclei quality assessment

Inspect the preparation for:

- Intact nuclei.
- Aggregated nuclei.
- Cellular debris.
- Excessive free DNA.
- Inconsistent nuclei concentration.

### Why are intact nuclei important?

Damaged nuclei may expose DNA in ways that do not reflect the original chromatin state.

This can introduce unwanted background signal.

### Important

The isolation procedure should be optimised for the tissue and experimental platform.

---

## 6. Tn5 transposition

Tn5 transposase is central to the ATAC-seq method.

The enzyme is loaded with sequencing adapters and used to introduce these adapters into accessible DNA.

This process is called tagmentation.

### What happens during tagmentation?

1. Tn5 interacts with accessible chromatin.
2. The enzyme inserts adapter sequences into DNA.
3. DNA is fragmented at the insertion sites.
4. Adapter-containing DNA fragments are generated.

### Why does this identify accessible regions?

DNA in open chromatin is generally more accessible to Tn5.

DNA tightly associated with nucleosomes is comparatively less accessible.

Consequently, adapter insertion occurs preferentially in accessible regions.

### Important

Tn5 does not identify gene expression.

It identifies DNA regions that are accessible to the transposase under the experimental conditions.

Tn5 also has sequence preferences, so the observed insertion pattern is not completely unbiased.

---

## 7. DNA fragmentation and adapter insertion

During tagmentation, Tn5 performs two functions:

- DNA fragmentation.
- Adapter insertion.

The resulting fragments contain sequences required for subsequent library amplification and sequencing.

### Why are adapters necessary?

Sequencing platforms require specific adapter sequences for library amplification and sequencing.

Adapters allow DNA fragments to interact with the sequencing system.

### General fragment structure

A simplified fragment may contain:

```text
Adapter --- Genomic DNA Fragment --- Adapter
```

The exact adapter and barcode structure depends on the experimental platform.

### Fragment length

Fragment lengths provide information about chromatin organisation.

ATAC-seq libraries can contain fragments associated with:

- Nucleosome-free regions.
- Mononucleosomes.
- Dinucleosomes.
- Larger nucleosome-associated fragments.

A fragment-size distribution can therefore provide useful quality-control information.

---

## 8. Cell barcoding

Single-cell analysis requires a way to identify which fragments originated from which cell or nucleus.

This is achieved using cell barcodes.

### What is a cell barcode?

A cell barcode is a unique sequence associated with a particular cell or nucleus during the experimental workflow.

Sequencing reads containing the same valid barcode can be assigned to the corresponding cell.

### Why are barcodes important?

Without barcodes, fragments from different cells would be combined into a pooled dataset.

It would be difficult to reconstruct cell-specific accessibility profiles.

### Barcode-based data organisation

A simplified representation:

| Cell barcode | Fragment | Genomic region |
|---|---|---|
| Cell_001 | Fragment_1 | chr1:100000-100300 |
| Cell_001 | Fragment_2 | chr2:250000-250250 |
| Cell_002 | Fragment_3 | chr1:500000-500500 |
| Cell_003 | Fragment_4 | chr3:700000-700350 |

The same barcode identifies fragments belonging to the same cell.

### Platform differences

Different scATAC-seq platforms use different methods for cell identification and barcoding.

For example, 10x Genomics uses a microfluidic partitioning and barcoding strategy.

Do not assume that all scATAC-seq methods generate identical barcode structures.

---

## 9. Library amplification

After tagmentation and barcode incorporation, DNA fragments are amplified.

PCR amplification increases the quantity of adapter-containing fragments required for sequencing.

### Why is amplification required?

The original accessible DNA fragments may be present in limited quantities.

Amplification produces sufficient material for library preparation and sequencing.

### Important considerations

Excessive amplification may increase PCR duplicates.

PCR duplicates are repeated sequencing observations originating from the same original DNA fragment.

They can affect estimates of library complexity.

### Library complexity

Library complexity describes the diversity of unique DNA fragments represented in a sequencing library.

A library with many unique fragments generally provides more diverse information than one dominated by repeated fragments.

---

## 10. Sequencing library preparation

After amplification, the library is prepared for sequencing.

The final library contains DNA fragments with the required adapter sequences.

Depending on the platform, the library may also contain:

- Cell barcodes.
- Sample indexes.
- Sequencing primer-binding regions.

### Sample indexes

Sample indexes help distinguish libraries when multiple samples are pooled for sequencing.

This is commonly called multiplexing.

### Why is multiplexing useful?

Multiple libraries can be sequenced together.

After sequencing, sample-index information can help identify the source library.

### Important distinction

A sample index and a cell barcode are not the same.

| Feature | Sample index | Cell barcode |
|---|---|---|
| Purpose | Identify the original library or sample | Identify the cell or nucleus |
| Level | Sample-level | Cell-level |
| Main use | Multiplexing | Single-cell assignment |

---

## 11. Next-generation sequencing

The prepared library is sequenced using a suitable sequencing platform.

Sequencing produces short DNA reads representing fragments from the original accessible chromatin.

### Paired-end sequencing

Many ATAC-seq experiments use paired-end sequencing.

In paired-end sequencing, both ends of a DNA fragment are sequenced.

This provides information about:

- Fragment boundaries.
- Fragment length.
- Genomic alignment.
- Nucleosome-associated fragment patterns.

### Why is paired-end sequencing useful?

It helps reconstruct the original DNA fragment rather than relying on a single sequencing end.

The two reads can be aligned to the reference genome and used to infer the fragment coordinates.

### Sequencing output

Raw sequencing data are commonly delivered as FASTQ files.

For example:

```text
sample_R1.fastq.gz
sample_R2.fastq.gz
```

The exact filenames depend on the sequencing facility and platform.

---

## 12. FASTQ files generated from scATAC-seq

FASTQ files contain sequencing reads and their associated quality scores.

A FASTQ record has four lines.

Example:

```text
@READ_001
ATCGGCTAGCTAGCTA
+
FFFFFFFFFFFFFFFF
```

### Line 1: Read identifier

Contains the read name and potentially additional sequencing information.

### Line 2: Sequence

Contains the nucleotide sequence.

### Line 3: Separator

A plus sign separates the sequence and quality information.

### Line 4: Quality scores

Represents the quality of each base call.

### Why are FASTQ files important?

FASTQ files are the starting point for many computational sequencing workflows.

They are used for:

- Read-quality assessment.
- Adapter checking.
- Read processing.
- Genome alignment.
- Downstream fragment analysis.

### Important

In some single-cell platforms, FASTQ files contain both biological insert sequences and barcode or sample-index information.

The sequencing configuration and read structure must be understood before processing.

---

## 13. From sequencing reads to genomic fragments

Raw sequencing reads are not yet the final accessibility data.

They must be processed computationally.

### General processing stages

1. Read demultiplexing, when required.
2. Read-quality assessment.
3. Adapter and barcode processing.
4. Alignment to a reference genome.
5. Removal of unsuitable alignments.
6. Duplicate handling.
7. Fragment file generation.

### Genome alignment

Sequencing reads are aligned to a reference genome.

The resulting alignment file is commonly stored in BAM format.

A BAM file is a compressed binary representation of sequence alignments.

### Fragment files

After processing, fragments are represented using genomic coordinates and cell barcodes.

A simplified fragment record may contain:

```text
chr1    100000    100300    AAACGAAAGT-1    1
chr2    250000    250250    AAACGAAAGT-1    1
chr1    500000    500500    AAACGTGCTA-1    1
```

These columns commonly represent:

1. Chromosome.
2. Fragment start.
3. Fragment end.
4. Cell barcode.
5. Fragment count.

Actual fragment-file formats may include additional fields or differ according to the software used.

### Why are fragment files important?

They provide the genomic coordinates of accessible DNA fragments associated with individual cells.

They are an important input for downstream scATAC-seq analysis.

---

## 14. Peak identification

A peak represents a genomic region with enriched accessibility signal.

Peak calling identifies regions where sequencing fragments accumulate more than expected relative to background.

### Why identify peaks?

Peak identification helps define genomic regions that may contain regulatory elements.

Examples include:

- Promoters.
- Enhancers.
- Other accessible regulatory regions.

### Peak coordinates

A peak file commonly uses BED-like genomic coordinates.

Example:

```text
chr1    100000    100500
chr1    250000    250400
chr2    500000    500600
```

These are illustrative coordinates.

### Important

A peak is an accessible genomic region, not automatically a confirmed regulatory element.

Additional evidence is needed to assign biological function.

---

## 15. Cell-by-peak matrix

After identifying peaks, accessibility can be quantified for individual cells.

The result is a cell-by-peak matrix.

### Matrix structure

- Rows represent cells.
- Columns represent genomic peaks.
- Values represent accessibility measurements.

Example:

| Cell | Peak_1 | Peak_2 | Peak_3 |
|---|---:|---:|---:|
| Cell_001 | 1 | 0 | 1 |
| Cell_002 | 1 | 1 | 0 |
| Cell_003 | 0 | 1 | 1 |

This simplified example uses binary values.

Real workflows may use fragment counts or other representations.

### Why is the matrix sparse?

Most cells contain only a subset of the accessible regions detected across the entire dataset.

Consequently, many cell-by-peak combinations contain zero observations.

This produces a sparse matrix.

### Comparison with scRNA-seq

| Feature | scRNA-seq | scATAC-seq |
|---|---|---|
| Rows | Genes | Genomic peaks |
| Columns | Cells | Cells |
| Measurement | RNA counts | Accessibility measurements |
| Common feature type | Gene | Genomic region |
| Data sparsity | Common | Often substantial |

---

## 16. Important output files

A typical scATAC-seq workflow may produce several files.

| File | Purpose |
|---|---|
| FASTQ | Raw sequencing reads |
| BAM | Aligned sequencing reads |
| BAM index | Allows efficient access to BAM alignments |
| Fragment file | Genomic fragments linked to cell barcodes |
| Fragment index | Allows efficient fragment retrieval |
| Peak BED file | Genomic coordinates of accessible regions |
| Cell-by-peak matrix | Accessibility measurements for each cell |
| Metadata table | Sample and cell information |
| QC report | Experimental and computational quality metrics |

The exact file names and formats depend on the platform and processing pipeline.

### Example project structure

```text
scATAC_Project/
│
├── raw_data/
│   ├── sample_1_R1.fastq.gz
│   ├── sample_1_R2.fastq.gz
│   ├── sample_2_R1.fastq.gz
│   └── sample_2_R2.fastq.gz
│
├── aligned_data/
│   ├── sample_1.bam
│   ├── sample_1.bam.bai
│   ├── sample_2.bam
│   └── sample_2.bam.bai
│
├── fragments/
│   ├── sample_1_fragments.tsv.gz
│   └── sample_2_fragments.tsv.gz
│
├── peaks/
│   ├── sample_1_peaks.bed
│   └── sample_2_peaks.bed
│
├── matrices/
│   └── cell_by_peak_matrix/
│
├── metadata/
│   └── sample_metadata.csv
│
└── reports/
    └── qc_report.html
```

This is an illustrative structure, not a required platform-specific directory layout.

---

## 17. Experimental quality-control measurements

Quality control helps determine whether an scATAC-seq library is suitable for downstream analysis.

Several measurements are commonly used.

### 17.1 Nuclei quality

Checks whether nuclei are intact and suitable for processing.

Poor nuclei quality can increase background signal.

### 17.2 Sequencing depth

Represents the amount of sequencing data generated.

Insufficient sequencing depth may result in incomplete accessibility detection.

### 17.3 Fragment-size distribution

Provides information about fragment lengths.

ATAC-seq libraries may show patterns associated with nucleosome-free and nucleosome-bound DNA fragments.

### 17.4 Fraction of reads in peaks

FRiP stands for Fraction of Reads in Peaks.

It measures the proportion of usable reads or fragments that overlap called accessible regions, according to the pipeline's definition.

A higher FRiP value can indicate stronger enrichment of accessible regions.

However, FRiP depends on sample type, peak-calling strategy and processing choices.

### 17.5 Duplicate fraction

Indicates the proportion of repeated sequencing fragments.

A high duplicate fraction may suggest low library complexity or excessive amplification.

### 17.6 TSS enrichment

Measures enrichment of accessibility signal around transcription start sites.

Many active promoters are accessible.

A strong TSS enrichment pattern can therefore provide evidence of a good ATAC-seq signal.

### Important

No single QC metric should be used alone to determine whether a dataset is acceptable.

---

## 18. Platform-specific example: 10x Genomics Chromium Single Cell ATAC

10x Genomics provides a widely used commercial platform for single-cell chromatin accessibility analysis.

Its workflow uses microfluidic partitioning and barcoding to associate fragments with individual cells.

### General workflow

1. Prepare a suitable nuclei suspension.
2. Perform transposition.
3. Partition nuclei into droplets.
4. Associate fragments with cell-specific barcodes.
5. Amplify the library.
6. Prepare sequencing libraries.
7. Sequence the libraries.
8. Process the data using the appropriate software.

### Cell barcodes

Each cell or nucleus receives a barcode that allows its fragments to be grouped during computational processing.

### Software

10x Genomics provides Cell Ranger ATAC for processing supported single-cell ATAC sequencing data.

It can perform operations such as:

- Read processing.
- Barcode identification.
- Genome alignment.
- Fragment generation.
- Peak calling.
- Accessibility matrix generation.
- Quality-control reporting.

### Important

The exact output files and processing requirements depend on the Cell Ranger ATAC version and experimental chemistry.

Always check the documentation for the specific dataset.

---

## 19. Common experimental problems

### Problem 1: Poor nuclei quality

Possible causes:

- Harsh tissue dissociation.
- Excessive mechanical disruption.
- Inappropriate storage.
- Incorrect nuclei isolation conditions.

Possible consequences:

- Increased background.
- Damaged chromatin.
- Reduced usable library complexity.

### Problem 2: Low library complexity

Possible causes:

- Low input material.
- Poor tagmentation.
- Excessive PCR amplification.
- Low nuclei recovery.

Possible consequences:

- High duplicate levels.
- Reduced diversity of accessible fragments.

### Problem 3: High background signal

Possible causes:

- Damaged nuclei.
- Excessive free DNA.
- Poor sample preparation.
- Suboptimal experimental conditions.

### Problem 4: Low TSS enrichment

Possible causes:

- Poor-quality nuclei.
- Weak accessibility signal.
- Insufficient sequencing depth.
- Technical issues during library preparation.

### Problem 5: Low fraction of reads in peaks

Possible causes:

- Weak enrichment.
- High background.
- Inappropriate peak calling.
- Poor sequencing quality.

### Problem 6: Too few detected cells

Possible causes:

- Low nuclei recovery.
- Poor sample quality.
- Inefficient partitioning.
- Filtering during computational processing.

### Important

Troubleshooting should consider the complete experimental and computational workflow rather than relying on one metric.

---

## 20. Practical learning exercise

### Exercise 1: Understand the workflow

Arrange the following steps in the correct order:

- Sequencing.
- Nuclei isolation.
- Tn5 transposition.
- Library amplification.
- Genome alignment.
- Fragment generation.
- Peak calling.

### Exercise 2: Understand barcodes

Explain:

1. What is a cell barcode?
2. Why is it necessary for scATAC-seq?
3. How does it differ from a sample index?

### Exercise 3: Identify output files

Match the following files with their purposes:

- FASTQ.
- BAM.
- Fragment file.
- BED.
- Cell-by-peak matrix.

### Exercise 4: Understand QC

Explain the meaning of:

- TSS enrichment.
- FRiP.
- Duplicate fraction.
- Fragment-size distribution.
- Sequencing depth.

### Exercise 5: Compare data types

Explain why scATAC-seq generates a cell-by-peak matrix rather than a conventional gene-by-cell expression matrix.

---

## 21. Best practices

- Use sample preparation methods suitable for the biological material.
- Maintain nuclei integrity.
- Follow platform-specific tagmentation protocols.
- Understand the structure of sequencing adapters and barcodes.
- Distinguish cell barcodes from sample indexes.
- Check sequencing quality before alignment.
- Preserve raw FASTQ files.
- Record the reference genome and software versions.
- Inspect fragment-size distributions.
- Evaluate TSS enrichment and FRiP together with other QC metrics.
- Keep fragment files and their indexes organised.
- Record all sample metadata.
- Do not interpret peaks as confirmed regulatory elements without additional evidence.

---

## 22. Self-assessment questions

1. What are the major stages of the scATAC-seq experimental workflow?
2. Why is nuclei isolation important?
3. What is the role of Tn5 transposase?
4. What is tagmentation?
5. Why are sequencing adapters required?
6. What is the purpose of a cell barcode?
7. How does a cell barcode differ from a sample index?
8. Why is paired-end sequencing commonly used?
9. What information is stored in a FASTQ file?
10. What is the difference between BAM and fragment files?
11. What is a peak in ATAC-seq?
12. What is a cell-by-peak matrix?
13. What does FRiP measure?
14. What does TSS enrichment indicate?
15. Why is nuclei quality important for scATAC-seq?

---

## 23. Key points to remember

- scATAC-seq begins with suitable biological material and nuclei preparation.
- Nuclei integrity is important for reliable accessibility measurements.
- Tn5 transposase inserts sequencing adapters into accessible DNA.
- Tagmentation combines DNA fragmentation and adapter insertion.
- Cell barcodes allow fragments to be assigned to individual cells.
- Sample indexes distinguish libraries during multiplexed sequencing.
- Sequencing produces FASTQ files.
- Alignment generates genomic read information, commonly stored in BAM files.
- Fragment files connect genomic coordinates with cell barcodes.
- Peak calling identifies regions enriched for accessibility signal.
- A cell-by-peak matrix represents accessibility across individual cells.
- TSS enrichment, FRiP, fragment sizes and duplicate fraction are important QC measurements.
- Experimental and computational quality control are both essential.

---

## 24. References and further reading

1. Buenrostro JD et al. (2013). Transposition of native chromatin for fast and sensitive epigenomic profiling of open chromatin, DNA-binding proteins and nucleosome position. *Nature Methods*.
   https://doi.org/10.1038/nmeth.2688

2. Buenrostro JD et al. (2015). Single-cell chromatin accessibility reveals principles of regulatory variation. *Nature*.
   https://doi.org/10.1038/nature14590

3. Cusanovich DA et al. (2015). Multiplex single-cell profiling of chromatin accessibility by combinatorial cellular indexing. *Science*.
   https://doi.org/10.1126/science.aab1601

4. 10x Genomics Cell Ranger ATAC documentation:
   https://www.10xgenomics.com/support/software/cell-ranger-atac

5. Signac documentation:
   https://stuartlab.org/signac/

6. Buenrostro laboratory ATAC-seq resources:
   https://www.buenrostrolab.com/
