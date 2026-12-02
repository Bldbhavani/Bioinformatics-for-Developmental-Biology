
# Chapter 10: Complete scATAC-seq Workflow, Interpretation and Reproducibility

## 1. Introduction

Single-cell ATAC sequencing (scATAC-seq) is used to investigate chromatin accessibility at single-cell resolution.

It helps identify genomic regions that are accessible in different cell populations and provides information about potential regulatory mechanisms controlling gene expression.

A complete scATAC-seq study involves several connected stages:

1. Sequencing quality control.
2. Read alignment.
3. Fragment file generation.
4. Cell calling and quality control.
5. Peak identification.
6. Construction of the peak-by-cell matrix.
7. Normalisation and dimensionality reduction.
8. Cell clustering and annotation.
9. Differential chromatin accessibility.
10. Transcription factor motif analysis.
11. Peak-to-gene linking.
12. Integration with gene expression.
13. Biological interpretation and reporting.

This chapter combines these stages into one practical reference workflow.

---

## 2. Overview of the Complete Workflow

```text
Raw FASTQ files
      |
      v
Sequencing quality control
      |
      v
Read trimming and alignment
      |
      v
Fragment file generation
      |
      v
Cell calling
      |
      v
Cell-level quality control
      |
      v
Peak calling
      |
      v
Peak-by-cell matrix
      |
      v
Seurat and Signac object
      |
      v
Normalisation and LSI
      |
      v
UMAP and clustering
      |
      v
Cell annotation
      |
      v
Differential accessibility
      |
      v
Motif and TF-associated analysis
      |
      v
Peak-to-gene linking
      |
      v
scRNA-seq integration
      |
      v
Biological interpretation
      |
      v
Reporting and validation
```

The exact workflow depends on the sequencing platform, experimental design, reference genome and software.

Some steps may be performed by a commercial processing pipeline before the researcher receives the processed files.

---

## 3. Experimental Design and Input Data

Before starting the analysis, understand the experimental design.

### 3.1 Important experimental information

Record:

- Organism.
- Tissue or cell type.
- Developmental stage.
- Experimental condition.
- Number of biological replicates.
- Number of samples.
- Sequencing platform.
- Genome assembly.
- Library preparation method.

### 3.2 Biological replicates

A biological replicate represents an independent biological sample.

For example:

```text
Control:
Control_1
Control_2
Control_3

Treatment:
Treatment_1
Treatment_2
Treatment_3
```

Cells from the same sample are not independent biological replicates.

This distinction is essential when comparing experimental conditions.

### 3.3 Common input files

| File | Purpose |
|---|---|
| FASTQ | Raw sequencing reads |
| BAM | Aligned sequencing reads |
| BAM index | Allows efficient BAM access |
| BED | Genomic intervals |
| Fragment TSV | ATAC-seq fragment information |
| Fragment index | Allows efficient fragment access |
| Peak BED | Accessible genomic regions |
| Matrix files | Peak-by-cell counts |
| H5 | Stored matrix data |
| Metadata CSV | Sample and cell information |

Always confirm which files are provided by the sequencing or processing pipeline.

---

## 4. Step 1: Sequencing Quality Control

Raw sequencing reads should be examined before downstream processing.

FastQC is commonly used for sequencing quality assessment.

### 4.1 Check FastQC installation

```bash
fastqc --version
```

### 4.2 Create directories

```bash
mkdir -p ~/scATAC_project/01_fastqc
mkdir -p ~/scATAC_project/02_alignment
mkdir -p ~/scATAC_project/03_fragments
mkdir -p ~/scATAC_project/04_peaks
mkdir -p ~/scATAC_project/05_analysis
```

### 4.3 Run FastQC

```bash
fastqc sample_R1.fastq.gz sample_R2.fastq.gz \
  -o ~/scATAC_project/01_fastqc
```

### 4.4 Important quality metrics

Examine:

- Per-base sequence quality.
- Per-sequence quality scores.
- Adapter content.
- Sequence duplication.
- Sequence length distribution.
- GC content.

### 4.5 Interpretation

A FastQC report provides information about sequencing read quality.

A warning does not automatically mean the dataset is unsuitable.

For example, duplication patterns can be expected in ATAC-seq because multiple fragments may originate from frequently accessible regions.

Interpret the report in the context of the library preparation method and sequencing platform.

---

## 5. Step 2: Read Alignment

Sequencing reads are aligned to a reference genome.

Common alignment tools include:

- BWA.
- Bowtie2.

The reference genome must match the organism and genome assembly.

### 5.1 Example alignment using Bowtie2

```bash
bowtie2 \
  -x reference_genome \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  -S sample.sam
```

This command assumes:

- A Bowtie2 reference index is available.
- The sample is paired-end.
- The FASTQ files contain paired reads.

### 5.2 Convert SAM to BAM

```bash
samtools view -bS sample.sam > sample.bam
```

### 5.3 Sort the BAM file

```bash
samtools sort sample.bam -o sample.sorted.bam
```

### 5.4 Index the BAM file

```bash
samtools index sample.sorted.bam
```

### 5.5 Check alignment statistics

```bash
samtools flagstat sample.sorted.bam
```

### 5.6 Important alignment considerations

The final processing workflow should account for:

- Mapping quality.
- Multimapping reads.
- Mitochondrial reads.
- PCR duplicates.
- Properly paired reads.
- Adapter contamination.
- Mitochondrial and nuclear alignment rates.

The exact filtering criteria depend on the experimental protocol and downstream pipeline.

For 10x Genomics data, use a validated single-cell ATAC processing workflow where possible. A generic bulk alignment command does not independently generate a valid cell-associated fragment file.

---

## 6. Step 3: Generate and Inspect Fragment Files

Fragment files contain genomic coordinates of ATAC-seq fragments associated with individual cell barcodes.

They are essential for many downstream Signac analyses.

A typical fragment file contains:

```text
chr1    10000    10200    AAAC...-1    1
chr1    10500    10750    AAAG...-1    2
chr2    25000    25200    AATC...-1    1
```

The columns generally represent:

1. Chromosome.
2. Fragment start.
3. Fragment end.
4. Cell barcode.
5. Fragment count.

The exact conventions should be checked for the processing pipeline.

### 6.1 Inspect the file

```bash
zcat fragments.tsv.gz | head
```

### 6.2 Check the number of records

```bash
zcat fragments.tsv.gz | wc -l
```

### 6.3 Check the index

For indexed fragment files, confirm that the accompanying index is available.

Signac uses fragment information for operations such as coverage visualisation and peak-to-gene linking.

Do not modify fragment coordinates or barcode identifiers without understanding the consequences for downstream analyses.

---

## 7. Step 4: Cell Calling and Quality Control

Not every barcode represents a genuine high-quality cell or nucleus.

Cell calling identifies barcodes containing sufficient evidence of biological material.

Quality control removes or flags low-quality cells.

### 7.1 Important QC metrics

| Metric | Meaning |
|---|---|
| Total fragments | Number of fragments associated with a cell |
| TSS enrichment | Accessibility enrichment around transcription start sites |
| FRiP | Fraction of reads or fragments in called peaks |
| Nucleosome signal | Fragment periodicity associated with nucleosomal structure |
| Blacklist ratio | Fraction of reads overlapping problematic genomic regions |
| Mitochondrial fraction | Proportion of reads mapping to mitochondrial DNA |

### 7.2 Inspect metadata in R

```r
head(seurat_obj@meta.data)
```

### 7.3 Visualise QC metrics

```r
VlnPlot(
  seurat_obj,
  features = c(
    "nCount_peaks",
    "TSS.enrichment",
    "nucleosome_signal"
  ),
  pt.size = 0
)
```

Check the actual metadata column names before running the command.

### 7.4 Apply filtering

Example:

```r
seurat_obj <- subset(
  seurat_obj,
  subset =
    nCount_peaks > 1000 &
    TSS.enrichment > 2
)
```

These are illustrative thresholds, not universal recommendations.

Choose thresholds after inspecting the distributions and considering the sequencing protocol.

### 7.5 Important considerations

- Avoid removing biologically meaningful cell populations through overly strict filtering.
- Compare QC distributions across samples.
- Investigate sample-specific quality differences.
- Record the number of cells removed at each stage.

---

## 8. Step 5: Peak Calling

Peak calling identifies genomic regions with evidence of increased chromatin accessibility.

Common approaches include:

- MACS2.
- MACS3.
- Platform-specific peak-calling pipelines.

### 8.1 What is a peak?

A peak represents a genomic interval with enrichment of ATAC-seq fragments.

It may correspond to:

- Promoters.
- Enhancers.
- Other regulatory regions.
- Accessible regions with unknown functions.

### 8.2 Example MACS2 command

```bash
macs2 callpeak \
  -t sample.bam \
  -f BAMPE \
  -g hs \
  -n sample \
  --outdir ~/scATAC_project/04_peaks \
  -q 0.01
```

This is an illustrative paired-end bulk-style peak-calling command.

For single-cell ATAC-seq, use an appropriate cell-aware workflow, often based on aggregated or pseudo-bulk fragments from selected cells or samples.

Do not treat the example as a complete single-cell peak-calling pipeline.

### 8.3 Inspect the peak file

```bash
head sample_peaks.narrowPeak
```

A peak file contains genomic coordinates and associated peak-calling information.

### 8.4 Why peak sets matter

A consistent peak set is important when comparing multiple samples.

If each sample uses a different set of genomic intervals, direct comparison can become difficult.

A shared peak universe can be constructed by combining appropriate peaks and resolving overlapping genomic intervals.

The procedure should be documented.

---

## 9. Step 6: Construct the Peak-by-Cell Matrix

The peak-by-cell matrix records accessibility counts for each genomic region in each cell.

Example:

| Peak | Cell 1 | Cell 2 | Cell 3 |
|---|---:|---:|---:|
| Peak 1 | 2 | 0 | 4 |
| Peak 2 | 0 | 3 | 1 |
| Peak 3 | 1 | 2 | 0 |

Rows represent peaks.

Columns represent cells.

Values represent fragment counts or another defined accessibility measurement.

### 9.1 Why is this matrix important?

It forms the basis of downstream analyses such as:

- Normalisation.
- Dimensionality reduction.
- Clustering.
- Differential accessibility.
- Motif analysis.

### 9.2 Matrix requirements

Confirm:

- Peak coordinates are consistent.
- Cell barcodes are unique.
- Genome assembly is correct.
- Fragment files correspond to the correct samples.
- The matrix contains the expected number of cells and peaks.

---

## 10. Step 7: Create a Signac Object

Signac provides an ATAC assay for storing chromatin accessibility information within a Seurat object.

### 10.1 Load packages

```r
library(Seurat)
library(Signac)
library(GenomeInfoDb)
library(GenomicRanges)
library(ggplot2)
```

### 10.2 Create a chromatin assay

Assume the following objects have already been generated:

- `peak_matrix`: peak-by-cell count matrix.
- `fragment_path`: path to the fragment file.
- `peak_ranges`: genomic ranges for the peaks.

```r
chrom_assay <- CreateChromatinAssay(
  counts = peak_matrix,
  ranges = peak_ranges,
  fragments = fragment_path,
  genome = "hg38"
)
```

The genome setting must match the actual reference assembly.

### 10.3 Create a Seurat object

```r
seurat_obj <- CreateSeuratObject(
  counts = chrom_assay,
  assay = "peaks"
)
```

### 10.4 Add sample metadata

Metadata must be aligned with the cell barcodes.

Example:

```r
head(sample_metadata)
```

Check matching cell identifiers:

```r
all(
  colnames(seurat_obj) %in%
    rownames(sample_metadata)
)
```

Add metadata:

```r
seurat_obj <- AddMetaData(
  seurat_obj,
  metadata = sample_metadata
)
```

The metadata row names must match the cell identifiers in the Seurat object.

---

## 11. Step 8: Normalisation and Dimensionality Reduction

scATAC-seq data are sparse and high-dimensional.

Latent Semantic Indexing (LSI) is commonly used to reduce dimensionality.

### 11.1 Term Frequency-Inverse Document Frequency

TF-IDF is a transformation used before LSI.

It accounts for:

- Frequency of accessibility within a cell.
- Frequency of accessibility across cells.

Signac provides:

```r
seurat_obj <- RunTFIDF(seurat_obj)
```

### 11.2 Identify informative features

```r
seurat_obj <- FindTopFeatures(
  seurat_obj,
  min.cutoff = "q0"
)
```

### 11.3 Run SVD

```r
seurat_obj <- RunSVD(
  seurat_obj
)
```

LSI components capture patterns of chromatin accessibility.

### 11.4 Examine the LSI results

```r
DepthCor(seurat_obj)
```

This helps assess the relationship between LSI components and sequencing depth.

### 11.5 Choose dimensions

Inspect the LSI results and determine which dimensions are appropriate for downstream analysis.

Do not automatically include every component.

The first LSI component can sometimes correlate strongly with sequencing depth.

---

## 12. Step 9: Clustering and UMAP

After dimensionality reduction, cells can be grouped according to their accessibility profiles.

### 12.1 Construct a neighbour graph

```r
seurat_obj <- FindNeighbors(
  seurat_obj,
  reduction = "lsi",
  dims = 2:30
)
```

The selected dimensions are illustrative.

Adjust them after inspecting the LSI results.

### 12.2 Perform clustering

```r
seurat_obj <- FindClusters(
  seurat_obj,
  resolution = 0.5
)
```

### 12.3 Generate UMAP

```r
seurat_obj <- RunUMAP(
  seurat_obj,
  reduction = "lsi",
  dims = 2:30
)
```

### 12.4 Visualise clusters

```r
DimPlot(
  seurat_obj,
  reduction = "umap",
  label = TRUE
)
```

### 12.5 Interpret clusters carefully

Clusters represent groups of cells with similar accessibility patterns under the selected analytical settings.

They do not automatically represent distinct biological cell types.

Cell identity requires annotation and biological validation.

---

## 13. Step 10: Cell-Type Annotation

Cell clusters can be annotated using several types of evidence.

### Common evidence sources

- Known regulatory regions.
- Promoter accessibility.
- Motif-associated accessibility.
- Gene activity scores.
- Integrated scRNA-seq information.
- Published reference datasets.
- Experimental markers.

### 13.1 Add cell-type labels

After interpreting clusters:

```r
seurat_obj$cell_type <- "Unknown"
```

This is only an initial template.

Replace the values with justified cell-type annotations.

### 13.2 Visualise cell types

```r
DimPlot(
  seurat_obj,
  group.by = "cell_type",
  label = TRUE
)
```

### 13.3 Annotation principles

- Use multiple supporting markers.
- Avoid assigning cell identity based on one feature.
- Keep uncertain populations labelled as unresolved.
- Distinguish cell states from cell types.
- Document the evidence supporting each annotation.

---

## 14. Step 11: Differential Accessibility

Differential accessibility identifies genomic regions that differ between groups.

Possible comparisons include:

- Two cell types.
- Control versus treatment.
- Early versus late developmental stages.
- Disease versus healthy samples.

### 14.1 Set the assay

```r
DefaultAssay(seurat_obj) <- "peaks"
```

### 14.2 Set the identities

```r
Idents(seurat_obj) <- "cell_type"
```

### 14.3 Perform an exploratory comparison

```r
da_results <- FindMarkers(
  seurat_obj,
  ident.1 = "CellType_A",
  ident.2 = "CellType_B",
  assay = "peaks",
  test.use = "LR",
  latent.vars = "nCount_peaks"
)
```

### 14.4 Inspect the results

```r
head(da_results)
```

### 14.5 Important statistical considerations

Cell-level comparisons can be useful for exploratory identification of candidate differential peaks.

However, cells from the same biological sample are not independent biological replicates.

For condition-level inference:

1. Aggregate fragment counts by biological sample.
2. Use a consistent peak set.
3. Preserve the biological replicate structure.
4. Fit an appropriate count-based statistical model.
5. Account for paired designs and relevant covariates.

Methods such as edgeR or DESeq2 can be used with appropriately constructed sample-level count matrices.

A comparison with very few biological replicates has limited statistical power.

---

## 15. Step 12: Motif Analysis

Motif analysis identifies transcription factor recognition sequences in accessible genomic regions.

### 15.1 Add motif information

A motif database such as JASPAR can provide transcription factor position weight matrices.

Signac provides functions to add motif information to a chromatin assay.

The exact preparation depends on the selected genome and motif database.

### 15.2 Perform motif enrichment

```r
motif_results <- FindMotifs(
  object = seurat_obj,
  features = significant_peaks
)
```

This example assumes that:

- `significant_peaks` contains valid peak identifiers.
- Motif information has already been added to the assay.

### 15.3 Inspect the results

```r
head(motif_results)
```

### 15.4 Interpretation

Motif enrichment identifies motifs overrepresented in a selected peak set compared with a background set.

It suggests potential transcription factors involved in regulating the selected regions.

It does not prove direct transcription factor binding.

---

## 16. Step 13: Transcription Factor-Associated Accessibility With chromVAR

chromVAR measures variability in motif-associated accessibility across cells.

### 16.1 Run chromVAR

For human GRCh38 data, an example is:

```r
library(chromVAR)
library(BSgenome.Hsapiens.UCSC.hg38)

seurat_obj <- RunChromVAR(
  object = seurat_obj,
  genome = BSgenome.Hsapiens.UCSC.hg38
)
```

Use the corresponding reference genome for the organism being studied.

### 16.2 Inspect the assay

```r
Assays(seurat_obj)
```

### 16.3 Visualise a motif feature

```r
FeaturePlot(
  seurat_obj,
  features = "MOTIF_ID"
)
```

Replace `MOTIF_ID` with an actual motif feature in the chromVAR assay.

### 16.4 Interpretation

chromVAR deviation scores indicate relative motif-associated accessibility patterns.

They are not direct measurements of transcription factor abundance, binding or biochemical activity.

---

## 17. Step 14: Peak-to-Gene Linking

Peak-to-gene linking identifies candidate relationships between accessible regions and gene expression.

Signac provides:

```r
LinkPeaks()
```

### 17.1 Example

```r
seurat_obj <- LinkPeaks(
  object = seurat_obj,
  peak.assay = "peaks",
  expression.assay = "RNA",
  distance = 500000
)
```

This requires RNA expression information in the object.

### 17.2 Retrieve the links

```r
peak_gene_links <- Links(
  seurat_obj[["peaks"]]
)
```

### 17.3 Inspect the links

```r
head(mcols(peak_gene_links))
```

### 17.4 Interpretation

Candidate peak-to-gene links can help identify potential regulatory relationships.

Important considerations:

- Correlation does not establish causation.
- Nearby genes are not necessarily the target genes.
- Cell identity can influence accessibility-expression correlations.
- The distance parameter affects which candidate relationships are considered.

---

## 18. Step 15: Integrating scATAC-seq and scRNA-seq

scRNA-seq measures gene expression, while scATAC-seq measures chromatin accessibility.

Their integration provides complementary information.

### 18.1 Integration questions

Researchers may investigate:

- Which cell populations share similar identities?
- Which accessible regions are associated with expressed genes?
- Which candidate transcription factors are associated with cell-specific programmes?
- Which regulatory changes accompany differentiation?

### 18.2 Multiome data

When both assays are measured in the same cell, the data provide paired accessibility and expression information.

This supports more direct cell-level comparisons.

### 18.3 Separate datasets

When scATAC-seq and scRNA-seq are generated separately, integration may use:

- Shared cell-type annotations.
- Reference-based label transfer.
- Gene activity estimates.
- Cross-modality integration methods.

The resulting correspondence is indirect and should be interpreted cautiously.

### 18.4 Important distinction

Gene activity estimates are not equivalent to RNA expression.

Use direct RNA measurements when the question concerns transcript abundance.

---

## 19. Step 16: Interpret the Results Biologically

The purpose of the workflow is to answer a biological question.

For example:

**Research question:** Which regulatory changes accompany differentiation between two developmental cell populations?

Possible observations:

| Observation | Potential interpretation |
|---|---|
| Differentially accessible peaks | Different chromatin accessibility patterns |
| Enriched transcription factor motifs | Candidate regulatory factors |
| Higher chromVAR deviation | Increased motif-associated accessibility |
| Candidate peak-to-gene links | Potential regulatory relationships |
| Increased expression of associated genes | Transcriptional changes |
| Changes in cell proportions | Altered cellular composition |

### 19.1 Build a biological interpretation

A useful interpretation should connect:

1. The experimental question.
2. The cell population being studied.
3. The accessible genomic regions.
4. The candidate transcription factors.
5. The associated genes.
6. The observed gene-expression patterns.
7. The biological process being investigated.

### 19.2 Avoid overinterpretation

Do not conclude that:

- Every accessible peak is an enhancer.
- Every motif represents active transcription factor binding.
- Every peak-to-gene link is causal.
- Gene activity scores are direct RNA measurements.
- A computational cluster is automatically a distinct cell type.

Computational results should be interpreted as evidence supporting or generating biological hypotheses.

---

## 20. Step 17: Experimental Validation

Important computational findings should be validated using independent methods where possible.

| Method | Purpose |
|---|---|
| ChIP-seq | Investigate protein-DNA binding |
| CUT&RUN | Map protein-associated genomic regions |
| CUT&Tag | Identify protein-associated chromatin regions |
| Reporter assay | Test regulatory sequence activity |
| CRISPRi | Investigate the function of candidate regulatory regions |
| CRISPR deletion | Examine the effect of removing a candidate region |
| qRT-PCR | Validate selected gene-expression changes |
| RNA-seq | Measure transcriptomic changes |

For example, if an accessible region is predicted to regulate a developmental gene, CRISPRi can be used to investigate whether suppressing that region changes the gene's expression.

The experimental method should match the biological hypothesis.

---

## 21. Common Workflow Problems

### Problem 1: Fragment files cannot be loaded

Check:

- File path.
- Compression format.
- Index file.
- Genome assembly.
- Barcode consistency.

### Problem 2: Too few cells remain after QC

Check:

- Cell-calling criteria.
- Fragment distributions.
- TSS enrichment.
- Sequencing depth.
- Whether thresholds are too strict.

### Problem 3: Clusters are dominated by sequencing depth

Check:

- LSI dimensions.
- Depth correlation.
- Fragment count distributions.
- Sample-specific technical effects.

### Problem 4: Different samples have different peak sets

Use an appropriate shared peak universe for comparisons.

Confirm that all samples use the same genome assembly.

### Problem 5: Motif results are difficult to interpret

Check:

- Motif database.
- Genome compatibility.
- Background peak selection.
- Motif redundancy.
- Cell-type specificity.

### Problem 6: Peak-to-gene links are not biologically convincing

Check:

- Cell composition.
- Gene expression measurements.
- Peak coordinates.
- Correlation strength.
- Distance settings.
- Independent evidence.

### Problem 7: Condition comparisons lack biological replication

Do not substitute large cell numbers for independent biological samples.

Consider whether the experiment supports the intended statistical inference.

---

## 22. Choosing the Appropriate Analysis Method

| Biological question | Recommended analysis |
|---|---|
| Which regions are accessible? | Peak calling |
| Which cells have similar accessibility? | LSI and clustering |
| Which regions differ between cell types? | Differential accessibility |
| Which motifs occur in accessible regions? | Motif enrichment |
| Which motifs show variable accessibility? | chromVAR |
| Which genes may be associated with peaks? | Peak-to-gene linking |
| Which genes have accessibility around their loci? | Gene activity scoring |
| How does accessibility relate to expression? | scATAC-seq and scRNA-seq integration |
| Which regulatory regions are functional? | Experimental validation |

The method should be selected according to the research question rather than simply applying every available tool.

---

## 23. Reproducibility and Project Organisation

A structured project directory makes the analysis easier to reproduce.

Example:

```text
scATAC_project/
|
|-- 01_raw_data/
|-- 02_fastqc/
|-- 03_alignment/
|-- 04_fragments/
|-- 05_cell_qc/
|-- 06_peak_calling/
|-- 07_peak_matrix/
|-- 08_signac_analysis/
|-- 09_differential_accessibility/
|-- 10_motif_analysis/
|-- 11_peak_to_gene_links/
|-- 12_integration/
|-- 13_figures/
|-- 14_results/
|-- 15_scripts/
|-- 16_reports/
```

### 23.1 Save R objects

```r
saveRDS(
  seurat_obj,
  file = "seurat_scATAC_processed.rds"
)
```

### 23.2 Load the saved object

```r
seurat_obj <- readRDS(
  "seurat_scATAC_processed.rds"
)
```

### 23.3 Record software versions

```r
sessionInfo()
```

### 23.4 Record important parameters

Document:

- Reference genome.
- Genome annotation.
- Peak-calling settings.
- QC thresholds.
- Normalisation method.
- LSI dimensions.
- Clustering resolution.
- Differential accessibility model.
- Motif database.
- Peak-to-gene linking settings.
- Software versions.

### 23.5 Use reproducible scripts

Keep separate scripts for:

```text
01_quality_control.R
02_peak_matrix_and_object.R
03_dimensionality_reduction.R
04_clustering_and_annotation.R
05_differential_accessibility.R
06_motif_analysis.R
07_peak_to_gene_linking.R
08_integration_and_visualisation.R
```

This makes it easier to identify errors and rerun individual analysis stages.

---

## 24. Final scATAC-seq Quality Checklist

### Experimental design

- [ ] Biological question defined.
- [ ] Experimental conditions recorded.
- [ ] Biological replicates identified.
- [ ] Genome assembly confirmed.

### Sequencing and processing

- [ ] FASTQ quality checked.
- [ ] Reads aligned.
- [ ] Alignment statistics reviewed.
- [ ] Fragment files generated.
- [ ] Fragment indexes available.

### Cell quality control

- [ ] Cell calling completed.
- [ ] Fragment counts inspected.
- [ ] TSS enrichment evaluated.
- [ ] Nucleosome signal evaluated.
- [ ] FRiP assessed.
- [ ] Filtering criteria documented.

### Chromatin accessibility

- [ ] Peaks identified.
- [ ] Peak set reviewed.
- [ ] Peak-by-cell matrix generated.
- [ ] Genomic coordinates checked.

### Single-cell analysis

- [ ] TF-IDF performed.
- [ ] LSI performed.
- [ ] Depth correlation inspected.
- [ ] Clustering performed.
- [ ] UMAP visualisation generated.
- [ ] Cell populations annotated.

### Regulatory analysis

- [ ] Differential accessibility analysed.
- [ ] Motif analysis completed.
- [ ] chromVAR analysis completed where appropriate.
- [ ] Peak-to-gene linking performed where suitable.
- [ ] Gene activity scores interpreted appropriately.

### Integration and interpretation

- [ ] scRNA-seq integration strategy documented.
- [ ] Cell composition considered.
- [ ] Biological replicates preserved.
- [ ] Candidate regulatory relationships identified.
- [ ] Limitations documented.
- [ ] Important findings considered for validation.

### Reproducibility

- [ ] Scripts saved.
- [ ] Software versions recorded.
- [ ] Parameters documented.
- [ ] Figures saved.
- [ ] Final analysis object saved.
- [ ] Results organised.

---

## 25. Key Takeaways

1. scATAC-seq measures chromatin accessibility at single-cell resolution.
2. Quality control is essential before downstream analysis.
3. Peak calling identifies accessible genomic regions.
4. The peak-by-cell matrix supports downstream computational analysis.
5. TF-IDF and LSI are commonly used for scATAC-seq dimensionality reduction.
6. Clustering identifies groups of cells with similar accessibility profiles.
7. Differential accessibility identifies genomic regions that differ between groups.
8. Motif analysis identifies candidate transcription factor recognition sequences.
9. chromVAR measures motif-associated accessibility variation.
10. Peak-to-gene linking identifies candidate regulatory relationships.
11. Gene activity scores estimate accessibility-associated gene activity rather than directly measuring RNA.
12. scRNA-seq integration provides complementary expression information.
13. Sample-level replication is essential for reliable condition-level inference.
14. Computational predictions require cautious interpretation and, where appropriate, experimental validation.
15. Reproducible scripts, metadata and documented parameters are essential for reliable research.

---

## 26. References and Documentation

1. Signac Documentation: https://stuartlab.org/signac/
2. Seurat Documentation: https://satijalab.org/seurat/
3. chromVAR Documentation: https://greenleaflab.github.io/chromVAR/
4. MACS2 Documentation: https://github.com/macs3-project/MACS
5. Bowtie2 Documentation: https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml
6. SAMtools Documentation: https://www.htslib.org/doc/samtools.html
7. JASPAR Database: https://jaspar.genereg.net/
8. ENCODE Project: https://www.encodeproject.org/
9. Bioconductor: https://www.bioconductor.org/
10. Stuart T et al. (2021). Single-cell chromatin state analysis with Signac. *Nature Methods*.
11. Schep AN et al. (2017). chromVAR: Inferring transcription-factor-associated accessibility from single-cell epigenomic data. *Nature Methods*.
12. Buenrostro JD et al. (2015). Single-cell chromatin accessibility reveals principles of regulatory variation. *Nature*.
