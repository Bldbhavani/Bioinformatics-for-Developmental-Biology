
# 01. Introduction to Single-Cell Genomics

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain what single-cell genomics is.
- Understand why researchers analyse individual cells rather than only bulk tissue.
- Distinguish between bulk sequencing and single-cell sequencing.
- Explain cellular heterogeneity and why it matters.
- Understand the basic principle of single-cell RNA sequencing (scRNA-seq).
- Describe cell barcodes and unique molecular identifiers (UMIs).
- Understand the general workflow of a single-cell RNA-seq experiment.
- Identify the main types of data generated during single-cell analysis.
- Recognise the applications and limitations of single-cell genomics.

---

## 2. What is single-cell genomics?

Single-cell genomics is the study of biological information at the level of individual cells.

Traditional sequencing experiments often analyse a large collection of cells together. This produces an average measurement across the entire sample.

However, tissues are made up of different cell types and cell states. Even cells belonging to the same cell type may behave differently.

Single-cell technologies allow researchers to examine individual cells separately and investigate differences between them.

Depending on the technology, researchers can study:

- Gene expression (RNA).
- Chromatin accessibility.
- DNA methylation.
- Genetic variation.
- Protein expression.
- Multiple molecular features simultaneously.

### Why is this important?

Consider a tissue containing 1,000 cells:

- 500 cells may belong to one cell type.
- 300 cells may belong to another cell type.
- 150 cells may be actively dividing.
- 50 cells may represent a rare cell population.

If all 1,000 cells are analysed together, the result represents an average across the sample.

Single-cell analysis can help identify the different populations and reveal molecular differences between individual cells.

---

## 3. What is cellular heterogeneity?

Cellular heterogeneity refers to differences between cells within the same tissue, organ or biological sample.

These differences may involve:

- Cell identity.
- Gene expression.
- Developmental stage.
- Cell-cycle status.
- Metabolic activity.
- Differentiation state.
- Response to environmental signals.
- Disease-associated changes.

### Example: Cellular heterogeneity in a developing embryo

During embryonic development, cells progressively acquire different identities.

Some cells may become part of the ectoderm, while others contribute to mesoderm or endoderm.

Even within one developing tissue, cells may differ in their expression of developmental genes.

Single-cell RNA sequencing can help identify these molecular differences and investigate how cell populations change during development.

### Example: Tumour heterogeneity

A tumour does not necessarily contain one uniform population of cancer cells.

Different tumour cells may:

- Express different genes.
- Have different proliferation rates.
- Respond differently to treatment.
- Show different levels of differentiation.
- Interact differently with surrounding immune and stromal cells.

Single-cell analysis can help identify these distinct populations.

---

## 4. Bulk sequencing versus single-cell sequencing

### 4.1 Bulk RNA sequencing

Bulk RNA sequencing measures RNA from a collection of cells together.

The RNA is extracted from the sample, converted into a sequencing library and analysed.

The resulting expression values represent an average across the cells contributing to the sample.

For example, if a tissue contains several cell types, the expression measurement for a gene reflects the combined contribution of those cells.

### 4.2 Single-cell RNA sequencing

Single-cell RNA sequencing (scRNA-seq) measures gene expression separately for individual cells.

Each cell is assigned a barcode during library preparation. This allows sequencing reads to be associated with their cell of origin.

The resulting data can be used to investigate:

- Different cell populations.
- Rare cell types.
- Cellular states.
- Developmental transitions.
- Cell-type-specific gene expression.
- Changes in cell populations between conditions.

### 4.3 Main differences

| Feature | Bulk RNA-seq | Single-cell RNA-seq |
|---|---|---|
| Starting material | Collection of cells or tissue | Individual cells or nuclei |
| Measurement | Average expression across the sample | Expression associated with individual cells |
| Cellular heterogeneity | Usually not directly resolved | Can be investigated |
| Rare populations | May be masked | Can potentially be identified |
| Data structure | Gene-by-sample matrix | Gene-by-cell matrix |
| Data size | Usually smaller | Usually much larger |
| Cost and complexity | Generally lower | Generally higher |
| Main analysis | Differential gene expression | Cell populations, cell states and gene expression |

**Important:** Single-cell RNA-seq does not automatically identify every cell type or detect every transcript. The results depend on sample preparation, sequencing depth, assay sensitivity and analysis quality.

---

## 5. What is single-cell RNA sequencing?

Single-cell RNA sequencing is a technique used to measure gene expression in individual cells.

It is commonly abbreviated as:

`scRNA-seq`

The basic principle is:

1. Obtain a biological sample.
2. Separate individual cells or nuclei.
3. Capture RNA from each cell.
4. Convert RNA into complementary DNA (cDNA).
5. Attach cell-specific barcodes and molecular identifiers.
6. Prepare sequencing libraries.
7. Perform high-throughput sequencing.
8. Process sequencing reads.
9. Generate a gene-expression matrix.
10. Analyse the data computationally.

### Why is RNA measured?

RNA provides information about which genes are being transcribed in a cell.

By measuring RNA abundance, researchers can investigate the transcriptional activity of individual cells.

However, RNA abundance is not always equivalent to protein abundance or biological activity.

---

## 6. Important concepts in single-cell RNA-seq

### 6.1 Cell barcode

A cell barcode is a short nucleotide sequence used to identify the cell from which a captured RNA molecule originated.

During library preparation, RNA molecules from a particular cell receive the same cell barcode.

This allows sequencing reads to be grouped according to their cell of origin.

For example:

| Sequencing read | Cell barcode |
|---|---|
| Read 1 | Cell_A |
| Read 2 | Cell_A |
| Read 3 | Cell_B |
| Read 4 | Cell_C |
| Read 5 | Cell_B |

After sequencing, reads carrying the same barcode can be assigned to the corresponding cell.

### 6.2 Unique molecular identifier (UMI)

A unique molecular identifier, or UMI, is a short nucleotide sequence attached to an individual captured RNA-derived molecule.

UMIs help distinguish original molecules from multiple sequencing reads generated from the same molecule.

Why is this useful?

During library preparation and amplification, the same original cDNA molecule may be copied many times.

Without molecular identifiers, these amplified copies could be mistaken for separate original molecules.

UMIs help reduce this amplification-related counting bias.

**Important distinction:**

- Cell barcode identifies the cell.
- UMI identifies an original captured molecule within that cell.

### 6.3 Gene-expression matrix

A gene-expression matrix records the number of detected RNA molecules or reads associated with each gene in each cell.

In a typical UMI-based dataset:

- Rows represent genes.
- Columns represent cells.
- Values represent UMI counts.

Example:

| Gene | Cell_1 | Cell_2 | Cell_3 |
|---|---:|---:|---:|
| GAPDH | 5 | 3 | 8 |
| ACTB | 7 | 6 | 4 |
| SOX2 | 10 | 0 | 2 |
| POU5F1 | 8 | 1 | 0 |

Interpretation:

- SOX2 has 10 detected UMIs in Cell_1.
- SOX2 has no detected UMIs in Cell_2.
- POU5F1 has no detected UMIs in Cell_3.

A zero count does not always mean that a gene is biologically inactive. The transcript may simply not have been captured or detected.

### 6.4 Sparse matrix

Single-cell expression matrices are usually sparse.

This means that a large proportion of the entries are zero.

Reasons include:

- Many genes are not expressed in a particular cell.
- Some transcripts are present at low abundance.
- RNA capture is incomplete.
- Sequencing depth is limited.

Sparse matrices are useful because they allow large datasets to be stored and processed more efficiently.

---

## 7. General workflow of single-cell RNA-seq

A typical scRNA-seq experiment involves both laboratory and computational stages.

### Stage 1: Sample preparation

A biological sample is collected from a tissue, organ, culture or experimental model.

The sample is processed to obtain individual cells or nuclei.

Important considerations include:

- Tissue type.
- Sample quality.
- Cell viability.
- Tissue dissociation conditions.
- Time between collection and processing.
- Potential changes in gene expression during sample preparation.

### Stage 2: Cell or nucleus isolation

Individual cells or nuclei are separated using an appropriate method.

Common approaches include:

- Droplet-based microfluidics.
- Plate-based cell capture.
- Fluorescence-activated cell sorting (FACS).

The selected method depends on the biological sample and experimental objective.

### Stage 3: RNA capture and barcode assignment

RNA molecules are captured and associated with cell barcodes.

In many droplet-based systems, each droplet contains:

- A cell or nucleus.
- A barcode-bearing bead.
- Reagents required for RNA capture and reverse transcription.

The barcode allows molecules from the same cell to be identified later.

### Stage 4: Reverse transcription

RNA is converted into complementary DNA (cDNA) using reverse transcriptase.

The cDNA contains the barcode information needed to associate the molecule with its cell of origin.

### Stage 5: Library preparation

The cDNA is amplified and prepared for sequencing.

Sequencing adapters and other required library components are added.

### Stage 6: Sequencing

The prepared library is sequenced using a high-throughput sequencing platform.

The sequencing output contains reads that can be processed to identify:

- Cell barcodes.
- UMIs.
- Gene or transcript sequences.

### Stage 7: Computational processing

Sequencing reads are processed to generate a gene-expression matrix.

Typical steps include:

1. Read processing.
2. Barcode identification.
3. UMI processing.
4. Alignment or transcript assignment.
5. Gene counting.
6. Cell barcode filtering.
7. Generation of a count matrix.

### Stage 8: Downstream analysis

The expression matrix is analysed to investigate cell populations and biological differences.

Common downstream analyses include:

- Quality control.
- Normalisation.
- Highly variable gene identification.
- Dimensionality reduction.
- Cell clustering.
- Cell-type annotation.
- Differential gene expression.
- Trajectory analysis.
- Cell–cell communication analysis.

These downstream methods will be covered in later chapters and folders.

---

## 8. Common single-cell technologies

Several technologies are available for single-cell RNA sequencing.

### 8.1 Droplet-based methods

Droplet-based methods isolate cells in small droplets.

Each droplet is associated with a barcode-bearing bead that helps label the captured RNA molecules.

Advantages:

- Can process large numbers of cells.
- Suitable for profiling complex tissues.
- Commonly used for large-scale scRNA-seq experiments.

Limitations:

- May have lower transcript coverage per cell than some plate-based methods.
- Requires careful control of cell concentration and sample quality.
- Doublets may occur when more than one cell is captured in a droplet.

### 8.2 Plate-based methods

In plate-based methods, individual cells are deposited into separate wells.

RNA is processed separately for each well.

Advantages:

- Can provide deeper transcript coverage.
- Useful when studying selected individual cells.
- Can be suitable for specialised experimental designs.

Limitations:

- Usually more labour-intensive.
- May process fewer cells.
- Can have higher experimental costs per cell.

### 8.3 Single-cell versus single-nucleus RNA sequencing

Single-cell RNA sequencing generally uses intact cells.

Single-nucleus RNA sequencing (snRNA-seq) analyses isolated nuclei instead.

| Feature | scRNA-seq | snRNA-seq |
|---|---|---|
| Starting material | Whole cells | Isolated nuclei |
| RNA source | Mainly cellular RNA, including cytoplasmic RNA | Nuclear RNA |
| Sample preparation | Requires cells that can be isolated | Can be useful for difficult-to-dissociate tissues |
| Intronic reads | Usually less prominent | Often more prominent |
| Application | Many cell types and tissues | Frozen or difficult-to-dissociate tissues |

The choice depends on tissue characteristics, sample preservation and the biological question.

---

## 9. Applications of single-cell genomics

Single-cell genomics has applications across many areas of biological and biomedical research.

### 9.1 Developmental biology

Researchers can investigate how cells change their gene-expression profiles during development.

Applications include:

- Identifying early developmental cell populations.
- Studying lineage specification.
- Investigating cell differentiation.
- Exploring developmental transitions.
- Identifying rare progenitor populations.

### 9.2 Reproductive biology

Single-cell approaches can help investigate:

- Cell populations in reproductive tissues.
- Molecular changes during early embryonic development.
- Maternal and embryonic cellular responses.
- Endometrial cell populations.
- Cellular changes associated with implantation.
- Differences between developmental stages.

### 9.3 Cancer research

Single-cell analysis can help identify:

- Different tumour-cell populations.
- Tumour-associated immune cells.
- Treatment-resistant cell states.
- Cellular diversity within tumours.
- Changes in cell populations during disease progression.

### 9.4 Immunology

Researchers can investigate:

- Immune-cell populations.
- Immune-cell activation.
- T-cell and B-cell states.
- Responses to infection.
- Changes in immune populations after treatment.

### 9.5 Neuroscience

Single-cell analysis can help identify:

- Neuronal subtypes.
- Glial-cell populations.
- Developmental changes in the nervous system.
- Cell-type-specific gene-expression patterns.

---

## 10. Advantages of single-cell genomics

Important advantages include:

1. **Cellular resolution:** Provides information about individual cells rather than only an average across a tissue.
2. **Cell population identification:** Helps identify different cell populations within complex samples.
3. **Rare cell detection:** Can reveal populations that may be masked in bulk measurements.
4. **Cell-state analysis:** Helps investigate differences in activation, differentiation and developmental state.
5. **Developmental studies:** Allows researchers to examine molecular changes across developmental stages.
6. **Disease research:** Helps identify cell populations and molecular states associated with disease.
7. **Discovery:** Can reveal previously unrecognised cellular populations or expression patterns.

---

## 11. Limitations of single-cell genomics

Despite its advantages, single-cell analysis has important limitations.

### 11.1 Dropout events

Dropout occurs when an RNA molecule that is present in a cell is not detected in the sequencing data.

This can happen because RNA capture and sequencing are not perfectly efficient.

Consequently, a zero count does not necessarily indicate that a gene is not expressed.

### 11.2 Doublets

A doublet occurs when two cells are captured and processed together but are interpreted as one cell.

This can produce an expression profile containing genes from two different cell types.

Doublets can affect clustering and cell-type annotation.

### 11.3 Dissociation-related changes

Tissue dissociation can affect cellular gene expression.

For example, stress-response genes may become activated during sample processing.

Researchers should consider these effects when interpreting results.

### 11.4 High data complexity

Single-cell experiments can generate thousands to hundreds of thousands of cell profiles.

These datasets require computational resources and appropriate statistical methods.

### 11.5 Batch effects

Differences between experimental batches can introduce technical variation.

For example, samples processed on different days may show differences unrelated to the biological condition.

### 11.6 Limited transcript detection

Not every RNA molecule in a cell is captured and sequenced.

Low-abundance transcripts may be missed, and sequencing depth influences the number of detected genes.

### 11.7 Cost and experimental requirements

Single-cell experiments may require specialised equipment, reagents, sequencing and computational resources.

The experimental design should be selected according to the biological question and available resources.

---

## 12. Important terms to remember

| Term | Meaning |
|---|---|
| scRNA-seq | Single-cell RNA sequencing |
| snRNA-seq | Single-nucleus RNA sequencing |
| Cell barcode | Sequence used to identify the cell of origin |
| UMI | Unique molecular identifier used to identify captured molecules |
| cDNA | Complementary DNA produced from RNA |
| Expression matrix | Table containing gene-expression counts across cells |
| Cell heterogeneity | Differences between cells in a sample |
| Dropout | Failure to detect a molecule that may be present |
| Doublet | Two cells captured or processed together |
| Batch effect | Technical variation associated with experimental batches |
| Cell population | Group of cells sharing molecular or biological characteristics |
| Cell state | Functional or biological condition of a cell |

---

## 13. Summary of the single-cell RNA-seq workflow

```text
Biological sample
        |
        v
Tissue dissociation
        |
        v
Individual cell or nucleus isolation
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
cDNA amplification
        |
        v
Sequencing library preparation
        |
        v
High-throughput sequencing
        |
        v
Read processing
        |
        v
Barcode and UMI processing
        |
        v
Gene-expression matrix
        |
        v
Quality control
        |
        v
Downstream single-cell analysis
```

---

## 14. Key points to remember

- Single-cell genomics investigates biological information at the level of individual cells.
- Bulk RNA-seq measures average expression across a collection of cells.
- scRNA-seq helps investigate gene-expression differences between individual cells.
- A cell barcode identifies the cell of origin.
- A UMI helps identify an original captured RNA-derived molecule.
- Single-cell expression matrices are generally sparse.
- Dropout and doublets are important technical considerations.
- Single-cell analysis is useful in developmental biology, cancer research, immunology and reproductive biology.
- Experimental design and sample preparation strongly influence data quality.

---

## 15. Self-assessment questions

### Questions

1. What is single-cell genomics?
2. What is the main difference between bulk RNA-seq and scRNA-seq?
3. What is cellular heterogeneity?
4. What is the purpose of a cell barcode?
5. What is the purpose of a UMI?
6. Why are single-cell expression matrices usually sparse?
7. What is a dropout event?
8. What is a doublet?
9. What is the difference between scRNA-seq and snRNA-seq?
10. Name three applications of single-cell genomics.

### Answers

1. Single-cell genomics studies molecular information from individual cells.
2. Bulk RNA-seq measures expression across a collection of cells, whereas scRNA-seq provides expression measurements associated with individual cells.
3. Cellular heterogeneity refers to differences between cells within the same sample or tissue.
4. A cell barcode identifies the cell from which an RNA-derived molecule originated.
5. A UMI helps identify an original captured molecule and reduce counting bias caused by amplification.
6. Many genes are not detected in every cell because of biological differences and incomplete RNA capture.
7. Dropout is the failure to detect a molecule that may actually be present.
8. A doublet occurs when two cells are captured or processed together as one.
9. scRNA-seq analyses whole cells, whereas snRNA-seq analyses isolated nuclei.
10. Developmental biology, cancer research, immunology, neuroscience and reproductive biology are examples.

---

## 16. References and further reading

1. Hwang B, Lee JH, Bang D. (2018). Single-cell RNA sequencing technologies and bioinformatics pipelines. *Experimental & Molecular Medicine*.  
   https://doi.org/10.1038/s12276-018-0071-8

2. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.  
   https://doi.org/10.15252/msb.20188746

3. Svensson V, Vento-Tormo R, Teichmann SA. (2018). Exponential scaling of single-cell RNA-seq in the past decade. *Nature Protocols*.  
   https://doi.org/10.1038/s41596-018-0103-9

4. 10x Genomics — Single Cell Gene Expression documentation.  
   https://www.10xgenomics.com/support

5. Seurat — Guided Clustering Tutorial.  
   https://satijalab.org/seurat/articles/pbmc3k_tutorial
