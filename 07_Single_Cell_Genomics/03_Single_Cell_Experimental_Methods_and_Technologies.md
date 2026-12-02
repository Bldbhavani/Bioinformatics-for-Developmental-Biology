
# 03. Single-Cell Experimental Methods and Technologies

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why individual cells must be isolated or identified before single-cell analysis.
- Understand the major methods used to capture individual cells.
- Describe droplet-based, plate-based and microwell-based technologies.
- Understand the basic principles of 10x Genomics Chromium.
- Explain how cell barcodes and UMIs are introduced during library preparation.
- Distinguish between whole-cell and single-nucleus RNA sequencing.
- Understand the differences between 3' and 5' gene-expression assays.
- Identify important experimental considerations when selecting a single-cell technology.
- Recognise common technical problems that affect single-cell data quality.

---

## 2. Introduction

Single-cell RNA sequencing measures gene expression associated with individual cells.

However, a tissue contains many cells mixed together. Before sequencing, the experimental method must separate or identify individual cells so that RNA molecules can be assigned to their cell of origin.

Different technologies use different approaches to achieve this.

Common approaches include:

1. Droplet-based cell capture.
2. Plate-based cell capture.
3. Microwell-based cell capture.
4. Fluorescence-activated cell sorting (FACS).
5. Single-nucleus isolation.

The choice of technology depends on:

- Number of cells required.
- Tissue type.
- Cell viability.
- RNA capture efficiency.
- Desired transcript coverage.
- Experimental cost.
- Research objective.

---

## 3. Sample preparation before single-cell sequencing

Sample preparation is one of the most important stages of a single-cell experiment.

Poor sample preparation can affect the quality of the final sequencing data.

### 3.1 Biological sample collection

Samples may come from:

- Cultured cells.
- Animal tissues.
- Human biopsy samples.
- Organoids.
- Embryonic tissues.
- Tumour samples.
- Frozen tissue specimens.

The sample must be collected and processed using a protocol appropriate for the tissue and experimental objective.

### 3.2 Tissue dissociation

Solid tissues generally need to be converted into a suspension of individual cells.

This process is called tissue dissociation.

Two major approaches are used.

**Mechanical dissociation**

Mechanical methods physically break down tissue into smaller pieces and release cells.

Examples include:

- Gentle pipetting.
- Tissue chopping.
- Mechanical homogenisation.
- Tissue dissociation instruments.

**Enzymatic dissociation**

Enzymes help break down the extracellular matrix and cell-to-cell connections.

Common enzymes include:

- Collagenase.
- Trypsin.
- Dispase.
- Papain.

The enzyme selected depends on the tissue and the experimental protocol.

### 3.3 Why is dissociation important?

The objective is to obtain a suspension containing individual cells.

However, excessive or prolonged dissociation can:

- Damage cell membranes.
- Reduce cell viability.
- Alter gene expression.
- Cause cellular stress responses.
- Select against fragile cell populations.

Therefore, dissociation conditions must be optimised.

### 3.4 Cell viability assessment

Cell viability refers to the proportion of cells that remain alive and intact after sample preparation.

Viability can be assessed using suitable dyes or automated cell counters.

A high proportion of damaged or dead cells can affect the quality of single-cell data.

Dead cells may release RNA into the suspension, contributing to background RNA contamination known as ambient RNA.

### 3.5 Cell filtering

Cell suspensions may be passed through filters to remove:

- Large tissue fragments.
- Cell aggregates.
- Undissociated material.

This helps reduce clogging and improves sample quality during cell capture.

---

## 4. Major single-cell capture technologies

### 4.1 Droplet-based technology

Droplet-based systems isolate cells inside small droplets.

Each droplet is designed to contain a cell or nucleus, a barcode-bearing bead and reagents required for RNA capture.

The barcode-bearing beads contain oligonucleotides that include:

- A cell barcode.
- A UMI.
- A capture sequence, such as a poly(dT) sequence for capturing polyadenylated RNA.
- Other sequence elements required for library preparation.

### Basic principle

1. A cell suspension enters the microfluidic system.
2. Barcode-bearing beads are introduced.
3. Reagents and cells are brought together.
4. Individual droplets are generated.
5. RNA is captured and labelled with barcode information.
6. Reverse transcription produces cDNA.
7. The resulting material is used for library preparation.

<caption>Conceptual representation of droplet-based cell capture</caption>

```text
Cell suspension       Barcode beads
      |                     |
      v                     v
   Microfluidic droplet generation
                 |
                 v
       Cell + barcode bead
                 |
                 v
          RNA capture
                 |
                 v
       Barcode and UMI tagging
                 |
                 v
        Reverse transcription
                 |
                 v
             cDNA
```

### Advantages

- Can process large numbers of cells.
- Suitable for complex tissues.
- Supports large-scale cell population profiling.
- Enables high-throughput experiments.

### Limitations

- Requires specialised instruments and reagents.
- Doublets can occur.
- Cell concentration and sample quality are important.
- Transcript coverage may be limited compared with some full-length methods.

### Common examples

- 10x Genomics Chromium.
- Drop-seq.
- inDrop.

---

## 5. 10x Genomics Chromium

10x Genomics Chromium is a widely used platform for droplet-based single-cell gene-expression analysis.

It uses microfluidics to combine cells or nuclei with barcode-bearing gel beads and reagents.

### 5.1 Basic workflow

1. Prepare a suitable cell or nuclei suspension.
2. Load the suspension into the Chromium system.
3. Generate droplets containing cells or nuclei and barcode-bearing gel beads.
4. Capture RNA and introduce cell barcodes and UMIs.
5. Perform reverse transcription.
6. Recover and amplify cDNA.
7. Prepare sequencing libraries.
8. Sequence the libraries.
9. Process the sequencing data to generate a gene-expression matrix.

### 5.2 Barcode structure

In a typical 10x 3' gene-expression workflow, the oligonucleotides contain several functional sequence regions.

These include:

- Cell barcode.
- UMI.
- Poly(dT) capture sequence.
- Sequencing and amplification-related sequence elements.

The exact structure depends on the assay and chemistry version.

### 5.3 What happens after sequencing?

Sequencing reads contain information that allows the computational pipeline to identify:

- Which cell a molecule belongs to.
- Which original molecule was captured.
- Which gene or transcript the sequence represents.

The reads are processed using an appropriate pipeline, such as Cell Ranger, to generate expression matrices and quality-control outputs.

**Important:** The experimental chemistry, barcode structure and software requirements can differ between 10x assay versions. Always use the documentation for the specific kit and chemistry used.

---

## 6. Plate-based single-cell methods

Plate-based methods isolate individual cells into separate wells of a multiwell plate.

Each well contains one selected cell or nucleus, subject to capture efficiency and doublet control.

RNA from each well is processed separately.

### Basic workflow

1. Prepare a single-cell suspension.
2. Isolate individual cells.
3. Deposit cells into separate wells.
4. Lyse cells.
5. Capture RNA.
6. Perform reverse transcription.
7. Amplify cDNA.
8. Prepare sequencing libraries.
9. Sequence and analyse the data.

### Advantages

- Individual cells can be selected for analysis.
- Can provide deeper transcript coverage.
- Useful for specialised experimental designs.
- Can support full-length transcript sequencing depending on the protocol.

### Limitations

- Usually processes fewer cells than high-throughput droplet methods.
- Can require more manual handling.
- May be more labour-intensive.
- Costs per cell can be relatively high.

### Examples

**Smart-seq2**

Smart-seq2 is a plate-based single-cell RNA-seq method designed to generate full-length cDNA from individual cells.

It can provide information across transcript bodies and can be useful for studying transcript isoforms.

**Important distinction:** Smart-seq2 is not a UMI-based counting method in its original form. PCR amplification can therefore influence read counts.

---

## 7. Microwell-based technologies

Microwell-based approaches use small wells or compartments to capture individual cells.

Cells settle into wells, where they can be labelled and processed.

Depending on the technology, barcode-bearing beads or other molecular labelling methods are used to identify the cell of origin.

### General workflow

1. Prepare a cell suspension.
2. Load cells into a microwell device.
3. Allow cells to settle into individual wells.
4. Introduce barcode-bearing beads or capture reagents.
5. Capture RNA.
6. Perform reverse transcription.
7. Prepare sequencing libraries.
8. Sequence and analyse the data.

### Advantages

- Can support high-throughput cell capture.
- May require simpler equipment than some microfluidic systems.
- Can be useful for profiling large cell populations.

### Limitations

- Cell loading efficiency must be considered.
- Empty wells may occur.
- More than one cell may occupy a well.
- The performance depends on the particular platform.

### Example

Seq-Well is an example of a microwell-based single-cell RNA-seq approach.

---

## 8. Fluorescence-activated cell sorting (FACS)

FACS is a method used to separate cells according to selected physical and fluorescent properties.

It can be used before single-cell sequencing to enrich or isolate specific cell populations.

### Basic principle

Cells are labelled with fluorescent antibodies or dyes where appropriate.

The cell suspension passes through a flow cytometer.

Cells are analysed according to characteristics such as:

- Cell size.
- Granularity.
- Fluorescence intensity.
- Expression of selected surface markers.

The instrument can sort selected cells into separate collection vessels or individual wells.

### Applications in single-cell experiments

FACS can be used to:

- Enrich a particular cell population.
- Remove dead cells.
- Separate cells expressing selected markers.
- Isolate rare cell populations.
- Deposit individual cells into plates for downstream sequencing.

### Advantages

- Allows selection based on specific markers.
- Useful for enriching rare cell populations.
- Can remove unwanted cell populations.
- Supports plate-based single-cell experiments.

### Limitations

- Requires specialised equipment.
- Sorting conditions may affect sensitive cells.
- Fluorescent labelling can introduce additional experimental considerations.
- Cell selection depends on the markers and gating strategy.

---

## 9. Single-cell RNA-seq versus single-nucleus RNA-seq

Single-cell and single-nucleus RNA sequencing are related approaches, but they use different starting materials.

### 9.1 scRNA-seq

Single-cell RNA-seq analyses RNA from whole cells.

It can capture RNA from different cellular compartments, depending on the protocol.

### 9.2 snRNA-seq

Single-nucleus RNA-seq analyses RNA from isolated nuclei.

It is particularly useful when intact cells are difficult to recover.

Examples include:

- Frozen tissue.
- Fragile tissues.
- Certain solid tissues that are difficult to dissociate.
- Samples where whole-cell dissociation introduces substantial artefacts.

### 9.3 Differences

| Feature | scRNA-seq | snRNA-seq |
|---|---|---|
| Starting material | Whole cells | Isolated nuclei |
| RNA source | Cellular RNA | Mainly nuclear RNA |
| Cytoplasmic transcripts | Can be captured | Generally underrepresented |
| Intronic reads | Usually less prominent | Often more prominent |
| Frozen tissue suitability | Depends on tissue and protocol | Often useful |
| Dissociation requirements | Usually requires cell preparation | Requires nuclei isolation |

### 9.4 Why are intronic reads important?

Nuclear RNA contains a greater proportion of incompletely processed transcripts, including pre-mRNA.

These molecules may contain intronic sequences.

Consequently, snRNA-seq datasets often contain a higher proportion of intronic reads than whole-cell scRNA-seq datasets.

This should be considered when choosing alignment and counting settings.

---

## 10. 3' and 5' gene-expression assays

Many droplet-based single-cell assays use either 3' or 5' transcript-end capture strategies.

These approaches differ in the part of the transcript that is preferentially captured and sequenced.

### 10.1 3' gene-expression profiling

In a 3' assay, RNA molecules are generally captured near their poly(A) tails.

The method is designed to quantify gene expression using information from the 3' ends of transcripts.

Common applications include:

- Cell-type identification.
- Gene-expression profiling.
- Cell population analysis.
- Differential gene expression.

### 10.2 5' gene-expression profiling

In a 5' assay, the library preparation is designed to capture information from the 5' ends of transcripts.

Some 5' assays can also be used alongside immune receptor profiling or other compatible assays.

### 10.3 Comparison

| Feature | 3' assay | 5' assay |
|---|---|---|
| Main capture region | Near the 3' end | Near the 5' end |
| Common use | Gene-expression profiling | Gene expression and compatible 5' applications |
| Transcript coverage | Not generally full-length | Not generally full-length |
| Isoform analysis | Limited | Limited |

**Important:** Neither standard 3' nor standard 5' gene-expression profiling should be treated as equivalent to full-length transcript sequencing.

For detailed alternative splicing and transcript isoform analysis, the selected assay must provide sufficient transcript coverage.

---

## 11. Comparing common single-cell technologies

| Technology | Capture approach | Typical strength | Important limitation |
|---|---|---|---|
| 10x Chromium | Droplet-based | High-throughput profiling | Requires specialised platform |
| Drop-seq | Droplet-based | Large-scale cell profiling | Requires specialised experimental setup |
| inDrop | Droplet-based | Barcode-based cell capture | Platform-specific workflow |
| Smart-seq2 | Plate-based | Full-length transcript coverage | Lower throughput and no original UMI counting |
| Seq-Well | Microwell-based | High-throughput capture | Loading efficiency and doublets must be considered |
| FACS followed by plate-based sequencing | Cell sorting | Selection of specific populations | Requires sorting equipment and careful gating |

The performance of each method depends on the sample, protocol, sequencing depth and experimental objective.

---

## 12. How to select an appropriate technology

The choice should be based on the biological question rather than simply selecting the most popular platform.

Consider the following factors.

### 12.1 Number of cells required

If the objective is to profile a large and heterogeneous tissue, a high-throughput droplet-based method may be appropriate.

If the objective is to study a small number of selected cells in greater detail, a plate-based method may be more suitable.

### 12.2 Transcript coverage

If the research question involves full-length transcript information or detailed isoform analysis, consider a suitable full-length method.

Standard 3' gene-expression assays are primarily designed for gene-level expression profiling.

### 12.3 Sample type

Consider whether the sample is:

- Fresh tissue.
- Frozen tissue.
- Cultured cells.
- Organoids.
- Fragile primary cells.

Some samples may be more suitable for nuclei isolation than whole-cell dissociation.

### 12.4 Rare cell populations

If the experiment focuses on a rare population, enrichment using FACS may be useful before sequencing.

### 12.5 Experimental budget

Consider:

- Instrument access.
- Reagent costs.
- Number of samples.
- Number of cells.
- Sequencing requirements.
- Computational resources.

### 12.6 Biological question

Examples:

| Research objective | Possible approach |
|---|---|
| Profile thousands of cells from a tissue | Droplet-based scRNA-seq |
| Study selected individual cells in detail | Plate-based sequencing |
| Analyse frozen tissue | snRNA-seq may be suitable |
| Enrich a specific cell population | FACS followed by sequencing |
| Study transcript isoforms | Full-length transcript sequencing approach |

These are general recommendations. The final choice should be guided by the specific experimental protocol and research question.

---

## 13. Common experimental problems

### 13.1 Low cell viability

Possible causes:

- Delayed sample processing.
- Harsh dissociation.
- Incorrect storage conditions.
- Excessive mechanical handling.

Possible solutions:

- Optimise tissue dissociation.
- Minimise unnecessary processing time.
- Use suitable storage and handling conditions.
- Assess viability before loading.

### 13.2 Cell clumping

Possible causes:

- Incomplete tissue dissociation.
- DNA released from damaged cells.
- Inadequate sample filtering.
- High cell concentration.

Possible solutions:

- Optimise dissociation.
- Remove aggregates using an appropriate filter.
- Follow the recommended sample preparation protocol.
- Check cell concentration before loading.

### 13.3 High ambient RNA contamination

Ambient RNA refers to extracellular RNA present in the sample suspension.

It can originate from damaged or dead cells.

Possible effects:

- Background gene expression.
- Detection of transcripts in inappropriate cell populations.
- Difficulty interpreting low-level expression.

Possible solutions:

- Improve sample quality.
- Reduce cell damage.
- Remove dead cells where appropriate.
- Use suitable computational ambient RNA correction methods.

### 13.4 High doublet rate

Doublets may occur when more than one cell is captured in a single partition.

Possible causes:

- Excessive cell concentration.
- High cell loading.
- Cell aggregation.

Possible solutions:

- Follow recommended loading concentrations.
- Reduce cell clumping.
- Apply computational doublet detection during downstream analysis.

### 13.5 Low gene detection

Possible causes:

- Poor RNA quality.
- Low cell viability.
- Inefficient RNA capture.
- Insufficient sequencing depth.
- Low RNA content in certain cell types.

Possible solutions:

- Review sample quality.
- Check library preparation.
- Evaluate sequencing depth.
- Inspect cell-level quality metrics.

---

## 14. Practical workflow: understanding a droplet-based experiment

Consider a hypothetical experiment using a droplet-based single-cell platform.

The objective is to identify cell populations in a developing tissue.

### Experimental outline

1. Collect the developing tissue.
2. Dissociate the tissue into individual cells.
3. Assess cell viability.
4. Filter the cell suspension.
5. Count the cells.
6. Load the required number of cells into the capture system.
7. Generate droplets containing cells and barcode-bearing beads.
8. Capture RNA and introduce cell barcodes and UMIs.
9. Perform reverse transcription.
10. Prepare sequencing libraries.
11. Sequence the libraries.
12. Process the sequencing data.
13. Generate a gene-expression matrix.
14. Perform downstream analysis.

### Expected data

The computational workflow produces a matrix containing genes and cells.

For example:

| Gene | Cell_1 | Cell_2 | Cell_3 |
|---|---:|---:|---:|
| SOX2 | 10 | 0 | 4 |
| POU5F1 | 8 | 1 | 0 |
| NANOG | 6 | 0 | 2 |
| GAPDH | 5 | 7 | 8 |

These are illustrative counts, not actual experimental results.

The matrix can be used for downstream quality control, clustering and cell-type annotation.

---

## 15. Key points to remember

- Single-cell technologies must associate captured RNA with individual cells.
- Tissue dissociation is an important preparation step for many scRNA-seq experiments.
- Droplet-based methods are suitable for high-throughput profiling.
- Plate-based methods can provide detailed transcript coverage for selected cells.
- Microwell methods use small compartments for cell capture.
- FACS can enrich or isolate specific cell populations.
- 10x Chromium is a widely used droplet-based platform.
- Cell barcodes identify the cell of origin.
- UMIs help identify original captured molecules.
- snRNA-seq analyses isolated nuclei rather than whole cells.
- 3' and 5' assays capture different transcript regions.
- The best technology depends on the research question and sample characteristics.

---

## 16. Self-assessment questions

1. Why is cell isolation important in single-cell RNA sequencing?
2. What is tissue dissociation?
3. What is the difference between mechanical and enzymatic dissociation?
4. What is the basic principle of droplet-based sequencing?
5. What is the role of barcode-bearing beads?
6. Name one advantage and one limitation of plate-based sequencing.
7. What is the role of FACS in single-cell experiments?
8. What is the difference between scRNA-seq and snRNA-seq?
9. Why are intronic reads often more prominent in snRNA-seq?
10. What is the difference between 3' and 5' gene-expression assays?
11. Why can poor cell viability affect single-cell data?
12. What is ambient RNA contamination?

### Answers

1. It allows RNA molecules to be associated with their individual cells of origin.
2. Tissue dissociation is the process of separating cells from a tissue.
3. Mechanical dissociation physically breaks down tissue, whereas enzymatic dissociation uses enzymes to break down extracellular structures and cell connections.
4. Individual cells and barcode-bearing beads are partitioned into small droplets, allowing captured RNA to receive cell-specific barcode information.
5. They introduce cell barcodes and UMIs during RNA capture and library preparation.
6. Advantage: potentially deeper transcript coverage. Limitation: usually lower throughput than droplet-based methods.
7. FACS can separate and enrich selected cell populations using physical and fluorescent characteristics.
8. scRNA-seq analyses whole cells, whereas snRNA-seq analyses isolated nuclei.
9. Nuclear RNA contains incompletely processed transcripts that include intronic sequences.
10. 3' assays capture information near the 3' ends of transcripts, whereas 5' assays capture information near the 5' ends.
11. Damaged or dead cells can release RNA and contribute to background contamination.
12. Ambient RNA contamination occurs when extracellular RNA from damaged or lysed cells is present in the sample suspension.

---

## 17. References and further reading

1. Macosko EZ et al. (2015). Highly parallel genome-wide expression profiling of individual cells using nanoliter droplets. *Cell*.  
   https://doi.org/10.1016/j.cell.2015.05.002

2. Klein AM et al. (2015). Droplet barcoding for single-cell transcriptomics applied to embryonic stem cells. *Cell*.  
   https://doi.org/10.1016/j.cell.2015.04.044

3. Picelli S et al. (2014). Full-length RNA-seq from single cells using Smart-seq2. *Nature Protocols*.  
   https://doi.org/10.1038/nprot.2014.006

4. Gierahn TM et al. (2017). Seq-Well: portable, low-cost RNA sequencing of single cells at high throughput. *Nature Methods*.  
   https://doi.org/10.1038/nmeth.4179

5. 10x Genomics — Single Cell Gene Expression documentation.  
   https://www.10xgenomics.com/support

6. 10x Genomics — Chromium documentation and technical resources.  
   https://www.10xgenomics.com/

7. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.  
   https://doi.org/10.15252/msb.20188746
