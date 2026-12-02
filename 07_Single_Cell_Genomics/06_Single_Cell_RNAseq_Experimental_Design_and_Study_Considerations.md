
# 06. Single-Cell RNA-seq Experimental Design and Study Considerations

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the importance of experimental design in single-cell RNA-seq.
- Identify the major factors that influence single-cell data quality.
- Distinguish between biological and technical replicates.
- Understand how sample size and cell number affect an experiment.
- Explain the importance of sequencing depth.
- Understand cell viability, tissue dissociation and sample preparation considerations.
- Recognise batch effects and potential confounding variables.
- Understand the importance of randomisation and balanced experimental design.
- Identify common experimental limitations and sources of bias.
- Plan a basic single-cell RNA-seq experiment.

---

## 2. Introduction

Single-cell RNA sequencing can generate expression profiles from thousands of individual cells.

However, generating a large number of cell profiles does not automatically guarantee a reliable experiment.

The quality of the final data depends on several experimental decisions made before sequencing.

These include:

- Selection of biological samples.
- Number of biological replicates.
- Tissue collection and preservation.
- Cell isolation method.
- Cell viability.
- Cell capture efficiency.
- Sequencing depth.
- Library preparation.
- Experimental batch allocation.

Poor experimental design can introduce technical variation, reduce the number of usable cells and make biological differences difficult to interpret.

Therefore, experimental planning is essential before starting a single-cell RNA-seq study.

---

## 3. Defining the biological question

The first step is to identify the biological question.

The experimental design and sequencing technology should be selected according to the research objective.

Examples:

| Biological question | Possible approach |
|---|---|
| Which cell populations are present in a tissue? | scRNA-seq |
| Which genes are expressed in a particular cell population? | scRNA-seq |
| How does treatment affect different cell populations? | scRNA-seq with biological replicates |
| How do cells change during development? | scRNA-seq across developmental stages |
| Are rare cell populations present? | High-throughput profiling or targeted cell enrichment |
| How do gene-expression profiles differ between whole tissues? | Bulk RNA-seq |
| How do individual cell populations change between conditions? | Cell-type-specific single-cell analysis |

### Example: Developmental biology

Suppose researchers want to investigate how gene expression changes during early embryonic development.

They may collect samples at different developmental stages.

The study could aim to identify:

- Cell populations present at each stage.
- Developmental stage-specific genes.
- Changes in cell identity.
- Differences in transcriptional activity.
- Potential cellular differentiation trajectories.

The experimental design must account for developmental stage, biological variation and sample availability.

---

## 4. Biological replicates and technical replicates

One of the most important concepts in experimental design is replication.

### 4.1 Biological replicates

Biological replicates are independent biological samples representing biological variation.

Examples include:

- Different animals.
- Different human donors.
- Independently collected tissue samples.
- Independent biological cultures, depending on the experimental design.

Biological replicates help researchers determine whether an observed difference is consistent across independent biological samples.

### 4.2 Technical replicates

Technical replicates are repeated measurements of the same biological material or sample.

Examples include:

- Repeated library preparation from the same biological sample.
- Repeated sequencing of the same library.
- Technical measurements using the same sample.

Technical replicates help assess technical reproducibility but do not replace biological replication.

### 4.3 Comparison

| Feature | Biological replicate | Technical replicate |
|---|---|---|
| Represents | Independent biological variation | Technical variation |
| Example | Different animals | Repeated sequencing of one library |
| Main purpose | Assess biological reproducibility | Assess technical reproducibility |
| Independent biological sample? | Yes | No |

### 4.4 Why are biological replicates important in scRNA-seq?

Consider an experiment with:

- Three control animals.
- Three treated animals.
- 2,000 cells sequenced from each animal.

The experiment contains six biological samples and approximately 12,000 cell profiles.

It does not contain 12,000 independent biological replicates.

Cells collected from the same animal share biological and experimental characteristics.

For condition-level statistical comparisons, the biological sample must be accounted for.

### Example experimental design

| Sample | Condition | Biological replicate | Cells |
|---|---|---|---:|
| C1 | Control | 1 | 2,000 |
| C2 | Control | 2 | 2,000 |
| C3 | Control | 3 | 2,000 |
| T1 | Treatment | 1 | 2,000 |
| T2 | Treatment | 2 | 2,000 |
| T3 | Treatment | 3 | 2,000 |

This is an illustrative design, not a universal recommendation for the number of replicates or cells.

The required sample size should be determined by the biological question, expected variability and statistical objectives.

---

## 5. Sample size and number of cells

Two different quantities must be considered:

1. Number of biological samples.
2. Number of cells obtained from each sample.

These are not interchangeable.

### 5.1 Number of biological samples

The number of independent biological samples influences the ability to estimate biological variation and compare experimental conditions.

A study with many cells from one sample may still have insufficient biological replication.

### 5.2 Number of cells

The number of cells influences the ability to identify cell populations and study cellular heterogeneity.

A higher number of cells can be useful when:

- Rare cell populations are expected.
- The tissue contains many different cell types.
- The study investigates complex developmental transitions.
- Detailed population-level analysis is required.

However, increasing the number of cells also increases:

- Sequencing requirements.
- Storage requirements.
- Computational processing.
- Experimental cost.

### 5.3 Rare cell populations

Suppose a cell type represents 1% of the tissue.

If 1,000 cells are captured, the expected number of cells from that population is approximately:

\[
1000 \times 0.01 = 10
\]

If 10,000 cells are captured:

\[
10000 \times 0.01 = 100
\]

These are expected values under a simplified random-sampling assumption. Actual recovery may differ because of cell isolation, capture and quality-control biases.

A larger number of captured cells may therefore improve the chance of detecting rare populations.

---

## 6. Tissue collection and sample preservation

Sample collection and preservation can strongly influence single-cell RNA-seq results.

RNA is sensitive to degradation, and cellular responses can change during sample handling.

### 6.1 Fresh tissue

Fresh tissue is commonly processed into individual cells before sequencing.

Advantages:

- Can provide viable cells.
- Suitable for many droplet-based workflows.
- Allows cell-based assays.

Limitations:

- Requires careful handling.
- Processing time can affect gene expression.
- Some tissues are difficult to dissociate.

### 6.2 Frozen tissue

Frozen tissue may be suitable for single-nucleus RNA sequencing.

Advantages:

- Useful when fresh tissue is unavailable.
- Can support studies using archived samples.
- May avoid some artefacts associated with whole-cell dissociation.

Limitations:

- Requires nuclei isolation.
- Nuclear RNA differs from whole-cell RNA.
- The selected protocol must be compatible with the tissue and preservation method.

### 6.3 Sample preservation considerations

Important factors include:

- Time between tissue collection and processing.
- Storage temperature.
- Preservation method.
- Tissue size.
- Tissue composition.
- RNA integrity.
- Compatibility with the selected sequencing protocol.

The preservation method should be selected before sample collection and should follow the platform-specific protocol.

---

## 7. Cell viability and cell quality

Cell viability is an important factor in many whole-cell scRNA-seq experiments.

Damaged or dead cells can release RNA into the sample suspension.

This can contribute to ambient RNA contamination.

### 7.1 Why does cell viability matter?

Poor cell viability can cause:

- Increased background RNA.
- Reduced usable cell numbers.
- Changes in observed gene-expression profiles.
- Increased technical variation.
- Difficulties during cell capture.

### 7.2 Factors affecting cell viability

- Tissue dissociation conditions.
- Enzyme concentration.
- Incubation time.
- Temperature.
- Mechanical handling.
- Storage conditions.
- Delay between collection and processing.

### 7.3 Improving sample quality

General considerations include:

1. Use an appropriate tissue dissociation protocol.
2. Minimise unnecessary processing delays.
3. Avoid excessive mechanical stress.
4. Remove large aggregates.
5. Assess cell viability before loading.
6. Follow the recommended cell concentration for the selected platform.

There is no single universal viability threshold suitable for every tissue and assay. Follow the protocol requirements and document the observed viability.

---

## 8. Cell loading concentration and doublets

Droplet-based single-cell technologies use controlled cell loading to generate partitions containing individual cells.

However, some partitions may contain more than one cell.

These are called doublets.

### 8.1 What is a doublet?

A doublet occurs when two cells are captured together but are treated as one cell during analysis.

A doublet may produce an expression profile containing markers from two different cell types.

### 8.2 Why do doublets occur?

Possible causes include:

- High cell concentration.
- Cell aggregation.
- Capture statistics.
- Loading conditions.

### 8.3 Why are doublets a problem?

Doublets can:

- Create misleading cell clusters.
- Affect cell-type annotation.
- Introduce artificial gene-expression combinations.
- Distort downstream statistical analysis.

### 8.4 How can doublets be reduced or detected?

Experimental approaches:

- Follow recommended cell loading concentrations.
- Prepare a clean single-cell suspension.
- Reduce cell aggregates.
- Remove debris where appropriate.

Computational approaches:

- Scrublet.
- DoubletFinder.
- scDblFinder.

These tools estimate or identify potential doublets using expression profiles.

Their predictions should be interpreted carefully and checked against the experimental context.

---

## 9. Sequencing depth

Sequencing depth refers to the amount of sequencing data generated for a sample or cell.

In single-cell RNA-seq, sequencing depth influences the number of transcripts detected.

### 9.1 Why is sequencing depth important?

Insufficient sequencing may result in:

- Fewer detected genes per cell.
- Lower molecular detection.
- Reduced sensitivity for low-abundance transcripts.

However, increasing sequencing depth does not always produce a proportional increase in newly detected molecules.

As more sequencing reads are generated, the experiment may repeatedly sequence molecules that have already been observed.

This is related to sequencing saturation.

### 9.2 Sequencing depth and experimental objectives

The required sequencing depth depends on:

- Assay chemistry.
- Number of cells.
- RNA content.
- Biological sample type.
- Desired transcript detection.
- Research objective.

For example, identifying broad cell populations may require a different sequencing strategy from investigating low-abundance transcripts.

### 9.3 Sequencing saturation

Sequencing saturation describes the extent to which sequencing repeatedly samples already identified molecules.

When saturation becomes high, additional sequencing may produce fewer newly detected molecules.

Researchers can use saturation metrics to evaluate whether additional sequencing is likely to provide useful information.

---

## 10. Batch effects

Batch effects are technical differences between samples caused by processing or experimental conditions.

They can occur during:

- Tissue collection.
- Sample dissociation.
- Cell isolation.
- Library preparation.
- Sequencing.
- Computational processing.

### 10.1 Example

Imagine an experiment containing:

- Control samples processed in Batch 1.
- Treated samples processed in Batch 2.

If gene-expression differences are observed, it may be difficult to determine whether they are caused by treatment or batch-specific technical variation.

This is a confounding problem.

### 10.2 Common causes of batch effects

- Different processing dates.
- Different reagent lots.
- Different operators.
- Different sequencing runs.
- Different library preparation batches.
- Different sample storage conditions.

### 10.3 Reducing batch effects experimentally

Where possible:

1. Process control and treatment samples in balanced batches.
2. Randomise sample processing order.
3. Use consistent protocols.
4. Record processing dates and reagent information.
5. Avoid confounding condition with sequencing batch.
6. Include batch information in sample metadata.

### 10.4 Computational batch correction

After data generation, computational methods may help address technical differences.

Examples include:

- Seurat integration.
- Harmony.
- fastMNN.
- Scanorama.

However, batch correction cannot reliably recover biological information that has been completely confounded with batch.

It may also remove genuine biological variation if applied without considering the study design.

---

## 11. Randomisation and balanced experimental design

Randomisation helps prevent systematic differences between experimental groups.

For example, if all control samples are processed first and all treatment samples are processed later, processing time may become associated with treatment group.

A balanced design distributes samples from different conditions across processing batches.

### Example

**Poorly balanced design**

| Batch | Samples |
|---|---|
| Batch 1 | Control_1, Control_2, Control_3 |
| Batch 2 | Treatment_1, Treatment_2, Treatment_3 |

Here, condition and batch are completely confounded.

**More balanced design**

| Batch | Samples |
|---|---|
| Batch 1 | Control_1, Treatment_1 |
| Batch 2 | Control_2, Treatment_2 |
| Batch 3 | Control_3, Treatment_3 |

This design helps distribute batch-related variation across conditions.

The exact allocation depends on sample availability and platform capacity.

---

## 12. Metadata collection and record keeping

Accurate metadata is essential for interpreting single-cell datasets.

Important metadata fields include:

| Metadata field | Example |
|---|---|
| Sample ID | Sample_01 |
| Donor ID | Donor_01 |
| Condition | Control |
| Tissue | Embryonic tissue |
| Developmental stage | Stage_1 |
| Biological replicate | Replicate_1 |
| Collection date | 2026-10-15 |
| Processing batch | Batch_1 |
| Library batch | Library_1 |
| Sequencing run | Run_1 |
| Preservation method | Fresh |
| Cell isolation method | Enzymatic dissociation |

These are example values.

### Why is metadata important?

Metadata allows researchers to:

- Trace each cell back to its sample.
- Compare experimental conditions.
- Identify batch effects.
- Track biological replicates.
- Interpret cell populations.
- Reproduce the analysis.

Metadata should be recorded during the experiment rather than reconstructed later from memory.

---

## 13. Designing a single-cell RNA-seq experiment: example

Consider a hypothetical study investigating transcriptional changes during embryonic development.

### Research question

How do cell populations and gene-expression profiles change between two developmental stages?

### Experimental design

| Feature | Design |
|---|---|
| Biological material | Embryonic tissue |
| Conditions | Developmental Stage A and Stage B |
| Biological replicates | Independent embryos or appropriately defined biological samples |
| Sequencing method | Droplet-based scRNA-seq |
| Cell capture | Individual cell capture |
| Main analysis | Cell identification and gene-expression comparison |
| Metadata | Stage, sample ID, replicate and processing batch |

### Experimental workflow

**Step 1: Define the research question**

Identify the developmental stages and biological processes of interest.

**Step 2: Select biological samples**

Collect independent biological samples for each developmental stage.

**Step 3: Plan sample processing**

Select an appropriate tissue dissociation or nuclei isolation protocol.

**Step 4: Assess sample quality**

Evaluate viability or nuclei quality as appropriate.

**Step 5: Prepare sequencing libraries**

Use a compatible single-cell platform and library preparation protocol.

**Step 6: Sequence the libraries**

Select sequencing depth based on the experimental objective and assay recommendations.

**Step 7: Process sequencing data**

Generate cell-associated expression matrices.

**Step 8: Perform quality control**

Evaluate cell quality, doublets, mitochondrial content and other relevant metrics.

**Step 9: Perform downstream analysis**

Identify cell populations and investigate stage-associated expression changes.

**Step 10: Interpret biological findings**

Relate the observed changes to developmental processes.

---

## 14. Common experimental design mistakes

### Mistake 1: Treating every cell as an independent biological replicate

Thousands of cells from one animal or donor do not represent thousands of independent biological samples.

**Correction:** Retain sample identity and account for biological replication during statistical analysis.

### Mistake 2: Ignoring sample quality

Poor-quality samples can produce unreliable expression profiles.

**Correction:** Assess sample quality before loading and monitor quality metrics after sequencing.

### Mistake 3: Processing all control and treatment samples in separate batches

This creates potential confounding.

**Correction:** Balance processing batches across experimental conditions whenever possible.

### Mistake 4: Assuming more cells always means better data

Increasing cell numbers does not automatically improve biological replication or sequencing quality.

**Correction:** Balance cell numbers, sample numbers, sequencing depth and research objectives.

### Mistake 5: Ignoring rare cell populations

A study may fail to recover enough cells from a rare population.

**Correction:** Estimate the expected abundance of the population and plan cell capture accordingly.

### Mistake 6: Not recording metadata

Missing sample information can make downstream interpretation difficult.

**Correction:** Maintain a structured metadata sheet throughout the experiment.

### Mistake 7: Assuming batch correction solves every technical problem

Computational correction cannot reliably separate effects that are completely confounded.

**Correction:** Prevent avoidable confounding during experimental design.

---

## 15. Practical exercise: evaluate an experimental design

Consider the following hypothetical study.

Researchers want to compare gene expression between control and treated tissues.

They collect:

- Three control samples.
- Three treated samples.
- 3,000 cells from each sample.

However:

- All control samples are processed in Batch 1.
- All treated samples are processed in Batch 2.

### Questions

1. How many biological replicates are present?
2. Approximately how many cells are profiled?
3. What is the main experimental design problem?
4. Why might it be difficult to identify treatment-specific expression changes?
5. How could the design be improved?

### Answers

1. Six biological replicates: three control and three treated samples.
2. Approximately 18,000 cells.
3. Treatment condition is completely confounded with processing batch.
4. Observed differences may be caused by treatment, batch or both.
5. Distribute control and treated samples across processing batches where possible and retain batch information for analysis.

---

## 16. Key points to remember

- Experimental design should begin with a clearly defined biological question.
- Biological replicates are independent biological samples.
- Technical replicates measure technical variation and do not replace biological replicates.
- The number of cells and number of biological samples are different quantities.
- Tissue collection and preservation influence data quality.
- Cell viability is important for many whole-cell workflows.
- Doublets can affect clustering and cell-type identification.
- Sequencing depth influences transcript detection.
- Batch effects can introduce technical variation.
- Balanced experimental design helps reduce confounding.
- Sample metadata must be recorded accurately.
- Computational batch correction cannot replace good experimental design.

---

## 17. Self-assessment questions

1. What is the difference between biological and technical replicates?
2. Why are cells from the same animal not independent biological replicates?
3. What is the difference between the number of cells and the number of biological samples?
4. Why is cell viability important?
5. What is a doublet?
6. How can sequencing depth influence gene detection?
7. What is sequencing saturation?
8. What is a batch effect?
9. Why should control and treated samples be distributed across processing batches?
10. What is a confounding variable?
11. Why is sample metadata important?
12. Can computational batch correction completely solve a poorly designed experiment?

### Answers

1. Biological replicates are independent biological samples, whereas technical replicates are repeated measurements of the same biological material.
2. They share the same biological source and are therefore not independent biological samples.
3. The number of cells describes how many individual cell profiles are obtained, whereas the number of biological samples describes independent biological replicates.
4. Poor viability can increase background RNA and reduce the quality of cell profiles.
5. A doublet occurs when two cells are captured together but are interpreted as one.
6. Greater sequencing depth can increase transcript detection, although the benefit eventually becomes limited by saturation and assay characteristics.
7. It describes how much sequencing repeatedly samples molecules that have already been detected.
8. A batch effect is technical variation associated with processing or experimental batches.
9. Balanced processing reduces the risk of confounding condition with batch.
10. A variable associated with both the experimental condition and the observed result that can make their effects difficult to distinguish.
11. Metadata preserves information about samples, conditions, replicates and technical variables.
12. No. Completely confounded biological and technical effects cannot reliably be separated by computational correction alone.

---

## 18. References and further reading

1. Luecken MD, Theis FJ. (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology*.  
   https://doi.org/10.15252/msb.20188746

2. Squair JW et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications*.  
   https://doi.org/10.1038/s41467-021-25960-2

3. Svensson V, Vento-Tormo R, Teichmann SA. (2018). Exponential scaling of single-cell RNA-seq in the past decade. *Nature Protocols*.  
   https://doi.org/10.1038/s41596-018-0103-9

4. 10x Genomics — Single Cell Gene Expression documentation.  
   https://www.10xgenomics.com/support

5. Seurat documentation.  
   https://satijalab.org/seurat/

6. Scanpy documentation.  
   https://scanpy.readthedocs.io/
