
# Chapter 03: DNA Methylation Sequencing Technologies and Experimental Design

## 1. Introduction

DNA methylation analysis requires experimental methods that can distinguish methylated DNA from unmethylated DNA.

Unlike standard DNA sequencing, which primarily determines the nucleotide sequence, DNA methylation sequencing must also provide information about the chemical modification of DNA bases.

Several technologies are available to investigate DNA methylation.

The choice of method depends on:

- Whether genome-wide or targeted methylation information is required.
- The number of samples.
- Sequencing depth.
- Available DNA quantity.
- Budget.
- Required resolution.
- Whether 5-methylcytosine and 5-hydroxymethylcytosine must be distinguished.
- The biological question.

This chapter covers:

- DNA methylation measurement principles.
- Bisulfite conversion.
- Whole-genome bisulfite sequencing.
- Reduced representation bisulfite sequencing.
- Targeted bisulfite sequencing.
- Methylation arrays.
- Enzymatic methylation sequencing.
- Long-read methylation analysis.
- Experimental design.
- Biological replicates and controls.
- Sequencing quality considerations.

---

## 2. Principles of DNA Methylation Measurement

DNA methylation methods must distinguish modified cytosines from unmodified cytosines.

The most common modification studied is 5-methylcytosine (5mC).

A DNA methylation assay generally produces information about the methylation status of individual cytosines or genomic regions.

### 2.1 Methylated and unmethylated cytosines

Consider a DNA sequence:

```text
Reference DNA:

5' - A C G T C G A - 3'
```

The two cytosines may have different methylation states.

```text
CpG site 1: Methylated
CpG site 2: Unmethylated
```

The assay must distinguish these states.

### 2.2 Methylation percentage

At a particular cytosine position, methylation percentage is commonly estimated as:

\[
\text{Methylation percentage}
=
\frac{M}{M+U}\times100
\]

Where:

- \(M\) = methylated reads.
- \(U\) = unmethylated reads.

For example:

```text
Methylated reads:   75
Unmethylated reads: 25
Total reads:        100
```

\[
\frac{75}{75+25}\times100=75\%
\]

The estimated methylation level is 75%.

This is a read-based estimate. It is not necessarily the percentage of cells carrying methylation at that position.

### 2.3 Important distinction

Methylation measurements can be affected by:

- Sequencing depth.
- Conversion efficiency.
- DNA degradation.
- Mapping quality.
- PCR amplification bias.
- Sample composition.
- Assay-specific biases.

Therefore, methylation percentages should not be interpreted without considering data quality.

---

## 3. Bisulfite Conversion

Bisulfite conversion is a chemical treatment widely used in DNA methylation analysis.

It allows researchers to distinguish most unmethylated cytosines from 5-methylcytosines.

### 3.1 Basic principle

Sodium bisulfite treatment converts most unmethylated cytosines into uracil.

During PCR amplification, uracil is generally read as thymine.

5-methylcytosine is relatively resistant to this conversion under standard bisulfite treatment conditions.

### 3.2 Conversion process

```text
Before bisulfite treatment:

Unmethylated cytosine -> C
Methylated cytosine   -> 5mC


After bisulfite treatment:

Unmethylated cytosine -> U
Methylated cytosine   -> 5mC


After PCR and sequencing:

Unmethylated cytosine -> T
Methylated cytosine   -> C
```

### 3.3 Example

Original reference sequence:

```text
5' - A C G T C G A - 3'
```

Assume:

- The first cytosine is unmethylated.
- The second cytosine is methylated.

After bisulfite conversion and PCR:

```text
5' - A T G T C G A - 3'
```

The first cytosine is read as thymine, while the methylated cytosine remains read as cytosine.

### 3.4 Why is bisulfite conversion useful?

It enables researchers to estimate DNA methylation at individual cytosine positions.

Applications include:

- Genome-wide methylation profiling.
- Promoter methylation analysis.
- Developmental epigenetics.
- Cancer-associated methylation studies.
- Targeted methylation analysis.

### 3.5 Limitations

Bisulfite treatment has several limitations:

1. It can cause DNA degradation.
2. Incomplete conversion can produce false methylation signals.
3. PCR amplification may introduce bias.
4. It can reduce sequence complexity.
5. Standard bisulfite sequencing does not distinguish 5mC from 5hmC.

The final limitation is particularly important when studying developmental tissues, where 5hmC can be biologically relevant.

---

## 4. Whole-Genome Bisulfite Sequencing (WGBS)

Whole-genome bisulfite sequencing measures DNA methylation across much of the genome at single-base resolution.

It combines bisulfite conversion with high-throughput DNA sequencing.

### 4.1 Principle

The general workflow is:

```text
Genomic DNA
     |
     v
DNA quality assessment
     |
     v
Bisulfite conversion
     |
     v
Library preparation
     |
     v
High-throughput sequencing
     |
     v
Read quality control
     |
     v
Alignment to a bisulfite-aware reference
     |
     v
Methylation calling
     |
     v
Genome-wide methylation analysis
```

### 4.2 Main features

WGBS provides:

- Broad genome-wide coverage.
- Base-resolution methylation estimates.
- Information from promoters, gene bodies and intergenic regions.
- Potential to identify differentially methylated regions.

### 4.3 Advantages

- High genomic coverage.
- Detailed methylation information.
- Suitable for comprehensive epigenome profiling.
- Can identify methylation changes outside predefined regions.

### 4.4 Limitations

- Relatively high sequencing cost.
- High sequencing-depth requirements for reliable estimates.
- DNA degradation during bisulfite treatment.
- Computationally demanding alignment and analysis.
- Standard WGBS cannot distinguish 5mC from 5hmC.

### 4.5 When should WGBS be used?

WGBS is useful when the research question requires broad and detailed DNA methylation information across the genome.

For example:

A researcher wants to compare DNA methylation patterns between early embryonic cells and differentiated cells without restricting the analysis to predefined promoters or CpG islands.

WGBS may be appropriate for this question, provided the sample quantity, sequencing depth and budget are sufficient.

---

## 5. Reduced Representation Bisulfite Sequencing (RRBS)

Reduced representation bisulfite sequencing is a method designed to analyse selected portions of the genome enriched for CpG-rich regions.

It uses restriction enzyme digestion to enrich DNA fragments containing particular genomic features.

### 5.1 Principle

RRBS commonly uses the restriction enzyme MspI.

MspI recognises the sequence:

```text
5' - CCGG - 3'
```

It cuts DNA at its recognition sites.

The resulting fragments are size-selected, enriched for many CpG-rich regions, bisulfite-converted and sequenced.

### 5.2 Workflow

```text
Genomic DNA
     |
     v
MspI digestion
     |
     v
Fragment size selection
     |
     v
Library preparation
     |
     v
Bisulfite conversion
     |
     v
Sequencing
     |
     v
Read alignment
     |
     v
Methylation calling
```

The precise order of library preparation and bisulfite treatment can vary between protocols.

### 5.3 Advantages

- Lower sequencing requirements than WGBS in many applications.
- Enrichment of CpG-rich regions.
- Useful for promoter-associated methylation analysis.
- Can provide base-resolution methylation estimates within covered regions.

### 5.4 Limitations

- Does not provide uniform genome-wide coverage.
- Some genomic regions may not be represented.
- Coverage depends on restriction sites and fragment selection.
- Important regulatory regions outside the captured fragments may be missed.

### 5.5 When should RRBS be used?

RRBS is useful when the main interest is methylation in CpG-rich regions and a more economical alternative to WGBS is required.

It is not a replacement for WGBS when comprehensive genome-wide coverage is essential.

---

## 6. Targeted Bisulfite Sequencing

Targeted bisulfite sequencing focuses on selected genomic regions.

Instead of analysing the entire genome, researchers select specific regions of interest.

Examples include:

- A candidate gene promoter.
- An imprinted genomic region.
- A disease-associated regulatory region.
- A developmental gene.
- A candidate enhancer.

### 6.1 Principle

```text
Genomic DNA
     |
     v
Bisulfite conversion
     |
     v
Target-specific PCR or enrichment
     |
     v
Library preparation
     |
     v
Sequencing
     |
     v
Methylation analysis
```

Some workflows prepare libraries before conversion or use different target-enrichment strategies.

### 6.2 Advantages

- Lower sequencing requirements.
- High coverage of selected regions.
- Suitable for hypothesis-driven experiments.
- Useful for validating candidate methylation differences.

### 6.3 Limitations

- Only selected regions are measured.
- Unexpected methylation changes elsewhere are missed.
- Primer design can be challenging after bisulfite conversion.
- PCR bias can affect methylation estimates.

### 6.4 Example

Suppose a researcher identifies a candidate promoter that may become hypermethylated during differentiation.

They can design a targeted bisulfite sequencing experiment to examine CpG sites across that promoter.

The results can help determine whether the candidate region shows a reproducible methylation difference.

---

## 7. DNA Methylation Microarrays

DNA methylation arrays measure methylation at predefined CpG sites using probe-based technology.

An example is the Illumina Infinium MethylationEPIC array.

### 7.1 Principle

The array contains probes designed to interrogate selected CpG sites.

DNA is processed and hybridised to the array.

The platform produces signals corresponding to methylated and unmethylated DNA states.

### 7.2 Beta values

Methylation arrays commonly provide beta values.

A simplified expression is:

\[
\beta =
\frac{M}{M+U}
\]

Where:

- \(M\) = methylated signal intensity.
- \(U\) = unmethylated signal intensity.

The actual calculation includes platform-specific adjustments, such as offsets.

Beta values range approximately from 0 to 1.

| Beta value | General interpretation |
|---|---|
| 0 | Very low methylation signal |
| 0.25 | Relatively low methylation |
| 0.50 | Intermediate methylation |
| 0.75 | Relatively high methylation |
| 1 | Very high methylation signal |

### 7.3 Advantages

- Suitable for analysing many samples.
- Relatively cost-effective for large cohorts.
- Standardised probe locations.
- Established analysis pipelines.
- Useful for epigenome-wide association studies.

### 7.4 Limitations

- Measures predefined CpG sites only.
- Does not provide complete genome coverage.
- Probe performance can vary.
- Genetic variants near probe-binding sites can affect measurements.
- Results require appropriate normalisation and quality control.

### 7.5 When should methylation arrays be used?

Arrays are useful when researchers want to compare methylation at many predefined sites across a relatively large number of samples.

They are not ideal when the main goal is discovering methylation changes at previously uncharacterised genomic positions.

---

## 8. Enzymatic Methylation Sequencing

Enzymatic methylation sequencing methods provide an alternative to conventional chemical bisulfite conversion.

One example is enzymatic methyl-seq (EM-seq).

### 8.1 Principle

EM-seq uses enzymatic reactions to protect modified cytosines and convert unmodified cytosines into forms that are read differently during sequencing.

The general workflow involves:

1. Protecting modified cytosines.
2. Enzymatically modifying unmodified cytosines.
3. Converting the modified DNA into a sequencing-compatible library.
4. Sequencing and methylation calling.

### 8.2 Advantages

- Avoids conventional harsh bisulfite treatment.
- Can reduce DNA degradation.
- May preserve DNA fragments more effectively.
- Useful for samples with limited or sensitive DNA.

### 8.3 Limitations

- Requires protocol-specific enzymatic conversion.
- Performance depends on library preparation and conversion efficiency.
- Does not automatically distinguish 5mC from 5hmC in every implementation.
- Requires appropriate controls and validation.

The exact modification detected depends on the chemistry used.

---

## 9. Long-Read DNA Methylation Sequencing

Long-read sequencing technologies can provide information about DNA sequence and selected DNA modifications from individual long DNA molecules.

Two important platforms are:

- Oxford Nanopore Technologies.
- Pacific Biosciences (PacBio).

### 9.1 Oxford Nanopore sequencing

Oxford Nanopore sequencing measures changes in electrical current as DNA passes through a nanopore.

Modified DNA bases can influence the signal.

Computational models can use these signal differences to infer DNA modifications.

Potential applications include:

- DNA methylation profiling.
- Long-range methylation patterns.
- Repetitive region analysis.
- Structural variant analysis.
- Phased methylation analysis.

### 9.2 PacBio sequencing

PacBio sequencing measures DNA polymerase activity during sequencing.

Changes in polymerase kinetics can provide information about DNA modifications.

The exact modifications detectable depend on the sequencing chemistry and analysis method.

### 9.3 Advantages of long-read methods

- Long genomic reads.
- Potential to investigate repetitive regions.
- Better ability to phase variants and methylation patterns.
- Can connect methylation information to larger genomic structures.

### 9.4 Limitations

- Requires appropriate sequencing chemistry and modification-calling models.
- Accuracy depends on coverage and computational methods.
- Performance can differ between modification types.
- Analysis and validation can be technically demanding.

---

## 10. Comparing DNA Methylation Technologies

| Method | Coverage | Resolution | Main strength | Main limitation |
|---|---|---|---|---|
| WGBS | Broad genome-wide | Single base | Comprehensive methylation profiling | High cost and DNA treatment-related degradation |
| RRBS | Selected CpG-rich regions | Single base | Efficient CpG-enriched profiling | Incomplete genomic coverage |
| Targeted bisulfite sequencing | Selected regions | Single base | High coverage of candidate regions | Requires prior region selection |
| Methylation array | Predefined CpG sites | Individual probe sites | Efficient large-cohort analysis | Limited to included probes |
| EM-seq | Potentially genome-wide | Single base | Enzymatic alternative to bisulfite | Protocol-specific requirements |
| Nanopore | Broad genome coverage | Modification calls at read level | Long-read sequence and modification information | Signal-based calling requires validation |
| PacBio | Broad genome coverage | Modification calls at read level | Long-read and kinetic information | Chemistry- and model-dependent performance |

No single method is best for every biological question.

---

## 11. Choosing the Appropriate Method

Method selection should begin with the research question.

### Scenario 1: Genome-wide discovery

Research question:

Which genomic regions show different DNA methylation patterns between two developmental stages?

Possible method:

- WGBS.

Reason:

Broad genomic coverage is required to discover methylation changes across different genomic contexts.

### Scenario 2: CpG-rich promoter analysis

Research question:

Are promoter-associated CpG-rich regions differentially methylated between two conditions?

Possible method:

- RRBS.

Reason:

RRBS enriches for many CpG-rich regions.

### Scenario 3: Candidate gene validation

Research question:

Is the promoter of a specific developmental gene differentially methylated?

Possible method:

- Targeted bisulfite sequencing.

Reason:

The experiment focuses on a predefined genomic region.

### Scenario 4: Large clinical cohort

Research question:

Are methylation patterns at predefined genomic sites associated with a clinical phenotype across hundreds of samples?

Possible method:

- DNA methylation array.

Reason:

Arrays can efficiently measure predefined CpG sites across large sample collections.

### Scenario 5: Long-range genomic analysis

Research question:

Can methylation patterns be investigated alongside long-range sequence variation and haplotype information?

Possible method:

- Nanopore or PacBio sequencing.

Reason:

Long reads can provide sequence and modification information over extended genomic regions.

---

## 12. Experimental Design for DNA Methylation Studies

A good experimental design is essential for reliable methylation analysis.

Poor experimental design can produce misleading biological conclusions even when sequencing quality is high.

### 12.1 Define the biological question

Before collecting samples, define:

- The biological condition.
- The comparison groups.
- The tissue or cell type.
- The developmental stage.
- The expected biological effect.
- The methylation measurement required.

Example:

```text
Research question:

Does DNA methylation change during
stem cell differentiation?

Group 1:
Undifferentiated stem cells

Group 2:
Differentiated cells
```

### 12.2 Identify biological replicates

Biological replicates are independently collected biological samples.

For example:

- Cells from independent donors.
- Independent animal samples.
- Independently generated biological cultures.

Biological replicates capture natural biological variation.

Technical replicates measure variation introduced by repeated measurements of the same biological material.

### 12.3 Biological versus technical replicates

| Feature | Biological replicate | Technical replicate |
|---|---|---|
| Source | Independent biological sample | Repeated measurement of the same sample |
| Captures | Biological variation | Technical variation |
| Main purpose | Supports biological inference | Assesses assay consistency |
| Statistical role | Independent experimental unit | Does not replace biological replication |

Three sequencing libraries prepared from the same DNA sample do not represent three independent biological replicates.

### 12.4 Sample size

Sample size should be determined using:

- Expected methylation differences.
- Biological variability.
- Statistical power.
- Sequencing depth.
- Available sample material.
- Study design.

There is no universal sample number suitable for every methylation experiment.

A pilot study can help estimate variability and inform power calculations.

### 12.5 Avoid confounding

A confounder is a variable associated with both the experimental group and the measured outcome.

Potential confounders include:

- Age.
- Sex.
- Tissue composition.
- Cell-type proportions.
- Developmental stage.
- Donor identity.
- Batch.
- DNA extraction method.

For example, if all control samples are processed in one batch and all treatment samples in another, batch effects may be confused with biological differences.

Randomisation and balanced processing help reduce this problem.

---

## 13. Biological Replicates and Experimental Layout

Consider a hypothetical experiment comparing two conditions.

```text
Control group:

Control_01
Control_02
Control_03
Control_04


Treatment group:

Treatment_01
Treatment_02
Treatment_03
Treatment_04
```

Each sample should represent an independent biological replicate.

The number shown is only an example, not a universal recommendation.

### 13.1 Sample metadata

Maintain a sample metadata table.

Example:

| Sample_ID | Condition | Biological_replicate | Batch | Tissue |
|---|---|---|---|---|
| Control_01 | Control | 1 | Batch_A | Tissue_A |
| Control_02 | Control | 2 | Batch_B | Tissue_A |
| Control_03 | Control | 3 | Batch_A | Tissue_A |
| Treatment_01 | Treatment | 1 | Batch_B | Tissue_A |
| Treatment_02 | Treatment | 2 | Batch_A | Tissue_A |
| Treatment_03 | Treatment | 3 | Batch_B | Tissue_A |

This table helps identify sample relationships and potential confounders.

### 13.2 Important principle

The experimental design should allow biological condition and technical batch to be distinguished.

If condition and batch are perfectly confounded, statistical correction cannot reliably separate their effects.

---

## 14. DNA Quality and Quantity

DNA quality is important for methylation sequencing.

Bisulfite treatment can further degrade DNA, making starting material quality especially important.

### 14.1 DNA quality assessment

Common measurements include:

- DNA concentration.
- DNA purity.
- DNA integrity.
- Fragment size distribution.

### 14.2 Common instruments

| Instrument | Purpose |
|---|---|
| NanoDrop | Measures absorbance-based concentration and purity |
| Qubit | Fluorescence-based DNA quantification |
| Bioanalyzer | Evaluates nucleic acid fragment distribution |
| TapeStation | Assesses DNA fragment size and integrity |
| Gel electrophoresis | Provides a general assessment of DNA integrity |

### 14.3 Why use more than one method?

Different instruments measure different properties.

For example:

- NanoDrop can identify potential contamination.
- Qubit provides a more specific DNA concentration estimate.
- Bioanalyzer or TapeStation can assess fragment size distribution.

A sample can have an acceptable concentration but poor DNA integrity.

### 14.4 General quality considerations

Before library preparation:

1. Confirm DNA identity.
2. Measure DNA concentration.
3. Assess purity.
4. Check DNA integrity where required.
5. Use consistent extraction procedures.
6. Record sample quality measurements.

Follow the selected library preparation protocol for its specific DNA input requirements.

---

## 15. Sequencing Depth and Coverage

Sequencing depth describes how many sequencing reads cover a particular genomic position or region.

Coverage is important because methylation estimates become more uncertain when few informative reads are available.

### 15.1 Example

Consider one CpG site.

```text
Sample A:

Methylated reads:   8
Unmethylated reads: 2
Coverage:           10

Methylation:        80%
```

```text
Sample B:

Methylated reads:   800
Unmethylated reads: 200
Coverage:           1000

Methylation:        80%
```

Both samples have the same estimated methylation percentage.

However, the estimate from Sample B is based on much greater sequencing coverage.

### 15.2 Why does coverage matter?

Low coverage can produce:

- Unstable methylation estimates.
- Increased sampling uncertainty.
- Missing CpG measurements.
- Reduced ability to identify differentially methylated regions.

### 15.3 Factors affecting sequencing depth

- Genome size.
- Genome-wide versus targeted assay.
- Number of samples.
- DNA complexity.
- Desired sensitivity.
- Expected methylation differences.
- Sequencing platform.
- Analysis method.

### 15.4 Avoid a universal coverage threshold

The minimum acceptable coverage depends on the assay and research question.

A threshold suitable for a targeted promoter study may be inadequate for a genome-wide differential methylation analysis.

Define coverage requirements before analysing the data.

---

## 16. Controls in DNA Methylation Experiments

Controls help determine whether the assay has performed correctly.

### 16.1 Unmethylated control DNA

Unmethylated DNA helps assess whether unmodified cytosines have been converted successfully.

Incomplete conversion can produce false methylation signals.

### 16.2 Methylated control DNA

Fully methylated control DNA helps assess whether methylated cytosines are retained as expected.

### 16.3 Conversion controls

Conversion controls help evaluate the efficiency of bisulfite conversion.

They can include non-CpG cytosines in suitable control sequences or synthetic spike-in controls.

### 16.4 Technical controls

Depending on the experiment, controls may include:

- No-template controls.
- Library preparation controls.
- Sequencing controls.
- Positive and negative assay controls.

### 16.5 Why are controls important?

Without suitable controls, it may be difficult to distinguish biological methylation differences from technical conversion errors.

---

## 17. Batch Effects in Methylation Studies

Batch effects are systematic technical differences between groups of samples processed under different conditions.

Examples include:

- Different DNA extraction batches.
- Different bisulfite conversion batches.
- Different library preparation dates.
- Different sequencing runs.
- Different reagent lots.

### 17.1 Example

```text
Batch 1:

All control samples


Batch 2:

All treatment samples
```

If methylation differs between batches, it becomes difficult to determine whether the difference is biological or technical.

### 17.2 Prevention

- Randomise sample processing.
- Balance groups across batches.
- Use consistent protocols.
- Record processing dates.
- Include batch information in metadata.
- Use appropriate controls.

### 17.3 Statistical correction

Batch effects may sometimes be modelled statistically.

However, statistical correction cannot recover biological information when batch and condition are completely confounded.

Prevention is preferable to relying entirely on computational correction.

---

## 18. Important Consideration: 5mC Versus 5hmC

Standard bisulfite sequencing generally does not distinguish 5-methylcytosine from 5-hydroxymethylcytosine.

Both modifications are commonly read as cytosine after conventional bisulfite conversion.

This can be important in developmental and neural tissues.

### 18.1 Why is 5hmC important?

5hmC is produced through TET-mediated oxidation of 5mC.

It can have biological functions beyond being an intermediate in DNA demethylation.

### 18.2 Methods for distinguishing modifications

Specialised methods include:

- Oxidative bisulfite sequencing (oxBS-seq).
- TET-assisted bisulfite sequencing (TAB-seq).
- Other modification-specific enzymatic approaches.

### 18.3 Practical interpretation

If the research question specifically concerns 5mC, 5hmC or their conversion dynamics, select a method that can distinguish these modifications.

Do not assume that a standard bisulfite methylation value represents 5mC alone.

---

## 19. Practical: Prepare an Experimental Metadata Table in R

Metadata should be organised before downstream methylation analysis.

### 19.1 Create a sample metadata table

```r
sample_metadata <- data.frame(
  Sample_ID = c(
    "Control_01",
    "Control_02",
    "Control_03",
    "Treatment_01",
    "Treatment_02",
    "Treatment_03"
  ),

  Condition = c(
    "Control",
    "Control",
    "Control",
    "Treatment",
    "Treatment",
    "Treatment"
  ),

  Biological_replicate = c(
    1, 2, 3,
    1, 2, 3
  ),

  Batch = c(
    "Batch_A",
    "Batch_B",
    "Batch_A",
    "Batch_B",
    "Batch_A",
    "Batch_B"
  ),

  Tissue = rep("Tissue_A", 6)
)
```

### 19.2 Inspect the metadata

```r
head(sample_metadata)
```

### 19.3 Check sample numbers

```r
table(sample_metadata$Condition)
```

### 19.4 Check batch distribution

```r
table(
  sample_metadata$Condition,
  sample_metadata$Batch
)
```

### 19.5 Check for missing values

```r
colSums(is.na(sample_metadata))
```

### 19.6 Check unique sample identifiers

```r
anyDuplicated(sample_metadata$Sample_ID)
```

A result of zero means there are no duplicated sample identifiers.

### 19.7 Save metadata

```r
write.csv(
  sample_metadata,
  "sample_metadata.csv",
  row.names = FALSE
)
```

This creates a reusable metadata file for downstream analysis.

---

## 20. Common Experimental Design Mistakes

### Mistake 1: Using technical replicates as biological replicates

Repeated measurements of the same DNA sample do not provide independent biological replication.

### Mistake 2: Processing groups in separate batches

This can confound biological and technical effects.

### Mistake 3: Ignoring tissue composition

Bulk methylation data may reflect differences in cell-type proportions.

### Mistake 4: Choosing a sequencing method without considering the question

WGBS, RRBS, targeted sequencing and arrays provide different types of information.

### Mistake 5: Ignoring conversion efficiency

Incomplete conversion can produce incorrect methylation estimates.

### Mistake 6: Using insufficient coverage

Low coverage increases uncertainty and can result in missing methylation measurements.

### Mistake 7: Ignoring 5hmC

Standard bisulfite sequencing does not distinguish 5mC from 5hmC.

### Mistake 8: Failing to document metadata

Missing information about samples, batches and conditions can complicate downstream statistical analysis.

---

## 21. Best Practices Checklist

Before starting a DNA methylation experiment:

- [ ] Define the biological research question.
- [ ] Select an appropriate methylation assay.
- [ ] Confirm the genome assembly.
- [ ] Identify the biological experimental unit.
- [ ] Determine the required number of biological replicates.
- [ ] Estimate sequencing depth or assay coverage.
- [ ] Assess DNA quality and quantity.
- [ ] Include appropriate methylation and conversion controls.
- [ ] Randomise samples across processing batches.
- [ ] Record all relevant sample metadata.
- [ ] Decide whether 5mC and 5hmC need to be distinguished.
- [ ] Document the experimental protocol.

---

## 22. Key Takeaways

1. DNA methylation technologies measure modified cytosines using different chemical, enzymatic or signal-based approaches.
2. Bisulfite conversion changes most unmethylated cytosines into uracil.
3. WGBS provides broad genome-wide methylation information at base resolution.
4. RRBS enriches for selected CpG-rich genomic regions.
5. Targeted bisulfite sequencing focuses on predefined genomic regions.
6. Methylation arrays measure predefined CpG sites.
7. Enzymatic methods provide alternatives to conventional bisulfite conversion.
8. Long-read sequencing can provide DNA sequence and modification information across extended genomic regions.
9. Biological replicates are essential for biological inference.
10. Sequencing coverage affects the reliability of methylation estimates.
11. Conversion controls help detect technical errors.
12. Batch effects must be considered during experimental design.
13. Standard bisulfite sequencing generally does not distinguish 5mC from 5hmC.
14. The best experimental method depends on the biological question, sample requirements and available resources.

---

## 23. References and Documentation

1. Bioconductor: https://www.bioconductor.org/
2. Bismark: https://www.bioinformatics.babraham.ac.uk/projects/bismark/
3. Bismark GitHub: https://github.com/FelixKrueger/Bismark
4. Illumina DNA Methylation: https://www.illumina.com/
5. Oxford Nanopore Technologies: https://nanoporetech.com/
6. Pacific Biosciences: https://www.pacb.com/
7. Krueger F and Andrews SR. (2011). Bismark: a flexible aligner and methylation caller for Bisulfite-Seq applications. *Bioinformatics*.
8. Meissner A et al. (2005). Reduced representation bisulfite sequencing for comparative high-resolution DNA methylation analysis. *Nucleic Acids Research*.
9. Booth MJ et al. (2012). Quantitative sequencing of 5-methylcytosine and 5-hydroxymethylcytosine at single-base resolution. *Science*.
10. Vaisvila R et al. (2021). Enzymatic methyl sequencing detects DNA methylation at single-base resolution from picograms of DNA. *Genome Research*.
