
# 03. NGS Experimental Design and Library Preparation

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why experimental design is important in NGS experiments.
- Identify biological and technical replicates.
- Understand controls, randomisation and batch effects.
- Distinguish DNA sequencing and RNA sequencing sample preparation.
- Explain the purpose of DNA fragmentation.
- Describe the major stages of sequencing library preparation.
- Understand adapters, indexes, barcodes and unique molecular identifiers.
- Explain sample indexing and multiplexing.
- Understand library quantification and quality assessment.
- Explain library pooling and sequencing preparation.
- Identify common problems during library preparation.
- Understand how experimental design affects downstream bioinformatics analysis.

---

## 2. Introduction to NGS experimental design

NGS experimental design refers to planning a sequencing experiment before collecting samples and generating sequencing data.

A well-designed experiment helps researchers obtain reliable data that can answer a specific biological question.

The experimental design determines:

- Which biological samples will be collected.
- How many samples will be included.
- Which experimental groups will be compared.
- How many biological replicates are required.
- Which sequencing application will be used.
- Which sequencing platform is appropriate.
- How much sequencing data is required.
- Which controls and quality checks are necessary.

### Why is experimental design important?

Even advanced sequencing technology cannot correct a poorly designed experiment.

For example, imagine that a researcher wants to investigate gene expression differences between control and treated embryos.

The researcher collects:

- Control embryos.
- Treated embryos.

If all control samples are processed on one day and all treated samples are processed on another day, differences between groups may be caused by experimental conditions or processing batches rather than treatment.

This makes biological interpretation difficult.

A suitable experimental design attempts to minimise such confounding factors.

---

## 3. Defining the biological research question

The first step in an NGS experiment is to identify the biological question.

The research question determines the type of sequencing experiment required.

### Examples

| Biological question | Suitable sequencing application |
|---|---|
| Which genes are expressed differently between two conditions? | Bulk RNA-seq |
| Which genetic variants are present in a sample? | Whole-genome sequencing |
| Which coding-region variants are present? | Whole-exome sequencing |
| Which cell populations are present in a tissue? | Single-cell RNA-seq |
| Which genomic regions are accessible? | ATAC-seq |
| Which DNA regions are methylated? | DNA methylation sequencing |
| Which transcript isoforms are expressed? | Long-read RNA sequencing |

### Example: Developmental biology

**Research question:**

How does gene expression change between early and later embryonic developmental stages?

Possible experimental design:

- Collect embryos at different developmental stages.
- Extract RNA from each biological sample.
- Prepare RNA-seq libraries.
- Sequence the libraries.
- Quantify gene expression.
- Compare expression between developmental stages.

The resulting data can help identify genes associated with developmental progression.

**Important:** The sequencing application must match the biological question. RNA-seq is appropriate for studying transcript abundance, whereas DNA sequencing is used to investigate genomic sequence information.

---

## 4. Biological replicates and technical replicates

Replication is essential for reliable experimental design.

There are two important types of replicates.

### 4.1 Biological replicates

Biological replicates are independently collected biological samples representing the biological variation within an experimental group.

Examples:

- Embryos collected from independent biological units.
- Independent cell culture experiments.
- Tissue samples from different animals.
- Independent patient samples.

Biological replicates help researchers estimate biological variability.

### 4.2 Technical replicates

Technical replicates are repeated measurements of the same biological material.

Examples:

- Repeated measurements of the same RNA sample.
- Repeated library preparation from the same RNA sample.
- Repeated sequencing of the same library.

Technical replicates help assess technical variability.

### Comparison

| Feature | Biological replicate | Technical replicate |
|---|---|---|
| Represents | Biological variation | Technical variation |
| Source | Independent biological samples | Repeated measurement of the same material |
| Main purpose | Estimate biological variability | Assess technical consistency |
| Role in statistical analysis | Usually essential for biological comparisons | Does not replace biological replication |

### Example

Suppose a researcher investigates gene expression in control and treated embryos.

| Group | Sample IDs |
|---|---|
| Control | C1, C2, C3 |
| Treated | T1, T2, T3 |

If each sample represents an independently collected biological unit, there are three biological replicates per group.

Sequencing each sample twice does not automatically create six biological replicates.

**Important:** The experimental unit must be defined correctly. Multiple cells, sequencing reads or technical wells from the same biological sample are not automatically independent biological replicates.

---

## 5. Controls in NGS experiments

Controls help identify technical problems and improve interpretation.

The type of control depends on the sequencing application.

### 5.1 Negative controls

Negative controls help identify contamination or background signals.

Examples:

- No-template controls in targeted amplification experiments.
- Extraction blanks.
- Reagent blanks.

### 5.2 Positive controls

Positive controls contain material expected to produce a known result.

They help confirm that the experimental procedure is functioning correctly.

Examples:

- A reference DNA sample.
- A well-characterised RNA sample.
- A known positive target in a targeted sequencing assay.

### 5.3 Reference samples

A reference sample can be used to compare results across experiments or sequencing runs.

Reference materials are particularly useful when monitoring consistency over time.

### 5.4 PhiX control

PhiX is a control library used in certain Illumina sequencing workflows.

It can help with instrument calibration and provide additional sequence diversity, particularly for low-diversity libraries.

Its use and proportion depend on the instrument, library type and sequencing protocol.

---

## 6. Randomisation and batch effects

### 6.1 What is randomisation?

Randomisation means assigning samples to experimental or processing conditions in a way that avoids systematic bias.

For example, samples from control and treated groups should ideally be distributed across processing batches rather than processing every control sample first and every treated sample later.

### 6.2 What are batch effects?

Batch effects are systematic differences caused by technical or processing conditions rather than the biological condition being investigated.

Possible sources include:

- Different RNA extraction dates.
- Different library preparation batches.
- Different reagent lots.
- Different sequencing runs.
- Different operators.
- Different instruments.

### Example

Suppose all control samples are prepared in Batch 1 and all treated samples in Batch 2.

```text
Control samples  ---> Batch 1
Treated samples  ---> Batch 2
```

If gene expression differs between the groups, it may be difficult to determine whether the differences are biological or technical.

A better arrangement distributes both experimental groups across batches.

```text
Batch 1:
Control 1
Treated 1
Control 2

Batch 2:
Treated 2
Control 3
Treated 3
```

This helps reduce the risk of confounding treatment with batch.

### Best practices

- Randomise sample processing where possible.
- Balance experimental groups across batches.
- Record sample collection and processing dates.
- Maintain consistent laboratory protocols.
- Include batch information in the sample metadata.
- Consider batch effects during downstream statistical analysis.

**Important:** Statistical batch correction cannot reliably rescue an experiment in which batch and biological condition are completely confounded.

---

## 7. Sample collection and preparation

Before library preparation, biological material must be collected and processed appropriately.

The preparation depends on whether the experiment involves DNA, RNA or another type of nucleic acid.

### 7.1 DNA sequencing

For DNA sequencing, genomic DNA is extracted from the biological sample.

Examples of starting materials include:

- Blood.
- Tissue.
- Cultured cells.
- Microbial samples.
- Embryonic tissue.

The extracted DNA is assessed for:

- Concentration.
- Purity.
- Integrity.
- Suitability for the intended sequencing application.

### 7.2 RNA sequencing

For RNA sequencing, RNA is extracted from the biological sample.

RNA is more sensitive to degradation than DNA.

Therefore, RNA quality is an important consideration.

Examples of RNA quality measurements include:

- RNA concentration.
- RNA integrity number (RIN), where applicable.
- RNA fragment size distribution.
- Presence of contamination.

### 7.3 Why is sample quality important?

Poor-quality starting material can affect:

- Library preparation efficiency.
- Fragment distribution.
- Sequencing quality.
- Gene expression measurements.
- Detection of low-abundance transcripts.

For example, degraded RNA may produce biased RNA-seq libraries because some transcript regions may be lost more readily than others.

**Important:** Sample quality requirements depend on the library preparation method. Some specialised protocols are designed for low-input or partially degraded material.

---

## 8. What is library preparation?

Library preparation is the process of converting DNA or RNA-derived material into fragments that can be sequenced by a sequencing platform.

The resulting collection of prepared fragments is called a sequencing library.

A sequencing library typically contains:

- DNA inserts.
- Adapter sequences.
- Index sequences, when multiplexing is required.
- Other platform- or protocol-specific sequences.

### Why is library preparation necessary?

Sequencing instruments cannot usually process untreated biological samples directly.

Library preparation makes the nucleic acid compatible with the sequencing platform.

It also allows researchers to:

- Control fragment size.
- Attach sequencing adapters.
- Identify individual samples.
- Increase library quantity when required.
- Assess library quality before sequencing.

### General library preparation workflow

```text
Biological sample
       |
       v
DNA / RNA extraction
       |
       v
Nucleic acid quality assessment
       |
       v
Fragmentation or other target preparation
       |
       v
End repair / end preparation
       |
       v
Adapter attachment
       |
       v
Indexing (if required)
       |
       v
Library amplification (if required)
       |
       v
Library purification
       |
       v
Library quality assessment
       |
       v
Library quantification
       |
       v
Library pooling
       |
       v
Sequencing
```

**Important:** The exact order and number of steps vary between library preparation kits and sequencing platforms. Some methods combine multiple steps into one reaction.

---

## 9. DNA fragmentation

DNA fragmentation is the process of breaking long DNA molecules into smaller fragments.

This is required in many short-read sequencing workflows.

### Why is fragmentation necessary?

The original genomic DNA molecule may be millions or billions of bases long.

Short-read sequencing platforms require DNA fragments within a suitable size range.

Fragmentation produces smaller DNA molecules that can be processed during library preparation.

### Methods of DNA fragmentation

**1. Mechanical fragmentation**

Mechanical methods use physical energy to break DNA into smaller pieces.

Examples include:

- Sonication.
- Focused acoustic shearing.

**2. Enzymatic fragmentation**

Enzymes are used to fragment DNA.

The resulting fragment distribution depends on the enzyme and reaction conditions.

**3. Tagmentation**

Tagmentation combines DNA fragmentation and adapter sequence introduction using a transposase-based process.

This can reduce the number of separate preparation steps.

### Comparison

| Method | Principle |
|---|---|
| Sonication | Physical energy breaks DNA |
| Acoustic shearing | Focused acoustic energy fragments DNA |
| Enzymatic fragmentation | Enzymes cut DNA into smaller fragments |
| Tagmentation | Transposase-mediated fragmentation and adapter tagging |

### What is fragment size selection?

After fragmentation, the library may contain DNA fragments of different lengths.

Size selection is used to enrich fragments within a desired size range.

This may be performed using:

- Magnetic bead-based methods.
- Gel-based methods.
- Other kit-specific approaches.

The appropriate fragment size depends on the sequencing application and protocol.

---

## 10. End repair and A-tailing

After fragmentation, DNA ends may need to be processed before adapter ligation.

### 10.1 End repair

End repair modifies DNA fragment ends to make them compatible with adapter ligation.

Depending on the fragmentation method, DNA fragments may have:

- Uneven ends.
- Single-stranded overhangs.
- Different terminal structures.

End repair helps prepare these ends for the next step.

### 10.2 A-tailing

A-tailing adds an adenine nucleotide to the 3' end of DNA fragments.

In certain Illumina-compatible library preparation protocols, this allows fragments to ligate efficiently to adapters containing a complementary thymine overhang.

**Important:** Not every library preparation method uses a separate end-repair and A-tailing step. Some kits use different adapter chemistries or combined reactions.

---

## 11. Adapter ligation

Adapters are short DNA sequences attached to the ends of DNA fragments.

They are essential for preparing fragments for sequencing.

### What do adapters do?

Adapters may contain sequences required for:

- Flow cell attachment.
- Sequencing primer binding.
- Sample indexing.
- Other platform-specific functions.

### Simplified structure of an adapter-containing DNA fragment

```text
Adapter       DNA insert        Adapter
   |               |               |
   v               v               v

[Adapter]------[DNA fragment]------[Adapter]
```

### Why are adapters important?

Without the appropriate adapters, DNA fragments may not be able to attach to the sequencing platform or interact correctly with the sequencing chemistry.

Adapter design depends on the sequencing platform and library preparation kit.

### Adapter contamination

Sometimes adapter sequences remain in sequencing reads after sequencing.

This can happen when the original DNA fragment is shorter than the sequencing read length.

Adapter contamination is commonly assessed during read quality control.

If necessary, adapter sequences can be removed using trimming tools.

---

## 12. Sample indexing and barcodes

When several samples are sequenced together, each sample needs an identifier.

This is achieved using short nucleotide sequences called indexes or barcodes.

### 12.1 What is an index?

An index is a short nucleotide sequence added to a sequencing library to identify the sample from which a read originated.

Example:

| Sample | Index |
|---|---|
| Sample A | ATCG |
| Sample B | GCTA |
| Sample C | CGAT |

The exact index sequences used in a real experiment are determined by the indexing kit and sequencing protocol.

### 12.2 Single indexing

Single indexing uses one index sequence to identify a sample.

### 12.3 Dual indexing

Dual indexing uses two index sequences, commonly called i5 and i7 in Illumina workflows.

Each library is identified by its combination of index sequences.

### 12.4 Unique dual indexes

Unique dual indexes use a distinct i5 and i7 combination for each sample.

They can help identify and filter unexpected index combinations associated with index misassignment.

### Why is indexing important?

Indexing allows researchers to pool multiple libraries into one sequencing run and separate the reads during data processing.

---

## 13. What is multiplexing?

Multiplexing is the process of combining multiple indexed sequencing libraries and sequencing them together.

Each sample has its own index combination.

After sequencing, the reads are assigned to their corresponding samples using a process called demultiplexing.

### Example

Suppose a researcher has four samples:

| Sample | Index |
|---|---|
| Control 1 | ATCG |
| Control 2 | GCTA |
| Treated 1 | CGAT |
| Treated 2 | TAGC |

The four libraries can be pooled together.

```text
Control 1 library ----\
Control 2 library -----\
Treated 1 library ------> Pooled library
Treated 2 library -----/
                         |
                         v
                     Sequencing
                         |
                         v
                     Raw reads
                         |
                         v
                    Demultiplexing
                         |
        -------------------------------
        |       |        |            |
        v       v        v            v
      C1       C2       T1           T2
```

### Advantages of multiplexing

- Allows multiple samples to be sequenced together.
- Improves sequencing run utilisation.
- Can reduce sequencing cost per sample.
- Allows samples to experience similar run conditions.

### What is demultiplexing?

Demultiplexing is the computational process of separating reads according to their sample indexes.

The sequencing software examines index sequences and assigns reads to the corresponding samples.

Reads with missing or unrecognised index combinations may be assigned to an undetermined category.

### What is index hopping?

Index hopping refers to the unintended reassignment of index sequences between libraries.

This can result in some reads being incorrectly assigned to another sample.

Unique dual indexing is one strategy used to help identify and reduce the impact of index hopping.

**Important:** Multiplexing requires appropriate library quantification and pooling. Simply mixing equal volumes of libraries does not guarantee equal representation of each sample.

---

## 14. Unique molecular identifiers (UMIs)

A Unique Molecular Identifier (UMI) is a short random sequence attached to an original DNA or cDNA molecule during library preparation.

UMIs help distinguish original molecules from copies produced during amplification.

### Why are UMIs useful?

During PCR amplification, one original molecule can produce many copies.

Without additional information, these copies may be counted as separate observations.

UMIs help identify reads originating from the same original molecule.

This can support:

- PCR duplicate identification.
- More accurate molecule counting.
- Error correction in suitable workflows.
- Improved quantification in some sequencing applications.

### UMI vs sample index

These two types of sequences have different purposes.

| Feature | Sample index | UMI |
|---|---|---|
| Main purpose | Identify the sample | Identify the original molecule |
| Usually shared by | Reads from the same indexed sample | Reads derived from the same original molecule |
| Main application | Multiplexing and demultiplexing | Molecule counting and duplicate handling |

**Remember:**

- Index = Which sample did this read come from?
- UMI = Which original molecule did this read come from?

---

## 15. Library amplification

Some library preparation methods use PCR amplification to increase the amount of prepared library.

PCR amplification can also introduce the index sequences or complete adapter structures, depending on the protocol.

### Why is amplification required?

The starting amount of DNA or cDNA may be insufficient for sequencing.

Amplification increases the amount of library material.

### Potential problems

Excessive or biased PCR amplification can cause:

- Unequal representation of DNA fragments.
- Increased duplication.
- GC-content-related bias.
- Reduced library complexity.

### What is library complexity?

Library complexity refers to the diversity of distinct DNA fragments in a sequencing library.

A highly complex library contains many different original molecules.

A library with excessive duplication may contain many copies of a smaller number of original molecules.

### PCR-free library preparation

Some protocols are designed to avoid PCR amplification.

Potential advantages include:

- Reduced PCR-related bias.
- Lower duplication introduced by amplification.
- Better preservation of original fragment representation.

However, PCR-free protocols generally require sufficient high-quality starting material and are not suitable for every application.

---

## 16. Library purification

After library preparation, purification is often required to remove unwanted material.

This may include:

- Free adapters.
- Adapter dimers.
- Enzymes.
- Salts.
- Unincorporated nucleotides.
- Very short DNA fragments.

### What are adapter dimers?

Adapter dimers form when adapter molecules ligate to each other instead of attaching to DNA inserts.

They are unwanted products in a sequencing library.

Adapter dimers can consume sequencing capacity without providing useful biological sequence information.

### Why is purification important?

Purification helps improve library quality and removes unwanted products that may interfere with sequencing.

Magnetic bead-based purification is commonly used in NGS library preparation.

The exact purification procedure depends on the library preparation kit.

---

## 17. Library quality assessment and quantification

After library preparation, the library should be assessed before sequencing.

Two important aspects are:

1. Library quality.
2. Library concentration.

### 17.1 Fragment size assessment

The size distribution of the prepared library can be measured using instruments such as:

- Agilent Bioanalyzer.
- Agilent TapeStation.
- Fragment Analyzer.

These instruments help identify the size distribution and potential unwanted products.

### 17.2 Library concentration measurement

Library concentration can be measured using methods such as:

- Fluorometric DNA quantification.
- Quantitative PCR (qPCR).
- Other validated library quantification methods.

Fluorometric methods measure DNA concentration using fluorescent dyes.

qPCR-based methods can quantify amplifiable library molecules.

### 17.3 Why is library quantification important?

Accurate quantification is important when preparing libraries for sequencing.

If library concentrations are estimated incorrectly:

- Some samples may be overrepresented.
- Other samples may receive fewer reads than expected.
- Sequencing capacity may be used inefficiently.
- Library pooling may become unbalanced.

### 17.4 What should be checked?

| Parameter | Why it matters |
|---|---|
| Library concentration | Determines the amount of library available |
| Fragment size distribution | Identifies the size profile and unwanted products |
| Adapter dimers | Indicates unwanted short library products |
| Library purity | Helps identify contamination |
| Library complexity | Helps assess diversity of original molecules |

**Important:** A library with a high DNA concentration is not necessarily a good-quality library. Fragment distribution, purity and amplifiable library concentration also matter.

---

## 18. Library pooling

After library quality assessment and quantification, individual libraries may be pooled.

Pooling means combining libraries before sequencing.

### What is equimolar pooling?

Equimolar pooling aims to combine libraries so that each contributes approximately the same number of library molecules.

This is different from mixing equal volumes.

Libraries with different concentrations require different volumes to contribute the same number of molecules.

### Example

Suppose two libraries have different concentrations:

| Library | Concentration |
|---|---:|
| Library A | 20 nM |
| Library B | 10 nM |

To contribute equal numbers of molecules, a larger volume of Library B would be required than Library A, assuming comparable library characteristics.

The exact pooling volumes depend on concentration, fragment size and the target number of molecules.

### Why is pooling important?

Pooling determines how sequencing capacity is distributed between samples.

Poor pooling can result in unequal sequencing depth across samples.

**Important:** Equimolar pooling is a starting principle. Actual sequencing representation can still differ because of library composition, fragment characteristics and sequencing behaviour.

---

## 19. Sequencing depth and experimental planning

Sequencing depth refers to the number of sequencing reads or observations available for a sample or genomic region.

The required sequencing depth depends on the application.

### Factors affecting sequencing depth

- Research question.
- Genome size.
- Transcript abundance.
- Sample complexity.
- Sequencing platform.
- Read length.
- Number of samples.
- Required sensitivity.
- Expected biological variation.

### Examples

| Application | Main consideration |
|---|---|
| Whole-genome sequencing | Genome size and required coverage |
| Whole-exome sequencing | Target-region coverage and uniformity |
| Bulk RNA-seq | Gene expression range and biological comparison |
| Single-cell RNA-seq | Number of cells and transcript detection per cell |
| Targeted sequencing | Target-region coverage and variant frequency |
| ATAC-seq | Number of usable fragments and accessibility signal |

### Why is sequencing depth important?

Higher sequencing depth can increase the number of observations available.

However, increasing depth does not automatically improve every aspect of an experiment.

For example:

- It cannot compensate for insufficient biological replication.
- It cannot remove contamination.
- It cannot correct a confounded experimental design.
- It cannot restore severely degraded starting material.

### Sequencing depth vs biological replication

These concepts are different.

**Sequencing depth** increases the number of sequencing observations per sample.

**Biological replication** increases the number of independent biological samples.

For many biological comparisons, adequate biological replication is essential for estimating biological variability.

---

## 20. Example: Designing a bulk RNA-seq experiment

### Research question

Does treatment alter gene expression in cultured cells?

### Experimental groups

- Control group.
- Treated group.

### Example sample design

| Sample ID | Condition | Biological replicate |
|---|---|---|
| C1 | Control | 1 |
| C2 | Control | 2 |
| C3 | Control | 3 |
| T1 | Treated | 1 |
| T2 | Treated | 2 |
| T3 | Treated | 3 |

This is an illustrative design with three biological replicates per condition. The appropriate number of replicates must be determined by the biological system, expected variability, effect size and study requirements.

### Experimental workflow

**Step 1: Sample collection**

Collect independent control and treated biological samples.

**Step 2: RNA extraction**

Extract total RNA from each sample.

**Step 3: RNA quality assessment**

Measure RNA concentration and integrity.

**Step 4: RNA library preparation**

Depending on the research question, use an appropriate method such as:

- Poly(A) selection for many mRNA-focused studies.
- Ribosomal RNA depletion for studies requiring broader RNA representation.

**Step 5: Library preparation**

Convert the selected RNA into a sequencing-compatible library.

**Step 6: Indexing**

Assign a unique index combination to each sample.

**Step 7: Library quality assessment**

Check library concentration and fragment size distribution.

**Step 8: Library pooling**

Pool the libraries according to the required sequencing allocation.

**Step 9: Sequencing**

Sequence the pooled libraries using the selected platform.

**Step 10: Data analysis**

A typical bulk RNA-seq workflow includes:

- FASTQ quality control.
- Adapter and quality trimming, if required.
- Read alignment or transcript quantification.
- Gene-level count generation.
- Count matrix preparation.
- Differential gene expression analysis.

### Simplified workflow

```text
Control samples       Treated samples
      |                      |
      v                      v
  RNA extraction         RNA extraction
      |                      |
      v                      v
  RNA QC                  RNA QC
      |                      |
      v                      v
  Library preparation   Library preparation
      |                      |
      v                      v
  Indexing                Indexing
      |                      |
      ----------- -----------
                  |
                  v
            Library pooling
                  |
                  v
              Sequencing
                  |
                  v
             FASTQ files
                  |
                  v
             Quality control
                  |
                  v
          RNA-seq data analysis
                  |
                  v
       Differential gene expression
```

---

## 21. Example: DNA sequencing library preparation

For a whole-genome DNA sequencing experiment, the general workflow may be:

```text
Biological sample
       |
       v
Genomic DNA extraction
       |
       v
DNA quality assessment
       |
       v
DNA fragmentation
       |
       v
End preparation
       |
       v
Adapter ligation
       |
       v
Indexing
       |
       v
Library amplification (if required)
       |
       v
Library purification
       |
       v
Library quality assessment
       |
       v
Library quantification
       |
       v
Library pooling
       |
       v
Sequencing
       |
       v
FASTQ files
```

The exact procedure depends on the sequencing platform and library preparation kit.

---

## 22. Common problems during library preparation

| Problem | Possible cause | General consideration |
|---|---|---|
| Low library concentration | Low input material or inefficient preparation | Review starting material and preparation protocol |
| Adapter dimers | Adapters ligated without DNA inserts | Review adapter-to-insert ratio and purification |
| Broad fragment distribution | Variable fragmentation or size selection | Review fragmentation and cleanup conditions |
| Unequal sample representation | Inaccurate quantification or pooling | Recheck library quantification and pooling calculations |
| High duplication | Excessive PCR amplification or low library complexity | Review input material and amplification cycles |
| Poor sequencing quality | Low-quality library or sequencing issues | Review library QC and platform-specific run metrics |
| Sample misassignment | Indexing or demultiplexing problems | Verify index sequences and sample sheet |

**Important:** Troubleshooting should be guided by the library preparation kit, platform documentation and laboratory quality-control results. Do not change reaction conditions without checking the relevant protocol.

---

## 23. Best practices

- Define the biological question before starting the experiment.
- Plan biological replication carefully.
- Distinguish biological and technical replicates.
- Include appropriate controls.
- Randomise samples across processing batches where possible.
- Record sample collection and processing information.
- Use high-quality starting DNA or RNA.
- Select the correct library preparation method.
- Use appropriate indexes for multiplexed sequencing.
- Check for adapter dimers and unwanted library products.
- Quantify libraries using a suitable method.
- Pool libraries based on molar concentration rather than equal volume alone.
- Record sequencing platform, read length and sequencing depth.
- Maintain a sample sheet linking sample IDs to experimental metadata.
- Preserve original sample and library identifiers throughout the analysis.

---

## 24. Key takeaways

- Experimental design determines the reliability of NGS results.
- Biological replicates represent independent biological samples.
- Technical replicates assess repeated measurements of the same material.
- Controls help identify contamination and technical problems.
- Randomisation and balanced processing help reduce batch effects.
- Library preparation converts nucleic acid material into a sequencing-compatible library.
- DNA fragmentation produces fragments suitable for sequencing.
- End repair and A-tailing prepare DNA ends for adapter attachment in applicable protocols.
- Adapters allow DNA fragments to interact with the sequencing platform.
- Indexes identify samples during multiplex sequencing.
- UMIs identify original molecules and help distinguish them from amplified copies.
- Demultiplexing separates sequencing reads according to sample indexes.
- Library quality assessment and quantification are important before sequencing.
- Equimolar pooling helps distribute sequencing capacity between libraries.
- Sequencing depth and biological replication are different and cannot replace one another.

---

## 25. Useful resources

### Experimental design

- Illumina NGS Experimental Design and Planning:
  https://www.illumina.com/science/technology/next-generation-sequencing/plan-experiments.html

### Library preparation

- Illumina NGS Library Preparation:
  https://www.illumina.com/techniques/sequencing/ngs-library-prep.html

- Illumina sequencing glossary:
  https://www.illumina.com/science/technology/next-generation-sequencing/beginners/tutorials/glossary.html

### Multiplexing and indexing

- Illumina Multiplex Sequencing:
  https://www.illumina.com/techniques/sequencing/ngs-library-prep/multiplexing.html

- Illumina Unique Dual Indexes:
  https://www.illumina.com/techniques/sequencing/ngs-library-prep/multiplexing/unique-dual-indexes.html

### General sequencing resources

- NCBI:
  https://www.ncbi.nlm.nih.gov/

- European Bioinformatics Institute:
  https://www.ebi.ac.uk/

---

**End of Chapter 03**
