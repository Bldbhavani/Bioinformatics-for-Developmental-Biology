
# 07. Comparing Splicing Tools and Interpreting Functional Consequences

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the different levels of alternative splicing analysis.
- Compare DEXSeq, rMATS and IsoformSwitchAnalyzeR.
- Understand the differences in their inputs, statistical approaches and outputs.
- Select an appropriate tool for a research question.
- Interpret differential exon usage and alternative splicing events.
- Understand PSI, ΔPSI, isoform fraction and differential isoform usage.
- Distinguish statistical significance from biological significance.
- Understand how alternative splicing can affect protein structure and function.
- Integrate results from multiple splicing analysis tools.
- Prioritise candidate events for further investigation.
- Recognise common interpretation errors.
- Prepare a reproducible alternative splicing analysis report.

---

## 2. Introduction

Alternative splicing can be investigated at different levels.

A gene may contain several exons and produce multiple transcript isoforms.

RNA-seq data can therefore be analysed to identify:

1. Changes in individual exon usage.
2. Changes in defined alternative splicing events.
3. Changes in the relative abundance of complete transcript isoforms.
4. Potential functional consequences of transcript changes.

Different bioinformatics tools focus on different aspects of this process.

In the previous chapters, we used:

- DEXSeq for differential exon usage.
- rMATS for differential alternative splicing events.
- IsoformSwitchAnalyzeR for transcript-level isoform usage and predicted functional consequences.

These tools are complementary rather than interchangeable.

---

## 3. Three levels of splicing analysis

### 3.1 Differential exon usage

Differential exon usage investigates whether an exon is used differently between experimental conditions.

Example:

```text
CONTROL

Exon 1 ---- Exon 2 ---- Exon 3 ---- Exon 4


TREATED

Exon 1 ---------------- Exon 3 ---- Exon 4
```

In this example, Exon 2 appears to be used less frequently in the treated condition.

DEXSeq can identify exons with differential usage.

### 3.2 Differential alternative splicing events

This analysis focuses on defined splicing patterns.

Examples include:

- Skipped exon (SE).
- Retained intron (RI).
- Alternative 5' splice site (A5SS).
- Alternative 3' splice site (A3SS).
- Mutually exclusive exons (MXE).

rMATS identifies and tests these event types.

### 3.3 Differential isoform usage

This analysis investigates whether the relative abundance of complete transcript isoforms changes between conditions.

Example:

```text
CONTROL

Isoform A: 80%
Isoform B: 20%


TREATED

Isoform A: 30%
Isoform B: 70%
```

IsoformSwitchAnalyzeR can identify transcript-level usage changes and investigate their predicted consequences.

### Summary

| Analysis level | Main question | Example tool |
|---|---|---|
| Exon level | Does an exon show differential usage? | DEXSeq |
| Event level | Does a defined splicing event change? | rMATS |
| Transcript level | Does relative isoform usage change? | IsoformSwitchAnalyzeR |
| Functional consequence | What might the transcript change affect? | IsoformSwitchAnalyzeR with annotation tools |

---

## 4. Comparing DEXSeq, rMATS and IsoformSwitchAnalyzeR

### 4.1 DEXSeq

DEXSeq is used to identify differential exon usage between conditions.

It evaluates exon-level read counts in the context of the corresponding gene.

Main purpose:

- Detect changes in exon usage.
- Identify exons showing differential usage.
- Investigate changes in exon inclusion or exclusion patterns.

Typical input:

- RNA-seq read alignments or exon count data.
- Gene and exon annotation.
- Sample information.
- Experimental design.

Typical output:

- Exon identifiers.
- Gene identifiers.
- Statistical test results.
- Fold-change-related estimates.
- p-values.
- Adjusted p-values.

DEXSeq is useful when the research question concerns which exons change their usage between conditions.

### 4.2 rMATS

rMATS identifies differential alternative splicing events.

It uses RNA-seq alignment evidence to investigate defined event categories.

Main purpose:

- Identify alternative splicing events.
- Estimate exon inclusion levels.
- Compare inclusion between conditions.
- Calculate changes in PSI.
- Test statistical significance.

Typical input:

- BAM alignment files.
- GTF annotation.
- Sample replicate lists.
- Read length and library information.

Typical output:

- Event identifiers.
- Gene identifiers.
- Event coordinates.
- Inclusion and skipping read counts.
- PSI estimates.
- ΔPSI.
- p-values.
- FDR.

rMATS is useful when the research question concerns specific alternative splicing events.

### 4.3 IsoformSwitchAnalyzeR

IsoformSwitchAnalyzeR investigates differential transcript isoform usage.

It can also analyse predicted functional consequences associated with transcript switches.

Main purpose:

- Identify differential isoform usage.
- Detect isoform switches.
- Compare transcript abundance between conditions.
- Investigate ORF changes.
- Examine predicted protein-domain changes.
- Summarise potential functional consequences.

Typical input:

- Transcript-level quantification.
- Transcript annotation.
- Transcript sequences.
- Sample design matrix.

Typical output:

- Transcript-level abundance and usage information.
- Differential isoform usage statistics.
- Isoform switch summaries.
- Predicted functional consequences.
- Visualisations.

It is useful when the research question concerns complete transcript isoforms and their possible biological implications.

### 4.4 Comparison table

| Feature | DEXSeq | rMATS | IsoformSwitchAnalyzeR |
|---|---|---|---|
| Main analysis | Exon usage | Splicing events | Isoform usage |
| Analysis level | Exon | Event | Transcript |
| Requires BAM | Common workflow uses BAM-derived counts | Yes | Not necessarily |
| Requires GTF | Yes | Yes | Yes |
| Transcript quantification | Not its primary input | Not its primary input | Yes |
| PSI-related analysis | Not its primary output | Yes | Isoform fraction |
| Functional consequence analysis | Limited | Limited | Supported |
| Protein-domain analysis | No built-in comprehensive workflow | No built-in comprehensive workflow | Supported through annotation integration |
| Main result | Differential exon usage | Differential splicing events | Differential isoform usage and switches |

---

## 5. Understanding the statistical measurements

Different tools report different measurements.

It is important to understand what each measurement represents.

### 5.1 PSI

PSI stands for Percent Spliced In.

It estimates the proportion of transcripts or supporting reads that include a particular alternative exon or event, according to the event-specific calculation.

For example:

```text
PSI = 0.80
```

This indicates approximately 80% inclusion under the relevant event definition.

### 5.2 ΔPSI

ΔPSI represents the difference in PSI between two conditions.

For example:

```text
Control PSI = 0.70
Treated PSI = 0.30

ΔPSI = Treated PSI - Control PSI

ΔPSI = 0.30 - 0.70

ΔPSI = -0.40
```

The negative value indicates reduced inclusion in the treated condition.

A positive value indicates increased inclusion in the treated condition, when calculated using the same subtraction order.

Always check the condition order used by the software.

### 5.3 Isoform fraction

Isoform fraction describes the relative contribution of a transcript isoform within the expression of its gene.

Example:

```text
Gene A

Isoform 1: 75%
Isoform 2: 25%
```

The fractions describe the relative transcript composition.

### 5.4 dIF

dIF means difference in isoform fraction.

It measures the change in relative isoform usage between conditions.

Example:

```text
Control:

Isoform A = 80%
Isoform B = 20%


Treated:

Isoform A = 30%
Isoform B = 70%
```

For Isoform A:

```text
dIF = 30% - 80%

dIF = -50 percentage points
```

For Isoform B:

```text
dIF = 70% - 20%

dIF = +50 percentage points
```

The sign indicates the direction of the change.

Check the software's reported contrast and sign convention before interpreting dIF.

### 5.5 p-value and FDR

A p-value measures the statistical evidence against the null hypothesis under the selected statistical model.

FDR stands for False Discovery Rate.

FDR correction accounts for multiple statistical tests.

For example:

```text
p-value = 0.001
FDR = 0.02
```

The adjusted result remains statistically significant at an FDR threshold of 0.05.

However, statistical significance alone does not establish biological importance.

---

## 6. Statistical significance versus biological significance

These are two different concepts.

### 6.1 Statistical significance

Statistical significance indicates that the observed difference is unlikely under the statistical null model, given its assumptions.

It is influenced by:

- Effect size.
- Biological variability.
- Sequencing depth.
- Number of biological replicates.
- Statistical model.
- Multiple-testing correction.

### 6.2 Biological significance

Biological significance concerns whether the observed change is meaningful for the biological system.

For example, an exon inclusion change may be statistically significant but have no detectable effect on protein function.

Another event may have a moderate statistical effect but remove an important protein domain.

### 6.3 Example

Consider two hypothetical events:

| Event | ΔPSI | FDR | Interpretation |
|---|---:|---:|---|
| Event A | 0.05 | 0.001 | Small but statistically significant change |
| Event B | 0.45 | 0.03 | Larger change with statistical support |

Event B has a larger estimated change in inclusion.

However, neither event should automatically be considered more biologically important without examining:

- Gene function.
- Transcript structure.
- Protein consequences.
- Expression level.
- Supporting evidence.
- Biological context.

---

## 7. Understanding functional consequences

Alternative splicing can change the structure and properties of the resulting transcript and, in some cases, the encoded protein.

### 7.1 Exon skipping

When an exon is skipped, the resulting transcript may have a shorter coding sequence.

Possible consequences:

- Loss of amino acids.
- Loss of a protein domain.
- Change in reading frame.
- Introduction of a premature stop codon.

### 7.2 Intron retention

When an intron is retained, the transcript may contain additional sequence.

Possible consequences:

- Change in coding sequence.
- Premature stop codon.
- Altered transcript stability.
- Nuclear retention.
- Nonsense-mediated decay.

Not every retained intron has these effects.

### 7.3 Alternative splice sites

Alternative 5' or 3' splice sites can change exon boundaries.

This may add or remove a small number of nucleotides or a larger sequence segment.

Possible consequences:

- Change in protein length.
- Altered amino acid sequence.
- Reading-frame disruption.
- Changes in functional regions.

### 7.4 Mutually exclusive exons

Two alternative exons may be used in different transcript isoforms.

The alternative exons may encode different amino acid sequences or protein regions.

### 7.5 Untranslated regions

Alternative splicing may change the 5' or 3' untranslated regions.

UTR changes can affect:

- mRNA stability.
- Translation efficiency.
- RNA localisation.
- Regulatory binding sites.
- MicroRNA-associated regulation.

These effects require suitable evidence and should not be inferred solely from the presence of a UTR change.

---

## 8. Reading-frame changes

A reading frame determines how nucleotide triplets are translated into amino acids.

Coding sequences are translated in groups of three nucleotides.

### 8.1 In-frame changes

If the length of an inserted or removed coding sequence is divisible by three, the reading frame may be maintained.

Example:

```text
Original coding sequence:

ATG AAA CCC GGG TAA


After removal of one codon:

ATG AAA GGG TAA
```

The reading frame remains unchanged in this simplified example.

The resulting protein is shorter.

### 8.2 Frameshift changes

If the number of inserted or removed coding nucleotides is not divisible by three, the reading frame may change.

Example:

```text
Original:

ATG AAA CCC GGG TAA


After removal of one nucleotide:

ATG AAC CCG GGT AA...
```

The downstream codons change.

This may introduce a premature termination codon.

### 8.3 Nonsense-mediated decay

Nonsense-mediated decay (NMD) is a cellular quality-control pathway that can identify and degrade certain transcripts containing premature termination codons.

Some alternative splicing events may produce transcripts that are susceptible to NMD.

However:

- Not every premature stop codon triggers NMD.
- NMD susceptibility depends on transcript structure and context.
- Predicted NMD is not proof that degradation occurs in the cell.

---

## 9. Protein-domain changes

Protein domains are structural or functional units within proteins.

Alternative splicing can change the domain composition of a protein.

Example:

```text
Isoform A:

[Domain 1] ---- [Domain 2] ---- [Domain 3]


Isoform B:

[Domain 1] -------------------- [Domain 3]
```

Isoform B lacks Domain 2.

This may influence:

- Protein interactions.
- Enzymatic activity.
- Binding specificity.
- Cellular localisation.
- Protein stability.

### Important

A predicted domain loss does not automatically prove that the protein loses its biological function.

Additional structural, biochemical or experimental evidence is required.

---

## 10. How to combine the results of multiple tools

Using multiple tools can help investigate different aspects of the same biological question.

However, their results should not be treated as identical.

### 10.1 Example workflow

```text
RNA-seq FASTQ files
       |
       v
Quality control
       |
       v
Read alignment and transcript quantification
       |
       +----------------------+
       |                      |
       v                      v
DEXSeq                   rMATS
       |                      |
       v                      v
Differential exon       Differential splicing
usage                   event analysis
       |                      |
       +----------+-----------+
                  |
                  v
        Candidate event comparison
                  |
                  v
       Transcript-level quantification
                  |
                  v
        IsoformSwitchAnalyzeR
                  |
                  v
       Predicted functional consequences
                  |
                  v
       Biological interpretation
```

### 10.2 Why compare results?

Suppose rMATS identifies a skipped exon event.

You can investigate:

1. Does DEXSeq also identify differential usage of the corresponding exon?
2. Which transcript isoforms contain the exon?
3. Does the event alter the transcript coding sequence?
4. Does the event change the predicted protein structure?
5. Is the event consistent across biological replicates?

This creates a more complete interpretation than relying on a single result table.

### 10.3 Do not expect identical results

DEXSeq, rMATS and IsoformSwitchAnalyzeR use different statistical approaches and analysis units.

For example:

- DEXSeq tests exon usage.
- rMATS tests defined splicing events.
- IsoformSwitchAnalyzeR tests transcript isoform usage.

An exon-level difference may not correspond to a clearly identifiable isoform switch.

Similarly, a transcript switch may involve several exon changes.

Differences between tools are therefore not automatically errors.

---

## 11. Compare candidate events

A useful way to integrate results is to create a candidate comparison table.

Example structure:

| Gene | Event | DEXSeq | rMATS | IsoformSwitchAnalyzeR |
|---|---|---|---|---|
| Gene A | Exon skipping | Supported | Supported | Switch detected |
| Gene B | Intron retention | Supported | Not detected | No switch |
| Gene C | Alternative 3' site | Not detected | Supported | Switch detected |

The entries above are illustrative.

A result should be marked as supported only after applying the chosen statistical criteria and checking the underlying identifiers and evidence.

### 11.1 Matching results

Different tools may use different event and transcript identifiers.

Matching results may require:

- Gene identifiers.
- Chromosome.
- Genomic coordinates.
- Strand.
- Exon boundaries.
- Transcript identifiers.

Do not match events using gene names alone.

A single gene may contain several alternative splicing events.

### 11.2 Create a comparison table in R

Suppose you have prepared separate result tables with a common gene identifier.

```r
library(dplyr)

comparison <- full_join(
    dexseq_results,
    rmats_results,
    by = "gene_id"
) %>%
    full_join(
        isoform_switch_results,
        by = "gene_id"
    )

head(comparison)
```

This is a simple gene-level comparison.

It does not establish that the same event has been detected by all three tools.

For event-level matching, use additional information such as chromosome, strand and exon coordinates.

---

## 12. Prioritise candidate splicing events

Not every statistically significant event requires experimental validation.

Candidate prioritisation helps identify events that are most relevant to the research question.

### 12.1 Suggested criteria

Consider:

1. Statistical support.
2. Magnitude of change.
3. Expression level.
4. Consistency across biological replicates.
5. Agreement with complementary analysis methods.
6. Effect on coding sequence.
7. Predicted protein-domain changes.
8. Relevance to the biological process.
9. Availability of suitable experimental validation methods.

### 12.2 Example prioritisation table

| Criterion | What to investigate |
|---|---|
| Statistical evidence | FDR and p-value |
| Effect size | ΔPSI or dIF |
| Transcript support | Expression and read evidence |
| Reproducibility | Consistency between replicates |
| Protein consequences | ORF and domain changes |
| Biological relevance | Gene function and pathway |
| Validation | RT-PCR or other suitable assays |

### Important

Avoid selecting candidates solely because they have the smallest p-values.

Biological relevance and supporting evidence should also be considered.

---

## 13. Experimental validation

Computational analysis identifies candidate events.

Experimental validation helps confirm whether the predicted splicing changes occur in the biological samples.

### 13.1 RT-PCR

Reverse transcription PCR can be used to investigate specific alternative splicing events.

For example, primers can be designed around a candidate skipped exon.

The resulting PCR products may differ in size depending on exon inclusion or skipping.

### 13.2 RT-qPCR

RT-qPCR can be used to quantify transcript-specific expression when suitable isoform-specific assays are available.

Primer specificity should be checked carefully.

### 13.3 Sanger sequencing

Sanger sequencing of selected RT-PCR products can confirm the exon junction structure.

### 13.4 Long-read sequencing

Long-read RNA sequencing can provide evidence for complete transcript structures.

It can help distinguish transcript isoforms that share many exons.

### 13.5 Protein-level validation

If a switch is predicted to change protein structure or abundance, additional methods may be required.

Examples include:

- Western blotting.
- Targeted proteomics.
- Mass spectrometry.
- Immunoprecipitation.
- Functional assays.

The appropriate validation method depends on the predicted consequence and the biological question.

---

## 14. Common interpretation mistakes

### Mistake 1: Treating gene expression as isoform usage

A change in total gene expression does not automatically indicate an isoform switch.

Always distinguish gene-level abundance from relative transcript abundance.

### Mistake 2: Treating every differential exon as a complete isoform switch

A differential exon usage result does not necessarily establish which complete transcript isoform changed.

Use transcript-level evidence when making isoform-level claims.

### Mistake 3: Treating PSI and isoform fraction as identical

PSI is generally associated with the inclusion level of a defined splicing event.

Isoform fraction describes the relative abundance of a transcript within its gene.

They measure related but different features.

### Mistake 4: Interpreting FDR as biological importance

A low FDR indicates statistical evidence after multiple-testing correction.

It does not establish functional importance.

### Mistake 5: Assuming predicted domain loss means loss of protein function

A predicted domain change is a hypothesis.

Protein expression, structure and functional activity may need experimental investigation.

### Mistake 6: Ignoring transcript annotation quality

Incomplete or outdated annotations can affect transcript quantification and isoform interpretation.

Use compatible reference files and document their versions.

### Mistake 7: Treating different tools as independent confirmation without checking event identity

Two tools may report changes in the same gene but identify different events.

Check genomic coordinates, exon structures and transcript relationships before describing them as the same event.

### Mistake 8: Ignoring biological replication

Technical replicates are not substitutes for biological replicates.

Statistical confidence depends on the experimental design and biological variability.

---

## 15. Practical interpretation example

Consider a hypothetical experiment comparing control and treated cells.

The analysis identifies a skipped exon in Gene X.

### Step 1: rMATS result

```text
Event type: SE
Control PSI: 0.75
Treated PSI: 0.30
ΔPSI: -0.45
FDR: 0.01
```

Interpretation:

The exon shows reduced inclusion in the treated condition.

### Step 2: DEXSeq result

DEXSeq also identifies differential usage of the corresponding exon.

Interpretation:

There is additional exon-level evidence supporting a change in exon usage.

### Step 3: Transcript-level analysis

IsoformSwitchAnalyzeR identifies a change in relative abundance between two transcript isoforms.

Interpretation:

The exon change may contribute to a change in transcript isoform composition.

### Step 4: Functional consequence

The skipped exon overlaps a predicted coding region.

ORF analysis suggests that exon removal may alter the protein sequence.

Interpretation:

The event may have a predicted coding consequence.

### Step 5: Biological conclusion

A suitable conclusion would be:

"The treated condition showed reduced inclusion of a candidate exon in Gene X, supported by differential splicing and exon-usage analyses. Transcript-level analysis also indicated a change in relative isoform abundance. The predicted coding consequence requires further investigation and experimental validation."

Avoid concluding that Gene X has lost its protein function without supporting evidence.

---

## 16. Reporting alternative splicing results

A good report should explain the analysis and provide enough information for another researcher to understand and reproduce it.

### 16.1 Methods section

Include:

- RNA-seq dataset.
- Reference genome.
- Annotation source and release.
- Read alignment method.
- Transcript quantification method.
- DEXSeq version and settings.
- rMATS version and settings.
- IsoformSwitchAnalyzeR version and settings.
- Statistical design.
- Biological replicate numbers.
- Multiple-testing correction.
- Filtering criteria.
- Thresholds used to identify candidate events.
- Functional annotation tools.

### 16.2 Results section

Report:

- Number of genes analysed.
- Number of significant differential exon-usage results.
- Number of significant alternative splicing events.
- Distribution of event types.
- Number of significant isoform switches.
- Direction and magnitude of changes.
- Predicted functional consequences.
- Candidate genes selected for further investigation.

Only report numbers obtained from the actual analysis.

### 16.3 Visualisations

Useful figures include:

- Volcano plots.
- PSI comparison plots.
- Exon inclusion diagrams.
- Transcript structure plots.
- Isoform usage plots.
- Protein-domain diagrams.
- Heatmaps of selected events.

### 16.4 Suggested result table

| Gene | Event type | ΔPSI | FDR | Isoform switch | Predicted consequence |
|---|---|---:|---:|---|---|
| Gene A | SE | -0.35 | 0.01 | Yes | Possible coding change |
| Gene B | RI | 0.28 | 0.03 | No | Further investigation |
| Gene C | A3SS | 0.42 | 0.02 | Yes | Possible domain change |

The values are illustrative.

A final report should include the relevant event identifiers and transcript identifiers, not only gene names.

---

## 17. Choosing the right tool

The choice of tool should begin with the biological question.

| Research question | Suitable approach |
|---|---|
| Which exons change their usage? | DEXSeq |
| Which skipped exons are different between conditions? | rMATS |
| Which introns are retained differently? | rMATS |
| Which alternative splice sites change? | rMATS |
| Which complete transcript isoforms change in relative abundance? | IsoformSwitchAnalyzeR |
| Could an isoform switch alter protein domains? | IsoformSwitchAnalyzeR with functional annotation |
| Is a candidate exon included in the transcript? | Exon/junction evidence and event-level analysis |
| Is the predicted protein change real? | Experimental validation |

### Practical recommendation

For a broad RNA-seq alternative splicing investigation:

1. Start with reliable RNA-seq quality control.
2. Confirm the reference annotation.
3. Use a suitable event-level or exon-level method.
4. Perform transcript-level analysis when complete isoform changes are relevant.
5. Integrate the findings carefully.
6. Prioritise biologically relevant candidates.
7. Validate important events experimentally.

Do not run every tool automatically if the research question does not require it.

---

## 18. Limitations of alternative splicing analysis

Computational splicing analysis has several limitations.

### 18.1 Short-read ambiguity

Short reads may map to multiple transcript isoforms because transcripts can share large portions of their sequences.

This makes transcript abundance estimation uncertain.

### 18.2 Transcript annotation dependence

Missing or incorrect transcript annotations can affect the detection and interpretation of splicing events.

### 18.3 Low-expression transcripts

Lowly expressed transcripts may have insufficient read support for reliable quantification.

### 18.4 Biological variability

Differences between biological replicates can affect statistical power.

### 18.5 Incomplete transcript reconstruction

A detected event does not necessarily reveal the complete structure of the resulting transcript.

### 18.6 Predicted functional consequences

A computationally predicted ORF or domain change does not establish that the resulting protein is produced or functional.

### 18.7 Statistical model differences

Different tools use different statistical models and assumptions.

Their results may differ even when analysing the same dataset.

### 18.8 Need for experimental evidence

RNA-seq analysis provides evidence of transcript-level changes.

Additional experiments may be required to establish the resulting effects on proteins and cellular function.

---

## 19. Reproducibility checklist

### Data and references

- [ ] RNA-seq samples documented.
- [ ] Biological replicates identified.
- [ ] Reference genome recorded.
- [ ] GTF annotation release recorded.
- [ ] Transcriptome reference recorded.
- [ ] Quality control completed.

### Analysis

- [ ] Analysis question clearly defined.
- [ ] Appropriate tool selected.
- [ ] Software versions recorded.
- [ ] Experimental design documented.
- [ ] Filtering thresholds documented.
- [ ] Statistical correction documented.
- [ ] Transcript identifiers checked.
- [ ] Event identifiers checked.

### Interpretation

- [ ] Gene-level expression distinguished from isoform usage.
- [ ] PSI and dIF interpreted correctly.
- [ ] Effect sizes examined.
- [ ] Statistical significance assessed.
- [ ] Transcript structures reviewed.
- [ ] Functional consequences treated as predictions.
- [ ] Candidate events prioritised using biological context.

### Reporting

- [ ] Methods documented.
- [ ] Results tables saved.
- [ ] Visualisations saved.
- [ ] Reference versions recorded.
- [ ] Limitations reported.
- [ ] Validation requirements described.

---

## 20. Chapter summary

In this chapter, we compared three important approaches to alternative splicing analysis.

### DEXSeq

Used for differential exon usage.

### rMATS

Used for detecting and testing defined alternative splicing events.

### IsoformSwitchAnalyzeR

Used for differential transcript isoform usage, isoform switching and predicted functional consequences.

We also learned how to:

- Interpret PSI and ΔPSI.
- Understand isoform fraction and dIF.
- Distinguish statistical and biological significance.
- Investigate reading-frame changes.
- Understand predicted ORF and protein-domain changes.
- Integrate results from different tools.
- Prioritise candidate splicing events.
- Plan experimental validation.
- Report alternative splicing results reproducibly.

The most important principle is to match the analysis method to the biological question.

A change in exon usage, a differential splicing event and an isoform switch are related but distinct observations.

Combining their evidence carefully can provide a more complete understanding of transcript regulation.

---

## 21. References and documentation

- DEXSeq: https://bioconductor.org/packages/DEXSeq/
- rMATS: https://github.com/Xinglab/rmats-turbo
- IsoformSwitchAnalyzeR: https://bioconductor.org/packages/IsoformSwitchAnalyzeR/
- IsoformSwitchAnalyzeR documentation: https://bioconductor.org/packages/release/bioc/vignettes/IsoformSwitchAnalyzeR/inst/doc/IsoformSwitchAnalyzeR.html
- Salmon: https://salmon.readthedocs.io/
- satuRn: https://bioconductor.org/packages/satuRn/
- Ensembl: https://www.ensembl.org/
- NCBI Gene: https://www.ncbi.nlm.nih.gov/gene/
- InterPro: https://www.ebi.ac.uk/interpro/
- Pfam: https://pfam.xfam.org/
