
# 09. Practical Alternative Splicing Exercises and Case Studies

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Apply alternative splicing concepts to practical RNA-seq analysis scenarios.
- Identify appropriate tools for different research questions.
- Interpret exon usage, splicing events and isoform switching.
- Examine alternative splicing result tables.
- Calculate and interpret PSI and changes in isoform fraction.
- Compare findings from DEXSeq, rMATS and IsoformSwitchAnalyzeR.
- Identify possible functional consequences.
- Recognise limitations in computational evidence.
- Develop an analysis strategy for an independent dataset.

---

## 2. Exercise 1: Identify the correct analysis method

For each research question, select the most appropriate method.

| Research question | Suitable method |
|---|---|
| Which exons show differential usage? | DEXSeq |
| Which skipped exon events differ between conditions? | rMATS |
| Which introns show differential retention? | rMATS |
| Which complete transcript isoforms change in relative abundance? | IsoformSwitchAnalyzeR |
| Which predicted isoform switches affect protein domains? | IsoformSwitchAnalyzeR |
| Which alternative splice sites change? | rMATS |

### Practice questions

1. A researcher wants to identify exons that are used differently between control and treated samples. Which tool should be selected?

2. A researcher wants to compare exon inclusion levels between two conditions. Which tool is suitable?

3. A researcher wants to investigate whether a transcript switch removes a protein domain. Which tool is appropriate?

4. A researcher wants to investigate whether intron retention differs between conditions. Which tool should be selected?

### Answers

1. DEXSeq.
2. rMATS.
3. IsoformSwitchAnalyzeR with suitable functional annotation.
4. rMATS.

---

## 3. Exercise 2: Understand alternative splicing event types

Identify the event represented by each description.

### Question 1

An exon is present in one transcript but absent in another.

Answer: Skipped exon (SE).

### Question 2

An intron remains in the mature transcript.

Answer: Retained intron (RI).

### Question 3

Two alternative exons are used in different transcript isoforms.

Answer: Mutually exclusive exons (MXE).

### Question 4

Two transcripts use different donor splice sites.

Answer: Alternative 5' splice site (A5SS).

### Question 5

Two transcripts use different acceptor splice sites.

Answer: Alternative 3' splice site (A3SS).

---

## 4. Exercise 3: Calculate PSI and ΔPSI

Consider a skipped exon event.

The following PSI values are observed:

```text
Control PSI = 0.80

Treated PSI = 0.35
```

Calculate ΔPSI.

Formula:

```text
ΔPSI = Treated PSI - Control PSI
```

Calculation:

```text
ΔPSI = 0.35 - 0.80

ΔPSI = -0.45
```

### Interpretation

The exon shows a decrease in inclusion in the treated condition.

The change is 45 percentage points.

### Practice

Calculate ΔPSI for the following:

| Event | Control PSI | Treated PSI |
|---|---:|---:|
| A | 0.20 | 0.65 |
| B | 0.75 | 0.40 |
| C | 0.50 | 0.50 |
| D | 0.90 | 0.25 |

### Answers

| Event | ΔPSI | Interpretation |
|---|---:|---|
| A | +0.45 | Increased inclusion |
| B | -0.35 | Reduced inclusion |
| C | 0.00 | No estimated change |
| D | -0.65 | Strongly reduced inclusion |

Always check the contrast direction used by the analysis software.

---

## 5. Exercise 4: Interpret an rMATS result table

Consider the following hypothetical result:

| Gene | Event | Control PSI | Treated PSI | ΔPSI | FDR |
|---|---|---:|---:|---:|---:|
| Gene A | SE | 0.80 | 0.25 | -0.55 | 0.001 |
| Gene B | RI | 0.20 | 0.60 | +0.40 | 0.020 |
| Gene C | A3SS | 0.55 | 0.50 | -0.05 | 0.700 |
| Gene D | MXE | 0.30 | 0.75 | +0.45 | 0.010 |

Assume an illustrative FDR threshold of 0.05.

### Questions

1. Which events pass the FDR threshold?
2. Which event shows reduced exon inclusion?
3. Which event shows increased inclusion?
4. Which event is not statistically significant at the selected threshold?

### Answers

1. Gene A, Gene B and Gene D.
2. Gene A.
3. Gene B and Gene D.
4. Gene C.

### Interpretation

Gene A shows a substantial reduction in skipped-exon inclusion in the treated condition.

Gene B shows an increase in the reported inclusion level of a retained-intron event.

Gene D shows an increase in the reported MXE inclusion measure.

Gene C does not pass the selected FDR threshold.

These results are hypothetical and do not represent an actual biological dataset.

---

## 6. Exercise 5: Understand gene expression versus isoform switching

Consider a gene with two transcript isoforms.

### Control

```text
Total gene expression = 100 units

Isoform A = 80 units
Isoform B = 20 units
```

### Treated

```text
Total gene expression = 100 units

Isoform A = 30 units
Isoform B = 70 units
```

### Questions

1. Has total gene expression changed?
2. Has relative isoform usage changed?
3. Does this represent an isoform switch?

### Answers

1. No. Total expression remains 100 units.
2. Yes. The relative proportions have changed.
3. Yes. Isoform A decreases in relative usage while Isoform B increases.

### Calculate isoform fractions

Control:

```text
Isoform A = 80 / 100 = 0.80

Isoform B = 20 / 100 = 0.20
```

Treated:

```text
Isoform A = 30 / 100 = 0.30

Isoform B = 70 / 100 = 0.70
```

### Calculate dIF

For Isoform A:

```text
dIF = 0.30 - 0.80

dIF = -0.50
```

For Isoform B:

```text
dIF = 0.70 - 0.20

dIF = +0.50
```

The gene has stable total expression but a substantially different transcript composition.

This demonstrates why gene-level differential expression analysis alone cannot describe every transcript-level change.

---

## 7. Exercise 6: Interpret possible functional consequences

Consider the following hypothetical transcript changes.

| Event | Predicted consequence |
|---|---|
| A | Removal of a coding exon |
| B | Retention of an intron containing a premature stop codon |
| C | Removal of 30 coding nucleotides |
| D | Change in the 3' UTR |
| E | Removal of a predicted protein domain |

### Questions

1. Which event may cause a frameshift?
2. Which event removes 10 amino acids if the entire 30-nucleotide sequence is coding?
3. Which event may influence mRNA stability or translation regulation?
4. Which event may produce an NMD-susceptible transcript?
5. Which event may affect protein structure?

### Answers

1. Event A may cause a frameshift if the number of removed coding nucleotides is not divisible by three.
2. Event C may remove 10 amino acids while preserving the reading frame.
3. Event D may affect mRNA regulation.
4. Event B may produce an NMD-susceptible transcript, depending on transcript structure and context.
5. Event E may affect protein structure, but functional effects require further evidence.

---

## 8. Exercise 7: Filter alternative splicing results using Python

Suppose you have an rMATS skipped-exon result file.

Use Python to identify events passing selected thresholds.

```python
import pandas as pd

results = pd.read_csv(
    "SE.MATS.JC.txt",
    sep="\t"
)

significant = results[
    (results["FDR"] < 0.05) &
    (results["IncLevelDifference"].abs() > 0.10)
]

significant = significant.sort_values(
    by="FDR"
)

significant.to_csv(
    "significant_SE_events.csv",
    index=False
)

print(significant.head())
```

### Understand the code

- `read_csv()` loads the tab-separated result file.
- `FDR < 0.05` selects events passing the chosen statistical threshold.
- `abs()` considers changes in either direction.
- `IncLevelDifference` represents the estimated change in inclusion level.
- `sort_values()` orders events by FDR.
- `to_csv()` saves the filtered results.

The thresholds are examples. Select thresholds based on the research question and analysis plan.

---

## 9. Exercise 8: Compare different splicing tools

Consider the following hypothetical findings:

| Gene | DEXSeq | rMATS | IsoformSwitchAnalyzeR |
|---|---|---|---|
| Gene A | Significant exon | SE detected | Switch detected |
| Gene B | Significant exon | No significant event | No switch |
| Gene C | No significant exon | A3SS detected | Switch detected |

### Questions

1. Which gene has evidence from all three methods?
2. Does Gene B necessarily have no alternative splicing?
3. Why might Gene C be identified by rMATS but not DEXSeq?
4. Does a switch detected in Gene C prove a functional protein change?

### Answers

1. Gene A.
2. No. The methods investigate different features and have different statistical models.
3. The methods use different analysis units, event definitions and statistical approaches. An event-level change may not produce a significant exon-level result under the DEXSeq analysis.
4. No. Predicted functional consequences require additional evidence.

### Key lesson

Different tools provide complementary evidence.

Do not expect every tool to identify identical results.

---

## 10. Case study 1: Treatment-associated alternative splicing

### Research question

Does a treatment change alternative splicing patterns in cultured cells?

### Experimental design

```text
Control group:

Control_1
Control_2
Control_3


Treatment group:

Treatment_1
Treatment_2
Treatment_3
```

### Analysis plan

1. Perform FastQC.
2. Review MultiQC results.
3. Trim reads if required.
4. Align reads using STAR.
5. Prepare compatible reference annotation.
6. Perform DEXSeq analysis.
7. Perform rMATS analysis.
8. Quantify transcripts using Salmon.
9. Perform isoform switching analysis.
10. Integrate significant candidates.

### Interpretation questions

- Are there changes in exon usage?
- Which event categories are affected?
- Are there changes in complete transcript isoforms?
- Are candidate changes consistent across biological replicates?
- Do the transcript changes suggest possible coding consequences?

### Expected output

The analysis should produce:

- Differential exon-usage results.
- Differential alternative splicing event tables.
- Transcript-level quantification.
- Isoform switching results.
- Candidate event summaries.
- Relevant plots.

The actual number of significant events must come from the dataset.

---

## 11. Case study 2: Developmental stage-associated isoform changes

### Research question

Do transcript isoforms change during different developmental stages?

Consider an experiment with three developmental stages:

```text
Stage 1

Stage 1_1
Stage 1_2
Stage 1_3


Stage 2

Stage 2_1
Stage 2_2
Stage 2_3


Stage 3

Stage 3_1
Stage 3_2
Stage 3_3
```

### Biological motivation

During development, cells undergo changes in:

- Gene expression.
- Cell identity.
- Cell differentiation.
- Signalling pathways.
- Transcript processing.
- Protein composition.

Alternative splicing may contribute to these changes.

### Analysis strategy

1. Define the developmental comparisons.
2. Prepare sample metadata.
3. Perform RNA-seq quality control.
4. Quantify transcript abundance.
5. Investigate differential exon usage.
6. Detect alternative splicing events.
7. Investigate transcript isoform switching.
8. Examine predicted functional consequences.
9. Prioritise stage-associated candidates.

### Important consideration

Developmental samples may contain different cell populations.

An apparent change in isoform abundance may result from changes in cell composition rather than altered splicing within the same cell type.

Single-cell or cell-type-specific analysis may help investigate this possibility.

---

## 12. Case study 3: Alternative splicing and protein domains

### Research question

Does an alternative splicing event alter the predicted domain structure of a protein?

### Analysis strategy

1. Identify a significant splicing event.
2. Determine the associated transcript isoforms.
3. Compare transcript structures.
4. Identify coding sequence changes.
5. Predict ORFs.
6. Compare protein sequences.
7. Investigate protein-domain annotations.
8. Prioritise candidates for experimental validation.

### Example

```text
Isoform A:

[Domain 1] ---- [Domain 2] ---- [Domain 3]


Isoform B:

[Domain 1] -------------------- [Domain 3]
```

Isoform B lacks the predicted Domain 2 region.

### Interpretation

The difference suggests a possible change in protein structure.

It does not prove that the protein is produced, stable or functionally different.

Additional experiments are needed.

---

## 13. Independent practical exercise

Complete the following tasks using a suitable RNA-seq dataset.

### Task 1: Data preparation

- [ ] Obtain RNA-seq FASTQ files.
- [ ] Prepare sample metadata.
- [ ] Identify biological replicates.
- [ ] Check read quality.
- [ ] Select reference genome and annotation.

### Task 2: Alignment and quantification

- [ ] Align reads using STAR or another suitable splice-aware aligner.
- [ ] Generate sorted BAM files.
- [ ] Index BAM files.
- [ ] Check alignment statistics.
- [ ] Quantify transcript abundance using Salmon.

### Task 3: Alternative splicing analysis

- [ ] Perform differential exon usage analysis using DEXSeq.
- [ ] Detect differential splicing events using rMATS.
- [ ] Investigate differential isoform usage using IsoformSwitchAnalyzeR.

### Task 4: Interpretation

- [ ] Identify significant events.
- [ ] Calculate or inspect PSI changes.
- [ ] Identify transcript isoform changes.
- [ ] Examine potential coding consequences.
- [ ] Investigate predicted protein-domain changes.
- [ ] Prioritise candidate genes.

### Task 5: Reporting

- [ ] Save filtered result tables.
- [ ] Generate relevant plots.
- [ ] Record software versions.
- [ ] Document filtering criteria.
- [ ] Summarise the biological findings.
- [ ] Describe limitations and validation requirements.

---

## 14. Questions for self-assessment

1. What is alternative splicing?
2. What is the difference between exon usage and isoform usage?
3. What are the five major alternative splicing event types?
4. What does PSI measure?
5. What does ΔPSI represent?
6. What is the difference between JC and JCEC in rMATS?
7. What is the main purpose of DEXSeq?
8. What is the main purpose of rMATS?
9. What is the main purpose of IsoformSwitchAnalyzeR?
10. What is an isoform switch?
11. How can alternative splicing cause a frameshift?
12. What is nonsense-mediated decay?
13. Why are transcript annotations important?
14. Why can different splicing tools produce different results?
15. Why is experimental validation necessary?

---

## 15. Answers to self-assessment

1. Alternative splicing is the processing of pre-mRNA in different ways to generate distinct transcript isoforms.
2. Exon usage concerns the relative usage of exonic regions; isoform usage concerns the relative abundance of complete transcript isoforms.
3. SE, RI, A5SS, A3SS and MXE.
4. PSI estimates the inclusion level of a defined splicing event.
5. ΔPSI represents the difference in PSI between conditions.
6. JC uses junction counts; JCEC uses junction and exon-body counts.
7. DEXSeq identifies differential exon usage.
8. rMATS detects and tests defined alternative splicing events.
9. IsoformSwitchAnalyzeR investigates differential isoform usage and predicted functional consequences.
10. An isoform switch is a change in the relative usage of transcript isoforms from a gene.
11. An insertion or deletion of a number of coding nucleotides not divisible by three can alter the reading frame.
12. NMD is a cellular quality-control pathway that can degrade certain transcripts containing premature termination codons.
13. Annotation defines gene, transcript and exon structures used during analysis.
14. They use different statistical models, inputs, event definitions and analysis levels.
15. Computational predictions do not independently establish transcript structure, protein production or biological function.

---

## 16. Final chapter summary

This chapter applied alternative splicing concepts to practical exercises and hypothetical research scenarios.

The exercises covered:

- Selection of appropriate analysis tools.
- Identification of alternative splicing events.
- PSI and ΔPSI calculations.
- Interpretation of rMATS results.
- Gene expression versus isoform switching.
- Functional consequence interpretation.
- Filtering result tables using Python.
- Comparison of DEXSeq, rMATS and IsoformSwitchAnalyzeR.
- Treatment-associated splicing.
- Developmental stage-associated isoform changes.
- Protein-domain analysis.
- Independent analysis planning.

The key principle is to interpret alternative splicing results at the correct biological level.

A differential exon, a defined splicing event and a transcript isoform switch are related but distinct findings.

Combining computational evidence with appropriate experimental validation provides a stronger understanding of transcript regulation.

---

## 17. References and documentation

- DEXSeq: https://bioconductor.org/packages/DEXSeq/
- rMATS: https://github.com/Xinglab/rmats-turbo
- IsoformSwitchAnalyzeR: https://bioconductor.org/packages/IsoformSwitchAnalyzeR/
- Salmon: https://salmon.readthedocs.io/
- STAR: https://github.com/alexdobin/STAR
- SAMtools: https://www.htslib.org/
- FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
- MultiQC: https://multiqc.info/
- Bioconductor: https://bioconductor.org/
- Ensembl: https://www.ensembl.org/
- GENCODE: https://www.gencodegenes.org/
