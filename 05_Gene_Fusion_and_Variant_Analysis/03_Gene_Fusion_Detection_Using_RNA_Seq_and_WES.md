
# 03. Gene Fusion Detection Using RNA-seq and WES

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the general workflow for detecting gene fusions using sequencing data.
- Understand the differences between RNA-seq-based and WES-based fusion detection.
- Identify the input files required for fusion analysis.
- Understand the role of reference genomes and transcript annotations.
- Explain how sequencing reads are processed to identify candidate fusions.
- Understand the role of STAR-Fusion and other fusion detection tools.
- Interpret common fusion detection output fields.
- Recognise the limitations of fusion detection from different sequencing approaches.

---

## 2. Introduction

Gene fusion detection is an important application of next-generation sequencing.

A fusion event can be identified by examining sequencing reads that provide evidence of a connection between two different gene regions.

Two sequencing approaches that can provide evidence of gene fusions are:

1. RNA sequencing (RNA-seq).
2. Whole-exome sequencing (WES).

Although both approaches can provide fusion-related evidence, they analyse different biological materials and use different computational strategies.

RNA-seq investigates expressed RNA molecules, whereas WES investigates selected regions of genomic DNA.

The choice of method depends on the biological question, sample type and genomic regions involved.

---

## 3. Overview of fusion detection using RNA-seq

RNA-seq can identify fusion transcripts by detecting reads that contain sequences from two different genes.

A typical RNA-seq fusion detection workflow involves:

```text
Raw RNA-seq FASTQ files
          |
          v
Quality control
       FastQC
          |
          v
Adapter trimming
      Cutadapt
          |
          v
Reference genome
and transcript resources
          |
          v
Read alignment and
fusion evidence detection
          |
          v
Candidate fusion identification
          |
          v
Fusion filtering and interpretation
          |
          v
Fusion prediction results
          |
          v
Visual inspection and validation
```

The exact workflow depends on the fusion detection software.

Some tools use a separate alignment step, while others incorporate alignment into their own workflow.

For example, STAR-Fusion uses STAR-based chimeric alignment information to identify candidate fusion transcripts.

---

## 4. Input files required for RNA-seq fusion detection

Before starting fusion analysis, identify the required input files.

### 4.1 FASTQ files

FASTQ files contain sequencing reads and their associated quality scores.

For paired-end sequencing, two files are generally supplied for each sample:

```text
sample_R1.fastq.gz
sample_R2.fastq.gz
```

Where:

- R1 represents the first read.
- R2 represents the second read.

For single-end sequencing, only one read file is supplied:

```text
sample.fastq.gz
```

FASTQ files are the starting point for many RNA-seq fusion detection workflows.

### 4.2 Reference genome

A reference genome provides the genomic sequence against which sequencing reads can be aligned.

Examples include:

- GRCh37 / hg19.
- GRCh38 / hg38.

The selected reference must be compatible with the software's reference resources and annotations.

### 4.3 Transcript annotation

Transcript annotations describe the locations and structures of genes and transcripts.

They provide information such as:

- Gene names.
- Gene identifiers.
- Exon coordinates.
- Transcript structures.
- Gene orientations.

Annotation resources help fusion detection software interpret the genomic locations of reads.

### 4.4 Fusion reference library

STAR-Fusion uses a prepared reference library containing information required for fusion detection.

This resource is generally associated with a particular genome assembly and annotation release.

It should not be confused with simply downloading a FASTA reference genome.

The correct library must be selected for the genome and annotation configuration used in the analysis.

---

## 5. Quality control before fusion detection

Raw sequencing data should be checked before downstream analysis.

FastQC can be used to examine:

- Per-base sequence quality.
- Per-sequence quality scores.
- Adapter content.
- Sequence duplication levels.
- GC content.
- Sequence length distribution.
- Overrepresented sequences.

Example:

```bash
fastqc sample_R1.fastq.gz sample_R2.fastq.gz \
    -o fastqc_results/
```

If several samples are being analysed, MultiQC can combine the quality reports.

```bash
multiqc fastqc_results/ \
    -o multiqc_report/
```

### Why is quality control important?

Poor-quality reads can affect alignment and fusion detection.

For example:

- Adapter contamination can interfere with read alignment.
- Low-quality bases can reduce mapping accuracy.
- Short reads may map ambiguously.
- Contamination can produce misleading fusion evidence.

Quality control should therefore be performed before interpreting fusion predictions.

---

## 6. Adapter trimming and filtering

Adapter sequences may remain in raw sequencing reads after library preparation and sequencing.

These sequences can interfere with downstream alignment.

Cutadapt is one tool used to remove adapters and filter sequencing reads.

Example for paired-end data:

```bash
cutadapt \
    -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
    -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
    -o trimmed_R1.fastq.gz \
    -p trimmed_R2.fastq.gz \
    sample_R1.fastq.gz \
    sample_R2.fastq.gz
```

The adapter sequences shown are examples. Always use the sequences appropriate for the library preparation protocol.

After trimming, perform quality control again:

```bash
fastqc trimmed_R1.fastq.gz trimmed_R2.fastq.gz \
    -o trimmed_fastqc/
```

**Important:** Whether trimming is required depends on the dataset and the fusion detection workflow. Check the software documentation before modifying the reads.

---

## 7. How RNA-seq fusion detection works

Fusion detection software examines read alignments to identify evidence that sequences from two different genes are connected.

Two important types of evidence are:

### 7.1 Split-read evidence

A split read contains sequence from both fusion partners.

For example:

```text
Sequencing read:

[ Gene A sequence | Gene B sequence ]

             |
             v

Fusion junction
```

The alignment is divided between two genomic regions.

This provides evidence of the precise junction represented by the read.

### 7.2 Spanning-fragment evidence

A paired-end sequencing fragment can support a fusion when its two reads align to different fusion partners.

For example:

```text
Paired-end fragment:

Read 1 ---------------- Read 2
   |                       |
   v                       v
 Gene A                  Gene B
```

This provides evidence that the two regions are connected within the same sequencing fragment.

### Combining evidence

Fusion detection tools can use both split-read and spanning-fragment evidence.

The amount and quality of supporting evidence help determine whether a predicted fusion is reliable.

However, high read support alone does not establish that a fusion is biologically functional.

---

## 8. STAR-Fusion

STAR-Fusion is a computational tool used to identify candidate fusion transcripts from RNA-seq data.

It uses chimeric alignment information generated using the STAR aligner.

STAR-Fusion examines the alignment evidence and identifies candidate fusion events.

### Main functions

STAR-Fusion can:

- Identify candidate fusion partners.
- Detect fusion junctions.
- Summarise supporting reads and fragments.
- Report fusion breakpoint information.
- Produce tabular fusion prediction results.

### General workflow

```text
RNA-seq FASTQ files
          |
          v
STAR alignment
          |
          v
Chimeric alignment information
          |
          v
STAR-Fusion
          |
          v
Fusion prediction results
          |
          v
FusionInspector / visual inspection
```

The exact execution method depends on the STAR-Fusion version and the reference library configuration.

We will cover installation, reference preparation and practical execution in Chapter 04.

---

## 9. Other RNA-seq fusion detection tools

STAR-Fusion is not the only available tool.

Other commonly used tools include:

| Tool | General application |
|---|---|
| STAR-Fusion | Fusion transcript prediction using STAR alignment evidence |
| Arriba | Fusion detection from RNA-seq data |
| FusionCatcher | Identification of candidate fusion genes |
| STAR-SEQR | RNA-seq fusion detection |
| FusionInspector | Inspection and validation of predicted fusion candidates |

Different tools may use different alignment strategies, filtering rules and scoring methods.

Consequently, they may not identify exactly the same set of fusion candidates.

### Why might tools produce different results?

Differences can arise from:

- Different alignment algorithms.
- Different reference annotations.
- Different filtering thresholds.
- Different handling of repetitive regions.
- Different requirements for supporting reads.
- Different treatment of known and novel fusion events.

For important findings, candidate fusions should be examined using supporting evidence rather than relying only on the software's final prediction list.

---

## 10. Overview of fusion detection using WES

Whole-exome sequencing analyses genomic DNA from selected coding regions.

WES is primarily used for detecting coding-region variants, but it may also provide evidence of some genomic rearrangements.

Fusion-related evidence can be identified by examining unusual read alignments.

The general workflow is:

```text
WES FASTQ files
       |
       v
Quality control
    FastQC
       |
       v
Adapter trimming
    Cutadapt
       |
       v
Reference genome preparation
       |
       v
Read alignment
    BWA-MEM
       |
       v
BAM processing
    SAMtools
       |
       v
Examination of unusual alignments
       |
       v
Discordant and split-read evidence
       |
       v
Candidate rearrangement analysis
       |
       v
Further interpretation and validation
```

This is a conceptual workflow for identifying rearrangement evidence.

A standard WES variant-calling pipeline does not automatically provide a comprehensive gene fusion analysis.

---

## 11. How WES reads can support fusion detection

WES data can contain two types of evidence relevant to genomic rearrangements.

### 11.1 Discordant paired-end reads

In normal paired-end sequencing, the two reads from a fragment are expected to align in a particular orientation and within an expected distance.

A discordant pair may show an unusual alignment pattern.

Example:

```text
Paired-end reads:

Read 1                 Read 2
   |                      |
   v                      v
Gene A                 Gene B
```

If the reads map to different genes, this may indicate a structural rearrangement.

However, discordant reads can also arise from:

- Mapping errors.
- Repetitive genomic regions.
- Incorrect alignment parameters.
- Other structural variants.

Therefore, discordant reads alone are not sufficient to confirm a fusion.

### 11.2 Split reads

A split read contains sequence that aligns to two different genomic regions.

Example:

```text
One sequencing read:

[ Gene A region | Gene B region ]

       |             |
       v             v
  Alignment A    Alignment B
```

Split-read evidence can help identify the breakpoint of a rearrangement.

### Important limitation of WES

Exome capture primarily targets selected exonic regions.

Many genomic rearrangement breakpoints occur in introns or intergenic regions.

These regions may not be captured adequately by WES.

Therefore, WES can miss rearrangements even when the resulting fusion transcript is biologically important.

---

## 12. RNA-seq versus WES fusion detection

The two approaches differ in their biological targets and the type of evidence they provide.

| Feature | RNA-seq | WES |
|---|---|---|
| Biological material | RNA-derived library | Genomic DNA |
| Main target | Expressed transcripts | Selected coding regions |
| Fusion evidence | Fusion transcript junctions | Genomic rearrangement-supporting reads |
| Split reads | Can support transcript junctions | Can support genomic breakpoints |
| Discordant pairs | Can support fusion transcript evidence | Can support genomic rearrangements |
| Expression information | Yes | No |
| Main limitation | Unexpressed fusions may be missed | Breakpoints outside captured regions may be missed |

### Which approach should be selected?

Choose RNA-seq when the main objective is to identify expressed fusion transcripts.

Choose WES when the main objective is coding-region variant analysis and the dataset may also provide evidence of selected genomic rearrangements.

For comprehensive structural rearrangement analysis, other approaches such as whole-genome sequencing or targeted structural-variant assays may be more suitable.

---

## 13. Understanding fusion detection output

Fusion detection tools commonly generate tabular output files.

The exact column names differ between tools.

A STAR-Fusion prediction table may contain fields such as:

| Field | Meaning |
|---|---|
| FusionName | Names of the two predicted fusion partners |
| JunctionReadCount | Number of reads supporting the fusion junction |
| SpanningFragCount | Number of fragments supporting the fusion |
| LeftGene | One fusion partner |
| RightGene | The other fusion partner |
| SpliceType | Information about the predicted fusion structure |
| LeftBreakpoint | Genomic breakpoint information for one partner |
| RightBreakpoint | Genomic breakpoint information for the other partner |

### Example of a hypothetical fusion result

The following values are illustrative only:

| FusionName | JunctionReadCount | SpanningFragCount |
|---|---:|---:|
| GENE_A--GENE_B | 15 | 9 |
| GENE_C--GENE_D | 4 | 2 |
| GENE_E--GENE_F | 0 | 7 |

Interpretation:

- GENE_A--GENE_B has evidence from both junction reads and spanning fragments.
- GENE_C--GENE_D has lower supporting read counts.
- GENE_E--GENE_F has spanning-fragment evidence but no junction reads in this example.

These counts should not be interpreted using a universal threshold.

The appropriate assessment depends on the software, sample, sequencing depth and supporting evidence.

---

## 14. Fusion filtering and candidate prioritisation

Fusion detection tools may report multiple candidate events.

Not every candidate represents a true biological fusion.

Candidates should be examined using several types of evidence.

### 14.1 Read support

Check:

- Junction read count.
- Spanning-fragment count.
- Mapping quality.
- Read alignment consistency.

### 14.2 Gene annotation

Check:

- Gene identities.
- Exon structure.
- Gene orientation.
- Breakpoint positions.
- Whether the predicted transcript structure is plausible.

### 14.3 Biological relevance

Investigate:

- Whether the fusion has been previously reported.
- Whether the genes are relevant to the disease or tissue.
- Whether the fusion is associated with known biological pathways.
- Whether the predicted fusion retains important protein domains.

### 14.4 Technical evidence

Check:

- Whether the reads map uniquely.
- Whether repetitive regions are involved.
- Whether the fusion is supported by independent reads.
- Whether the reference genome and annotation are compatible.

### Important distinction

A known fusion is not automatically present in every sample of a particular disease.

Similarly, a novel fusion prediction is not automatically false.

Both require evidence-based interpretation.

---

## 15. Visual inspection of fusion candidates

Visual inspection can help assess whether the sequencing evidence supports a predicted fusion.

Integrative Genomics Viewer (IGV) is commonly used to inspect sequencing alignments.

It can help examine:

- Read alignment positions.
- Split-read alignments.
- Paired-end read relationships.
- Coverage across genomic regions.
- Potential mapping artefacts.

STAR-Fusion workflows can also use FusionInspector to examine candidate fusion events.

Visual inspection is particularly useful when assessing high-priority candidates or investigating unexpected predictions.

---

## 16. Limitations of computational fusion detection

Several factors can affect the accuracy of fusion prediction.

| Limitation | Possible effect |
|---|---|
| Low sequencing depth | Insufficient supporting reads |
| Low transcript expression | Fusion may not be detected |
| Poor RNA quality | Reduced alignment and detection quality |
| Repetitive sequences | Ambiguous read mapping |
| Incomplete annotation | Incorrect or missing gene information |
| Read-through transcription | Fusion-like transcripts may be detected |
| Incorrect reference resources | Unreliable fusion predictions |
| Short read length | Limited breakpoint resolution |

No single fusion detection tool identifies every possible fusion event.

For high-confidence interpretation, multiple types of evidence should be considered.

---

## 17. Practical exercise: Comparing the two workflows

Consider the following hypothetical study:

A research group investigates a cancer sample using RNA-seq and WES.

### RNA-seq observations

- Fusion junction reads are identified.
- Paired-end fragments support the same candidate.
- The predicted fusion transcript connects two annotated genes.

### WES observations

- Some paired-end reads map to unexpected genomic regions.
- A possible structural rearrangement is suggested.
- The exome capture design does not adequately cover the entire breakpoint region.

### Questions

1. Which dataset provides direct evidence of an expressed fusion transcript?
2. Why might the WES analysis fail to identify the same event?
3. What is the difference between a fusion junction read and a discordant read pair?
4. Why should the genomic reference and transcript annotation be checked?
5. Which visualisation tool could help inspect the alignment evidence?
6. What additional experiment could validate the fusion?

---

## 18. Chapter summary

Gene fusion detection can be performed using sequencing evidence from RNA-seq and, in selected circumstances, WES.

Key points:

- RNA-seq identifies expressed fusion transcripts.
- WES can provide evidence of some genomic rearrangements.
- FASTQ files are common starting inputs.
- FastQC is used for sequencing quality assessment.
- Cutadapt can remove adapters when required.
- STAR-Fusion is an important RNA-seq fusion detection tool.
- BWA-MEM is commonly used for WES read alignment.
- Split reads and discordant paired-end reads provide different types of evidence.
- Junction read counts and spanning-fragment counts help assess candidate fusions.
- Fusion prediction tables require careful biological and technical interpretation.
- Visual inspection and experimental validation may be necessary.

The next chapter will focus on installing STAR-Fusion and preparing the reference resources required for the practical workflow.

---

## 19. Further reading and documentation

- [STAR-Fusion GitHub repository](https://github.com/STAR-Fusion/STAR-Fusion)
- [STAR-Fusion documentation](https://github.com/STAR-Fusion/STAR-Fusion/wiki)
- [Arriba GitHub repository](https://github.com/suhrig/arriba)
- [FusionCatcher GitHub repository](https://github.com/ndaniel/fusioncatcher)
- [FusionInspector documentation](https://github.com/FusionInspector/FusionInspector)
- [FastQC documentation](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [Cutadapt documentation](https://cutadapt.readthedocs.io/)
- [BWA documentation](https://github.com/lh3/bwa)
- [IGV documentation](https://igv.org/doc/)

---

## 20. Completion checklist

- [ ] Explain the RNA-seq fusion detection workflow.
- [ ] Identify the input files required for RNA-seq fusion analysis.
- [ ] Explain the importance of quality control.
- [ ] Understand when adapter trimming may be required.
- [ ] Explain the role of STAR-Fusion.
- [ ] Identify other fusion detection tools.
- [ ] Explain how WES can provide fusion-related evidence.
- [ ] Distinguish RNA-seq and WES fusion detection.
- [ ] Understand junction read and spanning-fragment evidence.
- [ ] Interpret common fusion prediction output fields.
- [ ] Understand candidate fusion filtering and prioritisation.
- [ ] Explain the importance of visual inspection.
- [ ] Recognise the limitations of computational fusion detection.
