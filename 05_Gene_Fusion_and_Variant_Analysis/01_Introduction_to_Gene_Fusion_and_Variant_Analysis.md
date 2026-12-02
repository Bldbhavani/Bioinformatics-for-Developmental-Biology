
# 01. Introduction to Gene Fusion and Variant Analysis

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain what gene fusions are and how they occur.
- Understand the biological significance of gene fusions.
- Distinguish gene fusions from other types of genetic variants.
- Explain the difference between RNA sequencing and whole-exome sequencing.
- Understand how sequencing data can be used to identify gene fusions.
- Define whole-exome sequencing (WES).
- Understand the major steps involved in WES variant analysis.
- Identify the main computational tools used in these workflows.

---

## 2. Introduction

Next-generation sequencing (NGS) allows researchers to investigate genetic changes across large numbers of genes simultaneously.

Two important applications of NGS are:

1. Gene fusion detection.
2. Genetic variant identification and analysis.

These approaches are widely used in cancer research, molecular diagnostics, disease biology and precision medicine.

Gene fusion analysis focuses on identifying events in which parts of two different genes become joined.

Variant analysis focuses on identifying changes in the DNA sequence, such as single-nucleotide variants and small insertions or deletions.

Both workflows involve processing sequencing data, aligning reads to a reference genome and identifying genomic changes using computational tools.

---

## 3. What is a gene fusion?

A gene fusion occurs when two previously separate genes, or parts of two genes, become joined together.

This can happen following chromosomal rearrangements such as:

- Translocations.
- Inversions.
- Deletions.
- Other structural rearrangements.

The resulting fusion may produce an abnormal fusion transcript.

In some cases, this transcript is translated into a fusion protein with altered biological activity.

### Example

Consider two genes:

- Gene A.
- Gene B.

Under normal conditions, they are located separately.

Following a chromosomal rearrangement, a portion of Gene A may become joined to a portion of Gene B.

The resulting structure is:

```text
Normal arrangement:

Gene A              Gene B
[ A1 | A2 | A3 ]    [ B1 | B2 | B3 ]


After a fusion event:

[ A1 | A2 | B2 | B3 ]

       |
       v

Fusion transcript
```

The exact fusion structure depends on the breakpoints and the regions involved.

### Why are gene fusions important?

Gene fusions can:

- Activate oncogenes.
- Alter normal gene regulation.
- Produce abnormal fusion proteins.
- Disrupt normal cellular signalling.
- Contribute to cancer development and progression.

Some gene fusions are established diagnostic or therapeutic biomarkers.

---

## 4. What are genetic variants?

A genetic variant is a difference in the DNA sequence compared with a reference sequence or another comparison sequence.

Variants can occur naturally or arise through processes such as DNA replication errors, environmental exposure or disease-associated mechanisms.

Common types include:

### 4.1 Single-nucleotide variants (SNVs)

An SNV is a change involving a single nucleotide.

Example:

```text
Reference: A T G C A T G
Variant:   A T A C A T G
              |
              v
          Single-base change
```

### 4.2 Insertions

An insertion occurs when one or more nucleotides are added to a DNA sequence.

```text
Reference: A T G C A T
Variant:   A T G G C A T
```

### 4.3 Deletions

A deletion occurs when one or more nucleotides are removed.

```text
Reference: A T G C A T
Variant:   A T G A T
```

### 4.4 Other variant types

Additional types include:

- Copy-number variations (CNVs).
- Structural variants.
- Small insertions and deletions (indels).
- Complex substitutions.

The type of variant detected depends partly on the sequencing technology and computational workflow used.

---

## 5. Gene fusion versus genetic variants

Gene fusions and small genetic variants are different types of genomic alterations.

| Feature | Gene fusion | Small genetic variant |
|---|---|---|
| Main event | Joining of gene regions | Change in DNA sequence |
| Common examples | Gene A–Gene B fusion | SNV, insertion, deletion |
| Possible cause | Chromosomal rearrangement | DNA sequence alteration |
| Typical analysis | Fusion detection tools | Variant calling tools |
| Common output | Fusion prediction table | VCF file |

A gene fusion may also be considered a type of structural genomic alteration.

However, the computational methods used to detect gene fusions are different from those used for conventional SNV and small-indel calling.

---

## 6. Sequencing approaches for gene fusion detection

Gene fusions can be investigated using different sequencing approaches.

Two important approaches are:

### 6.1 RNA sequencing

RNA sequencing (RNA-seq) analyses RNA molecules converted into sequencing libraries.

It can identify fusion transcripts that are being expressed.

Advantages:

- Detects expressed fusion events.
- Provides evidence of transcript structure.
- Can identify fusion junctions.
- Helps investigate the transcriptional consequences of a fusion.

Limitations:

- A fusion that is not expressed may not be detected.
- RNA quality can affect results.
- Expression levels and sequencing depth influence detection sensitivity.

### 6.2 Whole-exome sequencing

Whole-exome sequencing analyses the protein-coding regions of the genome.

It is primarily used for identifying DNA sequence variants in exons.

WES data may also provide evidence of some genomic rearrangements, including gene fusions, when suitable reads span or support the rearrangement.

However, WES is not a comprehensive method for detecting every fusion event because its capture design focuses on selected genomic regions.

### Comparison

| Feature | RNA-seq | WES |
|---|---|---|
| Main material | RNA-derived sequencing library | Genomic DNA |
| Main purpose | Gene expression and transcript analysis | Coding-region variant analysis |
| Fusion evidence | Fusion transcripts | DNA reads supporting rearrangements |
| SNV detection | Possible, but not the standard purpose of bulk RNA-seq | Common application |
| Main limitation | Only expressed transcripts are observable | Limited to captured exonic regions |

---

## 7. How are gene fusions detected computationally?

After sequencing, the generated reads are processed using bioinformatics tools.

The general workflow includes:

1. Obtain raw FASTQ files.
2. Perform quality control.
3. Remove adapters and low-quality bases when required.
4. Align reads or identify fusion-supporting reads.
5. Detect reads supporting potential fusion events.
6. Generate fusion predictions.
7. Examine supporting evidence.
8. Interpret and validate candidate fusions.

### Two important types of supporting reads

**A. Discordant reads**

Discordant reads are paired-end reads whose alignment pattern is inconsistent with the expected relationship between the two reads.

For example:

- Read 1 maps to Gene A.
- Read 2 maps to Gene B.

This may indicate that the two genes are joined in the underlying sample.

**B. Split reads**

A split read is a single sequencing read that aligns to two different genomic regions.

For example:

```text
Single sequencing read:

[ Part of Gene A | Part of Gene B ]

          |
          v

Evidence of a fusion junction
```

Both discordant and split reads can provide evidence supporting a fusion event.

The exact evidence used depends on the detection tool and sequencing design.

---

## 8. Tools used for gene fusion detection

Several computational tools have been developed for gene fusion identification.

Examples include:

| Tool | General application |
|---|---|
| STAR-Fusion | Fusion detection from RNA-seq data |
| Arriba | Fusion transcript detection |
| FusionCatcher | Fusion gene identification |
| STAR-SEQR | Fusion detection and analysis |
| FusionInspector | Inspection and validation of predicted fusion candidates |

### STAR-Fusion

STAR-Fusion is the main fusion detection tool used in the practical course workflow.

It identifies candidate fusion transcripts using sequencing evidence and reference resources.

It produces fusion prediction files that can be examined to identify potential fusion events.

We will explore its installation, reference preparation, execution and output interpretation in Chapters 04 and 05.

---

## 9. What is Whole-Exome Sequencing (WES)?

Whole-exome sequencing is an NGS approach that focuses on sequencing the exons of protein-coding genes.

The exome represents approximately 1–2% of the human genome, although the exact proportion depends on how the exome is defined.

Because WES targets selected regions rather than the entire genome, it can be more cost-effective than whole-genome sequencing for many coding-region variant studies.

### Why is WES used?

WES is commonly used for:

- Identifying disease-associated variants.
- Studying inherited genetic disorders.
- Investigating cancer-associated mutations.
- Identifying candidate pathogenic variants.
- Researching genetic contributions to disease.
- Supporting precision medicine research.

### Targeted panel versus WES versus WGS

| Feature | Targeted panel | WES | WGS |
|---|---|---|---|
| Sequencing region | Selected genes | Protein-coding regions | Nearly the entire genome |
| Coverage | Limited gene set | Broad coding-region coverage | Coding and non-coding regions |
| Data volume | Relatively low | Moderate | High |
| Main application | Specific gene investigation | Coding variant analysis | Broad genomic analysis |

WES does not cover every exon equally. Coverage depends on the capture kit, sequencing depth, library quality and genomic region.

---

## 10. Overview of the WES variant analysis workflow

A typical WES analysis workflow involves several computational stages.

```text
Raw FASTQ files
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
     HG19 / HG38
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
Read group preparation
       |
       v
Variant calling
      GATK
       |
       v
Variant filtering
       |
       v
VCF file
       |
       v
Variant annotation
    Ensembl VEP
       |
       v
Variant interpretation
```

Each step produces an output file that is used by the next stage.

We will examine these steps individually in the following chapters.

---

## 11. Tools used in WES analysis

The following tools are introduced in the course workflow.

| Tool | Purpose |
|---|---|
| FastQC | Raw sequencing quality assessment |
| Cutadapt | Adapter trimming and read filtering |
| BWA-MEM | Alignment of sequencing reads to a reference genome |
| SAMtools | BAM processing and alignment statistics |
| GATK | Variant calling and filtering |
| Ensembl VEP | Functional annotation of genetic variants |
| IGV | Visual inspection of sequencing alignments and genomic regions |

### Important distinction between variant callers

GATK provides different tools for different variant-calling applications.

Two commonly used tools are:

**Mutect2**

- Primarily used for somatic variant calling.
- Commonly applied in cancer sequencing studies.
- Can be followed by FilterMutectCalls.

**HaplotypeCaller**

- Used for germline variant calling.
- Identifies candidate variants using local haplotype assembly.

The choice of caller depends on the biological question and experimental design.

We will examine these tools in detail in Chapter 10.

---

## 12. What is a VCF file?

VCF stands for Variant Call Format.

It is a standard text-based format used to store genetic variant information.

A VCF file can contain:

- Chromosome.
- Genomic position.
- Reference allele.
- Alternate allele.
- Quality score.
- Filter status.
- Additional variant information.
- Sample genotype information.

Example:

```text
#CHROM  POS     ID  REF ALT QUAL FILTER INFO
chr1    123456  .   A   G   60   PASS   .
```

This simplified example describes a variant at position 123456 on chromosome 1, where the reference nucleotide is A and the alternate nucleotide is G.

VCF files are central to variant analysis because they allow variants to be filtered, annotated and interpreted.

---

## 13. What is variant annotation?

Variant annotation adds biological and functional information to detected variants.

A variant caller identifies candidate sequence differences.

Annotation helps researchers understand where a variant occurs and what effects it may have.

For example, annotation may provide:

- Gene name.
- Ensembl gene and transcript identifiers.
- Genomic consequence.
- Protein-level consequence.
- Population allele frequency.
- Clinical significance, where available.
- In-silico prediction scores.

### Ensembl Variant Effect Predictor (VEP)

VEP is a tool used to predict the functional consequences of genetic variants.

It can annotate variants with information such as:

- Whether a variant is synonymous or missense.
- Whether it introduces a stop codon.
- Whether it affects a splice site.
- Which transcript is affected.
- Existing population and clinical annotation information.

Annotation does not automatically establish that a variant is pathogenic.

Biological interpretation requires consideration of evidence, population frequency, clinical context and relevant experimental findings.

---

## 14. Reference genomes: HG19 and HG38

Read alignment and variant annotation require an appropriate reference genome.

Two commonly encountered human reference assemblies are:

- GRCh37, commonly referred to as hg19.
- GRCh38, commonly referred to as hg38.

The reference genome provides the coordinate system used to locate sequencing reads and variants.

### Why is reference genome selection important?

A genomic position is meaningful only in relation to a particular reference assembly.

For example, the same genomic region may have different coordinates between GRCh37 and GRCh38.

Therefore:

- Use a reference assembly compatible with the analysis resources.
- Ensure the alignment and annotation references are consistent.
- Record the assembly used in the analysis.
- Do not mix genome assemblies without appropriate coordinate conversion.

---

## 15. How gene fusion analysis and WES variant analysis differ

Although both workflows use sequencing data, they answer different biological questions.

| Feature | Gene fusion analysis | WES variant analysis |
|---|---|---|
| Main objective | Identify fusion events | Identify DNA sequence variants |
| Typical input | RNA-seq FASTQ files | WES FASTQ files |
| Main evidence | Split and discordant reads | Reads supporting alternate alleles |
| Main tool in course | STAR-Fusion | GATK |
| Important output | Fusion prediction table | VCF |
| Further analysis | Fusion interpretation and validation | Variant annotation and interpretation |

The workflows may share some general concepts, such as FASTQ quality control and reference-based alignment, but their detection methods are different.

---

## 16. Practical directory structure

For this folder, use a structured directory organisation.

Example:

```text
Gene_Fusion_and_Variant_Analysis/
│
├── data/
│   ├── raw/
│   ├── trimmed/
│   └── reference/
│
├── gene_fusion/
│   ├── star_fusion/
│   ├── fusion_results/
│   └── reports/
│
├── wes_variant_analysis/
│   ├── alignment/
│   ├── bam/
│   ├── variant_calling/
│   ├── filtered_variants/
│   └── annotation/
│
├── scripts/
│
├── logs/
│
└── results/
```

The purpose of this structure is to keep input data, intermediate files, scripts and final results separate.

The exact directory structure can be adjusted to match the practical dataset.

---

## 17. Important considerations

Before starting a gene fusion or WES analysis, consider the following:

1. Confirm whether the input data are RNA-seq or WES.
2. Identify whether the study investigates somatic or germline variants.
3. Check sequencing quality before downstream analysis.
4. Select the appropriate reference genome.
5. Ensure software and reference versions are documented.
6. Keep intermediate files and logs organised.
7. Examine supporting reads before accepting candidate fusion events.
8. Do not interpret every detected variant as disease-causing.
9. Use appropriate filtering and annotation methods.
10. Document the workflow so that the analysis can be reproduced.

---

## 18. Chapter summary

This chapter introduced two important NGS applications: gene fusion detection and WES variant analysis.

Key concepts:

- Gene fusions involve the joining of regions from different genes.
- Discordant reads and split reads provide evidence for fusion events.
- RNA-seq can identify expressed fusion transcripts.
- WES focuses on protein-coding regions of the genome.
- SNVs and indels are common types of genetic variants.
- STAR-Fusion is used for fusion detection in the course workflow.
- BWA-MEM is used for read alignment in the WES workflow.
- GATK provides tools for germline and somatic variant calling.
- VCF is a standard format for storing genetic variants.
- Ensembl VEP adds functional annotation to variants.

The next chapters will move from these concepts into the practical detection and analysis workflows.

---

## 19. Further reading and documentation

- [STAR-Fusion GitHub repository](https://github.com/STAR-Fusion/STAR-Fusion)
- [STAR-Fusion documentation](https://github.com/STAR-Fusion/STAR-Fusion/wiki)
- [Arriba GitHub repository](https://github.com/suhrig/arriba)
- [BWA documentation](https://github.com/lh3/bwa)
- [SAMtools documentation](https://www.htslib.org/)
- [GATK documentation](https://gatk.broadinstitute.org/)
- [Ensembl VEP documentation](https://www.ensembl.org/info/docs/tools/vep/index.html)
- [IGV documentation](https://igv.org/doc/)

---

## 20. Completion checklist

- [ ] Understand what gene fusions are.
- [ ] Explain the biological significance of gene fusions.
- [ ] Distinguish gene fusions from SNVs and indels.
- [ ] Understand discordant reads and split reads.
- [ ] Explain how RNA-seq and WES can support fusion detection.
- [ ] Define whole-exome sequencing.
- [ ] Compare targeted sequencing, WES and WGS.
- [ ] Understand the overall WES workflow.
- [ ] Identify the main tools used in gene fusion analysis.
- [ ] Identify the main tools used in WES variant analysis.
- [ ] Understand the purpose of VCF files.
- [ ] Explain the purpose of variant annotation.
- [ ] Understand why reference genome selection matters.
