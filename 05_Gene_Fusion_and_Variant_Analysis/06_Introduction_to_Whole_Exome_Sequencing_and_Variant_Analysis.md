
# 06. Introduction to Whole-Exome Sequencing and Variant Analysis

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain what whole-exome sequencing (WES) is.
- Understand the difference between whole-genome sequencing and whole-exome sequencing.
- Explain how exome capture works.
- Identify the main applications of WES.
- Understand the different types of genetic variants.
- Distinguish germline and somatic variants.
- Understand the major steps involved in WES data analysis.
- Identify the purpose of commonly used bioinformatics tools.
- Understand the role of reference genomes, BAM files and VCF files.
- Recognise the limitations of WES.

---

## 2. Introduction to whole-exome sequencing

Whole-exome sequencing (WES) is a next-generation sequencing (NGS) approach used to analyse the protein-coding regions of the genome.

The human genome contains approximately 3 billion base pairs.

However, protein-coding regions, collectively known as the exome, represent only approximately 1–2% of the human genome.

Although these regions make up a relatively small proportion of the genome, they contain many variants associated with inherited disorders and other diseases.

WES therefore provides a targeted and comparatively cost-effective approach to investigating genetic variation in coding regions.

### What is an exome?

An exome is the collection of exons across the genome.

Exons are regions of genes that remain in mature RNA after introns are removed during RNA splicing.

Many exons contain protein-coding sequences.

```text
Gene structure:

Promoter
   |
   v
[ Exon 1 ]---Intron---[ Exon 2 ]---Intron---[ Exon 3 ]

       |                  |                   |
       v                  v                   v

              Mature RNA after splicing

              [ Exon 1 ][ Exon 2 ][ Exon 3 ]
```

The collection of protein-coding exons across the genome is commonly referred to as the exome.

**Important:** The exome and the entire set of genomic exons are not always identical in practical sequencing designs. WES capture kits differ in the regions they target.

---

## 3. Whole-genome sequencing versus whole-exome sequencing

Two commonly used sequencing approaches are:

1. Whole-genome sequencing (WGS).
2. Whole-exome sequencing (WES).

They differ mainly in the genomic regions they attempt to sequence.

### 3.1 Whole-genome sequencing

Whole-genome sequencing aims to sequence the entire genome.

It can provide information about:

- Coding regions.
- Intronic regions.
- Intergenic regions.
- Regulatory regions.
- Other genomic regions.

WGS can be used to investigate a wide range of genetic variants, including some structural and non-coding variants.

### 3.2 Whole-exome sequencing

Whole-exome sequencing focuses on selected coding regions.

It generally uses an enrichment or capture process to select target regions before sequencing.

WES is commonly used to identify:

- Single-nucleotide variants.
- Small insertions.
- Small deletions.
- Some coding-region splice-site variants.
- Selected structural variants, depending on the capture design and analysis method.

### 3.3 Comparison

| Feature | WGS | WES |
|---|---|---|
| Full name | Whole-genome sequencing | Whole-exome sequencing |
| Target | Nearly the entire genome | Selected exonic regions |
| Genomic coverage | Broad | Restricted to captured targets |
| Coding regions | Yes | Yes, depending on capture design |
| Intronic regions | Yes | Usually limited |
| Intergenic regions | Yes | Usually limited |
| Non-coding variants | Can be investigated | Limited detection |
| Cost and data volume | Generally higher | Generally lower |
| Main application | Broad genomic investigation | Coding-region variant analysis |

### Key point

WES does not sequence every region of every gene.

It sequences regions selected by the capture kit.

Therefore, the exact genomic coverage depends on the experimental design.

---

## 4. How does whole-exome sequencing work?

WES generally involves several laboratory steps before computational analysis.

### 4.1 DNA extraction

Genomic DNA is isolated from the biological sample.

Possible sample sources include:

- Blood.
- Tissue.
- Cultured cells.
- Tumour tissue.
- Other suitable biological materials.

### 4.2 DNA fragmentation

The extracted DNA is fragmented into smaller pieces suitable for sequencing library preparation.

### 4.3 Library preparation

Sequencing adapters are added to the DNA fragments.

These adapters allow the fragments to be processed by the sequencing platform.

### 4.4 Exome capture

Capture probes are used to enrich DNA fragments corresponding to the targeted exonic regions.

The probes bind to complementary target sequences.

Uncaptured DNA fragments are removed or depleted according to the capture protocol.

### 4.5 Sequencing

The enriched DNA library is sequenced.

The sequencing platform produces short DNA reads.

### 4.6 Computational analysis

The generated sequencing reads are processed using bioinformatics tools to identify genetic variants.

### Overall laboratory workflow

```text
Biological sample
       |
       v
DNA extraction
       |
       v
DNA fragmentation
       |
       v
Library preparation
       |
       v
Exome capture
       |
       v
Sequencing
       |
       v
Raw FASTQ files
       |
       v
Bioinformatics analysis
```

---

## 5. What are genetic variants?

A genetic variant is a difference in DNA sequence compared with a reference sequence or another specified comparison.

Variants may occur naturally or arise through biological processes such as mutation.

They can be inherited or acquired.

Some variants have no known functional effect, while others can affect gene expression, RNA processing or protein function.

Variant analysis aims to identify and interpret these differences.

---

## 6. Types of genetic variants

Several types of genetic variants can be investigated using sequencing data.

### 6.1 Single-nucleotide variants (SNVs)

A single-nucleotide variant is a change involving one nucleotide.

Example:

```text
Reference: A T G C C A T G
Sample:    A T G T C A T G
                  |
                  v
             C changes to T
```

Only one nucleotide differs between the two sequences.

SNVs may occur in coding or non-coding regions.

Depending on their location and consequence, they may affect protein sequence or gene regulation.

### 6.2 Insertions

An insertion occurs when one or more nucleotides are added to a DNA sequence.

Example:

```text
Reference: A T G C C A T G
Sample:    A T G G C C A T G
                  |
                  v
             Additional G
```

### 6.3 Deletions

A deletion occurs when one or more nucleotides are removed.

Example:

```text
Reference: A T G C C A T G
Sample:    A T G C A T G
                  |
                  v
             One C removed
```

### 6.4 Insertions and deletions (indels)

Small insertions and deletions are collectively called indels.

An indel within a coding sequence can alter the reading frame if the number of inserted or deleted nucleotides is not divisible by three.

### 6.5 Copy-number variants (CNVs)

Copy-number variants involve gains or losses of genomic DNA segments.

Examples include:

- Deletions.
- Duplications.
- Amplifications.

WES can provide evidence for some CNVs through differences in sequencing read depth across captured regions.

However, CNV detection requires specialised analysis and is influenced by capture variability and coverage.

### 6.6 Structural variants

Structural variants involve larger genomic changes.

Examples include:

- Large deletions.
- Large insertions.
- Inversions.
- Translocations.
- Complex rearrangements.

WES may detect evidence for some structural variants, but it is not ideal for comprehensive structural variant analysis because many breakpoints occur outside captured exonic regions.

---

## 7. Germline versus somatic variants

Genetic variants can also be classified according to how they arise.

### 7.1 Germline variants

Germline variants are present in the reproductive cell lineage and can be inherited by offspring.

They may be identified in samples such as blood or saliva, depending on the biological context.

Germline variants can be associated with inherited genetic conditions.

### 7.2 Somatic variants

Somatic variants arise in non-reproductive cells during an individual's lifetime.

They are not generally inherited by offspring.

Somatic variants are particularly important in cancer research because tumour cells can acquire genetic changes during disease development.

### Comparison

| Feature | Germline variant | Somatic variant |
|---|---|---|
| Origin | Reproductive cell lineage | Acquired in body cells |
| Inheritance | Can be inherited | Generally not inherited |
| Distribution | Often present throughout the body | May be restricted to certain cells or tissues |
| Common research application | Inherited disorders | Cancer and tumour evolution |
| Typical analysis | Germline variant calling | Somatic variant calling |

### Why does this distinction matter?

The choice of variant-calling tool and analysis strategy depends on whether the objective is to identify inherited variants or acquired variants.

For example:

- GATK HaplotypeCaller is commonly used for germline variant calling.
- GATK Mutect2 is commonly used for somatic variant calling.

These tools are not interchangeable without considering the experimental design.

---

## 8. How variants affect genes and proteins

The functional consequences of a genetic variant depend on its location and the biological context.

Variants can be classified into several consequence categories.

### 8.1 Synonymous variant

A nucleotide change alters a codon but does not change the encoded amino acid.

Example:

```text
Original codon: GAA
Altered codon:  GAG

Both encode glutamic acid.
```

A synonymous variant does not change the amino acid sequence, although some synonymous variants can still affect RNA processing, stability or translation.

### 8.2 Missense variant

A nucleotide change results in a different amino acid.

Example:

```text
Original codon: GAA
Altered codon:  GCA

Glutamic acid changes to alanine.
```

The functional effect depends on the amino acid substitution and its location within the protein.

### 8.3 Nonsense variant

A nucleotide change introduces a premature stop codon.

This can result in a shortened protein or degradation of the transcript through nonsense-mediated decay.

### 8.4 Frameshift variant

An insertion or deletion changes the reading frame.

Example:

```text
Original sequence:

ATG | AAA | GGC | TTT

After insertion:

ATG | CAA | AGG | CTT | ...
```

The downstream codons are changed.

Frameshift variants can have substantial effects on protein structure and function.

### 8.5 Splice-site variant

A variant affects a sequence involved in RNA splicing.

It may alter how exons are joined together.

Possible consequences include:

- Exon skipping.
- Intron retention.
- Use of an alternative splice site.

### 8.6 Other variant consequences

Other possible annotations include:

- Start-loss.
- Stop-loss.
- In-frame insertion.
- In-frame deletion.
- UTR variant.
- Intronic variant.
- Upstream or downstream gene variant.

These consequences can be annotated using tools such as Ensembl Variant Effect Predictor (VEP).

---

## 9. Overview of the WES bioinformatics workflow

After sequencing, raw reads are generally provided as FASTQ files.

These files undergo several computational steps before variants are identified and interpreted.

The overall workflow used in this course is:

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
Reference genome
    GRCh37 / GRCh38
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
       |
       v
Ensembl VEP
       |
       v
Variant interpretation
```

Each stage produces files that are used by the next stage.

---

## 10. Main tools used in WES analysis

### 10.1 FastQC

FastQC is used to assess the quality of raw sequencing reads.

It produces reports containing information about:

- Per-base sequence quality.
- Per-sequence quality scores.
- Adapter content.
- Sequence duplication.
- GC content.
- Sequence length distribution.

Input:

```text
FASTQ files
```

Output:

```text
FastQC HTML report
FastQC ZIP report
```

### 10.2 Cutadapt

Cutadapt is used to remove adapter sequences and optionally filter reads.

It can help prepare sequencing reads for alignment.

Input:

```text
FASTQ files
```

Output:

```text
Trimmed FASTQ files
```

### 10.3 BWA-MEM

BWA-MEM is a read aligner commonly used for mapping sequencing reads to a reference genome.

In WES analysis, it aligns DNA sequencing reads against a reference genome.

Input:

- FASTQ files.
- Reference genome index.

Output:

- SAM alignment file, which can subsequently be converted into BAM format.

### 10.4 SAMtools

SAMtools is used to manipulate and examine sequence alignment files.

It supports operations such as:

- SAM-to-BAM conversion.
- Sorting.
- Indexing.
- Alignment statistics.
- Alignment file inspection.

Input:

```text
SAM or BAM files
```

Output:

```text
Sorted BAM files
BAM index files
Alignment statistics
```

### 10.5 GATK

The Genome Analysis Toolkit (GATK) provides tools for genomic variant analysis.

Two important variant callers are:

| Tool | Main application |
|---|---|
| HaplotypeCaller | Germline variant calling |
| Mutect2 | Somatic variant calling |

GATK can also be used for filtering and other processing steps.

### 10.6 Ensembl VEP

The Variant Effect Predictor (VEP) is used to annotate genetic variants.

It provides information about:

- Affected genes.
- Transcript consequences.
- Predicted amino acid changes.
- Variant consequences.
- Known variant identifiers.
- Population allele frequencies, when available.
- Clinical significance annotations, when available.
- Computational prediction scores, when available.

Input:

```text
VCF file
```

Output:

```text
Annotated variant results
```

---

## 11. Important file formats used in WES analysis

Understanding file formats is essential because each stage of the workflow produces a different type of file.

| File format | Purpose |
|---|---|
| FASTQ | Sequencing reads and quality scores |
| FASTA | Reference genome sequence |
| SAM | Sequence alignment information |
| BAM | Binary representation of SAM |
| BAI | BAM index |
| VCF | Genetic variant information |
| TBI | Tabix index for compressed, coordinate-sorted files |
| GTF/GFF | Gene and transcript annotation |

### 11.1 FASTQ

FASTQ files contain sequencing reads and quality scores.

They are the main starting point for read-based sequencing analysis.

### 11.2 FASTA

FASTA files contain nucleotide or protein sequences.

In WES analysis, a reference genome FASTA file provides the sequence used for read alignment.

Example:

```text
>chr1
ATGCGTACGTAGCTAGCTAG...
```

### 11.3 SAM

SAM stands for Sequence Alignment/Map.

It stores alignment information in a text-based format.

It can contain:

- Read names.
- Alignment positions.
- Mapping quality.
- CIGAR strings.
- Sequence information.
- Alignment tags.

### 11.4 BAM

BAM is the binary version of SAM.

It stores the same general alignment information in a compressed binary format.

BAM files are commonly used in downstream sequencing analysis.

### 11.5 VCF

VCF stands for Variant Call Format.

It stores information about genetic variants identified during variant calling.

A VCF file can contain:

- Chromosome.
- Position.
- Reference allele.
- Alternate allele.
- Quality.
- Filter status.
- Additional variant annotations.

We will study VCF structure and interpretation in later chapters.

---

## 12. Reference genome and genome assembly

A reference genome is a standardised genome sequence used as a coordinate system for aligning sequencing reads.

Common human reference assemblies include:

- GRCh37, also called hg19.
- GRCh38, also called hg38.

### Why is the reference genome important?

During alignment, sequencing reads are compared with the reference genome.

Variant callers then identify differences between the sample and the selected reference.

The reference assembly determines the genomic coordinates used in the analysis.

### Important considerations

- Use the correct organism reference.
- Record the genome assembly.
- Check compatibility with the annotation resource.
- Use the same assembly consistently across analysis stages.
- Avoid mixing genomic coordinates from different assemblies without performing a suitable conversion.

A variant reported at one coordinate in GRCh37 may have a different coordinate in GRCh38.

---

## 13. Germline and somatic variant calling tools

The choice of variant caller depends on the biological question.

### 13.1 Germline variant calling using HaplotypeCaller

GATK HaplotypeCaller is commonly used to identify germline variants.

It uses local haplotype assembly to examine possible variants in sequencing data.

General workflow:

```text
Aligned BAM
    |
    v
GATK HaplotypeCaller
    |
    v
GVCF or VCF output
    |
    v
Genotyping and filtering
    |
    v
Variant interpretation
```

HaplotypeCaller can be used in single-sample or joint-genotyping workflows, depending on the study design.

### 13.2 Somatic variant calling using Mutect2

Mutect2 is commonly used to identify somatic variants, particularly in cancer sequencing studies.

A tumour-normal analysis can compare:

- Tumour sample.
- Matched normal sample.

General workflow:

```text
Tumour BAM + Normal BAM
          |
          v
       Mutect2
          |
          v
    Candidate variants
          |
          v
  FilterMutectCalls
          |
          v
    Filtered variants
          |
          v
   Variant annotation
```

Matched normal data help distinguish acquired tumour variants from inherited variation.

Some somatic studies use tumour-only analysis, but interpretation is more challenging without matched normal data.

### Important distinction

HaplotypeCaller and Mutect2 are designed for different variant-calling contexts.

The caller should be selected according to the sample type and study objective.

---

## 14. Why variant annotation is necessary

Variant calling identifies candidate differences between the sample and reference genome.

However, a list of genomic coordinates alone does not explain their possible biological significance.

Variant annotation connects the genomic variants with biological information.

For example, annotation can identify:

- Which gene contains the variant.
- Which transcript is affected.
- Whether the variant is synonymous or missense.
- Whether a stop codon is introduced.
- Whether a splice site may be affected.
- Whether the variant has known population frequency information.

### Example

Consider a hypothetical variant:

```text
Chromosome: 1
Position:   123456
Reference:  A
Alternate:  G
```

This information identifies a sequence difference.

After annotation, additional information may be available:

```text
Gene:             GENE_A
Consequence:      Missense variant
Amino acid change: p.Arg50Gly
```

These are hypothetical values for illustrating annotation.

They are not actual results from a sequencing experiment.

---

## 15. Limitations of WES

WES is useful for coding-region variant analysis, but it has important limitations.

### 15.1 Incomplete capture

Not every exon is captured equally.

Some regions may have poor or insufficient coverage.

### 15.2 Non-coding variants

Most intronic and intergenic regions are not targeted by standard exome capture.

Consequently, many non-coding variants are not detected.

### 15.3 Structural variants

WES is not designed for comprehensive structural variant detection.

Large rearrangements and breakpoints outside captured regions may be missed.

### 15.4 Repetitive regions

Some genomic regions are difficult to align accurately because they contain repeated sequences.

This can affect variant identification.

### 15.5 Coverage variation

Different exons may have different sequencing depths.

Low-coverage regions can reduce confidence in variant detection.

### 15.6 Variant interpretation

Identifying a variant does not automatically establish that it causes a disease or produces a functional effect.

Additional biological evidence may be required.

---

## 16. Practical exercise: Understanding a WES study

Imagine a research group wants to investigate genetic variants associated with an inherited condition.

They collect blood samples from affected individuals and suitable comparison individuals.

The samples undergo DNA extraction, exome capture and sequencing.

The resulting FASTQ files are processed using a bioinformatics workflow.

### Questions

1. Why would the researchers select WES rather than WGS?
2. What is the purpose of exome capture?
3. Which tool can be used to assess FASTQ quality?
4. Which tool can be used for DNA read alignment?
5. What is the purpose of converting SAM to BAM?
6. Which GATK tool is commonly used for germline variant calling?
7. What information does a VCF file contain?
8. Why is variant annotation necessary?
9. Can WES identify every possible genetic variant in a sample?
10. Why must the reference genome assembly be recorded?

---

## 17. Chapter summary

Whole-exome sequencing is a targeted sequencing approach used to investigate selected coding regions of the genome.

Key points:

- The exome represents approximately 1–2% of the human genome.
- WES uses capture probes to enrich selected genomic regions.
- WGS aims to analyse the entire genome.
- WES can identify SNVs and small indels in adequately captured regions.
- Some CNVs and structural variants may also be investigated, depending on the data and analysis method.
- Germline and somatic variants require different analysis strategies.
- FastQC assesses raw sequencing quality.
- Cutadapt can remove adapters.
- BWA-MEM aligns DNA reads to a reference genome.
- SAMtools processes alignment files.
- GATK HaplotypeCaller is commonly used for germline variant calling.
- GATK Mutect2 is commonly used for somatic variant calling.
- VEP annotates genetic variants.
- Reference genome consistency is essential.
- WES has limitations in poorly captured, non-coding and complex genomic regions.

The next chapter will focus on preparing WES sequencing data and performing quality control before alignment.

---

## 18. Further reading and official documentation

- [GATK documentation](https://gatk.broadinstitute.org/)
- [BWA GitHub repository](https://github.com/lh3/bwa)
- [SAMtools documentation](https://www.htslib.org/)
- [FastQC documentation](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [Cutadapt documentation](https://cutadapt.readthedocs.io/)
- [Ensembl VEP documentation](https://www.ensembl.org/info/docs/tools/vep/index.html)
- [NCBI Genome resources](https://www.ncbi.nlm.nih.gov/datasets/genome/)

---

## 19. Completion checklist

- [ ] Explain whole-exome sequencing.
- [ ] Distinguish WES from WGS.
- [ ] Explain the purpose of exome capture.
- [ ] Identify the main laboratory steps in WES.
- [ ] Recognise different types of genetic variants.
- [ ] Distinguish germline and somatic variants.
- [ ] Explain synonymous, missense, nonsense and frameshift variants.
- [ ] Understand the WES bioinformatics workflow.
- [ ] Identify the purpose of FastQC and Cutadapt.
- [ ] Explain the role of BWA-MEM.
- [ ] Understand SAM and BAM files.
- [ ] Distinguish HaplotypeCaller from Mutect2.
- [ ] Understand the purpose of VCF files.
- [ ] Explain the role of VEP.
- [ ] Understand the importance of genome assembly.
- [ ] Recognise the limitations of WES.
