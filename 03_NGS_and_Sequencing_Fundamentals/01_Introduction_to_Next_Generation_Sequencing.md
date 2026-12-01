
# 01. Introduction to Next-Generation Sequencing (NGS)

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Define DNA sequencing and Next-Generation Sequencing (NGS).
- Explain how sequencing technologies developed.
- Differentiate first-, second- and third-generation sequencing.
- Understand the basic principle of Illumina sequencing.
- Describe the major stages of an NGS experiment.
- Explain the purpose of sequencing library preparation.
- Understand the difference between single-end and paired-end sequencing.
- Identify common sequencing data formats.
- Explain important sequencing terms such as read length, sequencing depth and coverage.
- Identify commonly used public sequencing databases.

---

## 2. What is DNA sequencing?

DNA sequencing is the process of determining the order of nucleotides in a DNA molecule.

DNA contains four types of nitrogenous bases:

- Adenine (A)
- Thymine (T)
- Guanine (G)
- Cytosine (C)

The order of these bases stores genetic information.

For example:

```text
ATGCGTACGTTAGC
```

DNA sequencing determines the exact order of these bases.

### Why is DNA sequencing important?

Sequencing allows researchers to investigate:

- Genetic variation between individuals.
- Mutations associated with diseases.
- Gene structure and function.
- Evolutionary relationships.
- Gene expression through RNA sequencing.
- Chromosomal abnormalities.
- Microbial diversity.
- Developmental and cellular processes.

### Applications in biological research

| Research area | Application of sequencing |
|---|---|
| Developmental biology | Study gene expression and developmental changes |
| Reproductive biology | Investigate molecular changes in reproductive tissues |
| Cancer biology | Identify mutations and altered gene expression |
| Genetics | Detect inherited and acquired genetic variants |
| Microbiology | Identify microorganisms and study microbial genomes |
| Stem cell biology | Investigate cell identity and differentiation |

---

## 3. What is Next-Generation Sequencing (NGS)?

Next-Generation Sequencing (NGS) refers to high-throughput sequencing technologies that allow millions of DNA fragments to be sequenced in parallel.

Traditional sequencing methods generally analyse one DNA fragment at a time.

NGS technologies can sequence millions of fragments simultaneously.

This makes it possible to analyse large amounts of genetic information more efficiently.

### Traditional sequencing vs NGS

| Feature | Sanger sequencing | NGS |
|---|---|---|
| Sequencing approach | Usually one DNA fragment per reaction | Millions of fragments in parallel |
| Throughput | Low | High |
| Data generation | Relatively small | Very large |
| Cost per base | Higher | Generally lower |
| Typical application | Individual genes or DNA regions | Whole genomes, transcriptomes and targeted panels |

### Why is NGS important?

Before high-throughput sequencing became available, analysing large genomes was expensive and time-consuming.

NGS made it possible to:

- Sequence entire genomes.
- Measure gene expression across thousands of genes.
- Identify genetic variants.
- Investigate alternative splicing.
- Study tumour heterogeneity.
- Analyse individual cells.
- Investigate epigenetic modifications.

**Important:** NGS is not one single technique. It includes several sequencing technologies with different principles, read lengths, throughput and applications.

---

## 4. Generations of sequencing technologies

Sequencing technologies are commonly grouped into three generations.

### 4.1 First-generation sequencing

The most widely known first-generation method is Sanger sequencing.

It is based on the use of chain-terminating nucleotides called dideoxynucleotides (ddNTPs).

When a ddNTP is incorporated into a growing DNA strand, DNA synthesis stops.

The resulting DNA fragments are separated according to their length, allowing the nucleotide sequence to be determined.

**Applications:**

- Sequencing individual genes.
- Confirming mutations.
- Validating selected NGS results.
- Analysing short DNA regions.

**Limitation:** Sanger sequencing has relatively low throughput compared with NGS.

### 4.2 Second-generation sequencing

Second-generation sequencing includes high-throughput technologies such as Illumina sequencing.

These technologies generate large numbers of relatively short DNA reads in parallel.

The basic Illumina sequencing process involves:

1. Preparing a sequencing library.
2. Attaching DNA fragments to a flow cell.
3. Amplifying fragments to form clusters.
4. Incorporating fluorescently labelled nucleotides.
5. Imaging the fluorescent signals.
6. Converting signals into nucleotide sequences.

**Applications:**

- Whole-genome sequencing (WGS).
- Whole-exome sequencing (WES).
- Bulk RNA sequencing.
- Single-cell sequencing.
- Targeted sequencing.
- DNA methylation analysis.

### 4.3 Third-generation sequencing

Third-generation sequencing technologies can sequence individual DNA molecules without requiring the same type of clonal amplification used in conventional Illumina sequencing.

Two important examples are:

**A. PacBio (Pacific Biosciences)**

- Uses Single Molecule Real-Time (SMRT) sequencing.
- Detects nucleotide incorporation in real time.
- Can generate long reads.
- Useful for genome assembly and structural variant detection.
- HiFi sequencing produces highly accurate long reads.

**B. Oxford Nanopore Technologies (ONT)**

- DNA or RNA molecules pass through nanopores.
- Changes in electrical current are measured.
- These signals are used to determine the nucleotide sequence.
- Can generate very long reads.
- Supports real-time sequencing.

**Applications:**

- Genome assembly.
- Structural variant detection.
- Repetitive region analysis.
- Transcript isoform identification.
- Long-range genomic analysis.

### Comparison of sequencing generations

| Feature | First generation | Second generation | Third generation |
|---|---|---|---|
| Example | Sanger | Illumina | PacBio, Oxford Nanopore |
| Throughput | Low | Very high | Platform-dependent |
| Read length | Usually hundreds of bases | Usually tens to hundreds of bases | Often thousands of bases or longer |
| Sequencing approach | Chain termination | Parallel sequencing | Single-molecule sequencing |
| Amplification | PCR-based preparation commonly used | Cluster amplification in Illumina | Single-molecule approaches |
| Main applications | Gene validation | Large-scale sequencing | Long-read sequencing |

**Remember:** These are broad categories. Read lengths, accuracy and throughput depend on the specific platform and sequencing chemistry.

---

## 5. Basic principle of Illumina sequencing

Illumina is one of the most widely used second-generation sequencing technologies.

It uses sequencing-by-synthesis.

This means that the DNA sequence is determined by observing the incorporation of nucleotides during DNA synthesis.

### Main steps

**Step 1: Library preparation**

DNA or converted cDNA fragments are prepared for sequencing.

Adapters are attached to the ends of the fragments.

**Step 2: Flow cell attachment**

The adapter sequences allow DNA fragments to bind to complementary oligonucleotides attached to a flow cell.

**Step 3: Cluster generation**

Each attached DNA fragment is amplified locally, producing a cluster of copies of the original fragment.

**Step 4: Sequencing by synthesis**

Fluorescently labelled nucleotides are incorporated into newly synthesised DNA strands.

The instrument records the fluorescent signal after each sequencing cycle.

**Step 5: Base calling**

The instrument converts the recorded signals into nucleotide sequences.

**Step 6: FASTQ generation**

The sequencing output is processed into FASTQ files containing:

- Nucleotide sequences.
- Corresponding quality scores.

### Simplified Illumina workflow

```text
DNA / cDNA sample
        |
        v
Library preparation
        |
        v
Adapter ligation
        |
        v
Flow cell attachment
        |
        v
Cluster generation
        |
        v
Sequencing by synthesis
        |
        v
Fluorescence detection
        |
        v
Base calling
        |
        v
FASTQ files
```

**Important:** FASTQ files contain the sequencing reads and their quality scores. They do not directly provide gene expression values or identify all mutations. Additional computational analysis is required.

---

## 6. What is sequencing library preparation?

A sequencing library is a collection of DNA fragments prepared for sequencing.

Library preparation converts the original biological material into a form that can be processed by a sequencing platform.

The exact procedure depends on the sequencing application and library preparation kit.

### General steps in DNA library preparation

**Step 1: DNA extraction**

DNA is isolated from the biological sample.

**Step 2: DNA fragmentation**

DNA is broken into smaller fragments.

Fragmentation can be performed using:

- Mechanical methods.
- Enzymatic methods.
- Other kit-specific methods.

**Step 3: End repair**

Fragment ends are processed to make them suitable for adapter attachment.

**Step 4: Adapter ligation**

Short DNA sequences called adapters are attached to fragment ends.

Adapters contain sequences required for sequencing and may include additional features such as sample indexes.

**Step 5: Library amplification**

Some library preparation protocols use PCR to increase the amount of library material.

PCR amplification is not required in every library preparation method.

**Step 6: Library quality assessment**

The library is checked for:

- DNA concentration.
- Fragment size distribution.
- Library quality.

**Step 7: Sequencing**

The prepared library is loaded onto the sequencing instrument.

### What are adapters?

Adapters are short DNA sequences attached to DNA fragments during library preparation.

They allow DNA fragments to interact with the sequencing platform.

Depending on the platform, adapters may contain:

- Flow cell binding sequences.
- Sequencing primer binding sites.
- Index sequences.
- Other platform-specific sequences.

### What are indexes or barcodes?

Indexes are short nucleotide sequences used to identify individual samples.

When multiple samples are pooled into one sequencing run, their indexes allow the reads to be assigned to the correct sample.

This process is called multiplexing.

### What is multiplexing?

Multiplexing means sequencing multiple samples together in the same sequencing run.

Each sample receives a unique index or combination of indexes.

After sequencing, the reads are separated according to their index sequences.

**Advantages:**

- Efficient use of sequencing capacity.
- Reduced sequencing cost per sample.
- Ability to process multiple samples in one run.

---

## 7. Single-end and paired-end sequencing

NGS experiments can generate single-end or paired-end reads.

### 7.1 Single-end sequencing

In single-end sequencing, only one end of each DNA fragment is sequenced.

```text
DNA fragment:

5' -------------------------------- 3'
        |
        v
   Read 1 only
```

The result is one sequencing read per fragment.

### 7.2 Paired-end sequencing

In paired-end sequencing, both ends of each DNA fragment are sequenced.

```text
DNA fragment:

5' -------------------------------- 3'
     ---> Read 1

                         Read 2 <---
```

The result is two reads originating from opposite ends of the same DNA fragment.

These reads are called read pairs.

### Comparison

| Feature | Single-end | Paired-end |
|---|---|---|
| Sequenced ends | One | Both |
| Reads per fragment | One | Two |
| Mapping information | Less positional information | More positional information |
| Cost | Generally lower | Generally higher |
| Useful for | Some expression studies and simpler analyses | RNA-seq, variant analysis and complex mapping |

### Why is paired-end sequencing useful?

Paired-end reads provide additional information about the location and orientation of DNA fragments.

This can improve:

- Alignment to a reference genome.
- Detection of insertions and deletions.
- Identification of structural variants.
- Analysis of alternative splicing.
- Resolution of reads from repetitive regions.

**Important:** Paired-end sequencing does not mean that the two reads are identical. They represent sequences obtained from opposite ends of the same original fragment.

---

## 8. Important sequencing terminology

### 8.1 Read

A read is a sequence of nucleotides generated by a sequencing instrument.

Example:

```text
ATGCGTACGTTAGCTAGC
```

### 8.2 Read length

Read length refers to the number of bases in an individual sequencing read.

For example:

- 50 bp read = 50 bases.
- 100 bp read = 100 bases.
- 150 bp read = 150 bases.

Here, `bp` means base pairs, although sequencing read lengths are often informally described in bases.

### 8.3 Sequencing depth

Sequencing depth refers to how many sequencing reads or observations are available for a sample or genomic region.

Higher depth generally provides more observations, but the required depth depends on the experiment.

### 8.4 Coverage

Coverage describes how much of the target genome or region is represented by sequencing reads.

For whole-genome sequencing, coverage is commonly expressed as average depth.

For example:

- 10× coverage.
- 30× coverage.
- 100× coverage.

A simplified example:

If a genomic position is represented by approximately 30 sequencing reads, it has approximately 30× read depth at that position.

**Do not confuse read length with sequencing depth.**

- Read length = number of bases in one read.
- Read depth = number of reads covering a position or region.

### 8.5 Sequencing throughput

Throughput refers to the amount of sequencing data generated by a sequencing run.

It may be expressed as:

- Number of reads.
- Number of bases.
- Gigabases (Gb).
- Terabases (Tb).

### 8.6 Insert size

Insert size is the length of the original DNA fragment between the adapter sequences.

In paired-end sequencing, the two reads originate from opposite ends of this fragment.

Insert size is important for understanding paired-read mapping and detecting genomic events.

---

## 9. Common sequencing data formats

NGS analysis involves several file formats.

Understanding these formats is essential before beginning computational analysis.

### 9.1 FASTQ

FASTQ is a standard format used to store sequencing reads and their quality scores.

Each read generally contains four lines:

1. Read identifier.
2. Nucleotide sequence.
3. Separator line.
4. Quality scores.

Example:

```text
@SEQ_ID
ATGCGTACGTAGCTAG
+
IIIIIIIIIIIIIIII
```

Explanation:

| Line | Meaning |
|---|---|
| Line 1 | Read identifier |
| Line 2 | DNA or RNA-derived sequence |
| Line 3 | Separator |
| Line 4 | Quality scores for each base |

FASTQ is commonly used as the starting input for read quality control and alignment workflows.

### 9.2 FASTA

FASTA stores nucleotide or protein sequences.

Example:

```text
>sequence_1
ATGCGTACGTAGCTAG
```

The first line begins with `>` and contains the sequence identifier.

The following line contains the sequence.

Unlike FASTQ, FASTA does not store per-base sequencing quality scores.

### 9.3 SAM

SAM stands for Sequence Alignment/Map.

It stores information about sequencing reads aligned to a reference sequence.

SAM files are text-based and can be large.

### 9.4 BAM

BAM is the binary version of SAM.

It stores alignment information in a compressed binary format.

BAM files are commonly used in sequencing analysis pipelines.

### 9.5 VCF

VCF stands for Variant Call Format.

It stores information about genetic variants such as:

- Single nucleotide variants (SNVs).
- Insertions.
- Deletions.
- Other detected variants.

VCF files are commonly generated during variant calling workflows.

### 9.6 GTF and GFF

GTF and GFF are formats used to describe genomic features.

They may contain information about:

- Genes.
- Transcripts.
- Exons.
- Genomic coordinates.
- Gene identifiers.

These files are important for genome annotation and RNA-seq analysis.

### Summary of common file formats

| Format | Main purpose |
|---|---|
| FASTQ | Sequencing reads and quality scores |
| FASTA | Reference or query sequences |
| SAM | Read alignment information |
| BAM | Compressed binary alignment information |
| VCF | Genetic variant information |
| GTF | Gene and transcript annotations |
| GFF | Genomic feature annotations |

---

## 10. Public sequencing databases

Researchers can access sequencing datasets from public repositories.

These databases are useful for learning bioinformatics, reproducing published analyses and conducting independent research.

### 10.1 NCBI Sequence Read Archive (SRA)

The Sequence Read Archive (SRA) is maintained by the National Center for Biotechnology Information (NCBI).

It stores raw sequencing data from different sequencing technologies.

Researchers can search for datasets using:

- Organism.
- Tissue.
- Experimental condition.
- Study accession.
- Sample accession.
- Sequencing platform.

SRA datasets can be downloaded using the SRA Toolkit.

### 10.2 Gene Expression Omnibus (GEO)

GEO is an NCBI repository for functional genomics data.

It contains:

- Gene expression datasets.
- Microarray data.
- RNA-seq datasets.
- Other high-throughput functional genomics data.

GEO records may include processed expression matrices, raw sequencing data links and experimental metadata.

### 10.3 European Nucleotide Archive (ENA)

ENA is maintained by the European Bioinformatics Institute (EMBL-EBI).

It provides access to nucleotide sequence data, including raw sequencing reads and associated metadata.

### 10.4 DDBJ

The DNA Data Bank of Japan is another major nucleotide sequence repository.

It participates in international exchange of sequence information with other major databases.

### Important accession types

| Accession type | Meaning |
|---|---|
| SRP | SRA study |
| SRX | SRA experiment |
| SRR | SRA run |
| SRS | SRA sample |
| GSE | GEO series |
| GSM | GEO sample |
| PRJNA | NCBI BioProject |
| SAMN | NCBI BioSample |

**Example:** An accession beginning with `SRR` identifies a sequencing run in the SRA.

An accession is an identifier used to retrieve a dataset. It is not the sequencing data itself.

---

## 11. Overview of an NGS bioinformatics workflow

After sequencing, the generated data must be processed computationally.

The exact workflow depends on the biological question and sequencing application.

A general sequencing workflow is:

```text
Biological sample
        |
        v
DNA / RNA extraction
        |
        v
Library preparation
        |
        v
Sequencing
        |
        v
Raw sequencing data
        |
        v
FASTQ files
        |
        v
Quality control
        |
        v
Read trimming (if required)
        |
        v
Read alignment or pseudoalignment
        |
        v
Downstream analysis
        |
        v
Biological interpretation
```

### Examples of downstream analyses

| Sequencing application | Main downstream analysis |
|---|---|
| Whole-genome sequencing | Genome alignment and variant analysis |
| Whole-exome sequencing | Coding-region variant analysis |
| Bulk RNA-seq | Gene expression and differential expression |
| Single-cell RNA-seq | Cell-level expression analysis |
| ATAC-seq | Chromatin accessibility analysis |
| DNA methylation sequencing | DNA methylation analysis |
| Long-read sequencing | Genome assembly and isoform analysis |

**Important:** Not all sequencing experiments follow exactly the same workflow. For example, RNA-seq and whole-genome sequencing have different biological objectives and downstream analysis methods.

---

## 12. Important considerations before starting an NGS experiment

Before analysing sequencing data, researchers should understand the experimental design and the characteristics of the dataset.

Important questions include:

1. What biological material was sequenced?
2. Was DNA or RNA used?
3. Which sequencing platform was used?
4. Was the experiment single-end or paired-end?
5. What was the read length?
6. What was the sequencing depth?
7. How many biological replicates were included?
8. What reference genome was used?
9. What genome assembly was used?
10. Are sample metadata and experimental conditions available?

### Why is sample metadata important?

Sequencing data alone cannot explain the biological context of an experiment.

Metadata provides information about the samples and experimental design.

For example:

| Sample ID | Organism | Tissue | Condition | Replicate |
|---|---|---|---|---|
| S1 | Mouse | Embryo | Control | 1 |
| S2 | Mouse | Embryo | Control | 2 |
| S3 | Mouse | Embryo | Treated | 1 |
| S4 | Mouse | Embryo | Treated | 2 |

This information is required for downstream comparisons and interpretation.

---

## 13. Common mistakes and misunderstandings

### Mistake 1: Confusing FASTA and FASTQ

- FASTA stores sequences.
- FASTQ stores sequences and quality scores.

### Mistake 2: Assuming all NGS platforms work in the same way

Illumina, PacBio and Oxford Nanopore use different sequencing principles.

### Mistake 3: Confusing read length and sequencing depth

Read length describes the length of an individual read.

Sequencing depth describes how many reads cover a position or region.

### Mistake 4: Assuming more sequencing depth always produces better results

Increasing sequencing depth can improve detection, but it does not correct poor experimental design, contamination or sample quality.

### Mistake 5: Ignoring sample metadata

Without sample metadata, it becomes difficult to identify experimental groups and interpret biological differences.

### Mistake 6: Treating all sequencing applications as RNA-seq

NGS includes DNA sequencing, RNA sequencing, single-cell sequencing, epigenomics and many other applications.

Each requires an appropriate analytical workflow.

---

## 14. Best practices

- Understand the biological question before selecting a sequencing method.
- Choose the sequencing platform according to the research objective.
- Maintain accurate sample identifiers and metadata.
- Record the sequencing platform and library preparation method.
- Check whether reads are single-end or paired-end.
- Record read length and sequencing depth.
- Keep original raw sequencing files unchanged.
- Maintain separate directories for raw and processed data.
- Use appropriate reference genome assemblies and annotation files.
- Record software versions and analysis parameters.
- Follow platform-specific documentation.

---

## 15. Key takeaways

- DNA sequencing determines the order of nucleotides in DNA.
- NGS enables millions of DNA fragments to be sequenced in parallel.
- Sanger sequencing is a first-generation sequencing method.
- Illumina is a widely used second-generation sequencing technology.
- PacBio and Oxford Nanopore are examples of third-generation sequencing technologies.
- Illumina sequencing uses sequencing-by-synthesis.
- Library preparation makes DNA fragments suitable for sequencing.
- Adapters allow fragments to interact with the sequencing platform.
- Indexes identify individual samples in multiplexed sequencing experiments.
- Single-end sequencing reads one end of a fragment, whereas paired-end sequencing reads both ends.
- FASTQ files contain sequencing reads and quality scores.
- SRA, GEO and ENA provide access to publicly available sequencing datasets.
- The appropriate downstream workflow depends on the sequencing application and biological question.

---

## 16. Useful resources

### Sequencing technology

- Illumina: https://www.illumina.com/
- PacBio: https://www.pacb.com/
- Oxford Nanopore Technologies: https://nanoporetech.com/
- NCBI Bookshelf: https://www.ncbi.nlm.nih.gov/books/

### Public sequencing databases

- NCBI SRA: https://www.ncbi.nlm.nih.gov/sra
- NCBI GEO: https://www.ncbi.nlm.nih.gov/geo/
- European Nucleotide Archive: https://www.ebi.ac.uk/ena/browser/
- DDBJ: https://www.ddbj.nig.ac.jp/

### File format documentation

- SAM/BAM and related specifications: https://samtools.github.io/hts-specs/
- NCBI SRA documentation: https://www.ncbi.nlm.nih.gov/sra/docs/

---

**End of Chapter 01**
