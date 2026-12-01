
# 02. Sequencing Technologies and Platforms

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the principles behind major sequencing technologies.
- Describe how Illumina sequencing works.
- Understand PacBio Single Molecule Real-Time (SMRT) sequencing.
- Explain how Oxford Nanopore sequencing works.
- Understand the basic principle of Ion Torrent sequencing.
- Differentiate short-read and long-read sequencing.
- Compare sequencing platforms based on read length, throughput, accuracy and applications.
- Understand the strengths and limitations of each platform.
- Select an appropriate sequencing technology for different biological research questions.

---

## 2. Introduction to sequencing platforms

A sequencing platform is the instrument and associated technology used to determine the nucleotide sequence of DNA or RNA.

Different platforms use different methods to detect nucleotide information.

The major sequencing technologies discussed in this chapter are:

1. Illumina sequencing.
2. PacBio sequencing.
3. Oxford Nanopore sequencing.
4. Ion Torrent sequencing.

### Why are different sequencing technologies needed?

No single sequencing technology is ideal for every research question.

For example:

- Illumina is widely used for high-throughput short-read sequencing.
- PacBio HiFi is useful when accurate long reads are required.
- Oxford Nanopore can generate very long reads and supports real-time sequencing.
- Ion Torrent detects nucleotide incorporation through changes in pH.

The choice of platform depends on the biological question, sample type, required read length, sequencing depth, accuracy, throughput and available resources.

---

## 3. Illumina sequencing

<IMAGE_PLACEHOLDER>
</IMAGE_PLACEHOLDER>

Illumina is a widely used second-generation sequencing technology.

It uses a method called **Sequencing by Synthesis (SBS)**.

In this approach, DNA sequences are determined by detecting fluorescent signals produced when nucleotides are incorporated into newly synthesised DNA strands.

### 3.1 Principle of Illumina sequencing

Illumina sequencing involves the following major steps:

1. Library preparation.
2. Flow cell attachment.
3. Cluster generation.
4. Sequencing by synthesis.
5. Signal detection.
6. Base calling.

### 3.2 Step-by-step workflow

**Step 1: Library preparation**

DNA is fragmented into smaller pieces.

Adapters are attached to both ends of the DNA fragments.

These adapters allow the fragments to attach to the flow cell.

**Step 2: Flow cell attachment**

The prepared DNA library is loaded onto a flow cell.

The flow cell contains oligonucleotides that are complementary to sequences in the adapters.

DNA fragments bind to these oligonucleotides.

**Step 3: Bridge amplification**

The attached DNA fragments bend over and bind to nearby oligonucleotides on the flow cell surface.

DNA polymerase synthesises complementary strands.

Repeated amplification cycles produce clusters containing many copies of the same original DNA fragment.

This process is called bridge amplification.

**Step 4: Sequencing by synthesis**

Fluorescently labelled reversible terminator nucleotides are added.

During each sequencing cycle:

- A nucleotide is incorporated into the growing DNA strand.
- Its fluorescent signal is detected.
- The signal identifies the incorporated base.
- The fluorescent label and temporary blocking group are removed.
- The next cycle begins.

This process is repeated to determine the sequence.

**Step 5: Imaging and signal detection**

The instrument records fluorescence from each cluster.

The signal is used to identify which nucleotide was incorporated during each cycle.

**Step 6: Base calling**

The sequencing instrument converts the detected signals into nucleotide sequences.

The output includes reads and their associated quality scores.

### Simplified Illumina workflow

```text
DNA sample
    |
    v
DNA fragmentation
    |
    v
Adapter ligation
    |
    v
Library preparation
    |
    v
Flow cell attachment
    |
    v
Bridge amplification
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

### 3.3 Important features of Illumina sequencing

- Uses sequencing by synthesis.
- Uses fluorescently labelled reversible terminator nucleotides.
- Generates short sequencing reads.
- Sequences many DNA fragments in parallel.
- Commonly supports single-end and paired-end sequencing.
- Produces FASTQ files with nucleotide sequences and quality scores.

### 3.4 Examples of Illumina platforms

Examples of Illumina sequencing instruments include:

| Platform | General use |
|---|---|
| MiSeq | Smaller sequencing projects and targeted applications |
| NextSeq | Medium- to high-throughput sequencing |
| NovaSeq | High-throughput sequencing projects |

Instrument capabilities, read lengths and throughput differ by model and sequencing chemistry.

### 3.5 Applications

Illumina sequencing is commonly used for:

- Whole-genome sequencing.
- Whole-exome sequencing.
- Bulk RNA sequencing.
- Single-cell RNA sequencing.
- Targeted gene panels.
- DNA methylation studies.
- Differential gene expression analysis.

### 3.6 Advantages

- High sequencing throughput.
- High per-base accuracy.
- Suitable for large-scale sequencing projects.
- Widely supported bioinformatics tools.
- Useful for detecting many types of small genetic variants.
- Established workflows for RNA-seq and DNA sequencing.

### 3.7 Limitations

- Produces relatively short reads compared with long-read technologies.
- Can have difficulty resolving highly repetitive genomic regions.
- May not fully resolve complex structural variants.
- PCR amplification during library preparation can introduce bias when used.
- Short reads can make transcript isoform reconstruction difficult.

**Remember:** Illumina is particularly useful when a project requires large numbers of accurate short reads.

---

## 4. PacBio sequencing

<IMAGE_PLACEHOLDER>
</IMAGE_PLACEHOLDER>

PacBio (Pacific Biosciences) is a third-generation sequencing technology.

It uses **Single Molecule Real-Time (SMRT) sequencing**.

Unlike conventional Illumina sequencing, PacBio can observe DNA synthesis at the level of individual DNA molecules.

One important advantage is its ability to generate long sequencing reads.

### 4.1 Principle of PacBio SMRT sequencing

PacBio sequencing uses specialised structures called Zero-Mode Waveguides (ZMWs).

A ZMW is a small observation chamber that allows the instrument to detect fluorescent signals generated during DNA synthesis.

DNA polymerase is positioned within the observation area.

As the polymerase incorporates fluorescently labelled nucleotides, the instrument detects the corresponding signals.

These signals are used to determine the DNA sequence.

### 4.2 Step-by-step workflow

**Step 1: DNA preparation**

High-quality DNA is extracted from the biological sample.

The DNA is prepared according to the requirements of the sequencing application.

**Step 2: SMRTbell library preparation**

For common PacBio HiFi workflows, DNA fragments are converted into circular SMRTbell templates.

Hairpin adapters are attached to both ends of the DNA fragment.

This produces a circular template that allows the polymerase to move repeatedly around the same DNA insert.

**Step 3: Loading into the SMRT Cell**

The prepared SMRTbell templates are loaded into a SMRT Cell.

The SMRT Cell contains many Zero-Mode Waveguides.

**Step 4: DNA synthesis**

DNA polymerase incorporates fluorescently labelled nucleotides.

Each nucleotide produces a characteristic fluorescent signal during incorporation.

**Step 5: Signal detection**

The instrument records the fluorescent signals in real time.

The signal information is processed to determine the nucleotide sequence.

**Step 6: HiFi read generation**

For HiFi sequencing, multiple passes around the circular template can be used to generate a highly accurate consensus sequence.

The resulting reads are called HiFi reads.

### Simplified PacBio workflow

```text
High-quality DNA
       |
       v
DNA fragmentation
       |
       v
SMRTbell library preparation
       |
       v
Circular DNA templates
       |
       v
Loading into SMRT Cell
       |
       v
DNA polymerase activity
       |
       v
Fluorescent signal detection
       |
       v
Base calling
       |
       v
HiFi reads
```

### 4.3 What are HiFi reads?

HiFi stands for High-Fidelity sequencing.

PacBio HiFi reads combine long-read sequencing with high consensus accuracy.

The polymerase reads around a circular DNA template multiple times.

The repeated observations are combined to generate a consensus sequence.

This improves the accuracy of the final read.

**Important:** A HiFi read is not simply one low-quality long read. It is a consensus sequence generated from repeated observations of the same template molecule.

### 4.4 Applications

PacBio sequencing is useful for:

- De novo genome assembly.
- Structural variant detection.
- Haplotype phasing.
- Complex genomic region analysis.
- Full-length transcript sequencing.
- Alternative splicing and isoform analysis.
- Genome annotation.

### 4.5 Advantages

- Generates long sequencing reads.
- HiFi reads provide high consensus accuracy.
- Useful for resolving repetitive genomic regions.
- Can support haplotype-resolved genome assembly.
- Useful for identifying transcript isoforms.
- Can detect certain DNA base modifications using appropriate analysis methods.

### 4.6 Limitations

- Requires suitable high-quality DNA for many applications.
- Long-read library preparation can require more input material than some short-read workflows.
- Instrument and sequencing costs may be higher for some projects.
- Data processing requires appropriate long-read bioinformatics tools.
- HiFi read length and throughput depend on the library, instrument and sequencing chemistry.

**Remember:** PacBio HiFi is particularly useful when both long reads and high sequence accuracy are important.

---

## 5. Oxford Nanopore Technologies (ONT)

<IMAGE_PLACEHOLDER>
</IMAGE_PLACEHOLDER>

Oxford Nanopore Technologies is a third-generation sequencing technology.

It uses nanopores to identify nucleotide sequences by measuring changes in electrical current.

Unlike Illumina and PacBio, which detect fluorescent signals, Oxford Nanopore measures electrical signals as a DNA or RNA molecule passes through a nanopore.

### 5.1 Principle of nanopore sequencing

A nanopore is a very small protein pore embedded in a membrane.

An electrical potential is applied across the membrane.

This produces an ionic current through the nanopore.

When a DNA or RNA molecule passes through the pore, it changes the ionic current.

Different nucleotide combinations produce characteristic signal patterns.

The instrument records these changes.

Basecalling software converts the electrical signals into nucleotide sequences.

### 5.2 Step-by-step workflow

**Step 1: Nucleic acid extraction**

DNA or RNA is extracted from the biological sample.

The extraction method depends on the sequencing application.

**Step 2: Library preparation**

Sequencing adapters are attached to the nucleic acid molecules.

The adapters help the molecules interact with the nanopore sequencing system.

Some protocols use motor proteins to control the movement of DNA through the pore.

**Step 3: Loading onto the flow cell**

The prepared library is loaded onto the nanopore flow cell.

The flow cell contains many nanopores embedded in a membrane.

**Step 4: Molecule movement through the nanopore**

DNA or RNA molecules are guided through the nanopore.

A motor protein helps regulate the speed of movement in many standard workflows.

**Step 5: Electrical signal detection**

As the nucleic acid moves through the pore, the ionic current changes.

The instrument records these current changes over time.

**Step 6: Basecalling**

Basecalling software analyses the electrical signal and predicts the nucleotide sequence.

The resulting reads can be stored in FASTQ format, together with their quality scores.

### Simplified Oxford Nanopore workflow

```text
DNA / RNA sample
       |
       v
Nucleic acid extraction
       |
       v
Library preparation
       |
       v
Adapter attachment
       |
       v
Flow cell loading
       |
       v
Molecule passes through nanopore
       |
       v
Electrical current changes
       |
       v
Signal recording
       |
       v
Basecalling
       |
       v
FASTQ files
```

### 5.3 Important features of Oxford Nanopore sequencing

- Measures changes in ionic current.
- Can sequence DNA and RNA using appropriate protocols.
- Supports long-read sequencing.
- Can generate ultra-long reads under suitable conditions.
- Supports real-time sequencing.
- Does not require clonal cluster amplification as part of the nanopore signal-detection process.
- Can support direct detection of certain base modifications using suitable methods and analysis.

### 5.4 Examples of Oxford Nanopore platforms

| Platform | General use |
|---|---|
| MinION | Portable sequencing and smaller projects |
| GridION | Multiple sequencing flow cells and medium-scale projects |
| PromethION | Higher-throughput sequencing projects |

These instruments differ in the number of flow cells they can process and their overall sequencing capacity.

### 5.5 Applications

Oxford Nanopore sequencing is useful for:

- Whole-genome sequencing.
- De novo genome assembly.
- Structural variant detection.
- Transcriptome analysis.
- Full-length RNA sequencing.
- Pathogen identification.
- Real-time genomic surveillance.
- Detection of selected DNA and RNA modifications.

### 5.6 Advantages

- Can generate very long reads.
- Supports real-time data generation.
- Portable sequencing options are available.
- Can sequence DNA and RNA with suitable protocols.
- Useful for resolving repetitive genomic regions.
- Can support direct RNA sequencing.
- Can detect some base modifications without conventional chemical conversion methods.

### 5.7 Limitations

- Raw signal interpretation requires specialised basecalling software.
- Accuracy depends on chemistry, basecalling models and sequencing conditions.
- Some sequence contexts can be more difficult to interpret.
- Library preparation and DNA quality strongly influence read length.
- Data processing and storage requirements can be substantial.

**Remember:** Oxford Nanopore is particularly useful when very long reads, real-time analysis or direct RNA sequencing are important.

---

## 6. Ion Torrent sequencing

Ion Torrent is another second-generation sequencing technology.

It uses a method called **semiconductor sequencing**.

Unlike Illumina, it does not depend on fluorescent imaging to detect nucleotide incorporation.

Instead, it detects changes in pH associated with nucleotide incorporation.

### 6.1 Principle

When DNA polymerase incorporates a nucleotide into a growing DNA strand, a hydrogen ion (H+) is released.

This causes a small change in pH.

The Ion Torrent instrument detects this change using a semiconductor sensor.

The signal is used to determine which nucleotide was incorporated.

### 6.2 Simplified workflow

```text
DNA sample
    |
    v
Library preparation
    |
    v
Template amplification
    |
    v
Loading onto semiconductor chip
    |
    v
Nucleotide incorporation
    |
    v
Hydrogen ion release
    |
    v
pH change detection
    |
    v
Base calling
    |
    v
Sequencing reads
```

### 6.3 Advantages

- Does not require fluorescent imaging.
- Can provide relatively rapid sequencing workflows.
- Useful for targeted sequencing applications.
- Semiconductor-based detection can simplify the signal-detection process.

### 6.4 Limitations

- Homopolymer regions can be difficult to resolve accurately.
- Performance depends on the instrument and chemistry.
- Its use is more application- and platform-dependent than the major Illumina and long-read workflows discussed above.

### What are homopolymers?

A homopolymer is a sequence containing repeated copies of the same nucleotide.

Example:

```text
AAAAAA
```

Detecting the exact number of repeated bases can be challenging for technologies that estimate signal intensity based on the number of identical nucleotides incorporated together.

---

## 7. Short-read vs long-read sequencing

One of the most important differences between sequencing technologies is read length.

### 7.1 Short-read sequencing

Short-read sequencing produces relatively short DNA sequences.

Illumina is a major example.

Typical applications include:

- Bulk RNA-seq.
- Whole-genome resequencing.
- Whole-exome sequencing.
- Targeted sequencing.
- Single-cell gene expression analysis.

**Advantages:**

- High throughput.
- High per-base accuracy.
- Established analytical workflows.
- Suitable for large-scale expression studies.

**Limitations:**

- Difficulties resolving repetitive regions.
- Limited ability to span large structural variants.
- Transcript isoform reconstruction can be challenging.

### 7.2 Long-read sequencing

Long-read sequencing produces much longer DNA or RNA reads.

PacBio and Oxford Nanopore are major examples.

Typical applications include:

- De novo genome assembly.
- Structural variant detection.
- Haplotype phasing.
- Repetitive region analysis.
- Full-length transcript sequencing.
- Isoform identification.

**Advantages:**

- Can span large genomic regions.
- Helps resolve repetitive sequences.
- Provides long-range information.
- Useful for identifying complex structural variants.
- Can support full-length transcript analysis.

**Limitations:**

- Different platforms have different accuracy and throughput characteristics.
- High-quality input material may be important.
- Some workflows require specialised analysis software.
- Costs and data processing requirements depend on the platform.

### Comparison

| Feature | Short-read sequencing | Long-read sequencing |
|---|---|---|
| Examples | Illumina | PacBio, Oxford Nanopore |
| Read length | Relatively short | Relatively long |
| Throughput | Often very high | Platform-dependent |
| Repetitive regions | More difficult to resolve | Often easier to resolve |
| Structural variants | Can be challenging | Often better suited |
| Transcript isoforms | May require computational reconstruction | Can support full-length transcript sequencing |
| Genome assembly | Useful, but may leave gaps | Particularly useful for complex assemblies |

**Important:** Short-read and long-read technologies can complement each other. Some research projects use both to combine high-accuracy short reads with long-range genomic information.

---

## 8. Comparison of major sequencing platforms

| Feature | Illumina | PacBio HiFi | Oxford Nanopore | Ion Torrent |
|---|---|---|---|---|
| Sequencing generation | Second | Third | Third | Second |
| Main principle | Sequencing by synthesis | SMRT sequencing | Nanopore sensing | Semiconductor detection |
| Signal detected | Fluorescence | Fluorescence | Ionic current | pH change |
| Read type | Short reads | Long HiFi reads | Long or ultra-long reads | Short reads |
| Amplification | Cluster amplification | Single-molecule sequencing; no cluster amplification | Single-molecule sequencing; no cluster amplification | Template amplification in common workflows |
| Main strength | High-throughput short reads | Accurate long reads | Very long reads and real-time sequencing | Semiconductor-based sequencing |
| Example applications | RNA-seq, WGS, WES | Genome assembly, isoform analysis | Genome assembly, direct RNA sequencing | Targeted sequencing |

**Note:** The table describes broad technology characteristics. Actual performance depends on the specific instrument, chemistry, library preparation and analysis pipeline.

---

## 9. Choosing the right sequencing platform

The appropriate platform depends on the research question.

### Example 1: Differential gene expression

**Research question:** Which genes are differentially expressed between control and treated cells?

A common choice is Illumina bulk RNA-seq.

Why?

- Generates large numbers of short reads.
- Supports gene-level expression quantification.
- Has established workflows using tools such as STAR, Salmon and DESeq2.

### Example 2: Full-length transcript analysis

**Research question:** Which transcript isoforms are expressed in a cell population?

PacBio Iso-Seq or Oxford Nanopore long-read RNA sequencing may be useful.

Why?

- Long reads can span entire transcripts or substantial portions of them.
- They can provide direct evidence of exon combinations.
- They can help identify transcript isoforms.

### Example 3: Genome assembly

**Research question:** Can we reconstruct the genome of an organism?

PacBio HiFi or Oxford Nanopore long reads may be useful.

Why?

- Long reads can span repetitive genomic regions.
- They provide long-range sequence information.
- They can improve assembly continuity.

### Example 4: Structural variant detection

**Research question:** Are there large insertions, deletions or rearrangements in the genome?

Long-read sequencing can be particularly useful because individual reads may span the affected genomic regions.

### Example 5: Rapid pathogen identification

**Research question:** Can a pathogen be identified while sequencing is still in progress?

Oxford Nanopore can be useful because it supports real-time sequencing and analysis.

### Summary

| Research question | Potentially suitable platform |
|---|---|
| Bulk gene expression | Illumina |
| Whole-exome sequencing | Illumina |
| High-throughput genome resequencing | Illumina |
| Accurate long-read genome assembly | PacBio HiFi |
| Ultra-long genomic reads | Oxford Nanopore |
| Full-length transcript sequencing | PacBio or Oxford Nanopore |
| Real-time sequencing | Oxford Nanopore |
| Selected targeted sequencing applications | Illumina or Ion Torrent |

These are examples rather than strict rules. Platform selection should also consider the experimental design, sample quality, required coverage, budget and available analytical tools.

---

## 10. Combining short-read and long-read sequencing

Some projects benefit from combining multiple sequencing technologies.

For example, a genome assembly project may use:

- PacBio HiFi reads for accurate long-range sequence information.
- Illumina reads for additional short-read data and complementary validation.

Another example is transcriptomics:

- Illumina RNA-seq can quantify gene expression across many samples.
- Long-read RNA sequencing can provide additional information about transcript structure and isoforms.

Combining technologies can provide a more complete picture than relying on one type of sequencing data alone.

However, the decision should be based on the biological question and whether the additional data will improve the analysis.

---

## 11. Common mistakes and misunderstandings

### Mistake 1: Assuming all sequencing technologies use fluorescence

Illumina and PacBio detect fluorescent signals.

Oxford Nanopore detects changes in ionic current.

Ion Torrent detects changes associated with hydrogen ion release.

### Mistake 2: Assuming long reads are always more accurate

Read length and accuracy are different properties.

PacBio HiFi combines long reads with high consensus accuracy.

Oxford Nanopore can generate very long reads, but accuracy depends on the chemistry, basecaller and sequencing conditions.

### Mistake 3: Confusing sequencing platform with sequencing application

A platform is the technology or instrument used to generate sequence data.

An application is the biological purpose of the experiment.

For example:

- Illumina = sequencing platform.
- Bulk RNA-seq = sequencing application.

### Mistake 4: Assuming all platforms generate identical output files

The final output formats and intermediate files depend on the platform and its software.

FASTQ is common, but some instruments also produce platform-specific raw signal or run files.

### Mistake 5: Selecting a platform based only on read length

Platform selection also depends on:

- Accuracy.
- Throughput.
- Sequencing depth.
- Sample quality.
- Library preparation.
- Cost.
- Bioinformatics requirements.
- Biological research question.

### Mistake 6: Assuming long-read sequencing replaces short-read sequencing

Both technologies have important applications.

They can be complementary rather than interchangeable.

---

## 12. Best practices

- Define the biological research question before selecting a sequencing platform.
- Understand the basic principle of the selected sequencing technology.
- Consider the required read length and sequencing depth.
- Check the quality and quantity of starting material.
- Understand the library preparation protocol.
- Record the sequencing instrument and chemistry.
- Check whether the experiment generated single-end or paired-end reads.
- Understand the limitations of the chosen technology.
- Select bioinformatics tools appropriate for the sequencing platform.
- Keep raw sequencing data and metadata organised.

---

## 13. Key takeaways

- Illumina uses sequencing by synthesis and fluorescently labelled reversible terminator nucleotides.
- PacBio uses Single Molecule Real-Time sequencing.
- PacBio HiFi reads are generated using repeated observations of circular DNA templates to produce accurate consensus sequences.
- Oxford Nanopore detects changes in ionic current as nucleic acid molecules pass through nanopores.
- Ion Torrent detects pH changes associated with nucleotide incorporation.
- Illumina is widely used for high-throughput short-read sequencing.
- PacBio and Oxford Nanopore support long-read sequencing.
- Long reads can help resolve repetitive regions, structural variants and transcript isoforms.
- Short-read and long-read technologies can be combined.
- The best platform depends on the biological question and experimental requirements.

---

## 14. Useful resources

### Illumina

- Sequencing technology: https://www.illumina.com/science/technology/next-generation-sequencing/sequencing-technology.html
- Introduction to Illumina sequencing: https://www.illumina.com/science/technology/next-generation-sequencing.html

### PacBio

- PacBio sequencing: https://www.pacb.com/
- Sequencing technology and HiFi resources: https://www.pacb.com/sequencing-101/

### Oxford Nanopore Technologies

- Oxford Nanopore: https://nanoporetech.com/
- Technology overview: https://nanoporetech.com/platform/technology

### General sequencing resources

- National Human Genome Research Institute: https://www.genome.gov/
- NCBI Bookshelf: https://www.ncbi.nlm.nih.gov/books/
- Genomics Aotearoa sequencing preparation guide: https://genomicsaotearoa.github.io/genomic-data-carpentry-nz/preparing-for-sequencing.html

---

**End of Chapter 02**
