
# 05. Sequencing Quality Control and Quality Assessment

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why sequencing quality control is necessary.
- Understand the purpose and functionality of FastQC.
- Run FastQC on raw FASTQ files using Ubuntu.
- Generate and interpret FastQC HTML reports.
- Understand the major FastQC quality-control modules.
- Interpret PASS, WARN and FAIL results.
- Identify low-quality bases, adapter contamination and unusual sequence composition.
- Understand the limitations of sequence duplication and overrepresented sequence analysis.
- Compare quality-control reports from different samples.
- Decide whether further preprocessing may be required.
- Understand the difference between FastQC and read-trimming tools.

---

## 2. What is sequencing quality control?

Sequencing quality control (QC) is the process of assessing the quality and reliability of sequencing data before downstream analysis.

Sequencing experiments can generate millions of reads. However, not every read is necessarily of equal quality.

Some reads may contain:

- Low-quality nucleotide calls.
- Adapter contamination.
- Unusually high or low GC content.
- Too many unidentified bases.
- Abnormal sequence composition.
- Duplicated or overrepresented sequences.

These problems can affect subsequent analysis, including:

- Read alignment.
- Gene expression quantification.
- Variant calling.
- Transcript identification.
- Differential gene expression analysis.

Quality control helps identify potential problems before proceeding with further analysis.

### 2.1 Where does quality control fit into an NGS workflow?

```text
Biological sample
       |
       v
Library preparation
       |
       v
Sequencing
       |
       v
Raw FASTQ files
       |
       v
Quality control (FastQC)
       |
       v
Interpret QC reports
       |
       v
Read trimming and filtering (if required)
       |
       v
Post-trimming quality control
       |
       v
Downstream analysis
```

**Important:**

Quality control should be performed before and, where appropriate, after read preprocessing.

The first assessment identifies potential problems in raw reads. The second assessment checks whether preprocessing improved the relevant quality characteristics.

---

## 3. Introduction to FastQC

FastQC is a quality-control tool developed by Babraham Bioinformatics.

It is designed to assess high-throughput sequencing data and generate reports that help identify potential quality problems.

### 3.1 What does FastQC do?

FastQC examines sequencing files and performs a series of quality checks.

It generates:

- Summary statistics.
- Quality-control graphs.
- Tables describing sequencing characteristics.
- PASS, WARN and FAIL indicators.
- An HTML report.
- A ZIP archive containing the underlying report data.

### 3.2 What input formats does FastQC support?

FastQC can analyse:

- FASTQ files.
- Gzip-compressed FASTQ files.
- SAM files.
- BAM files.

For a typical raw RNA-seq workflow, the input will be FASTQ or compressed FASTQ files.

### 3.3 Does FastQC modify sequencing data?

No.

FastQC is an assessment tool. It reads the sequencing data and generates a report.

It does not:

- Remove low-quality bases.
- Remove adapter sequences.
- Filter sequencing reads.
- Change the original FASTQ file.

A separate preprocessing tool is required to trim or filter reads.

### 3.4 FastQC output

For an input file such as:

```text
SampleA_R1.fastq.gz
```

FastQC typically generates:

```text
SampleA_R1_fastqc.html
SampleA_R1_fastqc.zip
```

**HTML report:**

Contains interactive graphs, tables and quality-control summaries.

**ZIP archive:**

Contains the report data and images used to generate the report.

---

## 4. Checking FastQC installation in Ubuntu

Before running FastQC, confirm that it is installed.

### Step 1: Open Ubuntu

Open your Ubuntu terminal through Windows Subsystem for Linux (WSL).

### Step 2: Check the FastQC location

```bash
which fastqc
```

This command identifies the location of the FastQC executable.

Example output:

```text
/usr/bin/fastqc
```

### Step 3: Check the installed version

```bash
fastqc --version
```

Example output:

```text
FastQC v0.12.1
```

The version number may differ depending on your installation.

### Step 4: Display available options

```bash
fastqc --help
```

This displays the command-line options supported by FastQC.

**Important:**

If Ubuntu cannot find the `fastqc` command, check whether FastQC is installed and whether its executable is available in your system PATH.

---

## 5. Preparing the input files

FastQC requires sequencing data as input.

For example:

```text
SampleA_R1.fastq.gz
SampleA_R2.fastq.gz
```

These files represent paired-end sequencing reads.

Before starting, identify:

- The location of the FASTQ files.
- The sample identifiers.
- Whether the data are single-end or paired-end.
- Whether the files are compressed.
- Whether corresponding R1 and R2 files are available.

### 5.1 Organising the analysis directory

A simple directory structure is:

```text
NGS_Quality_Control/
│
├── raw_data/
│   ├── SampleA_R1.fastq.gz
│   ├── SampleA_R2.fastq.gz
│   ├── SampleB_R1.fastq.gz
│   └── SampleB_R2.fastq.gz
│
├── fastqc_raw/
│
└── reports/
```

Where:

- `raw_data/` contains original sequencing files.
- `fastqc_raw/` contains FastQC outputs.
- `reports/` can store summary reports and documentation.

Keeping input files separate from analysis outputs helps maintain an organised workflow.

### 5.2 Navigate to the analysis directory

Use:

```bash
cd ~/NGS_Quality_Control
```

Replace the path with the actual location of your project.

### 5.3 Check the input files

```bash
ls -lh raw_data/
```

The `-lh` options display file sizes in a human-readable format.

---

## 6. Running FastQC from the command line

FastQC can be run through its graphical interface or from the command line.

The command-line approach is useful when analysing multiple samples or automating workflows.

### 6.1 Analyse one FASTQ file

```bash
fastqc raw_data/SampleA_R1.fastq.gz
```

This analyses the specified FASTQ file.

FastQC creates its output files in the current working directory unless another output directory is specified.

### 6.2 Specify an output directory

It is better to keep FastQC reports in a dedicated folder.

First, create the output directory:

```bash
mkdir -p fastqc_raw
```

Then run:

```bash
fastqc raw_data/SampleA_R1.fastq.gz \
-o fastqc_raw/
```

Explanation:

- `fastqc` runs the software.
- `raw_data/SampleA_R1.fastq.gz` specifies the input file.
- `-o` specifies the output directory.
- `fastqc_raw/` stores the generated reports.

### 6.3 Analyse multiple FASTQ files

You can provide several input files in one command.

```bash
fastqc raw_data/*.fastq.gz \
-o fastqc_raw/
```

The wildcard `*` represents all files ending in `.fastq.gz` inside `raw_data/`.

FastQC analyses each file separately.

### 6.4 Analyse paired-end sequencing data

For paired-end data:

```bash
fastqc raw_data/SampleA_R1.fastq.gz \
raw_data/SampleA_R2.fastq.gz \
-o fastqc_raw/
```

FastQC generates a separate report for each file.

Therefore, you will receive:

```text
SampleA_R1_fastqc.html
SampleA_R1_fastqc.zip

SampleA_R2_fastqc.html
SampleA_R2_fastqc.zip
```

**Important:**

FastQC does not compare R1 and R2 as a paired dataset. It evaluates each file independently.

You must compare their reports when interpreting paired-end sequencing quality.

### 6.5 Check the generated output

```bash
ls -lh fastqc_raw/
```

Confirm that the HTML and ZIP reports have been generated.

---

## 7. Understanding the FastQC report

The FastQC report is organised into different quality-control modules.

Each module evaluates a particular characteristic of the sequencing data.

The report provides three main status indicators:

| Status | Meaning |
|---|---|
| PASS | The module did not identify a problem according to its criteria |
| WARN | The module identified a potential concern |
| FAIL | The module identified a result outside its predefined criteria |

### 7.1 Understanding the status indicators

**PASS:**

The data meet the criteria used by that particular module.

**WARN:**

The result requires further investigation.

**FAIL:**

The result falls outside the module's predefined thresholds.

**Important:**

A FAIL result does not automatically mean that the entire sequencing dataset is unusable.

Similarly, a PASS result does not guarantee that the data are biologically suitable for every downstream analysis.

FastQC uses predefined statistical rules. These rules do not always account for the biological characteristics of every library type.

For example:

- RNA-seq libraries can show biased nucleotide composition at the beginning of reads.
- Highly expressed transcripts can produce high sequence duplication.
- Short library inserts can produce adapter read-through.

Always interpret FastQC results in the context of the experiment.

---

## 8. FastQC quality-control modules

FastQC reports contain several analysis modules.

The following sections explain what each module measures and how to interpret its results.

### 8.1 Basic Statistics

**Purpose:**

Provides an overview of the sequencing file.

Common measurements include:

| Metric | Description |
|---|---|
| Filename | Name of the input file |
| File type | Identified sequencing file format |
| Encoding | Quality-score encoding information |
| Total sequences | Number of reads |
| Total bases | Total number of nucleotide bases |
| Sequences flagged as poor quality | Number of reads flagged by the input format's quality filter, when available |
| Sequence length | Read length or read-length range |
| %GC | Overall percentage of guanine and cytosine bases |

**Why is this important?**

Basic statistics help confirm that the correct files were analysed.

For example:

- Does the sample name match the expected sample?
- Is the read length consistent with the sequencing experiment?
- Is the number of reads reasonable?
- Does the GC percentage appear plausible for the sample?

**Interpretation:**

Basic Statistics is mainly descriptive. It does not independently establish that the sequencing data are of good quality.

### 8.2 Per Base Sequence Quality

**Purpose:**

Measures the quality scores of bases at each position across all sequencing reads.

This is one of the most important FastQC modules.

**What does it show?**

The graph displays the distribution of Phred quality scores across read positions.

- X-axis: Position of the nucleotide in the read.
- Y-axis: Phred quality score.

The graph is displayed as a box-and-whisker plot for each position or position group.

**How to interpret the graph:**

| Graph feature | Meaning |
|---|---|
| Blue background | High-quality region |
| Orange background | Moderate-quality region |
| Red background | Low-quality region |
| Red line inside box | Median quality score |
| Yellow box | Interquartile range |
| Whiskers | Distribution of quality scores |
| Blue line | Mean quality score |

**What should you look for?**

Ideally, quality scores should remain high across the read.

A common pattern in sequencing data is a decline in quality towards the end of reads.

For example:

```text
Read position:

1 --------------------------------> 150

Quality:

High ---------------------------> Lower
```

A decline towards the 3' end may indicate that the final bases require trimming or further investigation.

**Interpretation:**

- High and stable quality: generally favourable.
- Gradual decline towards the end: possible read-end quality deterioration.
- Sharp decline: possible sequencing or library-related issue.
- Broad distribution: substantial variation in quality between reads.

**Important:**

Do not automatically remove the first or last bases based only on the appearance of one graph. Consider the library type, sequencing technology and downstream analysis requirements.

### 8.3 Per Sequence Quality Scores

**Purpose:**

Examines the distribution of average quality scores across complete sequencing reads.

Unlike Per Base Sequence Quality, this module considers the average quality of each read.

**What does it show?**

- X-axis: Mean quality score per read.
- Y-axis: Number of reads with that average quality score.

**Interpretation:**

A good-quality dataset often shows a distribution concentrated at relatively high quality scores.

Potential concerns include:

- A broad distribution extending towards low scores.
- A second peak at low quality.
- A substantial number of reads with low average quality.

These patterns may indicate that a subset of reads has poor overall quality.

**Important distinction:**

Per Base Sequence Quality examines quality at individual read positions.

Per Sequence Quality Scores examines the average quality of complete reads.

### 8.4 Per Base Sequence Content

**Purpose:**

Measures the proportion of A, T, G and C bases at each position across all reads.

**What does it show?**

The graph contains four lines:

- A percentage.
- T percentage.
- G percentage.
- C percentage.

**Expected pattern:**

For a sufficiently random genomic library, base proportions should generally remain relatively stable across positions.

However, some library preparation methods introduce sequence-composition bias.

**Why can the graph show unusual patterns?**

Possible causes include:

- Random hexamer priming bias in RNA-seq.
- PCR amplification bias.
- Primer sequences in amplicon libraries.
- Targeted sequencing design.
- Library preparation characteristics.

For example, RNA-seq libraries prepared using random hexamer priming may show nucleotide bias near the beginning of reads.

This does not automatically indicate poor sequencing quality.

**Interpretation:**

Investigate the result in the context of the library preparation method.

Do not trim the first few bases simply to make the graph look more balanced.

### 8.5 Per Sequence GC Content

**Purpose:**

Examines the GC-content distribution across individual sequencing reads.

GC content refers to the proportion of guanine and cytosine bases in a sequence.

\[
GC\%=\frac{G+C}{A+T+G+C}\times100
\]

**What does it show?**

The graph compares:

- Observed GC-content distribution.
- Theoretical distribution expected under the module's model.

**Interpretation:**

A distribution that broadly resembles the expected pattern may be reassuring.

Unusual patterns may indicate:

- Contamination.
- Mixed biological material.
- Unusual library composition.
- Amplification bias.
- Organism-specific or transcript-specific composition.

**Important:**

The expected GC distribution depends on the biological material and library type.

RNA-seq, targeted sequencing and metagenomic datasets may naturally differ from the assumptions used by FastQC.

A failed result should therefore be investigated rather than automatically treated as contamination.

### 8.6 Per Base N Content

**Purpose:**

Measures the percentage of unidentified bases at each position in sequencing reads.

An unidentified base is represented by `N`.

**What does it show?**

The graph displays the percentage of N bases at each read position.

**Expected pattern:**

Ideally, N content should remain close to zero.

**Potential problems:**

A noticeable increase in N content may indicate:

- Base-calling uncertainty.
- Sequencing instrument problems.
- Poor signal intensity.
- Difficult sequencing cycles.

**Interpretation:**

A substantial increase in N content at specific positions requires investigation.

### 8.7 Sequence Length Distribution

**Purpose:**

Shows the distribution of sequencing read lengths.

**What does it show?**

- X-axis: Read length.
- Y-axis: Number of reads with that length.

**Expected pattern:**

For fixed-length sequencing, most reads should have the expected length.

For example, a 150-base sequencing experiment may show most reads around 150 bases.

**Why can read lengths vary?**

Possible causes include:

- Read trimming.
- Variable-length library inserts.
- Different sequencing protocols.
- Adapter removal.
- Quality filtering.

**Interpretation:**

A wide distribution is not necessarily a problem.

The expected pattern depends on the library type and preprocessing stage.

### 8.8 Sequence Duplication Levels

**Purpose:**

Examines how frequently identical sequences occur in the dataset.

High duplication can sometimes indicate reduced library complexity.

**Possible causes of duplication:**

- PCR amplification.
- Low library diversity.
- Highly abundant transcripts.
- High sequencing depth.
- Targeted sequencing.

**Important biological distinction:**

In RNA-seq, highly expressed genes can naturally produce many identical reads.

Therefore, high duplication does not automatically mean that the library is poor quality.

In DNA sequencing, duplication may be more concerning depending on the experimental design and sequencing application.

**Interpretation:**

Investigate duplication together with:

- Library preparation information.
- Sequencing depth.
- Overrepresented sequences.
- The biological purpose of the experiment.

FastQC's duplication module is an estimate, not a complete measurement of PCR duplication.

### 8.9 Overrepresented Sequences

**Purpose:**

Identifies sequences that occur more frequently than expected in the sequencing dataset.

FastQC reports sequences that exceed its overrepresentation criteria.

**Possible sources include:**

- Adapter sequences.
- Primer sequences.
- Ribosomal RNA.
- Highly expressed transcripts.
- Contaminating sequences.
- Other library-specific sequences.

**Example:**

If an adapter sequence appears repeatedly in the dataset, this may indicate adapter contamination.

If a highly expressed transcript is present at a high level in an RNA-seq library, it may also appear as an overrepresented sequence.

**Interpretation:**

Investigate the reported sequence and its possible biological or technical origin.

Do not assume that every overrepresented sequence is contamination.

### 8.10 Adapter Content

**Purpose:**

Identifies the presence of known sequencing adapter sequences within reads.

Adapter contamination can occur when the sequencing read extends beyond the biological insert and enters the adapter sequence.

This is known as adapter read-through.

**Why does this happen?**

Consider a library fragment with an insert shorter than the sequencing read length.

```text
Library fragment:

[ Biological insert ][ Adapter ]

Sequencing read:

[ Biological insert ][ Adapter sequence ]
```

The sequencer reads the biological insert first and then continues into the adapter.

**What does the graph show?**

The graph displays the proportion of reads containing known adapter sequences at different positions.

**Interpretation:**

- No detectable adapter content: generally favourable.
- Increasing adapter content towards the read end: possible adapter read-through.
- High adapter content: may require adapter trimming.

**Important:**

Adapter contamination should be interpreted alongside the library preparation protocol and read length.

### 8.11 Per Tile Sequence Quality

**Purpose:**

Examines whether sequencing quality varies across different regions of the sequencing flow cell.

A tile is a spatial region of the flow cell used during sequencing imaging.

**What does it show?**

The module displays quality variation across flow-cell tiles.

**Potential causes of unusual patterns:**

- Local imaging problems.
- Flow-cell irregularities.
- Instrument-related issues.
- Spatial variation in sequencing performance.

**Interpretation:**

A warning may indicate that particular regions of the flow cell generated lower-quality reads.

This module may not appear for every sequencing dataset because the required tile information must be present in the read identifiers.

### 8.12 Kmer Content

**Purpose:**

Examines whether short nucleotide sequences, called k-mers, occur more frequently at particular positions than expected.

A k-mer is a short sequence of length k.

For example, a 4-mer is:

```text
ATGC
```

**Why is this useful?**

Unusual k-mer patterns may indicate:

- Adapter contamination.
- Sequence composition bias.
- Primer contamination.
- Other technical or biological sequence patterns.

**Interpretation:**

This module can be difficult to interpret because biological sequence composition may naturally produce biased k-mers.

Investigate the reported sequences rather than assuming that every biased k-mer represents contamination.

---

## 9. Summary of FastQC modules

| Module | What it evaluates |
|---|---|
| Basic Statistics | General sequencing file information |
| Per Base Sequence Quality | Quality at each read position |
| Per Sequence Quality Scores | Average quality across reads |
| Per Base Sequence Content | A, T, G and C proportions by position |
| Per Sequence GC Content | GC distribution across reads |
| Per Base N Content | Unidentified bases by position |
| Sequence Length Distribution | Distribution of read lengths |
| Sequence Duplication Levels | Frequency of identical sequences |
| Overrepresented Sequences | Unusually abundant sequences |
| Adapter Content | Presence of known adapter sequences |
| Per Tile Sequence Quality | Spatial quality variation across flow-cell tiles |
| Kmer Content | Unusual short-sequence composition patterns |

**Remember:**

Not every warning or failure requires trimming.

The correct response depends on the biological experiment and the source of the observed pattern.

---

## 10. Understanding common FastQC problems

The following examples illustrate how to interpret common quality-control findings.

### Problem 1: Quality decreases towards the end of reads

**Possible cause:**

Sequencing quality deterioration towards the 3' end.

**What to investigate:**

- Per Base Sequence Quality.
- Per Sequence Quality Scores.
- Sequencing platform and read length.

**Possible action:**

Consider quality trimming if the decline is substantial and relevant to the downstream analysis.

### Problem 2: Adapter content is detected

**Possible cause:**

Sequencing has extended into adapter sequences.

**What to investigate:**

- Adapter Content.
- Overrepresented Sequences.
- Library preparation protocol.

**Possible action:**

Use an appropriate adapter-trimming tool.

### Problem 3: High sequence duplication

**Possible causes:**

- PCR amplification.
- Low library complexity.
- Highly expressed transcripts.
- High sequencing depth.

**What to investigate:**

- Library preparation method.
- Sequencing depth.
- Overrepresented Sequences.
- Biological application.

**Possible action:**

Do not automatically remove duplicate reads. Determine whether duplication is expected for the experiment.

### Problem 4: Unusual GC-content distribution

**Possible causes:**

- Contamination.
- Mixed sample material.
- Library preparation bias.
- Biological sequence composition.

**What to investigate:**

- Per Sequence GC Content.
- Sample identity.
- Organism and tissue.
- Library type.

**Possible action:**

Investigate the biological and technical context before deciding whether additional filtering is needed.

### Problem 5: High N content

**Possible cause:**

Uncertain base calling during sequencing.

**What to investigate:**

- Per Base N Content.
- Per Base Sequence Quality.
- Sequencing run metrics.

**Possible action:**

Assess the extent of the problem and whether affected reads or bases require filtering.

---

## 11. FastQC does not equal trimming

FastQC and read-trimming tools perform different functions.

| Feature | FastQC | Trimming tool |
|---|---|---|
| Main purpose | Quality assessment | Read preprocessing |
| Reads FASTQ files | Yes | Yes |
| Identifies quality issues | Yes | Often |
| Removes adapter sequences | No | Yes, when configured |
| Removes low-quality bases | No | Yes, when configured |
| Changes original reads | No | Produces processed reads |
| Generates QC report | Yes | Depends on the tool |

Examples of preprocessing tools include:

- Cutadapt.
- Trimmomatic.
- fastp.

**Important workflow:**

```text
Raw FASTQ
    |
    v
FastQC
    |
    v
Interpret quality report
    |
    v
Choose preprocessing strategy
    |
    v
Trimming and filtering
    |
    v
Processed FASTQ
    |
    v
FastQC again
    |
    v
Compare quality reports
```

Trimming should be guided by the actual sequencing problems and the requirements of the downstream analysis.

---

## 12. Comparing raw and post-trimming quality

After preprocessing, run FastQC again on the processed FASTQ files.

The objective is to determine whether the relevant problems have improved.

For example:

| QC characteristic | Before trimming | After trimming |
|---|---|---|
| Adapter content | Detected | Reduced or absent |
| Read-end quality | Low-quality tail | Improved or shortened |
| Read length | Original length | May be shorter |
| Read count | Original count | May decrease |
| N content | Present | May change depending on filtering |

**Important:**

A processed dataset does not need to pass every FastQC module.

For example, sequence composition bias may remain because it is a property of the library preparation method rather than a problem that trimming can correct.

Also, read trimming cannot repair every sequencing problem.

---

## 13. Understanding FastQC output files

After running FastQC, inspect the output directory.

```bash
ls -lh fastqc_raw/
```

Example:

```text
SampleA_R1_fastqc.html
SampleA_R1_fastqc.zip
SampleA_R2_fastqc.html
SampleA_R2_fastqc.zip
```

### 13.1 Open the HTML report

If you are using Ubuntu through WSL and want to open the report in your Windows browser, you can use:

```bash
explorer.exe fastqc_raw/SampleA_R1_fastqc.html
```

This asks Windows to open the HTML file using its default application.

Alternatively, access the report through your WSL project directory using Windows File Explorer.

### 13.2 Inspect the ZIP archive

The ZIP archive contains the report data.

To inspect its contents:

```bash
unzip -l fastqc_raw/SampleA_R1_fastqc.zip
```

This lists the files stored in the archive.

You can also extract it:

```bash
unzip fastqc_raw/SampleA_R1_fastqc.zip \
-d fastqc_raw/SampleA_R1_extracted/
```

The extracted directory contains the underlying FastQC report information.

---

## 14. Analysing multiple samples

When working with RNA-seq experiments, a study may contain several biological samples and sequencing files.

For example:

```text
Control_1_R1.fastq.gz
Control_1_R2.fastq.gz

Control_2_R1.fastq.gz
Control_2_R2.fastq.gz

Treatment_1_R1.fastq.gz
Treatment_1_R2.fastq.gz

Treatment_2_R1.fastq.gz
Treatment_2_R2.fastq.gz
```

Running FastQC on all files allows you to inspect each sequencing file independently.

However, reviewing many individual reports can become time-consuming.

A useful complementary tool is **MultiQC**.

### 14.1 What is MultiQC?

MultiQC collects results from multiple bioinformatics quality-control reports and combines them into a single summary report.

For example, it can collect FastQC reports from several samples.

**FastQC:**

Analyses individual sequencing files.

**MultiQC:**

Summarises results from multiple analysis reports.

MultiQC is particularly useful when analysing large sequencing experiments.

A dedicated MultiQC workflow can be added when working with multiple samples.

---

## 15. Best practices for sequencing quality control

- Run FastQC on raw FASTQ files before preprocessing.
- Preserve the original sequencing files.
- Check both R1 and R2 reports for paired-end data.
- Review individual modules rather than relying only on the summary icons.
- Interpret warnings and failures according to the library type.
- Investigate adapter content before selecting an adapter-trimming strategy.
- Do not automatically remove duplicated reads.
- Do not assume that unusual GC content always indicates contamination.
- Avoid trimming bases simply to make every module pass.
- Run FastQC again after preprocessing when appropriate.
- Keep raw and processed quality-control reports separate.
- Record the software version and processing parameters.
- Use MultiQC when comparing many samples.

---

## 16. Common mistakes and troubleshooting

### Mistake 1: Treating every FAIL as unusable data

**Problem:**

Discarding a sequencing dataset because one FastQC module failed.

**Correction:**

Investigate the failed module and consider the biological and technical context.

### Mistake 2: Assuming FastQC removes adapters

**Problem:**

Expecting FastQC to modify FASTQ files.

**Correction:**

FastQC only evaluates the data. Use a trimming tool to remove adapter sequences.

### Mistake 3: Running FastQC on only R1

**Problem:**

Ignoring the corresponding R2 file in paired-end sequencing.

**Correction:**

Run FastQC on both files and compare their reports.

### Mistake 4: Confusing sequence duplication with PCR duplication

**Problem:**

Assuming all identical reads are PCR duplicates.

**Correction:**

FastQC estimates sequence duplication based on identical sequences. Highly expressed transcripts can naturally generate repeated reads.

### Mistake 5: Trimming all reads to improve every graph

**Problem:**

Removing bases without understanding why a module failed.

**Correction:**

Choose preprocessing parameters based on the observed problem and the requirements of the downstream analysis.

### Mistake 6: Forgetting to specify an output directory

**Problem:**

FastQC reports are generated in an unexpected location.

**Correction:**

Use the `-o` option to specify a dedicated output directory.

### Mistake 7: Assuming a PASS result guarantees good biological data

**Problem:**

Treating FastQC as a complete assessment of experimental quality.

**Correction:**

FastQC evaluates sequencing-read characteristics. It does not establish sample identity, biological validity, experimental reproducibility or correct study design.

---

## 17. Key takeaways

1. Quality control identifies potential problems in sequencing reads before downstream analysis.
2. FastQC is a widely used tool for assessing high-throughput sequencing data.
3. FastQC generates HTML reports and ZIP archives.
4. Each FastQC module evaluates a different sequencing characteristic.
5. Per Base Sequence Quality is important for identifying quality changes across read positions.
6. Adapter Content helps identify adapter contamination.
7. GC content and nucleotide composition must be interpreted according to the library type.
8. High duplication is not always a technical problem, particularly in RNA-seq.
9. FastQC does not modify or trim sequencing reads.
10. Trimming tools are used when preprocessing is required.
11. FastQC can be run again after preprocessing to assess the resulting data.
12. MultiQC can combine reports from multiple samples.
13. PASS, WARN and FAIL indicators should be interpreted in the context of the experiment.

---

## 18. Useful resources

- [FastQC Official Website](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [FastQC Documentation](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/)
- [FastQC Analysis Modules](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/3%20Analysis%20Modules/)
- [FastQC Example Reports](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [MultiQC Documentation](https://docs.seqera.io/multiqc/)
- [Cutadapt Documentation](https://cutadapt.readthedocs.io/)
- [Trimmomatic Documentation](http://www.usadellab.org/cms/?page=trimmomatic)

---

## 19. Next chapter

**Chapter 06: Read Trimming and Filtering**

In the next chapter, we will learn how to preprocess sequencing reads using tools such as Cutadapt and Trimmomatic.

We will cover adapter removal, quality trimming, read filtering, paired-end processing and post-trimming quality assessment.
