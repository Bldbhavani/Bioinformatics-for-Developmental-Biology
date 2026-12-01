
# 06. Read Trimming and Filtering

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why sequencing reads may require trimming and filtering.
- Distinguish between adapter trimming and quality trimming.
- Understand the difference between read trimming and read filtering.
- Identify adapter contamination in sequencing data.
- Understand the purpose of Cutadapt and Trimmomatic.
- Perform adapter trimming using Cutadapt.
- Perform quality trimming using Cutadapt.
- Process paired-end FASTQ files correctly.
- Understand minimum read-length filtering.
- Interpret trimming reports and statistics.
- Perform quality control after trimming.
- Organise raw and processed sequencing data.

---

## 2. What is read trimming?

Read trimming is a preprocessing step used to remove unwanted sequences or low-quality bases from sequencing reads.

Sequencing reads may contain unwanted information because of:

- Adapter contamination.
- Primer sequences.
- Low-quality bases.
- Technical sequences introduced during library preparation.
- Poly-A or poly-T sequences in particular library types.

These unwanted sequences can interfere with downstream analysis.

For example, adapter contamination can affect alignment because adapter sequences do not represent the original biological DNA or RNA insert.

### Why is trimming necessary?

Consider a DNA fragment that is shorter than the sequencing read length.

During sequencing, the instrument may read:

1. The biological DNA insert.
2. The adapter sequence attached to the insert.

The resulting FASTQ read may contain both biological and adapter sequences.

Trimming removes the unwanted adapter portion while retaining the biological sequence.

**Important:**

Trimming should be performed only when supported by the QC results and experimental design. Not every FASTQ dataset requires aggressive trimming.

---

## 3. Types of read preprocessing

Read preprocessing includes several different operations.

### 3.1 Adapter trimming

Adapter trimming removes artificial adapter sequences introduced during library preparation.

Adapters are required for sequencing but are generally not part of the biological sequence being analysed.

### 3.2 Quality trimming

Quality trimming removes low-quality bases from the ends of sequencing reads.

For example, sequencing quality may decrease towards the 3' end of a read.

Quality trimming can remove bases below a specified quality threshold.

### 3.3 Primer trimming

Primer trimming removes primer sequences used during amplification or targeted sequencing.

### 3.4 Length filtering

Length filtering removes reads that are shorter than a specified minimum length after trimming.

Very short reads may align poorly or map to multiple genomic locations.

### 3.5 Nucleotide filtering

Reads containing excessive numbers of unknown bases (`N`) may be removed.

The appropriate threshold depends on the sequencing experiment and downstream analysis.

### Summary

| Operation | Purpose |
|---|---|
| Adapter trimming | Remove adapter sequences |
| Quality trimming | Remove low-quality bases |
| Primer trimming | Remove primer sequences |
| Length filtering | Remove reads below a specified length |
| N filtering | Remove reads containing excessive unknown bases |

**Remember:**

Trimming modifies the sequence. Filtering determines whether a read should be retained or discarded.

---

## 4. Understanding adapter contamination

Adapters are short synthetic DNA sequences added during library preparation.

They allow DNA fragments to attach to the sequencing platform and participate in sequencing.

However, adapter sequences can appear in the final sequencing reads.

### Why does adapter contamination occur?

Consider a DNA insert that is 100 bp long.

The sequencing instrument is configured to generate 150 bp reads.

The instrument may sequence:

- 100 bp of biological insert.
- 50 bp of adapter sequence.

The resulting read contains unwanted adapter bases.

### Illustration

```text
Original DNA fragment:

[ Adapter ] [ Biological insert ] [ Adapter ]
                  |
                  v
             Sequencing


Sequencing read:

[ Biological insert ][ Adapter sequence ]
          |                   |
          v                   v
    Retain sequence      Remove sequence
```

### Why should adapters be removed?

Adapter contamination may:

- Reduce alignment accuracy.
- Produce misleading sequence matches.
- Affect read mapping.
- Interfere with downstream quantification.
- Affect some variant and transcript analyses.

**Important:**

The correct adapter sequence depends on the library preparation kit and sequencing protocol.

Do not use an arbitrary adapter sequence without checking the experimental documentation.

---

## 5. Understanding quality trimming

Sequencing instruments assign a Phred quality score to every base.

A lower score indicates a higher estimated probability of an incorrect base call.

For example:

| Phred score | Probability of error |
|---|---:|
| Q10 | 10% |
| Q20 | 1% |
| Q30 | 0.1% |
| Q40 | 0.01% |

Quality trimming removes bases from read ends when their quality falls below a specified threshold.

### Example

Consider a read with the following quality scores:

```text
Q38 Q37 Q36 Q35 Q34 Q32 Q28 Q20 Q15 Q10
```

If the quality decreases towards the end, the final bases may be trimmed depending on the selected algorithm and threshold.

### Important considerations

- Quality trimming does not guarantee that every remaining base is correct.
- A threshold should be selected according to the experiment.
- Excessive trimming can remove useful biological sequence.
- Very short reads may become unsuitable for downstream analysis.

**Best practice:**

Use the FastQC report to identify whether quality trimming is necessary instead of selecting a threshold without examining the data.

---

## 6. Read trimming tools

Several tools are available for sequencing read preprocessing.

### 6.1 Cutadapt

Cutadapt is a widely used tool for removing adapters, primers and other unwanted sequences from sequencing reads.

It also supports:

- Quality trimming.
- Length filtering.
- Single-end processing.
- Paired-end processing.
- Poly-A trimming.
- Demultiplexing.

It accepts FASTQ files, including gzip-compressed FASTQ files.

### 6.2 Trimmomatic

Trimmomatic is another tool used for preprocessing Illumina sequencing reads.

It supports:

- Adapter removal.
- Quality trimming.
- Sliding-window trimming.
- Minimum-length filtering.
- Single-end processing.
- Paired-end processing.

### 6.3 Comparison

| Feature | Cutadapt | Trimmomatic |
|---|---|---|
| Adapter removal | Yes | Yes |
| Quality trimming | Yes | Yes |
| Length filtering | Yes | Yes |
| Paired-end processing | Yes | Yes |
| Single-end processing | Yes | Yes |
| Sliding-window trimming | Not its standard quality-trimming approach | Yes |
| Common application | Adapter and primer removal, read filtering | Illumina read preprocessing |

Both tools are suitable for common sequencing preprocessing workflows.

The choice depends on the experimental requirements and analysis pipeline.

---

## 7. Installing Cutadapt

Cutadapt is a Python-based bioinformatics tool.

A recommended installation method is to use a separate Conda environment.

### Step 1: Check whether Conda is installed

```bash
conda --version
```

If Conda is not available, install Miniforge or another suitable Conda distribution before continuing.

### Step 2: Create an environment

```bash
conda create -n cutadapt_env -c conda-forge cutadapt
```

### Step 3: Activate the environment

```bash
conda activate cutadapt_env
```

### Step 4: Check the installation

```bash
cutadapt --version
```

### Step 5: Display the help information

```bash
cutadapt --help
```

This displays the available options and command syntax.

**Note:**

A dedicated environment helps prevent software dependency conflicts with other bioinformatics tools.

---

## 8. Understanding Cutadapt command structure

A basic Cutadapt command follows this structure:

```bash
cutadapt [options] -o output.fastq input.fastq
```

For adapter trimming:

```bash
cutadapt -a ADAPTER_SEQUENCE -o trimmed.fastq input.fastq
```

### Important options

| Option | Purpose |
|---|---|
| `-a` | Specify a 3' adapter for R1 or single-end reads |
| `-A` | Specify a 3' adapter for R2 |
| `-g` | Specify a 5' adapter for R1 or single-end reads |
| `-G` | Specify a 5' adapter for R2 |
| `-o` | Specify the output FASTQ file for R1 or single-end reads |
| `-p` | Specify the output FASTQ file for R2 |
| `-q` | Specify quality-trimming threshold for R1 or single-end reads |
| `-Q` | Specify quality-trimming threshold for R2 |
| `-m` | Specify minimum read length |
| `-j` | Specify number of processing cores |
| `--cores` | Alternative long form for specifying processing cores |
| `--report` | Choose report detail level |

The exact adapter options depend on the adapter location and library preparation protocol.

---

## 9. Adapter trimming using Cutadapt

### 9.1 Single-end adapter trimming

For single-end sequencing:

```bash
cutadapt \
  -a ADAPTER_SEQUENCE \
  -o SampleA_trimmed.fastq.gz \
  SampleA_R1.fastq.gz
```

Explanation:

- `-a` specifies the 3' adapter sequence.
- `-o` specifies the output file.
- The final argument specifies the input FASTQ file.

Replace `ADAPTER_SEQUENCE` with the actual adapter sequence used in the experiment.

### 9.2 Paired-end adapter trimming

For paired-end sequencing, two input files and two output files must be provided.

```bash
cutadapt \
  -a ADAPTER_R1 \
  -A ADAPTER_R2 \
  -o SampleA_R1_trimmed.fastq.gz \
  -p SampleA_R2_trimmed.fastq.gz \
  SampleA_R1.fastq.gz \
  SampleA_R2.fastq.gz
```

Explanation:

- `-a` specifies the adapter for R1.
- `-A` specifies the adapter for R2.
- `-o` specifies the trimmed R1 output.
- `-p` specifies the trimmed R2 output.
- The last two arguments are the input R1 and R2 files.

The adapter sequences for R1 and R2 must be selected according to the library protocol.

**Important:**

Process paired-end files together. This allows Cutadapt to check read pairing and keep paired outputs synchronised when reads are filtered.

### 9.3 Minimum overlap

Cutadapt searches for adapter matches using sequence alignment.

The `-O` option specifies the minimum adapter overlap required for a match.

Example:

```bash
cutadapt \
  -a ADAPTER_SEQUENCE \
  -O 5 \
  -o SampleA_trimmed.fastq.gz \
  SampleA_R1.fastq.gz
```

Here, at least five overlapping bases are required for an adapter match.

A very short overlap can increase the possibility of matching random sequences.

Choose this parameter according to the expected adapter contamination and experimental design.

---

## 10. Quality trimming using Cutadapt

Cutadapt can remove low-quality bases from read ends.

### 10.1 Basic quality trimming

```bash
cutadapt \
  -q 20 \
  -o SampleA_quality_trimmed.fastq.gz \
  SampleA_R1.fastq.gz
```

The `-q 20` option specifies a quality cutoff of Q20 at the 3' end.

### 10.2 Trimming both ends

Two quality cutoffs can be provided.

```bash
cutadapt \
  -q 15,20 \
  -o SampleA_quality_trimmed.fastq.gz \
  SampleA_R1.fastq.gz
```

Here:

- `15` is the 5' quality cutoff.
- `20` is the 3' quality cutoff.

### 10.3 Quality trimming paired-end data

```bash
cutadapt \
  -q 20 \
  -o SampleA_R1_trimmed.fastq.gz \
  -p SampleA_R2_trimmed.fastq.gz \
  SampleA_R1.fastq.gz \
  SampleA_R2.fastq.gz
```

The same quality cutoff is applied to both reads.

A different quality cutoff can be specified for R2 using `-Q`.

**Important:**

Quality trimming and adapter trimming are different operations, although Cutadapt can perform both in the same command.

---

## 11. Combining adapter trimming and quality trimming

In many workflows, both adapter removal and quality trimming are performed together.

### Example: Paired-end sequencing

```bash
cutadapt \
  -a ADAPTER_R1 \
  -A ADAPTER_R2 \
  -q 20 \
  -m 30 \
  -o SampleA_R1_trimmed.fastq.gz \
  -p SampleA_R2_trimmed.fastq.gz \
  SampleA_R1.fastq.gz \
  SampleA_R2.fastq.gz
```

This command performs three main operations:

1. Removes the specified adapter sequences.
2. Trims low-quality bases using a Q20 cutoff.
3. Discards read pairs that fail the minimum-length requirement.

### Understanding the options

| Option | Meaning |
|---|---|
| `-a` | Adapter sequence for R1 |
| `-A` | Adapter sequence for R2 |
| `-q 20` | Quality trimming at Q20 |
| `-m 30` | Minimum retained read length of 30 bases |
| `-o` | Output R1 file |
| `-p` | Output R2 file |

**Important:**

The Q20 and 30 bp values are illustrative parameters, not universal recommendations.

The appropriate settings depend on the library type, sequencing quality, read length and downstream analysis.

---

## 12. Understanding minimum-length filtering

After trimming, some reads may become very short.

Very short reads can:

- Align to multiple genomic locations.
- Map with low confidence.
- Provide insufficient sequence information.
- Be unsuitable for particular downstream tools.

The `-m` option in Cutadapt specifies the minimum retained read length.

Example:

```bash
cutadapt \
  -m 30 \
  -o SampleA_filtered.fastq.gz \
  SampleA_R1.fastq.gz
```

Reads shorter than 30 bases after processing are discarded.

### Paired-end filtering

For paired-end data, Cutadapt can apply length filtering while maintaining read-pair consistency.

If a read pair fails the minimum-length criteria, the pair is handled according to the selected pair-filtering behaviour.

This prevents one mate from being retained in the paired output without its corresponding mate.

**Important:**

Do not select a minimum length arbitrarily. The appropriate value depends on the sequencing experiment and the alignment or quantification method.

---

## 13. Understanding Cutadapt reports

After trimming, Cutadapt displays a summary report.

A simplified example:

```text
=== Summary ===

Total reads processed:        100000
Reads with adapters:           25000
Reads written (passing filters): 98000

Total basepairs processed:    15000000 bp
Total written (filtered):     14000000 bp
```

The actual report contains additional information about adapter matches and trimming results.

### Important metrics

| Metric | Meaning |
|---|---|
| Total reads processed | Number of input reads or read pairs processed |
| Reads with adapters | Number of reads containing detected adapter matches |
| Reads written | Number of reads retained after filtering |
| Total base pairs processed | Number of input bases |
| Total base pairs written | Number of bases retained |
| Adapter removal statistics | Information about detected and removed adapter sequences |

### How to interpret the report

A large number of reads with adapters may indicate substantial adapter contamination.

A large reduction in retained bases may indicate extensive trimming.

A high number of discarded reads may indicate that the minimum-length or other filtering criteria are too restrictive, or that the input data have substantial quality problems.

**Important:**

The amount of trimming should be interpreted together with the original FastQC report and the biological experiment.

A large reduction is not automatically evidence of a successful preprocessing workflow.

---

## 14. Understanding Trimmomatic

Trimmomatic is another tool commonly used for Illumina read preprocessing.

It supports several trimming operations that can be combined into one command.

### 14.1 Common Trimmomatic operations

| Operation | Purpose |
|---|---|
| `ILLUMINACLIP` | Removes adapter and other specified technical sequences |
| `LEADING` | Removes low-quality bases from the beginning of reads |
| `TRAILING` | Removes low-quality bases from the end of reads |
| `SLIDINGWINDOW` | Trims reads when average quality across a sliding window falls below a threshold |
| `CROP` | Retains only a specified number of bases from the beginning |
| `HEADCROP` | Removes a specified number of bases from the beginning |
| `MINLEN` | Discards reads shorter than a specified length |

### 14.2 Example Trimmomatic command

A simplified paired-end example:

```bash
trimmomatic PE \
  -threads 4 \
  SampleA_R1.fastq.gz \
  SampleA_R2.fastq.gz \
  SampleA_R1_paired.fastq.gz \
  SampleA_R1_unpaired.fastq.gz \
  SampleA_R2_paired.fastq.gz \
  SampleA_R2_unpaired.fastq.gz \
  ILLUMINACLIP:adapters.fa:2:30:10 \
  SLIDINGWINDOW:4:20 \
  MINLEN:30
```

### Explanation

- `PE` indicates paired-end processing.
- `-threads 4` uses four processing threads.
- The first two files are input R1 and R2.
- The next four files are paired and unpaired outputs.
- `ILLUMINACLIP` specifies adapter removal.
- `SLIDINGWINDOW:4:20` evaluates a four-base window and trims when its average quality falls below Q20.
- `MINLEN:30` removes reads shorter than 30 bases.

### Paired and unpaired outputs

Trimmomatic can produce:

- Paired R1 reads.
- Unpaired R1 reads.
- Paired R2 reads.
- Unpaired R2 reads.

Paired outputs contain reads that remain correctly paired.

Unpaired outputs contain surviving reads whose mate did not pass the processing criteria.

Some downstream tools can use unpaired reads, while others require paired-end input.

**Important:**

The adapter file and trimming parameters must be selected according to the library preparation protocol.

---

## 15. Raw and trimmed FASTQ directory organisation

Raw and processed data should be stored separately.

Example project structure:

```text
NGS_Project/
|
|-- raw_data/
|   |-- SampleA_R1.fastq.gz
|   |-- SampleA_R2.fastq.gz
|   |-- SampleB_R1.fastq.gz
|   |-- SampleB_R2.fastq.gz
|
|-- fastqc_raw/
|   |-- SampleA_R1_fastqc.html
|   |-- SampleA_R2_fastqc.html
|
|-- trimmed_data/
|   |-- SampleA_R1_trimmed.fastq.gz
|   |-- SampleA_R2_trimmed.fastq.gz
|   |-- SampleB_R1_trimmed.fastq.gz
|   |-- SampleB_R2_trimmed.fastq.gz
|
|-- fastqc_trimmed/
|
|-- multiqc_results/
|
|-- logs/
```

### Why is this structure useful?

- Original sequencing data remain unchanged.
- Trimmed files are easy to identify.
- QC reports can be compared before and after trimming.
- Logs preserve processing information.
- The workflow is easier to reproduce.

**Best practice:**

Never overwrite raw FASTQ files during preprocessing.

---

## 16. Post-trimming quality control

After trimming, FastQC should be run again on the processed FASTQ files.

This helps determine whether the preprocessing step achieved its intended purpose.

### Workflow

```text
Raw FASTQ files
       |
       v
Initial FastQC
       |
       v
Review QC reports
       |
       v
Adapter and quality trimming
       |
       v
Trimmed FASTQ files
       |
       v
Post-trimming FastQC
       |
       v
Compare reports
       |
       v
Downstream analysis
```

### 16.1 Run FastQC on trimmed files

```bash
mkdir -p fastqc_trimmed
```

```bash
fastqc trimmed_data/*.fastq.gz -t 4 -o fastqc_trimmed/
```

### 16.2 Generate MultiQC report

```bash
multiqc fastqc_trimmed/ -o multiqc_results/
```

### 16.3 What should be compared?

| QC metric | What to evaluate |
|---|---|
| Per Base Sequence Quality | Whether low-quality ends have improved |
| Adapter Content | Whether adapter contamination has decreased |
| Sequence Length Distribution | Whether read lengths remain suitable |
| Per Sequence Quality Scores | Whether low-quality reads have been reduced |
| Per Base N Content | Whether unknown nucleotide content remains problematic |
| Sequence Duplication Levels | Whether duplication patterns remain consistent with the library type |

### 16.4 What does successful trimming mean?

Successful preprocessing should:

- Remove the targeted unwanted sequences.
- Reduce problematic low-quality bases where appropriate.
- Retain sufficient biological sequence.
- Preserve correct paired-end relationships.
- Avoid unnecessary loss of reads.

A successful workflow does not necessarily make every FastQC module pass.

**Important:**

Compare the raw and trimmed reports. Do not judge the result using the trimmed report alone.

---

## 17. Common mistakes and troubleshooting

### Mistake 1: Using the wrong adapter sequence

**Problem:**

Adapter trimming does not remove the expected contamination.

**Correction:**

Check the library preparation protocol and use the correct adapter sequence.

### Mistake 2: Trimming without reviewing FastQC

**Problem:**

Applying arbitrary trimming parameters to every dataset.

**Correction:**

Inspect raw FastQC reports before deciding which preprocessing operations are necessary.

### Mistake 3: Applying excessive quality trimming

**Problem:**

Removing too many bases and producing very short reads.

**Correction:**

Choose quality thresholds carefully and evaluate the retained read lengths.

### Mistake 4: Processing R1 and R2 independently

**Problem:**

Paired-end files become inconsistent after filtering.

**Correction:**

Use paired-end processing options and preserve the relationship between corresponding reads.

### Mistake 5: Confusing trimming with filtering

**Problem:**

Assuming both operations perform the same function.

**Correction:**

- Trimming modifies a read.
- Filtering determines whether a read is retained or discarded.

### Mistake 6: Ignoring unpaired reads

**Problem:**

Not understanding why Trimmomatic generates additional output files.

**Correction:**

Understand the difference between paired and unpaired outputs before deciding which files to use downstream.

### Mistake 7: Overwriting raw FASTQ files

**Problem:**

Losing the original sequencing data after preprocessing.

**Correction:**

Save trimmed files in a separate directory.

### Mistake 8: Skipping post-trimming QC

**Problem:**

Assuming that trimming automatically improved the dataset.

**Correction:**

Run FastQC again and compare the raw and processed reports.

### Mistake 9: Using minimum-length thresholds without considering the experiment

**Problem:**

Discarding useful reads because the minimum length was selected arbitrarily.

**Correction:**

Choose a threshold appropriate for the sequencing design and downstream analysis.

---

## 18. Best practices

- Examine raw FastQC reports before trimming.
- Use adapter sequences appropriate for the library preparation protocol.
- Distinguish adapter trimming from quality trimming.
- Select quality thresholds according to the data.
- Avoid excessive trimming.
- Process paired-end files together.
- Understand the difference between paired and unpaired outputs.
- Use minimum-length filtering carefully.
- Preserve raw FASTQ files.
- Store processed files separately.
- Record the software version and exact command used.
- Run FastQC after trimming.
- Compare raw and processed QC reports.
- Keep processing logs for reproducibility.

---

## 19. Key takeaways

1. Read trimming is a preprocessing step used to remove unwanted sequences and low-quality bases.
2. Adapter contamination can occur when sequencing reads extend beyond the biological insert.
3. Quality trimming removes low-quality bases from read ends.
4. Filtering removes reads that do not meet specified criteria.
5. Cutadapt supports adapter removal, quality trimming and read filtering.
6. Trimmomatic provides several trimming operations, including sliding-window quality trimming.
7. Paired-end files should be processed together to maintain read-pair consistency.
8. Minimum-length filtering removes reads that become too short after trimming.
9. Raw FASTQ files must be preserved.
10. FastQC should be run before and after trimming.
11. Trimming parameters must be selected according to the sequencing experiment.
12. The objective is to retain reliable biological information rather than simply obtain PASS results for every QC module.

---

## 20. Useful resources

- [Cutadapt official documentation](https://cutadapt.readthedocs.io/en/latest/)
- [Cutadapt user guide](https://cutadapt.readthedocs.io/en/latest/guide.html)
- [Cutadapt quality-trimming algorithms](https://cutadapt.readthedocs.io/en/latest/algorithms.html)
- [Trimmomatic GitHub repository](https://github.com/usadellab/Trimmomatic)
- [FastQC official project page](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [MultiQC documentation](https://docs.seqera.io/multiqc/)

---

## 21. Next chapter

**Chapter 07: Reference Genomes, Genome Annotation and Sequence Alignment Fundamentals**

In the next chapter, we will understand reference genomes, genome assemblies, genome annotation files and the principles of sequence alignment.

We will also explore why reference genome selection is important for downstream NGS analysis.
