
# 07. WES Data Preparation and Quality Control

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the initial preparation of WES sequencing data.
- Identify the input files required for WES analysis.
- Organise FASTQ files for multiple samples.
- Understand paired-end and single-end sequencing data.
- Examine FASTQ file structure.
- Perform initial quality control using FastQC.
- Understand important FastQC report modules.
- Identify adapter contamination and low-quality reads.
- Perform adapter trimming using Cutadapt.
- Compare FASTQ quality before and after trimming.
- Generate combined quality reports using MultiQC.
- Prepare cleaned FASTQ files for downstream alignment.

---

## 2. Introduction to WES data preparation

Whole-exome sequencing produces raw sequencing reads that are generally provided in FASTQ format.

Before aligning these reads to a reference genome, their quality must be assessed.

Sequencing data may contain:

- Low-quality bases.
- Adapter contamination.
- Short reads.
- Overrepresented sequences.
- Duplicate reads.
- Other technical artefacts.

These issues can affect read alignment and downstream variant identification.

Therefore, the initial WES workflow includes:

1. Organising sequencing files.
2. Checking FASTQ file integrity.
3. Performing quality control.
4. Identifying potential sequencing problems.
5. Removing adapters when necessary.
6. Performing quality control again.
7. Preparing cleaned reads for alignment.

### Overall workflow

```text
Raw FASTQ files
       |
       v
File organisation
       |
       v
FASTQ integrity check
       |
       v
Initial quality control
     FastQC
       |
       v
Review quality reports
       |
       v
Adapter trimming
    Cutadapt
       |
       v
Post-trimming quality control
       |
       v
     FastQC
       |
       v
Combined quality report
     MultiQC
       |
       v
Cleaned FASTQ files
       |
       v
Ready for alignment
```

---

## 3. Understanding FASTQ files

FASTQ is a file format used to store sequencing reads and their corresponding quality scores.

Each sequencing read is represented by four lines.

### Example FASTQ record

```text
@READ_001
ATGCTAGCTAGCTAGCTAGC
+
IIIIIIIIIIIIIIIIIIII
```

The four lines represent:

| Line | Information |
|---|---|
| Line 1 | Read identifier |
| Line 2 | Nucleotide sequence |
| Line 3 | Separator |
| Line 4 | Base quality scores |

### 3.1 Read identifier

The first line begins with `@`.

It contains information identifying the sequencing read.

Depending on the sequencing platform, it may contain information about the instrument, run, flow cell, lane and read number.

### 3.2 Nucleotide sequence

The second line contains the actual DNA sequence.

The sequence consists of nucleotide characters such as:

```text
A T G C
```

### 3.3 Separator

The third line begins with `+`.

It separates the nucleotide sequence from the quality scores.

### 3.4 Quality scores

The fourth line contains encoded quality scores.

These scores indicate the confidence associated with each base call.

Each quality character corresponds to one nucleotide in the sequence.

**Important:** The sequence and quality strings must have the same number of characters.

---

## 4. Paired-end and single-end FASTQ files

WES experiments commonly use paired-end sequencing.

### 4.1 Paired-end sequencing

In paired-end sequencing, both ends of a DNA fragment are sequenced.

This produces two corresponding FASTQ files:

```text
sample_R1.fastq.gz
sample_R2.fastq.gz
```

Where:

- R1 contains the first read.
- R2 contains the second read.

Example:

```text
DNA fragment:

5' -------------------------------- 3'
     |                          |
     v                          v
    R1                         R2
```

The two reads originate from the same DNA fragment.

### 4.2 Single-end sequencing

In single-end sequencing, only one end of each DNA fragment is sequenced.

It produces one FASTQ file:

```text
sample.fastq.gz
```

### 4.3 Comparison

| Feature | Single-end | Paired-end |
|---|---|---|
| Reads per fragment | One | Two |
| FASTQ files | Usually one | Usually two |
| Alignment information | One read | Read-pair information |
| Structural context | More limited | Additional fragment information |
| Common file names | sample.fastq.gz | sample_R1.fastq.gz and sample_R2.fastq.gz |

For this chapter, the examples will primarily use paired-end WES data.

---

## 5. Create the WES project directory

Organising files before analysis makes the workflow easier to reproduce.

Create a project directory:

```bash
mkdir -p ~/WES_Analysis
```

Move into it:

```bash
cd ~/WES_Analysis
```

Create the following directories:

```bash
mkdir -p input
mkdir -p fastqc_raw
mkdir -p trimmed
mkdir -p fastqc_trimmed
mkdir -p multiqc
mkdir -p logs
mkdir -p reference
mkdir -p alignment
mkdir -p variants
```

Check the structure:

```bash
ls -R
```

The directory structure should look like this:

```text
WES_Analysis/
|
|-- input/
|
|-- fastqc_raw/
|
|-- trimmed/
|
|-- fastqc_trimmed/
|
|-- multiqc/
|
|-- logs/
|
|-- reference/
|
|-- alignment/
|
|-- variants/
```

### Directory purposes

| Directory | Purpose |
|---|---|
| input/ | Original FASTQ files |
| fastqc_raw/ | FastQC reports before trimming |
| trimmed/ | Trimmed FASTQ files |
| fastqc_trimmed/ | FastQC reports after trimming |
| multiqc/ | Combined quality reports |
| logs/ | Execution logs |
| reference/ | Reference genome and related resources |
| alignment/ | Future alignment outputs |
| variants/ | Future variant analysis outputs |

### Important practice

Keep the original FASTQ files unchanged.

All trimming and processing should produce new output files.

This allows the original data to be revisited if necessary.

---

## 6. Place the sequencing files in the input directory

Move or copy the FASTQ files into:

```text
~/WES_Analysis/input/
```

Example:

```text
input/
|
|-- sample_A_R1.fastq.gz
|-- sample_A_R2.fastq.gz
|
|-- sample_B_R1.fastq.gz
|-- sample_B_R2.fastq.gz
```

Check the files:

```bash
cd ~/WES_Analysis
ls -lh input/
```

### Check file types

```bash
file input/sample_A_R1.fastq.gz
```

### Check compressed file integrity

```bash
gzip -t input/sample_A_R1.fastq.gz
```

For the paired-end file:

```bash
gzip -t input/sample_A_R2.fastq.gz
```

Repeat the check for the other samples.

A successful gzip integrity check produces no error message.

If an error appears, investigate whether the file is incomplete or corrupted.

---

## 7. Check paired-end FASTQ files

For paired-end sequencing, R1 and R2 must correspond to each other.

The files should contain matching read pairs in the same order.

Example:

```text
sample_A_R1.fastq.gz
sample_A_R2.fastq.gz
```

Do not accidentally combine:

```text
sample_A_R1.fastq.gz
sample_B_R2.fastq.gz
```

This would mix reads from different samples and compromise the analysis.

### Check the number of reads

The following command counts FASTQ records in a compressed file:

```bash
zcat input/sample_A_R1.fastq.gz | wc -l
```

A FASTQ file normally contains four lines per read.

Therefore, divide the line count by four to estimate the number of reads.

For example:

```text
Total lines = 4,000,000

Number of reads = 4,000,000 / 4

Number of reads = 1,000,000
```

Check the second file:

```bash
zcat input/sample_A_R2.fastq.gz | wc -l
```

For a typical paired-end dataset, R1 and R2 should contain the same number of records.

This simple check does not establish that the read identifiers are correctly paired. More detailed validation may be necessary for problematic datasets.

---

## 8. Introduction to FastQC

FastQC is a quality-control tool used to examine high-throughput sequencing data.

It generates reports that help identify potential problems before downstream analysis.

FastQC is particularly useful for examining:

- Base quality.
- GC content.
- Sequence length.
- Adapter contamination.
- Sequence duplication.
- Overrepresented sequences.

### Why is FastQC important?

Poor-quality sequencing reads can affect alignment and variant calling.

For example:

- Low-quality bases can produce uncertain alignments.
- Adapter contamination can interfere with read mapping.
- Short reads may map to multiple genomic locations.
- Unusual sequence composition may indicate technical bias.

FastQC helps identify these issues before proceeding.

---

## 9. Check FastQC installation

In the Ubuntu terminal, run:

```bash
which fastqc
```

Check the version:

```bash
fastqc --version
```

Expected version information will depend on the installed release.

For this workflow, FastQC v0.12.1 is the installed version in the working environment.

If FastQC is not installed, one possible installation method on Ubuntu is:

```bash
sudo apt update
sudo apt install fastqc -y
```

Check again:

```bash
fastqc --version
```

---

## 10. Run FastQC on raw FASTQ files

Move to the project directory:

```bash
cd ~/WES_Analysis
```

Run FastQC on the paired-end files:

```bash
fastqc input/sample_A_R1.fastq.gz \
       input/sample_A_R2.fastq.gz \
       -o fastqc_raw/
```

### Explanation

| Command | Purpose |
|---|---|
| `fastqc` | Starts FastQC |
| `input/sample_A_R1.fastq.gz` | First read file |
| `input/sample_A_R2.fastq.gz` | Second read file |
| `-o fastqc_raw/` | Saves reports in the specified directory |

### Run FastQC on multiple samples

You can use a wildcard to process all FASTQ files in the input directory:

```bash
fastqc input/*.fastq.gz -o fastqc_raw/
```

For multiple samples, this command processes all matching files.

### Use multiple CPU threads

FastQC supports parallel processing.

Example:

```bash
fastqc input/*.fastq.gz \
    -o fastqc_raw/ \
    --threads 4
```

The number of threads can be adjusted according to available resources.

---

## 11. Understanding FastQC output files

For each FASTQ input, FastQC generally produces two output files.

Example:

```text
sample_A_R1_fastqc.html
sample_A_R1_fastqc.zip
```

### HTML report

The HTML file contains the graphical quality-control report.

It can be opened using a web browser.

### ZIP report

The ZIP file contains the underlying FastQC results and summary information.

It can be useful for automated downstream processing.

### Open the HTML report

In a WSL environment with browser integration, you can try:

```bash
explorer.exe fastqc_raw/sample_A_R1_fastqc.html
```

If browser integration is unavailable, locate the HTML file through Windows File Explorer using the corresponding WSL project directory.

---

## 12. Understanding FastQC report modules

FastQC produces several quality-control modules.

Each module examines a different aspect of sequencing data.

### 12.1 Basic statistics

This section summarises the FASTQ file.

Common information includes:

- Filename.
- File type.
- Total sequences.
- Total sequence length.
- GC percentage.

This gives an overview of the sequencing dataset.

### 12.2 Per-base sequence quality

This module examines quality scores at each position across the reads.

It is generally displayed as a box plot.

Important points:

- The x-axis represents base position.
- The y-axis represents Phred quality scores.
- Each box represents the distribution of quality scores at a position.

Higher quality scores indicate greater confidence in the base calls.

#### Phred quality score

The Phred quality score is calculated as:

\[
Q = -10\log_{10}(P)
\]

Where:

- Q is the Phred quality score.
- P is the estimated probability that the base call is incorrect.

Examples:

| Phred score | Estimated error probability |
|---:|---:|
| Q10 | 1 in 10 |
| Q20 | 1 in 100 |
| Q30 | 1 in 1,000 |
| Q40 | 1 in 10,000 |

A higher Phred score indicates a lower estimated probability of an incorrect base call.

### 12.3 Per-sequence quality scores

This module examines the distribution of average quality scores across complete reads.

It helps identify whether a large proportion of reads have relatively low average quality.

### 12.4 Per-base sequence content

This module examines the proportion of each nucleotide at every position.

The four nucleotide bases are:

- A
- T
- G
- C

Unexpected nucleotide distributions can indicate sequence composition bias or technical effects.

### 12.5 Per-sequence GC content

This module examines the GC content distribution across reads.

The GC percentage is the proportion of guanine and cytosine bases in a sequence.

Unexpected GC distributions may indicate:

- Contamination.
- Library preparation bias.
- Unusual sample composition.

Interpret this module in the context of the organism and sequencing library.

### 12.6 Per-base N content

This module examines the proportion of ambiguous bases represented by `N` at each position.

A high N content may indicate uncertainty during base calling.

### 12.7 Sequence length distribution

This module examines the lengths of sequencing reads.

Unexpected read lengths may indicate:

- Variable trimming.
- Short-read filtering.
- Library preparation differences.

### 12.8 Sequence duplication levels

This module examines how frequently identical sequences occur in the dataset.

High duplication may be associated with:

- PCR amplification.
- High sequencing depth.
- Biological abundance differences.
- Library complexity.

Duplication is not automatically evidence of poor-quality data.

In WES, targeted enrichment and uneven coverage can contribute to duplication patterns.

### 12.9 Overrepresented sequences

This module identifies sequences occurring more frequently than expected.

Possible explanations include:

- Adapter contamination.
- Primer contamination.
- Highly abundant sequences.
- Other technical or biological effects.

### 12.10 Adapter content

This module examines the presence of adapter sequences in the reads.

Adapter contamination may occur when the sequenced fragment is shorter than the sequencing read length.

This is one reason adapter trimming may be required.

---

## 13. Understanding FastQC warning levels

FastQC uses three main statuses:

| Status | Meaning |
|---|---|
| PASS | The module meets its expected criteria |
| WARN | The module identifies a potential issue |
| FAIL | The module identifies a stronger deviation from its expected criteria |

### Important interpretation

A warning or failure does not automatically mean that the entire dataset is unusable.

For example:

- High sequence duplication can be expected in some targeted sequencing libraries.
- GC content can differ depending on the biological sample.
- Per-base sequence content can show biases caused by library preparation.

Always interpret FastQC results according to the sequencing experiment.

Do not remove a dataset solely because one module displays a warning.

---

## 14. Introduction to adapter trimming

Sequencing adapters are short DNA sequences added during library preparation.

They are required for sequencing but should generally not remain as part of the biological read sequence used for downstream analysis.

Adapter contamination can occur when the original DNA fragment is shorter than the sequencing read length.

Example:

```text
Original DNA fragment:

ATGCTAGCTAGCTAGC

Sequencing read:

ATGCTAGCTAGCTAGC + ADAPTER
```

The read contains both the biological DNA sequence and adapter sequence.

Adapter trimming removes the unwanted adapter sequence.

### Why is trimming necessary?

Adapter contamination can:

- Interfere with read alignment.
- Produce artificial sequence matches.
- Affect mapping quality.
- Complicate downstream analysis.

However, trimming should be based on quality-control evidence and the library preparation design.

---

## 15. Introduction to Cutadapt

Cutadapt is a tool used to remove adapter sequences from sequencing reads.

It can also perform filtering based on read length and quality-related criteria.

For paired-end sequencing, Cutadapt processes R1 and R2 together.

### Main functions

Cutadapt can:

- Remove adapter sequences.
- Remove unwanted bases from read ends.
- Filter reads based on length.
- Process paired-end data.
- Generate trimming statistics.

### Check installation

Run:

```bash
which cutadapt
```

Check the version:

```bash
cutadapt --version
```

If Cutadapt is not installed, one possible installation method is:

```bash
sudo apt update
sudo apt install cutadapt -y
```

Alternatively, it can be installed in a dedicated Conda or Mamba environment.

---

## 16. Identify the adapter sequences

Before trimming, identify the adapter sequences used during library preparation.

Do not assume that every sequencing experiment uses identical adapter sequences.

Adapter information can be obtained from:

- Sequencing facility documentation.
- Library preparation kit documentation.
- Experimental metadata.
- FastQC adapter-content reports.

The example below uses common Illumina adapter sequences.

Actual sequences must be confirmed for the dataset.

---

## 17. Perform adapter trimming using Cutadapt

For paired-end sequencing, Cutadapt uses:

- `-a` for the R1 adapter.
- `-A` for the R2 adapter.
- `-o` for the trimmed R1 output.
- `-p` for the trimmed R2 output.

### Example command

```bash
cutadapt \
    -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
    -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
    -o trimmed/sample_A_R1_trimmed.fastq.gz \
    -p trimmed/sample_A_R2_trimmed.fastq.gz \
    input/sample_A_R1.fastq.gz \
    input/sample_A_R2.fastq.gz
```

### Explanation

| Parameter | Purpose |
|---|---|
| `-a` | Adapter sequence for R1 |
| `-A` | Adapter sequence for R2 |
| `-o` | Output FASTQ file for R1 |
| `-p` | Output FASTQ file for R2 |
| Final two arguments | Input R1 and R2 FASTQ files |

The adapter sequences are examples. Use the correct sequences for the actual sequencing library.

### Use minimum-length filtering

Very short reads may be unsuitable for reliable alignment.

Cutadapt can remove reads shorter than a specified length.

Example:

```bash
cutadapt \
    -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
    -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
    -m 30 \
    -o trimmed/sample_A_R1_trimmed.fastq.gz \
    -p trimmed/sample_A_R2_trimmed.fastq.gz \
    input/sample_A_R1.fastq.gz \
    input/sample_A_R2.fastq.gz
```

Here:

- `-m 30` sets the minimum retained read length to 30 bases.

The appropriate minimum length depends on the experiment and downstream analysis.

Do not select a filtering threshold without considering the sequencing design.

### Save the trimming report

Cutadapt prints trimming statistics to the terminal.

Save the report using:

```bash
cutadapt \
    -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
    -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
    -m 30 \
    -o trimmed/sample_A_R1_trimmed.fastq.gz \
    -p trimmed/sample_A_R2_trimmed.fastq.gz \
    input/sample_A_R1.fastq.gz \
    input/sample_A_R2.fastq.gz \
    > logs/sample_A_cutadapt.log
```

Inspect the report:

```bash
cat logs/sample_A_cutadapt.log
```

For a longer report:

```bash
less logs/sample_A_cutadapt.log
```

---

## 18. Understand Cutadapt output statistics

Cutadapt reports information about the trimming process.

Common statistics include:

| Statistic | Meaning |
|---|---|
| Total reads processed | Number of input reads processed |
| Reads with adapters | Reads in which adapter sequences were detected |
| Reads written | Reads retained in the output |
| Total basepairs processed | Number of input bases processed |
| Total written | Number of bases retained |
| Quality-trimmed bases | Bases removed through quality trimming, when enabled |
| Too-short reads | Reads removed because they were shorter than the minimum length |

### How should the results be interpreted?

If many reads contain adapters, trimming may substantially change the sequence data.

If very few reads contain adapters, trimming may have little effect.

A large number of discarded reads should be investigated to understand why they were removed.

Do not assume that a high trimming percentage is always beneficial.

The objective is to remove unwanted technical sequences while retaining useful biological reads.

---

## 19. Run FastQC again after trimming

After trimming, perform quality control on the new FASTQ files.

```bash
fastqc trimmed/sample_A_R1_trimmed.fastq.gz \
       trimmed/sample_A_R2_trimmed.fastq.gz \
       -o fastqc_trimmed/
```

For all trimmed samples:

```bash
fastqc trimmed/*.fastq.gz \
    -o fastqc_trimmed/ \
    --threads 4
```

### Why perform FastQC again?

Post-trimming quality control helps determine whether:

- Adapter contamination has decreased.
- Read quality has improved or remained acceptable.
- Read lengths have changed as expected.
- Excessive filtering has occurred.
- Other quality issues remain.

The post-trimming report should be compared with the original report.

---

## 20. Compare FastQC results before and after trimming

The purpose of comparing reports is to assess the effect of preprocessing.

| FastQC module | Before trimming | After trimming |
|---|---|---|
| Adapter content | May show adapter contamination | Should decrease if adapters were correctly identified and removed |
| Per-base quality | May show lower-quality terminal bases | May improve if low-quality bases were removed |
| Sequence length | Original read lengths | May become shorter |
| Per-sequence quality | Reflects original reads | May change after filtering |
| Sequence duplication | Reflects original library | May remain similar or change after filtering |

### Important

Trimming does not necessarily improve every FastQC module.

For example:

- GC content may remain similar.
- Duplication levels may remain high.
- Some sequence composition biases may persist.

The goal is not to make every FastQC module display PASS.

The goal is to identify and address relevant technical issues without unnecessarily removing useful data.

---

## 21. Generate combined reports using MultiQC

When analysing several samples, inspecting every FastQC report separately can become time-consuming.

MultiQC collects results from multiple tools and presents them in a combined report.

### Check installation

```bash
which multiqc
```

Check the version:

```bash
multiqc --version
```

If MultiQC is not installed, it can be installed using Conda or Mamba:

```bash
conda install -c bioconda multiqc
```

The exact installation method depends on the environment.

### Generate a combined report for raw data

```bash
multiqc fastqc_raw/ \
    -o multiqc/raw_report/
```

### Generate a combined report for trimmed data

```bash
multiqc fastqc_trimmed/ \
    -o multiqc/trimmed_report/
```

The resulting report is generally an HTML file.

### Why use MultiQC?

MultiQC helps:

- Compare sequencing quality across samples.
- Identify samples with unusual quality patterns.
- Summarise FastQC results.
- Review preprocessing effects.
- Prepare quality-control reports for documentation.

---

## 22. Process multiple WES samples

For a study containing multiple samples, repeat the same quality-control and trimming workflow for each sample.

Example input structure:

```text
input/
|
|-- sample_A_R1.fastq.gz
|-- sample_A_R2.fastq.gz
|
|-- sample_B_R1.fastq.gz
|-- sample_B_R2.fastq.gz
|
|-- sample_C_R1.fastq.gz
|-- sample_C_R2.fastq.gz
```

### Example loop for FastQC

```bash
for file in input/*.fastq.gz
do
    fastqc "$file" -o fastqc_raw/
done
```

### Example loop for paired-end Cutadapt processing

The following example assumes matching filenames ending in `_R1.fastq.gz` and `_R2.fastq.gz`.

```bash
for r1 in input/*_R1.fastq.gz
do
    sample=$(basename "$r1" _R1.fastq.gz)
    r2="input/${sample}_R2.fastq.gz"

    cutadapt \
        -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
        -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
        -m 30 \
        -o "trimmed/${sample}_R1_trimmed.fastq.gz" \
        -p "trimmed/${sample}_R2_trimmed.fastq.gz" \
        "$r1" "$r2" \
        > "logs/${sample}_cutadapt.log"
done
```

Before running a loop:

1. Check that all R1 files have matching R2 files.
2. Confirm the adapter sequences.
3. Check available disk space.
4. Confirm that the output directories exist.
5. Test the workflow with one sample first.

---

## 23. Important considerations during WES preprocessing

### 23.1 Do not modify original FASTQ files

Keep raw FASTQ files unchanged.

Save trimmed data separately.

### 23.2 Do not trim automatically without evidence

Adapter trimming should be guided by library information and quality-control results.

### 23.3 Avoid excessive trimming

Removing too many bases can shorten reads and reduce the amount of useful alignment information.

### 23.4 Preserve paired-end relationships

Paired-end reads should be processed together.

Do not independently rearrange R1 and R2 files.

### 23.5 Record preprocessing parameters

Record:

- Cutadapt version.
- Adapter sequences.
- Minimum read length.
- Other trimming options.
- Input filenames.
- Output filenames.
- Execution date.

### 23.6 Check the effect of trimming

Always compare the original and trimmed quality reports.

Do not assume that successful command execution means the data are suitable for downstream analysis.

---

## 24. Troubleshooting

| Problem | Possible cause | What to check |
|---|---|---|
| FastQC command not found | FastQC not installed or PATH issue | Check `which fastqc` |
| FASTQ file not found | Incorrect filename or directory | Check `ls input/` |
| Gzip integrity error | Incomplete or corrupted file | Run `gzip -t` |
| FastQC output directory error | Directory does not exist | Create it using `mkdir -p` |
| Cutadapt command not found | Cutadapt not installed | Check `which cutadapt` |
| Incorrect adapter removal | Wrong adapter sequence | Check library preparation documentation |
| Too many reads discarded | Filtering too strict or poor-quality input | Review Cutadapt statistics |
| R1 and R2 have different read counts | Missing or unpaired reads | Check input files and trimming logs |
| MultiQC report missing | Incorrect input path or no recognised reports | Check FastQC output directories |
| Insufficient disk space | Large sequencing files and outputs | Run `df -h` |

### Useful troubleshooting commands

Check the current directory:

```bash
pwd
```

List input files:

```bash
ls -lh input/
```

Check available disk space:

```bash
df -h
```

Check available memory:

```bash
free -h
```

Check FastQC:

```bash
fastqc --version
```

Check Cutadapt:

```bash
cutadapt --version
```

Check MultiQC:

```bash
multiqc --version
```

---

## 25. Chapter summary

WES data preparation ensures that sequencing reads are suitable for downstream analysis.

Key points:

- FASTQ files contain sequencing reads and quality scores.
- Paired-end sequencing produces R1 and R2 files.
- Original FASTQ files should be preserved.
- File integrity should be checked before analysis.
- FastQC identifies potential sequencing quality issues.
- Phred scores describe the probability of base-calling errors.
- Adapter contamination can affect read alignment.
- Cutadapt removes specified adapter sequences and can filter reads.
- Post-trimming FastQC checks the effect of preprocessing.
- MultiQC combines reports from multiple samples.
- Trimming should be guided by evidence rather than applied blindly.
- Cleaned FASTQ files are prepared for downstream read alignment.

The next chapter will focus on reference genome preparation and alignment of WES reads using BWA-MEM.

---

## 26. Further reading and official documentation

- [FastQC documentation](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [Cutadapt documentation](https://cutadapt.readthedocs.io/)
- [MultiQC documentation](https://docs.seqera.io/multiqc/)
- [NCBI FASTQ format information](https://www.ncbi.nlm.nih.gov/sra/docs/submitformats/)
- [Phred quality score explanation](https://www.illumina.com/science/technology/next-generation-sequencing/plan-experiments/quality-scores.html)

---

## 27. Completion checklist

- [ ] Understand the FASTQ format.
- [ ] Distinguish paired-end and single-end sequencing.
- [ ] Create the WES project directory.
- [ ] Organise the input FASTQ files.
- [ ] Check compressed FASTQ integrity.
- [ ] Check paired-end file organisation.
- [ ] Understand the purpose of FastQC.
- [ ] Run FastQC on raw FASTQ files.
- [ ] Understand important FastQC report modules.
- [ ] Interpret Phred quality scores.
- [ ] Understand PASS, WARN and FAIL statuses.
- [ ] Understand adapter contamination.
- [ ] Identify the correct adapter sequences.
- [ ] Perform paired-end trimming using Cutadapt.
- [ ] Understand Cutadapt statistics.
- [ ] Run FastQC after trimming.
- [ ] Compare raw and trimmed quality reports.
- [ ] Generate combined reports using MultiQC.
- [ ] Understand how to process multiple samples.
- [ ] Preserve original FASTQ files.
- [ ] Record preprocessing parameters.
- [ ] Prepare trimmed FASTQ files for alignment.
