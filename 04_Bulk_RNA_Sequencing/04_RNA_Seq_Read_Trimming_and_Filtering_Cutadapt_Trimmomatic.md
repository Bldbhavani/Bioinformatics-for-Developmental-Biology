
# 04. RNA-seq Read Trimming and Filtering Using Cutadapt and Trimmomatic

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why raw RNA-seq reads may require trimming.
- Distinguish adapter trimming, quality trimming and read filtering.
- Understand when trimming is necessary based on FastQC reports.
- Identify adapter contamination and low-quality sequence regions.
- Use Cutadapt to remove adapter sequences and low-quality bases.
- Use Trimmomatic to trim and filter Illumina FASTQ reads.
- Process single-end and paired-end sequencing data.
- Understand paired and unpaired output files.
- Evaluate trimmed FASTQ files using FastQC and MultiQC.
- Compare raw and trimmed sequencing quality.

---

## 2. Introduction to read trimming

After sequencing, raw RNA-seq data are usually provided as FASTQ files.

These files contain:
- Read identifiers.
- Nucleotide sequences.
- Per-base quality scores.

However, raw sequencing reads may contain unwanted sequences or low-quality regions.

Examples include:

1. Adapter contamination.
2. Low-quality bases near the ends of reads.
3. Short reads that remain after trimming.
4. Poly-G or poly-A tails in certain sequencing datasets.
5. Unwanted technical sequences introduced during library preparation.

These sequences can affect downstream analysis, including read alignment and gene expression quantification.

**Read trimming** is the process of removing unwanted bases or sequences from sequencing reads.

**Read filtering** is the process of removing reads that do not satisfy specified quality or length criteria.

Both procedures are part of RNA-seq preprocessing.

### Where does trimming fit into the RNA-seq workflow?

```text
Raw sequencing data
        |
        v
FASTQ files
        |
        v
Raw read quality control
        |
        v
FastQC and MultiQC
        |
        v
Inspect quality reports
        |
        v
Determine whether trimming is necessary
        |
        v
Adapter trimming
        |
        v
Quality trimming
        |
        v
Read filtering
        |
        v
Trimmed FASTQ files
        |
        v
Post-trimming quality control
        |
        v
FastQC and MultiQC
        |
        v
Reference genome alignment
```

**Important:** Not every dataset requires aggressive trimming. If the raw reads have good quality and no meaningful adapter contamination, unnecessary trimming may reduce useful sequence information.

---

## 3. Why do sequencing reads require trimming?

### 3.1 Adapter contamination

During library preparation, adapter sequences are attached to DNA fragments so that they can be recognised and processed by the sequencing instrument.

When a DNA fragment is shorter than the sequencing read length, the sequencer may continue reading beyond the biological insert and into the adapter sequence.

As a result, the FASTQ file may contain adapter bases at the end of a read.

Example:

```text
Biological sequence:
ATGCGTACGATCGTAGCTAG

Adapter sequence:
AGATCGGAAGAGCACACGTCT

Sequenced read:
ATGCGTACGATCGTAGCTAGAGATCGGAAGAGCACACGTCT
```

The adapter sequence is not part of the original biological fragment.

It should be removed before downstream alignment when adapter contamination is present.

### 3.2 Low-quality bases

Sequencing quality can decrease towards the ends of reads.

For example:

```text
Read position:
1  2  3  4  5  6  7  8  9  10

Quality:
35 36 34 33 32 30 25 18 12  8
```

The final bases have lower quality scores.

Low-quality bases are more likely to contain incorrect nucleotide calls.

Trimming can remove low-quality terminal bases when the quality profile indicates that this is appropriate.

### 3.3 Short reads

After adapter and quality trimming, some reads may become very short.

For example:

```text
Original read length: 100 bp

After adapter removal: 65 bp

After quality trimming: 22 bp
```

Very short reads may not align uniquely to the reference genome.

A minimum read-length threshold can be used to remove reads that are too short for the intended downstream analysis.

The appropriate threshold depends on read length, sequencing technology and the alignment strategy.

### 3.4 Poly-G and poly-A tails

Some sequencing datasets may contain artificial or unwanted nucleotide tails.

For example:
- Poly-G tails can occur in data generated using two-colour Illumina chemistry.
- Poly-A tails may occur in certain library preparations or biological RNA molecules.

These should not automatically be removed without considering the sequencing platform and library preparation.

---

## 4. Types of trimming and filtering

There are several different operations involved in read preprocessing.

| Operation | Purpose |
|---|---|
| Adapter trimming | Removes adapter sequences |
| Quality trimming | Removes low-quality bases |
| Fixed-length trimming | Removes a specified number of bases |
| Read filtering | Removes reads that fail specified criteria |
| Minimum-length filtering | Removes reads shorter than a selected length |
| Poly-G trimming | Removes inappropriate poly-G tails in relevant datasets |

### 4.1 Adapter trimming

Adapter trimming removes technical sequences introduced during library preparation.

Example:

```text
Before:
ATGCGTACGATCGTAGCTAGAGATCGGAAGAG

After:
ATGCGTACGATCGTAGCTAG
```

### 4.2 Quality trimming

Quality trimming removes bases with quality scores below a specified threshold.

For example, a quality threshold of Q20 corresponds to an estimated base-calling error probability of 1%.

\[
P(\text{error}) = 10^{-Q/10}
\]

For Q20:

\[
P(\text{error}) = 10^{-2} = 0.01
\]

This means an estimated 1% probability of an incorrect base call.

A Q20 threshold is an example, not a universal requirement.

### 4.3 Minimum-length filtering

Minimum-length filtering removes reads that become too short after trimming.

Example:

```text
Minimum read length: 30 bp

Read 1: 100 bp  -> Retained
Read 2:  75 bp  -> Retained
Read 3:  22 bp  -> Discarded
Read 4:  15 bp  -> Discarded
```

### 4.4 Fixed-length trimming

Fixed-length trimming removes a specified number of bases from the beginning or end of a read.

This may be useful when a known technical sequence or unwanted region consistently occurs at a particular position.

It should not be used without evidence that those bases need to be removed.

---

## 5. Software used for read trimming

Two commonly used command-line tools are:

### 5.1 Cutadapt

Cutadapt is used for:
- Adapter removal.
- Quality trimming.
- Fixed-length trimming.
- Minimum-length filtering.
- Processing single-end and paired-end reads.

It is particularly useful when adapter sequences need to be specified explicitly.

Official documentation:

https://cutadapt.readthedocs.io/en/stable/

### 5.2 Trimmomatic

Trimmomatic is used for:
- Adapter removal.
- Quality trimming.
- Sliding-window trimming.
- Leading and trailing base removal.
- Minimum-length filtering.
- Processing single-end and paired-end Illumina reads.

Official documentation:

https://www.plabipd.de/trimmomatic_main.html

### 5.3 Cutadapt versus Trimmomatic

| Feature | Cutadapt | Trimmomatic |
|---|---|---|
| Adapter removal | Yes | Yes |
| Quality trimming | Yes | Yes |
| Minimum-length filtering | Yes | Yes |
| Paired-end processing | Yes | Yes |
| Single-end processing | Yes | Yes |
| Sliding-window trimming | No equivalent sliding-window mode | Yes |
| Adapter specification | Adapter sequences supplied as options | Adapter FASTA file |
| Programming environment | Python-based command-line tool | Java-based command-line tool |

Both tools are suitable for preprocessing RNA-seq FASTQ files.

The choice depends on the workflow, available software and trimming strategy.

---

## 6. Understand the input files

Before trimming, identify the sequencing data type.

### 6.1 Single-end sequencing

In single-end sequencing, each DNA fragment is sequenced from one end.

One FASTQ file is generated per sample.

Example:

```text
Sample1.fastq.gz
```

### 6.2 Paired-end sequencing

In paired-end sequencing, both ends of a DNA fragment are sequenced.

Two FASTQ files are generated for each sample.

```text
Sample1_R1.fastq.gz
Sample1_R2.fastq.gz
```

Where:

- R1 = Read 1, usually the forward read.
- R2 = Read 2, usually the reverse read.

The two files contain corresponding reads from the same DNA fragments.

**Important:** Paired-end reads must remain synchronised during trimming and filtering.

If one read in a pair is discarded, the corresponding mate must also be handled correctly.

---

## 7. Organising the working directory

For this practical workflow, use the following directory structure:

```text
04_Bulk_RNA_Sequencing/
|
|-- data/
|   |-- raw/
|   |   |-- Sample1_R1.fastq.gz
|   |   |-- Sample1_R2.fastq.gz
|   |
|   |-- trimmed/
|
|-- results/
|   |-- fastqc_raw/
|   |-- fastqc_trimmed/
|   |-- multiqc_raw/
|   |-- multiqc_trimmed/
|
|-- logs/
|
|-- 04_RNA_Seq_Read_Trimming_and_Filtering_Cutadapt_Trimmomatic.md
```

The example above uses paired-end sequencing data.

For single-end data, only one FASTQ file is required per sample.

### Create the directories in Ubuntu

Navigate to the project directory.

```bash
cd ~/Embryo_RNAseq
```

Create the required directories.

```bash
mkdir -p 04_Bulk_RNA_Sequencing/data/raw
mkdir -p 04_Bulk_RNA_Sequencing/data/trimmed

mkdir -p 04_Bulk_RNA_Sequencing/results/fastqc_raw
mkdir -p 04_Bulk_RNA_Sequencing/results/fastqc_trimmed

mkdir -p 04_Bulk_RNA_Sequencing/results/multiqc_raw
mkdir -p 04_Bulk_RNA_Sequencing/results/multiqc_trimmed

mkdir -p 04_Bulk_RNA_Sequencing/logs
```

Check the directory structure.

```bash
tree 04_Bulk_RNA_Sequencing
```

If `tree` is not installed:

```bash
sudo apt install tree
```

**Note:** Keep raw FASTQ files unchanged. All trimming operations should generate new output files in the `trimmed` directory.

---

## 8. Check the raw FASTQ files before trimming

Navigate to the raw data directory.

```bash
cd ~/Embryo_RNAseq/04_Bulk_RNA_Sequencing/data/raw
```

List the files.

```bash
ls -lh
```

Check whether the files are compressed.

```bash
file Sample1_R1.fastq.gz
```

Check the number of reads in a compressed FASTQ file.

```bash
zcat Sample1_R1.fastq.gz | wc -l
```

A standard FASTQ record contains four lines:

1. Read identifier.
2. Nucleotide sequence.
3. Separator line.
4. Quality scores.

Therefore, divide the total line count by four to obtain the number of reads.

```bash
zcat Sample1_R1.fastq.gz | wc -l | awk '{print $1/4}'
```

For paired-end data, check both files.

```bash
zcat Sample1_R1.fastq.gz | wc -l
zcat Sample1_R2.fastq.gz | wc -l
```

The number of reads should be consistent between the two files before paired-end processing.

### Check the raw quality reports

If FastQC has already been run, review:

- Per-base sequence quality.
- Per-sequence quality scores.
- Per-base sequence content.
- Per-sequence GC content.
- Sequence length distribution.
- Sequence duplication levels.
- Overrepresented sequences.
- Adapter content.

Use these results to decide whether trimming is needed.

---

## 9. Installing Cutadapt

Cutadapt can be installed using Conda or a Python virtual environment.

### Option 1: Install using Conda

If Conda or Miniconda is available:

```bash
conda create -n rnaseq python=3.12 cutadapt -c conda-forge -c bioconda
```

Activate the environment.

```bash
conda activate rnaseq
```

Check the installation.

```bash
cutadapt --version
```

### Option 2: Install using a Python virtual environment

If Conda is unavailable:

```bash
python3 -m venv ~/cutadapt_env
```

Activate the environment.

```bash
source ~/cutadapt_env/bin/activate
```

Install Cutadapt.

```bash
python -m pip install --upgrade pip
python -m pip install cutadapt
```

Check the version.

```bash
cutadapt --version
```

To leave the virtual environment:

```bash
deactivate
```

**Note:** Do not install packages into the system Python environment using `sudo pip`. A dedicated environment helps avoid conflicts with Ubuntu's system-managed Python packages.

---

## 10. Using Cutadapt for adapter trimming

### 10.1 Basic command structure

The basic Cutadapt command for single-end data is:

```bash
cutadapt -a ADAPTER_SEQUENCE \
-o output.fastq.gz \
input.fastq.gz
```

Where:

- `-a` specifies the 3' adapter sequence.
- `-o` specifies the output FASTQ file.
- The final argument specifies the input FASTQ file.

Replace `ADAPTER_SEQUENCE` with the actual adapter sequence used in the library preparation.

Do not copy an example adapter sequence without checking the sequencing library documentation.

### 10.2 Example: Single-end adapter trimming

```bash
cutadapt \
-a ADAPTER_SEQUENCE \
-o Sample1_trimmed.fastq.gz \
Sample1.fastq.gz \
> Sample1_cutadapt.log 2>&1
```

This command:

1. Reads the original FASTQ file.
2. Searches for the specified adapter.
3. Removes matching adapter sequence.
4. Writes the processed reads into a new FASTQ file.
5. Saves the program output in a log file.

### 10.3 Adapter trimming for paired-end reads

For paired-end sequencing, both R1 and R2 should be processed together.

Basic syntax:

```bash
cutadapt \
-a ADAPTER_R1 \
-A ADAPTER_R2 \
-o Sample1_R1_trimmed.fastq.gz \
-p Sample1_R2_trimmed.fastq.gz \
Sample1_R1.fastq.gz \
Sample1_R2.fastq.gz
```

Where:

- `-a` specifies the adapter for R1.
- `-A` specifies the adapter for R2.
- `-o` specifies the output file for R1.
- `-p` specifies the output file for R2.

**Important:** The adapter sequences shown above are placeholders. Use the correct sequences for your library preparation protocol.

### 10.4 Add quality trimming

Cutadapt can remove low-quality terminal bases using the `-q` option.

Example:

```bash
cutadapt \
-q 20 \
-a ADAPTER_R1 \
-A ADAPTER_R2 \
-o Sample1_R1_trimmed.fastq.gz \
-p Sample1_R2_trimmed.fastq.gz \
Sample1_R1.fastq.gz \
Sample1_R2.fastq.gz
```

Here:

- `-q 20` specifies a quality cutoff of Q20.
- Quality trimming is applied to both reads by default.
- Adapter removal is also performed.

Cutadapt can use separate quality cutoffs for R1 and R2 with `-q` and `-Q`.

Example:

```bash
-q 15 -Q 20
```

This specifies different quality thresholds for the two reads.

### 10.5 Add minimum-length filtering

Reads that become too short can be discarded.

Example:

```bash
cutadapt \
-q 20 \
-a ADAPTER_R1 \
-A ADAPTER_R2 \
-m 30 \
-o Sample1_R1_trimmed.fastq.gz \
-p Sample1_R2_trimmed.fastq.gz \
Sample1_R1.fastq.gz \
Sample1_R2.fastq.gz
```

Here:

- `-m 30` specifies a minimum read length of 30 bases.
- Reads shorter than this threshold are filtered out.

In paired-end mode, Cutadapt keeps the output files synchronised. By default, a pair is discarded if either read fails the minimum-length filter.

The minimum-length threshold should be selected according to the downstream alignment strategy and read characteristics.

### 10.6 Useful Cutadapt options

| Option | Meaning |
|---|---|
| `-a` | Adapter for R1 or single-end reads |
| `-A` | Adapter for R2 |
| `-o` | Output file for R1 or single-end reads |
| `-p` | Output file for R2 |
| `-q` | Quality trimming threshold |
| `-Q` | Separate quality threshold for R2 |
| `-m` | Minimum read length |
| `-j` | Number of processing cores |
| `--cores` | Number of processing cores |
| `--report` | Report format |
| `--too-short-output` | Redirect short single-end reads |
| `--pair-filter` | Control paired-read filtering behaviour |

Check all available options:

```bash
cutadapt --help
```

Read the trimming report after each run.

---

## 11. Practical paired-end workflow using Cutadapt

The following example demonstrates a complete paired-end trimming command.

Before running it:

1. Confirm the actual adapter sequences.
2. Confirm that the raw FASTQ filenames are correct.
3. Confirm the appropriate quality threshold.
4. Select a suitable minimum read length.

Move to the project directory.

```bash
cd ~/Embryo_RNAseq/04_Bulk_RNA_Sequencing
```

Define the input and output directories.

```bash
RAW_DIR="data/raw"
TRIM_DIR="data/trimmed"
LOG_DIR="logs"
```

Create the output directory if necessary.

```bash
mkdir -p "$TRIM_DIR"
mkdir -p "$LOG_DIR"
```

Run Cutadapt:

```bash
cutadapt \
-j 4 \
-q 20 \
-a ADAPTER_R1 \
-A ADAPTER_R2 \
-m 30 \
-o "$TRIM_DIR/Sample1_R1_trimmed.fastq.gz" \
-p "$TRIM_DIR/Sample1_R2_trimmed.fastq.gz" \
"$RAW_DIR/Sample1_R1.fastq.gz" \
"$RAW_DIR/Sample1_R2.fastq.gz" \
> "$LOG_DIR/Sample1_cutadapt.log" 2>&1
```

**Before executing:** Replace `ADAPTER_R1` and `ADAPTER_R2` with the real adapter sequences. The command will not run correctly with these placeholders.

Check the output files.

```bash
ls -lh "$TRIM_DIR"
```

Check the log.

```bash
less "$LOG_DIR/Sample1_cutadapt.log"
```

Look for information such as:

- Total reads processed.
- Reads with adapters.
- Bases removed.
- Reads written.
- Reads filtered because they were too short.

---

## 12. Installing and using Trimmomatic

Trimmomatic is a Java-based tool.

It can process Illumina FASTQ data in single-end or paired-end mode.

### 12.1 Check Java installation

```bash
java -version
```

If Java is unavailable, install an appropriate Java version for the Trimmomatic release you intend to use.

For example, Ubuntu's default Java runtime can be installed with:

```bash
sudo apt update
sudo apt install default-jre
```

Check Java again:

```bash
java -version
```

**Note:** Java requirements can differ between Trimmomatic releases. Check the official release documentation before selecting a version.

### 12.2 Download Trimmomatic

Download the Trimmomatic release from its official project page:

https://github.com/usadellab/Trimmomatic

The release package includes the executable JAR file and adapter FASTA files.

After downloading, identify:

- The Trimmomatic JAR file.
- The adapter FASTA file appropriate for the library preparation.

The adapter file contains sequences used by Trimmomatic to identify and remove adapter contamination.

### 12.3 Check the installation

If the JAR file is available in the current directory:

```bash
java -jar trimmomatic.jar -version
```

The exact command may depend on the downloaded release.

---

## 13. Trimmomatic trimming operations

Trimmomatic provides several trimming operations.

### 13.1 ILLUMINACLIP

Removes adapter sequences and other Illumina-specific sequences.

Example:

```bash
ILLUMINACLIP:TruSeq3-PE.fa:2:30:10
```

The parameters specify:

- Adapter FASTA file.
- Maximum seed mismatches.
- Palindrome clipping threshold.
- Simple clipping threshold.

The adapter FASTA file must match the library preparation.

### 13.2 LEADING

Removes low-quality bases from the beginning of reads.

Example:

```bash
LEADING:3
```

Removes leading bases with quality scores below Q3.

### 13.3 TRAILING

Removes low-quality bases from the end of reads.

Example:

```bash
TRAILING:3
```

Removes trailing bases with quality scores below Q3.

### 13.4 SLIDINGWINDOW

Uses a sliding window to evaluate sequence quality.

Example:

```bash
SLIDINGWINDOW:4:15
```

This means:

- Window size = 4 bases.
- Required average quality = Q15.

Trimmomatic scans the read from the beginning and cuts when the average quality within the window falls below the selected threshold.

### 13.5 MINLEN

Removes reads shorter than a specified length after trimming.

Example:

```bash
MINLEN:30
```

Reads shorter than 30 bases are discarded.

### 13.6 Other useful operations

| Operation | Purpose |
|---|---|
| `CROP` | Keeps a specified number of bases from the beginning of a read |
| `HEADCROP` | Removes a specified number of bases from the beginning |
| `MAXINFO` | Adaptive quality trimming that balances read length and quality |
| `AVGQUAL` | Removes reads below a specified average quality |
| `TOPHRED33` | Converts quality encoding to Phred+33 |
| `TOPHRED64` | Converts quality encoding to Phred+64 |

Do not apply every available trimming operation automatically. Select only the steps required by the data.

---

## 14. Trimmomatic: Paired-end sequencing

Trimmomatic generates four output files when paired-end data are processed.

These are:

1. Forward paired reads.
2. Forward unpaired reads.
3. Reverse paired reads.
4. Reverse unpaired reads.

Example:

```text
Input:
Sample1_R1.fastq.gz
Sample1_R2.fastq.gz

Output:
Sample1_R1_paired.fastq.gz
Sample1_R1_unpaired.fastq.gz
Sample1_R2_paired.fastq.gz
Sample1_R2_unpaired.fastq.gz
```

### What are paired reads?

Paired reads are read pairs in which both R1 and R2 passed the selected processing criteria.

These files preserve the relationship between the two reads.

### What are unpaired reads?

Unpaired reads are reads whose corresponding mate did not pass the selected processing criteria.

For example:

```text
Original pair:

R1 = 100 bp
R2 = 100 bp

After trimming:

R1 = 85 bp
R2 = 20 bp
```

If the minimum read length is 30 bp:

- R1 passes the length requirement.
- R2 fails the length requirement.

R1 may be written to the forward unpaired output, while R2 is discarded.

The paired output files contain only complete surviving pairs.

**Important:** For a paired-end alignment workflow, the paired output files are normally used together. Unpaired outputs can be retained for a separate single-end alignment strategy if appropriate.

---

## 15. Practical paired-end workflow using Trimmomatic

### 15.1 Define the input and output files

Move to the project directory.

```bash
cd ~/Embryo_RNAseq/04_Bulk_RNA_Sequencing
```

Define the directories.

```bash
RAW_DIR="data/raw"
TRIM_DIR="data/trimmed"
LOG_DIR="logs"
```

Set the paths to the Trimmomatic JAR and adapter file.

```bash
TRIMMOMATIC_JAR="/path/to/trimmomatic.jar"
ADAPTERS="/path/to/TruSeq3-PE.fa"
```

Replace both paths with the actual locations on your computer.

### 15.2 Run Trimmomatic

```bash
java -jar "$TRIMMOMATIC_JAR" PE \
-threads 4 \
-phred33 \
"$RAW_DIR/Sample1_R1.fastq.gz" \
"$RAW_DIR/Sample1_R2.fastq.gz" \
"$TRIM_DIR/Sample1_R1_paired.fastq.gz" \
"$TRIM_DIR/Sample1_R1_unpaired.fastq.gz" \
"$TRIM_DIR/Sample1_R2_paired.fastq.gz" \
"$TRIM_DIR/Sample1_R2_unpaired.fastq.gz" \
ILLUMINACLIP:"$ADAPTERS":2:30:10 \
LEADING:3 \
TRAILING:3 \
SLIDINGWINDOW:4:15 \
MINLEN:30 \
2> "$LOG_DIR/Sample1_trimmomatic.log"
```

### Explanation of the command

| Parameter | Meaning |
|---|---|
| `PE` | Paired-end mode |
| `-threads 4` | Uses four processing threads |
| `-phred33` | Specifies Phred+33 quality encoding |
| Input R1 | Original forward FASTQ file |
| Input R2 | Original reverse FASTQ file |
| R1 paired | Retained forward reads from complete pairs |
| R1 unpaired | Forward reads without surviving mates |
| R2 paired | Retained reverse reads from complete pairs |
| R2 unpaired | Reverse reads without surviving mates |
| `ILLUMINACLIP` | Removes adapter sequences |
| `LEADING:3` | Removes low-quality leading bases |
| `TRAILING:3` | Removes low-quality trailing bases |
| `SLIDINGWINDOW:4:15` | Applies sliding-window quality trimming |
| `MINLEN:30` | Discards reads shorter than 30 bases |

The thresholds above are illustrative. They should be adjusted according to the sequencing data and experimental design.

### 15.3 Check the output files

```bash
ls -lh "$TRIM_DIR"
```

You should see four output files for each paired-end sample.

### 15.4 Read the log file

```bash
less "$LOG_DIR/Sample1_trimmomatic.log"
```

The log reports information such as:

- Input read pairs.
- Surviving paired reads.
- Forward-only surviving reads.
- Reverse-only surviving reads.
- Reads dropped during processing.

These statistics help evaluate how much data was retained after trimming.

---

## 16. Single-end trimming with Trimmomatic

For single-end data, use `SE` mode.

Example:

```bash
java -jar "$TRIMMOMATIC_JAR" SE \
-threads 4 \
-phred33 \
"$RAW_DIR/Sample1.fastq.gz" \
"$TRIM_DIR/Sample1_trimmed.fastq.gz" \
ILLUMINACLIP:"$ADAPTERS":2:30:10 \
LEADING:3 \
TRAILING:3 \
SLIDINGWINDOW:4:15 \
MINLEN:30 \
2> "$LOG_DIR/Sample1_trimmomatic.log"
```

Unlike paired-end processing, single-end processing generates one main trimmed FASTQ output file.

---

## 17. Cutadapt versus Trimmomatic: choosing a workflow

Both tools can produce suitable trimmed FASTQ files.

Use the following considerations when choosing between them:

**Choose Cutadapt when:**
- You want to specify adapter sequences directly.
- You need flexible adapter matching.
- You want to combine adapter removal, quality trimming and filtering in one command.
- You want to process paired-end reads while maintaining pair synchronisation.

**Choose Trimmomatic when:**
- You want to use its established Illumina adapter-clipping workflow.
- You need sliding-window quality trimming.
- You want separate paired and unpaired outputs.
- Your analysis workflow already uses Trimmomatic.

Avoid running multiple trimming tools sequentially unless there is a clear reason. Repeated trimming can remove useful biological sequence.

---

## 18. Post-trimming quality control

After trimming, run FastQC again.

The purpose is to determine whether the preprocessing improved the relevant quality metrics.

Create an output directory if it does not already exist.

```bash
mkdir -p results/fastqc_trimmed
```

### 18.1 FastQC on paired-end trimmed reads

```bash
fastqc \
-o results/fastqc_trimmed \
data/trimmed/Sample1_R1_paired.fastq.gz \
data/trimmed/Sample1_R2_paired.fastq.gz
```

If you used Cutadapt, replace the filenames with the Cutadapt output files.

For example:

```bash
fastqc \
-o results/fastqc_trimmed \
data/trimmed/Sample1_R1_trimmed.fastq.gz \
data/trimmed/Sample1_R2_trimmed.fastq.gz
```

### 18.2 FastQC on multiple samples

```bash
fastqc \
-o results/fastqc_trimmed \
data/trimmed/*fastq.gz
```

### 18.3 Generate a MultiQC report

```bash
multiqc results/fastqc_trimmed \
-o results/multiqc_trimmed
```

Open the resulting HTML report in your browser.

### 18.4 Compare raw and trimmed quality

The comparison should focus on:

| FastQC metric | Expected outcome after appropriate trimming |
|---|---|
| Adapter content | Should decrease when adapters were present and correctly identified |
| Per-base sequence quality | May improve at low-quality read ends |
| Per-sequence quality | May improve if poor-quality reads were removed |
| Sequence length distribution | May become shorter or more variable |
| Per-base N content | May decrease if low-quality ambiguous bases were removed |
| Sequence duplication levels | May remain similar |
| GC content | Should generally retain the biological characteristics of the sample |

Not every FastQC module must become PASS after trimming.

Some warnings are related to the biological composition of the sample, sequencing library or experimental design rather than poor sequencing quality.

For example, high sequence duplication may occur in RNA-seq because highly expressed transcripts can generate many reads.

Do not remove reads simply to force every FastQC module to PASS.

---

## 19. How to interpret trimming results

After trimming, evaluate both read retention and read quality.

### 19.1 Read retention

Read retention indicates how much sequencing data remain after preprocessing.

For example:

```text
Raw reads:       10,000,000
Trimmed reads:    9,500,000

Read retention:
(9,500,000 / 10,000,000) x 100

Read retention = 95%
```

This means 95% of the original reads were retained.

### 19.2 Percentage of reads removed

```text
Reads removed = Raw reads - Trimmed reads
```

```text
Percentage removed =
(Reads removed / Raw reads) x 100
```

For the example above:

```text
Reads removed = 500,000

Percentage removed = 5%
```

### 19.3 Paired-end read retention

For paired-end sequencing, distinguish between:

- Read pairs retained in paired output files.
- Forward reads retained as unpaired.
- Reverse reads retained as unpaired.
- Read pairs discarded completely.

Do not calculate paired-end retention by simply adding all four Trimmomatic output counts.

The paired and unpaired outputs represent different categories of reads.

### 19.4 Interpreting a high percentage of discarded reads

A large loss of reads may indicate:

- Extensive adapter contamination.
- Poor sequencing quality.
- An overly strict quality threshold.
- An unsuitable minimum-length threshold.
- Incorrect adapter sequences.
- An inappropriate trimming strategy.

Investigate the FastQC reports and trimming logs before changing parameters.

---

## 20. Common mistakes and troubleshooting

### Problem 1: Adapter sequences are still present after trimming

Possible causes:
- Incorrect adapter sequence supplied.
- Wrong adapter type selected.
- Adapter contamination occurs in a different orientation.
- Adapter matching parameters are too restrictive.

Solutions:
- Check the library preparation protocol.
- Confirm the correct adapter sequences.
- Review Cutadapt or Trimmomatic logs.
- Inspect the post-trimming FastQC adapter-content module.

### Problem 2: Too many reads are discarded

Possible causes:
- Minimum-length threshold is too high.
- Quality cutoff is too strict.
- Adapter sequences are incorrectly specified.
- Raw data quality is poor.

Solutions:
- Review the raw FastQC report.
- Check the trimming parameters.
- Compare read retention between samples.
- Avoid unnecessarily aggressive trimming.

### Problem 3: R1 and R2 files contain different numbers of reads

Possible causes:
- Paired-end files were processed separately.
- One file was filtered independently.
- Input files were incorrectly matched.
- A previous processing step disrupted read pairing.

Solutions:
- Use paired-end mode in Cutadapt or Trimmomatic.
- Confirm the R1 and R2 files belong to the same sample.
- Check that the input read names correspond.
- Do not independently filter paired-end reads when the downstream workflow requires intact pairs.

### Problem 4: Trimmomatic reports a Java error

Possible causes:
- Java is not installed.
- The Java version is incompatible.
- The JAR file path is incorrect.

Solutions:

```bash
java -version
```

Check the JAR file:

```bash
ls -lh "$TRIMMOMATIC_JAR"
```

Check the release documentation for Java compatibility.

### Problem 5: Cutadapt command is not recognised

Check the installation:

```bash
cutadapt --version
```

If using a virtual environment, activate it:

```bash
source ~/cutadapt_env/bin/activate
```

If using Conda:

```bash
conda activate rnaseq
```

### Problem 6: FASTQ files cannot be read

Check the file type:

```bash
file Sample1_R1.fastq.gz
```

Test the gzip archive:

```bash
gzip -t Sample1_R1.fastq.gz
```

If the command completes without an error, the gzip archive passed the integrity check.

---

## 21. Best practices for RNA-seq read trimming

1. Always inspect raw FASTQ files before trimming.
2. Use FastQC and MultiQC to identify potential problems.
3. Select adapter sequences based on the actual library preparation.
4. Avoid unnecessary trimming of high-quality reads.
5. Choose quality thresholds based on the dataset.
6. Select a minimum read length appropriate for the downstream alignment method.
7. Process paired-end reads together.
8. Preserve raw FASTQ files.
9. Save trimming commands and logs.
10. Run FastQC again after trimming.
11. Compare raw and trimmed quality metrics.
12. Use the same preprocessing strategy consistently across comparable samples.
13. Investigate unexpected differences in read retention between samples.
14. Keep track of software versions and parameters for reproducibility.

---

## 22. Important concepts to remember

| Term | Meaning |
|---|---|
| FASTQ | File format containing sequencing reads and quality scores |
| Adapter | Technical sequence introduced during library preparation |
| Adapter trimming | Removal of unwanted adapter sequences |
| Quality trimming | Removal of low-quality terminal bases |
| Read filtering | Removal of reads that fail selected criteria |
| Phred score | Numerical measure of base-calling quality |
| Q20 | Estimated 1% base-calling error probability |
| Cutadapt | Tool for adapter trimming and read filtering |
| Trimmomatic | Tool for trimming and filtering Illumina reads |
| Paired-end reads | Two reads generated from opposite ends of the same fragment |
| Unpaired reads | Reads whose corresponding mate did not pass processing criteria |
| MultiQC | Tool for combining quality-control reports |

---

## 23. Summary of the workflow

```text
Raw FASTQ files
        |
        v
FastQC
        |
        v
MultiQC
        |
        v
Inspect adapter and quality profiles
        |
        v
Select trimming strategy
        |
        v
Cutadapt or Trimmomatic
        |
        v
Trim adapters
        |
        v
Trim low-quality bases
        |
        v
Filter short reads
        |
        v
Save trimmed FASTQ files
        |
        v
FastQC
        |
        v
MultiQC
        |
        v
Compare raw and trimmed data
        |
        v
Proceed to reference genome alignment
```

**The main objective is not to remove as many bases as possible. It is to remove unwanted technical sequence and poor-quality regions while retaining as much useful biological information as possible.**

---

## 24. References and documentation

1. Cutadapt documentation: https://cutadapt.readthedocs.io/en/stable/
2. Cutadapt user guide: https://cutadapt.readthedocs.io/en/stable/guide.html
3. Trimmomatic official project: https://github.com/usadellab/Trimmomatic
4. Trimmomatic documentation: https://www.plabipd.de/trimmomatic_main.html
5. Bolger, A. M., Lohse, M. and Usadel, B. (2014). Trimmomatic: a flexible trimmer for Illumina sequence data. *Bioinformatics*, 30(15), 2114–2120. https://doi.org/10.1093/bioinformatics/btu170
6. FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/

---

## 25. Chapter completion checklist

- [ ] Understand why RNA-seq reads may require trimming.
- [ ] Understand adapter trimming and quality trimming.
- [ ] Understand minimum-length filtering.
- [ ] Identify the correct adapter sequences.
- [ ] Understand Cutadapt commands.
- [ ] Understand Trimmomatic commands.
- [ ] Understand single-end and paired-end processing.
- [ ] Understand paired and unpaired output files.
- [ ] Run FastQC on trimmed FASTQ files.
- [ ] Generate a MultiQC report.
- [ ] Compare raw and trimmed quality metrics.
- [ ] Understand how to interpret read retention.
- [ ] Keep trimming parameters and logs for reproducibility.

**Next chapter:** Chapter 05 — RNA-seq Read Alignment to a Reference Genome Using STAR.
