
# 10. Bioinformatics Command Line Practical

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Organise a bioinformatics project using Linux directories.
- Identify and verify installed bioinformatics tools.
- Understand the relationship between SRA, FASTQ, and quality-control reports.
- Retrieve public sequencing data using the SRA Toolkit.
- Convert SRA files into FASTQ files.
- Inspect and validate sequencing files.
- Compress and manage sequencing data.
- Perform quality control using FastQC.
- Automate repetitive quality-control operations using Bash.
- Save command output and error messages in log files.
- Monitor computational processes and available disk space.
- Organise analysis results for reproducibility.

---

## 2. Introduction to a Command-Line Bioinformatics Workflow

Bioinformatics involves processing biological data using computational tools.

Many bioinformatics tools are executed through the Linux command line.

A typical sequencing-data workflow may involve:

1. Retrieving sequencing data from a public database.
2. Converting the downloaded data into an appropriate format.
3. Inspecting and validating input files.
4. Performing quality control.
5. Identifying potential sequencing-quality issues.
6. Organising output files.
7. Recording software versions and analysis parameters.

This chapter combines the Linux commands and scripting concepts introduced in previous chapters.

### 2.1 Example RNA Sequencing Workflow

A simplified RNA-seq workflow:

```text
Public sequencing repository
          |
          v
       SRA data
          |
          v
    FASTQ conversion
          |
          v
   FASTQ validation
          |
          v
     FastQC analysis
          |
          v
    Quality reports
          |
          v
   Results inspection
```

### 2.2 Important File Formats

| File format | Description | Common extension |
|---|---|---|
| SRA | Database format used by NCBI for sequencing data | `.sra` |
| FASTQ | Stores nucleotide sequences and their quality scores | `.fastq` |
| Compressed FASTQ | Compressed FASTQ data | `.fastq.gz` |
| FASTA | Stores nucleotide or protein sequences without per-base quality scores | `.fasta` |
| SAM | Text-based sequence alignment format | `.sam` |
| BAM | Binary version of SAM | `.bam` |
| VCF | Stores genetic variants | `.vcf` |
| HTML | Report that can be viewed in a web browser | `.html` |

**Important:** Different stages of a bioinformatics workflow require different file formats. The correct format depends on the tool and the analysis being performed.

---

## 3. Understanding the Tools Used in This Practical

The following tools are used in this chapter.

| Tool | Purpose |
|---|---|
| Linux commands | Manage files and directories |
| SRA Toolkit | Retrieve and convert sequencing data |
| `prefetch` | Download SRA datasets |
| `fasterq-dump` | Convert SRA data into FASTQ |
| FastQC | Assess sequencing-read quality |
| `gzip` | Compress files |
| `zcat` | Read compressed text files |
| Bash | Automate repetitive operations |

### 3.1 Check Whether the Tools Are Installed

Check SRA Toolkit:

```bash
which prefetch
which fasterq-dump
```

Check their versions:

```bash
prefetch --version
fasterq-dump --version
```

Check FastQC:

```bash
which fastqc
fastqc --version
```

If a command returns a location, the executable is available through the shell's PATH.

If no location is displayed, the software may not be installed or may not be available through the current PATH.

### 3.2 Why Check Software Versions?

Different software versions may have different features, options, or behaviour.

Recording software versions helps researchers:

- Reproduce an analysis.
- Identify software-related differences.
- Troubleshoot errors.
- Document computational methods.

For example:

```bash
fastqc --version
```

The displayed version can be recorded in an analysis log.

---

## 4. Creating a Bioinformatics Project Directory

Organising files before starting an analysis makes the workflow easier to manage.

For this practical, we will create a project directory called `RNAseq_CommandLine_Practical`.

### 4.1 Create the Main Directory

```bash
mkdir -p ~/RNAseq_CommandLine_Practical
```

Move into the directory:

```bash
cd ~/RNAseq_CommandLine_Practical
```

Check the current location:

```bash
pwd
```

### 4.2 Create the Project Structure

Run:

```bash
mkdir -p raw_data/SRA
mkdir -p raw_data/FASTQ
mkdir -p results/FastQC
mkdir -p logs
mkdir -p scripts
mkdir -p metadata
mkdir -p reference
```

The project structure will look like:

```text
RNAseq_CommandLine_Practical/
|
|-- raw_data/
|   |-- SRA/
|   |
|   |-- FASTQ/
|
|-- results/
|   |-- FastQC/
|
|-- logs/
|
|-- scripts/
|
|-- metadata/
|
|-- reference/
```

### 4.3 Understanding the Directories

| Directory | Purpose |
|---|---|
| `raw_data/SRA/` | Stores downloaded SRA files |
| `raw_data/FASTQ/` | Stores converted FASTQ files |
| `results/FastQC/` | Stores FastQC reports |
| `logs/` | Stores command output and error logs |
| `scripts/` | Stores reusable analysis scripts |
| `metadata/` | Stores sample information |
| `reference/` | Stores reference files when required |

**Best practice:** Keep original sequencing data separate from processed data and analysis results.

### 4.4 Inspect the Project Structure

```bash
find . -maxdepth 3 -type d
```

This displays directories up to three levels below the current directory.

To inspect all files and directories:

```bash
ls -R
```

---

## 5. Retrieving Public Sequencing Data

Public sequencing data can be obtained from repositories such as:

- NCBI Sequence Read Archive (SRA).
- European Nucleotide Archive (ENA).
- DNA Data Bank of Japan (DDBJ).

The SRA stores sequencing data submitted by researchers.

The SRA Toolkit provides command-line utilities for accessing and processing SRA data.

### 5.1 Understanding an SRA Accession Number

An accession number is a unique identifier assigned to a database record.

Examples of SRA accession prefixes include:

| Prefix | General record type |
|---|---|
| SRR | Sequencing run |
| SRX | Sequencing experiment |
| SRP | Sequencing project |
| SRS | Sequencing sample |
| PRJNA | BioProject |

A sequencing run accession such as `SRR390728` identifies a particular sequencing run.

### 5.2 Locate a Dataset

A researcher can search for an accession through the NCBI SRA database.

Website:

https://www.ncbi.nlm.nih.gov/sra

Before downloading a dataset, inspect its metadata.

Important information includes:

- Organism.
- Experiment type.
- Library strategy.
- Sequencing platform.
- Read layout.
- Sample information.
- Run accession.
- Number of reads.
- Available file size.

**Important:** An accession number alone does not provide enough biological context to interpret a dataset. Always inspect the associated experiment and sample metadata.

### 5.3 Set the Accession Number

For this practical, we will use a variable so that the accession can be changed easily.

```bash
ACCESSION="SRR390728"
```

Display it:

```bash
echo "$ACCESSION"
```

The accession is an example input for practising the workflow. Confirm that the corresponding record is available and inspect its metadata before downloading it.

### 5.4 Download Data Using `prefetch`

Move into the SRA directory:

```bash
cd ~/RNAseq_CommandLine_Practical/raw_data/SRA
```

Download the selected accession:

```bash
prefetch SRR390728
```

The SRA Toolkit downloads the associated SRA data.

To specify an output directory:

```bash
prefetch SRR390728 --output-directory .
```

The resulting directory structure commonly looks like:

```text
SRA/
|
|-- SRR390728/
    |
    |-- SRR390728.sra
```

The exact output structure can depend on the SRA Toolkit version and command options.

### 5.5 Inspect the Downloaded Data

```bash
ls -lh
```

Inspect the accession directory:

```bash
ls -lh SRR390728/
```

Check the file type:

```bash
file SRR390728/SRR390728.sra
```

### 5.6 Check Downloaded Data

The SRA Toolkit provides a validation utility.

Run:

```bash
vdb-validate SRR390728/
```

This checks the downloaded SRA data for integrity according to the toolkit's validation procedures.

If validation reports an error, investigate the download and storage before continuing.

**Important:** Do not assume that a downloaded file is valid merely because it exists.

---

## 6. Converting SRA Data into FASTQ

SRA data must often be converted into FASTQ format before it can be processed by tools such as FastQC.

The SRA Toolkit provides `fasterq-dump` for this purpose.

### 6.1 What Is FASTQ?

FASTQ is a sequence-data format that stores:

1. Read identifier.
2. Nucleotide sequence.
3. Separator line.
4. Quality scores.

A simplified FASTQ record:

```text
@READ_001
ATGCTAGCTAGC
+
FFFFFFFFFFFF
```

The four lines represent one sequencing read.

The quality string contains information about the confidence of each base call.

### 6.2 Navigate to the Project Directory

```bash
cd ~/RNAseq_CommandLine_Practical
```

### 6.3 Convert SRA to FASTQ

Use:

```bash
fasterq-dump raw_data/SRA/SRR390728/
```

This converts the SRA data into FASTQ output.

Specify the output directory:

```bash
fasterq-dump raw_data/SRA/SRR390728/ \
    --outdir raw_data/FASTQ
```

### 6.4 Understand Paired-End and Single-End Data

Sequencing data can be generated using different read layouts.

**Single-end sequencing**

Each DNA or RNA fragment is sequenced from one end.

The output is generally one FASTQ file per run.

**Paired-end sequencing**

Each fragment is sequenced from both ends.

The output generally contains two corresponding FASTQ files:

- Read 1.
- Read 2.

To request separate paired-end files, use:

```bash
fasterq-dump raw_data/SRA/SRR390728/ \
    --split-files \
    --outdir raw_data/FASTQ
```

For paired-end data, the resulting filenames commonly include:

```text
SRR390728_1.fastq
SRR390728_2.fastq
```

For single-end data, the output may contain one FASTQ file.

**Important:** `--split-files` does not turn single-end data into paired-end data. The output depends on the actual read layout stored in the SRA record.

Inspect the output rather than assuming that every accession produces two FASTQ files.

### 6.5 Use a Temporary Directory

`fasterq-dump` can require substantial temporary disk space during conversion.

Specify a temporary directory:

```bash
mkdir -p ~/RNAseq_CommandLine_Practical/temp
```

Then run:

```bash
fasterq-dump raw_data/SRA/SRR390728/ \
    --split-files \
    --outdir raw_data/FASTQ \
    --temp temp/
```

Check available disk space before processing large datasets.

### 6.6 Inspect Converted FASTQ Files

```bash
ls -lh raw_data/FASTQ/
```

Identify file types:

```bash
file raw_data/FASTQ/*
```

Inspect the first few records:

```bash
head -n 8 raw_data/FASTQ/SRR390728_1.fastq
```

Use the actual filename produced by your conversion.

For a single-end dataset, the output filename may be different.

---

## 7. Inspecting and Validating FASTQ Files

Before performing downstream analysis, inspect the generated FASTQ files.

### 7.1 Display the First Few Lines

```bash
head -n 8 raw_data/FASTQ/SRR390728_1.fastq
```

This displays the first eight lines, corresponding to two complete FASTQ records in a standard four-line FASTQ file.

### 7.2 Count the Number of Lines

```bash
wc -l raw_data/FASTQ/SRR390728_1.fastq
```

This counts the total number of lines.

### 7.3 Estimate the Number of Reads

For a standard four-line FASTQ file:

```bash
wc -l raw_data/FASTQ/SRR390728_1.fastq
```

If the total number of lines is divided by four, the result gives the number of records, provided the file is structurally valid and follows the standard four-line layout.

For example:

```text
400000 lines / 4 = 100000 reads
```

**Important:** This is only a simple estimate. A line count does not validate FASTQ structure or sequence-quality consistency.

### 7.4 Inspect File Size

```bash
du -h raw_data/FASTQ/SRR390728_1.fastq
```

This displays the file size in a human-readable format.

### 7.5 Check Whether the File Is Empty

```bash
if [ -s raw_data/FASTQ/SRR390728_1.fastq ]; then
    echo "FASTQ file contains data"
else
    echo "FASTQ file is empty or missing"
fi
```

### 7.6 Validate FASTQ Files Using a Format-Aware Tool

For more reliable FASTQ validation, use a tool designed to understand the format.

For example, SeqKit provides sequence-processing and statistics utilities.

Documentation:

https://bioinf.shenwei.me/seqkit/

If SeqKit is installed:

```bash
seqkit stats raw_data/FASTQ/SRR390728_1.fastq
```

This provides information such as:

- Number of sequences.
- Minimum sequence length.
- Average sequence length.
- Maximum sequence length.
- Total number of bases.

For paired-end data, inspect both read files separately.

---

## 8. Compressing FASTQ Files

FASTQ files can be large.

Compression reduces storage requirements and is commonly used when storing sequencing data.

The `gzip` command compresses files.

### 8.1 Compress a FASTQ File

```bash
gzip raw_data/FASTQ/SRR390728_1.fastq
```

The resulting file:

```text
SRR390728_1.fastq.gz
```

By default, `gzip` removes the original uncompressed file after successful compression.

### 8.2 Preserve the Original File

Use:

```bash
gzip -k raw_data/FASTQ/SRR390728_1.fastq
```

The `-k` option keeps the original file.

### 8.3 Compress All FASTQ Files

```bash
gzip raw_data/FASTQ/*.fastq
```

This compresses all matching FASTQ files in the directory.

### 8.4 Inspect Compressed Files

```bash
ls -lh raw_data/FASTQ/
```

### 8.5 Test Compressed File Integrity

Use:

```bash
gzip -t raw_data/FASTQ/SRR390728_1.fastq.gz
```

If the file passes the integrity test, `gzip` normally produces no output and returns a successful exit status.

Check the exit status:

```bash
echo $?
```

A result of `0` indicates success.

### 8.6 Read Compressed FASTQ Files Without Extracting Them

Use:

```bash
zcat raw_data/FASTQ/SRR390728_1.fastq.gz | head -n 8
```

This displays the first eight lines without creating an uncompressed copy.

**Important:** Some bioinformatics tools accept compressed FASTQ files directly. Check the documentation of the specific tool before extracting files unnecessarily.

---

## 9. Running Quality Control Using FastQC

FastQC is a quality-control tool designed to assess sequencing-read data.

It generates reports that help researchers identify potential issues with sequencing libraries.

### 9.1 What Does FastQC Examine?

FastQC evaluates several characteristics of sequencing data.

| Quality-control module | Purpose |
|---|---|
| Basic Statistics | Summarises the input dataset |
| Per Base Sequence Quality | Evaluates quality scores across read positions |
| Per Sequence Quality Scores | Examines the distribution of read quality scores |
| Per Base Sequence Content | Examines nucleotide composition at each position |
| Per Sequence GC Content | Examines GC-content distribution |
| Per Base N Content | Identifies positions containing undetermined bases |
| Sequence Length Distribution | Examines read lengths |
| Sequence Duplication Levels | Evaluates duplicated sequences |
| Overrepresented Sequences | Identifies sequences occurring more frequently than expected |
| Adapter Content | Identifies possible adapter contamination |

FastQC produces a summary status for individual modules.

Common statuses include:

- PASS
- WARN
- FAIL

These flags indicate potential quality-control concerns. They should be interpreted in the context of the sequencing library and experimental design.

### 9.2 Check FastQC Installation

```bash
fastqc --version
```

### 9.3 Create an Output Directory

```bash
mkdir -p results/FastQC
```

### 9.4 Run FastQC on One FASTQ File

For an uncompressed file:

```bash
fastqc raw_data/FASTQ/SRR390728_1.fastq \
    --outdir results/FastQC
```

For a compressed file:

```bash
fastqc raw_data/FASTQ/SRR390728_1.fastq.gz \
    --outdir results/FastQC
```

Use the filename that actually exists in your project.

### 9.5 Run FastQC on Multiple Files

For compressed FASTQ files:

```bash
fastqc raw_data/FASTQ/*.fastq.gz \
    --outdir results/FastQC
```

For uncompressed FASTQ files:

```bash
fastqc raw_data/FASTQ/*.fastq \
    --outdir results/FastQC
```

### 9.6 Specify the Number of Threads

FastQC supports parallel processing.

Example:

```bash
fastqc raw_data/FASTQ/*.fastq.gz \
    --threads 4 \
    --outdir results/FastQC
```

The `--threads` option specifies the number of processing threads.

Choose a value appropriate for the available CPU resources.

### 9.7 Inspect FastQC Output

```bash
ls -lh results/FastQC/
```

FastQC commonly produces two output files for each input:

```text
SRR390728_1_fastqc.html
SRR390728_1_fastqc.zip
```

The HTML file contains the visual report.

The ZIP file contains the report data and supporting files.

### 9.8 Open the HTML Report

From Ubuntu under WSL, you can open a report using:

```bash
explorer.exe results/FastQC/SRR390728_1_fastqc.html
```

This asks Windows to open the HTML report using its associated application, usually a web browser.

Use the actual report filename generated by FastQC.

### 9.9 Understand the FastQC Summary

A FastQC report uses three main categories:

**PASS**

The module did not identify a concern according to its assessment criteria.

**WARN**

The module identified a potential issue that may require inspection.

**FAIL**

The module identified a stronger deviation from its expected criteria.

A warning or failure does not automatically mean that the sequencing data is unusable.

For example:

- High sequence duplication may be expected in some targeted or highly expressed libraries.
- GC-content distributions depend on the organism and library preparation.
- Adapter contamination may indicate that trimming is needed.
- Per-base quality can decrease towards the end of sequencing reads.

Interpret the report using biological context and the experimental design.

---

## 10. Automating FastQC Using Bash

When multiple sequencing samples are available, running FastQC manually on each file is inefficient.

Bash loops allow the same analysis to be repeated automatically.

### 10.1 Create a Script

Move into the project directory:

```bash
cd ~/RNAseq_CommandLine_Practical
```

Create:

```bash
nano scripts/run_fastqc.sh
```

Enter:

```bash
#!/bin/bash

set -euo pipefail

PROJECT_DIR="$HOME/RNAseq_CommandLine_Practical"

INPUT_DIR="$PROJECT_DIR/raw_data/FASTQ"
OUTPUT_DIR="$PROJECT_DIR/results/FastQC"
LOG_DIR="$PROJECT_DIR/logs"

mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

LOG_FILE="$LOG_DIR/fastqc.log"

echo "FastQC analysis started: $(date)" >> "$LOG_FILE"

if ! command -v fastqc >/dev/null 2>&1; then
    echo "Error: FastQC is not installed" | tee -a "$LOG_FILE"
    exit 1
fi

if [ ! -d "$INPUT_DIR" ]; then
    echo "Error: Input directory does not exist" | tee -a "$LOG_FILE"
    exit 1
fi

shopt -s nullglob

files=("$INPUT_DIR"/*.fastq.gz)

if [ "${#files[@]}" -eq 0 ]; then
    echo "Error: No compressed FASTQ files found" | tee -a "$LOG_FILE"
    exit 1
fi

for file in "${files[@]}"
do
    echo "Processing: $file" | tee -a "$LOG_FILE"

    if ! fastqc "$file" \
        --threads 2 \
        --outdir "$OUTPUT_DIR" >> "$LOG_FILE" 2>&1
    then
        echo "FastQC failed for: $file" | tee -a "$LOG_FILE"
        exit 1
    fi
done

echo "FastQC analysis completed: $(date)" | tee -a "$LOG_FILE"
```

Save and exit.

### 10.2 Understand the Script

**Part 1: Define the project directory**

```bash
PROJECT_DIR="$HOME/RNAseq_CommandLine_Practical"
```

This stores the location of the project.

**Part 2: Define input and output locations**

```bash
INPUT_DIR="$PROJECT_DIR/raw_data/FASTQ"
OUTPUT_DIR="$PROJECT_DIR/results/FastQC"
LOG_DIR="$PROJECT_DIR/logs"
```

These variables identify the locations used by the script.

**Part 3: Create required directories**

```bash
mkdir -p "$OUTPUT_DIR" "$LOG_DIR"
```

This ensures that the output and log directories exist.

**Part 4: Check FastQC installation**

```bash
if ! command -v fastqc >/dev/null 2>&1; then
```

This checks whether the FastQC executable is available.

**Part 5: Identify FASTQ files**

```bash
shopt -s nullglob
files=("$INPUT_DIR"/*.fastq.gz)
```

This stores matching compressed FASTQ filenames in a Bash array.

**Part 6: Check whether input files exist**

```bash
if [ "${#files[@]}" -eq 0 ]; then
```

This checks whether the array contains zero files.

**Part 7: Process every FASTQ file**

```bash
for file in "${files[@]}"
do
    fastqc "$file" --threads 2 --outdir "$OUTPUT_DIR"
done
```

The loop runs FastQC separately on each matching file.

**Part 8: Record the analysis**

```bash
tee -a "$LOG_FILE"
```

This displays a message in the terminal and appends it to the log file.

### 10.3 Make the Script Executable

```bash
chmod +x scripts/run_fastqc.sh
```

### 10.4 Execute the Script

```bash
./scripts/run_fastqc.sh
```

### 10.5 Inspect the Log

```bash
cat logs/fastqc.log
```

To monitor the log while the script runs:

```bash
tail -f logs/fastqc.log
```

Press `Ctrl + C` to stop monitoring.

### 10.6 Inspect the Generated Reports

```bash
ls -lh results/FastQC/
```

The script should generate one HTML report and one ZIP report for each successfully processed input file.

---

## 11. Monitoring Computational Resources

Sequencing data can be large, and some computational operations require considerable resources.

Before running an analysis, check available memory and disk space.

### 11.1 Check Memory

```bash
free -h
```

This displays memory usage in a human-readable format.

### 11.2 Check Disk Space

```bash
df -h
```

This displays available and used disk space.

### 11.3 Check Project Size

```bash
du -sh ~/RNAseq_CommandLine_Practical
```

This displays the total size of the project directory.

### 11.4 Monitor Running Processes

```bash
top
```

This provides a continuously updated view of running processes and system resources.

Press `q` to exit.

### 11.5 Search for FastQC Processes

```bash
pgrep -af fastqc
```

This helps identify running FastQC processes.

### 11.6 Run FastQC in the Background

For a larger dataset:

```bash
nohup ./scripts/run_fastqc.sh > logs/fastqc_background.log 2>&1 &
```

This starts the script in the background and redirects output and errors to a log file.

Check the process:

```bash
pgrep -af run_fastqc
```

Monitor the log:

```bash
tail -f logs/fastqc_background.log
```

---

## 12. Creating a Sample Metadata File

Metadata describes the biological and experimental information associated with sequencing samples.

It is essential for interpreting results and designing downstream analyses.

### 12.1 Create a Metadata File

Move into the metadata directory:

```bash
cd ~/RNAseq_CommandLine_Practical/metadata
```

Create:

```bash
nano sample_metadata.csv
```

Enter an example:

```csv
sample_id,condition,organism,library_strategy,run_accession
Sample_01,control,mouse,RNA-Seq,SRR390728
Sample_02,treated,mouse,RNA-Seq,SRR000001
```

These rows illustrate metadata structure. The example accessions and sample descriptions must not be assumed to represent a real matched experimental dataset.

Save and exit.

### 12.2 Inspect the Metadata

```bash
cat sample_metadata.csv
```

### 12.3 Display the First Column

```bash
cut -d ',' -f 1 sample_metadata.csv
```

This extracts the sample identifier column.

### 12.4 Count the Number of Metadata Rows

```bash
wc -l sample_metadata.csv
```

Remember that this count includes the header row.

### 12.5 Search for a Specific Condition

```bash
grep "control" sample_metadata.csv
```

### 12.6 Extract the Header

```bash
head -n 1 sample_metadata.csv
```

**Important:** A metadata file must accurately describe the actual samples being analysed. Never use placeholder metadata as if it were verified experimental information.

---

## 13. Recording Software Versions and Analysis Information

Reproducible bioinformatics requires documentation of the tools and parameters used.

Create a file:

```bash
nano software_versions.txt
```

Enter:

```text
Operating system: Ubuntu under WSL
SRA Toolkit: Record installed version
FastQC: Record installed version
Bash: Record installed version
```

You can collect version information using:

```bash
fastqc --version
prefetch --version
fasterq-dump --version
bash --version
```

Save the actual output rather than leaving placeholder version information.

For example:

```bash
{
    echo "Analysis date: $(date)"
    echo
    echo "FastQC version:"
    fastqc --version
    echo
    echo "SRA Toolkit version:"
    fasterq-dump --version
    echo
    echo "Bash version:"
    bash --version | head -n 1
} > software_versions.txt
```

This records the available software version information in a single file.

**Best practice:** Also record the accession numbers, reference genome, analysis parameters, and relevant metadata when they apply to the workflow.

---

## 14. Practical Workflow Checklist

Use this checklist when starting a command-line sequencing-data project.

### Project preparation

- [ ] Create the main project directory.
- [ ] Create input, output, results, scripts, and logs directories.
- [ ] Check available disk space.
- [ ] Verify the required software installations.
- [ ] Record software versions.

### Data retrieval

- [ ] Identify the correct SRA accession.
- [ ] Inspect the associated sample and experiment metadata.
- [ ] Download the SRA data.
- [ ] Validate the downloaded data.
- [ ] Convert the SRA data into FASTQ.
- [ ] Identify whether the data is single-end or paired-end.

### Input inspection

- [ ] Inspect FASTQ filenames.
- [ ] Check file sizes.
- [ ] Inspect the first few FASTQ records.
- [ ] Validate compressed files where applicable.
- [ ] Confirm that expected input files are available.

### Quality control

- [ ] Run FastQC.
- [ ] Save HTML and ZIP reports.
- [ ] Inspect the FastQC modules.
- [ ] Investigate warnings and failures.
- [ ] Record relevant observations and analysis decisions.

### Reproducibility

- [ ] Save commands in reusable scripts.
- [ ] Save standard output and errors in logs.
- [ ] Record software versions.
- [ ] Preserve original sequencing data.
- [ ] Keep metadata organised.
- [ ] Check that expected output files were generated.

---

## 15. Common Errors and Troubleshooting

### 15.1 SRA Toolkit Command Not Found

Example:

```text
prefetch: command not found
```

Check:

```bash
which prefetch
```

Possible reasons:

- SRA Toolkit is not installed.
- The executable is not available through PATH.
- The installation directory is not configured correctly.

### 15.2 SRA Download Fails

Possible reasons:

- Network interruption.
- Incorrect accession.
- Storage limitations.
- Remote service problems.
- SRA Toolkit configuration issues.

Check the accession and available disk space.

Retry the download only after identifying the cause of failure.

### 15.3 FASTQ Conversion Fails

Possible reasons:

- Invalid or incomplete SRA input.
- Insufficient temporary disk space.
- Incorrect input path.
- SRA Toolkit configuration problems.

Check:

```bash
ls -lh raw_data/SRA/SRR390728/
```

Check available disk space:

```bash
df -h
```

Validate the SRA input:

```bash
vdb-validate raw_data/SRA/SRR390728/
```

### 15.4 No FASTQ Files Found

Check:

```bash
ls -lh raw_data/FASTQ/
```

Confirm that:

- Conversion completed successfully.
- The output directory is correct.
- The expected filename extension matches the script pattern.
- The data was not saved to another directory.

### 15.5 FastQC Command Not Found

Check:

```bash
which fastqc
```

If FastQC is unavailable, install or configure it before running the analysis.

### 15.6 FastQC Reports Are Missing

Possible reasons:

- FastQC did not complete.
- The input filename was incorrect.
- The output directory was incorrect.
- The input file was invalid.
- The process encountered a resource limitation.

Inspect the log:

```bash
cat logs/fastqc.log
```

Check the process:

```bash
pgrep -af fastqc
```

### 15.7 Insufficient Disk Space

Check:

```bash
df -h
```

Identify large directories:

```bash
du -sh raw_data/*
```

SRA conversion and FASTQ processing may require substantial temporary and output storage.

Do not delete original data until the required output has been validated and safely stored.

### 15.8 Script Does Not Find FASTQ Files

Inspect the input directory:

```bash
ls -lh raw_data/FASTQ/
```

Check the pattern used in the script.

For compressed FASTQ:

```bash
*.fastq.gz
```

For uncompressed FASTQ:

```bash
*.fastq
```

These patterns are not interchangeable.

---

## 16. Best Practices for Command-Line Bioinformatics

1. Plan the project directory structure before starting an analysis.
2. Keep raw data separate from processed data.
3. Inspect accession metadata before downloading sequencing data.
4. Validate downloaded data before conversion.
5. Check whether sequencing data is single-end or paired-end.
6. Check available storage before converting large SRA datasets.
7. Use compressed files where supported to reduce storage requirements.
8. Verify the integrity of compressed files.
9. Use FastQC to assess sequencing-read quality.
10. Interpret quality-control results using biological context.
11. Save reports and logs in organised directories.
12. Use Bash scripts to automate repetitive tasks.
13. Record software versions and important parameters.
14. Keep scripts reusable and well documented.
15. Preserve original sequencing data.
16. Check whether each workflow stage completed successfully before proceeding.
17. Avoid treating example data or placeholder metadata as verified biological information.
18. Use format-aware tools for complex sequencing file formats.

---

## 17. Key Takeaways

- Linux provides the command-line environment used by many bioinformatics tools.
- Project directories help organise sequencing data and analysis outputs.
- SRA Toolkit allows users to retrieve and convert public sequencing data.
- `prefetch` downloads SRA datasets.
- `fasterq-dump` converts SRA data into FASTQ.
- FASTQ files contain nucleotide sequences and quality scores.
- `gzip` compresses sequencing files.
- `gzip -t` checks compressed-file integrity.
- FastQC assesses sequencing-read quality.
- FastQC produces HTML and ZIP reports.
- Bash scripts automate repetitive analysis tasks.
- Metadata connects sequencing files with their biological and experimental information.
- Logs and software versions support reproducibility.
- Disk-space and memory monitoring are important when processing large datasets.

---

## 18. References and Further Reading

1. NCBI Sequence Read Archive: https://www.ncbi.nlm.nih.gov/sra
2. NCBI SRA Toolkit: https://github.com/ncbi/sra-tools
3. SRA Toolkit Documentation: https://github.com/ncbi/sra-tools/wiki
4. FastQC Documentation: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
5. SeqKit Documentation: https://bioinf.shenwei.me/seqkit/
6. GNU Bash Manual: https://www.gnu.org/software/bash/manual/
7. GNU Coreutils Manual: https://www.gnu.org/software/coreutils/manual/
8. Ubuntu Documentation: https://help.ubuntu.com/
