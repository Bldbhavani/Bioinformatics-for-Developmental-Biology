
# 14. Bash Scripting and Automation for Bulk RNA-seq

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why automation is useful in RNA-seq analysis.
- Understand the basic structure of a Bash script.
- Use variables, loops, conditions and functions.
- Process multiple FASTQ files using a single script.
- Automate FastQC, trimming and alignment steps.
- Save command output and error messages in log files.
- Check whether commands completed successfully.
- Understand the limitations of simple Bash automation.

---

## 2. Introduction to workflow automation

A bulk RNA-seq experiment may contain several samples.

For example:

- 3 control samples.
- 3 treated samples.
- 6 paired-end FASTQ file pairs.

If each sample is processed manually, the same commands must be entered repeatedly.

This creates several problems:

- Commands may be entered incorrectly.
- File names may be mixed up.
- Different parameters may accidentally be used between samples.
- Repeating the analysis becomes time-consuming.
- It becomes difficult to track which samples have been processed.

Bash scripting allows multiple commands to be written in a file and executed together.

Instead of running the same command separately for every sample, a script can process all samples using a loop.

---

## 3. What is Bash?

Bash stands for Bourne Again Shell.

It is a command-line shell commonly used in Linux.

Bash allows users to:

- Execute Linux commands.
- Create and manage files.
- Define variables.
- Repeat commands using loops.
- Make decisions using conditions.
- Automate computational workflows.

A Bash script is a text file containing a sequence of shell commands.

Bash scripts commonly use the `.sh` extension.

Example:

```bash
#!/usr/bin/env bash

echo "Starting RNA-seq analysis"

pwd

echo "Analysis completed"
```

Save this as:

```text
hello_rnaseq.sh
```

---

## 4. Creating and executing a Bash script

### Step 1: Navigate to the project directory

```bash
cd ~/Bulk_RNAseq_Project
```

### Step 2: Create a scripts directory

```bash
mkdir -p scripts
```

### Step 3: Create a Bash script

```bash
nano scripts/hello_rnaseq.sh
```

Enter:

```bash
#!/usr/bin/env bash

echo "Hello from the RNA-seq workflow!"

echo "Current directory:"
pwd

echo "Current date:"
date
```

Save and close the file.

### Step 4: Execute the script

There are two common methods.

**Method 1: Run using Bash**

```bash
bash scripts/hello_rnaseq.sh
```

**Method 2: Make the script executable**

```bash
chmod +x scripts/hello_rnaseq.sh
```

Then run:

```bash
./scripts/hello_rnaseq.sh
```

### Understanding the commands

| Command | Purpose |
|---|---|
| `nano` | Opens a text editor in the terminal |
| `chmod +x` | Adds executable permission |
| `bash script.sh` | Runs a script using Bash |
| `./script.sh` | Executes a script from the current directory |
| `echo` | Prints text |
| `pwd` | Displays the current directory |
| `date` | Displays the current date and time |

---

## 5. Variables in Bash

Variables store information that can be reused.

Example:

```bash
sample="Control_1"

echo "$sample"
```

Output:

```text
Control_1
```

### 5.1 Creating variables for project directories

```bash
PROJECT_DIR="$HOME/Bulk_RNAseq_Project"

RAW_DIR="$PROJECT_DIR/data/raw"

RESULTS_DIR="$PROJECT_DIR/results"

LOG_DIR="$PROJECT_DIR/logs"
```

Display the values:

```bash
echo "$PROJECT_DIR"
echo "$RAW_DIR"
echo "$RESULTS_DIR"
```

### Why use variables?

Without variables, the same long directory path may need to be entered repeatedly.

Variables make scripts:

- Easier to read.
- Easier to modify.
- Less repetitive.
- Less prone to path-related mistakes.

### Important Bash rules

Correct:

```bash
sample="Control_1"
```

Incorrect:

```bash
sample = "Control_1"
```

Do not place spaces around the assignment operator.

Use `$` to access a variable:

```bash
echo "$sample"
```

Use double quotes around paths and variables to protect spaces and special characters.

---

## 6. Comments in Bash

Comments explain what a command or section of a script does.

A comment begins with `#`.

Example:

```bash
#!/usr/bin/env bash

# Define project directory
PROJECT_DIR="$HOME/Bulk_RNAseq_Project"

# Display project location
echo "$PROJECT_DIR"
```

Comments improve readability and make scripts easier to maintain.

The first line, `#!/usr/bin/env bash`, is called the shebang. It tells the operating system which interpreter should execute the script.

---

## 7. Using loops in Bash

Loops allow a command to be repeated for multiple files or samples.

This is especially useful in RNA-seq analysis.

### 7.1 A simple loop

```bash
for sample in Control_1 Control_2 Control_3
do
    echo "Processing $sample"
done
```

The loop processes each sample name one at a time.

### 7.2 Loop through FASTQ files

Suppose the raw data directory contains:

```text
Control_1_R1.fastq.gz
Control_1_R2.fastq.gz
Control_2_R1.fastq.gz
Control_2_R2.fastq.gz
Treated_1_R1.fastq.gz
Treated_1_R2.fastq.gz
```

To process only R1 files:

```bash
for file in data/raw/*_R1.fastq.gz
do
    echo "Processing $file"
done
```

The wildcard `*` matches the variable part of the file name.

### 7.3 Extract the sample name

```bash
for file in data/raw/*_R1.fastq.gz
do
    sample=$(basename "$file" _R1.fastq.gz)

    echo "Sample: $sample"
done
```

The `basename` command removes the directory path and the specified suffix.

For example:

```text
data/raw/Control_1_R1.fastq.gz
```

becomes:

```text
Control_1
```

---

## 8. Automating FastQC for multiple samples

Instead of running FastQC separately for each file, use a loop.

Create:

```bash
nano scripts/01_run_fastqc.sh
```

Enter:

```bash
#!/usr/bin/env bash

set -euo pipefail

PROJECT_DIR="$HOME/Bulk_RNAseq_Project"

RAW_DIR="$PROJECT_DIR/data/raw"

QC_DIR="$PROJECT_DIR/results/01_raw_qc"

LOG_DIR="$PROJECT_DIR/logs"

mkdir -p "$QC_DIR" "$LOG_DIR"

echo "Starting FastQC analysis"

for file in "$RAW_DIR"/*.fastq.gz
do
    echo "Processing: $file"

    fastqc "$file" \
        --outdir "$QC_DIR" \
        >> "$LOG_DIR/fastqc.log" 2>&1

done

echo "FastQC analysis completed"
```

Make the script executable:

```bash
chmod +x scripts/01_run_fastqc.sh
```

Run:

```bash
./scripts/01_run_fastqc.sh
```

### What happens?

1. The project directory is defined.
2. Raw FASTQ files are located.
3. An output directory is created.
4. Each FASTQ file is processed using FastQC.
5. Output files are saved in the QC directory.
6. Command output and errors are recorded in a log.

### Important note

If there are no matching FASTQ files, a simple wildcard loop can behave unexpectedly. For a more robust script, enable:

```bash
shopt -s nullglob
```

Then check whether files were found:

```bash
files=("$RAW_DIR"/*.fastq.gz)

if (( ${#files[@]} == 0 )); then
    echo "No FASTQ files found in $RAW_DIR"
    exit 1
fi
```

---

## 9. Conditions in Bash

Conditions allow scripts to make decisions.

The `if` statement is commonly used to check whether files or directories exist.

### 9.1 Check whether a file exists

```bash
file="data/raw/Control_1_R1.fastq.gz"

if [[ -f "$file" ]]; then
    echo "File exists"
else
    echo "File not found"
fi
```

### 9.2 Check whether a directory exists

```bash
if [[ -d "results/01_raw_qc" ]]; then
    echo "QC directory exists"
else
    echo "QC directory does not exist"
fi
```

### Common condition operators

| Operator | Meaning |
|---|---|
| `-f` | File exists |
| `-d` | Directory exists |
| `-e` | File or directory exists |
| `-r` | File is readable |
| `-w` | File is writable |
| `-x` | File is executable |

### 9.3 Check whether a command is available

```bash
if command -v fastqc >/dev/null 2>&1; then
    echo "FastQC is installed"
else
    echo "FastQC is not installed"
    exit 1
fi
```

This prevents a script from continuing when a required tool is unavailable.

---

## 10. Automating Cutadapt for paired-end samples

Paired-end data contain two FASTQ files for each sample.

The script must identify the R1 and R2 files belonging to the same sample.

Create:

```bash
nano scripts/02_run_cutadapt.sh
```

Enter:

```bash
#!/usr/bin/env bash

set -euo pipefail

PROJECT_DIR="$HOME/Bulk_RNAseq_Project"

RAW_DIR="$PROJECT_DIR/data/raw"

TRIM_DIR="$PROJECT_DIR/results/02_trimmed_reads"

LOG_DIR="$PROJECT_DIR/logs"

mkdir -p "$TRIM_DIR" "$LOG_DIR"

R1_ADAPTER="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"

R2_ADAPTER="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

shopt -s nullglob

R1_FILES=("$RAW_DIR"/*_R1.fastq.gz)

if (( ${#R1_FILES[@]} == 0 )); then
    echo "No R1 FASTQ files found"
    exit 1
fi

for R1 in "${R1_FILES[@]}"
do

    sample=$(basename "$R1" _R1.fastq.gz)

    R2="$RAW_DIR/${sample}_R2.fastq.gz"

    if [[ ! -f "$R2" ]]; then
        echo "Missing R2 file for $sample"
        exit 1
    fi

    echo "Trimming sample: $sample"

    cutadapt \
        -a "$R1_ADAPTER" \
        -A "$R2_ADAPTER" \
        -q 20 \
        -m 30 \
        -o "$TRIM_DIR/${sample}_R1_trimmed.fastq.gz" \
        -p "$TRIM_DIR/${sample}_R2_trimmed.fastq.gz" \
        "$R1" \
        "$R2" \
        > "$LOG_DIR/${sample}_cutadapt.log" 2>&1

done

echo "Trimming completed for all samples"
```

### How this script works

1. Finds all R1 FASTQ files.
2. Extracts the sample name.
3. Locates the matching R2 file.
4. Checks whether R2 exists.
5. Runs Cutadapt on the paired-end files.
6. Saves trimmed files.
7. Saves a separate log for each sample.

**Important:** The adapter sequences are examples. Use the correct sequences for your library preparation protocol. The script also assumes the exact file naming convention shown above.

---

## 11. Automating STAR alignment

Once trimming and post-trimming QC are complete, alignment can be automated.

Create:

```bash
nano scripts/03_run_star.sh
```

Enter:

```bash
#!/usr/bin/env bash

set -euo pipefail

PROJECT_DIR="$HOME/Bulk_RNAseq_Project"

TRIM_DIR="$PROJECT_DIR/results/02_trimmed_reads"

ALIGN_DIR="$PROJECT_DIR/results/04_alignment"

LOG_DIR="$PROJECT_DIR/logs"

GENOME_DIR="$PROJECT_DIR/reference/STAR_index"

mkdir -p "$ALIGN_DIR" "$LOG_DIR"

THREADS=8

shopt -s nullglob

R1_FILES=("$TRIM_DIR"/*_R1_trimmed.fastq.gz)

if (( ${#R1_FILES[@]} == 0 )); then
    echo "No trimmed R1 files found"
    exit 1
fi

for R1 in "${R1_FILES[@]}"
do

    sample=$(basename "$R1" _R1_trimmed.fastq.gz)

    R2="$TRIM_DIR/${sample}_R2_trimmed.fastq.gz"

    if [[ ! -f "$R2" ]]; then
        echo "Missing R2 file for $sample"
        exit 1
    fi

    echo "Aligning sample: $sample"

    STAR \
        --runThreadN "$THREADS" \
        --genomeDir "$GENOME_DIR" \
        --readFilesIn "$R1" "$R2" \
        --readFilesCommand zcat \
        --outFileNamePrefix "$ALIGN_DIR/${sample}_" \
        --outSAMtype BAM SortedByCoordinate \
        > "$LOG_DIR/${sample}_STAR.log" 2>&1

done

echo "STAR alignment completed"
```

### Important STAR outputs

For each sample, STAR generates files such as:

```text
Control_1_Aligned.sortedByCoord.out.bam
Control_1_Log.final.out
Control_1_Log.out
Control_1_SJ.out.tab
```

The alignment log should be reviewed to confirm that each sample was processed successfully.

---

## 12. Functions in Bash

A function is a reusable block of commands.

Functions help organise scripts and reduce repeated code.

Example:

```bash
check_tool() {

    tool="$1"

    if command -v "$tool" >/dev/null 2>&1; then
        echo "$tool is available"
    else
        echo "$tool is not installed"
        exit 1
    fi

}
```

Call the function:

```bash
check_tool fastqc
check_tool cutadapt
check_tool STAR
```

### Understanding the function

- `check_tool` is the function name.
- `$1` represents the first argument passed to the function.
- `command -v` checks whether the command is available.
- `exit 1` stops the script if the tool is missing.

Functions are useful when a workflow requires several repeated checks.

---

## 13. Checking software before starting an analysis

A workflow should check that the required tools are installed before processing large datasets.

Example:

```bash
#!/usr/bin/env bash

set -euo pipefail

required_tools=(
    fastqc
    cutadapt
    STAR
    samtools
    featureCounts
)

for tool in "${required_tools[@]}"
do

    if command -v "$tool" >/dev/null 2>&1; then
        echo "$tool: available"
    else
        echo "$tool: missing"
        exit 1
    fi

done

echo "All required tools are available"
```

This is a simple software availability check.

It does not guarantee that the installed versions are compatible or that all required reference files are present.

---

## 14. Logging and error handling

Logs help identify which stage failed.

A script can record the date, command output and error messages.

### 14.1 Create a timestamped log

```bash
LOG_FILE="logs/analysis_$(date +%Y%m%d_%H%M%S).log"
```

### 14.2 Redirect output

```bash
fastqc data/raw/sample.fastq.gz \
    --outdir results/01_raw_qc/ \
    > "$LOG_FILE" 2>&1
```

### 14.3 Understand redirection

| Syntax | Meaning |
|---|---|
| `>` | Redirect standard output and overwrite file |
| `>>` | Append standard output |
| `2>` | Redirect error messages |
| `2>&1` | Redirect errors to the same destination as standard output |

### 14.4 Check the exit status

```bash
samtools quickcheck sample.bam

echo $?
```

A return code of `0` usually indicates success.

A non-zero return code indicates that the command encountered an error.

### Important principle

`set -euo pipefail` helps catch many script failures, but it is not a complete error-management system.

Always inspect logs and verify expected output files.

---

## 15. Avoiding common automation mistakes

| Mistake | Why it matters | Prevention |
|---|---|---|
| Incorrect file naming | R1 and R2 may be mismatched | Use consistent naming |
| Missing paired FASTQ | Alignment or trimming fails | Check both files exist |
| Incorrect directory | Output is written to the wrong location | Define directory variables |
| Incorrect adapter sequence | Useful reads may be removed | Verify library preparation details |
| Missing software | Script stops unexpectedly | Check required tools first |
| Overwriting raw files | Original data may be lost | Keep raw and processed directories separate |
| Ignoring logs | Errors remain unnoticed | Review logs after execution |
| Too many threads | System resources may be exhausted | Select an appropriate thread count |
| Running incomplete samples | Results may be missing | Compare expected and processed sample lists |

---

## 16. Important limitations of simple Bash scripts

Bash is useful for small and straightforward workflows.

However, large RNA-seq projects can involve:

- Many samples.
- Complex dependencies.
- Parallel processing.
- Resource management.
- Restarting failed steps.
- Tracking intermediate files.
- Reproducible software environments.

For more complex workflows, workflow management systems are useful.

Examples include:

| Workflow manager | Main purpose |
|---|---|
| Snakemake | Rule-based workflow management |
| Nextflow | Reproducible and scalable pipelines |
| CWL | Common Workflow Language for portable workflows |

These systems can manage dependencies, execution order, parallelisation and restarting incomplete analyses.

Bash remains useful for understanding the commands that run inside these workflows.

---

## 17. Practical exercise

Create a simple Bash script that checks all raw FASTQ files and reports their file names and sizes.

Create the script:

```bash
nano scripts/04_check_fastq_files.sh
```

Enter:

```bash
#!/usr/bin/env bash

set -euo pipefail

RAW_DIR="$HOME/Bulk_RNAseq_Project/data/raw"

shopt -s nullglob

FASTQ_FILES=("$RAW_DIR"/*.fastq.gz)

if (( ${#FASTQ_FILES[@]} == 0 )); then
    echo "No FASTQ files found"
    exit 1
fi

echo "FASTQ files found:"
echo "-------------------"

for file in "${FASTQ_FILES[@]}"
do

    echo "File: $(basename "$file")"

    echo "Size: $(du -h "$file" | cut -f1)"

    echo "-------------------"

done
```

Make it executable:

```bash
chmod +x scripts/04_check_fastq_files.sh
```

Run:

```bash
./scripts/04_check_fastq_files.sh
```

### Expected behaviour

The script should:

1. Locate FASTQ files.
2. Check whether any files exist.
3. Display each file name.
4. Display its file size.
5. Stop with an informative message if no files are found.

The exact output depends on the files present in your project directory.

---

## 18. Chapter summary

Bash scripting allows repetitive RNA-seq analysis tasks to be automated.

Important concepts include:

- Variables.
- Comments.
- Loops.
- Conditions.
- Functions.
- File and directory checks.
- Command availability checks.
- Logging.
- Error handling.

These concepts can be used to automate tools such as FastQC, Cutadapt, STAR and Samtools.

Simple scripts are a useful introduction to automation. Larger and more complex workflows may benefit from dedicated workflow management systems.

---

## 19. Further reading and documentation

- [GNU Bash Reference Manual](https://www.gnu.org/software/bash/manual/)
- [GNU Coreutils](https://www.gnu.org/software/coreutils/manual/)
- [Snakemake documentation](https://snakemake.readthedocs.io/)
- [Nextflow documentation](https://www.nextflow.io/docs/latest/)
- [Common Workflow Language](https://www.commonwl.org/)

---

## 20. Completion checklist

- [ ] Understand what Bash scripting is.
- [ ] Create and execute a Bash script.
- [ ] Use variables and comments.
- [ ] Understand `for` loops.
- [ ] Use conditions to check files and directories.
- [ ] Automate FastQC across multiple files.
- [ ] Understand paired-end file matching.
- [ ] Automate Cutadapt and STAR using loops.
- [ ] Create and use Bash functions.
- [ ] Save logs and check exit statuses.
- [ ] Understand the role of workflow management systems.
