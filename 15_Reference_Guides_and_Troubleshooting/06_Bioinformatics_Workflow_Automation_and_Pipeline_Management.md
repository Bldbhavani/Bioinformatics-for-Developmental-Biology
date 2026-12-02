
# Chapter 06 — Bioinformatics Workflow Automation and Pipeline Management

## 1. Introduction

Bioinformatics analyses often involve multiple steps that must be performed in a particular order.

For example, a bulk RNA-seq workflow may involve:

1. Downloading sequencing data.
2. Checking FASTQ file quality.
3. Trimming adapters and low-quality bases.
4. Aligning reads to a reference genome.
5. Sorting and indexing BAM files.
6. Quantifying gene-level reads.
7. Performing differential expression analysis.
8. Visualising and interpreting results.

Running every command manually can become repetitive and time-consuming, especially when analysing multiple samples.

Workflow automation helps organise and execute these steps systematically.

This chapter introduces:

- Shell scripting.
- Batch processing.
- Workflow dependencies.
- Input and output management.
- Logging and error handling.
- Workflow automation tools.
- Snakemake.
- Nextflow.
- Reproducible pipeline management.
- Common automation errors.

---

# PART I — UNDERSTANDING WORKFLOW AUTOMATION

## 2. What Is a Bioinformatics Workflow?

A bioinformatics workflow is an organised sequence of computational steps used to process and analyse biological data.

Each step receives input, performs an operation and produces output.

### Example: Bulk RNA-seq workflow

```text
Raw FASTQ files
       |
       v
Quality Control
       |
       v
Read Trimming
       |
       v
Post-trimming QC
       |
       v
Genome Alignment
       |
       v
BAM Sorting and Indexing
       |
       v
Gene Quantification
       |
       v
Count Matrix
       |
       v
Differential Expression
       |
       v
Visualisation and Interpretation
```

Each stage depends on the successful completion of earlier stages.

### Why automate workflows?

Automation helps to:

- Reduce repetitive manual work.
- Apply consistent commands across samples.
- Reduce accidental differences between samples.
- Manage dependencies between analysis steps.
- Detect failures.
- Record execution information.
- Reproduce previous analyses.
- Scale workflows to larger datasets.

Automation does not guarantee scientific correctness. Input data, software parameters and analysis assumptions must still be checked.

---

## 3. Workflow Components

A computational workflow commonly contains the following components.

| Component | Description | Example |
|---|---|---|
| Input | Data supplied to a process | FASTQ files |
| Process | Operation performed on input | Read trimming |
| Output | Result generated | Trimmed FASTQ |
| Dependency | Earlier step required by another step | Alignment requires trimmed reads |
| Parameter | Setting controlling a process | Number of threads |
| Metadata | Information describing samples | Condition and sample ID |
| Log | Record of execution | FastQC log |
| Configuration | Central location for settings | YAML file |
| Pipeline | Connected collection of processes | RNA-seq workflow |

### Example

A trimming process can be represented as:

```text
Input:
sample_R1.fastq.gz
sample_R2.fastq.gz

Process:
Cutadapt

Parameters:
Adapter sequences
Quality threshold
Minimum read length

Output:
sample_R1_trimmed.fastq.gz
sample_R2_trimmed.fastq.gz
```

The alignment process can then use the trimmed files.

---

# PART II — SHELL SCRIPTING

## 4. What Is a Shell Script?

A shell script is a text file containing commands that can be executed together.

Instead of entering commands individually, a script allows them to run in sequence.

Shell scripts are particularly useful for:

- File management.
- Quality control.
- Batch processing.
- Running command-line tools.
- Creating directories.
- Organising results.
- Repeating analyses.

Bash is a commonly used shell in Ubuntu.

---

## 5. Creating a Basic Bash Script

### Step 1: Create a script file

```bash
nano hello.sh
```

### Step 2: Write the script

```bash
#!/bin/bash

echo "Starting bioinformatics workflow"

pwd

echo "Workflow completed"
```

### Step 3: Save the file

In Nano:

- Press `Ctrl + O` to save.
- Press `Enter` to confirm.
- Press `Ctrl + X` to exit.

### Step 4: Add execution permission

```bash
chmod u+x hello.sh
```

### Step 5: Run the script

```bash
./hello.sh
```

Alternatively:

```bash
bash hello.sh
```

### Understanding the script

| Element | Meaning |
|---|---|
| `#!/bin/bash` | Specifies the Bash interpreter |
| `echo` | Displays text |
| `pwd` | Displays current directory |
| `chmod` | Changes file permissions |
| `./hello.sh` | Runs the script from the current directory |

---

## 6. Using Variables in Bash

Variables store values that can be reused.

### Example

```bash
#!/bin/bash

SAMPLE="Sample_01"

echo "Processing $SAMPLE"
```

Output:

```text
Processing Sample_01
```

### Using directory variables

```bash
#!/bin/bash

PROJECT_DIR="$HOME/RNAseq_Project"

DATA_DIR="$PROJECT_DIR/data"

RESULTS_DIR="$PROJECT_DIR/results"

echo "$PROJECT_DIR"
echo "$DATA_DIR"
echo "$RESULTS_DIR"
```

### Why use variables?

Variables make scripts easier to modify.

If the project directory changes, update the variable instead of changing every command.

### Important syntax

Correct:

```bash
SAMPLE="Sample_01"
echo "$SAMPLE"
```

Incorrect:

```bash
SAMPLE = "Sample_01"
```

Bash does not allow spaces around the assignment operator.

---

## 7. Using Loops for Batch Processing

A loop repeats a command for multiple files or samples.

### Example: Process multiple FASTQ files

```bash
#!/bin/bash

for file in *.fastq.gz
do
    echo "Processing $file"

    fastqc "$file" --outdir qc_results
done
```

This runs FastQC on every matching compressed FASTQ file in the current directory.

Create the output directory first:

```bash
mkdir -p qc_results
```

### Understanding the loop

| Syntax | Meaning |
|---|---|
| `for` | Starts a loop |
| `file` | Variable holding the current filename |
| `in` | Specifies the collection to process |
| `*.fastq.gz` | Matches compressed FASTQ filenames |
| `do` | Starts the commands |
| `done` | Ends the loop |

### Safer version when no input files are present

```bash
#!/bin/bash

shopt -s nullglob

files=( *.fastq.gz )

if (( ${#files[@]} == 0 )); then
    echo "No FASTQ files found"
    exit 1
fi

mkdir -p qc_results

for file in "${files[@]}"
do
    echo "Processing $file"

    fastqc "$file" --outdir qc_results
done
```

This prevents the script from treating an unmatched wildcard as a literal filename.

---

## 8. Using Conditions in Bash

Conditions allow scripts to make decisions.

### Example: Check whether a file exists

```bash
#!/bin/bash

FILE="sample.fastq.gz"

if [[ -f "$FILE" ]]; then
    echo "Input file exists"
else
    echo "Input file not found"
fi
```

### Example: Check whether a directory exists

```bash
if [[ -d "results" ]]; then
    echo "Results directory exists"
else
    mkdir -p results
fi
```

### Common Bash tests

| Test | Meaning |
|---|---|
| `-f` | File exists and is a regular file |
| `-d` | Directory exists |
| `-e` | Path exists |
| `-r` | File is readable |
| `-w` | File is writable |
| `-x` | File is executable |

Conditions help prevent scripts from running with missing inputs or invalid output locations.

---

## 9. Adding Error Handling to Bash Scripts

A script should not silently continue after an important command fails.

### Basic error handling

```bash
#!/bin/bash

set -e

echo "Starting analysis"

fastqc sample.fastq.gz --outdir qc_results

echo "FastQC completed"
```

`set -e` makes Bash exit in many situations when a command fails.

However, it has exceptions, particularly in conditional tests and certain command lists. It is not a replacement for explicit error checking.

### A more controlled example

```bash
#!/bin/bash

set -euo pipefail

INPUT="sample.fastq.gz"
OUTPUT_DIR="qc_results"

if [[ ! -f "$INPUT" ]]; then
    echo "ERROR: Input file not found: $INPUT" >&2
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

fastqc "$INPUT" --outdir "$OUTPUT_DIR"

echo "Quality control completed successfully"
```

### Understanding the options

| Option | Purpose |
|---|---|
| `-e` | Exit on many unhandled command failures |
| `-u` | Treat unset variables as errors |
| `-o pipefail` | Return a pipeline failure if a command in the pipeline fails |

### Important considerations

Some commands are expected to return non-zero statuses under normal conditions.

When using strict error handling, test the script carefully and handle expected failures explicitly.

---

# PART III — AUTOMATING BIOINFORMATICS TASKS

## 10. Automating Quality Control

FastQC can be run on multiple sequencing files using a shell script.

### Example project structure

```text
RNAseq_Project/
│
├── data/
│   └── raw/
│       ├── Sample_01_R1.fastq.gz
│       ├── Sample_01_R2.fastq.gz
│       ├── Sample_02_R1.fastq.gz
│       └── Sample_02_R2.fastq.gz
│
├── scripts/
│
└── results/
```

### Create the script

```bash
nano run_fastqc.sh
```

### Script

```bash
#!/bin/bash

set -euo pipefail

INPUT_DIR="data/raw"
OUTPUT_DIR="results/fastqc"

mkdir -p "$OUTPUT_DIR"

shopt -s nullglob

FILES=( "$INPUT_DIR"/*.fastq.gz )

if (( ${#FILES[@]} == 0 )); then
    echo "No FASTQ files found in $INPUT_DIR" >&2
    exit 1
fi

for FILE in "${FILES[@]}"
do
    echo "Running FastQC on $FILE"

    fastqc "$FILE" --outdir "$OUTPUT_DIR"
done

echo "All FastQC jobs completed"
```

### Run

```bash
chmod u+x run_fastqc.sh

./run_fastqc.sh
```

### Check results

```bash
ls -lh results/fastqc
```

Expected output types include:

- FastQC HTML reports.
- FastQC ZIP archives.

Inspect the HTML reports to evaluate sequencing quality.

---

## 11. Automating Paired-End Read Trimming

Paired-end sequencing generates two read files for each sample.

For example:

```text
Sample_01_R1.fastq.gz
Sample_01_R2.fastq.gz
```

R1 and R2 represent the two sequencing directions.

The files must remain correctly paired during trimming.

### Example using Cutadapt

The following script illustrates paired-end batch processing.

```bash
#!/bin/bash

set -euo pipefail

INPUT_DIR="data/raw"
OUTPUT_DIR="results/trimmed"

mkdir -p "$OUTPUT_DIR"

shopt -s nullglob

R1_FILES=( "$INPUT_DIR"/*_R1.fastq.gz )

if (( ${#R1_FILES[@]} == 0 )); then
    echo "No R1 FASTQ files found" >&2
    exit 1
fi

for R1 in "${R1_FILES[@]}"
do
    SAMPLE=$(basename "$R1" _R1.fastq.gz)

    R2="$INPUT_DIR/${SAMPLE}_R2.fastq.gz"

    if [[ ! -f "$R2" ]]; then
        echo "Missing R2 file for $SAMPLE" >&2
        exit 1
    fi

    cutadapt \
        -o "$OUTPUT_DIR/${SAMPLE}_R1_trimmed.fastq.gz" \
        -p "$OUTPUT_DIR/${SAMPLE}_R2_trimmed.fastq.gz" \
        "$R1" \
        "$R2"

done
```

### Important considerations

This example assumes:

- Paired-end files use the `_R1.fastq.gz` and `_R2.fastq.gz` naming convention.
- The corresponding R2 file has exactly the expected name.
- Cutadapt is installed and available in PATH.

No adapter sequences or quality thresholds are specified here. Add protocol-appropriate options after checking the library preparation and adapter sequences.

Check Cutadapt's report for each sample.

Documentation:

https://cutadapt.readthedocs.io/

---

## 12. Automating Software Version Recording

Software versions should be recorded before or during an analysis.

### Example script

```bash
#!/bin/bash

set -u

OUTPUT="software_versions.txt"

{
    echo "Software version report"
    date
    echo

    echo "FastQC:"
    fastqc --version || true

    echo
    echo "SAMtools:"
    samtools --version || true

    echo
    echo "STAR:"
    STAR --version || true

    echo
    echo "Python:"
    python --version || true

    echo
    echo "R:"
    R --version || true

} > "$OUTPUT" 2>&1

echo "Version report saved to $OUTPUT"
```

This script allows the report to be created even if one of the listed tools is unavailable.

A missing tool will still be visible in the report.

---

# PART IV — WORKFLOW DEPENDENCIES

## 13. What Are Workflow Dependencies?

A dependency is a requirement that must be satisfied before a process can run.

In a sequencing workflow, one process may depend on the output of an earlier process.

### Example

```text
FASTQ files
     |
     v
FastQC
     |
     v
Trimmed FASTQ files
     |
     v
Alignment
     |
     v
Sorted BAM files
     |
     v
Gene counts
```

Alignment cannot begin until the required trimmed FASTQ files are available.

Similarly, gene quantification may require an appropriate alignment output and matching annotation file.

### Why dependencies matter

Dependencies help:

- Define the correct processing order.
- Prevent premature execution.
- Avoid missing input files.
- Manage intermediate outputs.
- Restart failed workflows from the appropriate stage.

### Dependency graph

A workflow can be represented as a directed graph.

```text
              Raw FASTQ
                  |
          +-------+-------+
          |               |
        FastQC         Trimming
                          |
                     Trimmed FASTQ
                          |
                      Alignment
                          |
                      Sorted BAM
                          |
                    Gene Counts
                          |
                 Differential Analysis
```

Some steps can run independently, while others must wait for earlier outputs.

---

## 14. Sequential and Parallel Processing

### Sequential processing

Steps run one after another.

```text
Step 1
  |
  v
Step 2
  |
  v
Step 3
  |
  v
Step 4
```

Example:

- Trim reads.
- Align reads.
- Sort alignments.
- Quantify genes.

### Parallel processing

Independent tasks can run at the same time.

For example, FastQC can process several independent FASTQ files concurrently.

```text
            FASTQ files
                 |
        +--------+--------+
        |        |        |
     Sample 1 Sample 2 Sample 3
        |        |        |
     FastQC   FastQC   FastQC
        |        |        |
        +--------+--------+
                 |
          Combined review
```

### Important considerations

Parallel processing can reduce runtime, but it also increases resource usage.

Consider:

- Available CPU cores.
- RAM.
- Disk throughput.
- Temporary storage.
- Software-specific thread requirements.

Do not allocate every available CPU core to multiple simultaneous tools without checking their combined resource requirements.

---

# PART V — WORKFLOW MANAGEMENT TOOLS

## 15. Introduction to Workflow Managers

A workflow manager coordinates multiple analysis steps.

Instead of manually running each command, the workflow manager uses defined rules or processes to determine:

- Which commands should run.
- Which inputs are required.
- Which outputs are expected.
- What must run first.
- Which tasks can run in parallel.
- Which steps need to be repeated after a failure.

Common workflow managers include:

| Tool | Main approach |
|---|---|
| Snakemake | Rule-based workflow management |
| Nextflow | Process-based workflow management |
| CWL | Common Workflow Language |
| WDL | Workflow Description Language |
| Galaxy | Web-based workflow platform |

This chapter introduces Snakemake and Nextflow as practical examples.

---

## 16. Snakemake

Snakemake is a workflow management system that uses Python-like syntax to define rules.

It is commonly used in bioinformatics.

Documentation:

https://snakemake.readthedocs.io/

### Main concepts

- Workflow: complete analysis.
- Rule: one processing step.
- Input: files required by a rule.
- Output: files generated by a rule.
- Shell: command executed by the rule.
- Wildcard: variable part of a filename.

### Example workflow

Suppose FastQC reports must be generated for two FASTQ files.

Create a file named:

```text
Snakefile
```

Example:

```python
SAMPLES = ["Sample_01", "Sample_02"]

rule all:
    input:
        expand(
            "results/fastqc/{sample}_R1_fastqc.html",
            sample=SAMPLES
        )

rule fastqc:
    input:
        "data/raw/{sample}_R1.fastq.gz"
    output:
        html="results/fastqc/{sample}_R1_fastqc.html",
        zip="results/fastqc/{sample}_R1_fastqc.zip"
    shell:
        """
        fastqc {input} --outdir results/fastqc
        """
```

### Understanding the workflow

`SAMPLES` contains the sample identifiers.

`rule all` specifies the final outputs required.

`rule fastqc` defines how to create each FastQC report.

`{sample}` is a wildcard representing a sample name.

Snakemake identifies which rule can generate the requested output.

### Run a dry run

```bash
snakemake -n
```

A dry run displays the planned jobs without executing the commands.

### Execute the workflow

```bash
snakemake --cores 2
```

### Important considerations

- Create the required input and output directories.
- The sample names must match the input filenames.
- FastQC must be installed in the active environment.
- The rule's declared outputs must match the filenames generated by the tool.
- Check the Snakemake version and syntax documentation for your installed release.

The example demonstrates basic rule construction rather than a complete production pipeline.

---

## 17. Snakemake Configuration Files

Configuration files keep workflow parameters separate from the rules.

A YAML configuration file can contain sample names and analysis settings.

Example:

```yaml
samples:
  - Sample_01
  - Sample_02

threads: 2

input_dir: data/raw

output_dir: results/fastqc
```

The workflow can read the configuration:

```python
configfile: "config.yaml"

SAMPLES = config["samples"]

THREADS = config["threads"]

INPUT_DIR = config["input_dir"]

OUTPUT_DIR = config["output_dir"]
```

Using configuration files makes workflows easier to customise.

For example, the sample list can be changed without rewriting the rules.

---

## 18. Nextflow

Nextflow is a workflow management system designed to execute computational pipelines across different computing environments.

It uses processes and channels to organise data flow.

Documentation:

https://www.nextflow.io/docs/latest/

### Main concepts

| Concept | Description |
|---|---|
| Workflow | Overall analysis |
| Process | Individual computational task |
| Channel | Transfers data between processes |
| Input | Data received by a process |
| Output | Data produced by a process |
| Executor | System responsible for running tasks |
| Configuration | Defines execution settings |

### Basic Nextflow process

Create a file:

```text
main.nf
```

Example:

```groovy
process sayHello {

    input:
    val sample

    output:
    stdout

    script:
    """
    echo "Processing ${sample}"
    """
}

workflow {

    samples = Channel.of(
        'Sample_01',
        'Sample_02'
    )

    sayHello(samples)
}
```

### Run the workflow

```bash
nextflow run main.nf
```

The workflow sends two sample identifiers to the process.

The process prints a message for each sample.

### Important considerations

- Nextflow must be installed and available in PATH.
- Java is required by standard Nextflow installations.
- Process syntax and configuration depend on the Nextflow version.
- A real sequencing workflow requires appropriate input files, tools and parameters.

---

## 19. Snakemake vs Nextflow

Both tools can manage complex bioinformatics workflows.

| Feature | Snakemake | Nextflow |
|---|---|---|
| Workflow definition | Rules | Processes and workflows |
| Main language | Python-like syntax | Groovy-based DSL |
| Data organisation | File-based dependencies | Channels and processes |
| Parallel execution | Supported | Supported |
| Local execution | Supported | Supported |
| Cluster execution | Supported | Supported |
| Containers | Supported | Supported |
| Reproducibility | Supported | Supported |

### Which should be used?

The choice depends on:

- Existing laboratory workflows.
- Team experience.
- Pipeline requirements.
- Computing infrastructure.
- Container and cloud requirements.
- Software ecosystem.

Neither tool is universally better.

The important principle is to define workflows clearly and make them reproducible.

---

# PART VI — CONTAINERS AND COMPUTATIONAL PORTABILITY

## 20. What Are Containers?

Containers package software and its dependencies into a standardised environment.

They help software run more consistently across different systems.

Common container technologies include:

- Docker.
- Apptainer.
- Singularity.

### Why containers are useful

They can reduce problems involving:

- Software version differences.
- Dependency conflicts.
- Operating system differences.
- Reinstallation on another machine.

### Important distinction

A container is not the same as a virtual machine.

Containers share the host operating system kernel, whereas virtual machines run their own operating systems.

### Bioinformatics applications

Containers can package:

- FastQC.
- STAR.
- SAMtools.
- MultiQC.
- R analysis environments.
- Python analysis environments.

### Documentation

Docker:

https://docs.docker.com/

Apptainer:

https://apptainer.org/docs/

---

## 21. Running a Containerised Tool

A container image contains the software and its required dependencies.

A general Docker command has the following structure:

```bash
docker run IMAGE_NAME COMMAND
```

For bioinformatics, input and output directories must be made accessible to the container.

Example using a FastQC image:

```bash
docker run --rm \
    -v "$PWD/data:/data" \
    -v "$PWD/results:/results" \
    IMAGE_NAME \
    fastqc /data/sample.fastq.gz --outdir /results
```

`IMAGE_NAME` must be replaced with a verified image name and tag from a trusted source.

### Explanation

- `docker run` starts a container.
- `--rm` removes the stopped container.
- `-v` mounts a host directory inside the container.
- `/data` is the container input directory.
- `/results` is the container output directory.

### Important considerations

- The image must contain the required executable.
- The image version should be recorded.
- Input and output paths must be mounted correctly.
- File permissions must allow the container to access the data.
- Do not use unverified images for important analyses.

---

# PART VII — LOGGING AND ERROR HANDLING IN WORKFLOWS

## 22. Why Workflow Logs Matter

Logs record what happened during each analysis step.

They help identify:

- Failed commands.
- Software errors.
- Missing input files.
- Parameter settings.
- Runtime problems.
- Unexpected warnings.

### Save a command log

```bash
fastqc sample.fastq.gz \
    --outdir results/fastqc \
    2>&1 | tee logs/fastqc.log
```

Create the log directory first:

```bash
mkdir -p logs
```

### Save a workflow log

For a shell script:

```bash
./run_fastqc.sh 2>&1 | tee logs/run_fastqc.log
```

### Important pipeline consideration

If the shell script itself is piped into `tee`, the script's exit status may not automatically become the pipeline exit status.

Use:

```bash
set -o pipefail
```

or enable it in the calling shell before executing the pipeline.

### Record execution time

```bash
time fastqc sample.fastq.gz --outdir results/fastqc
```

This reports execution time and resource usage information provided by the shell's `time` command.

---

## 23. Resuming Failed Workflows

Large workflows may fail after processing several samples.

Restarting every completed step can waste computational resources.

Workflow managers can often identify completed outputs and execute only the missing or outdated tasks.

### Snakemake

```bash
snakemake --cores 2
```

Snakemake determines which outputs need to be generated based on the workflow rules and existing files.

### Nextflow

```bash
nextflow run main.nf -resume
```

Nextflow can reuse eligible cached task results when resuming a workflow.

### Important considerations

A workflow should not reuse an output simply because a file with the expected name exists.

Check:

- Whether the file is complete.
- Whether the command succeeded.
- Whether inputs have changed.
- Whether software versions have changed.
- Whether parameters have changed.

Use workflow-manager caching and output validation appropriately.

---

# PART VIII — WORKFLOW AUTOMATION BEST PRACTICES

## 24. Organising an Automated Project

A clean project structure helps maintain workflows.

Example:

```text
RNAseq_Project/
│
├── data/
│   ├── raw/
│   └── processed/
│
├── reference/
│   ├── genome/
│   └── annotation/
│
├── scripts/
│
├── workflow/
│   ├── Snakefile
│   └── config.yaml
│
├── environment/
│   └── environment.yml
│
├── results/
│   ├── fastqc/
│   ├── trimmed/
│   ├── alignment/
│   └── counts/
│
├── logs/
│
└── README.md
```

### Recommended practices

1. Keep raw input data unchanged.
2. Store scripts separately from results.
3. Use descriptive filenames.
4. Keep sample metadata in a structured file.
5. Store parameters in configuration files.
6. Record software versions.
7. Save logs for important processing steps.
8. Use separate directories for intermediate and final results.
9. Test workflows on small datasets.
10. Validate outputs before continuing to the next stage.

---

## 25. Common Workflow Automation Errors

### Error 1: Input file not found

Possible causes:

- Incorrect directory.
- Incorrect filename.
- Missing input data.
- Incorrect working directory.

Check:

```bash
pwd
ls -lh data/raw/
```

### Error 2: Output directory does not exist

Create it:

```bash
mkdir -p results
```

### Error 3: Script has no execution permission

Check:

```bash
ls -l run_fastqc.sh
```

Add permission:

```bash
chmod u+x run_fastqc.sh
```

### Error 4: Command not found inside a script

Check:

```bash
which fastqc
```

Also verify that the correct Conda environment is active.

### Error 5: Loop processes the wrong files

Check the pattern:

```bash
ls data/raw/*.fastq.gz
```

Verify the filename convention before running the loop.

### Error 6: Paired-end samples are mismatched

Compare R1 and R2 filenames.

Do not assume that sorted filename lists are correctly paired unless their naming convention and sample identifiers have been checked.

### Error 7: Workflow stops unexpectedly

Inspect:

- Complete terminal error.
- Log files.
- Exit status.
- Input file integrity.
- Software availability.
- Memory and storage.

### Error 8: Workflow repeats completed tasks

Check:

- Declared output filenames.
- Output timestamps.
- Input dependencies.
- Workflow rules.
- Whether output files were moved or deleted.

---

# PART IX — PRACTICAL EXERCISES

## 26. Exercise 1: Create a Basic Shell Script

### Objective

Create a script that displays project information.

### Instructions

Create:

```bash
nano project_info.sh
```

Add:

```bash
#!/bin/bash

echo "Bioinformatics Project"

echo "Current directory:"
pwd

echo "Available files:"
ls -lh

echo "Current date:"
date
```

Run:

```bash
chmod u+x project_info.sh

./project_info.sh
```

### Learning outcome

Understand how several Linux commands can be combined in one script.

---

## 27. Exercise 2: Automate FASTQ File Counting

### Objective

Count the number of compressed FASTQ files in a directory.

Create:

```bash
nano count_fastq.sh
```

Add:

```bash
#!/bin/bash

INPUT_DIR="data/raw"

shopt -s nullglob

FILES=( "$INPUT_DIR"/*.fastq.gz )

echo "Number of FASTQ files: ${#FILES[@]}"
```

Run:

```bash
bash count_fastq.sh
```

### Learning outcome

Understand:

- Bash arrays.
- Wildcards.
- Variables.
- File counting.

This counts files, not sequencing reads.

---

## 28. Exercise 3: Automate FastQC

### Objective

Run FastQC on every compressed FASTQ file in a directory.

Use the script from Section 10.

Before running, verify:

```bash
which fastqc

ls data/raw/*.fastq.gz
```

Run:

```bash
bash run_fastqc.sh
```

Inspect:

```bash
ls results/fastqc/
```

### Learning outcome

Understand how shell loops can automate repetitive bioinformatics tasks.

---

## 29. Exercise 4: Create a Simple Snakemake Workflow

### Objective

Understand how workflow rules define inputs and outputs.

Create a project containing:

```text
Snakemake_Practice/
│
├── data/
│   └── raw/
│
└── Snakefile
```

Place two FASTQ files in `data/raw/`.

Create the Snakefile shown in Section 16, adjusting the sample identifiers to match the actual filenames.

Run:

```bash
snakemake -n
```

Review the planned jobs.

Then run:

```bash
snakemake --cores 2
```

### Learning outcome

Understand how Snakemake determines which rules must execute to create requested outputs.

---

# PART X — FINAL SUMMARY

## 30. Key Concepts

| Concept | Main purpose |
|---|---|
| Shell script | Automate command-line operations |
| Variable | Store reusable values |
| Loop | Process multiple files or samples |
| Condition | Control script execution |
| Error handling | Detect and respond to failures |
| Workflow dependency | Define processing order |
| Parallel processing | Run independent tasks simultaneously |
| Snakemake | Manage rule-based workflows |
| Nextflow | Manage process-based workflows |
| Container | Package software and dependencies |
| Logging | Record workflow execution |
| Configuration file | Store workflow settings |
| Resume | Continue eligible work after failure |

## 31. Final Takeaways

Bioinformatics automation transforms a collection of individual commands into an organised and repeatable analysis workflow.

For small tasks, Bash scripts are often sufficient.

For larger workflows involving multiple dependent steps, workflow managers such as Snakemake and Nextflow provide better organisation and execution control.

A reliable workflow should:

- Have clearly defined inputs and outputs.
- Use documented software versions.
- Handle errors appropriately.
- Record logs.
- Validate intermediate results.
- Avoid modifying original data.
- Be tested before processing large datasets.

Automation saves time, but quality control and biological interpretation remain essential.

---

## 32. Further Documentation

### Bash

- GNU Bash manual:
  https://www.gnu.org/software/bash/manual/

- ShellCheck:
  https://www.shellcheck.net/

### Workflow management

- Snakemake:
  https://snakemake.readthedocs.io/

- Nextflow:
  https://www.nextflow.io/docs/latest/

- Common Workflow Language:
  https://www.commonwl.org/

- Workflow Description Language:
  https://openwdl.org/

### Containers

- Docker:
  https://docs.docker.com/

- Apptainer:
  https://apptainer.org/docs/

### Bioinformatics tools

- FastQC:
  https://www.bioinformatics.babraham.ac.uk/projects/fastqc/

- Cutadapt:
  https://cutadapt.readthedocs.io/

- SAMtools:
  https://www.htslib.org/
