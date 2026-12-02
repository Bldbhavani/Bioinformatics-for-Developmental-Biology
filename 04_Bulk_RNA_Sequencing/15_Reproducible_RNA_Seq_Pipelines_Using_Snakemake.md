
# 15. Reproducible RNA-seq Pipelines Using Snakemake

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why workflow management systems are useful in bioinformatics.
- Understand the basic principles of Snakemake.
- Distinguish between a Bash script and a workflow manager.
- Understand rules, inputs, outputs, parameters and wildcards.
- Create a simple Snakemake workflow.
- Understand how Snakemake determines the execution order.
- Run a workflow in dry-run mode.
- Understand how workflow automation improves reproducibility.

---

## 2. Introduction to workflow management

Bulk RNA-seq analysis involves several connected computational steps.

For example:

1. Quality control.
2. Read trimming.
3. Post-trimming quality control.
4. Alignment.
5. Alignment quality control.
6. Gene quantification.
7. Differential expression analysis.

Each stage depends on the output of an earlier stage.

For a small experiment, Bash scripts may be sufficient.

However, larger experiments create additional challenges:

- Managing dependencies between analysis steps.
- Processing many samples.
- Running independent tasks in parallel.
- Avoiding unnecessary repeated calculations.
- Restarting incomplete analyses.
- Tracking input and output files.
- Maintaining reproducibility.

Workflow management systems help organise these processes.

### Common workflow management systems

| Tool | Description |
|---|---|
| Snakemake | Python-based, rule-driven workflow management |
| Nextflow | Workflow management designed for scalable and portable pipelines |
| CWL | Common Workflow Language for describing computational workflows |

This chapter introduces Snakemake.

---

## 3. What is Snakemake?

Snakemake is a workflow management system used to create reproducible computational pipelines.

It is particularly useful in bioinformatics because it can organise multiple tools into a connected workflow.

Snakemake uses rules to describe individual analysis steps.

Each rule defines:

- Input files.
- Output files.
- Commands or scripts.
- Optional parameters.
- Software requirements.

Snakemake uses these definitions to determine which tasks need to run and in what order.

### Example workflow

```text
FASTQ files
     |
     v
FastQC
     |
     v
Quality reports
     |
     v
Cutadapt
     |
     v
Trimmed FASTQ files
     |
     v
STAR
     |
     v
BAM files
     |
     v
featureCounts
     |
     v
Gene count matrix
```

Instead of manually executing every command, Snakemake manages the workflow based on the relationships between input and output files.

---

## 4. Bash scripts versus Snakemake

Both Bash and Snakemake can automate computational analysis, but they work differently.

| Feature | Bash | Snakemake |
|---|---|---|
| Main purpose | Execute shell commands | Manage connected workflows |
| Structure | Sequence of commands | Rules with defined inputs and outputs |
| Repeated processing | Loops | Wildcards and rules |
| Dependencies | Usually managed manually | Inferred from file dependencies |
| Parallel execution | Requires manual coordination | Built-in workflow scheduling |
| Restarting failed work | Often requires manual checks | Can reuse valid existing outputs |
| Workflow organisation | Script-based | Rule-based |
| Learning requirement | Basic shell programming | Python-like syntax and workflow concepts |

Bash remains useful because Snakemake often executes the same command-line tools that you would otherwise run manually.

---

## 5. Understanding the structure of a Snakemake workflow

A Snakemake workflow is commonly written in a file named:

```text
Snakefile
```

A simple rule looks like this:

```python
rule example:
    input:
        "data/input.txt"
    output:
        "results/output.txt"
    shell:
        "cp {input} {output}"
```

### Understanding the components

| Component | Meaning |
|---|---|
| `rule` | Defines one workflow step |
| `input` | File or files required |
| `output` | File or files produced |
| `shell` | Command executed by Snakemake |
| `{input}` | Reference to the declared input |
| `{output}` | Reference to the declared output |

The output of one rule can become the input of another rule.

This creates dependencies between workflow steps.

---

## 6. Installing Snakemake

Snakemake is commonly installed through Conda or Mamba.

Using a dedicated environment is recommended because it separates workflow software from other installed packages.

### Step 1: Check whether Conda is available

```bash
conda --version
```

If Conda is not installed, install Miniforge or another supported Conda distribution before continuing.

### Step 2: Create a Snakemake environment

```bash
conda create -n snakemake_env \
    -c conda-forge \
    -c bioconda \
    snakemake
```

### Step 3: Activate the environment

```bash
conda activate snakemake_env
```

### Step 4: Check the installation

```bash
snakemake --version
```

### Why use a separate environment?

A separate environment helps:

- Avoid package conflicts.
- Keep workflow dependencies organised.
- Reproduce software installations.
- Prevent changes to one project from affecting another.

---

## 7. Creating a Snakemake project

Create a new practice directory.

```bash
mkdir -p ~/Snakemake_RNAseq
cd ~/Snakemake_RNAseq
```

Create the directory structure:

```bash
mkdir -p data/raw
mkdir -p results
mkdir -p logs
mkdir -p workflow
```

The project will look like this:

```text
Snakemake_RNAseq/
│
├── data/
│   └── raw/
│
├── results/
│
├── logs/
│
└── workflow/
```

Create a Snakefile:

```bash
nano workflow/Snakefile
```

---

## 8. First Snakemake workflow

Before using actual sequencing data, start with a simple example.

Create a sample input file:

```bash
mkdir -p data/raw

echo "RNA-seq workflow practice" > data/raw/sample.txt
```

Enter the following in `workflow/Snakefile`:

```python
rule all:
    input:
        "results/sample_processed.txt"


rule process_sample:
    input:
        "data/raw/sample.txt"
    output:
        "results/sample_processed.txt"
    shell:
        "cp {input} {output}"
```

### Understanding the rules

**Rule 1: `rule all`**

```python
rule all:
    input:
        "results/sample_processed.txt"
```

This defines the final output expected from the workflow.

**Rule 2: `rule process_sample`**

```python
rule process_sample:
    input:
        "data/raw/sample.txt"
    output:
        "results/sample_processed.txt"
    shell:
        "cp {input} {output}"
```

This rule:

1. Reads the input file.
2. Copies it to the output location.
3. Produces the file required by `rule all`.

### Run the workflow

From the project directory:

```bash
snakemake -s workflow/Snakefile \
    --cores 1
```

Check the output:

```bash
cat results/sample_processed.txt
```

Expected content:

```text
RNA-seq workflow practice
```

This example demonstrates the relationship between inputs, outputs and rules. It does not perform biological analysis.

---

## 9. Understanding workflow execution order

Snakemake determines the order of execution by examining file dependencies.

Consider:

```python
rule all:
    input:
        "results/final.txt"


rule step_one:
    input:
        "data/input.txt"
    output:
        "results/intermediate.txt"
    shell:
        "cp {input} {output}"


rule step_two:
    input:
        "results/intermediate.txt"
    output:
        "results/final.txt"
    shell:
        "cp {input} {output}"
```

The workflow dependency is:

```text
data/input.txt
       |
       v
   step_one
       |
       v
results/intermediate.txt
       |
       v
   step_two
       |
       v
results/final.txt
```

Snakemake recognises that `step_two` requires the output of `step_one`.

Therefore, it executes the rules in the appropriate order.

The rules do not need to be written in execution order.

---

## 10. Understanding wildcards

Wildcards allow one rule to process multiple samples.

Without wildcards, a separate rule might need to be written for every sample.

For example:

```python
rule process_control_1:
    input:
        "data/raw/Control_1.fastq.gz"
    output:
        "results/Control_1.txt"
```

This approach becomes repetitive when many samples are present.

A wildcard makes the rule reusable.

### Example

```python
rule process_sample:
    input:
        "data/raw/{sample}.fastq.gz"
    output:
        "results/{sample}.txt"
    shell:
        "cp {input} {output}"
```

Here, `{sample}` is a wildcard.

If the input is:

```text
data/raw/Control_1.fastq.gz
```

Snakemake identifies:

```text
sample = Control_1
```

The corresponding output becomes:

```text
results/Control_1.txt
```

### Why are wildcards useful?

They allow the same rule to process:

- Control_1.
- Control_2.
- Control_3.
- Treated_1.
- Treated_2.
- Treated_3.

The rule is written only once.

---

## 11. Using a sample list

For a multi-sample experiment, define the sample names in the Snakefile.

Example:

```python
SAMPLES = [
    "Control_1",
    "Control_2",
    "Control_3",
    "Treated_1",
    "Treated_2",
    "Treated_3"
]
```

The final rule can request output for every sample:

```python
rule all:
    input:
        expand(
            "results/{sample}.txt",
            sample=SAMPLES
        )
```

### Understanding `expand()`

`expand()` generates a list of file names using the specified wildcard values.

For example:

```python
expand(
    "results/{sample}.txt",
    sample=SAMPLES
)
```

Produces:

```text
results/Control_1.txt
results/Control_2.txt
results/Control_3.txt
results/Treated_1.txt
results/Treated_2.txt
results/Treated_3.txt
```

This is a convenient way to define the expected final outputs for multiple samples.

---

## 12. Creating a multi-sample practice workflow

Create some example input files:

```bash
mkdir -p data/raw
```

```bash
for sample in Control_1 Control_2 Treated_1 Treated_2
do
    echo "Data for $sample" > "data/raw/${sample}.txt"
done
```

Replace the contents of `workflow/Snakefile` with:

```python
SAMPLES = [
    "Control_1",
    "Control_2",
    "Treated_1",
    "Treated_2"
]


rule all:
    input:
        expand(
            "results/{sample}_processed.txt",
            sample=SAMPLES
        )


rule process_sample:
    input:
        "data/raw/{sample}.txt"
    output:
        "results/{sample}_processed.txt"
    shell:
        "cp {input} {output}"
```

Run:

```bash
snakemake -s workflow/Snakefile \
    --cores 2
```

Check the outputs:

```bash
ls results/
```

Read one output:

```bash
cat results/Control_1_processed.txt
```

The same rule has processed all four samples.

The example uses text files to demonstrate workflow logic rather than real FASTQ processing.

---

## 13. Automating FastQC using Snakemake

Now apply the same principles to an actual RNA-seq tool.

Assume the raw FASTQ files are organised as:

```text
data/raw/
    Control_1_R1.fastq.gz
    Control_1_R2.fastq.gz
    Control_2_R1.fastq.gz
    Control_2_R2.fastq.gz
```

Define the sample names:

```python
SAMPLES = [
    "Control_1",
    "Control_2"
]
```

Create a rule to generate FastQC reports:

```python
rule all:
    input:
        expand(
            "results/01_raw_qc/{sample}_{read}_fastqc.html",
            sample=SAMPLES,
            read=["R1", "R2"]
        )


rule fastqc:
    input:
        "data/raw/{sample}_{read}.fastq.gz"
    output:
        html="results/01_raw_qc/{sample}_{read}_fastqc.html",
        zip="results/01_raw_qc/{sample}_{read}_fastqc.zip"
    log:
        "logs/{sample}_{read}_fastqc.log"
    threads: 2
    shell:
        """
        mkdir -p results/01_raw_qc logs

        fastqc {input} \
            --threads {threads} \
            --outdir results/01_raw_qc \
            > {log} 2>&1
        """
```

### What happens?

1. Snakemake reads the sample list.
2. It creates the expected output file names.
3. It identifies the corresponding FASTQ inputs.
4. It executes FastQC for each sample and read.
5. It records command output in log files.
6. It checks whether the requested reports exist.

**Important:** This example assumes FastQC is available in the environment where Snakemake executes the rule.

---

## 14. Dry-run mode

Before running a large workflow, it is useful to inspect what Snakemake intends to execute.

Use:

```bash
snakemake -s workflow/Snakefile \
    --cores 2 \
    -n
```

The `-n` option performs a dry run.

It displays the planned workflow without executing the commands.

Dry runs are useful for:

- Checking input and output paths.
- Identifying missing files.
- Inspecting execution order.
- Confirming which rules will run.
- Avoiding unnecessary computation.

A dry run does not prove that every command will execute successfully. It checks the workflow plan.

---

## 15. Parallel execution

Snakemake can execute independent jobs in parallel.

For example:

```bash
snakemake -s workflow/Snakefile \
    --cores 4
```

The `--cores` option sets the maximum number of CPU cores available to the workflow.

A rule can also specify the number of threads it requires:

```python
rule fastqc:
    threads: 2
```

Snakemake uses resource declarations when scheduling jobs.

The total number of requested threads should be appropriate for the available computer resources.

Do not assume that assigning more threads will always make a workflow faster.

---

## 16. Re-running a workflow

One advantage of Snakemake is that it tracks declared input and output files.

If an output already exists and is considered up to date, Snakemake can avoid running that job again.

For example:

```bash
snakemake -s workflow/Snakefile \
    --cores 2
```

If the required outputs are already present and their dependencies have not changed, Snakemake may report that nothing needs to be done.

If an input changes, the affected downstream outputs may need to be regenerated.

This behaviour helps reduce unnecessary computation.

### Important limitation

Snakemake relies on the dependencies and outputs declared in the workflow.

If a script uses an undeclared file or a rule omits an important dependency, the workflow may not recognise every change that should trigger a rerun.

Correctly declaring inputs and outputs is therefore essential.

---

## 17. Understanding logs and software environments

### 17.1 Logs

A rule can define a log file:

```python
rule example:
    input:
        "data/input.txt"
    output:
        "results/output.txt"
    log:
        "logs/example.log"
    shell:
        "some_command {input} > {log} 2>&1"
```

Logs help identify errors and document execution.

### 17.2 Software environments

Different RNA-seq tools may require different software versions.

Snakemake can work with Conda environments to provide rule-specific dependencies.

For example, a rule can declare:

```python
conda:
    "envs/fastqc.yaml"
```

An example environment file:

```yaml
channels:
  - conda-forge
  - bioconda
dependencies:
  - fastqc
```

Run the workflow with Conda integration:

```bash
snakemake -s workflow/Snakefile \
    --cores 2 \
    --use-conda
```

The environment file records the software requirements for that rule.

For stronger reproducibility, record or pin package versions and preserve the environment specifications used in the analysis.

---

## 18. Common Snakemake errors

| Error | Possible cause | What to check |
|---|---|---|
| Missing input file | Incorrect path or absent file | Check the input directory |
| Missing output file | Command failed or output path is wrong | Inspect the log |
| Missing rule | No rule can produce the requested file | Check rule names and dependencies |
| Wildcard error | Snakemake cannot determine a wildcard value | Check file patterns |
| Syntax error | Incorrect indentation or Python-like syntax | Review the Snakefile |
| Command not found | Software is not available in the execution environment | Check installation and Conda environment |
| Workflow does not rerun | Existing outputs appear up to date | Check declared dependencies and timestamps |
| Too many jobs | Resource limits are too high | Reduce cores or rule resources |

### Useful commands

Display the planned execution:

```bash
snakemake -s workflow/Snakefile -n
```

Print the dependency graph:

```bash
snakemake -s workflow/Snakefile \
    --dag | dot -Tpng > workflow_dag.png
```

This requires Graphviz to be installed.

Install it using:

```bash
sudo apt install graphviz
```

The resulting image shows the relationship between workflow rules.

---

## 19. Bash versus Snakemake: when to use each

### Bash is suitable when:

- Running a small number of commands.
- Performing simple file operations.
- Automating short analysis steps.
- Learning command-line tools.

### Snakemake is suitable when:

- Processing many samples.
- Managing multiple dependent analysis stages.
- Re-running incomplete workflows.
- Running independent jobs in parallel.
- Tracking inputs and outputs.
- Building reusable analysis pipelines.

Neither tool replaces biological interpretation or statistical quality assessment.

Workflow automation makes computational execution more organised; it does not guarantee that the scientific design or conclusions are correct.

---

## 20. Chapter summary

Snakemake is a workflow management system that organises computational tasks through rules and file dependencies.

Important concepts include:

- Rules.
- Inputs.
- Outputs.
- Shell commands.
- Wildcards.
- Sample lists.
- `expand()`.
- Dry runs.
- Parallel execution.
- Logging.
- Conda environments.

These concepts allow individual RNA-seq analysis tools to be combined into a structured and reusable pipeline.

A workflow manager helps automate computational execution while making the analysis easier to inspect, reproduce and maintain.

---

## 21. Further reading and documentation

- [Snakemake official documentation](https://snakemake.readthedocs.io/)
- [Snakemake tutorial](https://snakemake.readthedocs.io/en/stable/tutorial/tutorial.html)
- [Snakemake rule documentation](https://snakemake.readthedocs.io/en/stable/snakefiles/rules.html)
- [Snakemake configuration](https://snakemake.readthedocs.io/en/stable/snakefiles/configuration.html)
- [Nextflow documentation](https://www.nextflow.io/docs/latest/)
- [Common Workflow Language](https://www.commonwl.org/)

---

## 22. Completion checklist

- [ ] Understand why workflow managers are used.
- [ ] Explain the difference between Bash and Snakemake.
- [ ] Install Snakemake in a separate environment.
- [ ] Create a basic Snakefile.
- [ ] Understand rules, inputs and outputs.
- [ ] Understand workflow dependencies.
- [ ] Use wildcards to process multiple samples.
- [ ] Use `expand()` to generate expected outputs.
- [ ] Understand how FastQC can be integrated into a workflow.
- [ ] Run a dry run.
- [ ] Understand parallel execution.
- [ ] Understand logging and Conda environments.
