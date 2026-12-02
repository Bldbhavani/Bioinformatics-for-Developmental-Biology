
# Chapter 05 — Bioinformatics Software Installation and Environment Management

## 1. Introduction

Bioinformatics analysis depends on multiple software tools, programming languages, libraries and external dependencies.

Examples include:

- FastQC for sequencing quality control.
- Fastp and Cutadapt for read trimming.
- STAR and HISAT2 for read alignment.
- SAMtools for alignment file processing.
- FeatureCounts for gene-level quantification.
- DESeq2 and edgeR for differential expression.
- Seurat and Scanpy for single-cell analysis.
- Bismark for DNA methylation analysis.
- WGCNA for gene co-expression network analysis.

Different tools may require different versions of R, Python, Java, system libraries or other dependencies.

Installing everything into one environment can cause compatibility problems.

Software environment management helps to:

1. Install tools correctly.
2. Separate software dependencies.
3. Avoid version conflicts.
4. Reproduce previous analyses.
5. Record the computational environment.
6. Maintain organised bioinformatics projects.

This chapter focuses on software installation and environment management using Ubuntu, APT, Conda, R and Bioconductor.

---

# PART I — UNDERSTANDING SOFTWARE ENVIRONMENTS

## 2. What Is a Software Environment?

A software environment is a collection of programs, packages, libraries and configuration settings used to run an analysis.

For example, an RNA-seq environment might contain:

- FastQC.
- Cutadapt.
- STAR.
- SAMtools.
- Subread.
- Python.
- Supporting libraries.

A separate R environment might contain:

- R.
- DESeq2.
- edgeR.
- ggplot2.
- dplyr.
- Bioconductor dependencies.

The environment determines which software versions and dependencies are available when a command or script runs.

### Why environments matter

Suppose two projects require different versions of the same package.

Installing both versions globally may create conflicts.

Separate environments allow each project to use its own compatible software versions.

### Example

```text
Bioinformatics_Projects/
│
├── RNAseq_Project/
│   └── Environment: rnaseq
│
├── SingleCell_Project/
│   └── Environment: singlecell
│
└── Methylation_Project/
    └── Environment: methylation
```

This separation makes project management easier.

---

## 3. Software, Packages and Dependencies

These terms are related but have different meanings.

| Term | Meaning | Example |
|---|---|---|
| Software | A program used to perform a task | FastQC |
| Package | A collection of reusable code or software components | DESeq2 |
| Library | A collection of functions or compiled code used by programs | zlib |
| Dependency | Another program or package required by software | Java runtime |
| Environment | An isolated collection of software and dependencies | Conda environment |
| Repository | A location from which software or packages are distributed | CRAN |

### Example

When installing DESeq2, several supporting Bioconductor and CRAN packages may also be required.

These supporting packages are dependencies.

Package managers help install and maintain these dependencies.

---

# PART II — INSTALLING SOFTWARE IN UBUNTU

## 4. Using APT

APT is the package management system commonly used in Ubuntu.

It installs software from configured package repositories.

### 4.1 Update package information

```bash
sudo apt update
```

This refreshes the local package information.

### 4.2 Upgrade installed packages

```bash
sudo apt upgrade
```

This updates installed packages where compatible upgrades are available.

Review the proposed changes before confirming.

### 4.3 Install software

Example:

```bash
sudo apt install fastqc
```

### 4.4 Check whether software is installed

```bash
which fastqc
```

### 4.5 Check the version

```bash
fastqc --version
```

### 4.6 Remove software

```bash
sudo apt remove fastqc
```

This removes the package but may leave configuration files.

To remove package configuration files as well:

```bash
sudo apt purge fastqc
```

Use removal commands carefully and check which packages APT proposes to remove.

### 4.7 Remove unnecessary dependencies

```bash
sudo apt autoremove
```

Review the proposed removals before confirming.

### 4.8 Search for software

```bash
apt search samtools
```

### 4.9 Display package information

```bash
apt show samtools
```

### Important considerations

- APT installs software system-wide for the Ubuntu environment.
- Available versions depend on the configured repositories and Ubuntu release.
- Some bioinformatics tools may have newer releases outside the default Ubuntu repositories.
- Do not assume that the newest available version is always the correct version for an existing project.

---

## 5. Checking Software Versions

Version information is important because different software releases may behave differently.

Use the appropriate version command for each tool.

```bash
fastqc --version
```

```bash
samtools --version
```

```bash
STAR --version
```

```bash
python --version
```

```bash
R --version
```

### Check executable locations

```bash
which fastqc
which samtools
which STAR
which R
```

### Check installed APT packages

```bash
dpkg -l | grep fastqc
```

### Why record versions?

Software versions help researchers:

- Reproduce analyses.
- Investigate unexpected results.
- Identify compatibility problems.
- Report computational methods accurately.
- Compare workflows across machines.

---

# PART III — CONDA ENVIRONMENT MANAGEMENT

## 6. What Is Conda?

Conda is a package and environment management system.

It can install software, packages and dependencies while maintaining separate environments.

Conda is widely used in bioinformatics because many sequencing tools are distributed through Conda-compatible repositories.

### Advantages

- Creates isolated environments.
- Supports different software versions.
- Manages many dependencies.
- Supports Python and non-Python software.
- Helps maintain project-specific installations.

### Conda distributions

Common Conda distributions include:

- Miniconda.
- Anaconda.
- Miniforge.

Miniforge is a community-supported distribution that uses conda-forge by default.

Choose a distribution based on the requirements of the project and the software documentation.

---

## 7. Checking Conda Installation

Check whether Conda is available:

```bash
conda --version
```

Check its installation information:

```bash
conda info
```

List available environments:

```bash
conda env list
```

If the terminal reports `conda: command not found`, Conda may not be installed or its executable may not be available in PATH.

Follow the official installation instructions for the selected distribution.

Documentation:

https://docs.conda.io/projects/conda/en/latest/user-guide/install/

---

## 8. Creating Conda Environments

Create a new environment:

```bash
conda create -n rnaseq python=3.11
```

Explanation:

- `conda create` creates an environment.
- `-n` specifies the environment name.
- `rnaseq` is the environment name.
- `python=3.11` specifies the Python version.

Activate it:

```bash
conda activate rnaseq
```

The terminal prompt normally displays the active environment name.

### Check the active environment

```bash
conda info --envs
```

The active environment is marked with an asterisk.

### Check the Python version

```bash
python --version
```

### Deactivate the environment

```bash
conda deactivate
```

### Important considerations

- Environment names should describe their purpose.
- Select software versions that are compatible with the workflow.
- Do not install unrelated packages into every environment.
- Record the environment configuration.

---

## 9. Installing Bioinformatics Tools Using Conda

Bioconda is a Conda channel that distributes many bioinformatics software packages.

Documentation:

https://bioconda.github.io/

### 9.1 Configure channels

A commonly recommended channel order is:

```bash
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict
```

The resulting priority should place conda-forge before bioconda and defaults.

Check:

```bash
conda config --show channels
```

If the channel configuration is already correct, do not add duplicate entries.

### 9.2 Install FastQC

Activate the environment:

```bash
conda activate rnaseq
```

Install:

```bash
conda install fastqc
```

### 9.3 Install several tools

```bash
conda install fastqc fastp samtools
```

### 9.4 Install a particular version

```bash
conda install samtools=1.20
```

The example version is illustrative. Check package availability and compatibility before using a version in a real project.

### 9.5 Verify installation

```bash
fastqc --version
samtools --version
```

### Important considerations

- Package availability differs between channels.
- A requested version may not be available for the selected platform.
- Dependency resolution may take time.
- Always verify that the installed software version is the intended one.

---

## 10. Managing Conda Environments

### List environments

```bash
conda env list
```

### Activate an environment

```bash
conda activate rnaseq
```

### List installed packages

```bash
conda list
```

### Search for a package

```bash
conda search fastqc
```

### Remove an environment

```bash
conda env remove -n rnaseq
```

This permanently removes that environment and its installed packages.

Check the environment name before running the command.

### Clone an environment

```bash
conda create --name rnaseq_backup --clone rnaseq
```

This creates a copy of an existing environment.

### Update Conda

```bash
conda update conda
```

Updating Conda itself does not mean every analysis package should also be updated.

---

## 11. Exporting and Recreating Conda Environments

Recording environment information is essential for reproducibility.

### 11.1 Export an environment

Activate the environment:

```bash
conda activate rnaseq
```

Export:

```bash
conda env export > rnaseq_environment.yml
```

The YAML file records environment configuration and package information.

### 11.2 Create an environment from YAML

```bash
conda env create -f rnaseq_environment.yml
```

### 11.3 Export only explicitly requested packages

```bash
conda env export --from-history > rnaseq_environment_history.yml
```

This records packages explicitly requested during environment setup rather than every resolved dependency.

### 11.4 List package versions

```bash
conda list
```

### 11.5 Create an explicit package specification

```bash
conda list --explicit > rnaseq_explicit_spec.txt
```

This records exact package build information for the current platform.

### Important distinction

| File or export | Purpose |
|---|---|
| Full environment YAML | Records resolved environment configuration |
| `--from-history` YAML | Records explicitly requested packages |
| Explicit specification | Records exact package builds for a platform |

An environment export improves reproducibility but does not guarantee that the environment can be recreated indefinitely.

Operating system differences, package availability and external dependencies may affect recreation.

---

# PART IV — PYTHON PACKAGE MANAGEMENT

## 12. Python and pip

Python is used extensively in bioinformatics, particularly in:

- Scanpy.
- AnnData.
- scvi-tools.
- Snakemake.
- Scientific computing.
- Data visualisation.

`pip` is Python's package installer.

### 12.1 Check Python version

```bash
python --version
```

### 12.2 Check pip version

```bash
python -m pip --version
```

### 12.3 Install a package

```bash
python -m pip install numpy
```

### 12.4 Install several packages

```bash
python -m pip install pandas matplotlib scipy
```

### 12.5 Check installed packages

```bash
python -m pip list
```

### 12.6 Display package information

```bash
python -m pip show numpy
```

### 12.7 Install a particular version

```bash
python -m pip install numpy==1.26.4
```

The example version is illustrative.

Check the requirements of the software being installed before selecting a version.

### 12.8 Remove a package

```bash
python -m pip uninstall numpy
```

### Important considerations

- Prefer installing Python packages inside an isolated environment.
- Avoid mixing system Python packages with project-specific dependencies.
- Use the same Python executable for installation and execution.
- Check compatibility before combining Conda and pip installations.

---

## 13. Using Python Virtual Environments

Python provides a built-in module called `venv` for creating isolated environments.

### Create an environment

```bash
python -m venv bioinfo_env
```

### Activate in Ubuntu

```bash
source bioinfo_env/bin/activate
```

### Install packages

```bash
python -m pip install numpy pandas matplotlib
```

### Check installed packages

```bash
python -m pip list
```

### Deactivate

```bash
deactivate
```

### Create a requirements file

```bash
python -m pip freeze > requirements.txt
```

### Install from requirements

```bash
python -m pip install -r requirements.txt
```

### Important distinction

A Python `venv` isolates Python packages, but it does not provide the same broad system-level dependency management as Conda.

Some bioinformatics tools also require external executables or system libraries.

---

# PART V — R AND BIOCONDUCTOR ENVIRONMENTS

## 14. Installing R Packages

R packages extend the functions available in R.

Two major sources are:

- CRAN.
- Bioconductor.

### 14.1 Install a CRAN package

```r
install.packages("ggplot2")
```

### 14.2 Load the package

```r
library(ggplot2)
```

### 14.3 Check the installed version

```r
packageVersion("ggplot2")
```

### 14.4 Check whether a package is installed

```r
requireNamespace("ggplot2", quietly = TRUE)
```

### 14.5 Update installed packages

```r
update.packages()
```

Review updates before proceeding, especially when working on an existing analysis.

---

## 15. Installing Bioconductor Packages

Bioconductor provides packages for biological data analysis.

Common examples include:

- DESeq2.
- edgeR.
- limma.
- GenomicRanges.
- SummarizedExperiment.
- SingleCellExperiment.
- clusterProfiler.

### 15.1 Install BiocManager

```r
install.packages("BiocManager")
```

### 15.2 Check Bioconductor version

```r
BiocManager::version()
```

### 15.3 Install DESeq2

```r
BiocManager::install("DESeq2")
```

### 15.4 Install edgeR

```r
BiocManager::install("edgeR")
```

### 15.5 Install multiple packages

```r
BiocManager::install(
  c("DESeq2", "edgeR", "limma")
)
```

### 15.6 Check package version

```r
packageVersion("DESeq2")
```

### Important considerations

Bioconductor releases are linked to particular R versions.

If a package installation fails, check compatibility between:

- R version.
- Bioconductor release.
- Package version.
- Operating system.
- Required system libraries.

Documentation:

https://bioconductor.org/install/

---

## 16. Recording R Package Versions

### Display R session information

```r
sessionInfo()
```

This reports:

- R version.
- Operating system information.
- Locale information.
- Attached packages.
- Loaded package versions.

### Save session information

```r
writeLines(
  capture.output(sessionInfo()),
  "sessionInfo.txt"
)
```

### Check installed packages

```r
installed.packages()
```

### Check selected package versions

```r
packageVersion("DESeq2")
packageVersion("ggplot2")
packageVersion("Seurat")
```

Recording versions helps identify differences between analysis environments.

---

## 17. Using renv for R Project Environments

`renv` is an R package that manages project-specific R package libraries.

It helps different R projects maintain their own package dependencies.

### 17.1 Install renv

```r
install.packages("renv")
```

### 17.2 Initialise a project

From the project directory:

```r
renv::init()
```

This creates a project-specific package library and supporting files.

### 17.3 Save the package environment

```r
renv::snapshot()
```

This records the project's package dependencies in a lockfile.

The main file is:

```text
renv.lock
```

### 17.4 Restore the environment

On another compatible system:

```r
renv::restore()
```

This attempts to recreate the package environment described in the lockfile.

### 17.5 Check project status

```r
renv::status()
```

### 17.6 Update the lockfile

```r
renv::snapshot()
```

Run this after intentional changes to project dependencies.

### Important considerations

- `renv.lock` records R package dependencies and versions.
- It does not automatically capture every system library or external executable.
- Tools such as FastQC, STAR and SAMtools need separate environment management.
- Keep the lockfile under version control.
- Test environment restoration before relying on it for long-term reproducibility.

Documentation:

https://rstudio.github.io/renv/

---

# PART VI — MANAGING SOFTWARE CONFLICTS

## 18. What Is a Version Conflict?

A version conflict occurs when different software components require incompatible versions of a dependency.

Example:

```text
Project_A requires Package_X version 1.0.

Project_B requires Package_X version 2.0.
```

If both projects use the same environment, updating Package_X for one project may affect the other.

### Common causes

- Installing packages globally.
- Updating dependencies without checking compatibility.
- Mixing package managers.
- Using different versions of R or Python.
- Installing software from incompatible repositories.

### Recommended approach

Create separate environments for separate workflows.

Example:

```bash
conda create -n bulk_rnaseq python=3.11
conda create -n singlecell python=3.11
conda create -n methylation python=3.11
```

These examples create separate Python environments. Install the actual tools and compatible versions required by each workflow afterwards.

### Avoid unnecessary package updates

Do not update every package simply because an update is available.

First check:

1. What version is currently installed?
2. What version does the workflow require?
3. Does the new version change function arguments or behaviour?
4. Could the update affect other analyses?

---

## 19. Mixing APT, Conda, pip and R Packages

Different package managers operate at different levels.

| Manager | Main purpose |
|---|---|
| APT | Ubuntu system software |
| Conda | Isolated software and dependency environments |
| pip | Python packages |
| CRAN | R packages |
| Bioconductor | R packages for biological analysis |
| renv | Project-specific R package management |

### Example of a sensible setup

- Use APT for basic Ubuntu utilities.
- Use Conda for bioinformatics command-line tools.
- Use pip inside an appropriate Python environment when needed.
- Use Bioconductor for Bioconductor analysis packages.
- Use renv to manage R project dependencies.

### Important warning

Avoid installing the same software through several package managers without understanding which executable or package version will be used.

For example, `which samtools` helps identify the executable that the current shell will run.

```bash
which samtools
```

For Python:

```bash
which python
```

For R:

```bash
which R
```

---

# PART VII — REPRODUCIBLE SOFTWARE INSTALLATION

## 20. Create a Software Inventory

Maintain a record of the tools used in a project.

Example:

| Software | Version | Purpose |
|---|---|---|
| FastQC | Record installed version | Sequencing QC |
| Cutadapt | Record installed version | Adapter trimming |
| STAR | Record installed version | RNA-seq alignment |
| SAMtools | Record installed version | Alignment processing |
| featureCounts | Record installed version | Read quantification |
| DESeq2 | Record installed version | Differential expression |
| Seurat | Record installed version | Single-cell analysis |

Do not copy version numbers from examples. Record the actual versions installed in the working environment.

### Save command-line software versions

```bash
{
  fastqc --version
  samtools --version
  STAR --version
} > software_versions.txt 2>&1
```

If a tool is not installed, its version command will fail. Record only tools actually used in the project.

### Save R package versions

```r
packages <- c(
  "DESeq2",
  "edgeR",
  "ggplot2",
  "Seurat"
)

versions <- sapply(
  packages,
  function(pkg) {
    if (requireNamespace(pkg, quietly = TRUE)) {
      as.character(packageVersion(pkg))
    } else {
      NA_character_
    }
  }
)

write.csv(
  data.frame(
    Package = names(versions),
    Version = unname(versions)
  ),
  "R_package_versions.csv",
  row.names = FALSE
)
```

---

## 21. Use a Project-Specific Environment File

For a Conda-based project, keep the environment specification with the analysis.

Example project structure:

```text
RNAseq_Project/
│
├── data/
│
├── scripts/
│
├── results/
│
├── logs/
│
├── environment/
│   └── rnaseq_environment.yml
│
└── README.md
```

The environment YAML should describe the software and dependencies required by the project.

A simplified example:

```yaml
name: rnaseq
channels:
  - conda-forge
  - bioconda
dependencies:
  - python=3.11
  - fastqc
  - samtools
```

This is a starting specification, not a complete RNA-seq pipeline environment.

Add other tools and versions only after checking their compatibility and requirements.

Create the environment:

```bash
conda env create -f environment/rnaseq_environment.yml
```

Activate:

```bash
conda activate rnaseq
```

---

# PART VIII — PRACTICAL WORKFLOW

## 22. Setting Up a Basic RNA-seq Environment

This example demonstrates a simple environment setup.

### Step 1: Create a Conda environment

```bash
conda create -n rnaseq python=3.11
```

### Step 2: Activate the environment

```bash
conda activate rnaseq
```

### Step 3: Install basic tools

```bash
conda install fastqc samtools
```

### Step 4: Verify installations

```bash
fastqc --version
samtools --version
```

### Step 5: Record the environment

```bash
conda env export > rnaseq_environment.yml
```

### Step 6: Create a project directory

```bash
mkdir -p ~/RNAseq_Project
```

### Step 7: Create project subdirectories

```bash
cd ~/RNAseq_Project

mkdir -p data/raw
mkdir -p data/processed
mkdir -p scripts
mkdir -p results
mkdir -p logs
mkdir -p environment
```

### Step 8: Save the environment file

Move or copy the exported YAML into the project environment directory.

```bash
cp rnaseq_environment.yml environment/
```

The command assumes the exported file is in the current directory.

### Step 9: Check the project structure

```bash
find . -maxdepth 2 -type d
```

### Step 10: Deactivate the environment when finished

```bash
conda deactivate
```

---

## 23. Practical Workflow for Recreating an Environment

When continuing an analysis on another computer:

### Step 1: Install the appropriate environment manager

Install Conda or the required software manager.

### Step 2: Obtain the environment file

For example:

```text
rnaseq_environment.yml
```

### Step 3: Create the environment

```bash
conda env create -f rnaseq_environment.yml
```

### Step 4: Activate it

```bash
conda activate rnaseq
```

### Step 5: Verify software

```bash
fastqc --version
samtools --version
```

### Step 6: Check external dependencies

Some workflows require:

- Reference genomes.
- Genome indexes.
- Annotation files.
- External databases.
- Additional system libraries.

These may not be included in the environment file.

### Step 7: Test the workflow

Run a small validation analysis before processing the complete dataset.

---

# PART IX — COMMON ENVIRONMENT MANAGEMENT ERRORS

## 24. Conda Environment Not Found

Error:

```text
EnvironmentNameNotFound
```

Check available environments:

```bash
conda env list
```

Activate the correct name:

```bash
conda activate rnaseq
```

If the environment does not exist, create it using the intended specification.

---

## 25. Package Not Found

Error:

```text
PackagesNotFoundError
```

Possible causes:

- Incorrect package name.
- Missing Conda channel.
- Package unavailable for the platform.
- Requested version is unavailable.

Search:

```bash
conda search fastqc
```

Check configured channels:

```bash
conda config --show channels
```

Consult the package documentation before changing channels or selecting a different version.

---

## 26. Dependency Solver Takes Too Long

Conda may take time to resolve package dependencies.

Possible approaches:

- Install related packages together.
- Avoid unnecessary version constraints.
- Use a clean environment.
- Use a supported faster solver such as libmamba if available.

Check Conda information:

```bash
conda info
```

For a clean environment, create a new environment rather than repeatedly changing a heavily modified one.

---

## 27. Wrong Software Version Is Being Used

Example:

You installed SAMtools in Conda but the shell runs a different system installation.

Check:

```bash
which samtools
```

Check the version:

```bash
samtools --version
```

Check the active environment:

```bash
conda info --envs
```

Activate the intended environment and repeat the checks.

The executable path helps identify which installation is being used.

---

## 28. R Package Works in One Project but Not Another

Possible causes:

- Different R versions.
- Different project libraries.
- Different package versions.
- Different library paths.
- Different environments.

Check:

```r
R.version.string

.libPaths()

sessionInfo()
```

If using renv:

```r
renv::status()
```

Restore the project environment if appropriate:

```r
renv::restore()
```

---

# PART X — BEST PRACTICES

## 29. Recommended Software Management Practices

1. Use separate environments for distinct workflows.
2. Install only the software needed for the project.
3. Record software and package versions.
4. Avoid unnecessary upgrades during active analyses.
5. Keep environment files under version control.
6. Check compatibility before installing new releases.
7. Verify executable paths when multiple installations exist.
8. Test software using small example inputs.
9. Keep raw data separate from software environments.
10. Document external references, databases and genome indexes.
11. Avoid modifying system directories unnecessarily.
12. Test whether an environment can be recreated.

### Important distinction

An environment file records software dependencies, but it does not necessarily preserve:

- Raw sequencing data.
- Reference genomes.
- Genome indexes.
- External databases.
- Input metadata.
- Analysis scripts.
- Operating system configuration.

A reproducible project requires these resources to be documented separately.

---

## 30. Chapter Summary

This chapter introduced software installation and environment management for bioinformatics.

The major tools and concepts covered were:

| Tool or concept | Main purpose |
|---|---|
| APT | Install Ubuntu software |
| Conda | Manage software and isolated environments |
| Bioconda | Distribute bioinformatics software |
| pip | Install Python packages |
| venv | Create isolated Python environments |
| CRAN | Distribute R packages |
| Bioconductor | Distribute biological analysis packages |
| renv | Manage project-specific R dependencies |
| YAML | Store environment configuration |
| `sessionInfo()` | Record R session details |
| `conda env export` | Export Conda environment information |

The most important principle is to keep software installations organised and reproducible.

A well-managed environment makes it easier to run analyses, troubleshoot errors and reproduce results across different computers.

---

## 31. Further Documentation

### Conda and Bioconda

- Conda documentation:
  https://docs.conda.io/

- Conda environment management:
  https://docs.conda.io/projects/conda/en/latest/user-guide/tasks/manage-environments.html

- Bioconda:
  https://bioconda.github.io/

### Python

- Python documentation:
  https://docs.python.org/3/

- Python virtual environments:
  https://docs.python.org/3/library/venv.html

- pip documentation:
  https://pip.pypa.io/

### R and Bioconductor

- R:
  https://www.r-project.org/

- CRAN:
  https://cran.r-project.org/

- Bioconductor:
  https://www.bioconductor.org/

- renv:
  https://rstudio.github.io/renv/

### Ubuntu

- Ubuntu documentation:
  https://help.ubuntu.com/

- APT documentation:
  https://manpages.ubuntu.com/manpages/noble/en/man8/apt.8.html
