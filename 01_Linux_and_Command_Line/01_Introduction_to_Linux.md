# 01. Introduction to Linux

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Explain what an Operating System (OS) is.
- Define Linux and understand the role of the Linux kernel.
- Distinguish between Linux, Ubuntu and other Linux distributions.

## 2. What is an Operating System?

### Definition

An **Operating System (OS)** is system software that manages a computer's hardware and software resources. It provides the environment in which applications run and allows users to interact with the computer.

### Main Functions of an Operating System

1. **Process Management:** Controls the execution of running programs and allocates CPU resources.
2. **Memory Management:** Allocates and manages RAM used by applications and processes.
3. **File Management:** Organises files and directories and controls how data is stored and accessed.
4. **Device Management:** Coordinates communication with hardware such as keyboards, displays and storage devices.
5. **Security and user Management:** Controls user accounts, permissions and access to system resources.
6. **Input and Output Management:** Handles the exchange of information between applications and external devices.

### Common Operating Systems

- Microsoft Windows
- Linux-based operating systems
- macOS

Although these operating systems perform similar functions they differ in architecture, software compatibility, administration and typical use cases.

### Bioinformatics Relevance

Bioinformatics applications require an operating system capable of managing large datasets, running computational tools and supporting automated workflows.

For example, an RNA-sequencing analysis may involve millions of sequencing reads. The operating system manages the memory, storage, processes and software required to analyse these data.

---

### 3. What is Linux?

### Definition

**Linux is an open-source operating-system kernel.** It is the central component of many operating systems commonly called Linux distributions.

The Linux kernel manages communication between software and computer hardware.

### What is a Kernel?

The kernel is the core component of an operating system. It manages essential system resources, including:

- CPU scheduling
- Memory allocation
- Hardware communication
- Device drivers
- Process management
- System calls that allow applications to request operating-system services

### Simplified Linux System Architecture

The following diagram illustrates the relationship between the user, applications, system components, kernel and hardware.

```text

User
|
  v
Applications and Programs
  |
  v
Shell and System Libraries
  |
  v
Linux Kernel
  |
  v
Computer Hardware
```

> **Important:** This is a simplified conceptual representation. Actual operating-system architecture contains additional components and interactions. The shell is a user interface to the operating system, not a mandatory layer through which every application must communicate.

### Brief History of Linux

Linux was originally created by **Linux Torvalds** in 1991. It developed into a widely used open source kernel supported by developers and organisations worldwide.

Today, Linux-based systems are use in:

- Scientific research
- High- performance computing
- Cloud computing
- Servers and data centres
- software development
- Bioinformatics

### Important Characteristics of Linux

1. **Open Sources:** Its source code is available for inspection, modification and redistribution under its applicable licenses

2. **Flexible:** Users can select and configure different distributions and software environments.

3. **Multiuser:** Multiple user accounts can access a Linux system with controlled permissions.

4. **Multitasking:** Multiple processes can run concurrently.

5. **Automation:** Shell scripting allows repetitive computational tasks to be automated.

6. **Scalable:** Linux is used on personal computers as well as large research computing clusters.

---

## 4. What is a Linux Distribution?

### Definition

A **Linux distribution (distro)** is a complex operating-system package built around the Linux kernel.

A distribution typically includes:

- Linux kernel
- System utilities
- System libraries
- User interface or desktop environment, where applicable
- Other applications and configuration tools

Different distributions package and maintain these components in different ways.

### Examples of Linux Distributions

| Distribution | General Use |
| --- | --- |
| Ubuntu | Desktop computing, development and research |
| Debian | Stable general-purpose computing and servers |
| Fedora | Desktop computing and newer software technologies |
| Red Hat Enterprise Linux | Enterprise and research infrastructure |
| Kali Linux | Security testing and digital forensics |

### Why are there different Linux distributions?

Different users and organisations have different requirements.

For example:

- Beginners may prefer a distribution with an accessible desktop environment.
- Developers may prefer distributions with never software packages.
- Research institutions may use enterprise distributions for server infrastucture.
- Security professionals may use specialised distributions for security testing.

Although these distributions differ in their tools, package management and configurations, they share the Linux as their foundation.

---

## 5. What is Ubuntu?

### Definition

**Ubuntu is a Linux distribution based on Debian.** It uses the Linux kernel and provides a complete operating-system environment.

Ubuntu is commonly used by beginners, developers and researchers because of its accessibility, documentation and broad software compatibility.

### Why is Ubuntu useful for bioinformatics?

Many bioinformatics tools provide Linux-compatible versions and installation instructions for Ubuntu or Debian-based systems.

Examples include:

- **FastQC:** Sequencing quality control.
- **SRAR:** RNA-sequencing read alignment.
- **HISAT2:** Sequence alignment.
- **BWA:** DNA sequence alignment.
- **SAMtools:** Manipulation and analysis of SAM/BAM files.
- **SRA Toolkit:** Retrieval and conversion of sequencing data.

The availability of these tools makes Ubuntu a useful environment for learning and executing bioinformatics workflows.

> **Note:** Not every tool is exclusive to Linux or Ubuntu. Some tools are also available on macOS, Windows or through other computing environments. Always check the official installation documentation.

---

## 6. Why do bioinformaticians use Linux?

Bioinformaticians frequently involves processing large datasets generated by DNA sequencing, RNA sequencing, single-cell sequencing and other genomic technilogies.

Linux is widely used in this field for several reasons.

### 6.1 Command-Line Tools

Many bioinformatics applications are designed to run through a **Command-Line Interface (CLI)**.

This allows researchers to execute analyses by entering commands rather than relying entirely on geographical interfaces.

For example, a researcher can use command-line tools to:

- Inspect sequencing files.
- Perform quality control.
- Align sequencing reads to a reference genome.
- Process alignment files.
- Quantify gene expression.

### 6.2 Automation

Shell scripts can combine multiple commands into reproducible workflows.

For example, quality control can be performed across many FASTQ files using a single script rather than processing each file manually.

Automation is particularly useful when analysing multiple biological samples.

### 6.3 Large-scale data processing

Linux provides tools for managing files, processes, storage and computational resources.

It is widely used in high-performance computing environments where large biological datasets are analysed.

For example, RNA-sequencing experiments may generate large numbers of sequencing reads across multiple samples. Processing these datasets requires appropriate memory, storage and computational resources.

### 6.4 Software compatibility

Many established bioinformatics tools are developed, tested or primarily supported on Linux environments.

Examples include:

- `FastQC`
- `STAR`
- `HISAT2`
- `BWA`
- `SAMtools`
- `BEDTools`
- `GATK`

Linux compatibility makes it easier to install, execute and combine these tools in computational workflows.

### 6.5 Remote computing

Researchers can connect to institutional servers and high-performance computing clusters using command-line tools such as `SSH`.

This allows computational analyses to run on remote systems rather than relying entirely on a personal computer.

For example, a researcher may use a local computer to connect to a university server, transfer sequencing data and execute an RNA-sequencing pipeline remotely.

---

## 7. Example: Linux in an RNA-Sequencing Workflow

A simplified bulk RNA-sequencing workflow may look like this:

```text
Public Sequencing Repository
          |
          v
Download FASTQ Files
          |
          v
Quality Control (FastQC)
          |
          v
Read Trimming
          |
          v
Read Alignment (STAR / HISAT2)
          |
          v
Gene Quantification
          |
          v
Differential Expression Analysis
          |
          v
Biological Interpretation
```

### Explanation of the Workflow

1. **Download FASTQ files:** Obtain raw sequencing data from a public repository such as the NCBI Sequence Read Archive (SRA)
2. **Quality Control:** Use `FastQC to examine sequencing quality, adapter content, sequence duplication and other quality metrics.
3. **Read Trimming:** Remove adapter sequences and. where appropriate, low-quality bases using a suitable trimming tool.
4. **Read Alignment:** Map sequencing reads to a reference genome using tools such as `STAR` or `HISAT2`.
5. **Gene Quantification:** Estimate gene or transcript abundance using an appropriate quantification method.
6. **Differential Expression Analysis:** Compare gene expression between experimental conditions using statistical tools such as `DESeq2` or `edgeR`.

7. **Biological Interpretation:** Identify differentially expressed genes and investigate their biological functions and associated pathways.

Linux provides the environment in which many of these tools are installed and executed.

> **Important:** Not every RNA-sequencing workflow uses exactly the same tools or steps. The choice depends on the experimental design, sequencing strategy and research question. Some workflows also use transcript-level quantification methods that do not require conventional genome alignment.

---

## 8. Developmental Biology Applications

Developmental biology research increasingly relies on computational analysis to understand changes in gene expression, cell identity and molecular signalling during development.

Examples include:

### 8.1 Embryonic Development

- Analysing bulk RNA-seq data from different embryonic developmental stages.
- Identifying genes that change expression during early embryogenesis.
- Comparing molecular profiles between developmental stages.

### 8.2 Single-Cell Analysis

- Processing single-cell RNA-sequencing datasets to identify different embryonic cell populations.
- Investigating cell differentiation and cell fate transitions.
- Identifying cell-type-specific gene expression patterns.

### 8.3 Stem Cell Research

- Analysing gene expression during stem-cell differentiation.
- Identifying molecular signatures associated with pluripotency and lineage commitment.
- Comparing gene expression between stem-cell populations.

### 8.4 Reproductive and Implantation Biology

- Studying molecular changes during embryo development.
- Analysing gene expression in endometrial tissue.
- Investigating embryo–endometrium interactions using transcriptomic datasets.
- Identifying molecular pathways associated with implantation and early pregnancy.

Linux provides access to the computational tools needed to process and analyse these datasets.

---

## 9. Key Takeaways

- An operating system manages computer hardware and software resources.
- Linux is an open-source kernel used by many operating systems.
- A Linux distribution combines the Linux kernel with system utilities and other software.
- Ubuntu is a Linux distribution based on Debian.
- Linux supports command-line operations, automation and large-scale data processing.
- Many established bioinformatics tools are developed, tested or primarily supported in Linux environments.
- Linux is widely used in research computing and bioinformatics.
- Linux skills are useful for processing and analysing large biological datasets.

---

## 10. References and Further Reading

### Official Documentation

1. Linux Kernel Documentation: https://docs.kernel.org/
2. Ubuntu Documentation: https://documentation.ubuntu.com/
3. Debian Documentation: https://www.debian.org/doc/
4. GNU Project: https://www.gnu.org/

### Bioinformatics Software Documentation

1. FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
2. STAR: https://github.com/alexdobin/STAR
3. HISAT2: https://daehwankimlab.github.io/hisat2/
4. SAMtools: https://www.htslib.org/
5. NCBI SRA Toolkit: https://github.com/ncbi/sra-tools
