# 04. Linux File System and Directory Structure

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Understand how Linux organises files and directories.
- Explain the Linux root directory (`/`).
- Identify the purpose of important system directories.
- Understand the Linux Filesystem Hierarchy Standard (FHS).
- Distinguish between system directories and user directories.
- Understand how Windows and Linux filesystems are connected in WSL.
- Recognise hidden files, file extensions, and case-sensitive filenames.
- Understand mount points and filesystem organisation.
- Plan a logical directory structure for bioinformatics projects.

---

## 2. What Is a File System?

A **file system** is the method an operating system uses to organise, store, manage, and retrieve data on a storage device.

It provides a structure for storing information as files and directories.

A file system helps the operating system:

- Store and organise files.
- Create and manage directories.
- Locate stored information.
- Manage file names and metadata.
- Control access permissions.
- Retrieve data when required.

### 2.1 Files and Directories

**File**

A file is a named unit of stored information.

Examples:

- `sample.fastq`
- `gene_expression.csv`
- `reference_genome.fa`
- `analysis.R`
- `results.txt`

**Directory**

A directory is a container used to organise files and other directories.

For example:

```text
Embryo_RNAseq/
├── raw_data/
├── quality_control/
├── trimmed_data/
├── alignment/
└── results/
```

Here, `Embryo_RNAseq` is the main directory, and the other entries are directories inside it.

### 2.2 Why Is File Organisation Important in Bioinformatics?

Bioinformatics projects often generate large numbers of files during analysis.

For example, an RNA-seq project may contain:

- Raw sequencing reads.
- Quality-control reports.
- Trimmed sequencing reads.
- Reference genome files.
- Alignment files.
- Gene count matrices.
- Differential expression results.
- Visualisation files.

Organising these files into meaningful directories helps researchers:

- Locate data quickly.
- Avoid mixing raw and processed data.
- Track analysis steps.
- Reproduce computational workflows.
- Prevent accidental overwriting of important files.

---

## 3. Understanding the Linux Filesystem Structure

Linux uses a hierarchical filesystem structure.

This means files and directories are organised in a tree-like structure, beginning with a single top-level directory called the **root directory**.

The root directory is represented by:

```text
/
```

All other directories and files exist within this hierarchy.

### 3.1 Linux Directory Hierarchy

A simplified Linux filesystem structure looks like this:

```text
/
├── bin
├── boot
├── dev
├── etc
├── home
│   └── bhavani
├── lib
├── media
├── mnt
│   └── c
├── opt
├── proc
├── root
├── run
├── sbin
├── sys
├── tmp
├── usr
│   ├── bin
│   ├── lib
│   └── share
└── var
    ├── log
    └── cache
```

**Important:**

- `/` is the root directory.
- `/home` contains regular users' home directories.
- `/mnt` can contain mounted filesystems, including Windows drives in WSL.
- `/usr` contains many user-space programs, libraries, and shared resources.
- `/etc` contains system configuration files.

The exact contents of a Linux system can vary depending on the distribution, installed software, and configuration.

---

## 4. Important Linux Directories

Linux follows a conventional directory organisation described by the Filesystem Hierarchy Standard (FHS).

The following directories are commonly found in Ubuntu and other Linux distributions.

### 4.1 Root Directory (`/`)

The root directory is the starting point of the entire Linux filesystem hierarchy.

Every file and directory is located somewhere beneath it.

Example:

```text
/home/bhavani/Embryo_RNAseq
```

This path begins at the root directory (`/`).

**Important:** The root directory (`/`) is different from the root user's home directory (`/root`).

### 4.2 Home Directory (`/home`)

The `/home` directory contains the personal directories of regular users.

For example:

```text
/home/bhavani
```

This is the home directory of a user named `bhavani`.

Users normally store their personal files, scripts, documents, and projects here.

Example structure:

```text
/home/bhavani/
├── Documents/
├── Downloads/
├── R/
└── Embryo_RNAseq/
```

The tilde symbol (`~`) represents the current user's home directory.

For example:

```bash
cd ~
```

This takes the user to their home directory.

### 4.3 Root User Directory (`/root`)

The `/root` directory is the home directory of the system's root user.

The root user is the administrative account with extensive privileges.

It is not the same as the root directory (`/`).

| Path | Meaning |
|---|---|
| `/` | Top-level directory of the filesystem |
| `/root` | Home directory of the root user |
| `/home/bhavani` | Home directory of a regular user named bhavani |

### 4.4 System Configuration Directory (`/etc`)

The `/etc` directory contains system-wide configuration files.

These files control how different parts of the operating system and installed services behave.

Examples include:

| File or Directory | Purpose |
|---|---|
| `/etc/hostname` | System hostname |
| `/etc/hosts` | Local hostname-to-address mappings |
| `/etc/passwd` | User account information |
| `/etc/os-release` | Operating system identification |
| `/etc/apt/` | APT package manager configuration |

**Bioinformatics relevance:**

Understanding `/etc` is useful when configuring software environments, system settings, and installed services.

Most users do not need to modify these files during routine bioinformatics analysis.

### 4.5 User Programs Directory (`/usr`)

The `/usr` directory contains many programs, libraries, documentation files, and shared resources used by the operating system and installed applications.

Common subdirectories include:

| Directory | Purpose |
|---|---|
| `/usr/bin` | Many user commands and executable programs |
| `/usr/sbin` | Many system administration programs |
| `/usr/lib` | Libraries used by programs |
| `/usr/share` | Architecture-independent shared data and documentation |
| `/usr/local` | Software installed locally by the system administrator |

For example, an executable may be located at:

```text
/usr/bin/fastqc
```

This is one possible location for the FastQC executable.

The actual installation location depends on how the software was installed.

### 4.6 Temporary Files Directory (`/tmp`)

The `/tmp` directory is used for temporary files created by applications and processes.

Examples include:

- Temporary processing files.
- Intermediate application data.
- Short-lived working files.

**Important:**

Files stored in `/tmp` may be deleted automatically during system maintenance or restart.

Do not use `/tmp` as the permanent storage location for important sequencing data or analysis results.

### 4.7 Variable Data Directory (`/var`)

The `/var` directory stores data that changes during normal system operation.

Examples:

| Directory | Purpose |
|---|---|
| `/var/log` | System and application log files |
| `/var/cache` | Cached application data |
| `/var/lib` | Variable application and system data |
| `/var/tmp` | Temporary files intended to persist longer than those in `/tmp` |

For example:

```text
/var/log/
```

contains system and application logs.

These logs can be useful when troubleshooting software or system problems.

### 4.8 Device Directory (`/dev`)

The `/dev` directory contains special files representing devices and other system interfaces.

Linux uses a unified approach in which many devices are represented through filesystem entries.

Examples:

| Entry | Purpose |
|---|---|
| `/dev/null` | Discards data written to it |
| `/dev/zero` | Provides a stream of zero bytes |
| `/dev/sda` | May represent a storage device |

The exact device names depend on the system.

### 4.9 Process Information Directory (`/proc`)

The `/proc` directory is a virtual filesystem that provides information about running processes and kernel-related system information.

It does not behave like an ordinary directory containing permanent files stored on a disk.

Examples:

| Entry | Purpose |
|---|---|
| `/proc/cpuinfo` | CPU information |
| `/proc/meminfo` | Memory information |
| `/proc/version` | Kernel version information |

These files can help users inspect system resources.

### 4.10 System Information Directory (`/sys`)

The `/sys` directory is another virtual filesystem.

It provides information about devices, drivers, and the Linux kernel.

It is mainly used for system and hardware management rather than routine bioinformatics analysis.

### 4.11 Boot Directory (`/boot`)

The `/boot` directory contains files required during the system startup process.

These may include:

- Linux kernel images.
- Initial RAM filesystem images.
- Bootloader-related files.

Users generally do not need to modify this directory.

### 4.12 Mount Directory (`/mnt`)

The `/mnt` directory is commonly used as a mount point for temporarily mounted filesystems.

In WSL, Windows drives are commonly accessible through `/mnt`.

For example:

```text
/mnt/c
```

represents the Windows C: drive when Windows drive mounting is enabled.

A Windows file located at:

```text
C:\Users\Bhavani\Documents
```

may be accessible in Ubuntu through:

```text
/mnt/c/Users/Bhavani/Documents
```

The actual Windows username and path will depend on the computer.

### 4.13 Media Directory (`/media`)

The `/media` directory is commonly used as a mount point for removable storage devices, such as USB drives.

The exact behaviour depends on the Linux distribution and system configuration.

### 4.14 Optional Software Directory (`/opt`)

The `/opt` directory is commonly used for optional or additional software packages.

Some applications install their files under `/opt`.

For example, a third-party scientific application may use a directory such as:

```text
/opt/application_name/
```

The actual installation location depends on the software.

### 4.15 Binary Directories (`/bin` and `/sbin`)

Historically:

- `/bin` contained essential user commands.
- `/sbin` contained essential system administration commands.

On many modern Ubuntu installations, these directories are symbolic links to their corresponding locations under `/usr`, such as `/usr/bin` and `/usr/sbin`.

This is part of the modern merged-`/usr` filesystem organisation.

---

## 5. Important Directory Summary

| Directory | Main Purpose |
|---|---|
| `/` | Root of the filesystem hierarchy |
| `/home` | Personal directories of regular users |
| `/root` | Home directory of the root user |
| `/etc` | System configuration files |
| `/usr` | Programs, libraries, and shared resources |
| `/bin` | Essential user commands; often linked to `/usr/bin` |
| `/sbin` | System administration commands; often linked to `/usr/sbin` |
| `/var` | Variable system and application data |
| `/tmp` | Temporary files |
| `/dev` | Device files and special system interfaces |
| `/proc` | Virtual filesystem for process and kernel information |
| `/sys` | Virtual filesystem for devices and kernel information |
| `/boot` | Boot-related files |
| `/mnt` | Mount points for filesystems |
| `/media` | Common mount point for removable media |
| `/opt` | Optional or additional software |

---

## 6. Understanding Mount Points

A **mount point** is a directory through which another filesystem becomes accessible.

Linux can connect different storage devices and filesystems to its main directory hierarchy.

For example, a USB drive may be mounted at a directory such as:

```text
/media/username/USB_DRIVE
```

After mounting, its contents can be accessed through that directory.

### 6.1 Windows Drives in WSL

WSL commonly mounts Windows drives under `/mnt`.

Examples:

| Windows Drive | Linux Path |
|---|---|
| C: | `/mnt/c` |
| D: | `/mnt/d` |
| E: | `/mnt/e` |

For example:

```text
C:\Users\Bhavani\Documents
```

can be accessed through:

```text
/mnt/c/Users/Bhavani/Documents
```

This allows files to be accessed from both Windows and Ubuntu.

### 6.2 Linux Filesystem vs Windows Filesystem in WSL

WSL provides access to two different filesystem environments.

**Linux filesystem**

Example:

```text
/home/bhavani/Embryo_RNAseq
```

**Windows filesystem**

Example:

```text
/mnt/c/Users/Bhavani/Documents
```

These locations are connected but are not the same filesystem.

### 6.3 Where Should Bioinformatics Projects Be Stored?

For active computational analysis, it is generally preferable to store Linux-based projects inside the Linux filesystem.

Example:

```text
/home/bhavani/Embryo_RNAseq
```

rather than:

```text
/mnt/c/Users/Bhavani/Embryo_RNAseq
```

Reasons:

- Better performance for many Linux file operations.
- More natural compatibility with Linux permissions and tools.
- Reduced overhead when processing many small files.
- Easier integration with Linux command-line applications.

Windows files can still be accessed through `/mnt/c`, and files can be transferred between the two environments when needed.

**Best practice:** Keep active Linux analysis projects in the Linux filesystem. Use Windows directories for convenient access to documents and files that need to be shared with Windows applications.

---

## 7. Understanding File and Directory Names

Linux has some important rules for naming files and directories.

### 7.1 Linux Is Case-Sensitive

Linux distinguishes between uppercase and lowercase letters.

For example, the following are different filenames:

```text
sample.fastq
Sample.fastq
SAMPLE.fastq
```

They can exist as separate files in the same directory.

Always use the correct spelling and capitalisation when referring to files.

### 7.2 File Extensions

A file extension is the part of a filename that follows the final dot.

Examples:

| Extension | Common File Type |
|---|---|
| `.txt` | Plain text |
| `.csv` | Comma-separated values |
| `.tsv` | Tab-separated values |
| `.fastq` | Sequencing reads and quality scores |
| `.fq` | Common alternative extension for FASTQ files |
| `.fasta` | Sequence data |
| `.fa` | Common alternative extension for FASTA files |
| `.bam` | Binary alignment data |
| `.sam` | Sequence alignment data |
| `.vcf` | Variant Call Format |
| `.bed` | Genomic interval data |
| `.R` | R script |
| `.sh` | Shell script |

**Important:**

Linux does not require file extensions to identify a file type. File extensions are naming conventions that help users and applications recognise file formats.

The contents of a file determine its actual format, not simply its extension.

### 7.3 Hidden Files

In Linux, filenames beginning with a dot (`.`) are treated as hidden files by many standard directory-listing tools.

Examples:

```text
.bashrc
.profile
.gitignore
.config
```

These files are often used for:

- Shell configuration.
- User environment settings.
- Application configuration.
- Git repository settings.

Hidden does not mean protected or inaccessible. It simply means the file is not displayed by default in ordinary directory listings.

### 7.4 Spaces in Filenames

Filenames can contain spaces, but spaces can complicate command-line operations.

For example:

```text
RNA sequencing results.csv
```

When using this filename in a command, it must be handled appropriately.

One option is to enclose the filename in quotation marks:

```bash
"RNA sequencing results.csv"
```

Another option is to use a backslash before each space:

```bash
RNA\ sequencing\ results.csv
```

**Best practice:** Use simple filenames with underscores or hyphens instead of spaces.

Example:

```text
RNA_sequencing_results.csv
```

This makes command-line workflows easier to manage.

---

## 8. Understanding Filesystem Metadata

In addition to their contents, files and directories have metadata.

Metadata is information that describes a file or directory.

Common metadata includes:

- Filename.
- File type.
- File size.
- Owner.
- Group.
- Access permissions.
- Modification time.
- Access time.

For example, a FASTQ file may have metadata describing its size, ownership, and modification date.

This information helps users manage data and understand file access.

### 8.1 File Size

File size is particularly important in bioinformatics because sequencing datasets can be very large.

Examples:

| Unit | Meaning |
|---|---|
| KB | Kilobyte |
| MB | Megabyte |
| GB | Gigabyte |
| TB | Terabyte |

A sequencing dataset containing millions of reads may occupy several gigabytes or more.

### 8.2 File Ownership and Permissions

Linux associates files and directories with owners and groups.

Permissions determine who can:

- Read a file.
- Modify a file.
- Execute a file.
- Access a directory.

File permissions will be covered in detail in the chapter on file permissions and process management.

---

## 9. Example: Organising a Bioinformatics Project

A well-organised directory structure makes computational workflows easier to reproduce.

Consider a hypothetical RNA-seq analysis project.

```text
Embryo_RNAseq/
│
├── raw_data/
│   ├── sample_01.fastq.gz
│   ├── sample_02.fastq.gz
│   └── sample_03.fastq.gz
│
├── metadata/
│   └── sample_information.csv
│
├── quality_control/
│   ├── fastqc_reports/
│   └── multiqc_report/
│
├── trimmed_data/
│   ├── sample_01_trimmed.fastq.gz
│   ├── sample_02_trimmed.fastq.gz
│   └── sample_03_trimmed.fastq.gz
│
├── reference/
│   ├── genome.fa
│   └── annotation.gtf
│
├── alignment/
│   ├── sample_01.bam
│   ├── sample_02.bam
│   └── sample_03.bam
│
├── counts/
│   └── gene_counts.csv
│
├── scripts/
│   ├── quality_control.sh
│   └── differential_expression.R
│
└── results/
    ├── differential_expression/
    └── figures/
```

### 9.1 Purpose of Each Directory

| Directory | Purpose |
|---|---|
| `raw_data/` | Original sequencing data |
| `metadata/` | Sample information and experimental details |
| `quality_control/` | Quality assessment reports |
| `trimmed_data/` | Processed sequencing reads |
| `reference/` | Reference genome and annotation files |
| `alignment/` | Read alignment files |
| `counts/` | Gene or transcript count data |
| `scripts/` | Commands and analysis scripts |
| `results/` | Final analysis outputs and figures |

**Important organisational principles:**

1. Keep original sequencing data unchanged.
2. Store raw and processed data separately.
3. Keep scripts separate from input data and results.
4. Use meaningful and consistent filenames.
5. Record the software and reference genome versions used.
6. Avoid overwriting important intermediate or final results.

This is an example structure. The exact organisation should be adapted to the analysis workflow and project requirements.

---

## 10. Practical Commands for Exploring the Filesystem

The following commands help inspect the Linux filesystem.

These commands are introduced here for understanding filesystem organisation. Detailed file-management operations will be covered in later chapters.

### 10.1 Display the Current Working Directory

```bash
pwd
```

Displays the full path of the current working directory.

### 10.2 Display the Contents of a Directory

```bash
ls
```

Lists the visible files and directories in the current location.

### 10.3 Display Hidden Files

```bash
ls -a
```

Lists visible and hidden files.

### 10.4 Display Detailed File Information

```bash
ls -lh
```

Displays a long-format listing with human-readable file sizes.

### 10.5 Display the Root Directory Contents

```bash
ls /
```

Lists the directories and files located directly under the root directory.

### 10.6 Display the Home Directory

```bash
ls ~
```

Lists the contents of the current user's home directory.

### 10.7 Identify a File Type

```bash
file sample.fastq
```

Reports information about the file's detected type.

The output depends on the file's actual contents.

### 10.8 Check Filesystem Disk Space

```bash
df -h
```

Displays information about mounted filesystems and their available storage space.

The `-h` option displays sizes in a human-readable format.

### 10.9 Check Directory Storage Usage

```bash
du -sh ~/Embryo_RNAseq
```

Displays the total disk usage of the specified directory.

Here:

- `du` estimates disk usage.
- `-s` displays a summary.
- `-h` displays human-readable sizes.
- `~/Embryo_RNAseq` specifies the directory being examined.

The directory must already exist for this example to work.

---

## 11. Common Mistakes and Important Notes

### 11.1 Confusing `/` and `~`

These symbols have different meanings.

- `/` represents the root directory.
- `~` represents the current user's home directory.

They should not be used interchangeably.

### 11.2 Confusing `/root` and `/home`

- `/root` is the root user's home directory.
- `/home` contains the home directories of regular users.

### 11.3 Storing Active Linux Projects in Windows Directories

Running Linux-based analyses directly from `/mnt/c` can be slower for workflows involving many files.

For active Linux bioinformatics projects, prefer locations inside the Linux filesystem.

### 11.4 Using Inconsistent Filenames

Avoid switching between different naming styles.

For example:

```text
sample1.fastq
Sample_2.fastq
sample-03.fastq
```

A consistent naming convention makes automated analysis easier.

### 11.5 Assuming File Extensions Guarantee File Formats

A filename ending in `.fastq` does not guarantee that the file contains valid FASTQ data.

Always verify important input files before beginning an analysis.

---

## 12. Key Takeaways

- A file system organises and manages stored information.
- Linux uses a hierarchical filesystem beginning at the root directory (`/`).
- The `/home` directory contains regular users' personal directories.
- The `/etc` directory contains system configuration files.
- The `/usr` directory contains many programs, libraries, and shared resources.
- The `/var` directory stores variable system and application data.
- The `/tmp` directory is used for temporary files.
- The `/mnt` directory provides mount points and is commonly used to access Windows drives in WSL.
- Linux is case-sensitive.
- Filenames beginning with a dot are treated as hidden by common listing tools.
- Active Linux bioinformatics projects are generally best stored inside the Linux filesystem.
- Logical directory organisation improves data management and reproducibility.

---

## 13. References and Further Reading

1. Filesystem Hierarchy Standard: https://refspecs.linuxfoundation.org/FHS_3.0/fhs/index.html
2. Ubuntu Documentation: https://help.ubuntu.com/
3. Linux man-pages project: https://www.kernel.org/doc/man-pages/
4. Microsoft WSL Documentation: https://learn.microsoft.com/en-us/windows/wsl/
5. GNU Coreutils Manual: https://www.gnu.org/software/coreutils/manual/
