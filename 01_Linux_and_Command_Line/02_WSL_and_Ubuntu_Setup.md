
# 02. Windows Subsystem for Linux (WSL) and Ubuntu Environment Setup

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Explain what Windows Subsystem for Linux (WSL) is.
- Understand how WSL allows Linux to run on Windows.
- Distinguish between WSL 1 and WSL 2.
- Understand the relationship between Windows, WSL and Ubuntu.
- Install and configure Ubuntu using WSL.
- Launch Ubuntu from Windows.
- Verify the Linux distribution and WSL version.
- Understand where Linux files are stored when using WSL.

---

## 2. What is Windows Subsystem for Linux (WSL)?

### Definition

**Windows Subsystem for Linux (WSL)** is a feature of Microsoft Windows that allows users to run a Linux environment directly on Windows.

It enables users to install and use Linux distributions, such as Ubuntu, without requiring a separate physical computer or traditional dual-boot setup.

WSL is particularly useful for developers, researchers and bioinformaticians who use Linux-based command-line tools but prefer to work within Windows.

### Why is WSL useful?

Many bioinformatics tools are developed primarily for Linux environments.

Examples include:

- `FastQC` – sequencing quality control.
- `STAR` – RNA-sequencing alignment.
- `HISAT2` – sequence alignment.
- `SAMtools` – manipulation of sequencing alignment files.
- `BWA` – DNA sequence alignment.
- `SRA Toolkit` – retrieval of sequencing data.

WSL allows these Linux-compatible tools to be used on a Windows computer.

### Main advantages of WSL

1. **No separate computer required:** Linux can run alongside Windows on the same computer.
2. **Access to Linux tools:** Users can install and execute many Linux-compatible applications.
3. **Command-line environment:** Users can work with Linux commands and shell scripts.
4. **Development environment:** Supports programming languages and tools such as Python, R and Git.
5. **Integration with Windows:** Files and applications can be accessed across the Windows and Linux environments.
6. **Research applications:** Provides an accessible environment for learning and practising bioinformatics workflows.

---

## 3. How Does WSL Work?

WSL provides a Linux environment that operates alongside the Windows operating system.

The user can open Ubuntu and execute Linux commands while continuing to use Windows applications.

### Simplified WSL Architecture

```text
Windows Computer
       |
       v
Windows Operating System
       |
       v
Windows Subsystem for Linux (WSL)
       |
       v
Linux Distribution (Ubuntu)
       |
       v
Linux Applications and Tools
       |
       v
Bioinformatics Analysis
```

This is a simplified conceptual representation. WSL 1 and WSL 2 use different underlying architectures.

### Important Components

- **Windows:** The primary operating system installed on the computer.
- **WSL:** The Windows feature that provides the Linux environment.
- **Ubuntu:** The Linux distribution installed within WSL.
- **Linux Kernel:** The core component responsible for managing system resources and communicating with hardware.
- **Linux Applications:** Programs that run inside the Ubuntu environment.

> **Important:** WSL is not itself a Linux distribution. It provides the environment in which a Linux distribution such as Ubuntu can run.

---

## 4. Difference Between WSL 1 and WSL 2

WSL has two major versions: WSL 1 and WSL 2.

### WSL 1

WSL 1 uses a compatibility layer to translate Linux system calls into Windows-compatible operations.

It does not use a full Linux kernel.

### WSL 2

WSL 2 uses a lightweight virtual machine with a real Linux kernel.

This provides much greater compatibility with Linux applications and system calls.

### Comparison

| Feature | WSL 1 | WSL 2 |
|---|---|---|
| Architecture | Compatibility layer | Lightweight virtual machine |
| Linux kernel | No full Linux kernel | Real Linux kernel |
| System call compatibility | More limited | Higher compatibility |
| Docker support | Limited | Better support |
| Linux filesystem performance | Better for some files stored on Windows | Better for Linux files stored in its native filesystem |
| Overall recommendation | Older compatibility option | Recommended for most modern Linux workflows |

### Which Version Should Be Used for Bioinformatics?

**WSL 2 is generally recommended for bioinformatics applications.**

Reasons include:

- Better compatibility with Linux software.
- Availability of a real Linux kernel.
- Better support for many Linux-based development tools.
- Compatibility with container technologies such as Docker.

> **Note:** Performance depends on the workflow, software and location of the data. For WSL 2, storing and processing project files inside the Linux filesystem is generally preferable to working directly from the Windows filesystem.

---

## 5. What is Ubuntu in WSL?

Ubuntu is a Linux distribution that can be installed and operated through WSL.

When Ubuntu is installed, it provides a Linux environment containing:

- Linux command-line utilities.
- Bash shell.
- Package management tools.
- Linux filesystem.
- System libraries.
- Support for Linux-compatible applications.

Ubuntu can therefore be used as the working environment for bioinformatics analysis.

### Relationship Between Windows, WSL and Ubuntu

| Component | Function |
|---|---|
| Windows 11 | Main operating system |
| WSL 2 | Runs the Linux environment |
| Ubuntu | Linux distribution |
| Linux kernel | Manages Linux system resources |
| Bash | Command-line shell |
| Bioinformatics tools | Perform computational analysis |

---

## 6. Installing WSL and Ubuntu

### System Requirements

Before installation, check that:

- The computer is running a supported version of Windows 10 or Windows 11.
- Virtualisation support is available and enabled where required.
- You have administrator privileges for installation.
- Sufficient disk space is available for Ubuntu and future datasets.

### Step 1: Open Windows PowerShell

1. Open the Windows Start menu.
2. Search for `PowerShell`.
3. Right-click Windows PowerShell.
4. Select **Run as administrator**.

### Step 2: Install WSL

Enter the following command:

```powershell
wsl --install
```

This command installs WSL and, by default, installs an Ubuntu distribution if one is not already specified.

The installation may require Windows to restart.

### Step 3: Restart the Computer

If prompted, restart Windows to complete the installation.

### Step 4: Launch Ubuntu

After restarting:

1. Open the Windows Start menu.
2. Search for `Ubuntu`.
3. Open the Ubuntu application.

On the first launch, Ubuntu may take some time to complete its initial setup.

### Step 5: Create a Linux Username and Password

Ubuntu will request:

- A UNIX username.
- A password.
- Password confirmation.

These credentials are used within the Ubuntu environment.

> **Important:** The Linux username and password are separate from your Windows login credentials. When entering the password in the terminal, characters may not appear on the screen. This is normal behaviour.

---

## 7. Verifying the WSL Installation

After installing Ubuntu, verify that WSL is working correctly.

### Step 1: Check the WSL Version

Open Windows PowerShell and execute:

```powershell
wsl --version
```

This displays the installed WSL component versions.

### Step 2: Check Installed Linux Distributions

Execute:

```powershell
wsl --list --verbose
```

Or use the shorter form:

```powershell
wsl -l -v
```

Example output:

```text
  NAME      STATE      VERSION
* Ubuntu    Running    2
```

The output may differ depending on the installed distribution and its current state.

### Understanding the Output

- **NAME:** Name of the installed Linux distribution.
- **STATE:** Whether the distribution is running or stopped.
- **VERSION:** WSL version used by the distribution.
- **Asterisk (*):** Indicates the default distribution.

### Step 3: Check the Ubuntu Version

Open Ubuntu and execute:

```bash
lsb_release -a
```

Example output:

```text
Distributor ID: Ubuntu
Description:    Ubuntu 24.04 LTS
Release:        24.04
Codename:       noble
```

The displayed version depends on the Ubuntu release installed.

### Step 4: Check the Linux Kernel

Execute:

```bash
uname -r
```

This displays the Linux kernel release currently used by the environment.

### Step 5: Check the Linux Distribution Information

Execute:

```bash
cat /etc/os-release
```

This displays detailed operating-system identification information.

---

## 8. Accessing Windows and Linux Files

WSL allows users to access files from both Windows and Linux.

However, the two environments use different filesystem structures.

### 8.1 Linux Filesystem

Inside Ubuntu, Linux files and directories are organised under the root directory:

```text
/
```

Important directories include:

| Directory | Purpose |
|---|---|
| `/home` | Contains users' home directories |
| `/root` | Home directory of the root administrator |
| `/etc` | System configuration files |
| `/usr` | User applications, libraries and utilities |
| `/var` | Variable data such as logs |
| `/tmp` | Temporary files |
| `/bin` | Essential user commands; commonly linked into `/usr/bin` on modern Ubuntu systems |

### 8.2 Windows Filesystem from Ubuntu

Windows drives are generally accessible through the `/mnt` directory.

For example:

```text
Windows C: drive → /mnt/c/
Windows D: drive → /mnt/d/
```

A Windows desktop directory may be accessible through a path similar to:

```text
/mnt/c/Users/YourWindowsUsername/Desktop/
```

Replace `YourWindowsUsername` with the actual Windows account folder name.

### 8.3 Linux Files from Windows

Files stored inside the Linux filesystem can be accessed from Windows File Explorer using:

```text
\\wsl$\Ubuntu
```

On current WSL installations, the following path is also commonly available:

```text
\\wsl.localhost\Ubuntu
```

The distribution name may differ if a different Ubuntu version or distribution is installed.

> **Best Practice for Bioinformatics:** Store active analysis projects inside the Linux filesystem, such as `/home/username/`. This generally provides better performance for Linux applications than working directly with files under `/mnt/c/`.

---

## 9. WSL and Bioinformatics: Practical Applications

WSL provides a convenient environment for practising computational biology workflows.

Examples include:

### 9.1 RNA-Sequencing Analysis

- Downloading FASTQ files.
- Running `FastQC`.
- Trimming sequencing reads.
- Aligning reads using `STAR` or `HISAT2`.
- Processing alignment files using `SAMtools`.

### 9.2 Single-Cell RNA-Sequencing

- Installing R and required packages.
- Processing gene expression matrices.
- Running Seurat workflows.
- Performing dimensionality reduction and clustering.

### 9.3 DNA Methylation Analysis

- Installing R packages such as `minfi`.
- Processing methylation array data.
- Performing quality control and normalisation.
- Analysing differentially methylated positions.

### 9.4 Reproducible Research

- Creating shell scripts.
- Organising project directories.
- Documenting computational workflows.
- Automating repetitive analysis tasks.

---

## 10. Common Installation Issues and Troubleshooting

### Problem 1: WSL Is Not Recognised

**Possible error:**

```text
'wsl' is not recognized as an internal or external command
```

**Possible causes:**

- Windows version does not support the required WSL installation method.
- WSL is not installed or enabled.
- Windows needs an update or restart.

**Suggested approach:**

- Check the Windows version.
- Install available Windows updates.
- Follow the official Microsoft WSL installation documentation.

### Problem 2: Virtualisation Is Disabled

**Possible issue:**

WSL 2 may fail to start because virtualisation support is unavailable or disabled.

**Suggested approach:**

- Check whether hardware virtualisation is supported.
- Check virtualisation status in Windows Task Manager.
- If necessary, enable virtualisation in the computer's BIOS/UEFI settings.
- Verify that the required Windows virtualisation components are enabled.

### Problem 3: Ubuntu Does Not Launch

**Possible causes:**

- Incomplete installation.
- Pending Windows restart.
- Distribution startup problems.

**Suggested approach:**

Open PowerShell and execute:

```powershell
wsl --list --verbose
```

Check whether Ubuntu is installed and inspect its state.

### Problem 4: Ubuntu Is Running Under WSL 1

Check the distribution version using:

```powershell
wsl -l -v
```

If Ubuntu is using WSL 1, it can generally be converted to WSL 2 using:

```powershell
wsl --set-version Ubuntu 2
```

Replace `Ubuntu` with the exact distribution name displayed by the WSL listing.

> **Important:** Before changing the WSL version or performing major system operations, back up important files.

---

## 11. Best Practices for a Bioinformatics Environment

- Use WSL 2 for most modern Linux-based bioinformatics workflows.
- Keep active analysis projects inside the Linux filesystem.
- Avoid storing large active datasets in locations that cause unnecessary Windows–Linux file access overhead.
- Keep Ubuntu and WSL updated.
- Use appropriate file and directory permissions.
- Maintain organised project directories.
- Back up important research data and analysis scripts.
- Document software versions and computational workflows.
- Avoid executing commands copied from unknown sources without understanding their purpose.

---

## 12. Key Takeaways

- WSL allows Linux environments to run directly on Windows.
- WSL 1 uses a compatibility layer, whereas WSL 2 uses a real Linux kernel in a lightweight virtual machine.
- Ubuntu is a Linux distribution that can run through WSL.
- WSL 2 is generally recommended for modern bioinformatics workflows.
- Windows drives can be accessed through `/mnt`.
- Linux files can be accessed from Windows using the WSL network path.
- Storing active projects inside the Linux filesystem generally improves performance.
- WSL provides an accessible environment for learning and executing Linux-based bioinformatics tools.

---

## 13. References and Further Reading

### Official Microsoft Documentation

1. Install WSL:
   https://learn.microsoft.com/en-us/windows/wsl/install

2. WSL Overview:
   https://learn.microsoft.com/en-us/windows/wsl/about

3. Comparing WSL 1 and WSL 2:
   https://learn.microsoft.com/en-us/windows/wsl/compare-versions

4. WSL File System:
   https://learn.microsoft.com/en-us/windows/wsl/filesystems

### Ubuntu Documentation

1. Ubuntu Documentation:
   https://documentation.ubuntu.com/

