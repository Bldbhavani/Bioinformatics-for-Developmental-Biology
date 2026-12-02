
# Chapter 01 — Linux Command-Line Reference for Bioinformatics

## 1. Introduction

The Linux command line is widely used in bioinformatics because it allows users to manage files, inspect sequencing data, execute analysis tools and automate workflows.

This chapter provides a practical reference for commonly used Linux commands.

It covers:

1. Navigating directories.
2. Creating and managing files.
3. Inspecting file contents.
4. Searching for information.
5. Working with text files.
6. Managing permissions.
7. Monitoring processes.
8. Handling compressed sequencing files.
9. Using pipes and redirection.
10. Combining commands in bioinformatics workflows.

The examples use Ubuntu through WSL.

---

## 2. Understanding the Linux File System

Linux organises files and directories in a hierarchical structure.

The root directory is represented by:

```bash
/
```

Common directories include:

| Directory | Purpose |
|---|---|
| `/home` | Home directories of users |
| `/root` | Home directory of the root user |
| `/bin` | Essential user commands |
| `/usr` | Applications, libraries and system resources |
| `/etc` | System configuration files |
| `/tmp` | Temporary files |
| `/var` | Variable data such as logs |
| `/mnt` | Common mount location for external filesystems and Windows drives in WSL |

### Home directory

A user's home directory stores personal files and projects.

Check the current home directory:

```bash
echo $HOME
```

Navigate to the home directory:

```bash
cd ~
```

The tilde (`~`) represents the current user's home directory.

---

## 3. Navigating Directories

### 3.1 Print the current directory

```bash
pwd
```

`pwd` means print working directory.

It displays the location of the directory currently being used.

### 3.2 List files and directories

```bash
ls
```

Display detailed information:

```bash
ls -l
```

Display hidden files:

```bash
ls -a
```

Display file sizes in a readable format:

```bash
ls -lh
```

Combine options:

```bash
ls -lah
```

### 3.3 Change directories

Move into a directory:

```bash
cd directory_name
```

Move to the parent directory:

```bash
cd ..
```

Move to the home directory:

```bash
cd ~
```

Move to the root directory:

```bash
cd /
```

Return to the previous directory:

```bash
cd -
```

### 3.4 Use absolute and relative paths

An absolute path starts from the root directory.

Example:

```bash
cd /home/bhavani/Embryo_RNAseq
```

A relative path starts from the current directory.

Example:

```bash
cd Embryo_RNAseq
```

The correct command depends on the current working directory.

---

## 4. Creating Directories and Files

### 4.1 Create a directory

```bash
mkdir results
```

### 4.2 Create nested directories

```bash
mkdir -p project/data/raw
```

The `-p` option creates parent directories when necessary and does not report an error if the directory already exists.

### 4.3 Create an empty file

```bash
touch notes.txt
```

### 4.4 Create multiple directories

```bash
mkdir fastqc_results
mkdir trimmed_reads
mkdir alignment
mkdir counts
```

### 4.5 Create multiple directories using one command

```bash
mkdir -p results/{fastqc,trimmed,alignment,counts}
```

This creates a results directory containing four subdirectories.

---

## 5. Copying, Moving and Removing Files

### 5.1 Copy a file

```bash
cp input.txt output.txt
```

Copy a file into a directory:

```bash
cp input.txt results/
```

### 5.2 Copy a directory

```bash
cp -r project project_backup
```

The `-r` option copies directories recursively.

### 5.3 Move a file

```bash
mv input.txt results/
```

### 5.4 Rename a file

```bash
mv old_name.txt new_name.txt
```

### 5.5 Remove a file

```bash
rm temporary.txt
```

### 5.6 Remove an empty directory

```bash
rmdir empty_directory
```

### 5.7 Remove a directory and its contents

```bash
rm -r directory_name
```

**Important:** Commands such as `rm -r` can permanently remove files. Check the path carefully before executing them.

Avoid using broad deletion commands with wildcards unless you have inspected exactly which files they will affect.

---

## 6. Inspecting File Contents

Bioinformatics commonly involves large text-based files, including:

- FASTA.
- FASTQ.
- SAM.
- BED.
- GTF.
- GFF.
- VCF.
- TSV.
- CSV.

Linux provides several commands to inspect these files.

### 6.1 Display an entire file

```bash
cat file.txt
```

`cat` is useful for small files.

Avoid printing very large sequencing files directly to the terminal.

### 6.2 Display the beginning of a file

```bash
head file.txt
```

Display the first 20 lines:

```bash
head -n 20 file.txt
```

### 6.3 Display the end of a file

```bash
tail file.txt
```

Display the last 20 lines:

```bash
tail -n 20 file.txt
```

### 6.4 Monitor a file continuously

```bash
tail -f analysis.log
```

This is useful for monitoring log files while a program is running.

Stop monitoring using:

```text
Ctrl + C
```

### 6.5 Read a file page by page

```bash
less file.txt
```

Useful keyboard shortcuts:

| Key | Function |
|---|---|
| Space | Move forward one page |
| b | Move backward one page |
| /word | Search for a word |
| n | Move to next search result |
| q | Quit |

---

## 7. Counting Lines, Words and Characters

The `wc` command counts file contents.

### 7.1 Count lines

```bash
wc -l file.txt
```

### 7.2 Count words

```bash
wc -w file.txt
```

### 7.3 Count characters

```bash
wc -m file.txt
```

### 7.4 Count bytes

```bash
wc -c file.txt
```

### 7.5 Count lines in multiple files

```bash
wc -l *.txt
```

### Bioinformatics example: Count FASTQ records

A standard FASTQ file stores each read in four lines:

1. Read identifier.
2. Sequence.
3. Separator.
4. Quality string.

For a valid, unwrapped FASTQ file:

```bash
wc -l sample.fastq
```

Calculate the number of reads:

```bash
wc -l < sample.fastq
```

```bash
reads=$(( $(wc -l < sample.fastq) / 4 ))

echo $reads
```

This assumes the FASTQ file is complete and every record occupies exactly four lines.

For compressed FASTQ files, use:

```bash
zcat sample.fastq.gz | wc -l
```

Calculate the read count:

```bash
zcat sample.fastq.gz | awk 'END { print NR / 4 }'
```

This also assumes standard four-line FASTQ records.

---

## 8. Searching for Files and Text

### 8.1 Search for a file using find

```bash
find . -name "sample.fastq"
```

Search for all FASTQ files:

```bash
find . -name "*.fastq"
```

Search for compressed FASTQ files:

```bash
find . -name "*.fastq.gz"
```

Search for files case-insensitively:

```bash
find . -iname "*.fastq"
```

### 8.2 Search for text using grep

```bash
grep "gene_name" annotation.txt
```

Search without case sensitivity:

```bash
grep -i "gene_name" annotation.txt
```

Display matching line numbers:

```bash
grep -n "gene_name" annotation.txt
```

Search recursively:

```bash
grep -r "gene_name" results/
```

Count matching lines:

```bash
grep -c "gene_name" annotation.txt
```

### 8.3 Search compressed text files

```bash
zgrep "pattern" sample.txt.gz
```

Example:

```bash
zgrep "chr1" variants.vcf.gz
```

For indexed compressed genomic files, specialised tools such as `tabix` are often more efficient than scanning the entire file.

---

## 9. Working with Text Columns

Bioinformatics data often contain tab-separated or space-separated columns.

Commands such as `cut`, `sort`, `uniq` and `awk` help inspect and process these files.

### 9.1 Extract a column using cut

Example TSV file:

```text
Gene_ID    Expression    Condition
Gene_1     12.5          Control
Gene_2     18.2          Treatment
Gene_3     10.1          Control
```

Extract the first column:

```bash
cut -f1 expression.tsv
```

Extract the second column:

```bash
cut -f2 expression.tsv
```

Extract columns 1 and 3:

```bash
cut -f1,3 expression.tsv
```

The default delimiter for `cut -f` is a tab.

For comma-separated files, specify:

```bash
cut -d',' -f1 data.csv
```

### 9.2 Sort data

```bash
sort genes.txt
```

Sort numerically:

```bash
sort -n values.txt
```

Sort in reverse order:

```bash
sort -r genes.txt
```

Sort numerically in descending order:

```bash
sort -nr values.txt
```

### 9.3 Remove consecutive duplicate lines

```bash
uniq genes.txt
```

Important: `uniq` only removes adjacent duplicate lines.

To remove duplicates regardless of their original position:

```bash
sort genes.txt | uniq
```

Count occurrences:

```bash
sort genes.txt | uniq -c
```

---

## 10. Introduction to AWK

`awk` is a powerful command-line tool for processing structured text.

It is particularly useful for examining TSV and other delimited files.

### 10.1 Print a specific column

```bash
awk '{print $1}' genes.txt
```

Print the second column:

```bash
awk '{print $2}' genes.txt
```

### 10.2 Specify a tab delimiter

```bash
awk -F'\t' '{print $1}' expression.tsv
```

Print the first and third columns:

```bash
awk -F'\t' '{print $1, $3}' expression.tsv
```

### 10.3 Skip the header

```bash
awk -F'\t' 'NR > 1 {print $1}' expression.tsv
```

`NR` represents the current record number.

### 10.4 Filter rows

Print rows where the second column is greater than 10:

```bash
awk -F'\t' 'NR > 1 && $2 > 10 {print $0}' expression.tsv
```

### 10.5 Count records

```bash
awk 'END {print NR}' genes.txt
```

### 10.6 Calculate a column sum

```bash
awk -F'\t' 'NR > 1 {sum += $2} END {print sum}' expression.tsv
```

This assumes the second column contains numeric values and no missing-value symbols.

---

## 11. Pipes and Redirection

Pipes and redirection allow multiple commands to work together.

### 11.1 Pipe operator

The pipe symbol is:

```bash
|
```

It sends the output of one command to another command.

Example:

```bash
ls | less
```

Search for FASTQ files:

```bash
find . -name "*.fastq" | wc -l
```

This counts the number of matching file paths.

### 11.2 Redirect output into a file

```bash
ls > file_list.txt
```

The `>` operator creates or overwrites a file.

### 11.3 Append output

```bash
ls >> file_list.txt
```

The `>>` operator adds output to the end of an existing file.

### 11.4 Redirect error messages

```bash
command 2> error.log
```

### 11.5 Save both standard output and error

```bash
command > output.log 2>&1
```

### 11.6 Example bioinformatics workflow

```bash
fastqc sample.fastq.gz -o fastqc_results/
```

Save the terminal output and error messages:

```bash
fastqc sample.fastq.gz \
  -o fastqc_results/ \
  > fastqc.log 2>&1
```

---

## 12. Working with Compressed Files

Large sequencing files are often stored in compressed formats.

Common extensions include:

- `.gz`
- `.zip`
- `.tar.gz`

### 12.1 Compress a file using gzip

```bash
gzip sample.fastq
```

This normally creates:

```text
sample.fastq.gz
```

The original file is replaced by the compressed file unless options are used to keep the original.

Keep the original:

```bash
gzip -k sample.fastq
```

### 12.2 Decompress a gzip file

```bash
gunzip sample.fastq.gz
```

Keep the compressed original:

```bash
gzip -dk sample.fastq.gz
```

### 12.3 Inspect compressed text without extracting

```bash
zcat sample.fastq.gz
```

Display the first lines:

```bash
zcat sample.fastq.gz | head
```

### 12.4 List contents of a ZIP archive

```bash
unzip -l archive.zip
```

Extract a ZIP archive:

```bash
unzip archive.zip
```

### 12.5 List contents of a tar.gz archive

```bash
tar -tzf archive.tar.gz
```

Extract:

```bash
tar -xzf archive.tar.gz
```

Extract into a selected directory:

```bash
tar -xzf archive.tar.gz -C results/
```

---

## 13. File Permissions

Linux uses permissions to control who can read, write and execute files.

The three permission categories are:

- User.
- Group.
- Others.

The three basic permissions are:

| Permission | Meaning |
|---|---|
| r | Read |
| w | Write |
| x | Execute |

### 13.1 Inspect permissions

```bash
ls -l
```

Example:

```text
-rwxr-xr-- 1 user group 1024 Dec 2 script.sh
```

### 13.2 Make a script executable

```bash
chmod +x script.sh
```

### 13.3 Remove executable permission

```bash
chmod -x script.sh
```

### 13.4 Set permissions numerically

```bash
chmod 755 script.sh
```

Meaning:

- Owner: read, write and execute.
- Group: read and execute.
- Others: read and execute.

Another example:

```bash
chmod 644 results.txt
```

Meaning:

- Owner: read and write.
- Group: read.
- Others: read.

Avoid changing permissions broadly without understanding the consequences.

---

## 14. Monitoring Running Processes

Bioinformatics tools may take minutes or hours to complete.

Linux provides commands to monitor processes.

### 14.1 Display running processes

```bash
ps
```

Display processes for all users:

```bash
ps aux
```

### 14.2 Monitor system activity

```bash
top
```

Exit using:

```text
q
```

### 14.3 Search for a running process

```bash
pgrep -a fastqc
```

### 14.4 Stop a process

```bash
kill PID
```

Replace `PID` with the process ID.

A forceful termination is:

```bash
kill -9 PID
```

Use forceful termination only when necessary because it does not allow the program to clean up normally.

### 14.5 Check available disk space

```bash
df -h
```

### 14.6 Check directory sizes

```bash
du -sh results/
```

Check subdirectory sizes:

```bash
du -sh results/*
```

### 14.7 Check available memory

```bash
free -h
```

These commands are useful when analysing large RNA-seq, whole-exome sequencing or single-cell datasets.

---

## 15. Environment Variables and PATH

Environment variables store information used by the operating system and applications.

### 15.1 Display an environment variable

```bash
echo $HOME
```

Display PATH:

```bash
echo $PATH
```

PATH contains directories where the shell searches for executable commands.

### 15.2 Locate a program

```bash
which fastqc
```

Display the program version:

```bash
fastqc --version
```

### 15.3 Add a directory to PATH temporarily

```bash
export PATH="$PATH:/path/to/program"
```

This change normally applies only to the current shell session and its child processes.

For persistent changes, users commonly edit their shell configuration file, such as:

```bash
~/.bashrc
```

After editing:

```bash
source ~/.bashrc
```

Only add trusted directories to PATH.

---

## 16. Useful Keyboard Shortcuts

| Shortcut | Function |
|---|---|
| Ctrl + C | Interrupt the current foreground command |
| Ctrl + D | Send end-of-file input; often exits a shell |
| Ctrl + L | Clear the terminal display |
| Ctrl + A | Move to the beginning of the command line |
| Ctrl + E | Move to the end of the command line |
| Ctrl + U | Clear text before the cursor |
| Ctrl + K | Clear text after the cursor |
| Ctrl + R | Search command history |
| Tab | Autocomplete commands and paths |
| Up arrow | Recall previous command |
| Down arrow | Move through command history |

### Command history

Display previous commands:

```bash
history
```

Search the history interactively:

```text
Ctrl + R
```

This is useful when repeating long bioinformatics commands.

---

## 17. Combining Commands in a Bioinformatics Workflow

The following examples demonstrate how common Linux commands can support sequencing analysis.

### Example 1: Count FASTQ files

```bash
find raw_data/ -type f -name "*.fastq.gz" | wc -l
```

### Example 2: List FASTQ file sizes

```bash
ls -lh raw_data/*.fastq.gz
```

### Example 3: Inspect the first four FASTQ lines

```bash
zcat raw_data/sample.fastq.gz | head -n 4
```

### Example 4: Count reads in a FASTQ file

```bash
zcat raw_data/sample.fastq.gz | awk 'END {print NR / 4}'
```

This assumes standard four-line FASTQ records.

### Example 5: Run FastQC on all compressed FASTQ files

```bash
mkdir -p fastqc_results

for file in raw_data/*.fastq.gz
do
    fastqc "$file" -o fastqc_results/
done
```

### Example 6: Check whether FastQC reports were generated

```bash
find fastqc_results/ -type f -name "*.html"
```

### Example 7: Create a file inventory

```bash
find raw_data/ -type f > raw_data_file_list.txt
```

### Example 8: Count files by extension

```bash
find raw_data/ -type f -name "*.fastq.gz" | wc -l
```

These commands provide basic file management and quality-control support. They do not replace the actual biological and statistical analysis performed by specialised tools.

---

## 18. Common Linux Errors and Troubleshooting

### Error 1: No such file or directory

Example:

```text
bash: cd: results: No such file or directory
```

Possible causes:

- Directory does not exist.
- Incorrect spelling.
- Incorrect path.
- Wrong working directory.

Check:

```bash
pwd
ls
```

### Error 2: Permission denied

Possible causes:

- Missing read permission.
- Missing write permission.
- Script is not executable.
- Restricted directory access.

Check:

```bash
ls -l filename
```

For a script:

```bash
chmod +x script.sh
```

### Error 3: Command not found

Possible causes:

- Software is not installed.
- Executable is not in PATH.
- Incorrect command name.
- Environment is not activated.

Check:

```bash
which program_name
```

If necessary, verify installation and PATH configuration.

### Error 4: Not enough disk space

Check:

```bash
df -h
```

Inspect project size:

```bash
du -sh project/
```

Remove only confirmed unnecessary files.

### Error 5: A command appears to be stuck

Possible causes:

- Large input file.
- Resource-intensive computation.
- Waiting for input.
- Process running in the background.
- Software error.

Check:

```bash
top
```

Use another terminal to inspect the process before deciding whether to stop it.

### Error 6: Wildcard does not match files

Example:

```bash
ls *.fastq.gz
```

If no files match, check:

```bash
pwd
find . -name "*.fastq.gz"
```

The files may be in another directory or use a different extension.

---

## 19. Best Practices for Bioinformatics File Management

1. Keep raw sequencing data separate from processed data.
2. Never overwrite original FASTQ files during preprocessing.
3. Use descriptive file and directory names.
4. Store analysis outputs in dedicated directories.
5. Save commands and parameters.
6. Record software versions.
7. Keep logs for long-running workflows.
8. Check disk space before processing large datasets.
9. Avoid running multiple resource-intensive jobs without checking available memory.
10. Use relative or clearly defined project paths.
11. Verify output files after each workflow step.
12. Keep backup copies of important scripts and metadata.

### Suggested project structure

```text
RNAseq_Project/
│
├── raw_data/
│   ├── sample1.fastq.gz
│   └── sample2.fastq.gz
│
├── metadata/
│   └── sample_metadata.tsv
│
├── fastqc_results/
│
├── trimmed_reads/
│
├── alignment/
│
├── counts/
│
├── scripts/
│
├── logs/
│
└── results/
```

---

## 20. Chapter Summary

This chapter introduced frequently used Linux commands for bioinformatics.

The most important commands to remember are:

| Command | Main purpose |
|---|---|
| `pwd` | Show current directory |
| `ls` | List files |
| `cd` | Change directory |
| `mkdir` | Create directories |
| `touch` | Create an empty file |
| `cp` | Copy files |
| `mv` | Move or rename files |
| `rm` | Remove files |
| `cat` | Display file contents |
| `head` | Display beginning of a file |
| `tail` | Display end of a file |
| `less` | Read files interactively |
| `wc` | Count lines, words and bytes |
| `find` | Search for files |
| `grep` | Search for text |
| `cut` | Extract columns |
| `sort` | Sort text |
| `uniq` | Identify consecutive duplicate lines |
| `awk` | Process structured text |
| `gzip` | Compress files |
| `zcat` | Read gzip-compressed files |
| `chmod` | Change permissions |
| `ps` | Display processes |
| `top` | Monitor system activity |
| `df` | Check filesystem space |
| `du` | Check file and directory sizes |

These commands form the foundation for working efficiently with sequencing datasets and bioinformatics software in Linux.

---

## 21. Further Documentation

- GNU Coreutils:
  https://www.gnu.org/software/coreutils/manual/coreutils.html

- GNU Findutils:
  https://www.gnu.org/software/findutils/manual/

- GNU Grep:
  https://www.gnu.org/software/grep/manual/

- GNU Awk:
  https://www.gnu.org/software/gawk/manual/

- Ubuntu documentation:
  https://help.ubuntu.com/

- Microsoft WSL documentation:
  https://learn.microsoft.com/en-us/windows/wsl/
