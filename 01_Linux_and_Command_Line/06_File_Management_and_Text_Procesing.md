
# 06. File Management and Text Processing

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Inspect the contents and properties of files.
- Read text files directly from the terminal.
- Display specific portions of large files.
- Count lines, words, and characters.
- Edit text files using a terminal-based text editor.
- Redirect command output into files.
- Append information to existing files.
- Combine commands using pipes.
- Perform basic text transformations.
- Compare the contents of two files.
- Compress and decompress files.
- Create and extract archive files.
- Understand the importance of file handling in bioinformatics workflows.

---

## 2. Understanding Text Files in Linux

A **text file** stores information as readable characters.

Examples include:

- `.txt` — plain text files.
- `.csv` — comma-separated values.
- `.tsv` — tab-separated values.
- `.sh` — shell scripts.
- `.R` — R scripts.
- `.fasta` — nucleotide or protein sequences.
- `.fastq` — sequencing reads and quality information.
- `.sam` — text-based sequence alignment files.
- `.vcf` — variant information.

Text files are commonly used in bioinformatics because they allow researchers and computational tools to exchange structured information.

### 2.1 Text Files vs Binary Files

Files can contain text or binary data.

| Text files | Binary files |
|---|---|
| Store information as readable characters | Store information in a binary representation |
| Can often be inspected using text-reading commands | Usually require specialised software or tools |
| Examples: FASTA, FASTQ, SAM, CSV, TSV | Examples: BAM, CRAM, many image formats |

**Important:** Some bioinformatics formats are text-based, while others are binary. A binary file should not be treated as an ordinary text file.

For example:

- FASTA files store sequence information as text.
- FASTQ files store sequencing reads and quality scores as text.
- SAM files store alignment information as text.
- BAM files store alignment information in a compressed binary format.

---

## 3. Inspecting Files

Before processing a file, it is useful to understand its type, size, and basic properties.

### 3.1 Identify the File Type

Use:

```bash
file filename
```

Example:

```bash
file sample.fastq
```

Possible output:

```text
sample.fastq: ASCII text
```

The output depends on the actual file contents.

The `file` command examines the contents of a file to identify its likely format.

**Important:** A filename extension alone does not guarantee that a file contains the expected data format.

### 3.2 Display File Information

Use:

```bash
stat filename
```

Example:

```bash
stat sample.fastq
```

This displays detailed file metadata, including:

- File size.
- File type.
- File permissions.
- Owner and group.
- Access time.
- Modification time.
- Change time.

The `stat` command is useful when checking whether a file has been modified or identifying its size and timestamps.

### 3.3 Check File Size

Use:

```bash
du -h sample.fastq
```

This estimates the disk space occupied by the file.

To display the exact file size in bytes, use:

```bash
stat -c %s sample.fastq
```

### 3.4 Check the Number of Files in a Directory

Use:

```bash
ls -1 | wc -l
```

Explanation:

- `ls -1` displays one directory entry per line.
- `wc -l` counts the lines.

This gives the number of visible entries listed in the current directory.

**Note:** This simple method does not count hidden entries and may behave differently depending on the filenames and command options. For an exact count of all immediate entries, including hidden ones other than `.` and `..`, use:

```bash
find . -mindepth 1 -maxdepth 1 | wc -l
```

The `find` command will be covered in the searching and filtering chapter.

---

## 4. Reading Text Files

Linux provides several commands for displaying file contents directly in the terminal.

The most commonly used commands are:

- `cat`
- `less`
- `more`
- `head`
- `tail`

### 4.1 The `cat` Command

`cat` stands for concatenate.

It can display the contents of one or more files and combine files.

Syntax:

```bash
cat filename
```

Example:

```bash
cat sample_information.csv
```

This displays the complete contents of the file.

Example file content:

```text
sample_id,condition
S01,control
S02,control
S03,treated
S04,treated
```

### 4.2 Display Multiple Files

Example:

```bash
cat file1.txt file2.txt
```

This displays the contents of both files sequentially.

### 4.3 Display Line Numbers

Use:

```bash
cat -n sample_information.csv
```

The `-n` option displays line numbers alongside the file contents.

Example output:

```text
1  sample_id,condition
2  S01,control
3  S02,control
4  S03,treated
5  S04,treated
```

### 4.4 Important Limitation of `cat`

`cat` displays the entire contents of a file.

It is suitable for small text files but may not be convenient for very large files.

For example, displaying a large sequencing file containing millions of reads can produce an enormous amount of terminal output.

For large files, use `less`, `head`, or `tail` instead.

---

## 5. Viewing Large Files with `less` and `more`

### 5.1 The `less` Command

`less` allows users to view a file one screen at a time.

Syntax:

```bash
less filename
```

Example:

```bash
less sample_information.csv
```

Useful keyboard controls:

| Key | Function |
|---|---|
| `Space` | Move down one screen |
| `b` | Move up one screen |
| `Enter` | Move down one line |
| `g` | Move to the beginning |
| `G` | Move to the end |
| `/word` | Search forward for a word |
| `n` | Move to the next search result |
| `q` | Exit |

**Why is `less` useful?**

It allows users to inspect large text files without printing the entire file to the terminal at once.

### 5.2 The `more` Command

`more` also displays a file one screen at a time.

Example:

```bash
more sample_information.csv
```

It provides basic page-by-page navigation.

`less` generally offers more navigation and search features than `more`.

### 5.3 Which Command Should You Use?

| Command | Best Use |
|---|---|
| `cat` | Display small files or combine files |
| `less` | Inspect large text files interactively |
| `more` | View files one screen at a time |
| `head` | Inspect the beginning of a file |
| `tail` | Inspect the end of a file |

---

## 6. Displaying Specific Parts of a File

Sometimes it is unnecessary to display an entire file.

The `head` and `tail` commands allow users to inspect selected portions.

### 6.1 The `head` Command

`head` displays the first 10 lines of a file by default.

Syntax:

```bash
head filename
```

Example:

```bash
head sample_information.csv
```

### 6.2 Display a Specific Number of Lines

Use:

```bash
head -n 5 sample_information.csv
```

This displays the first five lines.

The `-n` option specifies the number of lines.

### 6.3 The `tail` Command

`tail` displays the last 10 lines of a file by default.

Syntax:

```bash
tail filename
```

Example:

```bash
tail sample_information.csv
```

### 6.4 Display a Specific Number of Lines

Use:

```bash
tail -n 5 sample_information.csv
```

This displays the last five lines.

### 6.5 Monitor a File as It Changes

Use:

```bash
tail -f analysis.log
```

The `-f` option follows the file and displays new lines as they are added.

This is useful when monitoring a running analysis that writes progress information to a log file.

To stop monitoring, press:

```text
Ctrl + C
```

### 6.6 Inspecting FASTQ Files

FASTQ files contain sequencing reads and their associated quality scores.

Each read is represented by four lines:

1. Read identifier.
2. Nucleotide sequence.
3. Separator line.
4. Quality score string.

Example:

```text
@READ_001
ATGCTAGCTAGCTAAC
+
FFFFFFFFFFFFFFFF
```

To inspect the first four lines:

```bash
head -n 4 sample.fastq
```

To inspect the first eight lines:

```bash
head -n 8 sample.fastq
```

The first eight lines contain two FASTQ records if the file follows the standard four-line FASTQ structure.

**Important:** Some sequencing formats and workflows support additional FASTQ representations. Always check the format before assuming every record has exactly four lines.

---

## 7. Counting Information with `wc`

`wc` stands for **Word Count**.

It can count lines, words, bytes, and characters.

Syntax:

```bash
wc filename
```

Example:

```bash
wc sample_information.csv
```

The output contains:

- Number of lines.
- Number of words.
- Number of bytes.
- Filename.

### 7.1 Count Lines

Use:

```bash
wc -l sample_information.csv
```

The `-l` option counts lines.

### 7.2 Count Words

Use:

```bash
wc -w sample_information.csv
```

The `-w` option counts words.

### 7.3 Count Bytes

Use:

```bash
wc -c sample_information.csv
```

The `-c` option counts bytes.

### 7.4 Count Characters

Use:

```bash
wc -m sample_information.csv
```

The `-m` option counts characters according to the current locale.

The number of characters and bytes may differ when a file contains multibyte characters.

### 7.5 Count FASTQ Reads

For a standard four-line FASTQ file, the number of reads can be estimated by dividing the total number of lines by four.

Example:

```bash
wc -l sample.fastq
```

If the output reports:

```text
400000 sample.fastq
```

The estimated number of reads is:

```text
400000 / 4 = 100000 reads
```

A simple calculation using Bash:

```bash
echo $((400000 / 4))
```

Output:

```text
100000
```

For an actual FASTQ file, the calculation can be performed directly:

```bash
echo $(( $(wc -l < sample.fastq) / 4 ))
```

**Important:** This calculation assumes a standard four-line FASTQ structure and a complete, unwrapped file. Validate the file format before relying on the result.

For compressed FASTQ files, use suitable compressed-file tools rather than applying `wc -l` directly to the compressed binary data.

---

## 8. Editing Text Files in the Terminal

Linux provides terminal-based text editors that allow users to create and modify files.

Two commonly used editors are:

- Nano
- Vim

### 8.1 Nano Text Editor

Nano is a simple, beginner-friendly terminal text editor.

To open or create a file:

```bash
nano sample_information.csv
```

This opens the file in Nano.

If the file does not exist, Nano allows you to create it.

### 8.2 Basic Nano Shortcuts

| Shortcut | Function |
|---|---|
| `Ctrl + O` | Save the file |
| `Enter` | Confirm the filename when saving |
| `Ctrl + X` | Exit Nano |
| `Ctrl + K` | Cut the current line |
| `Ctrl + U` | Paste the cut text |
| `Ctrl + W` | Search within the file |
| `Ctrl + G` | Display help |

The shortcut notation `Ctrl + O` means holding the Control key while pressing O.

### 8.3 Example: Create a Sample Metadata File

Open Nano:

```bash
nano sample_information.csv
```

Enter:

```text
sample_id,condition
S01,control
S02,control
S03,treated
S04,treated
```

Save the file:

1. Press `Ctrl + O`.
2. Press `Enter` to confirm the filename.
3. Press `Ctrl + X` to exit.

Check the contents:

```bash
cat sample_information.csv
```

### 8.4 Vim Text Editor

Vim is a powerful terminal-based text editor.

It has different operating modes, including:

- Normal mode.
- Insert mode.
- Command-line mode.

Open a file:

```bash
vim sample_information.csv
```

Useful basic commands:

| Command | Function |
|---|---|
| `i` | Enter insert mode |
| `Esc` | Return to normal mode |
| `:w` | Save the file |
| `:q` | Quit |
| `:wq` | Save and quit |
| `:q!` | Quit without saving changes |

Vim is widely used in Linux environments, but beginners may find Nano easier initially.

---

## 9. Redirecting Command Output

Linux allows command output to be sent into files instead of displaying it only in the terminal.

This process is called **output redirection**.

Two commonly used operators are:

- `>`
- `>>`

### 9.1 The `>` Operator

The `>` operator redirects output into a file.

Example:

```bash
ls > directory_contents.txt
```

This stores the output of `ls` in `directory_contents.txt`.

If the file already exists, its previous contents are overwritten.

### 9.2 The `>>` Operator

The `>>` operator appends output to an existing file.

Example:

```bash
date >> analysis.log
```

This adds the current date and time to the end of `analysis.log`.

Unlike `>`, it does not remove the existing contents.

### 9.3 Difference Between `>` and `>>`

| Operator | Behaviour |
|---|---|
| `>` | Creates or overwrites a file |
| `>>` | Creates a file if needed or appends to an existing file |

### 9.4 Redirecting Error Messages

Linux separates normal output and error messages.

- Standard output is called `stdout` and uses file descriptor `1`.
- Standard error is called `stderr` and uses file descriptor `2`.

To redirect error messages:

```bash
command_name 2> errors.log
```

To redirect normal output:

```bash
command_name > output.log
```

To redirect both normal output and errors into the same file in Bash:

```bash
command_name > combined.log 2>&1
```

This is useful when recording the output of computational workflows.

### 9.5 Example: Save FastQC Output

Suppose FastQC is run on a sequencing file.

```bash
fastqc sample.fastq -o quality_control/
```

To record the command's normal output and errors in a log:

```bash
fastqc sample.fastq -o quality_control/ > fastqc.log 2>&1
```

The log file records terminal output and error messages.

FastQC also generates its own quality-control report files in the specified output directory.

**Important:** Redirecting terminal output does not replace the actual output files generated by a bioinformatics program.

---

## 10. Combining Commands Using Pipes

A **pipe** (`|`) sends the output of one command directly to another command as input.

This allows users to combine multiple operations without creating an intermediate file.

### 10.1 Basic Pipe Syntax

```bash
command1 | command2
```

The output of `command1` becomes the input of `command2`.

### 10.2 Example: Count Files in a Directory

```bash
ls | wc -l
```

Explanation:

1. `ls` lists directory entries.
2. The pipe (`|`) passes the output to `wc`.
3. `wc -l` counts the lines.

### 10.3 Example: Display the First Five Entries

```bash
ls | head -n 5
```

This displays the first five lines of the directory listing.

### 10.4 Example: Count Lines in Multiple Files

```bash
cat file1.txt file2.txt | wc -l
```

This combines the contents of both files and counts the total number of lines.

### 10.5 Why Are Pipes Important in Bioinformatics?

Pipes allow researchers to connect different command-line tools.

For example, the output of one tool can be passed directly to another tool for further processing.

This is useful for:

- Processing large text files.
- Extracting information.
- Counting records.
- Filtering data.
- Building automated workflows.

The use of pipes with more advanced searching and filtering commands will be covered in the next chapter.

---

## 11. Basic Text Processing Commands

Linux includes several commands for transforming text.

These are especially useful when working with structured biological data.

Common commands include:

- `sort`
- `uniq`
- `cut`
- `paste`
- `tr`
- `sed`

### 11.1 The `sort` Command

`sort` arranges lines of text in a specified order.

Syntax:

```bash
sort filename
```

Example input file:

```text
banana
apple
orange
grape
```

Command:

```bash
sort fruits.txt
```

Output:

```text
apple
banana
grape
orange
```

### 11.2 Sort in Reverse Order

Use:

```bash
sort -r fruits.txt
```

The `-r` option sorts in reverse order.

### 11.3 Sort Numerically

Use:

```bash
sort -n numbers.txt
```

The `-n` option sorts values numerically rather than treating them as ordinary text.

Example input:

```text
20
3
100
10
```

Output:

```text
3
10
20
100
```

### 11.4 The `uniq` Command

`uniq` identifies or removes adjacent repeated lines.

Example input:

```text
geneA
geneA
geneB
geneC
geneC
```

Command:

```bash
uniq genes.txt
```

Output:

```text
geneA
geneB
geneC
```

**Important:** `uniq` only detects repeated lines that are next to each other.

To identify duplicates across an entire file, sort the file first:

```bash
sort genes.txt | uniq
```

To count repeated occurrences:

```bash
sort genes.txt | uniq -c
```

### 11.5 The `cut` Command

`cut` extracts selected sections from each line of a file.

It is particularly useful for simple delimited text files.

Syntax:

```bash
cut -d 'delimiter' -f field_number filename
```

Example input file:

```text
sample_id,condition,age
S01,control,8
S02,control,9
S03,treated,8
```

To extract the first column:

```bash
cut -d ',' -f 1 sample_information.csv
```

Output:

```text
sample_id
S01
S02
S03
```

Explanation:

- `-d ','` specifies a comma delimiter.
- `-f 1` selects the first field.

To extract the second column:

```bash
cut -d ',' -f 2 sample_information.csv
```

To extract the first and third columns:

```bash
cut -d ',' -f 1,3 sample_information.csv
```

**Important:** `cut` works well with simple delimiters. It does not fully interpret complex CSV rules such as quoted fields containing commas. For complex CSV files, use a CSV-aware tool or a programming language such as R or Python.

### 11.6 The `paste` Command

`paste` combines corresponding lines from multiple files.

Example file 1:

```text
S01
S02
S03
```

Example file 2:

```text
control
control
treated
```

Command:

```bash
paste file1.txt file2.txt
```

Output:

```text
S01    control
S02    control
S03    treated
```

By default, `paste` separates fields using a tab.

To specify another delimiter:

```bash
paste -d ',' file1.txt file2.txt
```

Output:

```text
S01,control
S02,control
S03,treated
```

### 11.7 The `tr` Command

`tr` stands for translate or delete characters.

It can replace or remove individual characters.

Example:

```bash
echo "atgc" | tr 'a-z' 'A-Z'
```

Output:

```text
ATGC
```

This converts lowercase letters into uppercase letters.

To replace spaces with underscores:

```bash
echo "RNA sequencing data" | tr ' ' '_'
```

Output:

```text
RNA_sequencing_data
```

### 11.8 The `sed` Command

`sed` is a stream editor used to perform text transformations.

It can search for patterns and replace text.

Example:

```bash
echo "control sample" | sed 's/control/treated/'
```

Output:

```text
treated sample
```

Explanation:

- `s` means substitute.
- `control` is the text to find.
- `treated` is the replacement text.

To replace all occurrences on each line:

```bash
sed 's/control/treated/g' sample_information.txt
```

The `g` flag means global replacement within each line.

By default, `sed` displays the transformed output without changing the original file.

To save changes directly to a file, `sed -i` can be used, but it modifies the original file. Make a backup before using it on important data.

**Important:** These commands perform basic text operations. Complex biological data formats may require specialised parsers to avoid damaging structured information.

---

## 12. Comparing Files

Comparing files is useful when checking whether two versions of a dataset or script are different.

### 12.1 The `diff` Command

`diff` compares two text files line by line.

Syntax:

```bash
diff file1.txt file2.txt
```

Example:

File 1:

```text
geneA
geneB
geneC
```

File 2:

```text
geneA
geneB
geneD
```

Command:

```bash
diff file1.txt file2.txt
```

Possible output:

```text
3c3
< geneC
---
> geneD
```

This indicates that the third line differs between the files.

- `<` indicates content from the first file.
- `>` indicates content from the second file.

### 12.2 Compare Files Without Displaying Differences

Use:

```bash
cmp file1.txt file2.txt
```

`cmp` compares two files byte by byte.

If the files are identical, it produces no output and returns a successful exit status.

If they differ, it reports the first difference.

### 12.3 Why Is File Comparison Useful?

File comparison can help researchers:

- Identify changes between script versions.
- Check whether a metadata file has been modified.
- Compare output files from different processing steps.
- Verify whether two text files are identical.

---

## 13. Compressing and Decompressing Files

Bioinformatics datasets can be very large.

Compression reduces storage requirements and can make data transfer more efficient.

Common compression formats include:

- `.gz`
- `.zip`
- `.tar`
- `.tar.gz`
- `.tgz`

### 13.1 The `gzip` Command

`gzip` compresses files.

Example:

```bash
gzip sample.fastq
```

This creates:

```text
sample.fastq.gz
```

By default, the original uncompressed file is replaced by the compressed version.

### 13.2 Decompress a Gzip File

Use:

```bash
gunzip sample.fastq.gz
```

This decompresses the file and produces:

```text
sample.fastq
```

### 13.3 Preserve the Original File During Compression

Use:

```bash
gzip -k sample.fastq
```

The `-k` option keeps the original file.

The result includes both:

```text
sample.fastq
sample.fastq.gz
```

### 13.4 View Compressed Text Files Without Extracting Them

Use:

```bash
zcat sample.fastq.gz
```

This displays the decompressed contents in the terminal.

For large files, avoid printing the entire contents.

Instead, use:

```bash
zcat sample.fastq.gz | head -n 8
```

This displays the first eight lines without creating an uncompressed copy.

### 13.5 Count Lines in a Compressed File

Use:

```bash
zcat sample.fastq.gz | wc -l
```

This decompresses the data into the pipe and counts the lines.

The original compressed file remains unchanged.

### 13.6 The `zip` Command

The `zip` utility creates ZIP archives.

Example:

```bash
zip project.zip sample_information.csv analysis.R
```

This creates an archive containing the two specified files.

To compress a directory and its contents:

```bash
zip -r project.zip RNAseq_project/
```

The `-r` option includes files and subdirectories recursively.

### 13.7 Extract a ZIP Archive

Use:

```bash
unzip project.zip
```

This extracts the archive contents into the current directory.

To list archive contents without extracting them:

```bash
unzip -l project.zip
```

---

## 14. Creating and Extracting Archive Files

Compression and archiving are related but different operations.

**Compression** reduces the size of data.

**Archiving** combines multiple files and directories into a single archive.

The `tar` command is commonly used to create and manage archives in Linux.

### 14.1 Create a TAR Archive

Syntax:

```bash
tar -cvf archive_name.tar directory_name/
```

Example:

```bash
tar -cvf RNAseq_project.tar RNAseq_project/
```

Options:

- `-c` creates a new archive.
- `-v` displays the files being processed.
- `-f` specifies the archive filename.

### 14.2 Extract a TAR Archive

Use:

```bash
tar -xvf RNAseq_project.tar
```

Options:

- `-x` extracts files.
- `-v` displays the files being extracted.
- `-f` specifies the archive filename.

### 14.3 Create a Compressed TAR Archive

Use:

```bash
tar -czvf RNAseq_project.tar.gz RNAseq_project/
```

Options:

- `-c` creates an archive.
- `-z` compresses it using gzip.
- `-v` displays processed files.
- `-f` specifies the archive filename.

### 14.4 Extract a Compressed TAR Archive

Use:

```bash
tar -xzvf RNAseq_project.tar.gz
```

This extracts the contents of the gzip-compressed TAR archive.

### 14.5 List Archive Contents

To inspect the contents without extracting:

```bash
tar -tzvf RNAseq_project.tar.gz
```

### 14.6 Compression and Archive Command Summary

| Command | Purpose |
|---|---|
| `gzip file` | Compress a file |
| `gunzip file.gz` | Decompress a gzip file |
| `gzip -k file` | Compress while keeping the original |
| `zcat file.gz` | Display compressed text contents |
| `zip archive.zip file` | Create a ZIP archive |
| `unzip archive.zip` | Extract a ZIP archive |
| `tar -cvf archive.tar directory/` | Create a TAR archive |
| `tar -xvf archive.tar` | Extract a TAR archive |
| `tar -czvf archive.tar.gz directory/` | Create a gzip-compressed TAR archive |
| `tar -xzvf archive.tar.gz` | Extract a gzip-compressed TAR archive |

**Bioinformatics note:** FASTQ files are commonly distributed in gzip-compressed form, such as `sample.fastq.gz`. Many bioinformatics tools can read compressed FASTQ files directly, so manual decompression is often unnecessary.

---

## 15. Practical Exercise: Inspect and Process a Sample Dataset

In this exercise, you will create a small text file and practise reading, counting, transforming, comparing, and compressing its contents.

The exercise uses artificial sample information, not real sequencing data.

### Step 1: Enter Your Practice Directory

```bash
cd ~/Embryo_RNAseq_Practice
```

Check your location:

```bash
pwd
```

### Step 2: Create a Sample Metadata File

Open Nano:

```bash
nano sample_information.csv
```

Enter:

```text
sample_id,condition,developmental_stage
S01,control,stage_1
S02,control,stage_1
S03,treated,stage_2
S04,treated,stage_2
S05,treated,stage_3
```

Save and exit Nano.

### Step 3: Inspect the File

```bash
cat sample_information.csv
```

Check the first three lines:

```bash
head -n 3 sample_information.csv
```

Check the last two lines:

```bash
tail -n 2 sample_information.csv
```

### Step 4: Count the Lines

```bash
wc -l sample_information.csv
```

Expected output:

```text
6 sample_information.csv
```

There are six lines, including the header.

### Step 5: Extract the Sample IDs

```bash
cut -d ',' -f 1 sample_information.csv
```

Expected output:

```text
sample_id
S01
S02
S03
S04
S05
```

### Step 6: Save the Extracted Column

```bash
cut -d ',' -f 1 sample_information.csv > sample_ids.txt
```

Inspect the new file:

```bash
cat sample_ids.txt
```

### Step 7: Append a Note to a Log File

```bash
echo "Metadata file inspected" >> analysis.log
```

Check:

```bash
cat analysis.log
```

### Step 8: Sort a List of Sample IDs

```bash
sort sample_ids.txt
```

Save the sorted output:

```bash
sort sample_ids.txt > sorted_sample_ids.txt
```

### Step 9: Compare the Files

```bash
diff sample_ids.txt sorted_sample_ids.txt
```

The output will depend on whether the original file was already sorted.

If the two files are identical, `diff` produces no output.

### Step 10: Compress the Metadata File

```bash
gzip -k sample_information.csv
```

Check the directory:

```bash
ls -lh
```

You should see both:

```text
sample_information.csv
sample_information.csv.gz
```

### Step 11: Inspect the Compressed File

```bash
zcat sample_information.csv.gz | head -n 3
```

This displays the first three lines without manually extracting the compressed file.

### Step 12: Create an Archive

```bash
tar -czvf metadata_backup.tar.gz sample_information.csv sample_ids.txt
```

List the archive contents:

```bash
tar -tzvf metadata_backup.tar.gz
```

**Exercise completed:** You have practised inspecting, reading, editing, counting, extracting, transforming, comparing, compressing, and archiving text files.

---

## 16. Common Errors and Troubleshooting

### 16.1 File Not Found

Example:

```text
cat: sample_information.csv: No such file or directory
```

Possible reasons:

- The file does not exist.
- The filename was typed incorrectly.
- The current directory is incorrect.
- Uppercase and lowercase letters do not match.

Check:

```bash
pwd
ls
```

### 16.2 Cannot Open a Compressed File

Example:

```text
gzip: sample.fastq.gz: No such file or directory
```

Check the filename and location:

```bash
ls -lh
```

Also check whether the file has already been decompressed.

### 16.3 Permission Denied While Editing

Example:

```text
Error writing file: Permission denied
```

The current user may not have permission to modify the file or its parent directory.

Check the file permissions and ownership before attempting to change them.

### 16.4 Accidentally Overwriting a File

Using:

```bash
command > output.txt
```

overwrites the previous contents of `output.txt`.

If you want to preserve existing contents and add new information, use:

```bash
command >> output.txt
```

### 16.5 Very Large Terminal Output

Using:

```bash
cat large_file.txt
```

may produce too much output.

Instead, use:

```bash
less large_file.txt
```

or:

```bash
head -n 20 large_file.txt
```

### 16.6 Incorrect FASTQ Read Count

Dividing the number of lines by four only works for a complete FASTQ file using the standard four-line record structure.

Check the format and file integrity before interpreting the result.

For compressed files, use:

```bash
zcat sample.fastq.gz | wc -l
```

Do not use ordinary `wc -l` directly on the compressed file to count sequencing records.

---

## 17. Best Practices for Bioinformatics File Handling

1. Inspect input files before processing them.
2. Confirm file formats rather than relying only on extensions.
3. Use `head` and `less` when inspecting large text files.
4. Keep original input data unchanged.
5. Save transformed files separately.
6. Use meaningful output filenames.
7. Record important commands and errors in log files.
8. Use compressed formats when appropriate to reduce storage requirements.
9. Check archive contents before extracting them.
10. Back up important scripts and metadata.
11. Use specialised tools for complex biological data formats.
12. Validate processed files before using them in downstream analysis.

---

## 18. Key Takeaways

- `file` identifies the likely type of a file.
- `stat` displays detailed file metadata.
- `cat` displays and combines text files.
- `less` and `more` allow interactive file inspection.
- `head` displays the beginning of a file.
- `tail` displays the end of a file and can monitor growing log files.
- `wc` counts lines, words, bytes, and characters.
- Nano and Vim are terminal-based text editors.
- `>` redirects output and overwrites an existing file.
- `>>` appends output to a file.
- `|` passes the output of one command to another.
- `sort`, `uniq`, `cut`, `paste`, `tr`, and `sed` perform basic text processing.
- `diff` and `cmp` compare files.
- `gzip` and `gunzip` compress and decompress files.
- `tar` creates and extracts archives.
- Careful file handling supports reliable and reproducible bioinformatics workflows.

---

## 19. References and Further Reading

1. GNU Coreutils Manual: https://www.gnu.org/software/coreutils/manual/
2. GNU Bash Manual: https://www.gnu.org/software/bash/manual/
3. GNU Sed Manual: https://www.gnu.org/software/sed/manual/
4. GNU Tar Manual: https://www.gnu.org/software/tar/manual/
5. Nano Text Editor Documentation: https://www.nano-editor.org/docs.php
6. Vim Documentation: https://www.vim.org/docs.php
7. Ubuntu Documentation: https://help.ubuntu.com/
