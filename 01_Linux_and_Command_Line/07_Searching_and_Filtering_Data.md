
# 07. Searching and Filtering Data

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Search for specific words, patterns, and text within files.
- Use `grep` to identify matching lines.
- Perform case-insensitive searches.
- Search for exact words and multiple patterns.
- Use regular expressions for more flexible searches.
- Search through multiple files and directories.
- Locate files using the `find` command.
- Filter command output using pipes.
- Combine searching and filtering commands.
- Extract relevant information from biological data files.
- Apply searching techniques to common bioinformatics workflows.

---

## 2. Introduction to Searching and Filtering

Bioinformatics involves working with large datasets containing thousands or millions of records.

Opening an entire file to locate one particular gene, sequence identifier, sample name, or result can be inefficient.

Linux provides command-line tools that allow users to search and filter information directly.

**Searching** identifies information that matches a specified word or pattern.

**Filtering** selects relevant information from a larger dataset based on specified conditions.

For example, a researcher may need to:

- Find a particular gene in a gene list.
- Identify sequencing reads containing a particular sequence.
- Search for a sample identifier in a metadata file.
- Locate all FASTQ files in a project directory.
- Find error messages in a log file.
- Extract records associated with a particular chromosome.

Common Linux commands used for searching and filtering include:

| Command | Purpose |
|---|---|
| `grep` | Search for matching text or patterns |
| `find` | Locate files and directories |
| `locate` | Search for files using a filename database |
| `which` | Locate an executable command |
| `whereis` | Locate binary, source, and manual files |
| `sort` | Sort lines of text |
| `uniq` | Identify or remove adjacent duplicate lines |
| `cut` | Extract selected fields |
| `wc` | Count lines, words, and characters |

Some commands were introduced in Chapter 06. In this chapter, we will combine them to build useful searching workflows.

---

## 3. Searching Text Using `grep`

`grep` is one of the most commonly used Linux commands for searching text.

It searches files or input streams for lines matching a specified pattern.

The name comes from the phrase **Global Regular Expression Print**.

### 3.1 Basic Syntax

```bash
grep "pattern" filename
```

Where:

- `grep` is the search command.
- `"pattern"` is the word or text to search for.
- `filename` is the file being searched.

### 3.2 Example: Search for a Word

Create a sample file:

```bash
nano genes.txt
```

Enter:

```text
OCT4
SOX2
NANOG
GATA6
CDX2
SOX2
POU5F1
```

Save and exit.

Search for `SOX2`:

```bash
grep "SOX2" genes.txt
```

Expected output:

```text
SOX2
SOX2
```

The command displays every line containing the specified pattern.

### 3.3 Search for a Word in Multiple Files

Syntax:

```bash
grep "pattern" file1 file2
```

Example:

```bash
grep "SOX2" genes.txt sample_genes.txt
```

This searches both files for lines containing `SOX2`.

### 3.4 Case-Insensitive Search

By default, `grep` distinguishes between uppercase and lowercase letters.

For example:

```bash
grep "sox2" genes.txt
```

This will not match `SOX2`.

To ignore case differences, use:

```bash
grep -i "sox2" genes.txt
```

The `-i` option performs a case-insensitive search.

### 3.5 Display Line Numbers

Use:

```bash
grep -n "SOX2" genes.txt
```

The `-n` option displays the line number of each matching line.

Example output:

```text
2:SOX2
6:SOX2
```

Line numbers are useful when locating information within large files.

### 3.6 Search for Exact Words

Sometimes a pattern may occur as part of a longer word.

For example, searching for `CAT` may also match:

```text
CATCH
CATALOGUE
CAT
```

To search for an exact word, use:

```bash
grep -w "CAT" genes.txt
```

The `-w` option matches the pattern as a whole word.

### 3.7 Search for a Pattern Without Displaying Matching Lines

Use:

```bash
grep -q "SOX2" genes.txt
```

The `-q` option runs quietly.

It does not display matching lines. Instead, the command returns an exit status indicating whether a match was found.

This is useful inside scripts and automated workflows.

### 3.8 Display Only the Number of Matching Lines

Use:

```bash
grep -c "SOX2" genes.txt
```

The `-c` option counts the number of matching lines in the file.

Example output:

```text
2
```

**Important:** `grep -c` counts matching lines, not necessarily the total number of occurrences of the pattern within those lines.

### 3.9 Display Lines That Do Not Match

Use:

```bash
grep -v "SOX2" genes.txt
```

The `-v` option inverts the search and displays lines that do not contain the specified pattern.

### 3.10 Display Matching Lines with Context

Sometimes it is useful to inspect the lines surrounding a match.

Display two lines before a match:

```bash
grep -B 2 "SOX2" genes.txt
```

Display two lines after a match:

```bash
grep -A 2 "SOX2" genes.txt
```

Display two lines both before and after a match:

```bash
grep -C 2 "SOX2" genes.txt
```

Options:

- `-B` means before.
- `-A` means after.
- `-C` means context.

These options are particularly useful when inspecting log files and structured text.

---

## 4. Searching for Multiple Patterns

A researcher may need to search for several genes or identifiers simultaneously.

### 4.1 Search Using Extended Regular Expressions

Use:

```bash
grep -E "SOX2|OCT4|NANOG" genes.txt
```

The `-E` option enables extended regular expressions.

The vertical bar (`|`) means OR.

The command searches for lines containing:

- SOX2
- OCT4
- NANOG

### 4.2 Search Using Multiple `-e` Options

Another method is:

```bash
grep -e "SOX2" -e "OCT4" -e "NANOG" genes.txt
```

Each `-e` option specifies an additional search pattern.

### 4.3 Search for Multiple Genes Without Considering Case

Use:

```bash
grep -Ei "sox2|oct4|nanog" genes.txt
```

This combines:

- `-E` for extended regular expressions.
- `-i` for case-insensitive matching.

### 4.4 Search for Lines Beginning with a Specific Pattern

Use:

```bash
grep "^SOX2" genes.txt
```

The caret (`^`) represents the beginning of a line in a regular expression.

This matches lines beginning with `SOX2`.

### 4.5 Search for Lines Ending with a Specific Pattern

Use:

```bash
grep "SOX2$" genes.txt
```

The dollar sign (`$`) represents the end of a line.

This matches lines ending with `SOX2`.

---

## 5. Introduction to Regular Expressions

A **regular expression**, often called a regex, is a pattern used to identify specific text.

Regular expressions allow users to search for more than just exact words.

They are useful when biological data contains:

- Repeated patterns.
- Specific identifiers.
- Structured gene names.
- Sample naming conventions.
- Sequence-related text patterns.

### 5.1 Common Regular Expression Symbols

| Symbol | Meaning | Example |
|---|---|---|
| `.` | Any single character except newline | `S.M` |
| `^` | Beginning of a line | `^SOX2` |
| `$` | End of a line | `SOX2$` |
| `*` | Zero or more repetitions of the preceding expression | `A*` |
| `+` | One or more repetitions of the preceding expression | `A+` |
| `?` | Zero or one occurrence of the preceding expression | `colou?r` |
| `[ABC]` | Any one character from the set | `[ABC]` |
| `[0-9]` | Any digit from 0 to 9 | `S[0-9]` |
| `[A-Z]` | Any uppercase letter | `[A-Z]` |
| `[^ABC]` | Any character except those listed | `[^ABC]` |
| `\|` | OR in extended regular expressions | `SOX2\|OCT4` |

**Note:** Some regular expression symbols require escaping when used with basic `grep`. The examples in this chapter use `grep -E` where extended syntax is required.

### 5.2 Search for Sample Identifiers

Suppose a file contains:

```text
S01
S02
S03
C01
C02
T01
T02
```

Search for identifiers beginning with `S`:

```bash
grep "^S" sample_ids.txt
```

Search for identifiers beginning with `C`:

```bash
grep "^C" sample_ids.txt
```

### 5.3 Search for Identifiers Containing Numbers

Use:

```bash
grep -E "[0-9]" sample_ids.txt
```

This searches for lines containing at least one digit.

### 5.4 Search for a Specific Identifier Format

Use:

```bash
grep -E "^S[0-9]{2}$" sample_ids.txt
```

This matches:

- S01
- S02
- S03

Explanation:

- `^` marks the beginning.
- `S` matches the letter S.
- `[0-9]` matches a digit.
- `{2}` requires exactly two digits.
- `$` marks the end.

### 5.5 Search for a DNA Sequence Pattern

Suppose a text file contains:

```text
ATGCTAGC
TTGCAACC
ATGAAATG
CCGGTATA
```

To find lines beginning with `ATG`:

```bash
grep "^ATG" sequences.txt
```

To find lines ending with `TATA`:

```bash
grep "TATA$" sequences.txt
```

**Important:** These are simple text searches. They do not perform biological sequence alignment, motif discovery, or similarity analysis.

---

## 6. Searching Within Multiple Files and Directories

The `grep` command can search across several files and entire directory structures.

### 6.1 Search All Files in a Directory

Use:

```bash
grep "SOX2" *
```

This searches files matched by `*` in the current directory.

It may also display errors when the directory contains subdirectories or non-text files.

### 6.2 Search Recursively

Use:

```bash
grep -r "SOX2" project_directory/
```

The `-r` option searches recursively through the directory and its subdirectories.

### 6.3 Display Filenames Containing a Match

Use:

```bash
grep -rl "SOX2" project_directory/
```

Options:

- `-r` searches recursively.
- `-l` displays only filenames containing matches.

This is useful when searching through many scripts or result files.

### 6.4 Display Filenames Without Matching Results

Use:

```bash
grep -rL "SOX2" project_directory/
```

The `-L` option displays files that do not contain a match.

### 6.5 Search Only Specific File Types

Example:

```bash
grep -r --include="*.txt" "SOX2" project_directory/
```

This searches only files ending in `.txt`.

To search shell scripts:

```bash
grep -r --include="*.sh" "fastqc" project_directory/
```

To search R scripts:

```bash
grep -r --include="*.R" "DESeq2" project_directory/
```

### 6.6 Exclude Specific File Types

Example:

```bash
grep -r --exclude="*.log" "SOX2" project_directory/
```

This searches recursively but excludes files ending in `.log`.

### 6.7 Search Without Displaying Permission Errors

Use:

```bash
grep -r "SOX2" project_directory/ 2>/dev/null
```

This redirects standard error to `/dev/null`.

It suppresses error messages, such as permission-denied messages.

**Important:** Suppressing errors does not fix permission problems. Use it only when you understand why those messages are not needed.

---

## 7. Locating Files Using `find`

The `find` command searches for files and directories within a specified directory hierarchy.

Unlike `grep`, which searches file contents, `find` searches for filesystem entries based on conditions such as:

- Filename.
- File type.
- File size.
- Modification time.
- Directory location.

### 7.1 Basic Syntax

```bash
find starting_directory search_condition
```

### 7.2 Find a File by Name

Example:

```bash
find . -name "sample_information.csv"
```

The dot (`.`) means the current working directory.

This searches for a file with the specified name in the current directory and its subdirectories.

### 7.3 Search Without Considering Uppercase and Lowercase

Use:

```bash
find . -iname "sample_information.csv"
```

The `-iname` option performs a case-insensitive filename search.

### 7.4 Find All FASTQ Files

Use:

```bash
find . -name "*.fastq"
```

This locates files ending in `.fastq`.

To include compressed FASTQ files:

```bash
find . -name "*.fastq.gz"
```

To locate both formats:

```bash
find . -type f \( -name "*.fastq" -o -name "*.fastq.gz" \)
```

Explanation:

- `-type f` selects regular files.
- `-name` specifies a filename pattern.
- `-o` means OR.
- `\(` and `\)` group conditions.

### 7.5 Find Directories Only

Use:

```bash
find . -type d
```

The `-type d` condition selects directories.

### 7.6 Find Files Only

Use:

```bash
find . -type f
```

The `-type f` condition selects regular files.

### 7.7 Find Files by Extension

Example:

```bash
find . -name "*.csv"
```

This locates CSV files.

Other examples:

```bash
find . -name "*.R"
find . -name "*.sh"
find . -name "*.fasta"
find . -name "*.vcf"
```

### 7.8 Find Files Larger Than a Specified Size

Example:

```bash
find . -type f -size +100M
```

This locates regular files larger than 100 megabytes.

Other size units include:

- `k` for kilobytes.
- `M` for megabytes.
- `G` for gigabytes.

Example:

```bash
find . -type f -size +1G
```

This searches for files larger than 1 gigabyte.

### 7.9 Find Recently Modified Files

Use:

```bash
find . -type f -mtime -1
```

This locates files modified less than 24 hours ago.

Another example:

```bash
find . -type f -mtime +7
```

This locates files modified more than seven 24-hour periods ago.

### 7.10 Find Empty Files

Use:

```bash
find . -type f -empty
```

This identifies empty regular files.

This can be useful for checking whether expected output files contain data.

### 7.11 Find Files and Display Their Details

Use:

```bash
find . -type f -name "*.fastq.gz" -exec ls -lh {} \;
```

Explanation:

- `find` searches for matching files.
- `-exec` runs another command on each match.
- `ls -lh` displays detailed file information.
- `{}` represents the current matched file.
- `\;` marks the end of the `-exec` command.

---

## 8. Understanding `locate`, `which`, and `whereis`

Linux provides additional commands for finding files and executables.

### 8.1 The `locate` Command

`locate` searches for files using a previously generated filename database.

Example:

```bash
locate sample_information.csv
```

It can be faster than searching the entire filesystem with `find`.

However, it may not identify files created after the database was last updated.

On Ubuntu, the `locate` command may need to be installed separately.

Depending on the installed implementation, the database can be updated using:

```bash
sudo updatedb
```

Use `locate` when you need a quick filename search across the system.

### 8.2 The `which` Command

`which` identifies the executable that would be run when a command is entered.

Example:

```bash
which fastqc
```

Possible output:

```text
/usr/bin/fastqc
```

This indicates that the executable is available at `/usr/bin/fastqc`.

Other examples:

```bash
which R
which python3
which samtools
```

If a command is not available through the shell's executable search path, `which` may produce no result.

### 8.3 The `whereis` Command

`whereis` locates binary files, source files, and manual pages associated with a command.

Example:

```bash
whereis fastqc
```

It provides information about the locations known for that program.

### 8.4 Command Comparison

| Command | Main purpose |
|---|---|
| `find` | Search the filesystem based on conditions |
| `locate` | Search a filename database |
| `which` | Locate an executable used by the shell |
| `whereis` | Locate binary, source, and manual files |
| `grep` | Search the contents of files |

---

## 9. Filtering Command Output Using Pipes

Pipes allow the output of one command to become the input of another.

The pipe symbol is:

```bash
|
```

This is particularly useful when working with large lists of files or biological records.

### 9.1 List Files and Filter by Extension

Example:

```bash
ls | grep ".fastq"
```

This displays directory entries containing `.fastq`.

A more precise filename-ending pattern is:

```bash
ls | grep -E "\.fastq$"
```

The backslash escapes the dot so it represents a literal period.

The `$` marks the end of the line.

### 9.2 Find FASTQ Files and Count Them

Use:

```bash
find . -type f -name "*.fastq" | wc -l
```

This:

1. Finds regular FASTQ files.
2. Passes the file paths to `wc`.
3. Counts the number of matching paths.

To count compressed FASTQ files:

```bash
find . -type f -name "*.fastq.gz" | wc -l
```

### 9.3 Search and Count Matching Lines

Use:

```bash
grep "SOX2" genes.txt | wc -l
```

This counts the number of lines containing `SOX2`.

### 9.4 Search, Sort, and Remove Duplicates

Use:

```bash
grep "SOX2" genes.txt | sort | uniq
```

This:

1. Searches for lines containing `SOX2`.
2. Sorts the matching lines.
3. Removes adjacent duplicate lines.

### 9.5 Count Unique Matching Entries

Use:

```bash
grep "SOX2" genes.txt | sort | uniq -c
```

This displays the number of occurrences of each unique matching line.

### 9.6 Search Multiple Patterns and Save the Results

Use:

```bash
grep -E "SOX2|OCT4|NANOG" genes.txt > selected_genes.txt
```

This searches for the specified genes and saves the matching lines into a new file.

**Important:** `>` overwrites the destination file if it already exists. Use `>>` when you want to append instead.

---

## 10. Searching Biological Data Files

Searching and filtering are common operations in bioinformatics.

The exact approach depends on the file format and the information being retrieved.

### 10.1 Searching a Gene List

Suppose a file contains:

```text
gene_id
SOX2
OCT4
NANOG
GATA6
CDX2
LEFTY2
LHX1
```

Search for genes associated with the required pattern:

```bash
grep -E "SOX2|OCT4|NANOG" gene_list.txt
```

Save the matching entries:

```bash
grep -E "SOX2|OCT4|NANOG" gene_list.txt > pluripotency_gene_list.txt
```

This is a simple text-based extraction. It does not establish biological function or gene expression.

### 10.2 Searching FASTA Files

FASTA files contain nucleotide or protein sequences.

A FASTA record generally contains:

- A header line beginning with `>`.
- One or more sequence lines.

Example:

```text
>sequence_001
ATGCTAGCTAGC
>sequence_002
TTGCAACCGGTA
>sequence_003
ATGAAATGCCGA
```

To identify sequence headers:

```bash
grep "^>" sequences.fasta
```

This displays lines beginning with `>`.

To count FASTA records:

```bash
grep -c "^>" sequences.fasta
```

This counts the number of header lines.

To search for headers containing a specific identifier:

```bash
grep "^>sequence_002" sequences.fasta
```

**Important:** Searching a FASTA file with ordinary `grep` is not a substitute for biological sequence searching or alignment. It also does not automatically retrieve complete records when a match occurs in a sequence line.

### 10.3 Searching FASTQ Files

FASTQ files contain read identifiers, nucleotide sequences, separator lines, and quality scores.

A simplified example:

```text
@READ_001
ATGCTAGC
+
FFFFFFFF
@READ_002
TTGCAACC
+
FFFFFFFF
```

To inspect read identifiers:

```bash
grep "^@" sample.fastq | head
```

This displays lines beginning with `@`.

However, FASTQ files may contain header lines and quality strings with special characters, including `@`. Therefore, a general `grep "^@"` search should not be treated as a fully reliable FASTQ record counter.

For robust FASTQ processing, use format-aware tools such as:

- SeqKit.
- `seqtk`.
- Biopython.
- Other FASTQ-aware utilities.

### 10.4 Searching SAM Files

SAM is a text-based sequence alignment format.

It contains:

- Header lines beginning with `@`.
- Alignment records containing tab-separated fields.

To inspect SAM header lines:

```bash
grep "^@" sample.sam
```

To display alignment records:

```bash
grep -v "^@" sample.sam | head
```

This excludes header lines and displays the first few alignment records.

**Important:** SAM alignment records can contain optional fields and complex information. Use SAMtools for structured alignment filtering and analysis rather than relying on simple text matching for important analytical decisions.

### 10.5 Searching Log Files

Bioinformatics tools often produce log files containing progress messages, warnings, and errors.

To search for error messages:

```bash
grep -i "error" analysis.log
```

To search for warnings:

```bash
grep -i "warning" analysis.log
```

To display line numbers:

```bash
grep -in "error" analysis.log
```

To save error messages:

```bash
grep -i "error" analysis.log > errors.txt
```

This is useful when troubleshooting computational workflows.

---

## 11. Searching and Filtering with `awk`

`awk` is a powerful command-line tool used for processing structured text.

It is particularly useful for files containing columns separated by tabs, commas, or other delimiters.

Unlike basic `grep`, which searches for matching text, `awk` can evaluate conditions on individual fields.

### 11.1 Basic Syntax

```bash
awk 'condition { action }' filename
```

An `awk` program processes the input line by line.

Each line is treated as a record, and individual fields can be accessed using field variables.

### 11.2 Understanding Field Variables

Common `awk` variables:

| Variable | Meaning |
|---|---|
| `$0` | Entire line |
| `$1` | First field |
| `$2` | Second field |
| `$3` | Third field |
| `NF` | Number of fields in the current line |
| `NR` | Current record or line number |
| `FS` | Input field separator |
| `OFS` | Output field separator |

By default, `awk` separates fields using whitespace.

### 11.3 Display the First Column

Example file:

```text
sample_id condition age
S01 control 8
S02 control 9
S03 treated 8
S04 treated 10
```

Command:

```bash
awk '{print $1}' sample_data.txt
```

Output:

```text
sample_id
S01
S02
S03
S04
```

### 11.4 Display Multiple Columns

Use:

```bash
awk '{print $1, $2}' sample_data.txt
```

This displays the first and second fields.

### 11.5 Specify a Delimiter

For comma-separated data:

```bash
awk -F ',' '{print $1}' sample_information.csv
```

The `-F` option specifies the input field separator.

To display the first and third columns:

```bash
awk -F ',' '{print $1, $3}' sample_information.csv
```

### 11.6 Filter Rows Based on a Condition

Example:

```bash
awk -F ',' '$2 == "treated" {print $0}' sample_information.csv
```

This displays rows where the second column contains `treated`.

### 11.7 Filter Numerical Values

Suppose a file contains:

```text
gene expression
SOX2 12
OCT4 8
NANOG 15
GATA6 4
```

Use:

```bash
awk '$2 > 10 {print $0}' expression.txt
```

This displays rows where the second column is greater than 10.

Expected output:

```text
SOX2 12
NANOG 15
```

### 11.8 Count the Number of Records

Use:

```bash
awk 'END {print NR}' sample_data.txt
```

This prints the total number of records or lines processed.

### 11.9 Skip the Header Row

Use:

```bash
awk 'NR > 1 {print $0}' sample_data.txt
```

This displays all lines except the first line.

### 11.10 When Should You Use `awk`?

Use `grep` when you need to find matching text or patterns.

Use `awk` when you need to:

- Extract specific columns.
- Filter rows based on values.
- Perform numerical comparisons.
- Count records.
- Process structured tabular text.

**Important:** Basic `awk -F ','` does not fully parse complex CSV files containing quoted commas or embedded newlines. Use a CSV-aware parser for complex datasets.

---

## 12. Practical Exercise: Search and Filter Gene Information

In this exercise, you will create an artificial gene expression table and practise searching, filtering, and extracting information.

The values are fictional and are used only to demonstrate Linux commands.

### Step 1: Enter Your Practice Directory

```bash
cd ~/Embryo_RNAseq_Practice
```

Check:

```bash
pwd
```

### Step 2: Create a Gene Expression File

Open Nano:

```bash
nano gene_expression.txt
```

Enter:

```text
gene expression
SOX2 12
OCT4 8
NANOG 15
GATA6 4
CDX2 10
LEFTY2 7
LHX1 14
```

Save and exit.

### Step 3: Display the File

```bash
cat gene_expression.txt
```

### Step 4: Search for a Specific Gene

```bash
grep "SOX2" gene_expression.txt
```

### Step 5: Search for Multiple Genes

```bash
grep -E "SOX2|OCT4|NANOG" gene_expression.txt
```

### Step 6: Search Without Case Sensitivity

```bash
grep -i "sox2" gene_expression.txt
```

### Step 7: Display Line Numbers

```bash
grep -n "NANOG" gene_expression.txt
```

### Step 8: Extract Gene Names

```bash
awk 'NR > 1 {print $1}' gene_expression.txt
```

### Step 9: Identify Genes with Expression Greater Than 10

```bash
awk 'NR > 1 && $2 > 10 {print $0}' gene_expression.txt
```

Expected output:

```text
SOX2 12
NANOG 15
LHX1 14
```

### Step 10: Save the Filtered Results

```bash
awk 'NR > 1 && $2 > 10 {print $0}' gene_expression.txt > highly_expressed_genes.txt
```

Inspect the new file:

```bash
cat highly_expressed_genes.txt
```

### Step 11: Count the Filtered Genes

```bash
wc -l highly_expressed_genes.txt
```

Expected output:

```text
3 highly_expressed_genes.txt
```

### Step 12: Locate All Text Files in the Project

```bash
find . -type f -name "*.txt"
```

### Step 13: Search for the Gene SOX2 Across the Project

```bash
grep -r "SOX2" .
```

This searches the current project directory and its subdirectories.

**Exercise completed:** You have practised searching for genes, filtering numerical values, extracting columns, counting results, and locating files.

---

## 13. Common Errors and Troubleshooting

### 13.1 No Matching Results

Example:

```bash
grep "SOX2" genes.txt
```

If nothing is displayed, possible reasons include:

- The pattern does not exist.
- Uppercase and lowercase letters differ.
- The filename is incorrect.
- The pattern was typed incorrectly.

Try:

```bash
grep -i "sox2" genes.txt
```

Check the file contents:

```bash
head genes.txt
```

### 13.2 No Such File or Directory

Example:

```text
grep: genes.txt: No such file or directory
```

Check:

```bash
pwd
ls
```

Use the correct filename or full path.

### 13.3 Unexpected Matches

A search may return more results than expected because the pattern is present within longer words.

Use:

```bash
grep -w "CAT" genes.txt
```

when searching for a whole word.

### 13.4 Incorrect Regular Expression

Regular expressions are sensitive to syntax.

For example:

```bash
grep -E "^S[0-9]{2}$" sample_ids.txt
```

works with extended regular expressions.

If you use extended expressions, remember the `-E` option.

### 13.5 `uniq` Does Not Remove All Duplicates

The `uniq` command only detects adjacent repeated lines.

Use:

```bash
sort genes.txt | uniq
```

to group identical lines before removing duplicates.

### 13.6 Searching Binary Files

Using `grep` on binary files such as BAM files may produce unexpected results.

Use specialised tools such as:

```bash
samtools view sample.bam
```

Do not treat binary alignment files as ordinary text files.

### 13.7 `find` Returns Permission Errors

Some directories may not be accessible to the current user.

Inspect the directory permissions and confirm that you are searching the intended location.

Do not automatically use administrative privileges to search the entire filesystem.

### 13.8 Unexpected Output from `grep` on FASTQ Files

A FASTQ file may contain special characters in quality strings.

Searching for lines beginning with `@` does not always provide a reliable count of read records.

Use FASTQ-aware tools for robust sequence-level operations.

---

## 14. Best Practices for Searching and Filtering Bioinformatics Data

1. Check the file format before searching its contents.
2. Use case-insensitive searches when gene-name case may vary.
3. Use exact-word matching when partial matches are undesirable.
4. Use regular expressions for structured identifiers and patterns.
5. Use recursive searching carefully in large directories.
6. Restrict searches to relevant file types when possible.
7. Use `find` for locating files and `grep` for searching their contents.
8. Use `awk` for extracting and filtering structured columns.
9. Use pipes to combine commands without creating unnecessary intermediate files.
10. Save important filtered outputs into separate files.
11. Never overwrite original datasets unintentionally.
12. Use format-aware bioinformatics tools for complex formats such as FASTQ, BAM, and VCF.
13. Validate extracted results before using them in downstream analysis.
14. Record important commands in scripts to support reproducibility.

---

## 15. Key Takeaways

- `grep` searches for matching text and patterns.
- `grep -i` ignores case differences.
- `grep -n` displays matching line numbers.
- `grep -w` searches for whole words.
- `grep -v` displays non-matching lines.
- `grep -r` searches directories recursively.
- `grep -c` counts matching lines.
- Regular expressions provide flexible pattern matching.
- `find` locates files and directories using specified conditions.
- `locate` searches a filename database.
- `which` locates an executable command.
- `whereis` locates binary, source, and manual files.
- Pipes connect commands and filter their output.
- `awk` extracts fields and filters structured data.
- Format-aware tools are essential for reliable biological data processing.

---

## 16. References and Further Reading

1. GNU Grep Manual: https://www.gnu.org/software/grep/manual/
2. GNU Findutils Manual: https://www.gnu.org/software/findutils/manual/
3. GNU Awk User's Guide: https://www.gnu.org/software/gawk/manual/
4. GNU Coreutils Manual: https://www.gnu.org/software/coreutils/manual/
5. SeqKit Documentation: https://bioinf.shenwei.me/seqkit/
6. SAMtools Documentation: https://www.htslib.org/doc/
7. Ubuntu Documentation: https://help.ubuntu.com/
