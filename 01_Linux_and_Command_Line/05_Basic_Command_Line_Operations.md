
# 05. Basic Command Line Operations

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Navigate the Linux filesystem using the command line.
- Identify your current working directory.
- List files and directories.
- Move between directories using absolute and relative paths.
- Create new directories and files.
- Copy files and directories.
- Move and rename files.
- Remove files and directories safely.
- Use wildcards to work with multiple files.
- Combine basic commands to perform simple tasks.
- Organise a basic bioinformatics project directory.

---

## 2. Understanding the Current Working Directory

The **current working directory** is the directory in which the shell is currently operating.

Whenever a command refers to a relative path, Linux interprets that path in relation to the current working directory.

### 2.1 Display the Current Working Directory

Use:

```bash
pwd
```

`pwd` stands for **Print Working Directory**.

It displays the complete path of the directory in which you are currently working.

Example output:

```text
/home/bhavani
```

This indicates that the current working directory is the home directory of the user `bhavani`.

### 2.2 Why Is the Current Working Directory Important?

Knowing your current location helps you:

- Understand where commands will operate.
- Avoid saving files in unintended locations.
- Navigate between project directories.
- Identify the location of input and output files.
- Reduce mistakes when running bioinformatics workflows.

**Best practice:** Check your current working directory using `pwd` before performing important file operations.

---

## 3. Listing Files and Directories

The `ls` command displays the contents of a directory.

### 3.1 List Files in the Current Directory

Syntax:

```bash
ls
```

Example output:

```text
Documents  Downloads  R  Embryo_RNAseq
```

This displays the visible files and directories in the current working directory.

### 3.2 List Files in a Specific Directory

Syntax:

```bash
ls directory_path
```

Example:

```bash
ls /home/bhavani
```

This lists the contents of the specified directory without requiring you to move into it.

### 3.3 Display Hidden Files

Use:

```bash
ls -a
```

The `-a` option displays all entries, including hidden files beginning with a dot (`.`).

Example output:

```text
.  ..  .bashrc  .profile  Documents  Downloads  R
```

### 3.4 Display Detailed File Information

Use:

```bash
ls -l
```

The `-l` option displays files and directories in long format.

Example output:

```text
drwxr-xr-x  2 bhavani bhavani 4096 Nov 30 10:30 Documents
-rw-r--r--  1 bhavani bhavani  250 Nov 30 11:00 notes.txt
```

The output contains information about:

- File permissions.
- Number of links.
- Owner.
- Group.
- File size.
- Last modification date and time.
- Filename.

File permissions and ownership will be explained in detail in a later chapter.

### 3.5 Display Human-Readable File Sizes

Use:

```bash
ls -lh
```

The `-h` option displays file sizes in a human-readable format.

For example:

```text
4.0K
2.5M
1.2G
```

These represent approximately:

- Kilobytes (K).
- Megabytes (M).
- Gigabytes (G).

### 3.6 Combine Listing Options

Options can often be combined.

Example:

```bash
ls -lah
```

This displays:

- Hidden files (`-a`).
- Detailed information (`-l`).
- Human-readable file sizes (`-h`).

### 3.7 List Only Directories

One useful approach is:

```bash
ls -d */
```

This lists directories in the current working directory.

The trailing slash pattern matches directory names.

**Important:** This pattern is useful in Bash and other compatible shells. Its output depends on the current directory and shell settings.

---

## 4. Navigating Between Directories

The `cd` command is used to change the current working directory.

`cd` stands for **Change Directory**.

Syntax:

```bash
cd directory_path
```

### 4.1 Move to the Home Directory

Use:

```bash
cd ~
```

The tilde (`~`) represents the current user's home directory.

Another way to access the home directory is:

```bash
cd
```

When used without an argument, `cd` normally takes the user to their home directory.

### 4.2 Move to a Specific Directory

Example:

```bash
cd /home/bhavani/Embryo_RNAseq
```

This uses an absolute path to move directly into the specified directory.

### 4.3 Move Using a Relative Path

If the current working directory is:

```text
/home/bhavani
```

and `Embryo_RNAseq` is located inside it, use:

```bash
cd Embryo_RNAseq
```

This uses a relative path.

### 4.4 Move to the Parent Directory

Use:

```bash
cd ..
```

The two dots (`..`) represent the parent directory.

For example, if the current directory is:

```text
/home/bhavani/Embryo_RNAseq
```

running:

```bash
cd ..
```

takes you to:

```text
/home/bhavani
```

### 4.5 Move to the Root Directory

Use:

```bash
cd /
```

This takes you to the root directory of the Linux filesystem.

### 4.6 Return to the Previous Directory

Use:

```bash
cd -
```

This switches back to the previous working directory.

Example:

```bash
cd /home/bhavani
cd /usr/bin
cd -
```

The final command returns to `/home/bhavani`.

### 4.7 Navigate to a Directory Using Tab Completion

Typing long directory names repeatedly can be inconvenient.

Linux provides **Tab completion**.

For example:

```bash
cd Emb
```

Press `Tab` to complete the directory name if there is only one matching entry.

If multiple entries match, press `Tab` twice to display possible matches.

**Tip:** Tab completion reduces typing errors, especially when working with long project directory names.

---

## 5. Creating Directories

The `mkdir` command creates new directories.

`mkdir` stands for **Make Directory**.

Syntax:

```bash
mkdir directory_name
```

### 5.1 Create a Single Directory

Example:

```bash
mkdir RNAseq_project
```

This creates a directory named `RNAseq_project` inside the current working directory.

### 5.2 Create Multiple Directories

Example:

```bash
mkdir raw_data processed_data results
```

This creates three directories:

- `raw_data`
- `processed_data`
- `results`

### 5.3 Create Nested Directories

Use:

```bash
mkdir -p RNAseq_project/raw_data
```

The `-p` option creates the parent directories if they do not already exist.

For example:

```bash
mkdir -p RNAseq_project/raw_data/fastq
```

This creates the complete directory path if the parent directories are missing.

### 5.4 Create a Bioinformatics Project Structure

Example:

```bash
mkdir -p Embryo_RNAseq/{raw_data,metadata,quality_control,trimmed_data,reference,alignment,counts,scripts,results}
```

This uses **Bash brace expansion** to create multiple directories inside `Embryo_RNAseq`.

The resulting structure is:

```text
Embryo_RNAseq/
├── raw_data/
├── metadata/
├── quality_control/
├── trimmed_data/
├── reference/
├── alignment/
├── counts/
├── scripts/
└── results/
```

**Important:** Brace expansion is a Bash feature. The example assumes you are using Bash, as is common in Ubuntu.

---

## 6. Creating Files

The `touch` command creates an empty file if it does not already exist.

It can also update the timestamps of an existing file.

Syntax:

```bash
touch filename
```

### 6.1 Create an Empty File

Example:

```bash
touch notes.txt
```

This creates an empty file named `notes.txt` in the current working directory.

### 6.2 Create Multiple Files

Example:

```bash
touch sample1.fastq sample2.fastq sample3.fastq
```

This creates three empty files.

**Important:** These are empty placeholder files. They do not contain valid sequencing reads and must not be used as actual FASTQ input files.

### 6.3 Create Files Inside a Specific Directory

Example:

```bash
touch Embryo_RNAseq/metadata/sample_information.csv
```

This creates an empty CSV file inside the `metadata` directory, provided the directory already exists.

### 6.4 Create an Empty R Script

Example:

```bash
touch analysis.R
```

This creates an empty R script file.

The file can later be opened and edited using a text editor or RStudio.

---

## 7. Copying Files and Directories

The `cp` command copies files and directories.

`cp` stands for **Copy**.

Syntax:

```bash
cp source destination
```

### 7.1 Copy a File

Example:

```bash
cp sample.fastq sample_backup.fastq
```

This creates a copy of `sample.fastq` named `sample_backup.fastq`.

The original file remains unchanged.

### 7.2 Copy a File into Another Directory

Example:

```bash
cp sample.fastq raw_data/
```

This copies `sample.fastq` into the `raw_data` directory.

### 7.3 Copy Multiple Files

Example:

```bash
cp sample1.fastq sample2.fastq raw_data/
```

This copies both files into the `raw_data` directory.

### 7.4 Copy a Directory

To copy a directory and its contents, use the recursive option.

Example:

```bash
cp -r RNAseq_project RNAseq_project_backup
```

The `-r` option means recursive.

It allows `cp` to copy the directory and its contents, including subdirectories.

### 7.5 Preserve File Attributes

Use:

```bash
cp -p sample.fastq sample_backup.fastq
```

The `-p` option attempts to preserve the original file's mode, ownership where permitted, and timestamps.

### 7.6 Avoid Accidental Overwriting

If a destination file already exists, `cp` may overwrite it.

Use interactive mode:

```bash
cp -i sample.fastq raw_data/
```

The `-i` option prompts before overwriting an existing destination file.

**Best practice:** Use `-i` when copying important files if you are unsure whether a destination file already exists.

---

## 8. Moving and Renaming Files

The `mv` command moves files and directories from one location to another.

It is also used to rename files and directories.

`mv` stands for **Move**.

Syntax:

```bash
mv source destination
```

### 8.1 Move a File into Another Directory

Example:

```bash
mv sample.fastq raw_data/
```

This moves `sample.fastq` into the `raw_data` directory.

Unlike copying, the file is no longer present at its original location.

### 8.2 Rename a File

Example:

```bash
mv sample.fastq sample_01.fastq
```

This renames the file from `sample.fastq` to `sample_01.fastq`.

### 8.3 Rename a Directory

Example:

```bash
mv old_results final_results
```

This renames the directory `old_results` to `final_results`, provided the destination does not already exist as a directory.

### 8.4 Move and Rename a File at the Same Time

Example:

```bash
mv sample.fastq raw_data/sample_01.fastq
```

This moves the file into `raw_data` and renames it to `sample_01.fastq`.

### 8.5 Avoid Accidental Overwriting

Use:

```bash
mv -i sample.fastq raw_data/
```

The `-i` option prompts before overwriting an existing destination file.

**Important:** Unlike `cp`, `mv` removes the original location of the moved file. Always check the source and destination before running the command.

---

## 9. Removing Files and Directories

Linux provides commands for deleting files and directories.

Deletion commands should be used carefully because files removed through the terminal may not be recoverable through the usual recycle-bin mechanism.

### 9.1 Remove a File

Use:

```bash
rm notes.txt
```

This removes the file named `notes.txt`.

### 9.2 Remove Multiple Files

Example:

```bash
rm sample1.fastq sample2.fastq
```

This removes both specified files.

### 9.3 Remove a Directory

The `rmdir` command removes an empty directory.

Example:

```bash
rmdir empty_folder
```

The directory must be empty.

### 9.4 Remove a Directory Containing Files

Use:

```bash
rm -r old_project
```

The `-r` option removes a directory and its contents recursively.

### 9.5 Request Confirmation Before Removing Files

Use:

```bash
rm -i notes.txt
```

The `-i` option asks for confirmation before removing the file.

For recursive deletion with prompts, use:

```bash
rm -ri old_project
```

### 9.6 Important Safety Warning

Avoid using the following command unless you fully understand its consequences:

```bash
rm -rf directory_name
```

Here:

- `-r` means recursive.
- `-f` means force.

This command removes the specified directory and its contents without asking for confirmation in normal circumstances.

A mistake in the directory path can result in the loss of important data.

**Best practices:**

1. Check your current directory using `pwd`.
2. Check the target using `ls`.
3. Confirm the exact path before deletion.
4. Avoid using `rm -rf` on paths you have not verified.
5. Never experiment with deletion commands on original sequencing data.

---

## 10. Understanding Wildcards

Wildcards are special characters used to match filenames and directory names.

They are useful when working with multiple files that follow a naming pattern.

Two commonly used wildcards are:

- `*`
- `?`

### 10.1 Asterisk (`*`)

The asterisk matches zero or more characters.

Example:

```bash
ls *.fastq
```

This lists files ending in `.fastq` in the current directory.

For example:

```text
sample1.fastq
sample2.fastq
control.fastq
```

### 10.2 Question Mark (`?`)

The question mark matches exactly one character.

Example:

```bash
ls sample?.fastq
```

This can match:

```text
sample1.fastq
sample2.fastq
```

It does not match:

```text
sample10.fastq
```

because `sample10` contains two characters after `sample`.

### 10.3 Copy Files Using Wildcards

Example:

```bash
cp *.fastq raw_data/
```

This copies all files ending in `.fastq` from the current directory into `raw_data/`.

### 10.4 Move Files Using Wildcards

Example:

```bash
mv *.fastq raw_data/
```

This moves all matching FASTQ files into `raw_data/`.

### 10.5 Remove Files Using Wildcards

Example:

```bash
rm *.tmp
```

This removes files ending in `.tmp` from the current directory.

**Important:** Always check which files match a wildcard before using it with `rm`.

For example:

```bash
ls *.tmp
```

Check the matching files before deleting them.

**Note:** Wildcards are generally expanded by the shell before the command runs. They are not special options belonging to `ls`, `cp`, or `rm`.

---

## 11. Combining Basic Commands

Linux allows multiple commands to be combined in a single command line.

This can make routine tasks faster.

### 11.1 Semicolon (`;`)

A semicolon separates commands.

Example:

```bash
pwd; ls; date
```

The shell executes all three commands sequentially.

The next command runs even if an earlier command fails.

### 11.2 AND Operator (`&&`)

The `&&` operator runs the next command only if the previous command succeeds.

Example:

```bash
mkdir RNAseq_project && cd RNAseq_project
```

The shell:

1. Creates the directory.
2. Changes into it only if directory creation succeeds.

This is useful when commands depend on one another.

### 11.3 OR Operator (`||`)

The `||` operator runs the next command only if the previous command fails.

Example:

```bash
cd RNAseq_project || echo "Directory not found"
```

If the directory cannot be accessed, the message is displayed.

### 11.4 Command Chaining Summary

| Operator | Behaviour |
|---|---|
| `;` | Runs the next command regardless of the previous command's success or failure |
| `&&` | Runs the next command only if the previous command succeeds |
| `||` | Runs the next command only if the previous command fails |

---

## 12. Practical Exercise: Create a Bioinformatics Project Directory

In this exercise, you will create a simple RNA-seq project structure using Linux commands.

The objective is to practise navigation, directory creation, file creation, copying, moving, and listing.

### Step 1: Move to Your Home Directory

```bash
cd ~
```

Check your location:

```bash
pwd
```

Expected output:

```text
/home/bhavani
```

Your username may be different.

### Step 2: Create a Project Directory

```bash
mkdir Embryo_RNAseq_Practice
```

Check that it exists:

```bash
ls
```

### Step 3: Enter the Project Directory

```bash
cd Embryo_RNAseq_Practice
```

Check your location:

```bash
pwd
```

Expected output:

```text
/home/bhavani/Embryo_RNAseq_Practice
```

### Step 4: Create Project Subdirectories

Run:

```bash
mkdir -p raw_data metadata quality_control trimmed_data reference alignment counts scripts results
```

Check the directory structure:

```bash
ls
```

Expected output:

```text
alignment  counts  metadata  quality_control  raw_data  reference  results  scripts  trimmed_data
```

The order may differ.

### Step 5: Create Placeholder Files

Create a sample metadata file:

```bash
touch metadata/sample_information.csv
```

Create an R script:

```bash
touch scripts/differential_expression.R
```

Create a shell script:

```bash
touch scripts/quality_control.sh
```

Check the contents:

```bash
ls metadata
ls scripts
```

Expected output:

```text
sample_information.csv
```

and:

```text
differential_expression.R
quality_control.sh
```

These are empty placeholder files for practising file management. They do not contain actual sample metadata or executable analysis code.

### Step 6: Create a Backup Copy of a File

Run:

```bash
cp metadata/sample_information.csv metadata/sample_information_backup.csv
```

Check:

```bash
ls metadata
```

You should now see both files.

### Step 7: Rename the Backup File

Run:

```bash
mv metadata/sample_information_backup.csv metadata/metadata_backup.csv
```

Check:

```bash
ls metadata
```

### Step 8: Inspect the Project Structure

Run:

```bash
ls -lah
```

This displays the project directory contents, including detailed information and hidden entries.

### Step 9: Return to the Home Directory

Run:

```bash
cd ~
```

Check:

```bash
pwd
```

You should now be back in your home directory.

### Step 10: Verify the Project Directory

Run:

```bash
ls Embryo_RNAseq_Practice
```

This lists the project directories.

**Exercise completed:** You have created a basic project structure and practised the main file-management commands.

---

## 13. Common Errors and Troubleshooting

### 13.1 No Such File or Directory

Example error:

```text
bash: cd: RNAseq_project: No such file or directory
```

Possible reasons:

- The directory does not exist.
- The directory name was typed incorrectly.
- The current working directory is not the expected location.
- Uppercase and lowercase letters do not match.

**Solution:**

Check your current location:

```bash
pwd
```

List available directories:

```bash
ls
```

Then use the correct directory name or full path.

### 13.2 Permission Denied

Example:

```text
Permission denied
```

This means the user does not have sufficient permission to perform the requested operation.

Possible reasons:

- The file or directory belongs to another user.
- The current user does not have the required access permission.
- The operation requires administrative privileges.

File permissions will be covered in a later chapter.

Do not automatically use `sudo` to bypass permission errors. First understand why access is restricted.

### 13.3 Cannot Remove a Directory

Example:

```text
rmdir: failed to remove 'project': Directory not empty
```

The `rmdir` command only removes empty directories.

If the directory contains files, `rmdir` will not remove it.

Inspect the directory before deciding how to proceed.

### 13.4 Command Not Found

Example:

```text
bash: somecommand: command not found
```

Possible reasons:

- The command is not installed.
- The executable is not available through `PATH`.
- The command name was typed incorrectly.

Check the command's availability and installation before proceeding.

### 13.5 Accidental Overwriting

Commands such as `cp` and `mv` may overwrite an existing destination file.

Use interactive mode when necessary:

```bash
cp -i source.txt destination/
```

or:

```bash
mv -i source.txt destination/
```

This helps prevent accidental replacement of important files.

---

## 14. Best Practices for Bioinformatics File Management

1. Always check the current working directory before important operations.
2. Use meaningful directory and file names.
3. Use consistent naming conventions.
4. Keep raw sequencing data separate from processed data.
5. Avoid modifying original input files.
6. Create backups before making major changes.
7. Use absolute paths when the location needs to be unambiguous.
8. Use relative paths when working within a well-organised project directory.
9. Inspect files before deleting them.
10. Avoid unnecessary use of administrative privileges.
11. Keep scripts separate from input data and analysis results.
12. Use version control for scripts and documentation where appropriate.

---

## 15. Key Takeaways

- `pwd` displays the current working directory.
- `ls` lists files and directories.
- `cd` changes the current working directory.
- `mkdir` creates directories.
- `touch` creates empty files or updates timestamps.
- `cp` copies files and directories.
- `mv` moves and renames files and directories.
- `rm` removes files and directories.
- `rmdir` removes empty directories.
- Wildcards such as `*` and `?` help match multiple filenames.
- `;`, `&&`, and `||` allow commands to be combined.
- Careful file management is essential for reproducible bioinformatics analysis.

---

## 16. References and Further Reading

1. GNU Coreutils Manual: https://www.gnu.org/software/coreutils/manual/
2. GNU Bash Manual: https://www.gnu.org/software/bash/manual/
3. Ubuntu Documentation: https://help.ubuntu.com/
4. Linux man-pages project: https://www.kernel.org/doc/man-pages/
5. Linux Filesystem Hierarchy Standard: https://refspecs.linuxfoundation.org/FHS_3.0/fhs/index.html
