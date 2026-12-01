
# 09. Shell Scripting and Automation

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Understand what a shell and shell scripting are.
- Explain the role of Bash in Linux.
- Create and execute shell scripts.
- Understand the shebang line.
- Declare and use variables.
- Accept input from users.
- Display messages using `echo`.
- Use conditional statements such as `if`, `else`, and `elif`.
- Use loops to repeat commands.
- Create and use functions.
- Understand exit statuses.
- Use command-line arguments.
- Redirect output and errors into log files.
- Automate repetitive Linux and bioinformatics tasks.
- Write simple reusable scripts for computational workflows.

---

## 2. Introduction to Shell Scripting

In Linux, users commonly interact with the operating system through a command-line interface.

Instead of selecting options through a graphical interface, users enter commands into a terminal.

When several commands need to be executed repeatedly, entering each command manually can be time-consuming.

**Shell scripting** allows users to write multiple commands in a file and execute them together.

A shell script is a text file containing commands that are interpreted and executed by a shell.

For example, a bioinformatics researcher may need to:

1. Create a project directory.
2. Check whether input files are available.
3. Run quality control on sequencing files.
4. Save the output.
5. Record errors in a log file.

Instead of executing these commands individually, they can be combined into a single shell script.

### 2.1 Why Is Shell Scripting Useful?

Shell scripting is useful because it allows users to:

- Automate repetitive tasks.
- Execute multiple commands in sequence.
- Reduce manual errors.
- Process multiple files.
- Organise computational workflows.
- Save commands for future use.
- Maintain reproducibility.
- Run analyses without continuously interacting with the terminal.

### 2.2 Applications in Bioinformatics

Shell scripting is commonly used for:

- Downloading sequencing datasets.
- Organising FASTQ files.
- Running FastQC on multiple samples.
- Trimming sequencing reads.
- Aligning reads using STAR or HISAT2.
- Sorting and indexing BAM files.
- Running variant-calling tools.
- Generating summary reports.
- Managing large-scale computational workflows.

---

## 3. Understanding the Shell

A **shell** is a command-line interpreter that accepts commands from the user and communicates with the operating system.

The shell interprets commands and requests the operating system to perform the required operations.

Common Linux shells include:

| Shell | Description |
|---|---|
| Bash | Bourne Again Shell; widely used in Linux |
| Sh | Bourne shell-compatible command interpreter |
| Zsh | Z shell; provides additional interactive features |
| Fish | Friendly Interactive Shell |

### 3.1 What Is Bash?

Bash stands for **Bourne Again Shell**.

It is one of the most widely used shells in Linux environments.

Bash allows users to:

- Execute Linux commands.
- Create shell scripts.
- Use variables.
- Perform calculations.
- Apply conditional statements.
- Repeat commands using loops.
- Automate workflows.

### 3.2 Check the Current Shell

Use:

```bash
echo $SHELL
```

Possible output:

```text
/bin/bash
```

This indicates that Bash is the user's configured login shell.

To inspect the shell currently interpreting the command:

```bash
ps -p $$ -o comm=
```

### 3.3 Check the Bash Version

Use:

```bash
bash --version
```

This displays the installed Bash version.

### 3.4 Why Is Bash Important in Bioinformatics?

Many bioinformatics tools are designed to run through command-line environments.

Bash allows researchers to combine these tools into automated workflows.

For example:

```bash
fastqc sample.fastq.gz
```

A single command runs FastQC on one sequencing file.

A Bash script can repeat this process across multiple sequencing files.

---

## 4. Creating Your First Shell Script

A shell script is a plain-text file containing shell commands.

### 4.1 Create a Script File

Move into your practice directory:

```bash
cd ~/Embryo_RNAseq_Practice
```

Create a new script:

```bash
nano first_script.sh
```

The `.sh` extension is commonly used for shell scripts.

It is a naming convention and is not strictly required for a script to execute.

### 4.2 Write Your First Script

Enter:

```bash
#!/bin/bash

echo "Welcome to Linux shell scripting"
echo "Learning bioinformatics automation"
pwd
date
```

Save and exit Nano.

### 4.3 Understanding the Script

```bash
#!/bin/bash
```

This is called the **shebang**.

It specifies the interpreter used to execute the script.

In this example, Bash is used.

```bash
echo "Welcome to Linux shell scripting"
```

Displays a message in the terminal.

```bash
pwd
```

Displays the current working directory.

```bash
date
```

Displays the current system date and time.

### 4.4 Make the Script Executable

Use:

```bash
chmod +x first_script.sh
```

This adds execute permission for the file owner, group, and others according to the existing permission settings.

### 4.5 Execute the Script

Use:

```bash
./first_script.sh
```

The `./` indicates that the script should be executed from the current directory.

### 4.6 Execute Without Changing Permissions

You can also run a Bash script using:

```bash
bash first_script.sh
```

This explicitly asks Bash to interpret the script.

The file does not need execute permission when invoked this way, although it must be readable.

---

## 5. Displaying Messages Using `echo`

The `echo` command displays text in the terminal.

Example:

```bash
echo "Hello, bioinformatics"
```

Output:

```text
Hello, bioinformatics
```

### 5.1 Display Multiple Messages

```bash
echo "Starting analysis"
echo "Checking input files"
echo "Analysis completed"
```

### 5.2 Display Variables

```bash
gene="SOX2"

echo "Selected gene: $gene"
```

Output:

```text
Selected gene: SOX2
```

The `$` symbol is used to access the value stored in a variable.

### 5.3 Display an Empty Line

```bash
echo ""
```

This prints a blank line.

Empty lines can improve the readability of script output.

---

## 6. Understanding Variables

A variable stores information that can be reused within a script.

Variables help avoid repeatedly typing the same values.

For example, a project directory, sample name, or output filename can be stored in a variable.

### 6.1 Creating a Variable

Syntax:

```bash
variable_name=value
```

Example:

```bash
sample="Embryo_01"
```

**Important:** Do not put spaces around the equals sign.

Correct:

```bash
sample="Embryo_01"
```

Incorrect:

```bash
sample = "Embryo_01"
```

### 6.2 Accessing a Variable

Use `$` before the variable name.

```bash
echo "$sample"
```

Output:

```text
Embryo_01
```

### 6.3 Creating Multiple Variables

```bash
sample="Embryo_01"
condition="control"
species="mouse"
```

Display them:

```bash
echo "Sample: $sample"
echo "Condition: $condition"
echo "Species: $species"
```

### 6.4 Using Variables in File Paths

```bash
project="Embryo_RNAseq_Practice"

mkdir -p "$project"
```

This creates a directory using the value stored in the variable.

### 6.5 Why Should Variables Be Quoted?

Use:

```bash
mkdir -p "$project"
```

Quoting protects variable values containing spaces or wildcard characters from being interpreted incorrectly by the shell.

For example:

```bash
project="Embryo RNAseq Project"

mkdir -p "$project"
```

Without quotation marks, the shell may interpret the value as multiple separate arguments.

**Best practice:** Quote variable expansions unless you specifically need word splitting or wildcard expansion.

---

## 7. Accepting User Input Using `read`

The `read` command allows a script to receive information from the user.

This makes scripts interactive.

### 7.1 Basic Syntax

```bash
read variable_name
```

### 7.2 Example

Create a script:

```bash
nano user_input.sh
```

Enter:

```bash
#!/bin/bash

echo "Enter your name:"
read username

echo "Welcome, $username"
```

Save and execute:

```bash
bash user_input.sh
```

Example interaction:

```text
Enter your name:
Bhavani
Welcome, Bhavani
```

### 7.3 Use a Prompt with `read -p`

Instead of using separate `echo` and `read` commands:

```bash
read -p "Enter sample name: " sample
```

Then display the result:

```bash
echo "Selected sample: $sample"
```

### 7.4 Accept Multiple Inputs

```bash
read -p "Enter sample name: " sample
read -p "Enter condition: " condition
read -p "Enter species: " species

echo "Sample: $sample"
echo "Condition: $condition"
echo "Species: $species"
```

### 7.5 Read Input Without Displaying It

For sensitive information such as a password:

```bash
read -s -p "Enter password: " password
echo
```

The `-s` option prevents the entered text from being displayed.

Do not store passwords or other secrets directly in scripts or public repositories.

---

## 8. Using Command-Line Arguments

Command-line arguments allow users to supply information when executing a script.

This makes scripts reusable without requiring interactive input.

### 8.1 Understanding Positional Parameters

Bash provides special variables for accessing command-line arguments.

| Variable | Meaning |
|---|---|
| `$0` | Script name |
| `$1` | First argument |
| `$2` | Second argument |
| `$3` | Third argument |
| `$#` | Number of arguments |
| `$@` | All arguments as separate words |
| `$*` | All arguments expanded together, subject to shell quoting |

### 8.2 Create a Script Using Arguments

Create:

```bash
nano sample_details.sh
```

Enter:

```bash
#!/bin/bash

echo "Script name: $0"
echo "Sample name: $1"
echo "Condition: $2"
echo "Species: $3"
```

Save and execute:

```bash
bash sample_details.sh Embryo_01 control mouse
```

Expected output:

```text
Script name: sample_details.sh
Sample name: Embryo_01
Condition: control
Species: mouse
```

### 8.3 Count the Number of Arguments

```bash
echo "Number of arguments: $#"
```

### 8.4 Display All Arguments

```bash
echo "All arguments: $@"
```

For safer processing of arguments, especially when values contain spaces, use:

```bash
for argument in "$@"
do
    echo "$argument"
done
```

### 8.5 Check Whether an Argument Was Provided

```bash
if [ -z "$1" ]; then
    echo "Error: Sample name was not provided"
    exit 1
fi
```

The `-z` test checks whether a string is empty.

The `exit 1` command ends the script with a non-zero exit status.

---

## 9. Conditional Statements

Conditional statements allow scripts to make decisions.

A command or group of commands is executed depending on whether a condition is true or false.

The main conditional structures are:

- `if`
- `if...else`
- `if...elif...else`

### 9.1 Basic `if` Statement

Syntax:

```bash
if [ condition ]; then
    commands
fi
```

Example:

```bash
number=10

if [ "$number" -gt 5 ]; then
    echo "The number is greater than 5"
fi
```

Output:

```text
The number is greater than 5
```

### 9.2 Understanding Comparison Operators

Common numerical comparison operators:

| Operator | Meaning |
|---|---|
| `-eq` | Equal to |
| `-ne` | Not equal to |
| `-gt` | Greater than |
| `-lt` | Less than |
| `-ge` | Greater than or equal to |
| `-le` | Less than or equal to |

Example:

```bash
age=28

if [ "$age" -ge 18 ]; then
    echo "Adult"
fi
```

### 9.3 String Comparisons

Common string tests:

| Operator | Meaning |
|---|---|
| `=` | Strings are equal |
| `!=` | Strings are different |
| `-z` | String is empty |
| `-n` | String is not empty |

Example:

```bash
condition="control"

if [ "$condition" = "control" ]; then
    echo "Control sample selected"
fi
```

### 9.4 File and Directory Tests

Shell scripts can check whether files or directories exist.

| Test | Meaning |
|---|---|
| `-f` | Regular file exists |
| `-d` | Directory exists |
| `-e` | File or directory exists |
| `-r` | File is readable |
| `-w` | File is writable |
| `-x` | File is executable |
| `-s` | File exists and has a size greater than zero |

Example:

```bash
if [ -f "genes.txt" ]; then
    echo "Gene file exists"
fi
```

### 9.5 Using `if...else`

```bash
sample="Embryo_01"

if [ "$sample" = "Embryo_01" ]; then
    echo "Sample identified"
else
    echo "Different sample"
fi
```

### 9.6 Using `if...elif...else`

```bash
condition="treated"

if [ "$condition" = "control" ]; then
    echo "Control group"
elif [ "$condition" = "treated" ]; then
    echo "Treatment group"
else
    echo "Unknown condition"
fi
```

### 9.7 Check Whether an Input File Exists

```bash
#!/bin/bash

input="genes.txt"

if [ -f "$input" ]; then
    echo "Input file found"
else
    echo "Input file not found"
fi
```

This is particularly useful before running a bioinformatics analysis.

---

## 10. Loops in Bash

Loops allow a command or group of commands to be executed repeatedly.

They are useful when processing multiple samples or files.

The main loop structures are:

- `for`
- `while`
- `until`

### 10.1 The `for` Loop

A `for` loop repeats commands for each item in a list.

Syntax:

```bash
for variable in list
do
    commands
done
```

Example:

```bash
for gene in SOX2 OCT4 NANOG
do
    echo "$gene"
done
```

Output:

```text
SOX2
OCT4
NANOG
```

### 10.2 Loop Through Multiple Sample Names

```bash
for sample in Embryo_01 Embryo_02 Embryo_03
do
    echo "Processing $sample"
done
```

Output:

```text
Processing Embryo_01
Processing Embryo_02
Processing Embryo_03
```

### 10.3 Loop Through Files

Suppose a directory contains:

```text
sample_01.fastq
sample_02.fastq
sample_03.fastq
```

Use:

```bash
for file in *.fastq
do
    echo "Found file: $file"
done
```

This processes each matching filename.

A safer version for directories where no matching file may exist is:

```bash
shopt -s nullglob

for file in *.fastq
do
    echo "Found file: $file"
done
```

With `nullglob` enabled, an unmatched pattern expands to an empty list instead of remaining as the literal text `*.fastq`.

### 10.4 Run FastQC on Multiple FASTQ Files

```bash
for file in *.fastq.gz
do
    fastqc "$file"
done
```

This runs FastQC on every compressed FASTQ file in the current directory.

Before running this command, make sure:

- FastQC is installed.
- The FASTQ files are in the current directory.
- The files are valid input files.
- Sufficient disk space is available.

### 10.5 Use `for` with a Numeric Range

```bash
for number in {1..5}
do
    echo "Sample $number"
done
```

Output:

```text
Sample 1
Sample 2
Sample 3
Sample 4
Sample 5
```

### 10.6 The `while` Loop

A `while` loop repeats commands as long as a condition remains true.

Syntax:

```bash
while [ condition ]
do
    commands
done
```

Example:

```bash
number=1

while [ "$number" -le 5 ]
do
    echo "$number"
    number=$((number + 1))
done
```

Output:

```text
1
2
3
4
5
```

The expression:

```bash
number=$((number + 1))
```

increases the value of `number` by one.

### 10.7 The `until` Loop

An `until` loop continues until a condition becomes true.

Example:

```bash
number=1

until [ "$number" -gt 5 ]
do
    echo "$number"
    number=$((number + 1))
done
```

This displays numbers from 1 to 5.

---

## 11. Functions in Bash

A function is a reusable group of commands that performs a particular task.

Functions help organise scripts and avoid repeating the same commands.

### 11.1 Define a Function

Syntax:

```bash
function_name() {
    commands
}
```

Example:

```bash
greeting() {
    echo "Welcome to bioinformatics"
}
```

### 11.2 Call the Function

```bash
greeting
```

The function runs when its name is called.

### 11.3 Create a Function with an Argument

```bash
greet_sample() {
    echo "Processing sample: $1"
}

greet_sample "Embryo_01"
```

Output:

```text
Processing sample: Embryo_01
```

Inside a function, `$1` refers to the first argument supplied to that function.

### 11.4 Create a Function to Check Files

```bash
check_file() {
    if [ -f "$1" ]; then
        echo "File found: $1"
    else
        echo "File missing: $1"
    fi
}

check_file "genes.txt"
```

This function can be reused for different filenames.

---

## 12. Exit Status and Error Handling

When a command finishes, Linux returns an exit status.

The exit status indicates whether the command completed successfully.

Common conventions:

| Exit status | Meaning |
|---|---|
| `0` | Success |
| Non-zero | Failure or another condition |

### 12.1 Check the Exit Status

Use:

```bash
echo $?
```

This displays the exit status of the most recently executed command.

Example:

```bash
ls
echo $?
```

If the command succeeds, the result is usually:

```text
0
```

Try:

```bash
ls nonexistent_directory
echo $?
```

The command will normally return a non-zero status.

### 12.2 Stop a Script When a Command Fails

A common Bash option is:

```bash
set -e
```

This causes a script to exit when certain commands fail.

However, `set -e` has exceptions and context-dependent behaviour. It should not be treated as a complete error-handling system.

### 12.3 Use `set -u`

```bash
set -u
```

This causes the script to report an error when an unset variable is expanded.

### 12.4 Use `set -o pipefail`

```bash
set -o pipefail
```

This causes a pipeline to return a failure status if a command within the pipeline fails, rather than reporting only the status of the final command.

### 12.5 A Common Safety Configuration

Many Bash scripts begin with:

```bash
set -euo pipefail
```

This combines:

- `-e`: Exit on certain command failures.
- `-u`: Treat unset variables as errors.
- `-o pipefail`: Detect failures within pipelines.

These options are useful, but scripts still need deliberate error handling and testing.

### 12.6 Exit a Script with a Specific Status

Use:

```bash
exit 0
```

to indicate successful completion.

Use:

```bash
exit 1
```

to indicate failure.

Example:

```bash
#!/bin/bash

if [ ! -f "genes.txt" ]; then
    echo "Error: genes.txt not found"
    exit 1
fi

echo "Input file found"
exit 0
```

---

## 13. Input and Output Redirection in Scripts

Redirection allows scripts to save output and error messages into files.

### 13.1 Redirect Standard Output

```bash
echo "Analysis started" > analysis.log
```

This writes the message into `analysis.log`.

The `>` operator overwrites an existing file.

### 13.2 Append Output

```bash
echo "Analysis completed" >> analysis.log
```

The `>>` operator adds the message to the end of the file.

### 13.3 Redirect Error Messages

```bash
command 2> errors.log
```

This redirects standard error to `errors.log`.

### 13.4 Save Both Standard Output and Standard Error

```bash
command > analysis.log 2>&1
```

This saves both output streams in the same file.

### 13.5 Run a Script and Save Its Output

```bash
bash analysis.sh > analysis.log 2>&1
```

This runs the script and records its output and error messages.

---

## 14. Practical Bioinformatics Automation: Running FastQC

FastQC is a quality-control tool used to assess sequencing reads.

It generates reports containing information about:

- Per-base sequence quality.
- Sequence quality scores.
- GC content.
- Sequence length distribution.
- Adapter content.
- Overrepresented sequences.

When several FASTQ files are available, FastQC can be executed for every file using a loop.

### 14.1 Check FastQC Installation

```bash
which fastqc
```

Check the version:

```bash
fastqc --version
```

### 14.2 Create a Project Directory

```bash
mkdir -p FastQC_Practice/fastq
mkdir -p FastQC_Practice/results
mkdir -p FastQC_Practice/logs
```

Move into the project directory:

```bash
cd FastQC_Practice
```

### 14.3 Create a Shell Script

```bash
nano run_fastqc.sh
```

Enter:

```bash
#!/bin/bash

set -euo pipefail

INPUT_DIR="fastq"
OUTPUT_DIR="results"
LOG_DIR="logs"

mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

if ! command -v fastqc >/dev/null 2>&1; then
    echo "Error: FastQC is not installed"
    exit 1
fi

if [ ! -d "$INPUT_DIR" ]; then
    echo "Error: Input directory not found"
    exit 1
fi

shopt -s nullglob

files=("$INPUT_DIR"/*.fastq.gz)

if [ "${#files[@]}" -eq 0 ]; then
    echo "Error: No compressed FASTQ files found"
    exit 1
fi

echo "Starting FastQC analysis"

for file in "${files[@]}"
do
    echo "Processing: $file"

    fastqc "$file" \
        --outdir "$OUTPUT_DIR" \
        >> "$LOG_DIR/fastqc.log" 2>&1
done

echo "FastQC analysis completed"
```

Save and exit.

### 14.4 Understanding the Script

**Part 1: Select directories**

```bash
INPUT_DIR="fastq"
OUTPUT_DIR="results"
LOG_DIR="logs"
```

These variables define where the input files, results, and logs are stored.

**Part 2: Create output directories**

```bash
mkdir -p "$OUTPUT_DIR" "$LOG_DIR"
```

This creates the required directories if they do not already exist.

**Part 3: Check FastQC installation**

```bash
if ! command -v fastqc >/dev/null 2>&1; then
```

This checks whether FastQC is available as a command.

**Part 4: Check the input directory**

```bash
if [ ! -d "$INPUT_DIR" ]; then
```

This checks whether the input directory exists.

**Part 5: Identify input files**

```bash
shopt -s nullglob

files=("$INPUT_DIR"/*.fastq.gz)
```

This collects compressed FASTQ filenames into an array.

**Part 6: Check whether files were found**

```bash
if [ "${#files[@]}" -eq 0 ]; then
```

This checks whether the array contains zero files.

**Part 7: Process each file**

```bash
for file in "${files[@]}"
do
    fastqc "$file" --outdir "$OUTPUT_DIR"
done
```

This executes FastQC separately for each input file.

**Part 8: Save logs**

```bash
>> "$LOG_DIR/fastqc.log" 2>&1
```

This appends standard output and standard error to the same log file.

**Important:** This script is a simple teaching example. It processes compressed FASTQ files ending in `.fastq.gz`. Real workflows should also consider paired-end sample organisation, tool versions, resource limits, and validation of input files.

### 14.5 Make the Script Executable

```bash
chmod +x run_fastqc.sh
```

### 14.6 Execute the Script

```bash
./run_fastqc.sh
```

The script will:

1. Check whether FastQC is installed.
2. Check whether the input directory exists.
3. Identify compressed FASTQ files.
4. Run FastQC on each file.
5. Save reports in the results directory.
6. Record output and errors in the log file.

### 14.7 Inspect the Results

```bash
ls -lh results/
```

Inspect the logs:

```bash
cat logs/fastqc.log
```

FastQC commonly produces:

- `.html` files containing reports.
- `.zip` files containing detailed report data.

If no FASTQ files are present, the script will stop with an error message.

---

## 15. Practical Exercise: Create a Sample Processing Script

This exercise uses artificial filenames. It does not perform actual sequencing analysis.

### Step 1: Create Sample Input Files

```bash
mkdir -p sample_project/input
mkdir -p sample_project/output
```

Create three empty placeholder files:

```bash
touch sample_project/input/sample_01.fastq
touch sample_project/input/sample_02.fastq
touch sample_project/input/sample_03.fastq
```

These are empty files for practising file handling, not valid sequencing datasets.

### Step 2: Create the Script

```bash
nano process_samples.sh
```

Enter:

```bash
#!/bin/bash

set -euo pipefail

INPUT_DIR="sample_project/input"
OUTPUT_DIR="sample_project/output"

mkdir -p "$OUTPUT_DIR"

for file in "$INPUT_DIR"/*.fastq
do
    sample=$(basename "$file" .fastq)

    echo "Processing sample: $sample"

    touch "$OUTPUT_DIR/${sample}_processed.txt"
done

echo "All sample files processed"
```

Save and exit.

### Step 3: Make the Script Executable

```bash
chmod +x process_samples.sh
```

### Step 4: Execute the Script

```bash
./process_samples.sh
```

Expected output:

```text
Processing sample: sample_01
Processing sample: sample_02
Processing sample: sample_03
All sample files processed
```

### Step 5: Inspect the Output Directory

```bash
ls -l sample_project/output/
```

Expected files:

```text
sample_01_processed.txt
sample_02_processed.txt
sample_03_processed.txt
```

### Step 6: Understand the Automation

The script:

1. Identifies all FASTQ filenames in the input directory.
2. Extracts each sample name.
3. Creates a corresponding output filename.
4. Repeats the process for all matching files.

This demonstrates how loops and variables can automate repetitive file-handling tasks.

---

## 16. Common Errors and Troubleshooting

### 16.1 Permission Denied

Example:

```text
bash: ./analysis.sh: Permission denied
```

Possible reason:

The script does not have execute permission.

Solution:

```bash
chmod +x analysis.sh
```

Alternatively:

```bash
bash analysis.sh
```

### 16.2 Command Not Found

Example:

```text
fastqc: command not found
```

Possible reasons:

- FastQC is not installed.
- The executable is not available in the shell's PATH.
- The command was typed incorrectly.

Check:

```bash
which fastqc
```

### 16.3 Variable Not Found

Check whether the variable was declared correctly.

Correct:

```bash
sample="Embryo_01"
echo "$sample"
```

Incorrect:

```bash
sample = "Embryo_01"
```

### 16.4 Incorrect File Path

Check the current directory:

```bash
pwd
```

Inspect available files:

```bash
ls
```

Use the correct relative or absolute path.

### 16.5 Missing Input Files

Check:

```bash
ls -lh fastq/
```

If no files are found, confirm that:

- The input directory is correct.
- The file extension matches the pattern.
- The files have been downloaded or copied successfully.

### 16.6 Script Stops Unexpectedly

If the script contains:

```bash
set -euo pipefail
```

it may stop when a command fails or an unset variable is accessed.

Run the script with Bash debugging enabled:

```bash
bash -x analysis.sh
```

This displays the commands as Bash executes them.

### 16.7 Incorrect Line Endings

A script created or edited in Windows may contain Windows-style CRLF line endings.

This can sometimes cause errors when executing scripts in Linux.

Inspect the file type:

```bash
file analysis.sh
```

If conversion is needed, install `dos2unix`:

```bash
sudo apt install dos2unix
```

Then convert:

```bash
dos2unix analysis.sh
```

### 16.8 Infinite Loop

An incorrectly written `while` loop may continue indefinitely.

For example, if the variable controlling the loop is never updated, the condition may remain true.

Use `Ctrl + C` to interrupt a foreground loop.

Always check that loop conditions can eventually become false.

---

## 17. Best Practices for Shell Scripting

1. Begin scripts with an appropriate shebang.
2. Use meaningful filenames and variable names.
3. Add comments to explain important operations.
4. Quote variable expansions to handle spaces safely.
5. Use absolute or clearly defined relative paths.
6. Check whether required input files exist before processing.
7. Check whether required software is installed.
8. Use loops to process multiple files.
9. Save logs for long-running analyses.
10. Use exit statuses to identify success or failure.
11. Test scripts using small datasets before processing large files.
12. Avoid hardcoding project-specific values when variables can be used.
13. Use `set -euo pipefail` thoughtfully.
14. Keep scripts organised and reusable.
15. Document software versions and important parameters.
16. Never execute scripts containing commands you do not understand.
17. Keep scripts and original input data separate.
18. Validate output files before continuing to the next workflow stage.

---

## 18. Key Takeaways

- A shell is a command-line interpreter.
- Bash is a widely used Linux shell.
- Shell scripts combine multiple commands into reusable files.
- The shebang identifies the script interpreter.
- `echo` displays information.
- Variables store reusable values.
- `read` accepts interactive input.
- Command-line arguments allow values to be supplied when executing scripts.
- Conditional statements allow scripts to make decisions.
- Loops repeat commands.
- Functions organise reusable operations.
- Exit statuses indicate command success or failure.
- Redirection saves output and errors.
- Shell scripts can automate repetitive bioinformatics tasks.
- Bash is useful for building reproducible computational workflows.

---

## 19. References and Further Reading

1. GNU Bash Manual: https://www.gnu.org/software/bash/manual/
2. Bash Reference Manual: https://www.gnu.org/software/bash/manual/bash.html
3. Ubuntu Documentation: https://help.ubuntu.com/
4. GNU Coreutils Manual: https://www.gnu.org/software/coreutils/manual/
5. FastQC Documentation: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
6. ShellCheck: https://www.shellcheck.net/
7. Bash Guide: https://mywiki.wooledge.org/BashGuide
