
# 08. File Permissions and Process Management

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Understand Linux file permissions and ownership.
- Identify read, write, and execute permissions.
- Interpret permission information using `ls -l`.
- Modify permissions using `chmod`.
- Change file ownership using `chown`.
- Understand the purpose of administrative privileges.
- Identify running processes.
- Monitor CPU and memory usage.
- Manage processes using Linux commands.
- Understand foreground and background processes.
- Terminate unresponsive processes safely.
- Monitor long-running bioinformatics analyses.

---

## 2. Introduction to File Permissions

Linux is a multi-user operating system.

Multiple users can access the same computer or computational environment. Therefore, Linux needs a system to control who can access, modify, or execute files.

**File permissions** determine what actions a user can perform on a file or directory.

For example:

- A user may be allowed to read a file but not modify it.
- A user may be allowed to modify a file but not execute it.
- A user may have full access to their own project directory.
- Other users may have restricted access.

File permissions are particularly important in bioinformatics when working with:

- Sequencing datasets.
- Reference genomes.
- Shared project directories.
- Analysis scripts.
- Output files.
- Executable bioinformatics software.

---

## 3. Understanding Linux File Permissions

Linux uses three basic permission types.

| Permission | Symbol | Meaning |
|---|---|---|
| Read | `r` | Allows viewing or reading a file |
| Write | `w` | Allows modifying a file |
| Execute | `x` | Allows executing a file or entering a directory |

### 3.1 Read Permission (`r`)

For a regular file, read permission allows a user to view its contents.

Example:

```bash
cat genes.txt
```

For a directory, read permission allows a user to list its contents, subject to the other required permissions.

### 3.2 Write Permission (`w`)

For a regular file, write permission allows a user to modify its contents.

For a directory, write permission allows a user to create, delete, or rename entries within it, provided the required execute permission is also available.

### 3.3 Execute Permission (`x`)

For a regular file, execute permission allows a user to run it as a program or script, subject to the file format and execution environment.

For a directory, execute permission allows a user to access entries within it when the relevant path is known.

For example, a shell script may require execute permission before it can be run directly.

---

## 4. Understanding File Ownership

Linux associates files and directories with an owner and a group.

There are three permission categories:

| Category | Symbol | Meaning |
|---|---|---|
| User | `u` | The owner of the file |
| Group | `g` | Users belonging to the file's group |
| Others | `o` | All other users |
| All | `a` | User, group, and others |

The owner and group determine which permission category applies to a particular user.

### 4.1 Inspect File Ownership and Permissions

Use:

```bash
ls -l
```

Example output:

```text
-rw-r--r-- 1 bhavani bhavani 1200 Dec 1 10:30 genes.txt
```

Understanding the output:

```text
-rw-r--r-- 1 bhavani bhavani 1200 Dec 1 10:30 genes.txt
```

| Component | Meaning |
|---|---|
| `-` | Regular file |
| `rw-` | Owner permissions |
| `r--` | Group permissions |
| `r--` | Other users' permissions |
| `1` | Number of hard links |
| `bhavani` | File owner |
| `bhavani` | File group |
| `1200` | File size in bytes |
| `Dec 1 10:30` | Modification date and time |
| `genes.txt` | Filename |

### 4.2 Understanding the Permission Groups

The permission string:

```text
-rw-r--r--
```

Can be divided into four parts:

```text
- rw- r-- r--
```

- First character: file type.
- First group: owner permissions.
- Second group: group permissions.
- Third group: other users' permissions.

The first character can indicate different filesystem entry types:

| Symbol | File type |
|---|---|
| `-` | Regular file |
| `d` | Directory |
| `l` | Symbolic link |

### 4.3 Inspect Permissions for a Specific File

```bash
ls -l genes.txt
```

For additional information:

```bash
stat genes.txt
```

The `stat` command displays file details, including permissions, ownership, size, and timestamps.

---

## 5. Modifying File Permissions Using `chmod`

The `chmod` command changes file and directory permissions.

`chmod` means change mode.

There are two common ways to modify permissions:

1. Symbolic notation.
2. Numeric notation.

### 5.1 Symbolic Permission Notation

Basic syntax:

```bash
chmod category+permission filename
```

The symbols used include:

| Symbol | Meaning |
|---|---|
| `u` | User or owner |
| `g` | Group |
| `o` | Others |
| `a` | All categories |
| `+` | Add permission |
| `-` | Remove permission |
| `=` | Set exact permissions |

### 5.2 Add Execute Permission to the Owner

```bash
chmod u+x analysis.sh
```

This adds execute permission for the file owner.

### 5.3 Remove Write Permission from Others

```bash
chmod o-w genes.txt
```

This removes write permission for other users.

### 5.4 Add Read Permission for Everyone

```bash
chmod a+r genes.txt
```

This adds read permission for the owner, group, and others.

### 5.5 Set Exact Permissions

```bash
chmod u=rwx,g=rx,o=r analysis.sh
```

This sets:

- Owner: read, write, execute.
- Group: read and execute.
- Others: read only.

### 5.6 Apply Permissions Recursively

```bash
chmod -R 755 project_directory/
```

The `-R` option applies the permission change recursively to the directory and its contents.

**Important:** Recursive permission changes can unintentionally affect many files. Avoid applying the same permissions indiscriminately to every file and directory in a project.

---

## 6. Understanding Numeric Permissions

Linux also allows permissions to be represented using numbers.

Each permission has a numerical value:

| Permission | Value |
|---|---:|
| Read (`r`) | 4 |
| Write (`w`) | 2 |
| Execute (`x`) | 1 |

The values are added together to determine the permission for each category.

### 6.1 Permission Calculation

| Combination | Calculation | Value |
|---|---:|---:|
| `---` | 0 | 0 |
| `--x` | 1 | 1 |
| `-w-` | 2 | 2 |
| `-wx` | 2 + 1 | 3 |
| `r--` | 4 | 4 |
| `r-x` | 4 + 1 | 5 |
| `rw-` | 4 + 2 | 6 |
| `rwx` | 4 + 2 + 1 | 7 |

### 6.2 Understanding the Three Permission Digits

A permission value contains three digits:

```text
755
```

These represent:

- First digit: owner.
- Second digit: group.
- Third digit: others.

For example:

```text
755 = rwxr-xr-x
```

This means:

| Category | Permission | Meaning |
|---|---|---|
| Owner | `rwx` | Read, write, execute |
| Group | `r-x` | Read and execute |
| Others | `r-x` | Read and execute |

### 6.3 Common Permission Values

| Numeric permission | Symbolic permission | Meaning |
|---|---|---|
| `777` | `rwxrwxrwx` | Everyone has full permissions |
| `755` | `rwxr-xr-x` | Owner has full access; others can read and execute |
| `700` | `rwx------` | Only owner has access |
| `644` | `rw-r--r--` | Owner can read and write; others can read |
| `600` | `rw-------` | Only owner can read and write |
| `444` | `r--r--r--` | Everyone can read; nobody can write |

### 6.4 Set Permissions Using Numeric Notation

Example:

```bash
chmod 755 analysis.sh
```

This sets the file permissions to:

```text
-rwxr-xr-x
```

Another example:

```bash
chmod 644 genes.txt
```

This sets the file permissions to:

```text
-rw-r--r--
```

**Best practice:** Avoid using `777` unless there is a specific and justified reason. Giving everyone full access can create security and data-integrity risks.

---

## 7. Changing File Ownership Using `chown`

The `chown` command changes the owner and, optionally, the group associated with a file or directory.

`chown` means change owner.

Basic syntax:

```bash
sudo chown new_owner filename
```

### 7.1 Change File Owner

```bash
sudo chown user1 genes.txt
```

This changes the owner of `genes.txt` to `user1`, provided the user exists and the command has sufficient privileges.

### 7.2 Change Both Owner and Group

```bash
sudo chown user1:research genes.txt
```

This changes:

- Owner to `user1`.
- Group to `research`.

### 7.3 Change Ownership Recursively

```bash
sudo chown -R user1:research project_directory/
```

This changes ownership for the directory and its contents.

**Important:** You generally need administrative privileges to change a file's ownership to another user.

Before changing ownership, inspect the current owner and group:

```bash
ls -l genes.txt
```

---

## 8. Understanding `sudo` and Administrative Privileges

`sudo` allows an authorised user to execute a command with elevated privileges.

It is commonly used for administrative tasks such as:

- Installing software.
- Updating packages.
- Managing system directories.
- Changing ownership.
- Modifying protected system files.

Example:

```bash
sudo apt update
```

This updates the package information using administrative privileges.

### 8.1 Check the Current User

```bash
whoami
```

This displays the username of the current user.

### 8.2 Check User and Group Information

```bash
id
```

This displays the current user's ID and group memberships.

### 8.3 Why Should `sudo` Be Used Carefully?

Administrative privileges allow changes that ordinary users cannot make.

An incorrect command executed with `sudo` can:

- Modify protected system files.
- Change ownership or permissions unexpectedly.
- Delete important files.
- Affect other users.

**Best practice:** Use `sudo` only when necessary. Do not add it automatically to every command.

---

## 9. Introduction to Linux Processes

A **process** is a running instance of a program.

Whenever a program or command is executed, Linux creates a process to perform the requested task.

Examples include:

- Running an R script.
- Executing FastQC.
- Aligning sequencing reads using STAR.
- Running a Python script.
- Downloading sequencing data.
- Installing software.

Each running process is assigned a unique Process ID, called a **PID**.

### 9.1 Understanding Process IDs

For example, when an R script runs, Linux assigns it a PID.

The PID helps identify and manage that particular running process.

### 9.2 Why Process Management Is Important in Bioinformatics

Bioinformatics workflows can require substantial computational resources.

For example:

- FastQC processes sequencing files.
- STAR aligns sequencing reads.
- Cell Ranger processes single-cell sequencing data.
- R performs differential expression analysis.
- WGCNA analyses gene co-expression networks.

These tasks may use considerable CPU, memory, and disk resources.

Process management allows researchers to:

- Check whether a program is running.
- Monitor resource usage.
- Identify unresponsive processes.
- Stop unwanted processes.
- Run long analyses in the background.

---

## 10. Viewing Running Processes

Linux provides several commands for inspecting running processes.

### 10.1 The `ps` Command

`ps` displays information about processes.

Use:

```bash
ps
```

This displays processes associated with the current terminal session.

### 10.2 Display All Processes

```bash
ps aux
```

This displays a detailed list of processes running on the system.

Important columns include:

| Column | Meaning |
|---|---|
| USER | User running the process |
| PID | Process ID |
| %CPU | CPU usage |
| %MEM | Memory usage |
| VSZ | Virtual memory size |
| RSS | Resident memory size |
| STAT | Process status |
| START | Process start time |
| TIME | Accumulated CPU time |
| COMMAND | Command being executed |

### 10.3 Search for a Specific Process

Example:

```bash
ps aux | grep R
```

This searches the process list for lines containing `R`.

Another example:

```bash
ps aux | grep fastqc
```

This searches for processes containing `fastqc`.

**Note:** The `grep` command itself may also appear in the results because its command line contains the search term.

A more convenient alternative is:

```bash
pgrep -af fastqc
```

This displays matching process IDs and their command lines.

### 10.4 Display a Process by PID

```bash
ps -p 1234 -f
```

Replace `1234` with the actual process ID.

The `-p` option selects a specific process.

---

## 11. Monitoring Processes in Real Time

### 11.1 The `top` Command

`top` displays a continuously updated view of running processes and system resource usage.

Run:

```bash
top
```

It displays:

- CPU usage.
- Memory usage.
- Running processes.
- Process IDs.
- Resource consumption.
- Process ownership.

To exit:

```text
q
```

Press `q` on the keyboard.

### 11.2 Understanding CPU Usage

CPU usage indicates how much processing capacity a process is consuming.

A computationally intensive analysis may use a large proportion of available CPU resources.

For example, sequence alignment can use multiple CPU threads.

### 11.3 Understanding Memory Usage

Memory, or RAM, is used by programs while they execute.

Large bioinformatics datasets can require substantial memory.

For example:

- Single-cell datasets may contain hundreds of thousands of cells.
- Large alignment workflows may require significant RAM.
- WGCNA can require substantial memory when analysing large expression matrices.

### 11.4 The `htop` Command

`htop` is an interactive process-monitoring tool with a more user-friendly display than `top`.

Install it on Ubuntu if it is not already available:

```bash
sudo apt install htop
```

Run:

```bash
htop
```

It provides:

- CPU usage visualisation.
- Memory usage.
- Process details.
- Process searching.
- Interactive process management.

To exit, press:

```text
q
```

### 11.5 Check Memory Usage

Use:

```bash
free -h
```

This displays memory information in a human-readable format.

Important fields include:

- Total memory.
- Used memory.
- Free memory.
- Available memory.
- Swap memory.

### 11.6 Check Disk Space

Use:

```bash
df -h
```

This displays available and used filesystem space.

To check the size of a project directory:

```bash
du -sh project_directory/
```

These commands are useful when working with large sequencing datasets.

---

## 12. Managing Processes

Linux allows users to control running processes.

The most common process-management commands include:

| Command | Purpose |
|---|---|
| `kill` | Send a signal to a process |
| `pkill` | Send a signal to processes selected by name or pattern |
| `killall` | Send a signal to processes with a specified name |
| `jobs` | Display jobs associated with the current shell |
| `bg` | Resume a suspended job in the background |
| `fg` | Bring a background or suspended job to the foreground |
| `nohup` | Run a command so it can continue after terminal hangup |
| `nice` | Start a process with a specified scheduling priority |
| `renice` | Change the scheduling priority of a running process |

### 12.1 Stop a Process Using `kill`

Basic syntax:

```bash
kill PID
```

Example:

```bash
kill 1234
```

Replace `1234` with the actual PID.

By default, `kill` sends the SIGTERM signal.

SIGTERM requests that the process terminate gracefully.

This gives the program an opportunity to clean up before exiting.

### 12.2 Forcefully Terminate a Process

```bash
kill -9 1234
```

This sends SIGKILL.

The process is terminated immediately by the operating system and cannot perform its normal cleanup.

**Important:** Use `kill -9` only when a process does not respond to a normal termination request.

Forcefully terminating a bioinformatics analysis can leave incomplete output files.

### 12.3 Stop a Process Using Its Name

```bash
pkill fastqc
```

This sends the default termination signal to processes matching the specified name or pattern.

Use carefully because multiple processes may match.

### 12.4 Check Whether a Process Is Still Running

```bash
pgrep -af fastqc
```

If no matching process is returned, there may be no matching process currently running.

---

## 13. Foreground and Background Processes

When a command is executed normally, it usually runs in the foreground.

The terminal remains occupied until the command finishes or is interrupted.

For long-running bioinformatics analyses, running commands in the background can be useful.

### 13.1 Run a Command in the Foreground

Example:

```bash
sleep 60
```

This command waits for 60 seconds.

The terminal remains occupied while the command runs.

### 13.2 Run a Command in the Background

Add `&` at the end:

```bash
sleep 60 &
```

The command runs in the background.

The terminal becomes available for additional commands.

### 13.3 View Background Jobs

Use:

```bash
jobs
```

This displays jobs associated with the current shell.

### 13.4 Suspend a Running Process

While a foreground process is running, press:

```text
Ctrl + Z
```

This suspends the process and returns control to the shell.

The suspended process can be managed using `bg` or `fg`.

### 13.5 Resume a Process in the Background

Use:

```bash
bg
```

This resumes the most recently suspended job in the background.

### 13.6 Bring a Background Job to the Foreground

Use:

```bash
fg
```

This brings the most recently managed background or suspended job to the foreground.

If multiple jobs exist, specify the job number:

```bash
fg %1
```

### 13.7 Terminate a Background Job

First inspect the jobs:

```bash
jobs
```

Then terminate a selected job:

```bash
kill %1
```

This sends a termination signal to job number 1.

---

## 14. Running Long Analyses with `nohup`

Sometimes a computational analysis needs to continue even after the terminal session is closed.

The `nohup` command allows a process to ignore the SIGHUP signal normally associated with terminal hangup.

Example:

```bash
nohup Rscript analysis.R &
```

This starts an R script in the background.

By default, output is redirected to a file called `nohup.out` when appropriate.

### 14.1 Save Output to a Specific Log File

A more organised command is:

```bash
nohup Rscript analysis.R > analysis.log 2>&1 &
```

Explanation:

- `nohup` allows the command to continue after terminal hangup.
- `Rscript analysis.R` runs the R script.
- `>` redirects standard output to `analysis.log`.
- `2>&1` redirects standard error to the same destination.
- `&` starts the command in the background.

### 14.2 Check the Running Process

```bash
pgrep -af "Rscript analysis.R"
```

### 14.3 Monitor the Log File

```bash
tail -f analysis.log
```

This continuously displays new lines added to the log file.

Press `Ctrl + C` to stop monitoring the log.

**Important:** `nohup` is not a complete job-management system. For analyses that need reliable session persistence, logging, and recovery, tools such as `tmux`, `screen`, or workflow managers may be more appropriate.

---

## 15. Understanding Process Priority

Linux uses process scheduling to decide how CPU time is allocated among processes.

The `nice` value influences the scheduling priority of a process.

For normal processes, nice values generally range from:

```text
-20 to 19
```

- Lower nice values indicate higher scheduling priority.
- Higher nice values indicate lower scheduling priority.
- The default nice value is usually 0.

### 15.1 Start a Process with a Lower Priority

Example:

```bash
nice -n 10 Rscript analysis.R
```

This starts the R script with a nice value of 10.

It gives the process a lower scheduling priority than a typical process with nice value 0.

### 15.2 Change the Priority of a Running Process

Use:

```bash
renice 10 -p 1234
```

Replace `1234` with the actual PID.

This changes the nice value of the selected process to 10.

Changing a process to a higher priority may require administrative privileges.

**Important:** Nice values influence CPU scheduling priority. They do not directly limit memory usage or guarantee a particular execution time.

---

## 16. Practical Exercise: File Permissions and Process Management

In this exercise, you will practise changing permissions, inspecting processes, and monitoring resource usage.

### Step 1: Enter Your Practice Directory

```bash
cd ~/Embryo_RNAseq_Practice
```

### Step 2: Create a Shell Script

```bash
nano test_script.sh
```

Enter:

```bash
#!/bin/bash

echo "Bioinformatics practice script"
echo "Checking Linux file permissions"
```

Save and exit.

### Step 3: Inspect the File Permissions

```bash
ls -l test_script.sh
```

### Step 4: Add Execute Permission

```bash
chmod u+x test_script.sh
```

### Step 5: Check the Updated Permissions

```bash
ls -l test_script.sh
```

The owner should now have execute permission.

### Step 6: Execute the Script

```bash
./test_script.sh
```

Expected output:

```text
Bioinformatics practice script
Checking Linux file permissions
```

### Step 7: Set Numeric Permissions

```bash
chmod 644 test_script.sh
```

Inspect:

```bash
ls -l test_script.sh
```

The file should no longer have execute permission.

### Step 8: Restore Execute Permission

```bash
chmod 755 test_script.sh
```

Inspect again:

```bash
ls -l test_script.sh
```

### Step 9: Start a Background Process

```bash
sleep 300 &
```

This starts a process that waits for 300 seconds.

### Step 10: Identify the Process

```bash
jobs
```

Then:

```bash
pgrep -af sleep
```

Identify the PID associated with the sleep command.

### Step 11: Inspect the Process

```bash
ps -p PID -f
```

Replace `PID` with the actual process ID.

### Step 12: Monitor System Resources

```bash
top
```

Press `q` to exit.

Check memory:

```bash
free -h
```

Check disk space:

```bash
df -h
```

### Step 13: Terminate the Background Process

Use the actual PID:

```bash
kill PID
```

Check whether it has terminated:

```bash
pgrep -af sleep
```

**Exercise completed:** You have practised permission management, script execution, background processes, process inspection, and resource monitoring.

---

## 17. Common Errors and Troubleshooting

### 17.1 Permission Denied

Example:

```text
bash: ./analysis.sh: Permission denied
```

Possible reason:

The file does not have execute permission.

Check:

```bash
ls -l analysis.sh
```

Add execute permission:

```bash
chmod u+x analysis.sh
```

### 17.2 Operation Not Permitted

Example:

```text
Operation not permitted
```

Possible reasons:

- The user does not own the file.
- The operation requires administrative privileges.
- The filesystem restricts the requested operation.

Inspect ownership:

```bash
ls -l filename
```

Do not automatically use `sudo`. First identify why permission is restricted.

### 17.3 Process Not Found

Example:

```text
kill: (1234): No such process
```

Possible reasons:

- The process has already finished.
- The PID is incorrect.
- The process has terminated.

Check:

```bash
ps -p 1234
```

### 17.4 Process Is Using Too Much Memory

Inspect:

```bash
top
```

Or:

```bash
htop
```

Identify the process consuming memory.

Before stopping it, check whether it is performing an important analysis.

### 17.5 Background Job Stops Unexpectedly

A process started using `&` is still associated with its shell session.

Closing the terminal may cause it to receive a hangup signal.

For a simple long-running command, consider:

```bash
nohup command > output.log 2>&1 &
```

For longer interactive sessions, consider using `tmux` or `screen`.

### 17.6 Script Does Not Execute

Check:

```bash
ls -l analysis.sh
```

Check the first line of the script:

```bash
head -n 1 analysis.sh
```

A shell script commonly begins with:

```bash
#!/bin/bash
```

Add execute permission if necessary:

```bash
chmod u+x analysis.sh
```

---

## 18. Best Practices for Bioinformatics Workflows

1. Understand file ownership before modifying permissions.
2. Give users only the permissions they need.
3. Avoid using `chmod 777` as a general solution.
4. Avoid recursive permission changes unless necessary.
5. Use `sudo` only for administrative operations.
6. Monitor CPU and memory during computationally intensive analyses.
7. Check available disk space before processing large sequencing datasets.
8. Identify the correct PID before terminating a process.
9. Prefer graceful termination using `kill` before using `kill -9`.
10. Redirect output and errors to log files for long-running analyses.
11. Use background execution when appropriate.
12. Verify that a process has completed before using its output files.
13. Keep original sequencing data protected from accidental modification.
14. Use appropriate job-management tools when working with long-running or complex workflows.

---

## 19. Key Takeaways

- Linux permissions control access to files and directories.
- The three basic permissions are read, write, and execute.
- Permissions are assigned to owners, groups, and others.
- `ls -l` displays ownership and permission information.
- `chmod` modifies file permissions.
- `chown` changes file ownership.
- `sudo` provides authorised administrative privileges.
- A process is a running instance of a program.
- Every process has a Process ID (PID).
- `ps` displays process information.
- `top` and `htop` monitor running processes and system resources.
- `free -h` checks memory usage.
- `df -h` checks filesystem space.
- `kill` sends signals to processes.
- `jobs`, `bg`, and `fg` manage shell jobs.
- `nohup` allows a command to continue after terminal hangup.
- `nice` and `renice` influence process scheduling priority.

---

## 20. References and Further Reading

1. GNU Coreutils Manual: https://www.gnu.org/software/coreutils/manual/
2. Linux Manual Pages: https://man7.org/linux/man-pages/
3. Ubuntu Documentation: https://help.ubuntu.com/
4. Linux `chmod` Manual: https://man7.org/linux/man-pages/man1/chmod.1.html
5. Linux `chown` Manual: https://man7.org/linux/man-pages/man1/chown.1.html
6. Linux `ps` Manual: https://man7.org/linux/man-pages/man1/ps.1.html
7. Linux `kill` Manual: https://man7.org/linux/man-pages/man1/kill.1.html
8. Linux `top` Manual: https://man7.org/linux/man-pages/man1/top.1.html
