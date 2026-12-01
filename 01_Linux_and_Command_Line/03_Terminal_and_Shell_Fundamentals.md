# 03. Terminal and Shell Fundamentals

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Understand what a terminal and shell are.
- Distinguish between a terminal, shell, and command line.
- Understand the role of Bash in Linux.
- Recognise the structure of a Linux command.
- Identify commands, options, and arguments.
- Understand absolute and relative file paths.
- Interpret the Linux command prompt.
- Access command documentation and help.
- Use command history and essential keyboard shortcuts.

---

## 2. What Is a Terminal?

A **terminal** is an interface that allows users to interact with an operating system by entering text-based commands.

Instead of using a graphical interface with windows, icons, and menus, users can type commands to instruct the operating system to perform specific tasks.

In Ubuntu running through Windows Subsystem for Linux (WSL), the Ubuntu terminal provides access to the Linux command-line environment.

### 2.1 Terminal Responsibilities

A terminal allows users to:

- Enter commands.
- Display command output.
- View error messages.
- Interact with a shell.
- Run scripts and programs.

### 2.2 Why Is the Terminal Important in Bioinformatics?

Many bioinformatics tools are designed to run through the command line.

For example:

| Tool | Purpose |
|---|---|
| FastQC | Quality assessment of sequencing reads |
| Fastp | Quality control and trimming of sequencing reads |
| STAR | Alignment of RNA sequencing reads |
| HISAT2 | Alignment of sequencing reads |
| SAMtools | Manipulation and analysis of SAM/BAM files |
| SRA Toolkit | Downloading sequencing data from NCBI |

The terminal allows researchers to run these tools, process large datasets, and automate repetitive analyses.

---

## 3. What Is a Shell?

A **shell** is a command interpreter that receives commands from the user, interprets them, and communicates with the operating system to execute them.

The shell acts as an intermediary between the user and the operating system.

### 3.1 How Does a Shell Work?

A simplified process:

1. The user enters a command in the terminal.
2. The terminal passes the command to the shell.
3. The shell interprets the command.
4. The shell executes the requested program or operation.
5. The output or error message is displayed in the terminal.

### 3.2 Terminal vs Shell vs Command Line

These terms are related but have different meanings.

| Term | Meaning |
|---|---|
| Terminal | The interface used to enter commands and view output |
| Shell | The program that interprets and executes commands |
| Command line | The text-based interface or environment where commands are entered |

**Example:**

When opening Ubuntu in Windows:

- Ubuntu terminal provides the interface.
- Bash is the shell interpreting the commands.
- The command line is where you type instructions.

---

## 4. Common Linux Shells

Linux supports several types of shells. They differ in features, syntax, scripting capabilities, and user interaction.

| Shell | Full Name | Description |
|---|---|---|
| Bash | Bourne Again Shell | Widely used shell for Linux commands and scripting |
| sh | Bourne Shell | Traditional Unix shell |
| Zsh | Z Shell | Interactive shell with additional customisation features |
| Fish | Friendly Interactive Shell | User-friendly shell with helpful interactive features |
| Ksh | Korn Shell | Unix shell used for interactive work and scripting |

### 4.1 Bash (Bourne Again Shell)

**Bash** is one of the most widely used shells in Linux environments.

It is commonly used for:

- Running Linux commands.
- Managing files and directories.
- Executing bioinformatics tools.
- Writing shell scripts.
- Automating computational workflows.
- Running multiple analysis steps sequentially.

Many bioinformatics tutorials and command-line workflows use Bash.

### 4.2 Check Which Shell Is Running

Use:

```bash
echo $SHELL
```

**Explanation:**

- `echo` displays text or variable values.
- `$SHELL` is an environment variable that usually identifies the user's default login shell.

Example output:

```text
/bin/bash
```

The output indicates that Bash is the user's default shell.

**Important:** `$SHELL` usually reports the default login shell. It does not always identify the shell currently executing a command if the user has started a different shell session.

To check the current shell process, use:

```bash
ps -p $$ -o comm=
```

Example output:

```text
bash
```

---

## 5. Understanding Linux Command Structure

A Linux command generally follows this structure:

```bash
command [options] [arguments]
```

Each part has a different role.

| Component | Meaning |
|---|---|
| Command | The program or instruction to execute |
| Option | Modifies how the command behaves |
| Argument | Specifies the file, directory, or value on which the command operates |

Options and arguments are not compulsory for every command.

### 5.1 Command

A command tells Linux what operation to perform.

Example:

```bash
pwd
```

`pwd` displays the current working directory.

### 5.2 Options

Options modify the behaviour of a command.

Example:

```bash
ls -l
```

Here:

- `ls` lists directory contents.
- `-l` requests a long-format listing.

Another example:

```bash
ls -a
```

The `-a` option displays hidden files and directories as well.

### 5.3 Long Options

Some commands also support long options beginning with two hyphens.

Example:

```bash
ls --all
```

This performs the same general function as:

```bash
ls -a
```

### 5.4 Arguments

Arguments provide information about what the command should act on.

Example:

```bash
ls /home
```

Here:

- `ls` is the command.
- `/home` is the argument.

The command lists the contents of the `/home` directory.

### 5.5 Combining Options

Some commands allow multiple options to be combined.

Example:

```bash
ls -lah
```

This combines:

- `-l`: long-format listing.
- `-a`: include hidden files.
- `-h`: display file sizes in a human-readable format.

**Note:** Short options can often be combined, but this depends on the command. Always check the command's documentation.

---

## 6. Understanding the Linux Command Prompt

When Ubuntu opens, the terminal displays a command prompt.

A typical Bash prompt may look like this:

```text
bhavani@computer:~$
```

The prompt provides information about the current session.

| Component | Meaning |
|---|---|
| `bhavani` | Current username |
| `@` | Separates username and hostname |
| `computer` | Hostname of the system |
| `:` | Separates hostname from the current directory |
| `~` | Represents the user's home directory |
| `$` | Indicates a regular user shell prompt |

Your actual username and hostname may be different.

### 6.1 Understanding the Symbols

**Tilde (`~`)**

The tilde represents the current user's home directory.

For example:

```bash
/home/bhavani
```

may be represented as:

```bash
~
```

**Dollar Sign (`$`)**

A dollar sign usually indicates that the shell is running with regular user privileges.

**Hash Symbol (`#`)**

A hash symbol usually indicates a root shell prompt.

Example:

```text
root@computer:~#
```

The root user has administrative privileges.

**Important:** The `$` and `#` symbols are prompt indicators. They are not normally typed as part of the command.

---

## 7. Absolute and Relative Paths

A path specifies the location of a file or directory in the Linux filesystem.

There are two common types of paths:

1. Absolute path
2. Relative path

### 7.1 Absolute Path

An **absolute path** specifies the complete location of a file or directory starting from the root directory (`/`).

Example:

```text
/home/bhavani/Embryo_RNAseq
```

This identifies the location independently of the current working directory.

Another example:

```bash
cd /home/bhavani
```

The command specifies the complete path to the user's home directory.

### 7.2 Relative Path

A **relative path** specifies a location in relation to the current working directory.

Example:

If the current directory is:

```text
/home/bhavani
```

and a directory called `Embryo_RNAseq` exists inside it, the relative path is:

```text
Embryo_RNAseq
```

The command:

```bash
cd Embryo_RNAseq
```

uses the relative path to access that directory.

### 7.3 Special Path Symbols

| Symbol | Meaning |
|---|---|
| `/` | Root directory |
| `~` | Current user's home directory |
| `.` | Current directory |
| `..` | Parent directory |

Examples:

```bash
cd ~
```

Moves to the user's home directory.

```bash
cd .
```

Refers to the current directory.

```bash
cd ..
```

Moves to the parent directory.

**Note:** These commands are introduced here to explain path notation. File and directory navigation will be covered in more detail in the next chapters.

---

## 8. Getting Help in Linux

Linux provides built-in documentation and help options for understanding commands.

Three useful approaches are:

1. `man`
2. `--help`
3. `which`

### 8.1 The `man` Command

`man` stands for manual.

It displays the manual page for a command, including its description, available options, and usage information.

Syntax:

```bash
man command_name
```

Example:

```bash
man ls
```

This opens the manual page for the `ls` command.

Useful navigation keys inside a manual page:

| Key | Function |
|---|---|
| `Space` | Move down one page |
| `b` | Move up one page |
| `/word` | Search for a word |
| `n` | Move to the next search result |
| `q` | Exit the manual page |

### 8.2 The `--help` Option

Many Linux commands provide a short help summary.

Syntax:

```bash
command_name --help
```

Example:

```bash
ls --help
```

This displays information about the command and its available options.

**Difference between `man` and `--help`:**

| `man` | `--help` |
|---|---|
| Provides detailed documentation | Usually provides a shorter summary |
| Opens a manual page | Displays help directly in the terminal |
| Useful for understanding command behaviour | Useful for quickly checking syntax and options |

Not every program supports `--help` in exactly the same way.

### 8.3 The `which` Command

`which` identifies the executable location of a command by searching the directories listed in the `PATH` environment variable.

Example:

```bash
which fastqc
```

Possible output:

```text
/usr/bin/fastqc
```

This indicates that the FastQC executable is available at that location through the current `PATH`.

Another example:

```bash
which R
```

This checks the location of the R executable.

**Important:** If `which` produces no output, the command may not be installed or may not be available through the current `PATH`. Some commands are shell built-ins rather than separate executable files, so `which` is not suitable for checking every command.

---

## 9. Command History

Bash maintains a history of previously entered commands.

This is useful when working with repetitive bioinformatics workflows.

### 9.1 Display Command History

Use:

```bash
history
```

This displays previously entered commands.

### 9.2 Navigate Previous Commands

Use the keyboard:

- `↑` (Up Arrow): Display the previous command.
- `↓` (Down Arrow): Move forward through command history.

This avoids repeatedly typing long commands.

### 9.3 Search Command History

Press:

```text
Ctrl + R
```

This starts a reverse search through command history.

Type part of a previously used command to find it.

Press `Enter` to execute the displayed command, or use the arrow keys to edit it before execution.

---

## 10. Essential Terminal Keyboard Shortcuts

Keyboard shortcuts make command-line work faster and reduce repetitive typing.

| Shortcut | Function |
|---|---|
| `Ctrl + C` | Interrupt the currently running foreground command |
| `Ctrl + D` | Send an end-of-input signal; may exit the shell if used at an empty prompt |
| `Ctrl + L` | Clear the terminal display |
| `Ctrl + A` | Move the cursor to the beginning of the command line |
| `Ctrl + E` | Move the cursor to the end of the command line |
| `Ctrl + U` | Delete text from the cursor to the beginning of the line |
| `Ctrl + K` | Delete text from the cursor to the end of the line |
| `Ctrl + W` | Delete the word before the cursor |
| `Ctrl + R` | Search command history |
| `Tab` | Autocomplete commands, filenames, and directory names |
| `↑` | Display the previous command |
| `↓` | Display the next command in history |

### 10.1 Tab Completion

Tab completion helps complete commands and file or directory names.

For example, when typing:

```bash
cd /home/bha
```

pressing `Tab` may complete the directory name if the match is unambiguous.

If multiple names match, pressing `Tab` twice may display the available matches.

This is particularly useful when working with long filenames and directory paths.

---

## 11. Understanding the PATH Environment Variable

`PATH` is an environment variable containing a list of directories where the shell searches for executable programs.

When a command is entered without specifying its full path, the shell searches the directories listed in `PATH`.

### 11.1 Display PATH

Use:

```bash
echo $PATH
```

Example output:

```text
/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin
```

The colon (`:`) separates individual directory locations.

### 11.2 Why Is PATH Important in Bioinformatics?

Bioinformatics software often installs executable programs in specific directories.

For example, if FastQC is installed in a directory included in `PATH`, the user can run:

```bash
fastqc
```

without typing the complete executable location.

If the executable directory is not included in `PATH`, the shell may return a command-not-found error even when the software is installed.

---

## 12. Practical Summary

The following commands and concepts are useful when starting a Linux session.

| Command or Concept | Purpose |
|---|---|
| `echo $SHELL` | Display the default login shell |
| `ps -p $$ -o comm=` | Identify the current shell process |
| `pwd` | Display the current working directory |
| `echo $HOME` | Display the home directory |
| `echo $PATH` | Display executable search directories |
| `man command_name` | Open the manual for a command |
| `command_name --help` | Display command help |
| `which command_name` | Locate an executable through PATH |
| `history` | Display command history |
| `Ctrl + R` | Search command history |
| `Tab` | Autocomplete commands and paths |

---

## 13. Key Takeaways

- A terminal is the interface used to enter commands and view output.
- A shell interprets commands and communicates with the operating system.
- Bash is a widely used shell in Linux and bioinformatics workflows.
- Linux commands generally follow the structure `command [options] [arguments]`.
- Absolute paths start from the root directory, whereas relative paths depend on the current working directory.
- The command prompt provides information about the user, system, and current directory.
- `man` and `--help` provide command documentation.
- `which` helps locate executable programs available through `PATH`.
- Command history and keyboard shortcuts make terminal work more efficient.

---

## 14. References and Further Reading

1. GNU Bash Manual: https://www.gnu.org/software/bash/manual/
2. Ubuntu Documentation: https://help.ubuntu.com/
3. Linux man-pages project: https://www.kernel.org/doc/man-pages/
4. GNU Coreutils Manual: https://www.gnu.org/software/coreutils/manual/
5. Microsoft WSL Documentation: https://learn.microsoft.com/en-us/windows/wsl/
