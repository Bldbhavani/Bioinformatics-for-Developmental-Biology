
# 05. Running STAR-Fusion and Interpreting Fusion Results

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Run STAR-Fusion using paired-end RNA-seq FASTQ files.
- Understand the main STAR-Fusion command-line parameters.
- Monitor a STAR-Fusion analysis.
- Locate and understand the generated output files.
- Interpret fusion prediction tables.
- Understand junction-read and spanning-fragment support.
- Explain FFPM and other commonly reported fields.
- Use FusionInspector to examine candidate fusions.
- Recognise potential false-positive fusion predictions.
- Record analysis details for reproducibility.

---

## 2. Introduction

In Chapter 04, we prepared the STAR-Fusion software, CTAT genome library and RNA-seq input files.

In this chapter, we will use those resources to perform fusion detection.

The main workflow is:

```text
RNA-seq FASTQ files
        |
        v
STAR-Fusion
        |
        v
STAR alignment
        |
        v
Chimeric alignment evidence
        |
        v
Candidate fusion identification
        |
        v
Fusion filtering and annotation
        |
        v
Fusion prediction tables
        |
        v
FusionInspector
        |
        v
Visual inspection and interpretation
```

STAR-Fusion processes the sequencing reads, identifies evidence supporting candidate fusion transcripts and produces tabular results.

The output must then be interpreted carefully to distinguish plausible biological events from technical artefacts.

---

## 3. Confirm the project directory structure

Before running the analysis, check that the required files are organised correctly.

Our project directory is:

```text
Gene_Fusion_Analysis/
|
|-- software/
|   |-- STAR-Fusion/
|
|-- reference/
|   |-- CTAT_genome_library/
|
|-- input/
|   |-- sample_R1.fastq.gz
|   |-- sample_R2.fastq.gz
|
|-- results/
|
|-- logs/
```

The directory names shown here are examples. Your actual extracted STAR-Fusion and CTAT library directory names may be different.

Move to the project directory:

```bash
cd ~/Gene_Fusion_Analysis
```

Check the contents:

```bash
ls -lh
```

Check the input files:

```bash
ls -lh input/
```

Check the software directory:

```bash
ls software/
```

Check the reference directory:

```bash
ls reference/
```

---

## 4. Set the required paths

Instead of repeatedly typing long directory paths, we can store them in shell variables.

Move to the project directory:

```bash
cd ~/Gene_Fusion_Analysis
```

Set the STAR-Fusion executable path:

```bash
STAR_FUSION=~/Gene_Fusion_Analysis/software/STAR-Fusion/STAR-Fusion
```

Set the CTAT genome library path:

```bash
CTAT_LIB=~/Gene_Fusion_Analysis/reference/CTAT_genome_library
```

Set the FASTQ file paths:

```bash
READ1=~/Gene_Fusion_Analysis/input/sample_R1.fastq.gz
READ2=~/Gene_Fusion_Analysis/input/sample_R2.fastq.gz
```

Set the output directory:

```bash
OUTDIR=~/Gene_Fusion_Analysis/results/sample_STAR_Fusion
```

Create the output directory:

```bash
mkdir -p "$OUTDIR"
```

### Important

The example paths must be replaced with the actual paths on your computer.

For example, if the extracted CTAT library has a long version-specific name, use that complete directory path instead of `CTAT_genome_library`.

### Check the variables

```bash
echo "$STAR_FUSION"
echo "$CTAT_LIB"
echo "$READ1"
echo "$READ2"
echo "$OUTDIR"
```

Check that the software exists:

```bash
test -x "$STAR_FUSION" && echo "STAR-Fusion executable found"
```

Check the reference directory:

```bash
test -d "$CTAT_LIB" && echo "CTAT library directory found"
```

Check the FASTQ files:

```bash
test -s "$READ1" && echo "R1 FASTQ found"
test -s "$READ2" && echo "R2 FASTQ found"
```

These checks confirm that the specified paths exist and that the input files are not empty.

They do not replace compatibility checks or FASTQ quality control.

---

## 5. Understand the STAR-Fusion command

For paired-end RNA-seq data, the general command structure is:

```bash
STAR-Fusion \
    --genome_lib_dir /path/to/CTAT_genome_library \
    --left_fq reads_R1.fastq.gz \
    --right_fq reads_R2.fastq.gz \
    --output_dir star_fusion_results
```

### Explanation of the parameters

| Parameter | Meaning |
|---|---|
| `--genome_lib_dir` | Location of the CTAT genome library |
| `--left_fq` | First FASTQ file |
| `--right_fq` | Second FASTQ file |
| `--output_dir` | Directory for the analysis outputs |

The two FASTQ files must represent the corresponding read pairs from the same sample.

### Additional useful parameters

| Parameter | Purpose |
|---|---|
| `--CPU` | Number of CPU threads to use |
| `--FusionInspector validate` | Requests FusionInspector validation mode |
| `--examine_coding_effect` | Examines predicted effects on coding regions |
| `--help` | Displays available command-line options |

The availability and behaviour of options can vary by software release. Check the help output for your installed version.

---

## 6. Run STAR-Fusion

We can now run the analysis using the paths prepared in Section 4.

### 6.1 Basic paired-end analysis

Run:

```bash
"$STAR_FUSION" \
    --genome_lib_dir "$CTAT_LIB" \
    --left_fq "$READ1" \
    --right_fq "$READ2" \
    --output_dir "$OUTDIR"
```

STAR-Fusion will use the specified reference library and FASTQ files to identify candidate fusion transcripts.

The software performs the required alignment and fusion detection steps as part of its workflow.

### 6.2 Run with multiple CPU threads

For a computer with sufficient available CPU resources, specify the number of threads:

```bash
"$STAR_FUSION" \
    --genome_lib_dir "$CTAT_LIB" \
    --left_fq "$READ1" \
    --right_fq "$READ2" \
    --output_dir "$OUTDIR" \
    --CPU 4
```

Here:

- `--CPU 4` requests four CPU threads.
- The number can be adjusted according to available resources.

Check the number of available processing units:

```bash
nproc
```

Do not allocate all available resources automatically. Leave enough CPU and memory for the operating system and other applications.

### 6.3 Request coding-effect examination

STAR-Fusion can also examine the predicted effects of fusion events on coding regions.

Example:

```bash
"$STAR_FUSION" \
    --genome_lib_dir "$CTAT_LIB" \
    --left_fq "$READ1" \
    --right_fq "$READ2" \
    --output_dir "$OUTDIR" \
    --CPU 4 \
    --examine_coding_effect
```

This can add information about the predicted coding consequences of fusion transcripts.

It does not experimentally demonstrate that a fusion protein is produced.

### 6.4 Request FusionInspector validation

FusionInspector can be used to examine candidate fusion transcripts in more detail.

Example:

```bash
"$STAR_FUSION" \
    --genome_lib_dir "$CTAT_LIB" \
    --left_fq "$READ1" \
    --right_fq "$READ2" \
    --output_dir "$OUTDIR" \
    --CPU 4 \
    --FusionInspector validate
```

The `validate` mode allows candidate fusion sequences to be examined using additional alignment and visualisation steps.

The precise FusionInspector options and outputs depend on the installed release.

### 6.5 Combined example

A combined command can request both coding-effect examination and FusionInspector validation:

```bash
"$STAR_FUSION" \
    --genome_lib_dir "$CTAT_LIB" \
    --left_fq "$READ1" \
    --right_fq "$READ2" \
    --output_dir "$OUTDIR" \
    --CPU 4 \
    --FusionInspector validate \
    --examine_coding_effect
```

Use the basic command first when learning the workflow. Add optional analysis features after confirming that the main pipeline works.

---

## 7. Monitor the analysis

STAR-Fusion may take time to complete, depending on:

- FASTQ file size.
- Sequencing depth.
- Number of CPU threads.
- Available memory.
- Reference library size.
- FusionInspector settings.

### 7.1 Monitor CPU and memory

Open another Ubuntu terminal and run:

```bash
top
```

Alternatively:

```bash
htop
```

If `htop` is unavailable:

```bash
sudo apt install htop -y
```

### 7.2 Check the output directory

While the analysis is running, inspect the output directory:

```bash
ls -lh "$OUTDIR"
```

Some files and subdirectories will appear as the workflow progresses.

### 7.3 Save the command output to a log

For future analyses, it is useful to save the terminal output.

Example:

```bash
"$STAR_FUSION" \
    --genome_lib_dir "$CTAT_LIB" \
    --left_fq "$READ1" \
    --right_fq "$READ2" \
    --output_dir "$OUTDIR" \
    --CPU 4 \
    2>&1 | tee ~/Gene_Fusion_Analysis/logs/sample_STAR_Fusion.log
```

The `tee` command displays the output in the terminal and saves a copy in the log file.

This is useful when troubleshooting an unsuccessful run.

**Note:** Run the command only once for a given output directory unless you intentionally want to resume or rerun the analysis. Check the installed version's behaviour before reusing an existing output directory.

---

## 8. Understanding STAR-Fusion output files

After a successful run, STAR-Fusion produces several files.

The exact file names and available intermediate files depend on the software version and options used.

Important output files commonly include:

| Output file | Purpose |
|---|---|
| `star-fusion.fusion_predictions.tsv` | Main fusion prediction table |
| `star-fusion.fusion_predictions.abridged.tsv` | Abridged fusion prediction table |
| `star-fusion.fusion_candidates.tsv` | Candidate fusion information in workflows or versions that produce this file |
| `Chimeric.out.junction` | STAR chimeric alignment junction information |
| FusionInspector output directory | Additional fusion inspection results |

### 8.1 Main prediction table

The main prediction table contains information about the candidate fusion events.

It is one of the most important files for downstream interpretation.

### 8.2 Abridged prediction table

The abridged table presents a more compact version of the prediction results.

It can be convenient for reviewing and sharing candidate fusion information.

Always retain the original full prediction table because it may contain additional evidence and annotation fields.

### 8.3 Chimeric alignment file

`Chimeric.out.junction` is generated by STAR during chimeric alignment analysis.

It contains information about chimeric alignment junctions.

This file provides lower-level alignment evidence used by fusion detection workflows.

### 8.4 FusionInspector results

When FusionInspector is requested and completes successfully, additional files and reports are generated.

These can include:

- Fusion-specific alignment files.
- Fusion transcript information.
- Visualisation-related files.
- HTML reports, depending on the workflow and software configuration.

---

## 9. Locate the output files

Move into the results directory:

```bash
cd ~/Gene_Fusion_Analysis/results/sample_STAR_Fusion
```

List the files:

```bash
ls -lh
```

Search for fusion prediction tables:

```bash
find . -type f -name "*fusion_predictions*"
```

Search for chimeric alignment files:

```bash
find . -type f -name "Chimeric.out.junction"
```

Search for FusionInspector directories:

```bash
find . -type d -name "*FusionInspector*"
```

Check the size of the output directory:

```bash
du -sh .
```

### Check whether the prediction table exists

```bash
test -s star-fusion.fusion_predictions.tsv \
    && echo "Fusion prediction table found"
```

A non-empty file is a useful first check, but it does not prove that the predictions are biologically valid.

---

## 10. Inspect the fusion prediction table

A STAR-Fusion prediction table is tab-separated.

We can inspect the first few lines using:

```bash
head star-fusion.fusion_predictions.tsv
```

To display only the column names:

```bash
head -n 1 star-fusion.fusion_predictions.tsv
```

To inspect the first five prediction records:

```bash
head -n 6 star-fusion.fusion_predictions.tsv
```

Remember that the first line contains the column names.

### Why use `head`?

Large result files may contain many records.

The `head` command allows us to inspect the structure without displaying the entire file.

### Check the number of lines

```bash
wc -l star-fusion.fusion_predictions.tsv
```

This counts the lines in the file, including the header.

It should not be interpreted directly as the number of confirmed biological fusions.

---

## 11. Important STAR-Fusion output fields

The precise columns can vary with the STAR-Fusion release and selected analysis options.

Common fields include:

| Field | Meaning |
|---|---|
| `#FusionName` | Names of the predicted fusion partners |
| `JunctionReadCount` | Number of reads supporting the fusion junction |
| `SpanningFragCount` | Number of fragments supporting the fusion through paired-end evidence |
| `LargeAnchorSupport` | Indicates whether the fusion has sufficient anchor support according to the tool's criteria |
| `FFPM` | Fusion fragments per million total mapped fragments |
| `LeftGene` | Annotation for the left fusion partner |
| `RightGene` | Annotation for the right fusion partner |
| `LeftBreakpoint` | Breakpoint information for the left partner |
| `RightBreakpoint` | Breakpoint information for the right partner |

Some fields may be absent or named differently in particular versions.

Always inspect the header of your actual result file before interpreting columns.

---

## 12. Understanding junction-read support

Junction reads are reads that span the predicted fusion junction.

For example:

```text
One sequencing read:

[ Gene A sequence | Gene B sequence ]

             |
             v
       Fusion junction
```

A read containing sequence from both fusion partners can provide direct evidence of a fusion transcript junction.

The `JunctionReadCount` field reports the number of supporting junction reads.

### Interpretation

A higher junction-read count can indicate stronger read-level support.

However, the count must be considered alongside:

- Mapping quality.
- Read uniqueness.
- Anchor length on both sides of the junction.
- Sequencing depth.
- Other supporting evidence.

A high count does not automatically establish that the fusion is genuine.

---

## 13. Understanding spanning-fragment support

A spanning fragment is a paired-end sequencing fragment whose reads provide evidence connecting the two fusion partners.

Example:

```text
Paired-end sequencing fragment:

Read 1                         Read 2
   |                              |
   v                              v
 Gene A                         Gene B
```

The two reads can map to different fusion partners even when neither read independently spans the junction.

The `SpanningFragCount` field reports supporting fragments of this type.

### Junction reads versus spanning fragments

| Feature | Junction reads | Spanning fragments |
|---|---|---|
| Evidence | Read crosses the fusion junction | Paired-end fragment connects fusion partners |
| Alignment | Split across two partners | Read mates support different partners |
| Breakpoint information | Can provide direct junction information | Usually provides indirect support |
| Interpretation | Evidence of a fusion transcript junction | Evidence that both partners occur within the same fragment |

Both forms of evidence are useful when evaluating a candidate fusion.

---

## 14. Understanding FFPM

FFPM stands for:

**Fusion Fragments Per Million mapped fragments.**

It is a normalised measure of fusion-supporting fragments relative to the total mapped sequencing fragments.

Conceptually:

\[
FFPM =
\frac{\text{Fusion-supporting fragments}}
{\text{Total mapped fragments}}
\times 1,000,000
\]

For example, if a hypothetical sample has:

- 20 fusion-supporting fragments.
- 10,000,000 total mapped fragments.

Then:

\[
FFPM =
\frac{20}{10,000,000}
\times 1,000,000
= 2
\]

The hypothetical FFPM value is 2.

This example explains the normalisation principle; it is not an actual STAR-Fusion result.

### Why is FFPM useful?

Raw read counts can be difficult to compare across samples with different sequencing depths.

A normalised measure helps account for differences in the total number of mapped fragments.

However, FFPM should not be treated as a universal measure of fusion expression or biological importance.

---

## 15. Understanding LargeAnchorSupport

A read supporting a fusion junction should have enough sequence on both sides of the junction to support reliable alignment.

These sequences are known as anchors.

Example:

```text
Read spanning fusion junction:

[ Gene A anchor | Gene B anchor ]
          |
          v
     Fusion junction
```

If one side has very little aligned sequence, the alignment may be unreliable.

The `LargeAnchorSupport` field provides information about whether a candidate meets the tool's large-anchor support criteria.

This helps assess the quality of junction evidence.

The exact criteria are determined by the STAR-Fusion implementation and should not be replaced with an arbitrary threshold.

---

## 16. Examine the predicted fusion partners

The fusion name generally identifies the two genes involved in the predicted fusion.

For example:

```text
GENE_A--GENE_B
```

This indicates a predicted fusion between GENE_A and GENE_B.

When examining a candidate, investigate:

1. The identity of both genes.
2. The predicted fusion orientation.
3. The breakpoint positions.
4. The supporting junction reads.
5. The supporting spanning fragments.
6. Whether the event is known or previously reported.
7. Whether the predicted transcript structure is plausible.

A predicted fusion should not be interpreted only from its gene names.

The alignment evidence and transcript structure are equally important.

---

## 17. FusionInspector

FusionInspector is associated with the STAR-Fusion workflow and can be used to examine predicted fusion candidates.

It provides additional information about the predicted fusion transcripts and their supporting sequencing reads.

### Main purposes

FusionInspector can help:

- Examine candidate fusion sequences.
- Re-evaluate read support.
- Inspect fusion-specific alignments.
- Generate visualisation-related outputs.
- Support further interpretation of candidate fusion events.

### Validation mode

A common way to request FusionInspector validation is:

```bash
"$STAR_FUSION" \
    --genome_lib_dir "$CTAT_LIB" \
    --left_fq "$READ1" \
    --right_fq "$READ2" \
    --output_dir "$OUTDIR" \
    --CPU 4 \
    --FusionInspector validate
```

The workflow may create a FusionInspector-related output directory inside the STAR-Fusion results directory.

### Important distinction

FusionInspector validation is computational examination of sequencing evidence.

It is not equivalent to experimental validation using methods such as:

- RT-PCR.
- Sanger sequencing.
- Targeted RNA sequencing.
- Other suitable molecular assays.

---

## 18. Visualising fusion candidates using IGV

Integrative Genomics Viewer (IGV) can be used to inspect sequencing alignments.

It is useful for examining:

- Read alignment positions.
- Split reads.
- Paired-end read relationships.
- Coverage around fusion regions.
- Potential alignment artefacts.

FusionInspector can generate supporting visualisation files and reports depending on the selected workflow.

### What should be examined?

When inspecting a candidate fusion:

1. Check whether reads support both fusion partners.
2. Examine the alignment across the predicted junction.
3. Look for consistent split-read evidence.
4. Check paired-end relationships.
5. Investigate whether the region contains repetitive sequences.
6. Assess whether the alignment is consistent with the predicted transcript.

A visualisation is an additional way to examine the evidence. It does not independently establish biological function.

---

## 19. Candidate fusion prioritisation

STAR-Fusion may report several candidate fusion events.

These should be prioritised using multiple criteria.

### 19.1 Read support

Examine:

- JunctionReadCount.
- SpanningFragCount.
- LargeAnchorSupport.
- FFPM.
- Mapping quality and alignment consistency.

### 19.2 Annotation

Examine:

- Fusion partner identities.
- Gene orientations.
- Breakpoint positions.
- Exon structures.
- Predicted coding consequences.

### 19.3 Biological relevance

Investigate:

- Whether the fusion has been previously reported.
- Whether either partner is associated with the disease or tissue.
- Whether the fusion is biologically plausible.
- Whether the predicted fusion retains relevant protein domains.

### 19.4 Technical reliability

Investigate:

- Repetitive genomic regions.
- Ambiguous mapping.
- Low-complexity sequences.
- Read-through transcription.
- Potential contamination.
- Reference and annotation compatibility.

### Important

There is no single read-count threshold that guarantees a genuine fusion.

A candidate should be assessed using the combined evidence and the requirements of the specific research question.

---

## 20. Common problems during STAR-Fusion analysis

| Problem | Possible cause | What to check |
|---|---|---|
| STAR-Fusion command not found | Incorrect executable path | Check the installation directory |
| CTAT library error | Incorrect or incompatible library | Verify the library path and version |
| FASTQ file not found | Incorrect input path | Check the filenames |
| Insufficient memory | Large dataset or limited RAM | Check memory availability |
| Insufficient disk space | Large intermediate files | Run `df -h` |
| STAR alignment fails | Input, reference or software problem | Inspect the log and STAR error messages |
| No fusion candidates detected | No detectable fusion evidence or technical limitations | Check data quality and alignment |
| Very few supporting reads | Low expression or sequencing depth | Review coverage and read quality |
| FusionInspector fails | Missing dependencies or configuration issue | Inspect the error log and version-specific requirements |
| Empty or incomplete output | Analysis stopped before completion | Check the log and final pipeline messages |

### Useful troubleshooting commands

Check the available memory:

```bash
free -h
```

Check available disk space:

```bash
df -h
```

Check the STAR-Fusion executable:

```bash
"$STAR_FUSION" --help
```

Inspect the saved log:

```bash
less ~/Gene_Fusion_Analysis/logs/sample_STAR_Fusion.log
```

Search the log for errors:

```bash
grep -i "error" \
    ~/Gene_Fusion_Analysis/logs/sample_STAR_Fusion.log
```

Search for completion messages:

```bash
grep -i "complete" \
    ~/Gene_Fusion_Analysis/logs/sample_STAR_Fusion.log
```

Do not assume that a prediction table exists means the entire workflow, including optional FusionInspector processing, completed successfully.

---

## 21. Practical exercise: Interpreting fusion predictions

Consider the following hypothetical prediction table:

| FusionName | JunctionReadCount | SpanningFragCount |
|---|---:|---:|
| GENE_A--GENE_B | 18 | 12 |
| GENE_C--GENE_D | 3 | 1 |
| GENE_E--GENE_F | 0 | 8 |

### Questions

1. Which candidate has the highest junction-read support?
2. Which candidate has spanning-fragment support but no junction reads?
3. Why should GENE_C--GENE_D be examined carefully?
4. Does the highest junction-read count automatically establish the most biologically important fusion?
5. Why is it useful to inspect the alignment evidence using IGV or FusionInspector?
6. What additional evidence would be required to experimentally validate a candidate?

### Interpretation

- GENE_A--GENE_B has support from both junction reads and spanning fragments.
- GENE_C--GENE_D has fewer supporting reads and requires careful assessment.
- GENE_E--GENE_F has spanning-fragment evidence but no junction-read support in this example.

These are hypothetical values for learning how to interpret the fields. They are not actual experimental results.

---

## 22. Reproducibility and analysis records

For each STAR-Fusion analysis, record the following:

| Information | Example |
|---|---|
| Sample name | sample_A |
| Software | STAR-Fusion |
| STAR-Fusion version | Record installed version |
| STAR version | Record installed version |
| Genome assembly | GRCh38 |
| CTAT library | Record complete library name |
| Input R1 | sample_A_R1.fastq.gz |
| Input R2 | sample_A_R2.fastq.gz |
| CPU threads | 4 |
| Output directory | results/sample_A |
| Analysis date | Record execution date |

### Why is this important?

Recording these details allows the analysis to be:

- Repeated.
- Checked.
- Compared across samples.
- Shared with collaborators.
- Reviewed during publication or reporting.

Do not rely only on the final prediction table. Retain the command, software versions, reference information and execution log.

---

## 23. Chapter summary

STAR-Fusion identifies candidate fusion transcripts using RNA-seq alignment evidence.

Key points:

- Paired-end FASTQ files are supplied using `--left_fq` and `--right_fq`.
- The CTAT reference library is supplied using `--genome_lib_dir`.
- The output directory is specified using `--output_dir`.
- `--CPU` controls the number of requested processing threads.
- STAR-Fusion uses STAR-based chimeric alignment evidence.
- The main prediction table contains candidate fusion information.
- Junction reads provide evidence spanning a fusion junction.
- Spanning fragments provide paired-end support connecting fusion partners.
- FFPM is a normalised fusion-support measure.
- LargeAnchorSupport helps assess junction anchor evidence.
- FusionInspector provides additional computational examination.
- IGV can help inspect sequencing alignments.
- Computational predictions require careful interpretation and may need experimental validation.

The next chapter will introduce whole-exome sequencing and the principles of variant analysis.

---

## 24. Further reading and official documentation

- STAR-Fusion GitHub repository: https://github.com/STAR-Fusion/STAR-Fusion
- STAR-Fusion usage documentation: https://github.com/STAR-Fusion/STAR-Fusion/wiki
- FusionInspector repository: https://github.com/FusionInspector/FusionInspector
- IGV documentation: https://igv.org/doc/
- STAR aligner: https://github.com/alexdobin/STAR

---

## 25. Completion checklist

- [ ] Confirm the STAR-Fusion installation.
- [ ] Set the STAR-Fusion executable path.
- [ ] Set the CTAT genome library path.
- [ ] Set the paired-end FASTQ paths.
- [ ] Understand the main command-line parameters.
- [ ] Run STAR-Fusion using paired-end data.
- [ ] Understand how to allocate CPU threads.
- [ ] Monitor the analysis.
- [ ] Save and inspect the execution log.
- [ ] Locate the main fusion prediction table.
- [ ] Understand junction-read support.
- [ ] Understand spanning-fragment support.
- [ ] Explain FFPM.
- [ ] Understand LargeAnchorSupport.
- [ ] Examine fusion partner annotations.
- [ ] Understand the role of FusionInspector.
- [ ] Understand how IGV can support visual inspection.
- [ ] Recognise common analysis problems.
- [ ] Record software and reference versions.
- [ ] Understand why computational predictions may require experimental validation.
