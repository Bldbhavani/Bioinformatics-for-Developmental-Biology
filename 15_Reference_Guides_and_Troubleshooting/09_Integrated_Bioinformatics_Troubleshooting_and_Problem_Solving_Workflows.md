
# Chapter 09 — Integrated Bioinformatics Troubleshooting and Problem-Solving Workflows

## 1. Introduction

Bioinformatics workflows involve several computational stages, including:

- Data acquisition.
- File validation.
- Quality control.
- Data preprocessing.
- Sequence alignment.
- Quantification.
- Statistical analysis.
- Visualisation.
- Biological interpretation.

A problem at an early stage can affect every subsequent stage.

For example, incorrect sample identification can lead to incorrect alignment summaries, misleading expression comparisons and invalid biological conclusions.

This chapter provides a systematic approach to troubleshooting problems across different bioinformatics workflows.

The main objectives are to:

1. Recognise common computational and data-quality problems.
2. Identify where a problem originated.
3. Investigate possible causes.
4. Select appropriate corrective actions.
5. Validate corrected outputs.
6. Document troubleshooting decisions.
7. Develop reliable problem-solving habits.

---

# PART I — A SYSTEMATIC TROUBLESHOOTING APPROACH

## 2. The Bioinformatics Problem-Solving Cycle

When an error occurs, avoid immediately changing several parameters or reinstalling software.

Instead, follow a structured process.

### Step 1: Identify the problem

Determine exactly what happened.

Examples:

- A command failed.
- An output file was not generated.
- Mapping percentage was unexpectedly low.
- An R object contains missing values.
- A workflow stopped halfway.
- A sample appears different from the others.

### Step 2: Locate the affected stage

Identify the stage where the problem first appeared.

For example:

```text
Raw FASTQ
    |
    v
FastQC
    |
    v
Trimming
    |
    v
Alignment
    |
    v
Quantification
    |
    v
Differential Expression
```

If the alignment stage fails, inspect its input files, reference files, software and parameters before investigating downstream differential expression.

### Step 3: Collect evidence

Check:

- Error messages.
- Log files.
- Input files.
- Output files.
- Software versions.
- Resource usage.
- Analysis parameters.

### Step 4: Identify possible causes

Separate possible causes into categories:

- Input-data problems.
- File-format problems.
- Software problems.
- Environment problems.
- Parameter problems.
- Reference-file problems.
- Biological or experimental variation.

### Step 5: Test one correction at a time

Change only the parameter or component that addresses the suspected problem.

This makes it easier to understand which change affected the result.

### Step 6: Validate the result

Check whether:

- The command completed successfully.
- The expected files were created.
- Output files are structurally valid.
- QC metrics improved where expected.
- No unexpected samples or data were lost.

### Step 7: Document the decision

Record:

- What happened.
- What was investigated.
- What caused the problem, if established.
- What was changed.
- What validation was performed.

---

## 3. Classifying Bioinformatics Problems

| Category | Example | Initial investigation |
|---|---|---|
| File problem | FASTQ cannot be opened | Check path and file integrity |
| Format problem | Incorrect column structure | Inspect file format |
| Software problem | Command not found | Check installation |
| Environment problem | Package unavailable | Check active environment |
| Memory problem | Process terminated | Inspect available RAM |
| Storage problem | No space left | Check disk usage |
| Parameter problem | Unexpected alignment output | Review command settings |
| Reference problem | Chromosome names do not match | Check genome and annotation |
| Metadata problem | Sample labels are inconsistent | Verify sample identifiers |
| Biological variation | Unexpected expression pattern | Review experimental context |

A successful troubleshooting process identifies the source of the problem rather than simply suppressing the error.

---

# PART II — GENERAL LINUX TROUBLESHOOTING

## 4. Checking the Working Directory

Many file-related errors occur because a command is executed from the wrong directory.

### Check current directory

```bash
pwd
```

### List files

```bash
ls -lh
```

### Search for a specific file

```bash
find . -name "sample_R1.fastq.gz"
```

### Change directory

```bash
cd ~/Embryo_RNAseq
```

### Use an absolute path

```bash
fastqc /home/bhavani/Embryo_RNAseq/data/sample_R1.fastq.gz
```

### Common problem

```text
No such file or directory
```

Possible causes:

- Incorrect filename.
- Incorrect directory.
- Typographical error.
- File has not been downloaded.
- File has been moved.

Do not assume that the software is broken until the input path has been checked.

---

## 5. Checking File Permissions

### Inspect permissions

```bash
ls -l script.sh
```

Example:

```text
-rw-r--r-- 1 user user 500 script.sh
```

The file does not have execute permission.

### Add execute permission

```bash
chmod u+x script.sh
```

### Execute the script

```bash
./script.sh
```

Alternatively:

```bash
bash script.sh
```

### Common problem

```text
Permission denied
```

Check:

1. Whether the file has execute permission.
2. Whether the directory can be accessed.
3. Whether the current user owns or can access the file.

Avoid using `chmod 777` as a general solution. Grant only the permissions required.

---

## 6. Checking Disk Space

Large sequencing datasets can occupy substantial storage.

### Check filesystem usage

```bash
df -h
```

### Check directory size

```bash
du -sh data/
```

### Identify large directories

```bash
du -h --max-depth=1 . | sort -h
```

### Common problem

```text
No space left on device
```

Possible causes:

- Large FASTQ files.
- Temporary alignment files.
- Duplicate result directories.
- Large intermediate files.
- Accumulated log files.

### Corrective actions

1. Identify large files.
2. Confirm which files are no longer required.
3. Check whether outputs can be regenerated.
4. Back up important data.
5. Remove only verified unnecessary files.

Never delete original sequencing data simply to free storage without confirming that a safe copy exists.

---

## 7. Checking Memory and CPU Resources

Some bioinformatics applications require substantial memory.

### Check memory

```bash
free -h
```

### Monitor processes

```bash
top
```

### Check CPU information

```bash
lscpu
```

### Check the number of available processors

```bash
nproc
```

### Common problem

A process terminates unexpectedly during genome indexing or alignment.

Possible causes:

- Insufficient RAM.
- Too many parallel processes.
- Large reference genome.
- Excessive memory requirements.
- Operating-system or WSL resource limits.

### Corrective actions

- Reduce the number of parallel jobs.
- Use a smaller test dataset.
- Check software memory requirements.
- Close unnecessary applications.
- Review WSL resource allocation if applicable.
- Consider a suitable high-memory computing environment.

Reducing thread count may reduce resource usage, but it does not necessarily reduce the memory required by every program.

---

# PART III — SEQUENCING DATA TROUBLESHOOTING

## 8. Problem: FastQC Cannot Open a FASTQ File

### Possible causes

- Incorrect file path.
- Corrupted gzip file.
- Incomplete download.
- Unsupported file format.
- File permission problem.

### Step 1: Check whether the file exists

```bash
ls -lh data/raw/sample_R1.fastq.gz
```

### Step 2: Check gzip integrity

```bash
gzip -t data/raw/sample_R1.fastq.gz
```

### Step 3: Inspect file content

```bash
zcat data/raw/sample_R1.fastq.gz | head
```

### Step 4: Run FastQC again

```bash
fastqc data/raw/sample_R1.fastq.gz --outdir results/fastqc/
```

### Interpretation

If gzip integrity checking fails, investigate whether the file was incompletely downloaded or transferred.

Do not rename a corrupted file and assume that this fixes it.

---

## 9. Problem: Poor Per-Base Sequence Quality

### Possible observations

FastQC may show declining quality towards the end of reads.

### Possible causes

- Sequencing-cycle effects.
- Platform-specific quality decline.
- Library preparation issues.
- Low-quality sequencing cycles.

### Investigation

1. Review the per-base quality plot.
2. Compare all samples.
3. Check whether the pattern occurs in R1, R2 or both.
4. Review sequencing platform information.
5. Examine whether the pattern is consistent across samples.

### Possible corrective actions

- Use an appropriate quality-trimming method.
- Apply protocol-specific trimming settings.
- Reassess quality after trimming.
- Consider whether affected reads remain suitable for downstream analysis.

### Important consideration

Do not automatically remove a fixed number of bases from every read.

Trimming should be supported by the observed quality profile and the requirements of the downstream analysis.

---

## 10. Problem: High Adapter Content

### Possible causes

- Sequencing inserts shorter than the read length.
- Incomplete adapter removal.
- Incorrect adapter sequence supplied during trimming.
- Library preparation contamination.

### Investigation

Check:

- FastQC adapter content.
- Overrepresented sequences.
- Library preparation protocol.
- Adapter sequences specified by the sequencing provider.

### Possible correction using Cutadapt

```bash
cutadapt \
    -a ADAPTER_SEQUENCE \
    -o sample_R1_trimmed.fastq.gz \
    sample_R1.fastq.gz
```

For paired-end data, adapter handling should be configured for both read files.

### Validate

Run FastQC again:

```bash
fastqc sample_R1_trimmed.fastq.gz --outdir results/fastqc_trimmed/
```

### Important consideration

`ADAPTER_SEQUENCE` is an intentional placeholder. Replace it with the correct sequence from the library protocol.

Do not use an arbitrary adapter sequence.

---

## 11. Problem: High Sequence Duplication

FastQC may report high sequence duplication.

### Possible causes

- PCR amplification.
- Low library complexity.
- High expression of a small number of transcripts.
- Targeted sequencing.
- Biological enrichment.

### Investigation

1. Check library preparation.
2. Examine duplication metrics from the alignment workflow.
3. Compare samples.
4. Review sequencing depth.
5. Determine whether duplication is expected for the assay.

### Important consideration

High duplication is not always evidence of poor sequencing.

Highly expressed transcripts can generate many identical or similar reads.

Do not remove duplicated reads automatically without considering the library type and downstream analysis.

---

## 12. Problem: Unusual GC Content

### Possible causes

- Organism-specific GC composition.
- Contamination.
- Library preparation bias.
- PCR amplification bias.
- Incorrect reference or sample information.

### Investigation

1. Check the expected organism.
2. Compare sample GC profiles.
3. Review overrepresented sequences.
4. Examine alignment results.
5. Investigate possible contamination.

### Important consideration

GC content depends on biological composition.

A deviation from the FastQC theoretical distribution does not independently establish contamination.

---

# PART IV — READ PREPROCESSING TROUBLESHOOTING

## 13. Problem: Too Many Reads Are Removed During Trimming

### Possible causes

- Incorrect adapter sequence.
- Excessively strict quality threshold.
- Minimum length set too high.
- Poor raw sequencing quality.
- Incorrect input file pairing.

### Investigation

Review the trimming report.

Compare:

- Input read count.
- Retained read count.
- Adapter removal.
- Quality trimming.
- Length filtering.
- Paired-end read retention.

### Corrective actions

1. Verify adapter sequences.
2. Review the quality profile.
3. Check whether thresholds match the protocol.
4. Test an alternative justified parameter set.
5. Compare post-trimming quality and retained read counts.

### Important principle

The goal is not to retain the maximum number of reads at any cost.

The goal is to retain useful reads while removing technical artefacts without excessive information loss.

---

## 14. Problem: Paired-End Read Counts Do Not Match

Paired-end sequencing generates corresponding R1 and R2 reads.

Unexpected differences can occur because of:

- Incomplete downloads.
- Incorrect file pairing.
- Independent filtering.
- Incorrect file naming.
- Corrupted FASTQ files.

### Check record counts

For standard four-line FASTQ files:

```bash
zcat sample_R1.fastq.gz | awk 'END {print NR/4}'

zcat sample_R2.fastq.gz | awk 'END {print NR/4}'
```

### Important limitation

These commands assume standard four-line FASTQ records.

For more complex FASTQ files, use a FASTQ-aware parser.

### Investigate

- Check whether both files came from the same sample.
- Review the trimming report.
- Check whether the software preserved paired-end synchronisation.
- Inspect read identifiers.

Do not combine unrelated R1 and R2 files to make the read counts match.

---

# PART V — ALIGNMENT TROUBLESHOOTING

## 15. Problem: Low Mapping Percentage

Low mapping percentage means that a relatively small fraction of reads aligned to the reference under the selected alignment settings.

### Possible causes

- Incorrect reference genome.
- Wrong organism reference.
- Poor read quality.
- Adapter contamination.
- Contamination from another organism.
- Incorrect library orientation settings.
- Incompatible genome annotation or index.
- Sequencing errors.

### Investigation workflow

```text
Low mapping percentage
        |
        v
Check reference genome
        |
        v
Confirm organism and assembly
        |
        v
Check FASTQ quality
        |
        v
Review trimming results
        |
        v
Check alignment settings
        |
        v
Investigate contamination
        |
        v
Reassess alignment statistics
```

### Example checks

Check FASTQ files:

```bash
gzip -t sample_R1.fastq.gz
```

Check alignment summary:

```bash
samtools flagstat sample.bam
```

Check reference genome identifiers:

```bash
grep "^>" reference/genome.fa | head
```

### Important consideration

Do not assume that low mapping percentage is caused by poor read quality.

Reference incompatibility, contamination and library-specific issues can also cause low mapping.

---

## 16. Problem: High Multimapping

Multimapping occurs when reads align to multiple genomic locations.

### Possible causes

- Repetitive genomic regions.
- Gene families.
- Pseudogenes.
- Highly similar transcripts.
- Short read length.
- Incomplete or inappropriate reference representation.

### Investigation

Review:

- Alignment reports.
- Genome composition.
- Read length.
- Aligner settings.
- Reference annotation.

### Corrective actions

Use alignment parameters appropriate for the analysis.

For gene expression quantification, determine how multimapping reads are handled by the selected quantification method.

### Important consideration

Do not assume that every multimapped read is an error.

Some genomic regions naturally contain repetitive sequences and homologous genes.

---

## 17. Problem: Incorrect Strand-Specific RNA-seq Results

RNA-seq libraries may be stranded or unstranded.

Incorrect strand settings can affect gene-level quantification.

### Possible causes

- Incorrect library preparation information.
- Wrong strand setting in the quantification software.
- Incorrect interpretation of R1 and R2 orientation.

### Investigation

1. Check the library preparation protocol.
2. Confirm the expected strandedness.
3. Examine the quantification software settings.
4. Use a suitable strandedness assessment tool where appropriate.

One option is RSeQC.

Documentation:

https://rseqc.sourceforge.net/

### Important consideration

Do not choose a strand-specific setting based only on the expected biology.

Confirm it from the library protocol or an appropriate technical assessment.

---

# PART VI — RNA-seq QUANTIFICATION TROUBLESHOOTING

## 18. Problem: Gene Count Matrix Contains Unexpected Values

### Possible causes

- Wrong input format.
- Incorrect annotation.
- Incorrect column selection.
- Gene identifiers not handled correctly.
- Normalised values mistaken for raw counts.
- Incorrect import settings.

### Inspect the file

```bash
head gene_counts.tsv
```

### Import in R

```r
counts <- read.delim(
  "gene_counts.tsv",
  row.names = 1,
  check.names = FALSE
)
```

### Check dimensions

```r
dim(counts)
```

### Check structure

```r
str(counts)
```

### Check missing values

```r
sum(is.na(counts))
```

### Check numeric values

```r
summary(as.matrix(counts))
```

### Important consideration

Some quantification tools produce additional annotation columns.

Do not assume that every column in the output file represents a sample.

Identify the actual count columns before constructing a count matrix.

---

## 19. Problem: DESeq2 Reports an Error About Non-Integer Counts

### Possible cause

Normalised expression values or transcript abundance estimates may have been supplied as raw counts.

### Check values

```r
head(counts)
```

### Check whether values are integers

```r
all(
  as.matrix(counts) ==
    round(as.matrix(counts)),
  na.rm = TRUE
)
```

### Corrective action

Use an appropriate count matrix generated by a compatible gene-level counting method.

Do not simply round TPM, FPKM or other normalised expression values to make them appear integer-valued.

### Important distinction

Some workflows use estimated transcript counts with specialised import and statistical methods.

The correct analysis depends on how the quantification was performed.

For example, transcript-level estimates may be imported using `tximport` before DESeq2 analysis.

Documentation:

https://bioconductor.org/packages/tximport/

---

## 20. Problem: Too Few Genes Are Detected

### Possible causes

- Low sequencing depth.
- Poor RNA quality.
- Incorrect reference annotation.
- Incorrect sample type.
- Excessive filtering.
- Quantification problems.

### Investigation

Check:

1. Library sizes.
2. Number of detected genes.
3. Raw read quality.
4. Mapping statistics.
5. Reference annotation.
6. Filtering thresholds.

### Corrective action

Investigate the stage where gene detection decreased.

Do not automatically lower all filtering thresholds.

A large number of detected genes is not necessarily evidence of a better dataset.

---

# PART VII — DIFFERENTIAL EXPRESSION TROUBLESHOOTING

## 21. Problem: No Significant Differentially Expressed Genes

### Possible causes

- Small sample size.
- High biological variability.
- Weak treatment effect.
- Low sequencing depth.
- Incorrect sample labels.
- Incorrect experimental design.
- Strong batch effects.
- Excessive filtering.

### Investigation

Check:

- Sample metadata.
- Biological replicate numbers.
- Library sizes.
- PCA.
- Sample correlation.
- Count distributions.
- Fold changes.
- Adjusted p-values.

### Corrective actions

1. Confirm that the intended contrast was tested.
2. Verify the reference group.
3. Check sample labels.
4. Review the experimental design.
5. Investigate batch effects.
6. Examine effect sizes and uncertainty.
7. Check whether the analysis has sufficient statistical power.

### Important consideration

Do not repeatedly change significance thresholds until genes appear significant.

A result with no significant genes may be a valid outcome.

---

## 22. Problem: Very Large Numbers of Differentially Expressed Genes

### Possible causes

- Strong biological effect.
- Incorrect sample labels.
- Batch confounding.
- Incorrect normalisation.
- Poor sample quality.
- Incorrect statistical design.
- Comparison of unrelated samples.

### Investigation

1. Confirm sample identity.
2. Review metadata.
3. Inspect PCA.
4. Check count distributions.
5. Review normalisation.
6. Verify the contrast.
7. Examine fold-change distributions.

### Important consideration

A large number of significant genes is not automatically evidence of a strong biological discovery.

Check whether the experimental design supports the comparison.

---

## 23. Problem: PCA Shows Unexpected Sample Separation

### Possible causes

- Batch effects.
- Tissue composition.
- Biological heterogeneity.
- Incorrect sample labels.
- Technical differences.
- Differences in sequencing depth.

### Investigation

Check:

- PCA coloured by condition.
- PCA coloured by batch.
- Sample correlation.
- Library size.
- QC metrics.
- Sample metadata.

### Example

```r
plotPCA(
  vsd,
  intgroup = c("Condition", "Batch")
)
```

The variables must exist in the metadata used to create the DESeq2 object.

### Important consideration

PCA is exploratory.

It cannot independently establish the cause of sample separation.

Do not remove samples solely because they separate from the expected group.

---

# PART VIII — SINGLE-CELL TROUBLESHOOTING

## 24. Problem: Very Few Cells Remain After QC

### Possible causes

- Poor tissue dissociation.
- Low cell viability.
- Low sequencing quality.
- Excessively strict filtering.
- High mitochondrial content.
- Incorrect cell-calling thresholds.
- Empty droplets.

### Investigation

Review:

- nFeature_RNA.
- nCount_RNA.
- percent.mt.
- Number of cells per sample.
- Empty-droplet detection.
- Doublet detection.
- Tissue-processing information.

### Corrective actions

1. Examine QC distributions.
2. Compare samples.
3. Investigate sample-specific problems.
4. Review filtering thresholds.
5. Check whether biological cell populations have distinct characteristics.

### Important consideration

Do not assume that all cells with unusual QC metrics are poor-quality cells.

Some biologically important cell types naturally have different RNA content or mitochondrial activity.

---

## 25. Problem: Unexpectedly High Doublet Scores

### Possible causes

- High cell loading.
- High cell concentration.
- Sample aggregation.
- Technical barcode issues.
- Inappropriate doublet-detection settings.

### Investigation

Check:

- Expected loading concentration.
- Estimated doublet rate.
- Cell recovery.
- Doublet score distributions.
- Cell-type combinations.

### Corrective actions

- Use an appropriate doublet-detection method.
- Review expected doublet rates.
- Investigate suspicious clusters.
- Compare results across samples.

### Important consideration

Computational doublet scores are estimates.

They should not be interpreted as direct proof that a particular cell barcode contains two cells.

---

## 26. Problem: Poor Integration of Single-Cell Datasets

### Possible causes

- Strong batch effects.
- Different cell populations across datasets.
- Incorrect feature selection.
- Poor sample quality.
- Incorrect integration parameters.
- Biological differences between conditions.

### Investigation

Compare:

- Unintegrated data.
- Integrated data.
- Batch distribution.
- Cell-type distribution.
- Marker-gene expression.
- Biological condition distribution.

### Corrective actions

1. Verify that datasets are compatible.
2. Check quality before integration.
3. Evaluate feature selection.
4. Compare appropriate integration methods.
5. Inspect whether biological variation has been removed.

### Important consideration

Integration is not successful simply because cells from different datasets mix together on a UMAP plot.

Overcorrection can remove genuine biological differences.

---

# PART IX — scATAC-seq AND DNA METHYLATION TROUBLESHOOTING

## 27. Problem: Low scATAC-seq TSS Enrichment

### Possible causes

- Poor chromatin quality.
- Low sequencing depth.
- Poor transposition efficiency.
- Incorrect TSS annotation.
- Inappropriate reference genome.
- Technical processing problems.

### Investigation

Check:

- TSS annotation.
- Fragment distribution.
- Sequencing depth.
- Sample preparation.
- Reference genome compatibility.

### Corrective actions

Verify the annotation and reference first, then investigate experimental and sequencing factors.

### Important consideration

TSS enrichment depends on the annotation and analytical implementation.

Thresholds should be selected based on the experimental system and established workflow.

---

## 28. Problem: Low FRiP in scATAC-seq

FRiP is the fraction of reads or fragments falling within called peaks.

### Possible causes

- Poor chromatin accessibility signal.
- Incorrect peak set.
- Insufficient sequencing depth.
- Poor peak calling.
- Inappropriate reference or genome annotation.

### Investigation

Check:

- Peak set.
- Fragment file.
- Sample quality.
- Sequencing depth.
- Peak-calling parameters.

### Important consideration

FRiP depends on the peak set used for calculation.

Values should not be compared blindly when different peak sets or calculation methods have been used.

---

## 29. Problem: Poor Bisulfite Conversion

Incomplete bisulfite conversion can cause unmethylated cytosines to be incorrectly interpreted as methylated.

### Possible causes

- Incomplete conversion reaction.
- Incorrect reaction conditions.
- Poor sample preparation.
- Degraded DNA.
- Technical protocol problems.

### Investigation

Review:

- Conversion-control information.
- Bismark reports.
- Sequencing quality.
- Library preparation records.
- Conversion metrics.

### Corrective actions

Investigate the experimental protocol and conversion controls.

Do not attempt to correct an experimental conversion failure simply by changing downstream statistical thresholds.

---

# PART X — SOFTWARE AND WORKFLOW TROUBLESHOOTING

## 30. Problem: Command Not Found

### Example

```text
fastqc: command not found
```

### Check installation

```bash
which fastqc
```

### Check version

```bash
fastqc --version
```

### Check Conda environments

```bash
conda env list
```

### Activate the required environment

```bash
conda activate bioinfo
```

### Important consideration

Software may be installed in one Conda environment but unavailable in another.

Check the active environment before reinstalling software.

---

## 31. Problem: R Package Installation Failure

### Possible causes

- Incorrect R version.
- Incompatible Bioconductor version.
- Missing system libraries.
- Network problems.
- Repository configuration problems.

### Check R version

```r
R.version.string
```

### Check Bioconductor version

```r
BiocManager::version()
```

### Install BiocManager if required

```r
install.packages("BiocManager")
```

### Install a Bioconductor package

```r
BiocManager::install("DESeq2")
```

### Check package installation

```r
packageVersion("DESeq2")
```

### Important consideration

Do not repeatedly reinstall packages without checking the actual error message.

A missing system dependency cannot always be resolved by reinstalling the R package.

---

## 32. Problem: Workflow Stops Halfway

### Possible causes

- Missing input file.
- Software error.
- Incorrect configuration.
- Memory exhaustion.
- Storage exhaustion.
- Invalid output path.

### Investigation

Inspect the latest log:

```bash
tail -n 50 logs/workflow.log
```

Check the exit status:

```bash
echo $?
```

Check storage:

```bash
df -h
```

Check memory:

```bash
free -h
```

### Corrective actions

1. Locate the first failure in the log.
2. Identify the failed command.
3. Inspect its input files.
4. Check the environment and parameters.
5. Correct the underlying problem.
6. Rerun the failed stage.
7. Validate the regenerated output.

### Important consideration

Do not automatically restart the entire workflow if only one stage failed.

However, rerun downstream stages when their inputs have changed.

---

# PART XI — TROUBLESHOOTING DECISION TREES

## 33. General File Error Decision Tree

```text
File cannot be opened
        |
        v
Does the file exist?
        |
   +----+----+
   |         |
  No        Yes
   |         |
Check path   Check permissions
             |
             v
        Can the file be read?
             |
        +----+----+
        |         |
       No        Yes
        |         |
Check format     Check software
and integrity    compatibility
```

## 34. Low Mapping Decision Tree

```text
Low mapping percentage
        |
        v
Confirm organism
and genome assembly
        |
        v
Are reference files compatible?
        |
   +----+----+
   |         |
  No        Yes
   |         |
Use correct  Check raw read quality
reference           |
                    v
              Check trimming
                    |
                    v
              Check contamination
                    |
                    v
              Review aligner settings
                    |
                    v
              Reassess mapping statistics
```

## 35. No Differentially Expressed Genes Decision Tree

```text
No significant genes
        |
        v
Check sample labels
        |
        v
Check statistical contrast
        |
        v
Inspect sample relationships
        |
        v
Review sequencing depth
        |
        v
Investigate biological variability
        |
        v
Evaluate statistical power
        |
        v
Interpret the result
```

These decision trees provide an investigation order, not an automatic diagnosis.

---

# PART XII — DOCUMENTING TROUBLESHOOTING

## 36. Creating a Troubleshooting Log

A troubleshooting log records problems and their resolution.

### Recommended structure

| Field | Description |
|---|---|
| Date | Date of investigation |
| Workflow stage | Stage where the issue occurred |
| Problem | Description of the issue |
| Evidence | Error message or QC result |
| Possible cause | Suspected explanation |
| Action taken | Corrective step |
| Validation | How the result was checked |
| Status | Resolved, unresolved or under investigation |

### Example template

```text
Date:

Workflow stage:

Problem:

Observed error or unexpected result:

Input files:

Software and version:

Possible causes:

Investigation performed:

Corrective action:

Validation performed:

Final status:

Additional notes:
```

### Important principle

Clearly distinguish a confirmed cause from a possible cause.

If the reason for a problem remains uncertain, document it as unresolved rather than claiming a diagnosis.

---

## 37. Recording Workflow Changes

Whenever an analysis parameter changes, record the reason.

Example:

| Version | Change | Reason | Validation |
|---|---|---|---|
| 1 | Initial trimming settings | Initial analysis | FastQC reviewed |
| 2 | Revised adapter sequence | Protocol mismatch identified | Post-trimming QC reviewed |
| 3 | Updated minimum read length | Protocol-based adjustment | Retained reads checked |

The table is an illustrative documentation structure.

Do not use version labels to imply that a workflow was validated when it was not.

---

# PART XIII — INTEGRATED RNA-seq TROUBLESHOOTING WORKFLOW

## 38. End-to-End Investigation

Consider a hypothetical bulk RNA-seq workflow.

The alignment stage reports unexpectedly low mapping.

### Step 1: Validate raw files

```bash
gzip -t data/raw/sample_R1.fastq.gz

gzip -t data/raw/sample_R2.fastq.gz
```

### Step 2: Review sequencing QC

```bash
fastqc data/raw/*.fastq.gz --outdir results/fastqc/
```

### Step 3: Review the QC summary

```bash
multiqc results/fastqc/ -o results/multiqc/
```

### Step 4: Verify the reference genome

```bash
grep "^>" reference/genome.fa | head
```

Confirm that the reference matches the organism and assembly.

### Step 5: Verify alignment software

```bash
STAR --version
```

### Step 6: Review alignment logs

Inspect the aligner summary for:

- Input reads.
- Uniquely mapped reads.
- Multimapped reads.
- Unmapped reads.
- Unusual alignment patterns.

### Step 7: Check the alignment file

```bash
samtools quickcheck sample.bam

samtools flagstat sample.bam
```

### Step 8: Identify the cause

Use the available evidence to distinguish between:

- Incorrect reference.
- Poor read quality.
- Contamination.
- Incorrect library settings.
- Alignment configuration problems.

### Step 9: Correct the identified problem

Make a targeted correction rather than changing unrelated parameters.

### Step 10: Re-run and validate

Repeat the affected workflow stage and inspect the resulting statistics.

### Step 11: Document the decision

Record the problem, evidence, correction and validation.

This example describes a troubleshooting procedure. It does not represent actual experimental results.

---

# PART XIV — INTEGRATED BIOINFORMATICS PROBLEM-SOLVING HABITS

## 39. Good Troubleshooting Practices

### 1. Read the complete error message

Do not rely only on the last line of an error log.

### 2. Find the first failure

Later errors may be consequences of an earlier problem.

### 3. Check inputs before changing software

Incorrect paths and corrupted files are common causes of failures.

### 4. Verify software versions

Different software versions may have different commands and defaults.

### 5. Test with small datasets

A small test dataset can help identify syntax and configuration problems before running a large workflow.

### 6. Change one variable at a time

This makes it easier to identify which change affected the output.

### 7. Preserve original data

Never overwrite the only copy of raw sequencing files.

### 8. Keep logs

Logs make it easier to reconstruct what happened.

### 9. Validate corrected outputs

A command completing successfully is not sufficient validation.

### 10. Document unresolved problems

Not every problem can be fully resolved. Record limitations honestly.

---

# PART XV — PRACTICAL EXERCISES

## 40. Exercise 1: File Integrity Investigation

Given a compressed FASTQ file:

```text
sample_R1.fastq.gz
```

Perform:

1. Check whether the file exists.
2. Inspect its size.
3. Check gzip integrity.
4. Inspect the first FASTQ records.
5. Count records using an appropriate FASTQ-aware method.

Objective:

Understand the difference between file existence, file integrity and biological data quality.

## 41. Exercise 2: FastQC Investigation

Run FastQC on raw sequencing data.

Investigate:

1. Per-base quality.
2. Adapter content.
3. GC content.
4. Sequence duplication.
5. Overrepresented sequences.

Objective:

Interpret QC findings without assuming that every warning represents unusable data.

## 42. Exercise 3: Alignment Investigation

Given a BAM file:

```text
sample.bam
```

Perform:

```bash
samtools quickcheck sample.bam

samtools flagstat sample.bam

samtools stats sample.bam > sample_stats.txt
```

Objective:

Understand how to examine alignment-file integrity and mapping statistics.

## 43. Exercise 4: Count Matrix Investigation

Import a gene count matrix into R.

```r
counts <- read.delim(
  "gene_counts.tsv",
  row.names = 1,
  check.names = FALSE
)
```

Perform:

```r
dim(counts)

str(counts)

sum(is.na(counts))

sum(duplicated(rownames(counts)))
```

Objective:

Identify missing values, duplicate identifiers and possible data-format problems.

## 44. Exercise 5: Metadata Investigation

Import sample metadata.

```r
metadata <- read.delim(
  "sample_metadata.tsv",
  stringsAsFactors = FALSE
)
```

Check:

```r
anyDuplicated(metadata$Sample_ID)

colSums(is.na(metadata))

table(metadata$Condition)
```

Objective:

Understand how metadata errors can affect downstream analysis.

## 45. Exercise 6: Troubleshooting Documentation

Choose one problem encountered during a bioinformatics workflow.

Document:

- Problem.
- Evidence.
- Possible cause.
- Investigation.
- Corrective action.
- Validation.
- Final status.

Objective:

Develop a reproducible troubleshooting record.

---

# PART XVI — FINAL SUMMARY

## 46. Key Concepts

| Problem area | Main investigation |
|---|---|
| File errors | Paths, permissions and integrity |
| Sequencing QC | FastQC and MultiQC |
| Trimming | Adapter and quality settings |
| Paired-end data | Read pairing and synchronisation |
| Alignment | Reference compatibility and mapping statistics |
| Quantification | Count matrix structure |
| Differential expression | Metadata, design and statistical power |
| Single-cell analysis | Cell-level and sample-level QC |
| scATAC-seq | Fragment, TSS and FRiP metrics |
| DNA methylation | Conversion and coverage |
| Software | Versions and environments |
| Workflow execution | Logs and resource availability |
| Reproducibility | Scripts, parameters and documentation |

## 47. Final Takeaways

Effective bioinformatics troubleshooting requires a structured, evidence-based approach.

The most important practices are:

1. Identify the exact problem.
2. Locate the stage where it originated.
3. Examine input files and logs.
4. Check software and reference compatibility.
5. Investigate possible causes systematically.
6. Make targeted corrections.
7. Validate the resulting outputs.
8. Preserve original data.
9. Document decisions.
10. Avoid unsupported biological conclusions.

**The objective of troubleshooting is not simply to make a command run. It is to understand why the problem occurred and ensure that the corrected analysis remains technically and scientifically reliable.**

---

## 48. Further Documentation

### Linux and computational resources

- GNU Coreutils:
  https://www.gnu.org/software/coreutils/manual/

- Ubuntu documentation:
  https://help.ubuntu.com/

### Sequencing quality control

- FastQC:
  https://www.bioinformatics.babraham.ac.uk/projects/fastqc/

- MultiQC:
  https://multiqc.info/

- Cutadapt:
  https://cutadapt.readthedocs.io/

### Alignment and file formats

- SAMtools:
  https://www.htslib.org/

- SAM/BAM specifications:
  https://samtools.github.io/hts-specs/

- STAR:
  https://github.com/alexdobin/STAR

### RNA-seq

- DESeq2:
  https://bioconductor.org/packages/DESeq2/

- tximport:
  https://bioconductor.org/packages/tximport/

- RSeQC:
  https://rseqc.sourceforge.net/

### Single-cell analysis

- Seurat:
  https://satijalab.org/seurat/

- Signac:
  https://stuartlab.org/signac/

### DNA methylation

- Bismark:
  https://www.bioinformatics.babraham.ac.uk/projects/bismark/

### Reproducibility

- Git:
  https://git-scm.com/doc

- Conda:
  https://docs.conda.io/

- renv:
  https://rstudio.github.io/renv/
