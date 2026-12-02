
# Chapter 05: Bisulfite Sequencing Data Processing, Read Trimming and Alignment

## 1. Introduction

Bisulfite sequencing data require specialised processing because bisulfite conversion changes the sequence of unmethylated cytosines.

Most unmethylated cytosines are converted into uracil during treatment. During PCR amplification and sequencing, these positions are generally read as thymine.

Methylated cytosines are largely retained as cytosines under standard bisulfite treatment conditions.

This creates a sequence composition difference between the original reference genome and the bisulfite-treated reads.

Therefore, standard DNA alignment workflows cannot simply be applied without accounting for these changes.

This chapter explains how to process bisulfite sequencing data using a typical short-read workflow.

We will cover:

1. Raw FASTQ input files.
2. Initial quality control.
3. Adapter and quality trimming.
4. Reference genome preparation.
5. Bisulfite-aware alignment using Bismark.
6. Alignment output inspection.
7. Alignment quality control.
8. Duplicate removal considerations.
9. Paired-end and single-end workflows.
10. Reproducibility and troubleshooting.

---

## 2. Overview of the Processing Workflow

A typical short-read bisulfite sequencing workflow follows these steps:

```text
Raw FASTQ files
       |
       v
Initial quality control
       |
       v
Adapter and quality trimming
       |
       v
Trimmed FASTQ files
       |
       v
Reference genome preparation
       |
       v
Bisulfite-aware alignment
       |
       v
SAM/BAM alignment files
       |
       v
BAM sorting and indexing
       |
       v
Alignment quality control
       |
       v
Duplicate handling
       |
       v
Methylation extraction
```

The exact order of some steps depends on the library preparation protocol and software configuration.

For example, duplicate handling and alignment reporting should be consistent with the chosen library type.

---

## 3. Required Software

The example workflow uses the following tools:

| Tool | Purpose |
|---|---|
| FastQC | Raw and trimmed read quality control |
| Trim Galore | Adapter and quality trimming |
| Cutadapt | Read trimming engine used by Trim Galore |
| Bismark | Bisulfite-aware read alignment |
| Bowtie 2 | Alignment engine used by Bismark in this workflow |
| SAMtools | BAM sorting, indexing and inspection |
| MultiQC | Summary of quality-control reports |

Documentation:

- FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
- Trim Galore: https://www.bioinformatics.babraham.ac.uk/projects/trim_galore/
- Cutadapt: https://cutadapt.readthedocs.io/
- Bismark: https://www.bioinformatics.babraham.ac.uk/projects/bismark/
- Bowtie 2: https://bowtie-bio.sourceforge.net/bowtie2/index.shtml
- SAMtools: https://www.htslib.org/
- MultiQC: https://multiqc.info/

### Important

Use compatible software versions and check the documentation for the installed version.

The commands in this chapter illustrate a standard short-read workflow. Library-specific settings must be selected according to the actual experimental protocol.

---

## 4. Set Up the Project Directory

A structured directory helps separate raw data, reference files, quality-control reports and alignment outputs.

### 4.1 Create the directory structure

```bash
mkdir -p ~/Methylation_Analysis/{
raw_data,
trimmed_data,
reference,
qc/raw,
qc/trimmed,
alignment,
logs,
results
}
```

### 4.2 Navigate to the project

```bash
cd ~/Methylation_Analysis
```

### 4.3 Inspect the directory structure

```bash
find . -maxdepth 2 -type d
```

Expected directory names include:

```text
raw_data/
trimmed_data/
reference/
qc/
qc/raw/
qc/trimmed/
alignment/
logs/
results/
```

### 4.4 Recommended input file organisation

For paired-end sequencing:

```text
raw_data/
├── Sample_01_R1.fastq.gz
├── Sample_01_R2.fastq.gz
├── Sample_02_R1.fastq.gz
└── Sample_02_R2.fastq.gz
```

For single-end sequencing:

```text
raw_data/
├── Sample_01.fastq.gz
└── Sample_02.fastq.gz
```

Keep raw sequencing files unchanged.

Do not overwrite original FASTQ files during trimming.

---

## 5. Verify the Input FASTQ Files

Before processing, check that the input files exist and are readable.

### 5.1 List the files

```bash
ls -lh raw_data/
```

### 5.2 Test gzip integrity

```bash
gzip -t raw_data/Sample_01_R1.fastq.gz
```

Repeat for each FASTQ file.

A successful integrity test normally produces no output.

### 5.3 Inspect the first sequencing records

```bash
zcat raw_data/Sample_01_R1.fastq.gz | head -n 8
```

This displays two FASTQ records.

### 5.4 Count reads

```bash
zcat raw_data/Sample_01_R1.fastq.gz | wc -l
```

Divide the line count by four to obtain the number of FASTQ records.

```bash
zcat raw_data/Sample_01_R1.fastq.gz |
awk '{print $1/4}'
```

This reads the entire compressed file, so it may take time for large sequencing datasets.

### 5.5 Check paired-end file consistency

For paired-end data, R1 and R2 should contain matching numbers of reads before processing.

```bash
for file in raw_data/Sample_01_R*.fastq.gz
do
    echo "$file"
    zcat "$file" | awk 'END {print "Reads:", NR/4}'
done
```

Matching read counts are necessary but do not prove that every read pair is correctly synchronised.

---

## 6. Initial Quality Control with FastQC

FastQC examines raw sequencing reads and identifies potential quality issues.

### 6.1 Check FastQC installation

```bash
fastqc --version
```

### 6.2 Run FastQC on raw reads

```bash
fastqc \
  raw_data/Sample_01_R1.fastq.gz \
  raw_data/Sample_01_R2.fastq.gz \
  --outdir qc/raw/
```

For multiple samples:

```bash
fastqc raw_data/*.fastq.gz \
  --outdir qc/raw/
```

### 6.3 Common FastQC output files

```text
Sample_01_R1_fastqc.html
Sample_01_R1_fastqc.zip
```

The HTML report can be opened in a browser.

### 6.4 Important FastQC modules

| Module | What it examines |
|---|---|
| Basic Statistics | Number of reads, sequence length and other summary information |
| Per Base Sequence Quality | Quality scores across read positions |
| Per Sequence Quality Scores | Distribution of average read quality |
| Per Base Sequence Content | Base composition at each position |
| Per Sequence GC Content | GC content distribution |
| Per Base N Content | Frequency of undetermined bases |
| Sequence Length Distribution | Read length distribution |
| Adapter Content | Evidence of adapter contamination |
| Overrepresented Sequences | Frequently observed sequences |

### 6.5 Important consideration for bisulfite sequencing

Bisulfite conversion changes the nucleotide composition of reads.

Unmethylated cytosines are converted to thymine, which can produce unusual base composition and GC content patterns.

Therefore, some FastQC warnings may reflect the chemistry of bisulfite sequencing rather than poor sequencing quality.

Interpret FastQC results using the library preparation protocol and the expected characteristics of the data.

Do not automatically reject a sample because one module is flagged.

---

## 7. Adapter and Quality Trimming

Trimming removes unwanted sequencing bases and adapter contamination.

Trim Galore is a commonly used wrapper that combines Cutadapt with optional FastQC reporting.

### 7.1 Why is trimming required?

Sequencing reads may contain:

- Adapter sequences.
- Low-quality bases.
- Poor-quality terminal regions.
- Bases remaining after insert sequencing.
- Very short fragments after trimming.

These can interfere with alignment.

### 7.2 Check Trim Galore installation

```bash
trim_galore --version
```

Check Cutadapt:

```bash
cutadapt --version
```

### 7.3 Paired-end trimming

Example:

```bash
trim_galore \
  --paired \
  --quality 20 \
  --length 20 \
  --output_dir trimmed_data/ \
  raw_data/Sample_01_R1.fastq.gz \
  raw_data/Sample_01_R2.fastq.gz
```

Explanation:

| Option | Purpose |
|---|---|
| `--paired` | Processes paired-end reads together |
| `--quality 20` | Trims bases according to the selected quality threshold |
| `--length 20` | Discards reads shorter than 20 bases after trimming |
| `--output_dir` | Specifies the output directory |

The quality and minimum-length values are illustrative settings, not universal recommendations.

Choose them based on the library protocol, sequencing quality and expected insert size.

### 7.4 Single-end trimming

```bash
trim_galore \
  --quality 20 \
  --length 20 \
  --output_dir trimmed_data/ \
  raw_data/Sample_01.fastq.gz
```

### 7.5 Important paired-end consideration

For paired-end sequencing, trimming can remove reads or read pairs depending on the remaining lengths and selected settings.

Use the paired output files produced by Trim Galore for paired-end alignment.

Do not independently select unrelated R1 and R2 output files.

### 7.6 Inspect trimmed files

```bash
ls -lh trimmed_data/
```

### 7.7 Compare read counts

Compare the original and trimmed read counts.

```bash
for file in trimmed_data/*.fq.gz
do
    echo "$file"
    zcat "$file" | awk 'END {print "Reads:", NR/4}'
done
```

The number of reads may decrease because of filtering and minimum-length requirements.

---

## 8. Quality Control After Trimming

Trimming should be followed by another quality-control assessment.

### 8.1 Run FastQC on trimmed reads

```bash
fastqc trimmed_data/*.fq.gz \
  --outdir qc/trimmed/
```

If the output files use `.fastq.gz` rather than `.fq.gz`, adjust the command accordingly.

### 8.2 Compare before and after trimming

Examine:

- Adapter content.
- Per-base quality.
- Sequence length distribution.
- Number of retained reads.
- Overrepresented sequences.

### 8.3 Important interpretation

A successful trimming process does not mean every QC module must become green.

Some sequence-composition warnings can remain because of bisulfite conversion.

The aim is to remove technical problems without unnecessarily discarding useful sequencing information.

---

## 9. Reference Genome Preparation

Bismark requires a reference genome prepared for bisulfite-aware alignment.

The reference must match the organism and genome assembly used in the experiment.

### 9.1 Download a reference genome

Reference genomes are available from resources such as:

- Ensembl.
- NCBI.
- UCSC Genome Browser.

For example, a human reference genome can be obtained from Ensembl.

https://www.ensembl.org/

### 9.2 Organise the reference directory

Example:

```text
reference/
└── human_reference/
    ├── Homo_sapiens.GRCh38.dna.primary_assembly.fa
    └── Bisulfite_Genome/
```

The filename is illustrative. Use the exact file downloaded for your selected assembly.

### 9.3 Verify the reference file

```bash
ls -lh reference/human_reference/
```

Check the FASTA header:

```bash
grep "^>" \
  reference/human_reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa \
  | head
```

### 9.4 Important reference considerations

Before alignment, confirm:

- Organism.
- Genome assembly.
- Reference source.
- Whether alternate contigs are included.
- Chromosome naming convention.
- Compatibility with downstream annotations.

Use the same reference assembly for alignment and downstream annotation unless a documented coordinate conversion is performed.

---

## 10. Prepare the Bismark Reference Genome

Bismark requires a bisulfite-converted reference index.

### 10.1 Check Bismark installation

```bash
bismark --version
```

Check the genome preparation tool:

```bash
bismark_genome_preparation --help
```

### 10.2 Prepare the genome

```bash
bismark_genome_preparation \
  --bowtie2 \
  reference/human_reference/
```

This prepares the bisulfite genome representation and Bowtie 2 indexes.

### 10.3 Important details

- The reference directory must contain the FASTA reference.
- Bismark creates additional files and directories.
- Genome preparation can require substantial storage and processing time.
- Use the same prepared reference for all samples in the experiment.

Do not repeatedly prepare the same reference for every sample.

---

## 11. Bisulfite-Aware Alignment Using Bismark

Bismark aligns bisulfite-treated sequencing reads to the prepared reference genome.

It uses Bowtie 2 as the alignment engine in this workflow.

### 11.1 Why is specialised alignment required?

After bisulfite conversion, the read sequence no longer matches the original reference sequence at all unmethylated cytosine positions.

Bismark accounts for the conversion-related sequence changes during alignment.

### 11.2 Paired-end alignment

Example:

```bash
bismark \
  --genome reference/human_reference/ \
  -1 trimmed_data/Sample_01_R1_val_1.fq.gz \
  -2 trimmed_data/Sample_01_R2_val_2.fq.gz \
  --output_dir alignment/
```

The exact trimmed filenames depend on the Trim Galore output.

Always check the output directory before copying filenames into the alignment command.

### 11.3 Single-end alignment

```bash
bismark \
  --genome reference/human_reference/ \
  trimmed_data/Sample_01_trimmed.fq.gz \
  --output_dir alignment/
```

### 11.4 Important alignment options

Bismark supports additional options for:

- Alignment sensitivity.
- Read orientation.
- Non-directional libraries.
- Parallel processing.
- Output handling.
- Library-specific settings.

Do not add non-directional or other library-specific options unless the experimental protocol requires them.

### 11.5 Run one sample at a time initially

For a new dataset, test the workflow with one sample.

Check:

1. Whether the input files are correct.
2. Whether alignment completes.
3. Whether the output files are generated.
4. Whether the alignment report is plausible.
5. Whether the reference genome is compatible.

Once the workflow is validated, process the remaining samples.

---

## 12. Bismark Alignment Outputs

Bismark generates alignment files and reports.

Example output names may include:

```text
Sample_01_R1_val_1_bismark_bt2_pe.bam
Sample_01_R1_val_1_bismark_bt2_PE_report.txt
```

Actual names depend on input files and Bismark version.

### 12.1 BAM file

Contains aligned sequencing reads.

It is used for:

- Alignment inspection.
- Sorting.
- Indexing.
- Methylation extraction.
- Further quality assessment.

### 12.2 Alignment report

The report provides information such as:

- Number of reads processed.
- Number of aligned reads.
- Alignment efficiency.
- Unaligned reads.
- Alignment information for different bisulfite read categories.

### 12.3 Why inspect the report?

A poor alignment rate may indicate:

- Incorrect reference genome.
- Contamination.
- Poor sequencing quality.
- Incorrect library configuration.
- Inappropriate read trimming.
- Incorrect assumptions about library orientation.

Do not interpret alignment efficiency in isolation.

---

## 13. Sort and Index BAM Files

Sorting organises alignments by genomic coordinate.

Indexing allows software to retrieve alignments from selected genomic regions.

### 13.1 Sort the BAM file

```bash
samtools sort \
  -o alignment/Sample_01.sorted.bam \
  alignment/Sample_01_R1_val_1_bismark_bt2_pe.bam
```

Adjust the input filename to match the actual Bismark output.

### 13.2 Index the sorted BAM file

```bash
samtools index alignment/Sample_01.sorted.bam
```

This normally creates:

```text
Sample_01.sorted.bam
Sample_01.sorted.bam.bai
```

### 13.3 Check the BAM file

```bash
samtools quickcheck -v \
  alignment/Sample_01.sorted.bam
```

### 13.4 Inspect the BAM header

```bash
samtools view -H \
  alignment/Sample_01.sorted.bam
```

### 13.5 Count alignment records

```bash
samtools view -c \
  alignment/Sample_01.sorted.bam
```

This counts alignment records, not necessarily unique DNA fragments.

---

## 14. Alignment Quality Control

Alignment QC evaluates how successfully sequencing reads were mapped.

### 14.1 Common metrics

| Metric | Interpretation |
|---|---|
| Total reads | Number of reads processed |
| Aligned reads | Reads mapped to the reference |
| Alignment rate | Proportion of reads aligned |
| Unmapped reads | Reads that did not align |
| Duplicate rate | Proportion of duplicated reads or fragments |
| Mapping quality | Confidence associated with mapping |
| Coverage | Number of reads supporting genomic positions |

### 14.2 Alignment rate

A simplified alignment rate calculation is:

\[
\text{Alignment rate}
=
\frac{\text{Aligned reads}}
{\text{Total reads}}
\times100
\]

For example:

```text
Total reads:   10,000,000
Aligned reads: 8,000,000
```

\[
\frac{8,000,000}{10,000,000}\times100=80\%
\]

This is an illustrative calculation.

### 14.3 Alignment rate is not methylation accuracy

A high alignment rate does not prove that:

- Bisulfite conversion was complete.
- Methylation calls are accurate.
- Duplicate handling was appropriate.
- Coverage is sufficient at every CpG site.

Use multiple QC metrics.

---

## 15. SAMtools Alignment Statistics

SAMtools provides several commands for examining BAM files.

### 15.1 Basic alignment statistics

```bash
samtools flagstat \
  alignment/Sample_01.sorted.bam
```

This produces a summary of alignment flags and read-pair statistics.

### 15.2 Detailed statistics

```bash
samtools stats \
  alignment/Sample_01.sorted.bam \
  > qc/Sample_01.samtools_stats.txt
```

### 15.3 Mapping quality summary

```bash
samtools view \
  -F 4 \
  alignment/Sample_01.sorted.bam |
awk '{print $5}' |
sort -n |
uniq -c
```

This displays the distribution of mapping quality values among records not flagged as unmapped.

It is a basic inspection rather than a complete mapping-quality report.

### 15.4 Inspect mapped reads

```bash
samtools view \
  -F 4 \
  alignment/Sample_01.sorted.bam |
head
```

The `-F 4` option excludes records carrying the unmapped flag.

---

## 16. Duplicate Handling

PCR amplification can generate multiple sequencing reads from the same original DNA fragment.

These reads are called PCR duplicates.

Duplicate handling is important because repeated amplification of the same fragment does not provide the same independent evidence as additional original DNA molecules.

### 16.1 Why can duplicates be problematic?

High duplicate levels may:

- Inflate apparent sequencing depth.
- Reduce the number of independent DNA fragments.
- Bias methylation estimates.
- Reduce effective coverage.

### 16.2 Bismark duplicate removal

Bismark provides a duplicate removal tool.

Example:

```bash
deduplicate_bismark \
  --paired \
  alignment/Sample_01.sorted.bam
```

For single-end data:

```bash
deduplicate_bismark \
  alignment/Sample_01.sorted.bam
```

Check the installed version's documentation for supported options and output naming.

### 16.3 Important experimental consideration

Duplicate removal must be appropriate for the library preparation method.

For example, libraries containing unique molecular identifiers (UMIs) may require UMI-aware duplicate handling.

Do not assume that coordinate-based duplicate removal is suitable for every library.

### 16.4 Optical duplicates and PCR duplicates

These are related but distinct concepts.

- PCR duplicates arise from amplification of the same original molecule.
- Optical duplicates arise from imaging or sequencing cluster identification errors.

The duplicate handling strategy should match the sequencing technology and library design.

---

## 17. MultiQC Summary

MultiQC can combine reports from several samples and tools.

### 17.1 Activate the MultiQC environment

If MultiQC was installed in the virtual environment from the previous chapter:

```bash
source ~/multiqc_env/bin/activate
```

### 17.2 Run MultiQC

```bash
multiqc \
  qc/ \
  alignment/ \
  --outdir results/multiqc/
```

### 17.3 Inspect the report

Expected output includes:

```text
results/multiqc/
├── multiqc_report.html
└── multiqc_data/
```

The exact contents depend on the input reports detected.

### 17.4 Why is this useful?

A combined report makes it easier to compare:

- Read quality.
- Trimming statistics.
- Alignment rates.
- Sample-to-sample variation.
- Other supported QC metrics.

MultiQC summarises available reports. It does not independently perform alignment or methylation calling.

---

## 18. Paired-End and Single-End Processing

The processing commands differ depending on the sequencing design.

| Feature | Single-end | Paired-end |
|---|---|---|
| FASTQ input | One file per sample | R1 and R2 files |
| Trimming | Single-end trimming | Paired trimming |
| Alignment | One read file | Two paired read files |
| Read relationships | No paired read information | Read pairs represent the same fragment |
| Duplicate handling | Library-specific | Library-specific |

Always confirm whether the experiment generated single-end or paired-end data before running the workflow.

---

## 19. Practical Workflow: Process One Sample

The following is a template for a paired-end dataset.

Replace the filenames and reference directory with the actual files available in the project.

### Step 1: Set project paths

```bash
PROJECT=~/Methylation_Analysis

R1=$PROJECT/raw_data/Sample_01_R1.fastq.gz
R2=$PROJECT/raw_data/Sample_01_R2.fastq.gz

REFERENCE=$PROJECT/reference/human_reference
```

### Step 2: Inspect the inputs

```bash
ls -lh "$R1" "$R2"
ls -lh "$REFERENCE"
```

### Step 3: Run raw FastQC

```bash
fastqc \
  "$R1" "$R2" \
  --outdir "$PROJECT/qc/raw/"
```

### Step 4: Trim the reads

```bash
trim_galore \
  --paired \
  --quality 20 \
  --length 20 \
  --output_dir "$PROJECT/trimmed_data/" \
  "$R1" "$R2"
```

### Step 5: Run FastQC on trimmed reads

Use the actual trimmed filenames generated by Trim Galore.

```bash
fastqc \
  "$PROJECT/trimmed_data/Sample_01_R1_val_1.fq.gz" \
  "$PROJECT/trimmed_data/Sample_01_R2_val_2.fq.gz" \
  --outdir "$PROJECT/qc/trimmed/"
```

### Step 6: Prepare the reference genome

Only perform this step once for the selected reference.

```bash
bismark_genome_preparation \
  --bowtie2 \
  "$REFERENCE"
```

### Step 7: Align the trimmed reads

```bash
bismark \
  --genome "$REFERENCE" \
  -1 "$PROJECT/trimmed_data/Sample_01_R1_val_1.fq.gz" \
  -2 "$PROJECT/trimmed_data/Sample_01_R2_val_2.fq.gz" \
  --output_dir "$PROJECT/alignment/"
```

### Step 8: Sort the BAM file

Use the actual Bismark BAM filename.

```bash
samtools sort \
  -o "$PROJECT/alignment/Sample_01.sorted.bam" \
  "$PROJECT/alignment/Sample_01_bismark_output.bam"
```

The example input filename must be replaced with the actual generated BAM filename.

### Step 9: Index the BAM file

```bash
samtools index \
  "$PROJECT/alignment/Sample_01.sorted.bam"
```

### Step 10: Generate alignment statistics

```bash
samtools flagstat \
  "$PROJECT/alignment/Sample_01.sorted.bam" \
  > "$PROJECT/qc/Sample_01.flagstat.txt"
```

### Step 11: Review the reports

Inspect:

- FastQC reports.
- Trim Galore reports.
- Bismark alignment report.
- SAMtools statistics.

Do not proceed to methylation extraction until the input files, alignment outputs and QC reports have been checked.

---

## 20. Common Errors and Troubleshooting

### Error 1: Command not found

Example:

```text
bismark: command not found
```

Possible causes:

- Bismark is not installed.
- The installation directory is not in PATH.
- The software environment is not activated.

Check:

```bash
which bismark
```

If the command is not found, check the installation and PATH configuration.

### Error 2: Reference genome not found

Possible causes:

- Incorrect directory path.
- Reference FASTA stored elsewhere.
- Typographical error.

Check:

```bash
ls -lh reference/human_reference/
```

### Error 3: Bowtie 2 index missing

Possible cause:

The Bismark reference preparation step was not completed successfully.

Check the reference directory and repeat genome preparation if required.

### Error 4: Paired-end file mismatch

Possible causes:

- Incorrect R1 or R2 filenames.
- Missing reads.
- Unsynchronised paired files.
- Incorrect trimming outputs.

Check both files and confirm that they represent matching pairs.

### Error 5: Low alignment efficiency

Possible causes:

- Incorrect reference assembly.
- Contamination.
- Poor read quality.
- Incorrect library orientation settings.
- Excessive trimming.
- Inappropriate alignment configuration.

Investigate the raw QC, trimming reports and library protocol before changing alignment parameters.

### Error 6: BAM indexing failure

Possible causes:

- BAM file is not coordinate-sorted.
- BAM file is incomplete.
- File is corrupted.

Try:

```bash
samtools quickcheck -v sample.bam
```

Then sort the BAM before indexing.

### Error 7: Excessive read loss after trimming

Possible causes:

- Strict quality thresholds.
- Adapter contamination.
- Incorrect minimum read length.
- Poor sequencing quality.

Review trimming reports and adjust parameters only when justified by the data and experimental protocol.

### Error 8: Unexpected FastQC GC content

Possible cause:

Bisulfite conversion changes the base composition of sequencing reads.

Interpret GC and sequence-content warnings in the context of bisulfite sequencing.

---

## 21. Best Practices

- Preserve original FASTQ files.
- Maintain a separate trimmed-data directory.
- Run FastQC before and after trimming.
- Use trimming settings appropriate for the library.
- Select the correct reference genome assembly.
- Prepare the Bismark reference only once per assembly.
- Use a bisulfite-aware aligner.
- Process one sample first to validate the workflow.
- Inspect alignment reports.
- Sort and index BAM files before regional inspection.
- Apply duplicate handling according to the library preparation method.
- Retain software versions and command logs.
- Avoid interpreting alignment rate as a complete measure of methylation quality.

---

## 22. Key Takeaways

1. Bisulfite sequencing requires specialised alignment because conversion changes DNA sequence composition.
2. FastQC is used to inspect raw and trimmed reads.
3. Trim Galore performs adapter and quality trimming.
4. Bismark performs bisulfite-aware alignment.
5. Reference genome preparation is required before Bismark alignment.
6. SAM and BAM files store alignment information.
7. SAMtools supports sorting, indexing and alignment inspection.
8. Duplicate handling depends on the library design.
9. Alignment efficiency is only one component of sequencing quality.
10. MultiQC helps compare QC results across samples.
11. The same reference assembly should be used consistently throughout the analysis.
12. Always validate the workflow with one sample before processing the complete dataset.

---

## 23. References and Documentation

1. Bismark: https://www.bioinformatics.babraham.ac.uk/projects/bismark/
2. Bismark GitHub: https://github.com/FelixKrueger/Bismark
3. Trim Galore: https://www.bioinformatics.babraham.ac.uk/projects/trim_galore/
4. Cutadapt: https://cutadapt.readthedocs.io/
5. FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
6. Bowtie 2: https://bowtie-bio.sourceforge.net/bowtie2/index.shtml
7. SAMtools: https://www.htslib.org/
8. MultiQC: https://multiqc.info/
9. Ensembl: https://www.ensembl.org/
10. Krueger F and Andrews SR. (2011). Bismark: a flexible aligner and methylation caller for Bisulfite-Seq applications. *Bioinformatics*.
