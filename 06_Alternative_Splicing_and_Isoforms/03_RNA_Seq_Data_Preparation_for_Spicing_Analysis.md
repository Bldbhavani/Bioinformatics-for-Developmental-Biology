
# 03. RNA-seq Data Preparation for Splicing Analysis

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Identify the input files required for alternative splicing analysis.
- Understand the importance of sample metadata and experimental design.
- Inspect paired-end FASTQ files.
- Perform raw read quality control using FastQC.
- Aggregate quality-control reports using MultiQC.
- Understand when and why adapter trimming is required.
- Perform paired-end trimming using Cutadapt.
- Understand the importance of reference genome and gene annotation compatibility.
- Prepare a reference genome index for STAR.
- Align RNA-seq reads using STAR.
- Understand splice-aware alignment and exon-exon junction detection.
- Generate and inspect BAM files.
- Prepare alignment files for downstream alternative splicing tools.
- Recognise common problems during RNA-seq data preparation.

---

## 2. Why does alternative splicing analysis require RNA-seq preparation?

Alternative splicing analysis depends on accurately identifying which regions of a gene are represented in RNA transcripts.

RNA-seq reads can provide evidence about:

- Exon inclusion and exclusion.
- Exon-exon junctions.
- Intron retention.
- Alternative splice-site usage.
- Transcript abundance.
- Transcript isoform composition.

However, raw sequencing reads cannot be directly used by most downstream alternative splicing tools.

They must first undergo quality control, appropriate preprocessing and alignment.

### General workflow

```text
RNA-seq FASTQ files
        |
        v
Sample and file verification
        |
        v
Raw quality control
        |
        v
Adapter and quality trimming
        |
        v
Post-trimming quality control
        |
        v
Reference genome and annotation preparation
        |
        v
Splice-aware alignment using STAR
        |
        v
Sorted BAM files
        |
        v
Alignment quality control
        |
        v
Downstream alternative splicing analysis
        |
        |----------------------|
        |          |           |
        v          v           v
      DEXSeq     rMATS    Transcript-level
                           quantification
                                |
                                v
                       IsoformSwitchAnalyzeR
```

The first part of this workflow prepares the sequencing data for downstream analysis.

The specific analysis tools use different input requirements, which will be covered in the following chapters.

---

## 3. Input data required

The main input for this workflow is RNA-seq sequencing data in FASTQ format.

Additional information is needed to correctly process the samples.

### 3.1 FASTQ files

FASTQ files contain sequencing reads and their associated quality scores.

For paired-end sequencing, each sample generally has two FASTQ files:

- R1: Read 1.
- R2: Read 2.

Example:

```text
Control_1_R1.fastq.gz
Control_1_R2.fastq.gz

Control_2_R1.fastq.gz
Control_2_R2.fastq.gz

Treated_1_R1.fastq.gz
Treated_1_R2.fastq.gz

Treated_2_R1.fastq.gz
Treated_2_R2.fastq.gz
```

The R1 and R2 files contain reads from opposite ends of the same sequencing fragments.

They must remain correctly paired throughout preprocessing.

### 3.2 Sample metadata

A sample sheet records information about each sample.

Example:

| Sample ID | Condition | Replicate | Read 1 | Read 2 |
|---|---|---|---|---|
| Control_1 | Control | 1 | Control_1_R1.fastq.gz | Control_1_R2.fastq.gz |
| Control_2 | Control | 2 | Control_2_R1.fastq.gz | Control_2_R2.fastq.gz |
| Treated_1 | Treated | 1 | Treated_1_R1.fastq.gz | Treated_1_R2.fastq.gz |
| Treated_2 | Treated | 2 | Treated_2_R1.fastq.gz | Treated_2_R2.fastq.gz |

A sample sheet helps prevent sample mix-ups and ensures that the correct files are used for each condition.

### 3.3 Reference genome

The reference genome provides the genomic sequence against which RNA-seq reads are aligned.

Examples include:

- GRCh38 for human.
- GRCm39 for mouse.

The genome assembly must match the annotation used in downstream analysis.

### 3.4 Gene annotation

Gene annotation describes the genomic locations and structures of genes and transcripts.

Common annotation formats include:

- GTF: Gene Transfer Format.
- GFF3: General Feature Format version 3.

A GTF file commonly contains information about:

- Gene identifiers.
- Transcript identifiers.
- Exon coordinates.
- Gene names.
- Chromosome or contig names.
- Strand information.

For alternative splicing analysis, annotation is especially important because it defines the known exon and transcript structures.

### 3.5 Main input summary

| Input | Purpose |
|---|---|
| FASTQ R1 | First read of paired-end sequencing |
| FASTQ R2 | Second read of paired-end sequencing |
| Sample sheet | Sample and condition information |
| Reference FASTA | Genome sequence |
| GTF annotation | Gene, exon and transcript structures |
| Adapter sequences | Used when adapter trimming is required |

---

## 4. Create a project directory

Organising files before beginning analysis makes the workflow easier to manage.

Open Ubuntu and move to your working directory.

```bash
cd ~
```

Create a project directory:

```bash
mkdir -p Alternative_Splicing_Analysis
```

Move into it:

```bash
cd Alternative_Splicing_Analysis
```

Create subdirectories:

```bash
mkdir -p data/raw_fastq
mkdir -p data/trimmed_fastq
mkdir -p reference
mkdir -p qc/fastqc_raw
mkdir -p qc/fastqc_trimmed
mkdir -p qc/multiqc
mkdir -p alignment
mkdir -p counts
mkdir -p results
mkdir -p logs
mkdir -p scripts
```

Check the directory structure:

```bash
tree -L 3
```

If `tree` is not installed:

```bash
sudo apt update
sudo apt install tree
```

### Suggested project structure

```text
Alternative_Splicing_Analysis/
|
|-- data/
|   |-- raw_fastq/
|   |-- trimmed_fastq/
|
|-- reference/
|
|-- qc/
|   |-- fastqc_raw/
|   |-- fastqc_trimmed/
|   |-- multiqc/
|
|-- alignment/
|
|-- counts/
|
|-- results/
|
|-- logs/
|
|-- scripts/
```

### Important

Keep raw FASTQ files unchanged.

All trimming and other preprocessing should produce new files in the appropriate output directory.

This allows you to return to the original sequencing data if necessary.

---

## 5. Verify FASTQ files

Before running quality control, check whether the sequencing files are present.

Move to the project directory:

```bash
cd ~/Alternative_Splicing_Analysis
```

List the raw FASTQ files:

```bash
ls -lh data/raw_fastq/
```

The `-h` option displays file sizes in a human-readable format.

### 5.1 Check compressed FASTQ files

FASTQ files are commonly compressed using gzip and have the extension `.fastq.gz` or `.fq.gz`.

Test a compressed file:

```bash
gzip -t data/raw_fastq/Control_1_R1.fastq.gz
```

If the command completes without reporting an error, the compressed file passed the integrity test.

Check another file:

```bash
gzip -t data/raw_fastq/Control_1_R2.fastq.gz
```

You can also test every compressed FASTQ file:

```bash
for file in data/raw_fastq/*.fastq.gz
do
    echo "Checking $file"
    gzip -t "$file"
done
```

This checks the integrity of each compressed file.

### 5.2 Check paired-end files

Confirm that every R1 file has a matching R2 file.

List R1 files:

```bash
ls data/raw_fastq/*R1*.fastq.gz
```

List R2 files:

```bash
ls data/raw_fastq/*R2*.fastq.gz
```

Do not assume that files are correctly paired just because their names look similar.

Check sample identifiers carefully.

### 5.3 Inspect FASTQ records

A FASTQ record contains four lines:

```text
@Read_identifier
ACGTACGTACGT
+
FFFFFFFFFFFF
```

The four lines represent:

1. Read identifier.
2. Nucleotide sequence.
3. Separator.
4. Base quality scores.

Inspect the first few records:

```bash
zcat data/raw_fastq/Control_1_R1.fastq.gz | head -n 12
```

This displays the first three FASTQ records.

Count the total number of lines:

```bash
zcat data/raw_fastq/Control_1_R1.fastq.gz | wc -l
```

FASTQ files should contain a number of lines divisible by four.

Calculate the number of reads:

```bash
zcat data/raw_fastq/Control_1_R1.fastq.gz | wc -l | awk '{print $1/4}'
```

For large FASTQ files, this decompresses and reads the entire file, so it may take some time.

---

## 6. Raw read quality control using FastQC

FastQC is used to examine the quality of sequencing reads.

It identifies potential problems that may affect downstream analysis.

### 6.1 Why is FastQC important?

Low-quality reads and sequencing artefacts can affect:

- Read alignment.
- Exon coverage.
- Junction detection.
- Transcript quantification.
- Alternative splicing event identification.

FastQC provides information about the quality and composition of sequencing reads.

### 6.2 Check FastQC installation

```bash
fastqc --version
```

If FastQC is installed correctly, the command displays its version.

### 6.3 Run FastQC on raw reads

Move into the project directory:

```bash
cd ~/Alternative_Splicing_Analysis
```

Run FastQC on all raw FASTQ files:

```bash
fastqc data/raw_fastq/*.fastq.gz \
-o qc/fastqc_raw \
-t 4
```

Explanation:

| Option | Meaning |
|---|---|
| `fastqc` | Runs the FastQC program |
| `data/raw_fastq/*.fastq.gz` | Input FASTQ files |
| `-o` | Output directory |
| `-t 4` | Uses four processing threads |

### 6.4 Expected output files

FastQC generally creates two output files for each FASTQ input:

```text
Control_1_R1_fastqc.html
Control_1_R1_fastqc.zip
```

The HTML file contains the visual report.

The ZIP file contains the underlying report data.

### 6.5 Important FastQC modules

| Module | What it examines |
|---|---|
| Basic Statistics | Total reads, sequence length and GC content |
| Per Base Sequence Quality | Quality score distribution across read positions |
| Per Sequence Quality Scores | Overall quality distribution per read |
| Per Base Sequence Content | A, T, G and C proportions across positions |
| Per Sequence GC Content | GC distribution across reads |
| Per Base N Content | Frequency of undetermined bases |
| Sequence Length Distribution | Read length distribution |
| Sequence Duplication Levels | Repeated sequences |
| Overrepresented Sequences | Highly frequent sequences |
| Adapter Content | Evidence of sequencing adapters |

### 6.6 Interpreting FastQC results

FastQC uses three main status categories:

- PASS: The metric is within the expected range.
- WARN: The metric may indicate a potential issue.
- FAIL: The metric shows a stronger deviation from the expected range.

A warning or failure does not automatically mean that the sequencing data must be discarded.

Interpret each result in the context of the library preparation method and experiment.

### Per-base sequence quality

This module displays the distribution of base quality scores across read positions.

Phred quality scores are commonly used:

| Phred score | Approximate base-call accuracy |
|---|---:|
| Q20 | 99% |
| Q30 | 99.9% |
| Q40 | 99.99% |

Higher scores indicate greater confidence in base calls.

A decrease in quality towards the end of reads is a common sequencing pattern.

### Adapter content

Adapter sequences may appear when sequencing reads extend beyond the biological insert.

If adapter contamination is present, trimming may be required.

### Sequence duplication

High duplication can result from:

- PCR amplification.
- Highly expressed transcripts.
- Limited library complexity.
- Biological abundance differences.

High duplication alone does not establish that the data are poor quality.

### Important for splicing analysis

Do not trim reads simply because a FastQC module shows a warning.

Unnecessary trimming may remove useful sequence information, including bases that support exon-exon junction alignment.

---

## 7. Aggregate quality-control reports using MultiQC

When several samples are analysed, opening individual FastQC reports can become inconvenient.

MultiQC combines reports from multiple samples into a single summary.

### 7.1 Check installation

```bash
multiqc --version
```

If MultiQC is unavailable, it can be installed in a suitable Python environment:

```bash
python3 -m pip install multiqc
```

For reproducible projects, use an isolated environment or a package manager such as Conda rather than installing packages into a system-managed Python environment.

### 7.2 Run MultiQC on raw FastQC reports

```bash
multiqc qc/fastqc_raw \
-o qc/multiqc/raw_report
```

### 7.3 Expected output

MultiQC generally generates:

```text
multiqc_report.html
multiqc_data/
```

The HTML report provides a combined overview of quality-control results.

### Why use MultiQC?

It helps identify:

- Samples with unusually low read quality.
- Differences in read numbers.
- Adapter contamination across samples.
- Differences in GC content.
- Outlier samples.
- Potential sample-specific problems.

Comparing samples is important because quality differences between conditions can introduce technical biases.

---

## 8. Adapter and quality trimming using Cutadapt

Cutadapt removes adapter sequences and can trim low-quality bases from sequencing reads.

Trimming is performed when the sequencing data and quality-control results indicate that it is necessary.

### 8.1 Why is adapter trimming required?

During library preparation, adapter sequences are added to DNA fragments before sequencing.

If the biological insert is shorter than the sequencing read length, the sequencing instrument may read into the adapter sequence.

These adapter bases are not part of the original biological insert.

They may interfere with alignment if left untrimmed.

### 8.2 Why trim low-quality bases?

Low-quality bases have a higher probability of incorrect base calls.

Trimming may improve the quality of the remaining reads.

However, aggressive trimming can shorten reads and reduce the amount of usable alignment information.

### 8.3 Check Cutadapt installation

```bash
cutadapt --version
```

If it is not installed, install it in an appropriate Python environment:

```bash
python3 -m pip install cutadapt
```

### 8.4 Identify the correct adapter sequences

Before trimming, identify the adapter sequences used during library preparation.

Do not assume that every RNA-seq library uses the same adapter sequence.

The adapter information should come from:

- Library preparation documentation.
- Sequencing facility documentation.
- The experiment's protocol.

The example below uses variables for the adapter sequences.

Replace them with the correct sequences for the library.

### 8.5 Paired-end trimming

For paired-end reads, Cutadapt uses separate adapter options for R1 and R2.

Example:

```bash
R1="data/raw_fastq/Control_1_R1.fastq.gz"
R2="data/raw_fastq/Control_1_R2.fastq.gz"

OUT_R1="data/trimmed_fastq/Control_1_R1_trimmed.fastq.gz"
OUT_R2="data/trimmed_fastq/Control_1_R2_trimmed.fastq.gz"

ADAPTER_R1="ADAPTER_SEQUENCE_FOR_R1"
ADAPTER_R2="ADAPTER_SEQUENCE_FOR_R2"

cutadapt \
-a "$ADAPTER_R1" \
-A "$ADAPTER_R2" \
-q 20 \
-m 20 \
-o "$OUT_R1" \
-p "$OUT_R2" \
"$R1" "$R2" \
> logs/Control_1_cutadapt.log
```

Replace the adapter variables with the actual sequences.

The values shown for quality trimming and minimum read length are illustrative. They should be selected according to the sequencing protocol and quality-control findings.

### Explanation of important options

| Option | Meaning |
|---|---|
| `-a` | Adapter sequence for R1 |
| `-A` | Adapter sequence for R2 |
| `-q 20` | Quality trimming threshold |
| `-m 20` | Minimum retained read length |
| `-o` | Output file for R1 |
| `-p` | Output file for R2 |

Cutadapt maintains paired-end relationships and can discard or retain reads according to its paired-end filtering options.

### 8.6 Check trimmed files

```bash
ls -lh data/trimmed_fastq/
```

Test the compressed output:

```bash
gzip -t data/trimmed_fastq/Control_1_R1_trimmed.fastq.gz
gzip -t data/trimmed_fastq/Control_1_R2_trimmed.fastq.gz
```

### 8.7 Inspect the trimming log

```bash
cat logs/Control_1_cutadapt.log
```

The log provides information about:

- Input read numbers.
- Adapter trimming.
- Reads modified.
- Reads discarded.
- Output read numbers.
- Retained read lengths.

Record the trimming parameters because they are part of the analysis workflow.

---

## 9. Run post-trimming quality control

After trimming, FastQC should be run again.

This checks whether preprocessing improved the relevant quality metrics.

```bash
fastqc data/trimmed_fastq/*.fastq.gz \
-o qc/fastqc_trimmed \
-t 4
```

Generate a combined report:

```bash
multiqc qc/fastqc_trimmed \
-o qc/multiqc/trimmed_report
```

### Compare raw and trimmed reports

| Metric | Raw data | Trimmed data |
|---|---|---|
| Adapter content | May be present | Should decrease if trimming was effective |
| Per-base quality | May decline towards read ends | May improve after quality trimming |
| Read length | Original length | May become shorter |
| Read count | Original count | May decrease if reads are discarded |
| Sequence quality | Initial quality | Quality after preprocessing |

### Important interpretation

A successful trimming workflow does not necessarily produce PASS for every FastQC module.

The goal is to address relevant technical problems without unnecessarily removing useful biological sequence information.

Retain both raw and trimmed quality-control reports.

---

## 10. Reference genome and annotation preparation

After preprocessing, reads must be aligned to a reference genome.

Alternative splicing analysis requires accurate alignment across exon-exon junctions.

This makes the choice of aligner important.

### 10.1 Reference genome

A reference genome is a representative genomic sequence used to map sequencing reads.

Common human genome assemblies include:

- GRCh37/hg19.
- GRCh38/hg38.

For mouse, a commonly used assembly is GRCm39.

The reference assembly must be selected consistently across the analysis.

### 10.2 Gene annotation

The GTF annotation file contains information about gene and transcript structures.

Example:

```text
chr1    HAVANA    exon    1000    1200    .    +    .    gene_id "GENE1"; transcript_id "TRANSCRIPT1";
chr1    HAVANA    exon    1500    1700    .    +    .    gene_id "GENE1"; transcript_id "TRANSCRIPT1";
```

This simplified example describes two exons belonging to the same transcript.

The actual annotation file contains many more records and attributes.

### 10.3 Annotation sources

Common annotation resources include:

- GENCODE.
- Ensembl.
- RefSeq.

Use an annotation release compatible with the selected genome assembly.

### 10.4 Why is annotation compatibility important?

Suppose the reference genome is GRCh38 but the annotation contains coordinates from GRCh37.

The genomic coordinates may not correspond correctly.

This can affect:

- Exon identification.
- Transcript structure.
- Junction interpretation.
- Exon counting.
- Differential splicing results.

Always record:

- Genome assembly.
- Annotation source.
- Annotation release.
- Download date.
- File checksums where possible.

---

## 11. Why use STAR for RNA-seq alignment?

STAR is a splice-aware RNA-seq aligner.

Unlike a conventional DNA aligner, STAR is designed to align reads that span exon-exon junctions.

This is important because mature RNA does not contain introns that were removed during splicing.

### 11.1 What is splice-aware alignment?

Consider a gene with two exons separated by an intron.

In genomic DNA:

```text
Exon 1 -------- Intron -------- Exon 2
```

After RNA splicing:

```text
Exon 1 ------------------------ Exon 2
```

A sequencing read from the mature RNA may span the junction between Exon 1 and Exon 2.

When aligned to the genome, part of the read maps to Exon 1 and another part maps to Exon 2.

A splice-aware aligner can identify this alignment across the intervening intron.

### 11.2 STAR alignment output

STAR can produce:

- Aligned reads in SAM or BAM format.
- Alignment summary statistics.
- Splice-junction information.
- Other alignment-related output files.

The BAM file is commonly used for downstream analysis.

### 11.3 Why are junctions important?

Junction-spanning reads provide evidence of how exons are connected.

For example:

```text
Junction A:
Exon 1 -------- Exon 2

Junction B:
Exon 1 ---------------- Exon 3
```

The relative support for these junctions can help identify alternative splicing events.

---

## 12. Prepare a STAR reference genome index

STAR requires a genome index before alignment.

The index is generated from:

- Reference genome FASTA.
- Gene annotation GTF.

### 12.1 Check STAR installation

```bash
STAR --version
```

If STAR is unavailable, install it through a suitable package manager or the official STAR distribution.

### 12.2 Define reference paths

Example:

```bash
GENOME_FASTA="reference/GRCh38.primary_assembly.genome.fa"
ANNOTATION_GTF="reference/gencode.annotation.gtf"

STAR_INDEX="reference/STAR_index"
```

The file names are illustrative. Replace them with the actual downloaded files.

### 12.3 Check input files

```bash
ls -lh "$GENOME_FASTA"
ls -lh "$ANNOTATION_GTF"
```

### 12.4 Generate the STAR genome index

```bash
mkdir -p "$STAR_INDEX"

STAR \
--runMode genomeGenerate \
--runThreadN 8 \
--genomeDir "$STAR_INDEX" \
--genomeFastaFiles "$GENOME_FASTA" \
--sjdbGTFfile "$ANNOTATION_GTF" \
--sjdbOverhang 99
```

### Explanation of important options

| Option | Meaning |
|---|---|
| `--runMode genomeGenerate` | Generates the genome index |
| `--runThreadN` | Number of processing threads |
| `--genomeDir` | Output directory for the index |
| `--genomeFastaFiles` | Reference genome FASTA |
| `--sjdbGTFfile` | Gene annotation GTF |
| `--sjdbOverhang` | Read-length-related splice-junction parameter |

For a read length of 100 bases, an overhang of 99 is commonly used.

In general, `sjdbOverhang` is based on the maximum read length minus one.

For variable read lengths, select a suitable value based on the sequencing data and STAR documentation.

### Important

The genome index can require substantial memory and disk space.

Check available resources before generating a large index.

You normally generate the index once for a particular reference genome, annotation and configuration, then reuse it for compatible samples.

---

## 13. Align paired-end RNA-seq reads using STAR

Once the genome index is ready, align the trimmed reads.

### 13.1 Define input and output paths

Example:

```bash
R1="data/trimmed_fastq/Control_1_R1_trimmed.fastq.gz"
R2="data/trimmed_fastq/Control_1_R2_trimmed.fastq.gz"

STAR_INDEX="reference/STAR_index"

OUTDIR="alignment/Control_1"

mkdir -p "$OUTDIR"
```

### 13.2 Run STAR alignment

```bash
STAR \
--runThreadN 8 \
--genomeDir "$STAR_INDEX" \
--readFilesIn "$R1" "$R2" \
--readFilesCommand zcat \
--outFileNamePrefix "$OUTDIR/Control_1_" \
--outSAMtype BAM SortedByCoordinate
```

### Explanation of important options

| Option | Meaning |
|---|---|
| `--runThreadN 8` | Uses eight processing threads |
| `--genomeDir` | STAR genome index directory |
| `--readFilesIn` | Paired-end R1 and R2 files |
| `--readFilesCommand zcat` | Decompresses gzip-compressed input reads |
| `--outFileNamePrefix` | Prefix for output files |
| `--outSAMtype BAM SortedByCoordinate` | Produces coordinate-sorted BAM output |

The input order must be R1 followed by R2.

### 13.3 Expected output files

STAR produces several output files.

Common examples include:

```text
Control_1_Aligned.sortedByCoord.out.bam
Control_1_Log.final.out
Control_1_Log.out
Control_1_Log.progress.out
Control_1_SJ.out.tab
```

The exact output files depend on the STAR configuration and version.

### Important output files

**Aligned.sortedByCoord.out.bam**

Contains aligned reads in coordinate-sorted BAM format.

**Log.final.out**

Contains the final alignment summary.

**SJ.out.tab**

Contains detected splice-junction information.

This file can be useful for examining junctions, although it is not a substitute for the downstream analysis tool's required inputs.

---

## 14. Understand STAR alignment statistics

Open the alignment summary:

```bash
cat alignment/Control_1/Control_1_Log.final.out
```

Important statistics include:

| Statistic | Meaning |
|---|---|
| Number of input reads | Total reads processed |
| Uniquely mapped reads | Reads mapped to one genomic location |
| Multi-mapped reads | Reads mapped to multiple genomic locations |
| Unmapped reads | Reads that could not be aligned |
| Average mapped length | Average length of mapped read segments |
| Number of splices | Detected splice-junction alignments |

### Why inspect mapping statistics?

Low alignment rates may indicate:

- Incorrect reference genome.
- Poor read quality.
- Contamination.
- Incorrect adapter handling.
- Incorrect input files.
- Inappropriate sequencing or alignment parameters.

A high mapping rate is generally encouraging, but it does not guarantee that every splice junction is correctly identified.

### Uniquely mapped reads

Reads that map to one genomic location are easier to assign to a particular region.

### Multi-mapped reads

Some reads align to multiple genomic regions.

This may occur because of:

- Repetitive sequences.
- Homologous genes.
- Similar transcript regions.
- Short reads.

Multi-mapping can complicate exon and transcript quantification.

---

## 15. Inspect splice-junction output

STAR generates a splice-junction file named:

```text
SJ.out.tab
```

Inspect the first few entries:

```bash
head alignment/Control_1/Control_1_SJ.out.tab
```

The file contains information about detected junctions.

Important columns include:

| Column | Information |
|---|---|
| 1 | Chromosome |
| 2 | First base of intron |
| 3 | Last base of intron |
| 4 | Strand |
| 5 | Splice-junction motif |
| 6 | Annotation status |
| 7 | Number of uniquely mapping reads supporting the junction |
| 8 | Number of multi-mapping reads supporting the junction |
| 9 | Maximum overhang |

### Why is this useful?

Splice-junction information helps examine which exon connections are supported by sequencing reads.

For example, a gene may have two possible junctions:

```text
Junction 1:
Exon 1 -------- Exon 2

Junction 2:
Exon 1 ---------------- Exon 3
```

If both junctions are supported, they may represent alternative transcript structures.

However, junction counts alone do not establish statistical significance.

Downstream tools such as rMATS are designed to compare splicing events between conditions.

---

## 16. Check and index BAM files

The STAR command above produces coordinate-sorted BAM files.

A BAM file is a compressed binary representation of SAM alignment records.

### 16.1 Check the BAM file

```bash
ls -lh alignment/Control_1/Control_1_Aligned.sortedByCoord.out.bam
```

### 16.2 Check BAM integrity

Install SAMtools if required:

```bash
samtools --version
```

Run:

```bash
samtools quickcheck -v \
alignment/Control_1/Control_1_Aligned.sortedByCoord.out.bam
```

If no errors are reported, the file passes this basic integrity check.

This does not replace a complete alignment quality assessment.

### 16.3 Create a BAM index

```bash
samtools index \
alignment/Control_1/Control_1_Aligned.sortedByCoord.out.bam
```

This creates a `.bai` index file.

Example:

```text
Control_1_Aligned.sortedByCoord.out.bam
Control_1_Aligned.sortedByCoord.out.bam.bai
```

The index allows tools to retrieve alignments from specific genomic regions efficiently.

### 16.4 Check alignment statistics

```bash
samtools flagstat \
alignment/Control_1/Control_1_Aligned.sortedByCoord.out.bam
```

For additional statistics:

```bash
samtools stats \
alignment/Control_1/Control_1_Aligned.sortedByCoord.out.bam \
> alignment/Control_1/Control_1_samtools_stats.txt
```

These commands provide additional information about alignment records.

---

## 17. Important considerations before downstream analysis

A successful STAR alignment does not mean that all alternative splicing tools can immediately use the BAM file without additional preparation.

Each tool has its own input requirements.

### 17.1 DEXSeq

DEXSeq requires exon-level count information and an appropriate exon annotation structure.

The BAM file may be used as an input to an exon-counting workflow, depending on the chosen counting method.

The resulting count data must be organised in the format expected by DEXSeq.

### 17.2 rMATS

rMATS uses:

- BAM alignment files.
- GTF annotation.
- Sample information for the compared conditions.

The BAM files should be compatible with the selected rMATS version and prepared according to its requirements.

### 17.3 IsoformSwitchAnalyzeR

IsoformSwitchAnalyzeR requires transcript-level abundance information and transcript annotation.

STAR alignment alone does not produce all the transcript-level information required for isoform switching analysis.

A transcript quantification step is needed.

Examples of transcript quantification tools include:

- Salmon.
- kallisto.

These tools estimate transcript abundance from RNA-seq reads.

The appropriate workflow depends on the transcript quantification method and the input format supported by the IsoformSwitchAnalyzeR workflow.

### Comparison

| Tool | Main input required | Preparation after STAR |
|---|---|---|
| DEXSeq | Exon-level counts and annotation | Exon counting and count-table preparation |
| rMATS | BAM files and GTF | BAM and annotation validation |
| IsoformSwitchAnalyzeR | Transcript abundance and annotation | Transcript quantification and import |

Do not assume that gene-level count matrices are sufficient for all three tools.

---

## 18. Sample consistency and experimental design

Alternative splicing analysis depends on comparisons between biological conditions.

For example:

```text
Control group:
Control_1
Control_2
Control_3

Treated group:
Treated_1
Treated_2
Treated_3
```

Biological replicates help estimate variation between samples.

### Why are replicates important?

Two samples from the same condition may not have identical read distributions.

Biological variation can influence:

- Exon counts.
- Junction counts.
- Transcript abundance.
- PSI estimates.

Statistical methods use replicate information to distinguish consistent biological changes from sample-to-sample variation.

### Check for technical differences

Before comparing conditions, check whether samples differ substantially in:

- Sequencing depth.
- Read quality.
- Mapping rate.
- Library preparation.
- Read length.
- Strand specificity.

If all control samples were prepared using one protocol and all treated samples using another, technical effects may be confused with biological effects.

### Strandedness

RNA-seq libraries may be:

- Unstranded.
- Forward-stranded.
- Reverse-stranded.

Strandedness describes whether reads preserve information about the original RNA strand.

It is important for genes that overlap on opposite strands and for accurate transcript assignment.

Record the library strandedness from the sequencing or library preparation protocol.

Use the appropriate strand-specific settings in downstream counting and quantification tools.

Do not guess the strandedness.

---

## 19. Troubleshooting

### Problem 1: FastQC cannot open the FASTQ file

Possible causes:

- Incorrect file path.
- Corrupted compressed file.
- Unsupported file format.

Check:

```bash
ls -lh data/raw_fastq/
gzip -t data/raw_fastq/Control_1_R1.fastq.gz
```

### Problem 2: R1 and R2 read numbers are different

Possible causes:

- Files came from different samples.
- Files were processed separately.
- One file is incomplete.
- Reads were discarded differently during preprocessing.

Check the Cutadapt logs and verify the pairing information.

Do not manually pair unrelated files.

### Problem 3: Cutadapt removes too many reads

Possible causes:

- Incorrect adapter sequences.
- Excessively strict quality thresholds.
- Minimum length set too high.
- Incorrect library assumptions.

Check the adapter sequences and trimming log.

Avoid aggressive trimming without evidence that it is required.

### Problem 4: STAR reports a low mapping rate

Possible causes:

- Reference assembly mismatch.
- Poor read quality.
- Contamination.
- Incorrect genome index.
- Incorrect input files.
- Incompatible reference and annotation.

Check the STAR final log and confirm that the genome index was built from the intended reference.

### Problem 5: STAR cannot find the genome index

Check the directory:

```bash
ls reference/STAR_index/
```

Confirm that the path supplied to `--genomeDir` is correct.

### Problem 6: STAR runs out of memory

Possible causes:

- Large genome index.
- Insufficient RAM.
- Too many simultaneous alignment jobs.

Consider using an appropriate computing environment with sufficient memory.

Do not assume that reducing the thread count alone will solve every memory problem.

### Problem 7: Very few splice junctions are detected

Possible causes:

- Low sequencing depth.
- Poor read quality.
- Incorrect library type.
- Incorrect alignment settings.
- Low expression of the genes being examined.

Check mapping statistics and the STAR junction output.

A low junction count does not automatically indicate an alignment failure.

### Problem 8: Annotation and alignment coordinates do not match

Possible causes:

- Different genome assemblies.
- Different chromosome naming conventions.
- Incompatible annotation release.

Verify the genome assembly and annotation source before proceeding.

### Problem 9: BAM indexing fails

Possible causes:

- BAM file is not coordinate-sorted.
- BAM file is incomplete.
- BAM file is corrupted.

The STAR command in this chapter requests coordinate-sorted BAM output.

Check the BAM file and sort it with SAMtools if necessary.

---

## 20. Reproducibility and record keeping

Record the software versions used in the workflow.

```bash
fastqc --version
cutadapt --version
STAR --version
samtools --version
multiqc --version
```

Save these outputs:

```bash
{
    echo "FastQC:"
    fastqc --version

    echo "Cutadapt:"
    cutadapt --version

    echo "STAR:"
    STAR --version

    echo "SAMtools:"
    samtools --version

    echo "MultiQC:"
    multiqc --version
} > logs/software_versions.txt
```

Also record:

- Reference genome assembly.
- Reference genome source.
- GTF annotation source and release.
- Adapter sequences.
- Trimming parameters.
- STAR alignment parameters.
- Sample metadata.
- Quality-control reports.
- Alignment summary statistics.

### Why is this important?

If another researcher needs to reproduce the analysis, they should be able to identify:

- Which input files were used.
- Which reference genome was selected.
- Which annotation was used.
- Which software versions were installed.
- Which parameters were applied.
- Which output files were generated.

---

## 21. Final workflow checklist

### Input preparation

- [ ] Raw FASTQ files are present.
- [ ] R1 and R2 files are correctly paired.
- [ ] Compressed files pass integrity checks.
- [ ] Sample metadata is available.
- [ ] Biological replicates are identified.
- [ ] Library strandedness is documented.

### Quality control

- [ ] FastQC has been run on raw reads.
- [ ] Raw FastQC reports have been reviewed.
- [ ] MultiQC summary has been generated.
- [ ] Adapter sequences have been identified.
- [ ] Trimming has been performed when required.
- [ ] Post-trimming FastQC has been completed.
- [ ] Raw and trimmed data have been retained.

### Reference preparation

- [ ] Correct reference genome has been selected.
- [ ] Correct GTF annotation has been selected.
- [ ] Genome and annotation are compatible.
- [ ] STAR genome index has been generated.

### Alignment

- [ ] STAR alignment has been completed.
- [ ] Coordinate-sorted BAM files have been generated.
- [ ] STAR alignment statistics have been reviewed.
- [ ] Splice-junction output has been inspected.
- [ ] BAM integrity has been checked.
- [ ] BAM files have been indexed.
- [ ] SAMtools statistics have been reviewed.

### Reproducibility

- [ ] Software versions have been recorded.
- [ ] Parameters have been documented.
- [ ] Logs have been saved.
- [ ] Reference details have been recorded.

---

## 22. Chapter summary

In this chapter, we covered the preparation of RNA-seq data for alternative splicing analysis.

The workflow included:

1. Organising raw FASTQ files and sample metadata.
2. Checking file integrity and paired-end read consistency.
3. Performing raw quality control using FastQC.
4. Combining reports using MultiQC.
5. Trimming adapters and low-quality bases using Cutadapt when required.
6. Performing post-trimming quality control.
7. Preparing a compatible reference genome and GTF annotation.
8. Generating a STAR genome index.
9. Aligning RNA-seq reads using STAR.
10. Examining splice-junction output.
11. Checking and indexing BAM files using SAMtools.
12. Preparing alignment and quantification data for downstream analysis.

The key concept is that alternative splicing analysis depends on reliable exon and exon-junction evidence. Appropriate preprocessing, splice-aware alignment and compatible annotation are essential for obtaining interpretable results.

The next chapters will use these prepared data for exon-level, event-level and transcript-level analysis.

---

## 23. References and documentation

- FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
- MultiQC: https://multiqc.info/
- Cutadapt: https://cutadapt.readthedocs.io/
- STAR aligner: https://github.com/alexdobin/STAR
- SAMtools: https://www.htslib.org/
- GENCODE: https://www.gencodegenes.org/
- Ensembl: https://www.ensembl.org/
- DEXSeq: https://bioconductor.org/packages/DEXSeq/
- rMATS: https://github.com/Xinglab/rmats-turbo
- IsoformSwitchAnalyzeR: https://bioconductor.org/packages/IsoformSwitchAnalyzeR/
