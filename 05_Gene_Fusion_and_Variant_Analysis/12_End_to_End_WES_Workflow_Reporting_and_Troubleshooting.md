
# 12. End-to-End WES Workflow, Reporting and Troubleshooting

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the complete whole-exome sequencing (WES) analysis workflow.
- Organise sequencing data and metadata.
- Perform raw FASTQ quality control.
- Trim adapters and low-quality bases.
- Prepare a reference genome for alignment.
- Align reads using BWA-MEM.
- Process and assess BAM files using SAMtools.
- Understand read groups and their importance.
- Perform germline or somatic variant calling using an appropriate GATK workflow.
- Filter and annotate variants.
- Understand the role of VEP in variant interpretation.
- Organise intermediate and final outputs.
- Generate a reproducible analysis report.
- Troubleshoot common WES workflow problems.

---

## 2. Introduction to the complete WES workflow

Whole-exome sequencing targets protein-coding regions of the genome.

These regions represent approximately 1–2% of the human genome.

WES is commonly used to identify genetic variants that may contribute to inherited disorders, cancer and other biological conditions.

A typical WES analysis includes several stages.

### Complete workflow

```text
Raw sequencing data
       |
       v
FASTQ files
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
Reference genome preparation
       |
       v
Read alignment using BWA-MEM
       |
       v
SAM/BAM processing
       |
       v
Sorting and indexing
       |
       v
Read-group preparation
       |
       v
Alignment quality assessment
       |
       v
Variant calling
       |
       v
Variant filtration
       |
       v
VCF inspection
       |
       v
Variant annotation using VEP
       |
       v
Candidate variant prioritisation
       |
       v
Final report
```

The exact workflow depends on whether the study investigates germline or somatic variants.

---

## 3. Understand the two major WES analysis designs

Before beginning analysis, identify the type of biological question.

### 3.1 Germline WES

Germline variants are inherited or present in the germline.

Examples of research questions:

- Which variants may contribute to an inherited disorder?
- Are potentially damaging variants present in a candidate gene?
- Does a sample contain variants associated with a known genetic condition?

A common GATK germline workflow uses:

```text
FASTQ
  |
  v
BWA-MEM
  |
  v
Sorted BAM
  |
  v
Mark duplicates
  |
  v
Base quality score recalibration (when appropriate)
  |
  v
GATK HaplotypeCaller
  |
  v
VCF
  |
  v
Variant filtering
  |
  v
VEP annotation
```

For cohort-based germline studies, joint genotyping may be appropriate.

### 3.2 Somatic WES

Somatic variants arise in non-germline cells.

Tumour sequencing is commonly used to identify somatic variants.

A matched tumour-normal analysis can help distinguish tumour-specific variants from inherited variants.

A typical Mutect2 workflow includes:

```text
Tumour FASTQ + Normal FASTQ
            |
            v
      Read alignment
            |
            v
      BAM processing
            |
            v
        Mutect2
            |
            v
       Raw somatic VCF
            |
            v
     FilterMutectCalls
            |
            v
      Filtered VCF
            |
            v
      VEP annotation
```

The exact workflow also depends on whether a matched normal sample is available.

### Important distinction

GATK HaplotypeCaller is commonly used for germline variant calling.

GATK Mutect2 is commonly used for somatic variant calling.

Do not use the two callers interchangeably without considering the biological question.

---

## 4. Organise the project directory

A consistent directory structure helps maintain reproducibility.

Create a project directory:

```bash
mkdir -p ~/WES_Analysis
cd ~/WES_Analysis
```

Create the main folders:

```bash
mkdir -p data/raw
mkdir -p data/trimmed
mkdir -p qc/raw
mkdir -p qc/trimmed
mkdir -p reference
mkdir -p alignment
mkdir -p variants/raw
mkdir -p variants/filtered
mkdir -p variants/annotated
mkdir -p reports
mkdir -p logs
mkdir -p scripts
```

### Recommended directory structure

```text
WES_Analysis/
|
|-- data/
|   |-- raw/
|   |-- trimmed/
|
|-- qc/
|   |-- raw/
|   |-- trimmed/
|
|-- reference/
|
|-- alignment/
|
|-- variants/
|   |-- raw/
|   |-- filtered/
|   |-- annotated/
|
|-- reports/
|
|-- logs/
|
|-- scripts/
|
|-- README.md
```

### Purpose of each directory

| Directory | Purpose |
|---|---|
| `data/raw/` | Original sequencing FASTQ files |
| `data/trimmed/` | Trimmed FASTQ files |
| `qc/raw/` | Raw FASTQ quality reports |
| `qc/trimmed/` | Post-trimming quality reports |
| `reference/` | Reference genome and index files |
| `alignment/` | SAM/BAM alignment files |
| `variants/raw/` | Unfiltered variant calls |
| `variants/filtered/` | Filtered variant files |
| `variants/annotated/` | VEP annotation outputs |
| `reports/` | Final QC and analysis reports |
| `logs/` | Command logs |
| `scripts/` | Reusable analysis scripts |

Keep original FASTQ files unchanged.

---

## 5. Prepare sample metadata

Before running the analysis, prepare a sample sheet.

Example:

| Sample_ID | R1 | R2 | Sample_Type | Reference |
|---|---|---|---|---|
| Sample_A | Sample_A_R1.fastq.gz | Sample_A_R2.fastq.gz | Germline | GRCh38 |
| Sample_B | Sample_B_R1.fastq.gz | Sample_B_R2.fastq.gz | Germline | GRCh38 |

For tumour-normal studies, include sample relationships.

Example:

| Sample_ID | Sample_Type | Matched_Normal |
|---|---|---|
| Tumour_A | Tumour | Normal_A |
| Normal_A | Normal | - |

Record:

- Sample identifier.
- FASTQ file names.
- Paired-end or single-end sequencing.
- Sequencing platform.
- Library preparation information.
- Sequencing lane information.
- Reference assembly.
- Germline or somatic study design.
- Tumour-normal relationships, when relevant.

Avoid including unnecessary personal identifiers in analysis files.

---

## 6. Check the input FASTQ files

Move to the raw data directory:

```bash
cd ~/WES_Analysis
```

List the files:

```bash
ls -lh data/raw/
```

For paired-end sequencing, each sample generally has two FASTQ files.

Example:

```text
Sample_A_R1.fastq.gz
Sample_A_R2.fastq.gz
```

R1 and R2 represent the two reads from paired-end sequencing.

### Check compressed FASTQ integrity

Use:

```bash
gzip -t data/raw/Sample_A_R1.fastq.gz
gzip -t data/raw/Sample_A_R2.fastq.gz
```

If no error is reported, the gzip integrity check has passed.

This checks compression integrity, not biological quality.

### Check FASTQ records

A FASTQ record contains four lines:

1. Sequence identifier.
2. Nucleotide sequence.
3. Separator.
4. Quality string.

Inspect the first record:

```bash
zcat data/raw/Sample_A_R1.fastq.gz | head -n 4
```

Repeat for R2.

### Check read counts

```bash
zcat data/raw/Sample_A_R1.fastq.gz | wc -l
```

Divide the result by four to obtain the number of FASTQ records.

The same check can be performed for R2.

Paired-end files should contain corresponding read pairs.

---

## 7. Perform raw FASTQ quality control

FastQC is used to examine sequencing read quality.

Check the installed version:

```bash
fastqc --version
```

Create the raw QC output directory:

```bash
mkdir -p qc/raw
```

Run FastQC:

```bash
fastqc \
    data/raw/Sample_A_R1.fastq.gz \
    data/raw/Sample_A_R2.fastq.gz \
    -o qc/raw/
```

### Important FastQC modules

| Module | What it examines |
|---|---|
| Basic Statistics | Read number, length and GC content |
| Per Base Sequence Quality | Quality across read positions |
| Per Sequence Quality Scores | Distribution of read quality |
| Per Base Sequence Content | Base composition across positions |
| Per Sequence GC Content | GC distribution |
| Per Base N Content | Unknown bases |
| Sequence Length Distribution | Read lengths |
| Sequence Duplication Levels | Repeated sequences |
| Overrepresented Sequences | Highly frequent sequences |
| Adapter Content | Adapter contamination |

### What should be recorded?

- Total reads.
- Read length.
- GC content.
- Per-base quality.
- Adapter contamination.
- Overrepresented sequences.
- Duplication levels.

A warning or failure in FastQC does not automatically mean that the sample must be discarded.

Investigate the cause and consider the sequencing design.

---

## 8. Trim adapters and low-quality bases

Adapter contamination and poor-quality bases may affect downstream alignment and variant calling.

Cutadapt can be used to remove adapters and perform quality trimming.

Install or check Cutadapt:

```bash
cutadapt --version
```

### Example paired-end trimming

```bash
cutadapt \
    -a ADAPTER_R1 \
    -A ADAPTER_R2 \
    -q 20 \
    -m 30 \
    -o data/trimmed/Sample_A_R1.trimmed.fastq.gz \
    -p data/trimmed/Sample_A_R2.trimmed.fastq.gz \
    data/raw/Sample_A_R1.fastq.gz \
    data/raw/Sample_A_R2.fastq.gz \
    > logs/Sample_A_cutadapt.log
```

Replace `ADAPTER_R1` and `ADAPTER_R2` with the actual adapter sequences associated with the library preparation protocol.

### Parameter explanation

| Parameter | Purpose |
|---|---|
| `-a` | Adapter sequence for R1 |
| `-A` | Adapter sequence for R2 |
| `-q 20` | Quality trimming threshold |
| `-m 30` | Minimum retained read length |
| `-o` | Output R1 |
| `-p` | Output R2 |
| `>` | Saves command output to a log file |

These are example settings, not universal thresholds.

### Important

Do not choose adapter sequences arbitrarily.

Check the library preparation information.

Avoid excessive trimming because removing too much sequence can reduce the amount of usable data.

---

## 9. Perform post-trimming quality control

Create the output directory:

```bash
mkdir -p qc/trimmed
```

Run FastQC:

```bash
fastqc \
    data/trimmed/Sample_A_R1.trimmed.fastq.gz \
    data/trimmed/Sample_A_R2.trimmed.fastq.gz \
    -o qc/trimmed/
```

Compare the raw and trimmed reports.

Examine:

- Adapter content.
- Per-base quality.
- Read length.
- GC content.
- Overrepresented sequences.

### MultiQC

MultiQC can combine quality-control reports from multiple samples.

Check installation:

```bash
multiqc --version
```

Run MultiQC on raw reports:

```bash
multiqc qc/raw/ -o reports/multiqc_raw/
```

Run MultiQC on trimmed reports:

```bash
multiqc qc/trimmed/ -o reports/multiqc_trimmed/
```

MultiQC makes it easier to compare samples and identify unusual patterns.

---

## 10. Prepare the reference genome

Read alignment requires a reference genome.

Common human reference assemblies include:

- GRCh37 / hg19.
- GRCh38 / hg38.

Use the same assembly consistently throughout the analysis.

For this example, assume GRCh38.

The reference directory may contain:

```text
reference/
|
|-- GRCh38.fa
|-- GRCh38.fa.fai
|-- GRCh38.dict
|-- BWA_index_files
```

### Check the reference file

```bash
ls -lh reference/
```

### Create a FASTA index using SAMtools

```bash
samtools faidx reference/GRCh38.fa
```

### Create a sequence dictionary using GATK

```bash
gatk CreateSequenceDictionary \
    -R reference/GRCh38.fa
```

### Create BWA index files

```bash
bwa index reference/GRCh38.fa
```

### Why are these files needed?

| File | Purpose |
|---|---|
| FASTA | Reference genome sequence |
| `.fai` | FASTA index |
| `.dict` | Sequence dictionary |
| BWA index files | Enable efficient read alignment |

Use a reference FASTA from a reliable source and record its version or checksum.

---

## 11. Align reads using BWA-MEM

BWA-MEM is used to align sequencing reads to a reference genome.

It is commonly used for short-read alignment in WES workflows.

Check installation:

```bash
bwa
```

### Paired-end alignment

```bash
bwa mem \
    -t 8 \
    reference/GRCh38.fa \
    data/trimmed/Sample_A_R1.trimmed.fastq.gz \
    data/trimmed/Sample_A_R2.trimmed.fastq.gz \
    > alignment/Sample_A.sam
```

### Parameter explanation

| Parameter | Purpose |
|---|---|
| `bwa mem` | Runs the BWA-MEM alignment algorithm |
| `-t 8` | Uses eight threads |
| Reference FASTA | Genome used for alignment |
| R1 | First read file |
| R2 | Second read file |
| `>` | Writes SAM output |

The number of threads should be adjusted to the available computer resources.

### Important

The reference assembly used for alignment must match the assembly used for downstream variant calling and annotation.

---

## 12. Convert SAM to BAM

SAM is a text-based alignment format.

BAM is its compressed binary equivalent.

BAM files are generally more efficient for storage and downstream processing.

Convert SAM to BAM:

```bash
samtools view \
    -b \
    -o alignment/Sample_A.bam \
    alignment/Sample_A.sam
```

### Parameter explanation

| Parameter | Purpose |
|---|---|
| `view` | Reads and converts alignment files |
| `-b` | Produces BAM format |
| `-o` | Specifies output file |

---

## 13. Sort and index BAM files

Sorting arranges alignments according to reference coordinates.

This is required for many downstream operations.

Sort the BAM file:

```bash
samtools sort \
    -@ 8 \
    -o alignment/Sample_A.sorted.bam \
    alignment/Sample_A.bam
```

Index the sorted BAM:

```bash
samtools index alignment/Sample_A.sorted.bam
```

The index is usually created as:

```text
Sample_A.sorted.bam.bai
```

### Check the output

```bash
ls -lh alignment/
```

### Important

Coordinate-sorted BAM files are commonly required for variant calling.

Do not assume that a BAM is coordinate-sorted merely because it has a `.bam` extension.

---

## 14. Add read groups

Read groups describe the sequencing information associated with aligned reads.

They are important for tracking sample and sequencing-library information.

Common read-group fields include:

| Field | Meaning |
|---|---|
| ID | Read-group identifier |
| SM | Sample identifier |
| LB | Library identifier |
| PL | Sequencing platform |
| PU | Platform unit |

Example:

```text
ID:Sample_A
SM:Sample_A
LB:Library_A
PL:ILLUMINA
PU:Flowcell_A.Lane_1
```

### Add read groups using GATK

```bash
gatk AddOrReplaceReadGroups \
    -I alignment/Sample_A.sorted.bam \
    -O alignment/Sample_A.rg.bam \
    -RGID Sample_A \
    -RGLB Library_A \
    -RGPL ILLUMINA \
    -RGPU Flowcell_A.Lane_1 \
    -RGSM Sample_A
```

### Why are read groups important?

They allow downstream tools to distinguish sequencing libraries and samples.

Incorrect read-group assignments can affect downstream analysis.

For multiple lanes belonging to the same library, read-group information should preserve the appropriate lane or platform-unit identity.

Do not assign different biological sample identifiers to reads from the same sample.

---

## 15. Mark duplicate reads

PCR amplification can generate duplicate sequencing reads.

Duplicate marking identifies reads that may originate from the same original DNA fragment.

GATK provides `MarkDuplicates`.

Example:

```bash
gatk MarkDuplicates \
    -I alignment/Sample_A.rg.bam \
    -O alignment/Sample_A.markdup.bam \
    -M reports/Sample_A_duplication_metrics.txt
```

### Output

- Duplicate-marked BAM file.
- Duplication metrics file.

### Why is duplicate marking important?

PCR duplicates can inflate apparent read support.

Duplicate marking helps downstream variant-calling tools account for duplicate evidence.

### Important

Duplicate marking is not the same as physically removing duplicate reads.

Many workflows mark duplicates and retain them in the BAM file.

Follow the requirements of the selected variant caller.

---

## 16. Index the processed BAM

After processing the BAM, create an index.

```bash
samtools index alignment/Sample_A.markdup.bam
```

Check the file:

```bash
ls -lh alignment/Sample_A.markdup.bam*
```

The BAM and its index should be stored together.

---

## 17. Assess alignment quality

SAMtools provides several commands for examining alignment files.

### 17.1 Basic alignment statistics

```bash
samtools flagstat alignment/Sample_A.markdup.bam
```

This reports information such as:

- Total reads.
- Mapped reads.
- Properly paired reads.
- Duplicate reads.
- Secondary alignments.
- Supplementary alignments.

### 17.2 Alignment statistics

```bash
samtools stats alignment/Sample_A.markdup.bam \
    > reports/Sample_A_samtools_stats.txt
```

### 17.3 BAM index statistics

```bash
samtools idxstats alignment/Sample_A.markdup.bam
```

### 17.4 Check alignment header

```bash
samtools view -H alignment/Sample_A.markdup.bam
```

Inspect:

- Reference sequence information.
- Sorting information.
- Read-group information.
- Software metadata.

### 17.5 Check the BAM index

```bash
samtools quickcheck -v alignment/Sample_A.markdup.bam
```

This performs a basic file integrity check.

It does not replace full alignment QC.

---

## 18. Germline variant calling using GATK HaplotypeCaller

For germline analysis, GATK HaplotypeCaller can identify candidate variants.

A simplified example:

```bash
gatk HaplotypeCaller \
    -R reference/GRCh38.fa \
    -I alignment/Sample_A.markdup.bam \
    -O variants/raw/Sample_A.g.vcf.gz \
    -ERC GVCF
```

### Explanation

| Parameter | Purpose |
|---|---|
| `HaplotypeCaller` | Germline variant caller |
| `-R` | Reference genome |
| `-I` | Input BAM |
| `-O` | Output GVCF |
| `-ERC GVCF` | Produces reference-confidence information |

The GVCF format retains additional information about reference-confidence blocks.

For cohort-based analysis, GVCFs can be combined using appropriate GATK joint-genotyping tools.

A simplified workflow is:

```text
Individual GVCFs
      |
      v
CombineGVCFs or GenomicsDBImport
      |
      v
GenotypeGVCFs
      |
      v
Joint-called VCF
```

The choice depends on the number of samples and the study design.

### Important

A single-sample GVCF is not the same as a final jointly genotyped cohort VCF.

Use the appropriate workflow for the intended analysis.

---

## 19. Somatic variant calling using Mutect2

For somatic analysis, GATK Mutect2 is commonly used.

A tumour-only example:

```bash
gatk Mutect2 \
    -R reference/GRCh38.fa \
    -I alignment/Tumour_A.markdup.bam \
    -O variants/raw/Tumour_A_mutect2.vcf.gz
```

A matched tumour-normal example:

```bash
gatk Mutect2 \
    -R reference/GRCh38.fa \
    -I alignment/Tumour_A.markdup.bam \
    -I alignment/Normal_A.markdup.bam \
    -normal Normal_A \
    -O variants/raw/Tumour_A_mutect2.vcf.gz
```

The sample names must match the read-group sample identifiers in the BAM headers.

A complete somatic workflow may also require:

- Panel-of-normals resources.
- Germline resource information.
- Orientation-bias modelling.
- Contamination estimation.
- Somatic filtering.

### Filter somatic calls

```bash
gatk FilterMutectCalls \
    -R reference/GRCh38.fa \
    -V variants/raw/Tumour_A_mutect2.vcf.gz \
    -O variants/filtered/Tumour_A_filtered.vcf.gz
```

This is a simplified example.

Follow the current GATK Mutect2 best-practice workflow for the study design and available resources.

---

## 20. Filter germline variant calls

For a germline VCF, filtering depends on the calling workflow and dataset.

An illustrative hard-filtering command is:

```bash
gatk VariantFiltration \
    -R reference/GRCh38.fa \
    -V variants/raw/Sample_A.vcf.gz \
    -O variants/filtered/Sample_A_filtered.vcf.gz \
    --filter-name "LowQuality" \
    --filter-expression "QUAL < 30"
```

The threshold is illustrative.

Do not use it as a universal filtering standard.

For cohort studies, consider the appropriate GATK germline filtering recommendations, including VQSR where suitable.

---

## 21. Annotate variants using VEP

Once the filtered VCF is available, annotate it using Ensembl VEP.

Example:

```bash
vep \
    -i variants/filtered/Sample_A_filtered.vcf.gz \
    -o variants/annotated/Sample_A_vep.vcf \
    --vcf \
    --cache \
    --offline \
    --assembly GRCh38 \
    --everything
```

VEP can provide:

- Gene identifiers.
- Transcript identifiers.
- Consequence terms.
- Protein changes.
- Population frequency information.
- Clinical annotations, when available.
- Functional prediction scores, when supported.

### Important

Use a VEP cache compatible with the selected assembly and software release.

Record the VEP version and Ensembl release.

---

## 22. Prioritise candidate variants

After annotation, identify variants that may be relevant to the research question.

Possible prioritisation criteria include:

- Variant quality.
- Read depth.
- Genotype quality.
- Allele balance.
- Variant type.
- Gene relevance.
- Transcript relevance.
- Predicted consequence.
- Population frequency.
- Clinical evidence.
- Inheritance pattern.
- Experimental evidence.

### Example candidate table

| Variant | Gene | Consequence | Initial priority |
|---|---|---|---|
| Variant A | Gene A | Synonymous | Lower |
| Variant B | Gene B | Missense | Requires assessment |
| Variant C | Gene C | Frameshift | Potentially higher |

This is an illustrative example.

Do not classify a variant as pathogenic based only on its predicted consequence.

---

## 23. Generate a final analysis report

A WES report should describe the methods, data quality, variant-calling strategy and interpretation.

### Recommended report sections

#### 23.1 Project information

Include:

- Project identifier.
- Sample identifier.
- Analysis date.
- Research objective.
- Reference assembly.
- Sequencing design.

#### 23.2 Data information

Include:

- FASTQ file names.
- Read type.
- Sequencing platform.
- Sample metadata.
- Number of sequencing reads.

#### 23.3 Quality control

Summarise:

- Raw FastQC findings.
- Trimming performed.
- Post-trimming QC findings.
- Adapter contamination.
- Read quality.
- GC content.
- Read length.

#### 23.4 Alignment

Include:

- Reference assembly.
- BWA version.
- Alignment parameters.
- Mapping statistics.
- Properly paired reads.
- Duplicate metrics.
- BAM processing details.

#### 23.5 Variant calling

Include:

- Variant caller.
- Software version.
- Germline or somatic workflow.
- Input BAM files.
- Relevant calling parameters.
- Number of variant records before filtration.
- Filtering approach.

#### 23.6 Annotation

Include:

- VEP version.
- Ensembl cache release.
- Reference assembly.
- Annotation options.
- Consequence categories.
- Additional annotation resources.

#### 23.7 Candidate variant interpretation

Include:

- Variant coordinates.
- Reference and alternate alleles.
- Gene symbol.
- Transcript identifier.
- Consequence.
- Protein change.
- Population frequency.
- Clinical annotation, if available.
- Supporting evidence.
- Remaining limitations.

#### 23.8 Limitations

Explain the limitations of the experiment and analysis.

Examples include:

- Incomplete coverage of some exons.
- Regions with poor mapping.
- Limited detection of structural variants.
- Inability to reliably detect some non-coding variants.
- Potential false-positive or false-negative calls.
- Limited interpretation of variants of uncertain significance.

---

## 24. Create a candidate variant summary table

A final candidate table may contain:

| Column | Description |
|---|---|
| CHROM | Chromosome |
| POS | Genomic position |
| REF | Reference allele |
| ALT | Alternate allele |
| Gene | Gene symbol |
| Feature | Transcript identifier |
| Consequence | Predicted consequence |
| IMPACT | VEP impact category |
| Protein_position | Protein position |
| Amino_acids | Amino-acid change |
| AF | Sample allele frequency, if available |
| Population_AF | Population allele frequency |
| Clinical_significance | Clinical annotation, if available |
| Evidence | Supporting evidence |

The final table should distinguish sample-level allele frequency from population frequency.

Use clear column names to prevent confusion.

---

## 25. Maintain reproducibility

A reproducible workflow records:

- Input file names.
- Software versions.
- Reference genome assembly.
- Reference genome source.
- Command-line parameters.
- Filtering thresholds.
- Annotation database releases.
- Output file names.
- Execution logs.

### Save software versions

```bash
fastqc --version
cutadapt --version
bwa
samtools --version
gatk --version
vep --version
```

Some tools print their version information differently.

### Save command logs

For commands that produce useful standard output:

```bash
some_command > logs/command_output.log 2>&1
```

For pipelines, use appropriate logging and error handling.

### Save file checksums

To generate checksums for important input files:

```bash
sha256sum data/raw/Sample_A_R1.fastq.gz \
    > reports/Sample_A_checksums.txt
```

For multiple files:

```bash
sha256sum data/raw/*.fastq.gz \
    > reports/raw_fastq_checksums.txt
```

Checksums help verify that files have not changed unexpectedly.

---

## 26. Common WES workflow troubleshooting

| Problem | Possible reason | What to check |
|---|---|---|
| FASTQ files cannot be opened | Incorrect path or incomplete download | Check file names and gzip integrity |
| R1 and R2 read counts differ | Incomplete or mismatched files | Check paired-end data integrity |
| FastQC reports adapter contamination | Adapter sequences remain | Verify library adapter sequences |
| Too many reads removed | Trimming parameters too strict | Review quality and minimum-length settings |
| BWA-MEM cannot find reference | Incorrect reference path | Check FASTA location |
| BWA-MEM reports missing index | Reference index not generated | Run `bwa index` |
| SAMtools cannot sort BAM | Corrupt or invalid input | Inspect the SAM/BAM file |
| BAM index cannot be created | BAM is not coordinate-sorted | Sort the BAM before indexing |
| GATK reports missing read groups | BAM lacks read-group information | Inspect BAM header |
| GATK reference dictionary error | Reference files are incompatible | Check FASTA and dictionary |
| Variant calling produces few calls | Low coverage or incorrect settings | Review alignment and coverage |
| Mutect2 reports sample mismatch | Incorrect read-group sample name | Check `SM` fields |
| VEP cannot locate cache | Cache missing or incompatible | Check cache installation |
| VEP reports assembly mismatch | Inconsistent reference assembly | Verify GRCh37/GRCh38 |
| Annotation fields are missing | Data not available or options not enabled | Review VEP settings and resources |
| Workflow stops unexpectedly | Resource or software problem | Inspect logs and disk space |

### Check disk space

```bash
df -h
```

### Check available memory

```bash
free -h
```

### Check running processes

```bash
top
```

### Check file sizes

```bash
du -sh ~/WES_Analysis/*
```

---

## 27. Important limitations of WES

WES is a powerful sequencing approach, but it has limitations.

### 27.1 Incomplete coverage

Not every targeted exon is captured or sequenced equally.

Some regions may have insufficient coverage.

### 27.2 Non-coding variants

WES primarily targets protein-coding regions.

Many regulatory and other non-coding variants may not be captured.

### 27.3 Structural variants

WES may provide evidence for some structural changes, but it is not generally as comprehensive as whole-genome sequencing for detecting structural variants.

### 27.4 Repetitive regions

Reads from repetitive regions may map ambiguously.

This can reduce confidence in variant calls.

### 27.5 Variant interpretation

Identifying a variant does not establish its biological or clinical significance.

Further evidence may be required, including:

- Independent sequencing confirmation.
- Functional assays.
- Family segregation analysis.
- RNA analysis.
- Clinical evidence.

### 27.6 Reference bias

Alignment and variant calling depend on the chosen reference genome.

Differences between the sample and reference may influence mapping and variant detection.

---

## 28. WES workflow completion checklist

### Data preparation

- [ ] Raw FASTQ files received.
- [ ] Sample metadata recorded.
- [ ] R1 and R2 files matched.
- [ ] FASTQ integrity checked.
- [ ] Original FASTQ files preserved.

### Quality control

- [ ] FastQC run on raw FASTQ files.
- [ ] Raw QC reports inspected.
- [ ] Adapter sequences identified.
- [ ] Trimming performed where appropriate.
- [ ] FastQC run after trimming.
- [ ] Raw and trimmed QC reports compared.
- [ ] MultiQC report generated, if available.

### Reference preparation

- [ ] Reference assembly selected.
- [ ] Reference FASTA obtained.
- [ ] Reference index generated.
- [ ] Sequence dictionary generated.
- [ ] BWA index generated.
- [ ] Reference assembly recorded.

### Alignment and BAM processing

- [ ] Reads aligned using BWA-MEM.
- [ ] SAM converted to BAM.
- [ ] BAM sorted.
- [ ] Read groups added or verified.
- [ ] Duplicate reads marked.
- [ ] BAM indexed.
- [ ] Alignment statistics generated.
- [ ] BAM integrity checked.

### Variant calling

- [ ] Germline or somatic study design confirmed.
- [ ] Appropriate variant caller selected.
- [ ] Variant calling completed.
- [ ] Raw VCF/GVCF preserved.
- [ ] Relevant filtering performed.
- [ ] Filtered VCF inspected.

### Annotation and interpretation

- [ ] VEP installed and version recorded.
- [ ] Compatible cache installed.
- [ ] Reference assembly checked.
- [ ] VEP annotation completed.
- [ ] Consequence annotations examined.
- [ ] Transcript information reviewed.
- [ ] Population frequency examined.
- [ ] Clinical annotations reviewed, when available.
- [ ] Candidate variants prioritised.
- [ ] Interpretation limitations documented.

### Reporting and reproducibility

- [ ] Software versions recorded.
- [ ] Analysis parameters documented.
- [ ] Logs preserved.
- [ ] Input checksums recorded.
- [ ] Output files organised.
- [ ] Final candidate variant table prepared.
- [ ] Analysis report completed.

---

## 29. Folder 05 summary

This folder covered two major areas of genomic analysis:

### Gene fusion analysis

- Gene fusion biology.
- Fusion mechanisms.
- RNA-seq and WES fusion detection principles.
- STAR-Fusion installation.
- Reference library preparation.
- Running STAR-Fusion.
- Interpreting fusion predictions.
- Fusion evidence and validation approaches.

### Whole-exome sequencing and variant analysis

- WES principles.
- FASTQ preparation.
- Quality control and trimming.
- Reference genome preparation.
- BWA-MEM alignment.
- BAM processing.
- Read groups and alignment QC.
- Germline and somatic variant calling.
- VCF structure and filtering.
- Variant annotation using VEP.
- Candidate variant prioritisation.
- Reporting and troubleshooting.

The main lesson is that genomic analysis is not simply running a variant caller. Reliable interpretation depends on the quality of the sequencing data, appropriate reference resources, correct processing, suitable filtering and biological evidence.

---

## 30. Folder completion checklist

- [ ] Chapter 01: Introduction to Gene Fusion and Variant Analysis
- [ ] Chapter 02: Gene Fusion Biology, Mechanisms and Detection Principles
- [ ] Chapter 03: Gene Fusion Detection Using RNA-seq and WES
- [ ] Chapter 04: STAR-Fusion Installation, Reference Preparation and Inputs
- [ ] Chapter 05: Running STAR-Fusion and Interpreting Fusion Results
- [ ] Chapter 06: Introduction to Whole-Exome Sequencing and Variant Analysis
- [ ] Chapter 07: WES Data Preparation and Quality Control
- [ ] Chapter 08: Reference Genome Preparation and BWA-MEM Alignment
- [ ] Chapter 09: BAM Processing, Read Groups and Alignment Quality Control
- [ ] Chapter 10: Variant Calling Using GATK
- [ ] Chapter 11: VCF Filtering, Interpretation and Variant Annotation Using VEP
- [ ] Chapter 12: End-to-End WES Workflow, Reporting and Troubleshooting

**Folder 05 is complete after all 12 chapter files have been added and checked.**
