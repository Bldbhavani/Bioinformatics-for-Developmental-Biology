
# 08. Reference Genome Preparation and BWA-MEM Alignment

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the role of a reference genome in WES analysis.
- Distinguish between GRCh37/hg19 and GRCh38/hg38.
- Understand reference genome FASTA files.
- Identify the files required for reference genome indexing.
- Understand the purpose of BWA-MEM.
- Install and check BWA.
- Prepare a reference genome for alignment.
- Generate BWA index files.
- Align paired-end WES reads using BWA-MEM.
- Understand SAM alignment output.
- Record alignment commands and parameters.
- Prepare SAM files for downstream processing using SAMtools.

---

## 2. Introduction to reference genome alignment

After quality control and preprocessing, the next step in WES analysis is read alignment.

Sequencing produces millions of short DNA sequences. These sequences must be mapped to their corresponding positions in a reference genome.

This process is called **sequence alignment** or **read mapping**.

A reference genome acts as a standard genomic sequence against which the experimental reads can be compared.

### Why is alignment necessary?

Alignment helps identify:

- Where each sequencing read originated.
- Which chromosome contains the matching sequence.
- The genomic position of each read.
- Whether reads contain mismatches or insertions and deletions.
- Whether paired reads map consistently.

This information is required for downstream variant calling.

### Overall WES workflow

```text
Raw FASTQ files
       |
       v
Quality control
     FastQC
       |
       v
Adapter trimming
    Cutadapt
       |
       v
Cleaned FASTQ files
       |
       v
Reference genome preparation
       |
       v
Reference genome indexing
       |
       v
Read alignment
     BWA-MEM
       |
       v
SAM output
       |
       v
SAM/BAM processing
     SAMtools
       |
       v
Variant calling
       |
       v
Variant annotation
```

This chapter focuses on reference preparation and alignment.

---

## 3. What is a reference genome?

A reference genome is a representative DNA sequence used as a coordinate system for analysing sequencing data.

For human WES analysis, commonly used reference genome assemblies include:

- GRCh37, also known as hg19.
- GRCh38, also known as hg38.

These assemblies represent different versions of the human reference genome.

### 3.1 GRCh37 / hg19

GRCh37 was released by the Genome Reference Consortium in 2009.

It is also commonly referred to as hg19 in UCSC Genome Browser terminology.

Some older sequencing studies and pipelines use this assembly.

### 3.2 GRCh38 / hg38

GRCh38 is a later human reference genome assembly.

It includes corrections and updates compared with GRCh37.

It is widely used in modern genomic analysis pipelines.

### 3.3 Comparison

| Feature | GRCh37 / hg19 | GRCh38 / hg38 |
|---|---|---|
| Assembly generation | Older | Newer |
| Reference updates | Earlier version | Includes subsequent corrections |
| Existing datasets | Common in older studies | Common in newer studies |
| Genomic coordinates | Assembly-specific | Assembly-specific |

### Important

GRCh37 and GRCh38 are not interchangeable.

A genomic position reported using one assembly may refer to a different location or sequence context in another assembly.

Always record the reference assembly used in an analysis.

---

## 4. Why reference genome consistency matters

The same reference assembly should be used consistently throughout the analysis.

For example:

```text
Reference genome: GRCh38

BWA alignment: GRCh38
Variant calling: GRCh38
Variant annotation: GRCh38
```

Using different reference assemblies at different stages can lead to incorrect genomic coordinates and annotation.

### Example

A variant may be reported as:

```text
Chromosome 1
Position 123456
Reference allele: A
Alternate allele: G
```

This position is meaningful only when the reference assembly is known.

The same chromosome and position may not represent the same sequence context in another assembly.

### Record the following metadata

- Reference assembly.
- Reference genome FASTA filename.
- Download source.
- Download date.
- Genome version or release.
- Any additional reference files used.

---

## 5. Understanding reference genome FASTA files

Reference genomes are commonly stored in FASTA format.

A FASTA file contains nucleotide sequences associated with sequence identifiers.

Example:

```text
>chr1
ATGCGTACGTAGCTAGCTAGCTAGCTAG
>chr2
ATGCTAGCTAGCTAGCTAGCTAGCTA
```

### FASTA structure

| Component | Description |
|---|---|
| `>` | Indicates a new sequence record |
| `chr1` | Sequence identifier |
| Following lines | DNA nucleotide sequence |

Reference genome FASTA files are often large and may be compressed.

Common file extensions include:

```text
.fa
.fasta
.fa.gz
.fasta.gz
```

### Important consideration

The chromosome naming convention matters.

For example:

```text
chr1
chr2
chr3
```

and

```text
1
2
3
```

are different sequence identifiers.

Reference FASTA files, alignment outputs and downstream annotation resources must use compatible chromosome naming conventions.

---

## 6. Download a reference genome

For human genomic analysis, reference sequences can be obtained from recognised resources such as:

- NCBI RefSeq.
- Ensembl.
- UCSC Genome Browser.
- Genome Reference Consortium.

For reproducible analysis, select a specific assembly and a consistent reference package.

### Example: NCBI reference resources

NCBI provides reference genome sequences through its datasets and FTP resources.

Website:

https://www.ncbi.nlm.nih.gov/datasets/genome/

### Example: Ensembl reference resources

https://www.ensembl.org/

### Important before downloading

Confirm:

1. The organism is human.
2. The assembly is the intended version.
3. The reference sequence is appropriate for the analysis.
4. The chromosome naming convention is understood.
5. The reference package is compatible with downstream annotation resources.

Do not mix FASTA files from different assemblies.

### Reference file organisation

Save the reference genome in:

```text
~/WES_Analysis/reference/
```

Example:

```text
reference/
|
|-- GRCh38/
    |
    |-- GRCh38.fa
```

The filename is an example. Use the actual filename of the downloaded reference.

---

## 7. Create the reference genome directory

Move to the WES project directory:

```bash
cd ~/WES_Analysis
```

Create a directory for the selected reference assembly:

```bash
mkdir -p reference/GRCh38
```

Check the directory:

```bash
ls -R reference/
```

Place the reference genome FASTA file inside:

```text
reference/GRCh38/
```

For the following examples, assume the reference file is:

```text
reference/GRCh38/GRCh38.fa
```

If your actual file has another name, replace the example filename in the commands.

### Check the reference file

```bash
ls -lh reference/GRCh38/
```

Identify its file type:

```bash
file reference/GRCh38/GRCh38.fa
```

If the file is compressed, inspect its contents using:

```bash
zcat reference/GRCh38/GRCh38.fa.gz | head
```

BWA-MEM requires a suitable reference FASTA input. If your reference is compressed, prepare an uncompressed FASTA file before indexing.

For example:

```bash
gunzip -c reference/GRCh38/GRCh38.fa.gz \
    > reference/GRCh38/GRCh38.fa
```

---

## 8. Introduction to BWA

BWA stands for **Burrows-Wheeler Aligner**.

It is a software package used to align sequencing reads to a reference genome.

BWA uses efficient indexing and alignment algorithms to map short sequencing reads against large reference sequences.

It is commonly used for DNA sequencing data, including whole-exome sequencing.

### Why use BWA?

BWA can:

- Align short sequencing reads.
- Identify matching genomic locations.
- Report mismatches.
- Handle insertions and deletions in alignments.
- Align paired-end sequencing reads.
- Generate SAM-format alignment output.

### BWA algorithms

BWA includes different alignment algorithms, including:

- BWA-backtrack.
- BWA-SW.
- BWA-MEM.

BWA-MEM is commonly used for Illumina short-read data.

### What is BWA-MEM?

BWA-MEM is an alignment algorithm designed to map sequencing reads to a reference genome.

It uses maximal exact matches as seeds and extends alignments to identify suitable mapping positions.

It supports paired-end alignment and can identify split alignments.

For the WES workflow in this handbook, we will use BWA-MEM.

---

## 9. Check BWA installation

Check whether BWA is installed:

```bash
which bwa
```

Check the version and available commands:

```bash
bwa
```

BWA should display its usage information and available commands.

If BWA is not installed, one possible installation method on Ubuntu is:

```bash
sudo apt update
sudo apt install bwa -y
```

Check again:

```bash
bwa
```

For reproducibility, record the installed version in your analysis notes.

---

## 10. Reference genome indexing

Before alignment, the reference genome must be indexed.

Indexing creates additional files that allow BWA to search the reference genome efficiently.

### Why is indexing required?

A reference genome contains billions of nucleotide positions.

Searching the entire sequence from the beginning for every read would be computationally inefficient.

Indexing creates data structures that help BWA locate matching regions more efficiently.

### Generate the BWA index

Run:

```bash
bwa index reference/GRCh38/GRCh38.fa
```

BWA creates several index files in the same directory as the reference FASTA.

Common BWA index files include:

```text
GRCh38.fa.amb
GRCh38.fa.ann
GRCh38.fa.bwt
GRCh38.fa.pac
GRCh38.fa.sa
```

### Explanation

| File | Purpose |
|---|---|
| `.amb` | Ambiguous reference bases |
| `.ann` | Reference sequence annotations |
| `.bwt` | Burrows-Wheeler transform index |
| `.pac` | Packed reference sequence |
| `.sa` | Suffix array |

These files are required by BWA during alignment.

### Check generated files

```bash
ls -lh reference/GRCh38/
```

Do not delete these index files while the reference is being used for alignment.

---

## 11. Verify the reference genome

Before alignment, verify that the reference FASTA and its index files are available.

Check the FASTA:

```bash
ls -lh reference/GRCh38/GRCh38.fa
```

Check the index files:

```bash
ls reference/GRCh38/GRCh38.fa.*
```

The BWA index files should be present.

### Check reference sequence identifiers

Use:

```bash
grep "^>" reference/GRCh38/GRCh38.fa | head
```

This displays the first few FASTA sequence headers.

Check whether the identifiers follow the expected naming convention.

### Optional: generate a FASTA index using SAMtools

SAMtools can create a FASTA index file:

```bash
samtools faidx reference/GRCh38/GRCh38.fa
```

This generates:

```text
GRCh38.fa.fai
```

The `.fai` file supports rapid access to specific regions of the reference genome.

**Important:** The SAMtools FASTA index is separate from the BWA index. They serve different purposes.

---

## 12. Introduction to SAM format

BWA-MEM generally produces alignment output in SAM format.

SAM stands for **Sequence Alignment/Map**.

It is a text-based format used to store information about aligned sequencing reads.

SAM files contain information such as:

- Read identifiers.
- Alignment flags.
- Reference chromosome.
- Alignment position.
- Mapping quality.
- CIGAR string.
- Sequence.
- Base quality scores.

### Example SAM record

```text
READ_001  99  chr1  1000  60  100M  =  1200  300  ATGCGT...  IIIIII...
```

This is a simplified illustrative example.

### Important SAM columns

| Column | Name | Description |
|---|---|---|
| 1 | QNAME | Read identifier |
| 2 | FLAG | Alignment information |
| 3 | RNAME | Reference sequence |
| 4 | POS | Alignment position |
| 5 | MAPQ | Mapping quality |
| 6 | CIGAR | Alignment operations |
| 7 | RNEXT | Reference name of the mate |
| 8 | PNEXT | Position of the mate |
| 9 | TLEN | Observed template length |
| 10 | SEQ | Read sequence |
| 11 | QUAL | Base quality scores |

A SAM file also contains header lines beginning with `@`.

### What is the CIGAR string?

The CIGAR string describes how a read aligns to the reference genome.

Common operations include:

| Symbol | Meaning |
|---|---|
| M | Alignment match or mismatch |
| I | Insertion relative to the reference |
| D | Deletion relative to the reference |
| S | Soft clipping |
| H | Hard clipping |
| N | Skipped region from the reference |
| = | Sequence match |
| X | Sequence mismatch |

For example:

```text
90M10S
```

This means:

- 90 bases are aligned.
- 10 bases are soft-clipped.

CIGAR strings are important when interpreting read alignments and variant evidence.

---

## 13. Prepare input FASTQ files for alignment

Before running BWA-MEM, confirm that trimmed FASTQ files are available.

Example:

```text
trimmed/
|
|-- sample_A_R1_trimmed.fastq.gz
|-- sample_A_R2_trimmed.fastq.gz
```

Check the files:

```bash
ls -lh trimmed/
```

Check compressed file integrity:

```bash
gzip -t trimmed/sample_A_R1_trimmed.fastq.gz
gzip -t trimmed/sample_A_R2_trimmed.fastq.gz
```

Confirm that both files belong to the same sample.

Do not accidentally mix FASTQ files from different samples.

---

## 14. Understand read groups

Read groups are metadata tags added to alignment records.

They describe the origin of sequencing reads.

Read group information is important when combining sequencing data from different samples, libraries or sequencing runs.

A read group can contain the following fields:

| Tag | Meaning |
|---|---|
| ID | Read group identifier |
| SM | Sample name |
| LB | Library identifier |
| PL | Sequencing platform |
| PU | Platform unit |

### Example read group

```text
@RG\tID:sample_A\tSM:sample_A\tLB:library_A\tPL:ILLUMINA\tPU:run1
```

### Why are read groups important?

They help downstream tools identify the sample and library associated with each read.

They are also important for certain duplicate-marking and variant-calling workflows.

For this reason, read group information should be added during alignment or through an appropriate downstream processing step.

---

## 15. Run BWA-MEM alignment

Now that the reference genome is indexed and the trimmed FASTQ files are ready, perform alignment.

### Basic paired-end alignment command

```bash
bwa mem \
    reference/GRCh38/GRCh38.fa \
    trimmed/sample_A_R1_trimmed.fastq.gz \
    trimmed/sample_A_R2_trimmed.fastq.gz \
    > alignment/sample_A.sam
```

This command aligns paired-end reads against the reference genome.

### Explanation

| Command | Purpose |
|---|---|
| `bwa mem` | Runs the BWA-MEM algorithm |
| Reference FASTA | Genome used for alignment |
| R1 FASTQ | First read file |
| R2 FASTQ | Second read file |
| `>` | Redirects output |
| `alignment/sample_A.sam` | Output SAM file |

### Add read group information

A practical WES alignment should include appropriate read group metadata.

Use the `-R` option:

```bash
bwa mem \
    -R '@RG\tID:sample_A\tSM:sample_A\tLB:library_A\tPL:ILLUMINA\tPU:run1' \
    reference/GRCh38/GRCh38.fa \
    trimmed/sample_A_R1_trimmed.fastq.gz \
    trimmed/sample_A_R2_trimmed.fastq.gz \
    > alignment/sample_A.sam
```

### Explanation of read group fields

- `ID`: Unique read group identifier.
- `SM`: Biological sample name.
- `LB`: Library identifier.
- `PL`: Sequencing platform.
- `PU`: Platform unit, often representing a sequencing run or lane.

Replace these example values with the correct experimental metadata.

The `ID` should be unique for each read group.

### Use multiple CPU threads

BWA-MEM supports multithreaded processing using `-t`.

Example:

```bash
bwa mem \
    -t 4 \
    -R '@RG\tID:sample_A\tSM:sample_A\tLB:library_A\tPL:ILLUMINA\tPU:run1' \
    reference/GRCh38/GRCh38.fa \
    trimmed/sample_A_R1_trimmed.fastq.gz \
    trimmed/sample_A_R2_trimmed.fastq.gz \
    > alignment/sample_A.sam
```

Here:

```text
-t 4
```

requests four processing threads.

Choose a thread count based on available CPU resources.

---

## 16. Save alignment logs

BWA-MEM reports information about the alignment process to standard error.

Save this information separately from the SAM output.

Example:

```bash
bwa mem \
    -t 4 \
    -R '@RG\tID:sample_A\tSM:sample_A\tLB:library_A\tPL:ILLUMINA\tPU:run1' \
    reference/GRCh38/GRCh38.fa \
    trimmed/sample_A_R1_trimmed.fastq.gz \
    trimmed/sample_A_R2_trimmed.fastq.gz \
    > alignment/sample_A.sam \
    2> logs/sample_A_bwa.log
```

### Explanation

```text
> alignment/sample_A.sam
```

Saves the SAM alignment output.

```text
2> logs/sample_A_bwa.log
```

Saves the diagnostic messages and alignment statistics.

Inspect the log:

```bash
cat logs/sample_A_bwa.log
```

For a long log:

```bash
less logs/sample_A_bwa.log
```

---

## 17. Check alignment output

After alignment, check whether the SAM file was created.

```bash
ls -lh alignment/
```

Inspect the beginning of the SAM file:

```bash
head alignment/sample_A.sam
```

To inspect only the header:

```bash
grep "^@" alignment/sample_A.sam | head
```

To inspect the first alignment records:

```bash
grep -v "^@" alignment/sample_A.sam | head
```

### Check file size

```bash
du -h alignment/sample_A.sam
```

SAM files are text-based and can be large.

For large WES datasets, they can consume substantial disk space.

The next processing stage usually converts SAM to compressed BAM format.

---

## 18. Understanding mapping quality

Mapping quality, abbreviated as MAPQ, is reported in the SAM file.

It describes the confidence that a read has been mapped to the correct genomic location.

A higher mapping quality generally indicates greater confidence in the placement of the read.

However, MAPQ values depend on the aligner and its scoring model.

Do not treat a particular MAPQ value as a universal guarantee of correct alignment.

### Why is mapping quality important?

Low mapping quality can indicate:

- Reads mapping to repetitive genomic regions.
- Reads matching multiple locations.
- Ambiguous alignment.
- Other alignment uncertainty.

Mapping quality is an important metric during alignment quality assessment.

---

## 19. Align multiple WES samples

For a study containing several samples, the alignment process must be repeated for each sample.

Example input:

```text
trimmed/
|
|-- sample_A_R1_trimmed.fastq.gz
|-- sample_A_R2_trimmed.fastq.gz
|
|-- sample_B_R1_trimmed.fastq.gz
|-- sample_B_R2_trimmed.fastq.gz
|
|-- sample_C_R1_trimmed.fastq.gz
|-- sample_C_R2_trimmed.fastq.gz
```

### Example loop

```bash
for r1 in trimmed/*_R1_trimmed.fastq.gz
do
    sample=$(basename "$r1" _R1_trimmed.fastq.gz)
    r2="trimmed/${sample}_R2_trimmed.fastq.gz"

    bwa mem \
        -t 4 \
        -R "@RG\tID:${sample}\tSM:${sample}\tLB:${sample}_library\tPL:ILLUMINA\tPU:run1" \
        reference/GRCh38/GRCh38.fa \
        "$r1" \
        "$r2" \
        > "alignment/${sample}.sam" \
        2> "logs/${sample}_bwa.log"
done
```

### Before running the loop

Check that:

- Every R1 file has a corresponding R2 file.
- All samples use the same intended reference assembly.
- The BWA index files are available.
- Read group metadata are correct.
- Output directories exist.
- Enough disk space is available.

Test the command with one sample before processing the entire dataset.

---

## 20. Reference genome and alignment reproducibility

A reproducible alignment workflow should record all relevant inputs and parameters.

Record:

| Information | Example |
|---|---|
| Organism | Homo sapiens |
| Reference assembly | GRCh38 |
| Reference FASTA | GRCh38.fa |
| Aligner | BWA-MEM |
| Aligner version | Installed BWA version |
| Input R1 | sample_A_R1_trimmed.fastq.gz |
| Input R2 | sample_A_R2_trimmed.fastq.gz |
| Output | sample_A.sam |
| Thread count | 4 |
| Read group | sample_A |
| Date | Date of analysis |

### Why record this information?

It helps:

- Reproduce the analysis.
- Identify differences between runs.
- Troubleshoot unexpected results.
- Track which reference assembly was used.
- Maintain sample-level metadata.

---

## 21. Troubleshooting

| Problem | Possible cause | What to check |
|---|---|---|
| BWA command not found | BWA is not installed | Check `which bwa` |
| Reference file not found | Incorrect FASTA path | Check the reference directory |
| BWA index files missing | Reference was not indexed | Run `bwa index` |
| Indexing fails | Invalid or incomplete FASTA | Check file integrity |
| FASTQ file not found | Incorrect input path | Check `ls trimmed/` |
| Alignment takes a long time | Large dataset or limited CPU resources | Check available CPU and memory |
| SAM file is empty | Alignment failed or command was incorrect | Inspect the BWA log |
| Unexpected chromosome names | Inconsistent reference naming | Inspect FASTA headers |
| Read group errors downstream | Incorrect read group metadata | Check the `-R` string |
| Insufficient disk space | Large SAM output | Run `df -h` |

### Useful commands

Check the current directory:

```bash
pwd
```

Check available disk space:

```bash
df -h
```

Check memory:

```bash
free -h
```

Check BWA:

```bash
bwa
```

Check the reference files:

```bash
ls -lh reference/GRCh38/
```

Check the trimmed FASTQ files:

```bash
ls -lh trimmed/
```

Check alignment output:

```bash
ls -lh alignment/
```

---

## 22. Chapter summary

Reference genome preparation and read alignment are essential stages of WES analysis.

Key points:

- A reference genome provides the coordinate system for genomic analysis.
- GRCh37/hg19 and GRCh38/hg38 are different human reference assemblies.
- FASTA files store reference nucleotide sequences.
- BWA is an aligner used for DNA sequencing data.
- BWA-MEM is commonly used for short-read alignment.
- The reference genome must be indexed before alignment.
- BWA indexing generates `.amb`, `.ann`, `.bwt`, `.pac` and `.sa` files.
- SAMtools can create an additional `.fai` FASTA index.
- BWA-MEM aligns paired-end FASTQ files to the reference genome.
- Read group metadata identify the sample and sequencing library.
- Alignment produces SAM-format output.
- SAM files contain mapping positions, flags, mapping quality and CIGAR information.
- Alignment logs and reference metadata should be preserved.

The next chapter will focus on processing SAM files, converting them to BAM, sorting, indexing, adding or checking read groups, and assessing alignment quality using SAMtools.

---

## 23. Further reading and official documentation

- [BWA documentation and source code](https://github.com/lh3/bwa)
- [NCBI Genome Data Viewer](https://www.ncbi.nlm.nih.gov/genome/gdv/)
- [Genome Reference Consortium](https://www.ncbi.nlm.nih.gov/grc)
- [Ensembl](https://www.ensembl.org/)
- [SAM/BAM format specifications](https://samtools.github.io/hts-specs/)
- [SAMtools documentation](https://www.htslib.org/doc/samtools.html)

---

## 24. Completion checklist

- [ ] Understand the purpose of a reference genome.
- [ ] Distinguish GRCh37/hg19 from GRCh38/hg38.
- [ ] Understand the FASTA format.
- [ ] Create the reference genome directory.
- [ ] Obtain the correct reference genome.
- [ ] Check reference FASTA identifiers.
- [ ] Check BWA installation.
- [ ] Understand BWA-MEM.
- [ ] Generate BWA index files.
- [ ] Understand the difference between BWA and FASTA indexing.
- [ ] Check the trimmed FASTQ files.
- [ ] Understand SAM format.
- [ ] Understand SAM columns and CIGAR strings.
- [ ] Understand read group metadata.
- [ ] Run paired-end alignment using BWA-MEM.
- [ ] Add read group information.
- [ ] Save alignment logs.
- [ ] Inspect SAM output.
- [ ] Record reference and alignment metadata.
- [ ] Prepare SAM files for downstream processing.
