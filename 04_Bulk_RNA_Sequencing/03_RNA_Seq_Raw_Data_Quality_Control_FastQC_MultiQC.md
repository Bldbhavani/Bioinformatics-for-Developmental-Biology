
# 03. RNA-seq Raw Data Quality Control Using FastQC and MultiQC

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why quality control is essential before RNA-seq analysis.
- Understand the quality information stored in FASTQ files.
- Use FastQC to assess raw sequencing reads.
- Understand the major FastQC quality-control modules.
- Interpret pass, warning and fail results.
- Identify potential sequencing quality problems.
- Compare multiple samples using MultiQC.
- Generate and organise FastQC and MultiQC reports.
- Understand when read trimming may be necessary.

---

## 2. What is sequencing quality control?

Sequencing quality control (QC) is the process of evaluating sequencing data to identify technical problems before downstream analysis.

Raw RNA-seq data may contain:

- Low-quality bases.
- Adapter sequences.
- Short reads.
- Unusual nucleotide composition.
- PCR amplification bias.
- Overrepresented sequences.
- Unexpected GC-content distributions.
- Other technical artefacts.

These issues can affect read trimming, alignment, gene quantification and downstream differential expression analysis.

### 2.1 Why is QC important?

Consider an RNA-seq experiment containing six samples.

If one sample contains many low-quality reads, its alignment rate may be lower than that of the other samples.

This may affect:

- The number of reads assigned to genes.
- The reliability of gene expression estimates.
- Comparisons between samples.
- Downstream statistical analysis.

QC helps identify these problems before they influence the final results.

### 2.2 Where does QC fit into the RNA-seq workflow?

```text
Raw sequencing data
        |
        v
FASTQ files
        |
        v
Initial quality control
        |
        v
FastQC reports
        |
        v
MultiQC summary
        |
        v
Interpret quality metrics
        |
        v
Decide whether trimming is needed
        |
        v
Read trimming and filtering
        |
        v
Post-trimming quality control
        |
        v
Reference alignment
```

**Important:** Initial QC is performed before trimming. Post-trimming QC is performed after trimming to assess the processed reads.

---

## 3. Understanding quality scores in FASTQ files

FASTQ files contain nucleotide sequences and their associated base quality scores.

A quality score estimates the probability that a base call is incorrect.

### 3.1 Phred quality score

The Phred quality score is calculated using:

\[
Q = -10\log_{10}(P)
\]

Where:

- \(Q\) = Phred quality score.
- \(P\) = Probability that the base call is incorrect.

### 3.2 Examples of Phred scores

| Phred score | Error probability | Approximate accuracy |
|---:|---:|---:|
| Q10 | 1 in 10 | 90% |
| Q20 | 1 in 100 | 99% |
| Q30 | 1 in 1,000 | 99.9% |
| Q40 | 1 in 10,000 | 99.99% |

Higher Phred scores indicate more reliable base calls.

### 3.3 Quality score interpretation

For example:

- Q10 indicates a relatively high probability of an incorrect base call.
- Q20 indicates approximately 99% base-call accuracy.
- Q30 indicates approximately 99.9% base-call accuracy.

Sequencing quality often decreases towards the ends of reads, depending on the sequencing technology and library.

### 3.4 FASTQ quality-score encoding

FASTQ stores quality scores as characters rather than directly displaying numerical Phred values.

FastQC interprets the quality-score encoding and displays the results in graphical form.

Modern Illumina FASTQ files commonly use Phred+33 encoding.

Do not manually interpret the ASCII characters without confirming the encoding.

---

## 4. Introduction to FastQC

FastQC is a quality-control tool used to assess high-throughput sequencing data.

It provides a set of analytical modules that generate summary statistics and plots for sequencing reads.

FastQC can analyse:

- FASTQ files.
- SAM files.
- BAM files.

It generates an HTML report that can be opened in a web browser.

### 4.1 What does FastQC do?

FastQC examines different characteristics of sequencing data, including:

- Per-base sequence quality.
- Per-sequence quality scores.
- GC content.
- Sequence length.
- Adapter contamination.
- Sequence duplication.
- Overrepresented sequences.
- Other read-level quality metrics.

### 4.2 FastQC output files

A typical FastQC analysis produces:

```text
sample_R1_fastqc.html
sample_R1_fastqc.zip
```

The HTML report contains interactive quality-control graphs and summaries.

The ZIP archive contains the underlying report data, including:

```text
sample_R1_fastqc/
│
├── fastqc_data.txt
├── fastqc_report.html
├── summary.txt
│
└── Images/
```

The exact contents depend on the FastQC version.

### 4.3 FastQC status categories

FastQC assigns one of three status indicators to each module.

| Status | Meaning |
|---|---|
| PASS | The module meets the configured quality thresholds |
| WARN | The module has an unusual result that may require investigation |
| FAIL | The module exceeds a configured warning or failure threshold |

**Important:** A warning or failure does not automatically mean that the sequencing data are unusable.

FastQC uses general thresholds. Some biological samples and library types naturally produce unusual patterns.

Always interpret the plots in the context of the experiment.

---

## 5. The major FastQC modules

FastQC contains several modules that assess different characteristics of sequencing reads.

### 5.1 Basic Statistics

This module provides an overview of the sequencing dataset.

Common metrics include:

- Filename.
- File type.
- Encoding.
- Total sequences.
- Total bases.
- Sequence length.
- Percentage of GC content.

Example:

| Metric | Example |
|---|---|
| Total sequences | 10,000,000 |
| Total bases | 1,500,000,000 |
| Sequence length | 150 bp |
| GC content | 48% |

These are illustrative values.

**Interpretation:**

- Total sequences indicate the number of reads.
- Sequence length describes the read length distribution or fixed read length.
- GC content represents the proportion of guanine and cytosine bases.

The expected values depend on the organism, library preparation and sequencing design.

### 5.2 Per Base Sequence Quality

This module displays the distribution of Phred quality scores at each position along the reads.

The x-axis represents the base position.

The y-axis represents the Phred quality score.

The plot contains:

- Median quality score.
- Interquartile range.
- Whiskers representing the broader distribution.

**Interpretation:**

- High quality across the read indicates reliable base calling.
- A gradual decline towards the 3′ end is common in some sequencing datasets.
- A sharp decline may indicate poor-quality read ends.
- Very low quality across many positions may require investigation.

A common visual expectation is that most base positions should have high quality scores, often around Q30 or above.

However, the appropriate quality threshold depends on the experiment and downstream analysis.

### 5.3 Per Sequence Quality Scores

This module examines the average quality score for each individual read.

The x-axis represents the mean sequence quality score.

The y-axis represents the number of reads.

**Interpretation:**

- A distribution concentrated at higher quality scores is generally desirable.
- A large population of low-quality reads may indicate poor sequencing quality.
- A broad distribution may indicate variability between reads.

This module helps identify whether many complete reads have low average quality.

### 5.4 Per Base Sequence Content

This module displays the percentage of each nucleotide at every base position.

It shows:

- A percentage.
- C percentage.
- G percentage.
- T percentage.

**Interpretation:**

For a relatively unbiased library, nucleotide proportions may become reasonably balanced after the initial positions.

However, RNA-seq libraries can show biological sequence bias.

For example:

- Transcript-specific nucleotide composition.
- Random hexamer priming bias.
- Transcript enrichment.
- Library preparation effects.

Strong differences between nucleotide proportions at the beginning of reads may occur in some RNA-seq libraries.

A warning should therefore be interpreted in the context of the library preparation method.

### 5.5 Per Sequence GC Content

This module compares the observed GC-content distribution of reads with an expected theoretical distribution.

The x-axis represents GC percentage.

The y-axis represents the number of reads.

**Interpretation:**

- A relatively smooth distribution may be expected for many libraries.
- A strongly shifted distribution may indicate unusual sequence composition.
- Multiple peaks may indicate mixed sequence populations or contamination.
- A difference from the theoretical distribution may reflect the biology of the sample or technical effects.

For RNA-seq, the GC distribution of expressed transcripts may differ from the GC distribution of the whole genome.

Do not assume that every deviation indicates contamination.

### 5.6 Per Base N Content

This module displays the percentage of bases that could not be confidently identified.

These bases are represented by `N`.

**Interpretation:**

- Low N content is generally desirable.
- High N content indicates uncertainty in base calling.
- A sudden increase in N content at particular positions may indicate sequencing problems.

A large number of undetermined bases can reduce the usefulness of sequencing reads.

### 5.7 Sequence Length Distribution

This module displays the distribution of read lengths.

The x-axis represents read length.

The y-axis represents the number of reads.

**Interpretation:**

- A narrow peak may indicate a consistent sequencing read length.
- Multiple peaks may indicate different read populations.
- Unexpectedly short reads may indicate trimming, degradation or library preparation issues.

For example, an experiment designed for 150 bp reads may show a peak around 150 bp before trimming.

After trimming, some reads may become shorter.

### 5.8 Sequence Duplication Levels

This module estimates the level of identical sequence duplication.

It displays how frequently identical sequences occur in the dataset.

**Interpretation:**

High duplication may be associated with:

- PCR amplification.
- Highly expressed transcripts.
- Low library complexity.
- Targeted enrichment.
- Other library preparation characteristics.

RNA-seq naturally contains highly expressed transcripts.

Therefore, a high duplication level does not automatically indicate a failed library.

The biological context and other QC metrics must also be considered.

### 5.9 Overrepresented Sequences

This module identifies sequences that occur more frequently than expected.

Possible sources include:

- Adapter sequences.
- Primer sequences.
- Highly abundant transcripts.
- Ribosomal RNA.
- Other biological sequences.
- Contaminating sequences.

**Interpretation:**

If an adapter sequence is detected, adapter trimming may be necessary.

If a sequence matches a highly abundant biological transcript, it may represent genuine biological enrichment rather than contamination.

Investigate the sequence identity before deciding what to do.

### 5.10 Adapter Content

This module identifies the presence of known sequencing adapter sequences.

Adapters are short DNA sequences introduced during library preparation.

They may appear in reads when the sequenced insert is shorter than the read length.

**Interpretation:**

- Low adapter content may be acceptable depending on the library.
- Increasing adapter content towards read ends may indicate read-through into adapter sequences.
- High adapter contamination may require trimming.

Adapter contamination can interfere with read alignment and downstream quantification.

### 5.11 Per Tile Sequence Quality

This module evaluates whether quality differs across sequencing tiles.

It is relevant to sequencing platforms that provide tile-level information.

**Interpretation:**

- Uniform quality across tiles is generally desirable.
- A specific tile with lower quality may indicate a spatial sequencing problem.
- Strong tile-specific quality differences may require investigation.

Not all sequencing technologies provide the same tile information.

### 5.12 Kmer Content

This module examines the occurrence of short sequence patterns called k-mers.

A k-mer is a short nucleotide sequence of a defined length.

**Interpretation:**

Unusual enrichment of specific k-mers may indicate:

- Adapter contamination.
- Priming bias.
- Sequence composition bias.
- Other technical or biological patterns.

A warning does not automatically indicate that the dataset is unusable.

---

## 6. Installing and checking FastQC in Ubuntu

FastQC can be run through a graphical interface or from the command line.

For reproducible analysis, command-line execution is particularly useful.

### 6.1 Check whether FastQC is installed

```bash
which fastqc
```

Check the version:

```bash
fastqc --version
```

If FastQC is installed correctly, the command should return its version.

### 6.2 Install FastQC

On Ubuntu, FastQC may be available through the package manager:

```bash
sudo apt update
```

```bash
sudo apt install fastqc
```

After installation:

```bash
fastqc --version
```

If you need a different release, consult the official FastQC download page.

Official website:

https://www.bioinformatics.babraham.ac.uk/projects/fastqc/

### 6.3 Check Java

FastQC is a Java-based application.

Check whether Java is available:

```bash
java -version
```

If Java is unavailable, install a suitable Java runtime:

```bash
sudo apt install default-jre
```

Check again:

```bash
java -version
```

---

## 7. Running FastQC on one FASTQ file

### 7.1 Create a project directory

If you have already created a project directory in the previous chapter, use that directory.

Otherwise:

```bash
mkdir -p ~/Bulk_RNAseq_Project/{raw_data,quality_control/fastqc}
```

Navigate to the project:

```bash
cd ~/Bulk_RNAseq_Project
```

### 7.2 Place FASTQ files in the raw data directory

Example:

```text
Bulk_RNAseq_Project/
│
├── raw_data/
│   └── sample1_R1.fastq.gz
│
└── quality_control/
    └── fastqc/
```

Use your actual FASTQ file names.

### 7.3 Run FastQC

```bash
fastqc raw_data/sample1_R1.fastq.gz \
    -o quality_control/fastqc
```

Explanation:

| Command | Purpose |
|---|---|
| `fastqc` | Runs FastQC |
| `raw_data/sample1_R1.fastq.gz` | Input FASTQ file |
| `-o` | Specifies the output directory |
| `quality_control/fastqc` | Destination for reports |

### 7.4 Run FastQC quietly

For less terminal output:

```bash
fastqc --quiet raw_data/sample1_R1.fastq.gz \
    -o quality_control/fastqc
```

### 7.5 Check the output files

```bash
ls -lh quality_control/fastqc
```

You should see files similar to:

```text
sample1_R1_fastqc.html
sample1_R1_fastqc.zip
```

### 7.6 Open the HTML report

If you are using Ubuntu with a desktop environment:

```bash
xdg-open quality_control/fastqc/sample1_R1_fastqc.html
```

If you are using WSL without a Linux desktop, you can open the report through Windows using its full path.

For example, from the project directory:

```bash
explorer.exe .
```

Then navigate to:

`quality_control/fastqc/`

Open the HTML report in your browser.

---

## 8. Running FastQC on multiple FASTQ files

An RNA-seq experiment usually contains multiple samples.

FastQC can analyse multiple FASTQ files in a single command.

### 8.1 Run FastQC on all compressed FASTQ files

```bash
fastqc raw_data/*.fastq.gz \
    -o quality_control/fastqc \
    -t 4
```

Explanation:

- `raw_data/*.fastq.gz` selects all compressed FASTQ files in the directory.
- `-o` specifies the output directory.
- `-t 4` uses four threads.

The number of threads should be adjusted according to available computational resources.

### 8.2 Run FastQC on single-end files

```bash
fastqc raw_data/*.fastq.gz \
    -o quality_control/fastqc \
    -t 4
```

### 8.3 Run FastQC on paired-end files

Paired-end data usually contain R1 and R2 files.

Both files should be assessed.

```bash
fastqc raw_data/*_R1.fastq.gz \
    raw_data/*_R2.fastq.gz \
    -o quality_control/fastqc \
    -t 4
```

Alternatively, the wildcard command in section 8.1 can process both read files if they are all stored in the same directory.

### 8.4 Save FastQC logs

```bash
fastqc raw_data/*.fastq.gz \
    -o quality_control/fastqc \
    -t 4 \
    2>&1 | tee logs_fastqc.txt
```

This saves the terminal output in a log file.

---

## 9. Understanding FastQC output files

FastQC produces two important output types.

### 9.1 HTML report

The HTML report is designed for visual inspection.

It contains:

- Basic statistics.
- Quality plots.
- Sequence composition plots.
- Adapter content.
- Duplication information.
- Module status indicators.

Use this report to inspect individual samples.

### 9.2 ZIP archive

The ZIP archive contains machine-readable report information.

For example:

```text
sample1_R1_fastqc.zip
```

Inspect the contents:

```bash
unzip -l quality_control/fastqc/sample1_R1_fastqc.zip
```

Extract the archive:

```bash
unzip quality_control/fastqc/sample1_R1_fastqc.zip \
    -d quality_control/fastqc/
```

The extracted directory contains files such as:

```text
fastqc_data.txt
summary.txt
```

These files can be used by MultiQC.

**Important:** MultiQC can read the FastQC ZIP archive directly. You do not need to extract every archive before running MultiQC.

---

## 10. Interpreting FastQC results

FastQC results should be interpreted collectively rather than by looking at one module in isolation.

### 10.1 Example: good-quality dataset

A dataset may show:

- High per-base sequence quality.
- Low N content.
- Expected read length.
- No substantial adapter contamination.
- Reasonable GC-content distribution.
- No unexpected overrepresented sequences.

This generally suggests that the reads are suitable for further evaluation and processing.

### 10.2 Example: adapter contamination

Suppose the Adapter Content module shows a clear increase towards the end of reads.

Possible explanation:

- Sequencing continued beyond the biological insert.
- Adapter sequences were included in the reads.

Possible next step:

- Identify the adapter sequence.
- Select an appropriate trimming tool.
- Remove adapter contamination.
- Run FastQC again.

### 10.3 Example: declining base quality

Suppose the Per Base Sequence Quality plot shows a decline towards the 3′ end.

Possible explanation:

- Reduced base-calling accuracy towards the end of reads.

Possible next step:

- Assess the extent of the quality decline.
- Consider quality trimming if justified.
- Evaluate read length after trimming.
- Check post-trimming quality.

### 10.4 Example: unusual GC content

Suppose the Per Sequence GC Content plot contains an unexpected second peak.

Possible explanations:

- Contamination.
- Mixed biological material.
- Highly abundant transcript populations.
- Library preparation bias.

Possible next step:

- Investigate overrepresented sequences.
- Compare the distribution with expected sample characteristics.
- Check other QC metrics.
- Investigate potential contamination before deciding whether to exclude a sample.

### 10.5 Example: high duplication

High duplication may occur because of:

- Highly expressed transcripts.
- PCR amplification.
- Low library complexity.

Possible next step:

- Review the library preparation protocol.
- Examine expression composition.
- Compare duplication levels across samples.
- Avoid automatically removing duplicate reads from RNA-seq data.

---

## 11. Introduction to MultiQC

MultiQC is a tool that collects quality-control results from multiple bioinformatics tools and generates a combined report.

It is especially useful for experiments containing multiple sequencing samples.

### 11.1 Why use MultiQC?

Consider an experiment with 20 RNA-seq samples.

Running FastQC generates individual reports for each file.

Opening and comparing 20 separate reports can be time-consuming.

MultiQC combines supported results into one report.

### 11.2 What does MultiQC provide?

MultiQC can provide:

- A general statistics table.
- Sample-level comparisons.
- FastQC quality summaries.
- Adapter content comparisons.
- GC-content comparisons.
- Read-count summaries.
- Results from other supported tools.

MultiQC can also collect results from later stages of the workflow, such as read trimming and alignment.

### 11.3 MultiQC workflow

```text
FASTQ files
     |
     v
FastQC
     |
     v
Individual FastQC reports
     |
     v
MultiQC
     |
     v
Combined HTML report
     |
     v
Compare samples
```

---

## 12. Installing and checking MultiQC

MultiQC is a Python-based tool.

A separate Python environment is recommended to avoid conflicts with other software dependencies.

### 12.1 Check Python

```bash
python3 --version
```

### 12.2 Create a virtual environment

```bash
python3 -m venv ~/multiqc_env
```

Activate it:

```bash
source ~/multiqc_env/bin/activate
```

### 12.3 Install MultiQC

```bash
python -m pip install --upgrade pip
```

```bash
python -m pip install multiqc
```

### 12.4 Check the installation

```bash
multiqc --version
```

When you finish working, deactivate the environment:

```bash
deactivate
```

To use MultiQC again:

```bash
source ~/multiqc_env/bin/activate
```

---

## 13. Running MultiQC

### 13.1 Navigate to the project directory

```bash
cd ~/Bulk_RNAseq_Project
```

### 13.2 Run MultiQC on FastQC output

```bash
multiqc quality_control/fastqc \
    -o quality_control/multiqc
```

Explanation:

| Command | Purpose |
|---|---|
| `multiqc` | Runs MultiQC |
| `quality_control/fastqc` | Directory containing FastQC reports |
| `-o` | Specifies the output directory |
| `quality_control/multiqc` | Destination for the combined report |

### 13.3 Expected output

MultiQC generally creates:

```text
quality_control/
│
├── fastqc/
│   ├── sample1_R1_fastqc.html
│   ├── sample1_R1_fastqc.zip
│   ├── sample2_R1_fastqc.html
│   └── sample2_R1_fastqc.zip
│
└── multiqc/
    ├── multiqc_report.html
    └── multiqc_data/
```

The `multiqc_data/` directory contains parsed summary information.

### 13.4 Open the MultiQC report

If you are using a Linux desktop:

```bash
xdg-open quality_control/multiqc/multiqc_report.html
```

If you are using WSL:

```bash
explorer.exe .
```

Navigate to the report and open it in your Windows browser.

### 13.5 Run MultiQC on the whole project

MultiQC can scan a directory and its subdirectories for recognised reports.

For example:

```bash
multiqc . -o reports/multiqc
```

Run this from the project directory only when you want to scan the whole project.

For an initial FastQC summary, scanning the FastQC output directory is more targeted.

---

## 14. Interpreting the MultiQC report

### 14.1 General Statistics

The General Statistics section summarises important metrics across samples.

Depending on the available reports, it may contain:

- Total sequences.
- GC content.
- Sequence length.
- Duplicate percentage.
- Other tool-specific statistics.

Use this section to identify samples with values that differ substantially from the others.

### 14.2 FastQC sections

MultiQC provides comparative sections for the FastQC modules.

For example:

- Per base sequence quality.
- Per sequence quality scores.
- Per sequence GC content.
- Sequence duplication levels.
- Adapter content.
- Overrepresented sequences.

These sections help identify whether a quality issue affects one sample or multiple samples.

### 14.3 Compare R1 and R2

For paired-end sequencing, inspect forward and reverse reads separately.

R1 and R2 may show different quality patterns.

For example:

- R1 may have consistently high quality.
- R2 may show a stronger decline towards the read end.

This can happen depending on the sequencing run and library.

Do not assume that R1 and R2 have identical quality.

### 14.4 Identify outlier samples

An outlier sample may show:

- Lower sequence quality.
- Unusually low read counts.
- Different GC-content distribution.
- Higher adapter content.
- Unusual duplication.
- Other deviations from the remaining samples.

An outlier should be investigated, not automatically removed.

Check sample metadata, library preparation and experimental conditions before making decisions.

---

## 15. Comparing raw and trimmed reads

Quality control should be performed both before and after trimming.

### 15.1 Initial QC

Run FastQC on raw FASTQ files.

This identifies:

- Initial read quality.
- Adapter contamination.
- Sequence composition.
- Read-length distribution.
- Other sequencing characteristics.

### 15.2 Trimming

If the QC results and experimental requirements justify trimming, use a suitable tool.

Examples:

- Cutadapt.
- Trimmomatic.
- fastp.

The choice depends on the analysis and library preparation.

### 15.3 Post-trimming QC

Run FastQC again on the trimmed FASTQ files.

Compare:

| Metric | Raw reads | Trimmed reads |
|---|---|---|
| Adapter content | May be present | Should be reduced if adapters were correctly identified |
| Base quality | May decline towards read ends | May improve after quality trimming |
| Read length | Original length | May become shorter |
| Read count | Original read count | May decrease if reads are filtered out |
| N content | Original level | May change depending on filtering |

### 15.4 Important interpretation

Trimming is not automatically beneficial.

Excessive trimming may:

- Shorten reads unnecessarily.
- Remove useful sequence information.
- Reduce the number of usable reads.
- Make alignment more difficult.

The goal is to remove problematic sequence where justified while retaining useful biological information.

---

## 16. Common FastQC and MultiQC problems

| Problem | Possible reason | What to check |
|---|---|---|
| `fastqc: command not found` | FastQC is not installed or PATH is incorrect | Check installation and executable location |
| Java error | Java runtime is missing or incompatible | Check `java -version` |
| FastQC output directory does not exist | Incorrect output path | Create the directory with `mkdir -p` |
| FastQC cannot open input file | Incorrect file path or permissions | Check `ls` and file permissions |
| MultiQC finds no reports | Incorrect search directory or missing FastQC outputs | Check the FastQC report directory |
| MultiQC command not found | MultiQC environment is not activated | Activate the Python environment |
| HTML report does not open | Incorrect file path or browser issue | Check report existence and use `explorer.exe` in WSL |
| One sample has unusual QC results | Biological or technical variation | Compare metadata and individual FastQC plots |
| R1 and R2 have different quality | Read-direction-specific sequencing quality | Evaluate each read file separately |
| Many FastQC warnings | General thresholds may not fit the library | Interpret the underlying plots and experiment |

---

## 17. Practical QC checklist

### Before FastQC

- [ ] FASTQ files are available.
- [ ] File names are correct.
- [ ] Sample identities are documented.
- [ ] R1 and R2 relationships are known.
- [ ] Raw FASTQ files are preserved.

### FastQC

- [ ] FastQC is installed.
- [ ] Version is recorded.
- [ ] All relevant FASTQ files are analysed.
- [ ] HTML reports are generated.
- [ ] ZIP archives are retained.
- [ ] Major quality-control modules are reviewed.

### MultiQC

- [ ] MultiQC is installed.
- [ ] FastQC output directory is correct.
- [ ] Combined HTML report is generated.
- [ ] General Statistics are reviewed.
- [ ] R1 and R2 are compared.
- [ ] Potential outlier samples are investigated.

### Before trimming

- [ ] Adapter contamination is assessed.
- [ ] Base quality is reviewed.
- [ ] Read-length distribution is reviewed.
- [ ] GC-content patterns are investigated.
- [ ] Trimming is justified by the data and protocol.

---

## 18. Key takeaways

- Quality control is an essential step before downstream RNA-seq analysis.
- FASTQ files contain nucleotide sequences and base quality scores.
- Phred scores describe the probability of incorrect base calls.
- FastQC provides modular quality-control reports.
- PASS, WARN and FAIL indicators should be interpreted in biological context.
- Adapter contamination, low-quality bases and unusual sequence composition may affect downstream analysis.
- High duplication is not automatically evidence of poor RNA-seq quality.
- MultiQC combines results from multiple samples and tools into one report.
- Paired-end R1 and R2 files should both be assessed.
- Initial and post-trimming QC provide complementary information.
- Trimming should be guided by the actual quality-control findings.

---

## 19. References and further reading

1. FastQC: A Quality Control Tool for High Throughput Sequence Data.  
   https://www.bioinformatics.babraham.ac.uk/projects/fastqc/

2. FastQC documentation and example reports.  
   https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/

3. MultiQC documentation.  
   https://docs.seqera.io/multiqc/

4. MultiQC FastQC module documentation.  
   https://docs.seqera.io/multiqc/modules/fastqc/

5. MultiQC: Aggregate results from bioinformatics analyses across many samples.  
   https://github.com/MultiQC/MultiQC

6. Babraham Bioinformatics sequencing quality-control training.  
   https://www.bioinformatics.babraham.ac.uk/training/

---

**End of Chapter 03**
