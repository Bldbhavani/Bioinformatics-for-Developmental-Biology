
# 05. Alternative Splicing Event Detection Using rMATS

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain the purpose of rMATS in alternative splicing analysis.
- Understand the five major alternative splicing event types.
- Distinguish exon inclusion from exon skipping.
- Understand Percent Spliced In (PSI).
- Understand how rMATS uses junction and exon-body read evidence.
- Prepare sample input files for rMATS.
- Run rMATS using STAR-generated BAM files.
- Understand the JC and JCEC counting methods.
- Interpret rMATS output files.
- Identify significant alternative splicing events using FDR.
- Interpret inclusion levels and inclusion level differences.
- Visualise and investigate candidate splicing events.
- Understand the limitations of event-level splicing analysis.

---

## 2. Introduction to rMATS

rMATS stands for replicated Multivariate Analysis of Transcript Splicing.

It is a computational tool used to identify and quantify alternative splicing events between two groups of RNA-seq samples.

It is designed to analyse RNA-seq data with biological replicates.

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

rMATS compares the splicing patterns between the two groups and identifies events that show evidence of differential splicing.

### 2.1 Why use rMATS?

A gene may produce different transcript structures through alternative splicing.

For example, one condition may favour the inclusion of an exon, whereas another condition may favour its exclusion.

rMATS helps identify these changes by examining reads that support the alternative splicing patterns.

It can detect five major classes of alternative splicing events:

1. Skipped exon (SE).
2. Alternative 5′ splice site (A5SS).
3. Alternative 3′ splice site (A3SS).
4. Mutually exclusive exons (MXE).
5. Retained intron (RI).

### 2.2 Main research question

rMATS addresses the question:

"Which alternative splicing events show changes in inclusion levels between two experimental conditions?"

It is therefore an event-level alternative splicing analysis tool.

---

## 3. Understand the five alternative splicing events

Before analysing rMATS results, it is important to understand the biological meaning of each event.

### 3.1 Skipped exon (SE)

Skipped exon is also called exon skipping or cassette exon splicing.

It occurs when an exon is either included in or excluded from a mature transcript.

Example:

```text
Transcript 1:

Exon 1 -------- Exon 2 -------- Exon 3


Transcript 2:

Exon 1 ------------------------ Exon 3
```

In Transcript 1, Exon 2 is included.

In Transcript 2, Exon 2 is skipped.

rMATS examines reads supporting both patterns.

**Biological significance:**

Exon skipping may:

- Remove a protein-coding region.
- Change the reading frame.
- Alter protein domains.
- Introduce a premature termination codon.
- Affect transcript stability.

### 3.2 Alternative 5′ splice site (A5SS)

An alternative 5′ splice site occurs when different donor splice sites are used at the 5′ end of an intron.

This can change the length of the upstream exon.

Example:

```text
Longer exon:

Exon 1 ----------------
                       |
                       Intron


Shorter exon:

Exon 1 -----------
                  |
                  Intron
```

The two transcripts use different 5′ splice-site positions.

**Biological significance:**

Alternative 5′ splice-site selection can change the sequence of an exon and potentially affect protein structure or function.

### 3.3 Alternative 3′ splice site (A3SS)

An alternative 3′ splice site occurs when different acceptor splice sites are used at the 3′ end of an intron.

This changes the length of the downstream exon.

Example:

```text
Longer exon:

        ---------------- Exon 2
        |
      Intron


Shorter exon:

              --------- Exon 2
              |
            Intron
```

The transcripts use different 3′ splice-site positions.

**Biological significance:**

Alternative 3′ splice-site usage can alter amino acid sequences and regulatory regions.

### 3.4 Mutually exclusive exons (MXE)

Mutually exclusive exons occur when one of two alternative exons is included in a transcript, but both are not normally included together.

Example:

```text
Transcript 1:

Exon 1 -------- Exon 2A -------- Exon 3


Transcript 2:

Exon 1 -------- Exon 2B -------- Exon 3
```

Exon 2A and Exon 2B represent alternative choices.

**Biological significance:**

Mutually exclusive exons can generate proteins with different structural or functional properties.

### 3.5 Retained intron (RI)

Intron retention occurs when an intronic region remains in the mature RNA rather than being completely removed.

Example:

```text
Normally spliced transcript:

Exon 1 ---------------- Exon 2


Retained intron transcript:

Exon 1 -------- Intron -------- Exon 2
```

**Biological significance:**

Intron retention may:

- Introduce premature stop codons.
- Affect transcript stability.
- Lead to nonsense-mediated decay.
- Alter nuclear retention or export.
- Regulate gene expression.

Not every intron-containing RNA represents a biologically regulated intron-retention event. Incomplete RNA processing and technical artefacts can also produce intronic reads.

### 3.6 Summary of the five event types

| Event | Full name | Main change |
|---|---|---|
| SE | Skipped exon | Exon included or skipped |
| A5SS | Alternative 5′ splice site | Alternative donor site |
| A3SS | Alternative 3′ splice site | Alternative acceptor site |
| MXE | Mutually exclusive exons | Alternative exon choice |
| RI | Retained intron | Intron retained or removed |

---

## 4. Understand PSI: Percent Spliced In

One of the most important concepts in alternative splicing analysis is PSI.

PSI stands for Percent Spliced In.

It describes the proportion of transcripts or supporting read evidence associated with inclusion of a particular splicing event.

It is commonly represented as a value between 0 and 1.

For example:

- PSI = 0.9: High inclusion.
- PSI = 0.5: Intermediate inclusion.
- PSI = 0.1: Low inclusion.

These values are illustrative.

### 4.1 Basic interpretation

Consider a cassette exon.

There are two possible outcomes:

1. The exon is included.
2. The exon is skipped.

The PSI value describes the relative inclusion level.

A simplified expression is:

\[
PSI = \frac{\text{Inclusion evidence}}{\text{Inclusion evidence}+\text{Skipping evidence}}
\]

In rMATS, inclusion and skipping evidence are based on the event-specific read counts and effective form lengths.

The calculation is therefore more detailed than simply dividing raw inclusion counts by the sum of raw inclusion and skipping counts.

### 4.2 Example

Suppose a cassette exon has the following inclusion levels:

| Sample | PSI |
|---|---:|
| Control_1 | 0.80 |
| Control_2 | 0.75 |
| Control_3 | 0.85 |
| Treated_1 | 0.30 |
| Treated_2 | 0.35 |
| Treated_3 | 0.25 |

The control group has relatively high exon inclusion.

The treated group has relatively low exon inclusion.

This suggests that the exon is more frequently skipped in the treated group.

These values are hypothetical and are used only to explain PSI.

### 4.3 Delta PSI

Delta PSI represents the difference in inclusion level between two conditions.

In rMATS:

\[
\Delta PSI = \overline{PSI}_{Group1} - \overline{PSI}_{Group2}
\]

For the example above:

- Average Control PSI = 0.80.
- Average Treated PSI = 0.30.

Therefore:

\[
\Delta PSI = 0.80 - 0.30 = 0.50
\]

A positive value indicates greater inclusion in Group 1.

A negative value indicates greater inclusion in Group 2.

### Important

The direction of delta PSI depends on the order in which the sample groups are supplied to rMATS.

Always document which condition was supplied as sample 1 and which was supplied as sample 2.

---

## 5. How rMATS detects alternative splicing

rMATS analyses RNA-seq alignment information and identifies evidence supporting alternative splicing events.

It uses two main categories of read evidence.

### 5.1 Junction counts

Junction reads span exon-exon boundaries.

They provide evidence about how exons are connected.

Example:

```text
Exon 1 -------- Exon 2

Junction read:
       [----------------]
```

For exon skipping, junction reads may support:

- Upstream exon to target exon.
- Target exon to downstream exon.
- Upstream exon directly to downstream exon.

The combination of these reads helps distinguish inclusion from skipping.

### 5.2 Exon-body counts

Exon-body reads align within an exon rather than spanning an exon-exon junction.

They provide additional evidence about exon inclusion.

### 5.3 Why are both types useful?

Junction reads provide direct evidence of exon connections.

Exon-body reads provide additional evidence about the presence of the exon.

rMATS offers two counting methods that use these evidence types differently.

---

## 6. JC and JCEC counting methods

rMATS produces results using two counting approaches:

- JC: Junction Counts.
- JCEC: Junction Counts and Exon Counts.

### 6.1 JC: Junction Counts

JC uses reads that span the splice junctions defining the alternative splicing event.

For a skipped exon:

```text
Inclusion:

Exon 1 -------- Exon 2 -------- Exon 3

Skipping:

Exon 1 ------------------------ Exon 3
```

JC uses reads supporting the relevant exon-exon junctions.

### 6.2 JCEC: Junction Counts and Exon Counts

JCEC uses:

- Junction-spanning reads.
- Reads mapping within the relevant exon regions.

This provides additional evidence compared with junction-only counting.

### 6.3 Comparison

| Feature | JC | JCEC |
|---|---|---|
| Junction reads | Yes | Yes |
| Exon-body reads | No | Yes |
| Evidence | Junction support | Junction and exon support |
| Output | `.MATS.JC.txt` | `.MATS.JCEC.txt` |

### Which should be used?

Both outputs are useful.

JC provides evidence based on splice-junction reads.

JCEC incorporates additional exon-body evidence.

Results may differ because the two methods use different read-counting information.

Do not assume that one method must always produce more significant events.

---

## 7. Input files required

rMATS can accept FASTQ files or previously aligned BAM files.

In this handbook, we will use BAM files generated by STAR in Chapter 03.

### Main inputs

| Input | Purpose |
|---|---|
| BAM files | RNA-seq alignment data |
| BAM index | Efficient access to alignment records |
| GTF annotation | Gene and transcript structures |
| Sample 1 list | BAM files belonging to condition 1 |
| Sample 2 list | BAM files belonging to condition 2 |
| Read length | Sequencing read length |
| Library type | Strandedness information |

### Important

The BAM files and GTF annotation must correspond to the same reference genome assembly.

The BAM files must also meet the input requirements of the installed rMATS version.

### 7.1 Example experiment

Suppose we have:

```text
Control:
Control_1.bam
Control_2.bam
Control_3.bam

Treated:
Treated_1.bam
Treated_2.bam
Treated_3.bam
```

Each BAM file represents one biological replicate.

Do not combine biological replicates into one BAM file for this comparison.

---

## 8. Install rMATS-turbo

The commonly used implementation is rMATS-turbo.

Official repository:

https://github.com/Xinglab/rmats-turbo

### 8.1 Recommended installation approach

rMATS has software dependencies and is commonly installed using Conda.

Create a dedicated environment:

```bash
conda create -n rmats python=3.10
```

Activate it:

```bash
conda activate rmats
```

Install rMATS-turbo using the installation instructions for the selected release in the official repository.

The exact installation command and dependencies can change between releases.

### 8.2 Verify installation

Move to the rMATS installation directory.

Check the available command-line options:

```bash
python rmats.py --help
```

Check the version:

```bash
python rmats.py --version
```

Record the installed version for reproducibility.

### Important

Use the same rMATS version for the complete comparison.

Do not mix intermediate files generated by different versions unless the documentation explicitly supports that workflow.

---

## 9. Prepare the rMATS project directory

Move to the main project directory:

```bash
cd ~/Alternative_Splicing_Analysis
```

Create the rMATS directories:

```bash
mkdir -p rmats/input
mkdir -p rmats/output
mkdir -p rmats/tmp
mkdir -p rmats/logs
```

Suggested structure:

```text
Alternative_Splicing_Analysis/
|
|-- alignment/
|
|-- reference/
|
|-- rmats/
    |
    |-- input/
    |-- output/
    |-- tmp/
    |-- logs/
```

The output directory will contain the final alternative splicing results.

The temporary directory stores intermediate files generated during analysis.

---

## 10. Prepare sample input files

rMATS requires text files listing the BAM files belonging to each condition.

### 10.1 Create the control sample file

Create:

```text
rmats/input/control_bams.txt
```

Contents:

```text
/home/bhavani/Alternative_Splicing_Analysis/alignment/Control_1/Control_1_Aligned.sortedByCoord.out.bam,/home/bhavani/Alternative_Splicing_Analysis/alignment/Control_2/Control_2_Aligned.sortedByCoord.out.bam,/home/bhavani/Alternative_Splicing_Analysis/alignment/Control_3/Control_3_Aligned.sortedByCoord.out.bam
```

All replicate BAM paths are separated by commas.

### 10.2 Create the treated sample file

Create:

```text
rmats/input/treated_bams.txt
```

Contents:

```text
/home/bhavani/Alternative_Splicing_Analysis/alignment/Treated_1/Treated_1_Aligned.sortedByCoord.out.bam,/home/bhavani/Alternative_Splicing_Analysis/alignment/Treated_2/Treated_2_Aligned.sortedByCoord.out.bam,/home/bhavani/Alternative_Splicing_Analysis/alignment/Treated_3/Treated_3_Aligned.sortedByCoord.out.bam
```

### Important formatting rules

- Separate replicate BAM paths using commas.
- Do not separate BAM paths using colons.
- Use full paths consistently.
- Keep all replicates belonging to the same condition in the same file.
- Do not add sample names or column headers.
- Do not accidentally include spaces within file paths.

### 10.3 Check the files

```bash
cat rmats/input/control_bams.txt
cat rmats/input/treated_bams.txt
```

Check that all listed BAM files exist.

Example:

```bash
while IFS=',' read -ra files
do
    for file in "${files[@]}"
    do
        if [ -f "$file" ]; then
            echo "FOUND: $file"
        else
            echo "MISSING: $file"
        fi
    done
done < rmats/input/control_bams.txt
```

Repeat for the treated group.

---

## 11. Check BAM files and reference annotation

Before running rMATS, verify that the BAM files and GTF annotation are ready.

### 11.1 Check BAM files

```bash
samtools quickcheck -v \
alignment/Control_1/Control_1_Aligned.sortedByCoord.out.bam
```

Repeat for all samples.

### 11.2 Check BAM indexes

```bash
ls alignment/Control_1/*.bai
```

Although a BAM index is useful for general alignment inspection, rMATS primarily processes the BAM alignment records for its analysis.

### 11.3 Check the GTF file

```bash
ls -lh reference/annotation.gtf
```

Inspect the first few lines:

```bash
head reference/annotation.gtf
```

Confirm that:

- The annotation is in GTF format.
- The genome assembly matches the STAR alignment reference.
- Gene and transcript identifiers are present.
- Exon annotations are available.

### 11.4 Check read length

The read length supplied to rMATS must reflect the sequencing data.

For example:

- 75 bp reads: `--readLength 75`
- 100 bp reads: `--readLength 100`
- 150 bp reads: `--readLength 150`

If trimming produced variable read lengths, consult the installed version's documentation and use the variable-read-length option when appropriate.

Do not assume that every read remains at the original sequencing length after trimming.

---

## 12. Understand library type

rMATS needs information about the RNA-seq library strandedness.

The `--libType` parameter accepts:

| Option | Meaning |
|---|---|
| `fr-unstranded` | Unstranded library |
| `fr-firststrand` | First-strand stranded library |
| `fr-secondstrand` | Second-strand stranded library |

The correct setting depends on the library preparation protocol.

### Why does strandedness matter?

Stranded RNA-seq preserves information about the original RNA strand.

This helps distinguish transcripts from genes that overlap on opposite strands.

Incorrect strandedness settings can affect read assignment and alternative splicing detection.

### Important

Do not automatically select `fr-unstranded`.

Check the library preparation protocol or use an appropriate strandedness assessment.

---

## 13. Run rMATS using BAM files

Once the input files are prepared, run rMATS.

The following command assumes:

- Paired-end sequencing.
- Three biological replicates per condition.
- STAR-generated BAM files.
- A compatible GTF annotation.
- Unstranded library preparation.
- Uniform 100 bp read length.

Adjust these values according to the actual experiment.

### 13.1 Main command

```bash
python rmats.py \
--b1 rmats/input/control_bams.txt \
--b2 rmats/input/treated_bams.txt \
--gtf reference/annotation.gtf \
--od rmats/output \
--tmp rmats/tmp \
-t paired \
--readLength 100 \
--nthread 8 \
--libType fr-unstranded
```

### 13.2 Explanation of parameters

| Parameter | Meaning |
|---|---|
| `--b1` | BAM file list for sample group 1 |
| `--b2` | BAM file list for sample group 2 |
| `--gtf` | Gene annotation file |
| `--od` | Final output directory |
| `--tmp` | Temporary working directory |
| `-t paired` | Paired-end sequencing |
| `--readLength` | Read length |
| `--nthread` | Number of processing threads |
| `--libType` | RNA-seq library strandedness |

### 13.3 Variable read lengths

If reads have variable lengths, use the option supported by the installed version:

```bash
--variable-read-length
```

For example:

```bash
python rmats.py \
--b1 rmats/input/control_bams.txt \
--b2 rmats/input/treated_bams.txt \
--gtf reference/annotation.gtf \
--od rmats/output \
--tmp rmats/tmp \
-t paired \
--readLength 100 \
--variable-read-length \
--nthread 8 \
--libType fr-unstranded
```

The supplied `--readLength` value must still be appropriate for the data and the installed rMATS version.

### 13.4 Soft and hard clipping

By default, rMATS may exclude alignments containing soft or hard clipping.

The option:

```bash
--allow-clipping
```

allows clipped alignments to be used.

Use it only after considering how the alignments were generated and whether clipped reads should contribute to the analysis.

For STAR-generated BAM files, inspect the alignment behaviour and the rMATS documentation before deciding.

### Important

Do not add every optional parameter automatically.

Use only the settings required by the actual sequencing data and experimental design.

---

## 14. Understand the rMATS workflow

rMATS performs two main computational stages.

### Prep stage

The prep stage processes the BAM files and creates intermediate information for each sample.

It prepares the read evidence needed for event detection and counting.

### Post stage

The post stage combines the intermediate information, identifies and counts alternative splicing events, and performs statistical comparisons.

### Combined workflow

For smaller datasets, rMATS can run both stages together.

The default workflow is generally:

```text
BAM files
    |
    v
Prep stage
    |
    v
Intermediate .rmats files
    |
    v
Post stage
    |
    v
Event detection and counting
    |
    v
Statistical analysis
    |
    v
Final output files
```

### Separate execution

For larger datasets or cluster-based workflows, prep and post can be performed separately.

This allows samples to be processed independently before combining their intermediate results.

The separate workflow is an advanced option and is not necessary for the basic analysis in this chapter.

---

## 15. Understand rMATS output files

After successful execution, inspect the output directory:

```bash
ls rmats/output/
```

rMATS produces separate output files for the five event classes.

### 15.1 Main output files

| Event | JC output | JCEC output |
|---|---|---|
| Skipped exon | SE.MATS.JC.txt | SE.MATS.JCEC.txt |
| Alternative 5′ splice site | A5SS.MATS.JC.txt | A5SS.MATS.JCEC.txt |
| Alternative 3′ splice site | A3SS.MATS.JC.txt | A3SS.MATS.JCEC.txt |
| Mutually exclusive exons | MXE.MATS.JC.txt | MXE.MATS.JCEC.txt |
| Retained intron | RI.MATS.JC.txt | RI.MATS.JCEC.txt |

These files contain event-level counts and statistical results.

### 15.2 Other important output files

| File | Purpose |
|---|---|
| `fromGTF.SE.txt` | Identified skipped-exon events |
| `fromGTF.A5SS.txt` | Identified alternative 5′ splice-site events |
| `fromGTF.A3SS.txt` | Identified alternative 3′ splice-site events |
| `fromGTF.MXE.txt` | Identified mutually exclusive exon events |
| `fromGTF.RI.txt` | Identified retained-intron events |
| `summary.txt` | Summary of detected and significant events |

Additional files may be generated depending on the rMATS version and options.

### 15.3 Inspect the summary

```bash
cat rmats/output/summary.txt
```

The summary provides an overview of the event counts and significant events.

The default significance criterion in the summary is generally based on FDR ≤ 0.05.

The exact summary structure can vary by version.

---

## 16. Understand the rMATS result columns

Open an output file:

```bash
head rmats/output/SE.MATS.JC.txt
```

The result files contain information about the event, supporting reads and statistical significance.

### 16.1 Important columns

| Column | Meaning |
|---|---|
| `ID` | Unique event identifier |
| `GeneID` | Gene identifier |
| `geneSymbol` | Gene symbol, when available |
| `chr` | Chromosome |
| `strand` | Gene strand |
| `IJC_SAMPLE_1` | Inclusion junction counts for group 1 |
| `SJC_SAMPLE_1` | Skipping junction counts for group 1 |
| `IJC_SAMPLE_2` | Inclusion junction counts for group 2 |
| `SJC_SAMPLE_2` | Skipping junction counts for group 2 |
| `IncFormLen` | Effective inclusion-form length |
| `SkipFormLen` | Effective skipping-form length |
| `PValue` | Statistical p-value |
| `FDR` | False discovery rate |
| `IncLevel1` | Inclusion levels for group 1 |
| `IncLevel2` | Inclusion levels for group 2 |
| `IncLevelDifference` | Mean inclusion level difference |

The exact columns depend on the event type and counting method.

### 16.2 Inclusion junction counts

`IJC_SAMPLE_1` and `IJC_SAMPLE_2` contain the inclusion-supporting junction counts for the corresponding samples.

The values for biological replicates are generally separated by commas.

### 16.3 Skipping junction counts

`SJC_SAMPLE_1` and `SJC_SAMPLE_2` contain skipping-supporting junction counts.

These counts provide evidence for the alternative splicing pattern.

### 16.4 Inclusion levels

`IncLevel1` and `IncLevel2` describe the inclusion levels estimated for individual replicates in the two groups.

Example:

```text
IncLevel1:
0.80,0.75,0.85

IncLevel2:
0.30,0.35,0.25
```

These are hypothetical values.

They indicate greater exon inclusion in group 1 than group 2.

### 16.5 Inclusion level difference

The `IncLevelDifference` column represents:

```text
Average inclusion level in group 1
-
Average inclusion level in group 2
```

Example:

```text
Group 1 mean PSI = 0.80
Group 2 mean PSI = 0.30

IncLevelDifference = 0.50
```

A positive difference indicates higher inclusion in group 1.

A negative difference indicates higher inclusion in group 2.

Always check the order of the input groups before interpreting the direction.

---

## 17. Filter significant alternative splicing events

rMATS reports p-values and false discovery rates.

Because many events are tested, multiple-testing correction is important.

### 17.1 What is FDR?

FDR stands for False Discovery Rate.

It estimates the expected proportion of false discoveries among the events declared significant, under the assumptions of the statistical procedure.

The Benjamini-Hochberg approach is commonly used for multiple-testing correction.

### 17.2 Common significance threshold

A commonly used threshold is:

```text
FDR < 0.05
```

However, the significance threshold should be selected and reported according to the study.

### 17.3 Filter significant SE events using Python

For example, use Python with pandas to filter skipped-exon events.

Create a script:

```text
scripts/filter_rmats.py
```

Code:

```python
import pandas as pd

# Load skipped exon results
df = pd.read_csv(
    "rmats/output/SE.MATS.JC.txt",
    sep="\t"
)

# Filter significant events
significant = df[
    (df["FDR"] < 0.05) &
    (df["FDR"].notna())
].copy()

# Save results
significant.to_csv(
    "rmats/output/SE_significant_events.csv",
    index=False
)

print("Total events:", len(df))
print("Significant events:", len(significant))
```

Run:

```bash
python scripts/filter_rmats.py
```

This script filters the SE JC output.

Repeat the process for other event types and for JCEC outputs when required.

### 17.4 Add a delta PSI filter

Researchers may also apply a minimum absolute inclusion-level difference.

For example:

```python
significant = df[
    (df["FDR"] < 0.05) &
    (df["FDR"].notna()) &
    (df["IncLevelDifference"].abs() >= 0.10)
].copy()
```

This example selects events with:

- FDR below 0.05.
- Absolute inclusion-level difference of at least 0.10.

The delta PSI threshold is a user-defined filtering choice, not a universal rMATS significance rule.

A statistical result and a biologically meaningful effect size are related but distinct concepts.

---

## 18. Analyse all five event types

The same general filtering approach can be applied to the five rMATS event classes.

Example file names:

```text
SE.MATS.JC.txt
A5SS.MATS.JC.txt
A3SS.MATS.JC.txt
MXE.MATS.JC.txt
RI.MATS.JC.txt
```

### 18.1 Python script for all event types

```python
import pandas as pd
from pathlib import Path

input_dir = Path("rmats/output")
output_dir = Path("rmats/output/significant")

output_dir.mkdir(
    parents=True,
    exist_ok=True
)

event_types = [
    "SE",
    "A5SS",
    "A3SS",
    "MXE",
    "RI"
]

for event in event_types:

    file_path = input_dir / f"{event}.MATS.JC.txt"

    if not file_path.exists():
        print(f"Missing file: {file_path}")
        continue

    df = pd.read_csv(
        file_path,
        sep="\t"
    )

    significant = df[
        (df["FDR"] < 0.05) &
        (df["FDR"].notna())
    ].copy()

    output_file = output_dir / f"{event}_significant_JC.csv"

    significant.to_csv(
        output_file,
        index=False
    )

    print(
        event,
        "Total:", len(df),
        "Significant:", len(significant)
    )
```

This script processes the JC results for all five event types.

You can adapt the input filenames to process JCEC results.

### Important

The script does not generate biological results by itself.

It filters the output files generated by a completed rMATS analysis.

---

## 19. Compare JC and JCEC results

The JC and JCEC output files can be compared to understand how different read evidence affects the results.

For example:

```text
SE.MATS.JC.txt
SE.MATS.JCEC.txt
```

Compare:

- Number of detected events.
- Number of significant events.
- FDR values.
- Inclusion level differences.
- Read support.

### Why might the results differ?

JC uses junction reads only.

JCEC uses junction reads and exon-body reads.

The additional evidence may change the estimated inclusion levels and statistical results.

### Recommended interpretation

Do not select whichever output produces the largest number of significant events.

Choose the counting method based on the study design and report it clearly.

If both methods are examined, explain how their results were compared.

---

## 20. Visualise rMATS results

Visualisation helps interpret the direction and magnitude of alternative splicing changes.

### 20.1 Plot inclusion level differences

A simple plot can show the distribution of inclusion-level differences across significant events.

In R:

```r
library(ggplot2)

results <- read.delim(
    "rmats/output/SE.MATS.JC.txt"
)

significant <- subset(
    results,
    !is.na(FDR) & FDR < 0.05
)

ggplot(
    significant,
    aes(x = IncLevelDifference)
) +
    geom_histogram(
        bins = 30
    ) +
    labs(
        title = "Differential skipped-exon inclusion",
        x = "Inclusion level difference",
        y = "Number of events"
    ) +
    theme_minimal()
```

This plot shows the distribution of inclusion-level differences among significant SE events.

### 20.2 Interpret the plot

- Positive values indicate greater inclusion in group 1.
- Negative values indicate greater inclusion in group 2.
- Values close to zero indicate smaller differences in average inclusion levels.

### 20.3 Plot FDR against inclusion level difference

```r
results$negLog10FDR <- -log10(
    pmax(results$FDR, 1e-300)
)

ggplot(
    results,
    aes(
        x = IncLevelDifference,
        y = negLog10FDR
    )
) +
    geom_point(
        alpha = 0.5
    ) +
    labs(
        title = "rMATS alternative splicing results",
        x = "Inclusion level difference",
        y = "-log10(FDR)"
    ) +
    theme_minimal()
```

This plot helps examine statistical significance and effect size together.

The `pmax()` operation prevents zero FDR values from producing infinite values in the transformation.

### 20.4 Inspect individual events

For a candidate event, examine:

- Gene identifier.
- Chromosome.
- Genomic coordinates.
- Strand.
- Inclusion junction counts.
- Skipping junction counts.
- PSI values across replicates.
- FDR.
- Inclusion level difference.

Use a genome browser such as IGV to inspect the alignment evidence.

A genome browser can help determine whether the expected splice junctions and exon coverage patterns are supported by the BAM files.

---

## 21. Interpret results biologically

A significant alternative splicing event may indicate that a gene produces different transcript structures under different conditions.

For example, suppose an exon-skipping event has:

```text
Control mean PSI = 0.80
Treated mean PSI = 0.30

Delta PSI = 0.50
FDR = 0.01
```

This hypothetical result indicates:

- The exon has greater inclusion in the control group.
- The exon has lower inclusion in the treated group.
- The difference is statistically significant under the selected FDR threshold.

### What should be investigated next?

1. Identify the affected gene.
2. Examine the event coordinates.
3. Check the annotated transcript structures.
4. Inspect junction reads in IGV.
5. Determine whether the event changes the coding sequence.
6. Examine whether the event changes the reading frame.
7. Investigate potential premature termination codons.
8. Consider whether nonsense-mediated decay may be involved.
9. Explore the biological function of the gene.
10. Compare the event with transcript-level analysis.

### Example developmental biology applications

Alternative splicing can be investigated in studies of:

- Embryonic development.
- Stem-cell differentiation.
- Cell-fate specification.
- Tissue development.
- Implantation biology.
- Reproductive biology.
- Placental development.
- Cell proliferation and apoptosis.

For example, an event that changes during stem-cell differentiation may indicate condition-associated changes in transcript processing.

However, the event must be validated and interpreted in the context of the biological system.

---

## 22. Limitations of rMATS

Although rMATS is widely used for event-level alternative splicing analysis, it has limitations.

### 22.1 Annotation dependence

The standard event-detection workflow depends on the gene annotation supplied to rMATS.

Incomplete annotation may prevent some events from being identified.

The optional novel splice-site functionality should be treated as an additional analysis setting, not assumed to be enabled by default.

### 22.2 Sequencing depth

Low sequencing depth may reduce the number of reads supporting alternative splicing events.

This can reduce the ability to detect changes.

### 22.3 Biological variability

Large differences between biological replicates can affect statistical power.

Adequate biological replication is important.

### 22.4 Event-level analysis

rMATS focuses on defined alternative splicing events.

It does not reconstruct every complete transcript isoform.

### 22.5 Complex transcript structures

Some transcript structures cannot be fully represented by a single simple event category.

Complex splicing may require additional transcript-level analysis.

### 22.6 Not a functional validation tool

A statistically significant event does not prove that the resulting transcript or protein has a particular biological function.

Additional evidence is required.

---

## 23. Troubleshooting

### Problem 1: rMATS cannot find BAM files

Possible causes:

- Incorrect BAM paths.
- Incorrect input text-file formatting.
- Missing files.
- Relative paths resolving from the wrong directory.

Check:

```bash
cat rmats/input/control_bams.txt
```

Use full paths and verify every file.

### Problem 2: rMATS reports an incorrect read length

Possible causes:

- Incorrect `--readLength` value.
- Reads have variable lengths.
- Trimming changed the read lengths.
- BAM files contain reads of different lengths.

Check the original sequencing information and trimming outputs.

Use the variable-read-length option when appropriate.

### Problem 3: Very few events are detected

Possible causes:

- Low sequencing depth.
- Poor alignment.
- Incompatible annotation.
- Low expression of the affected genes.
- Incorrect library type.
- Insufficient read support.

Check STAR alignment statistics and the rMATS input information.

### Problem 4: No significant events are detected

Possible explanations:

- No strong differential splicing between conditions.
- High biological variability.
- Low read support.
- Limited statistical power.
- Multiple-testing correction.
- Small inclusion-level differences.

A lack of significant events does not automatically mean that the analysis failed.

### Problem 5: rMATS reports a GTF parsing error

Possible causes:

- Invalid GTF formatting.
- Missing required attributes.
- Incompatible annotation.
- Incorrect file path.

Inspect the GTF and confirm that it follows the expected format.

### Problem 6: Results differ between JC and JCEC

This can occur because the two methods use different read-counting evidence.

Compare the inclusion levels and supporting counts rather than assuming that one result is incorrect.

### Problem 7: rMATS uses fewer reads than expected

Possible causes:

- Reads do not meet alignment requirements.
- Soft or hard clipping.
- Incorrect read-length settings.
- Incorrect library type.
- Reads do not support the relevant event.

Inspect the rMATS intermediate output and read outcome information.

### Problem 8: rMATS fails because of memory limitations

Possible causes:

- Large BAM files.
- Large annotation files.
- Insufficient system memory.
- Too many concurrent processes.

Consider running the analysis on a system with sufficient RAM and storage.

Do not assume that increasing the thread count will solve memory limitations.

---

## 24. Reproducibility and record keeping

Record the rMATS version:

```bash
python rmats.py --version
```

Record the main analysis parameters:

- rMATS version.
- Reference genome assembly.
- GTF annotation source and release.
- Sample group definitions.
- Number of biological replicates.
- Read type.
- Read length.
- Library strandedness.
- JC or JCEC output used.
- Any variable-read-length setting.
- Any clipping-related setting.
- FDR threshold.
- Delta PSI threshold, if applied.

Keep the following files:

```text
rmats/
|
|-- input/
|   |-- control_bams.txt
|   |-- treated_bams.txt
|
|-- output/
|   |-- SE.MATS.JC.txt
|   |-- SE.MATS.JCEC.txt
|   |-- A5SS.MATS.JC.txt
|   |-- A5SS.MATS.JCEC.txt
|   |-- A3SS.MATS.JC.txt
|   |-- A3SS.MATS.JCEC.txt
|   |-- MXE.MATS.JC.txt
|   |-- MXE.MATS.JCEC.txt
|   |-- RI.MATS.JC.txt
|   |-- RI.MATS.JCEC.txt
|   |-- summary.txt
|
|-- tmp/
|
|-- logs/
```

Retain the original output files even after filtering significant events.

This allows the analysis to be reviewed and repeated.

---

## 25. Final workflow checklist

### Installation and preparation

- [ ] rMATS-turbo installed.
- [ ] rMATS version recorded.
- [ ] STAR BAM files available.
- [ ] BAM files checked.
- [ ] GTF annotation available.
- [ ] Genome assembly compatibility confirmed.
- [ ] Read length confirmed.
- [ ] Library strandedness confirmed.

### Input preparation

- [ ] Control BAM list created.
- [ ] Treated BAM list created.
- [ ] Full paths checked.
- [ ] Biological replicates kept separate.
- [ ] Paired-end or single-end setting confirmed.
- [ ] Variable read-length requirements checked.

### Analysis

- [ ] rMATS command executed.
- [ ] Temporary files generated.
- [ ] Event detection completed.
- [ ] JC output generated.
- [ ] JCEC output generated.
- [ ] Summary file reviewed.

### Interpretation

- [ ] Five event types examined.
- [ ] FDR values examined.
- [ ] Inclusion levels examined.
- [ ] Inclusion level differences interpreted.
- [ ] Group order checked.
- [ ] Significant events filtered.
- [ ] Candidate events inspected in a genome browser.
- [ ] Biological interpretation considered.

### Reproducibility

- [ ] Software version recorded.
- [ ] Parameters documented.
- [ ] Original output files retained.
- [ ] Filtered results exported.
- [ ] Analysis limitations documented.

---

## 26. Chapter summary

In this chapter, we learned how to perform event-level alternative splicing analysis using rMATS.

The workflow included:

1. Understanding the five major alternative splicing event types.
2. Understanding PSI and delta PSI.
3. Understanding junction and exon-body read evidence.
4. Distinguishing JC and JCEC counting.
5. Preparing BAM input files for two experimental conditions.
6. Preparing the sample group text files.
7. Running rMATS using STAR-generated BAM files.
8. Understanding the output files.
9. Interpreting inclusion counts and skipping counts.
10. Filtering significant events using FDR.
11. Comparing inclusion levels between conditions.
12. Visualising and interpreting candidate events.

The key concept is that rMATS identifies alternative splicing events and tests whether their inclusion levels differ between two groups.

It provides event-level evidence, but it does not reconstruct every complete transcript isoform or establish the functional consequences of a splicing change.

The next chapter will focus on transcript-level quantification and isoform switching using IsoformSwitchAnalyzeR.

---

## 27. References and documentation

- rMATS-turbo official repository: https://github.com/Xinglab/rmats-turbo
- rMATS-turbo releases: https://github.com/Xinglab/rmats-turbo/releases
- rMATS documentation: https://rmats.sourceforge.io/
- STAR aligner: https://github.com/alexdobin/STAR
- SAMtools: https://www.htslib.org/
- IGV genome browser: https://igv.org/
- DEXSeq: https://bioconductor.org/packages/DEXSeq/
- IsoformSwitchAnalyzeR: https://bioconductor.org/packages/IsoformSwitchAnalyzeR/
