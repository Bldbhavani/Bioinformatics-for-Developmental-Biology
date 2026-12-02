
# 06. Transcript Quantification and Isoform Switching Using IsoformSwitchAnalyzeR

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain transcript-level quantification.
- Distinguish gene expression, transcript expression and isoform usage.
- Understand what an isoform switch is.
- Explain how isoform switching differs from differential exon usage.
- Understand the role of Salmon, Kallisto, RSEM and StringTie.
- Prepare transcript quantification files for IsoformSwitchAnalyzeR.
- Create a sample design matrix.
- Import transcript-level data into R.
- Perform filtering and differential isoform usage analysis.
- Identify significant isoform switches.
- Understand predicted consequences of isoform switching.
- Interpret changes in open reading frames and protein domains.
- Visualise isoform switches.
- Understand the limitations of computationally predicted functional consequences.

---

## 2. Introduction to transcript quantification

A single gene can produce multiple RNA transcripts through alternative splicing.

These transcripts are called transcript isoforms.

Although they originate from the same gene, they may differ in:

- Exon composition.
- Exon length.
- Intron retention.
- Transcription start sites.
- Transcription termination sites.
- Coding sequence.
- Untranslated regions (UTRs).

Consequently, different transcript isoforms may produce different proteins or non-coding RNAs.

### 2.1 What is transcript quantification?

Transcript quantification estimates the abundance of individual transcript isoforms in an RNA-seq sample.

For example:

```text
Gene A

Transcript A1: 70 TPM
Transcript A2: 25 TPM
Transcript A3:  5 TPM
```

These values are illustrative.

They indicate that Transcript A1 is the most abundant transcript in this sample.

Transcript-level quantification provides more detailed information than gene-level quantification.

### 2.2 Gene-level versus transcript-level expression

Consider a gene that produces two transcript isoforms.

| Transcript | Control TPM | Treated TPM |
|---|---:|---:|
| Transcript 1 | 80 | 30 |
| Transcript 2 | 20 | 70 |
| Total gene TPM | 100 | 100 |

The total gene expression remains approximately the same.

However, the relative abundance of the two transcript isoforms changes.

In the control condition:

- Transcript 1 is more abundant.
- Transcript 2 is less abundant.

In the treated condition:

- Transcript 1 becomes less abundant.
- Transcript 2 becomes more abundant.

This is an example of an isoform switch.

The important observation is that transcript composition changes even though total gene expression remains similar.

---

## 3. What is an isoform switch?

An isoform switch occurs when the relative abundance of transcript isoforms from the same gene changes between conditions.

In simple terms, one transcript isoform becomes more dominant while another becomes less dominant.

### 3.1 Example

Consider a gene with two isoforms:

```text
CONTROL

Isoform 1: 80%
Isoform 2: 20%


TREATED

Isoform 1: 25%
Isoform 2: 75%
```

The dominant isoform changes from Isoform 1 to Isoform 2.

This is an isoform switch.

The percentages are illustrative relative abundances, not actual experimental results.

### 3.2 Why are isoform switches important?

Different isoforms can have different biological properties.

An isoform switch may affect:

- Protein length.
- Protein domains.
- Functional regions.
- Subcellular localisation.
- Signal peptides.
- Protein stability.
- RNA stability.
- Regulatory functions.

For example, one isoform may contain a protein domain required for a particular interaction, whereas another isoform may lack that domain.

A change in the relative abundance of these isoforms could therefore affect the molecular function of the gene.

### 3.3 Isoform switch versus differential gene expression

These concepts should not be confused.

| Feature | Differential gene expression | Isoform switching |
|---|---|---|
| Main analysis level | Gene | Transcript isoform |
| Main question | Does gene expression change? | Does relative isoform usage change? |
| Main measurement | Gene-level expression | Transcript-level abundance and usage |
| Biological interpretation | Change in gene output | Change in transcript composition |

A gene can undergo an isoform switch without showing a large change in total gene expression.

Similarly, a gene can be differentially expressed without undergoing an isoform switch.

---

## 4. What is IsoformSwitchAnalyzeR?

IsoformSwitchAnalyzeR is an R/Bioconductor package used to identify, analyse and visualise isoform switches.

It can also investigate predicted functional consequences associated with changes in transcript isoforms.

The package supports transcript quantification from tools such as:

- Salmon.
- Kallisto.
- RSEM.
- StringTie.
- Other supported transcript quantification workflows.

It can work with both short-read and long-read transcript quantification data when the required information is available.

### 4.1 Main objectives

IsoformSwitchAnalyzeR helps answer the following questions:

1. Which genes show changes in transcript isoform usage?
2. Which isoform is more abundant in each condition?
3. Does the dominant isoform change between conditions?
4. Does the switch affect the coding sequence?
5. Are protein domains gained or lost?
6. Are signal peptides or other functional features affected?
7. What functional consequences may be associated with the switch?

### 4.2 General workflow

```text
Transcript quantification
          |
          v
Transcript abundance and count files
          |
          v
Sample design matrix
          |
          v
Import data into R
          |
          v
Create switchAnalyzeRlist
          |
          v
Filter low-expression isoforms
          |
          v
Differential isoform usage testing
          |
          v
Identify isoform switches
          |
          v
ORF and sequence analysis
          |
          v
Functional annotation
          |
          v
Predict switch consequences
          |
          v
Visualisation and interpretation
```

---

## 5. Transcript quantification tools

IsoformSwitchAnalyzeR does not directly replace transcript quantification software.

It analyses transcript-level quantification results produced by other tools.

### 5.1 Salmon

Salmon is a transcript quantification tool that estimates transcript abundance from RNA-seq reads.

It uses a fast mapping-based approach and provides transcript-level abundance estimates.

Common output:

```text
quant.sf
```

Important columns include:

| Column | Meaning |
|---|---|
| Name | Transcript identifier |
| Length | Transcript length |
| EffectiveLength | Effective transcript length |
| TPM | Transcripts Per Million |
| NumReads | Estimated number of reads assigned to the transcript |

### 5.2 Kallisto

Kallisto is another transcript quantification tool.

It uses pseudoalignment to estimate transcript abundance.

Common output:

```text
abundance.tsv
```

### 5.3 RSEM

RSEM estimates transcript and gene expression from RNA-seq data.

It can provide transcript-level abundance and count estimates.

### 5.4 StringTie

StringTie can assemble and quantify transcripts using RNA-seq alignment data.

It can be used for transcript abundance estimation and transcript reconstruction.

### 5.5 Comparison

| Tool | Main output example | Main purpose |
|---|---|---|
| Salmon | `quant.sf` | Transcript quantification |
| Kallisto | `abundance.tsv` | Transcript quantification |
| RSEM | `isoforms.results` | Transcript quantification |
| StringTie | `t_data.ctab` | Transcript assembly and quantification |

The choice of quantification tool depends on the experimental design and analysis workflow.

For this chapter, Salmon will be used as the example.

---

## 6. Why transcript quantification is required

Gene-level count matrices are not sufficient for identifying complete transcript isoform switches.

Transcript-level information is required.

For example:

```text
Gene-level counts:

Gene A: 10,000 reads


Transcript-level counts:

Transcript A1: 7,000 reads
Transcript A2: 2,000 reads
Transcript A3: 1,000 reads
```

The gene-level count describes the total expression assigned to the gene.

Transcript-level quantification describes how that expression is distributed across its transcript isoforms.

### Important distinction

Transcript-level quantification is not the same as simply counting reads within individual exons.

Transcript quantification uses information about the complete transcript structures and the evidence supporting each transcript.

Some reads cannot be uniquely assigned to one isoform because different transcripts share exons.

Quantification tools therefore use statistical models to estimate transcript abundance.

These estimates can be uncertain, especially when transcript isoforms are highly similar.

---

## 7. Requirements for IsoformSwitchAnalyzeR

IsoformSwitchAnalyzeR requires several types of information.

| Input | Purpose |
|---|---|
| Transcript abundance | Estimates transcript expression |
| Transcript counts | Supports differential usage testing |
| Sample design matrix | Identifies sample conditions |
| GTF annotation | Provides transcript exon structures |
| Transcript FASTA | Provides transcript nucleotide sequences |
| Gene-transcript relationship | Identifies which isoforms belong to each gene |

Biological replicates are essential for reliable statistical comparisons.

### 7.1 Why is a GTF file required?

The GTF annotation describes the genomic structure of transcripts.

It contains information about:

- Gene identifiers.
- Transcript identifiers.
- Exon coordinates.
- Chromosome.
- Strand.
- Transcript-to-gene relationships.

IsoformSwitchAnalyzeR uses this information to understand the structure of each transcript.

### 7.2 Why is a transcript FASTA file useful?

The transcript FASTA contains the nucleotide sequences of the transcript isoforms.

It is useful for:

- Open reading frame analysis.
- Sequence extraction.
- Protein sequence prediction.
- Downstream functional annotation.

### 7.3 Why must the reference files match?

The transcript quantification, GTF annotation and transcript FASTA should represent the same transcriptome reference.

For example, avoid quantifying against one Ensembl release and importing an unrelated annotation release without checking transcript identifiers.

Inconsistent references can result in missing transcripts, mismatched identifiers or incorrect transcript structures.

---

## 8. Prepare the project directory

Create a directory for the analysis:

```bash
mkdir -p ~/Isoform_Switch_Analysis
```

Move into it:

```bash
cd ~/Isoform_Switch_Analysis
```

Create the following directories:

```bash
mkdir -p quantification
mkdir -p reference
mkdir -p metadata
mkdir -p scripts
mkdir -p results
mkdir -p plots
mkdir -p logs
```

Suggested structure:

```text
Isoform_Switch_Analysis/
|
|-- quantification/
|   |
|   |-- Control_1/
|   |-- Control_2/
|   |-- Control_3/
|   |-- Treated_1/
|   |-- Treated_2/
|   |-- Treated_3/
|
|-- reference/
|   |-- annotation.gtf
|   |-- transcripts.fa
|
|-- metadata/
|   |-- sample_design.csv
|
|-- scripts/
|
|-- results/
|
|-- plots/
|
|-- logs/
```

Each sample directory should contain the transcript quantification output from the selected tool.

For Salmon, this will usually be `quant.sf`.

---

## 9. Install Salmon

If Salmon is not already installed, it can be installed using Conda.

```bash
conda create -n salmon_env -c conda-forge -c bioconda salmon
```

Activate the environment:

```bash
conda activate salmon_env
```

Check the installation:

```bash
salmon --version
```

### 9.1 Build a Salmon transcriptome index

Salmon requires a transcriptome reference index.

Example:

```bash
salmon index \
-t reference/transcripts.fa \
-i reference/salmon_index
```

The transcript FASTA must correspond to the transcript annotation used in the downstream analysis.

For a complete Salmon workflow, follow the current Salmon documentation for recommended indexing options and bias correction settings.

Official documentation:

https://salmon.readthedocs.io/

### 9.2 Quantify a sample

For paired-end sequencing:

```bash
salmon quant \
-i reference/salmon_index \
-l A \
-1 Control_1_R1.fastq.gz \
-2 Control_1_R2.fastq.gz \
-p 8 \
--validateMappings \
-o quantification/Control_1
```

Explanation:

| Parameter | Meaning |
|---|---|
| `quant` | Runs transcript quantification |
| `-i` | Salmon transcriptome index |
| `-l A` | Automatically infer library type |
| `-1` | Forward reads |
| `-2` | Reverse reads |
| `-p` | Number of threads |
| `--validateMappings` | Uses mapping validation |
| `-o` | Output directory |

The `-l A` option asks Salmon to infer the library type.

Check the reported library type after quantification and confirm that it is appropriate for the experiment.

For single-end sequencing, use the corresponding single-end command and provide the appropriate fragment-length information.

### Important

The FASTQ filenames above are examples.

Use the actual sample files from your experiment.

### 9.3 Quantify all samples

Run the quantification process separately for each biological replicate.

Example:

```text
Control_1
Control_2
Control_3

Treated_1
Treated_2
Treated_3
```

Each sample should have its own output directory.

Do not combine biological replicates before transcript quantification.

---

## 10. Inspect Salmon output

After quantification, inspect one sample:

```bash
head quantification/Control_1/quant.sf
```

Example structure:

```text
Name    Length    EffectiveLength    TPM    NumReads
ENST000001    1500    1350    25.4    120
ENST000002    2100    1950    15.2    85
ENST000003    900     750     8.1     40
```

These values are illustrative.

### 10.1 Understand TPM

TPM stands for Transcripts Per Million.

It represents relative transcript abundance after accounting for transcript length and library size.

TPM values are useful for describing and comparing relative transcript abundance across samples.

### 10.2 Understand NumReads

`NumReads` represents estimated reads assigned to the transcript by Salmon.

These are estimated counts rather than necessarily direct integer counts.

### Important distinction: TPM versus TxPM

The IsoformSwitchAnalyzeR documentation distinguishes transcript-per-million abundance estimates from ordinary TPM values calculated from counts or fragments per kilobase per million.

The abundance estimates produced by Salmon, Kallisto and similar transcript quantification tools are suitable inputs when imported through the supported workflow.

Do not manually replace the required transcript-level abundance estimates with gene-level TPM or CPM values.

---

## 11. Prepare the sample design matrix

IsoformSwitchAnalyzeR needs to know which sample belongs to which condition.

This information is provided through a design matrix.

Create:

```text
metadata/sample_design.csv
```

Example:

```csv
sampleID,condition
Control_1,Control
Control_2,Control
Control_3,Control
Treated_1,Treated
Treated_2,Treated
Treated_3,Treated
```

### 11.1 Why is the design matrix important?

The design matrix connects each quantification file with its experimental condition.

Without correct sample information, the software cannot perform the intended comparison.

### 11.2 Biological replicates

Each sample should represent an independent biological replicate.

For example:

```text
Control:
Control_1
Control_2
Control_3

Treated:
Treated_1
Treated_2
Treated_3
```

Technical replicates should not be treated as independent biological replicates.

### 11.3 Additional variables

Some experiments include additional sources of variation.

Examples:

- Batch.
- Sex.
- Age.
- Experimental site.
- Treatment time.

These variables can be added to the design matrix when they are relevant and the statistical design supports their inclusion.

Example:

```csv
sampleID,condition,batch
Control_1,Control,Batch1
Control_2,Control,Batch2
Control_3,Control,Batch1
Treated_1,Treated,Batch1
Treated_2,Treated,Batch2
Treated_3,Treated,Batch2
```

Confounding variables should be considered during experimental design and statistical modelling.

Adding a batch column cannot resolve a completely confounded experimental design.

---

## 12. Install IsoformSwitchAnalyzeR

IsoformSwitchAnalyzeR is available through Bioconductor.

Open R or RStudio.

Install BiocManager if necessary:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
```

Install the package:

```r
BiocManager::install("IsoformSwitchAnalyzeR")
```

Load the package:

```r
library(IsoformSwitchAnalyzeR)
```

Check the installed version:

```r
packageVersion("IsoformSwitchAnalyzeR")
```

Check the package citation:

```r
citation("IsoformSwitchAnalyzeR")
```

### 12.1 Open the package vignette

The vignette provides detailed examples and current function usage.

```r
browseVignettes("IsoformSwitchAnalyzeR")
```

Package documentation:

https://bioconductor.org/packages/IsoformSwitchAnalyzeR/

---

## 13. Import transcript quantification data

The `importIsoformExpression()` function can import transcript-level quantification files from supported tools such as Salmon, Kallisto, RSEM and StringTie.

For Salmon, it searches for `quant.sf` files.

### 13.1 Set the working directory

```r
setwd("~/Isoform_Switch_Analysis")
```

### 13.2 Import Salmon quantification

```r
library(IsoformSwitchAnalyzeR)

salmon_quant <- importIsoformExpression(
    parentDir = "quantification",
    addIsofomIdAsColumn = TRUE
)
```

The function identifies the quantification tool and imports the sample-level data.

It also performs the relevant abundance normalisation supported by the package.

The exact console output depends on the files and package version.

### 13.3 Inspect the imported object

```r
names(salmon_quant)
```

Inspect the returned data:

```r
str(salmon_quant)
```

Check the available transcript-level information.

### Important

The function argument is spelled `addIsofomIdAsColumn` in the package API.

Use the spelling supported by the installed version.

---

## 14. Create a switchAnalyzeRlist

IsoformSwitchAnalyzeR organises the imported information into a structured object called a `switchAnalyzeRlist`.

This object contains the transcript quantification, sample information and transcript annotation required for downstream analysis.

The `importRdata()` function is used to construct this object.

### 14.1 Import the sample design

```r
design_matrix <- read.csv(
    "metadata/sample_design.csv",
    stringsAsFactors = FALSE
)
```

Inspect:

```r
head(design_matrix)
```

### 14.2 Create the switchAnalyzeRlist

```r
mySwitchList <- importRdata(
    isoformCountMatrix = salmon_quant$counts,
    isoformRepExpression = salmon_quant$abundance,
    designMatrix = design_matrix,
    isoformExonAnnoation = "reference/annotation.gtf",
    isoformNtFasta = "reference/transcripts.fa"
)
```

The exact names and contents of the imported objects should be checked using `names(salmon_quant)` and `str(salmon_quant)` before running this step.

The example assumes that the import function returned the expected `counts` and `abundance` components.

### 14.3 Inspect the object

```r
mySwitchList
```

The object should contain the imported transcript information and experimental design.

### Important

The transcript identifiers must match between:

- Salmon quantification.
- GTF annotation.
- Transcript FASTA.

Mismatches can cause transcripts to be excluded or annotation to be incomplete.

---

## 15. Filter low-expression isoforms

Lowly expressed transcripts may have unreliable abundance estimates.

Filtering helps remove isoforms that do not have sufficient expression evidence for downstream testing.

IsoformSwitchAnalyzeR provides the `preFilter()` function.

Example:

```r
mySwitchList <- preFilter(
    mySwitchList
)
```

### 15.1 Why filter?

Filtering can:

- Reduce noise from poorly supported isoforms.
- Remove transcripts with insufficient expression.
- Reduce the number of tests.
- Improve the interpretability of downstream results.

### 15.2 Important considerations

Filtering should not be excessively strict.

A strict threshold may remove biologically relevant low-abundance isoforms.

Review the filtering parameters and document the choices used in the analysis.

---

## 16. Perform differential isoform usage analysis

After importing and filtering the data, the next step is to identify changes in isoform usage between conditions.

IsoformSwitchAnalyzeR supports different statistical approaches.

Two commonly used functions are:

- `isoformSwitchTestDEXSeq()`
- `isoformSwitchTestSatuRn()`

### 16.1 DEXSeq-based testing

Example:

```r
mySwitchList <- isoformSwitchTestDEXSeq(
    mySwitchList
)
```

This performs differential isoform usage testing using the DEXSeq-based approach.

### 16.2 satuRn-based testing

Alternatively:

```r
mySwitchList <- isoformSwitchTestSatuRn(
    mySwitchList
)
```

This uses the satuRn statistical framework.

### Which should be used?

The choice depends on the experimental design, software version and statistical requirements.

Do not run both methods and automatically select whichever produces more significant results.

Choose the method before interpreting the results and report it clearly.

### 16.3 Understand differential isoform usage

Differential isoform usage means that the relative contribution of transcript isoforms within a gene changes between conditions.

It is not identical to differential expression of the whole gene.

A gene can have similar total expression across conditions but different transcript isoform proportions.

---

## 17. Identify significant isoform switches

An isoform switch involves a change in relative isoform abundance within a gene.

The package provides functions for extracting switch information and summarising the results.

### 17.1 Extract a switch summary

```r
switch_summary <- extractSwitchSummary(
    mySwitchList
)
```

Inspect:

```r
switch_summary
```

### 17.2 Understand the main concepts

When interpreting the results, examine:

- Gene identifier.
- Transcript identifier.
- Isoform abundance.
- Isoform usage.
- Differential isoform usage.
- Statistical significance.
- Dominant isoform before the switch.
- Dominant isoform after the switch.

### 17.3 Dominant isoform

The dominant isoform is the transcript with the greatest relative abundance or usage within a gene under a particular condition.

Example:

```text
CONTROL

Isoform A: 80%
Isoform B: 20%


TREATED

Isoform A: 30%
Isoform B: 70%
```

Isoform A is dominant in the control condition.

Isoform B is dominant in the treated condition.

This is an example of a dominant isoform change.

### 17.4 Statistical significance and effect size

Statistical significance and the magnitude of the switch should be considered together.

A small change may be statistically significant in a large, consistent dataset.

A large apparent change may be uncertain if the replicate measurements are highly variable.

Use the package's reported statistical measures and the thresholds appropriate for the study.

Do not interpret every transcript with a changed abundance as a significant isoform switch.

---

## 18. Analyse open reading frames

An open reading frame (ORF) is a sequence that can potentially be translated into a protein.

Alternative splicing may change the ORF of a transcript.

For example:

```text
Isoform A:

ATG ---------------- STOP


Isoform B:

ATG ---------- STOP
```

These simplified diagrams represent transcripts with different coding-region lengths.

### 18.1 Why is ORF analysis important?

Different isoforms may:

- Encode proteins of different lengths.
- Lose coding regions.
- Gain coding regions.
- Change the reading frame.
- Introduce premature stop codons.
- Produce transcripts with no complete protein-coding ORF.

### 18.2 Analyse ORFs

IsoformSwitchAnalyzeR provides the `analyzeORF()` function.

Example:

```r
mySwitchList <- analyzeORF(
    mySwitchList
)
```

The function uses the transcript sequence information and relevant annotation to analyse ORFs.

### 18.3 Alternative ORF annotation

For some analyses, ORFs may be obtained from external annotation sources.

The package also provides functions such as `addORFfromGTF()` for importing ORF information from a suitable GTF.

The appropriate approach depends on whether the transcript sequences and coding annotations are already available.

### Important

An identified ORF does not prove that the transcript is translated into a stable protein.

Protein-level evidence is needed to establish actual translation.

---

## 19. Predict functional consequences of isoform switching

An isoform switch can change the predicted protein structure and functional properties.

IsoformSwitchAnalyzeR supports analysis of several predicted consequences.

### 19.1 Protein domain changes

Protein domains are distinct structural or functional regions within proteins.

Different isoforms may contain different combinations of domains.

Example:

```text
Isoform A:

[Domain 1] ---- [Domain 2] ---- [Domain 3]


Isoform B:

[Domain 1] -------------------- [Domain 3]
```

In this example, Isoform B lacks Domain 2.

This may affect protein interactions or molecular function.

### 19.2 Signal peptide changes

Signal peptides can direct proteins towards particular cellular destinations or secretion pathways.

A change in the transcript isoform may affect the presence of a signal peptide.

### 19.3 Intrinsically disordered regions

Some protein regions do not form a stable three-dimensional structure.

These are known as intrinsically disordered regions.

Changes in these regions may influence protein interactions and regulation.

### 19.4 Other possible consequences

Isoform switching may affect:

- Protein length.
- Coding sequence.
- Protein domains.
- Signal peptides.
- Transmembrane regions.
- Intrinsically disordered regions.
- Predicted protein localisation.
- Protein stability.

These consequences are predictions and should not be treated as experimentally confirmed biological effects.

---

## 20. Analyse predicted consequences

IsoformSwitchAnalyzeR provides functions to add external functional annotation and analyse the consequences of switching.

### 20.1 Analyse alternative splicing

```r
mySwitchList <- analyzeAlternativeSplicing(
    mySwitchList
)
```

This examines how the transcript structures differ and helps relate transcript changes to alternative splicing patterns.

### 20.2 Predict switch consequences

```r
mySwitchList <- analyzeSwitchConsequences(
    mySwitchList
)
```

This integrates the available annotation to predict functional consequences associated with isoform switches.

### 20.3 External annotation tools

Depending on the research question, additional annotation may be obtained using tools such as:

- CPAT: coding potential assessment.
- CPC2: coding potential assessment.
- InterProScan: protein domain and family annotation.
- Pfam: protein domain identification.
- SignalP: signal peptide prediction.
- IUPred2A: intrinsically disordered region prediction.

These tools have different purposes.

For example, CPAT and CPC2 estimate coding potential, whereas InterProScan and Pfam help identify protein domains.

Use the external tool versions and parameters appropriate for the project.

### Important

The package provides functions to import and analyse several types of external annotation.

The exact annotation workflow depends on which features are being investigated.

Do not assume that every external tool has already been run merely because `analyzeSwitchConsequences()` is called.

---

## 21. Visualise isoform switches

Visualisation is important for understanding the structure and direction of transcript changes.

IsoformSwitchAnalyzeR provides functions for visualising individual switches and summarising results across the dataset.

### 21.1 Plot top switches

```r
switchPlotTopSwitches(
    mySwitchList
)
```

This generates visualisations of selected isoform switches.

The plots help compare:

- Transcript isoform structures.
- Relative isoform abundance.
- Differences between conditions.
- Predicted functional consequences, where available.

### 21.2 Extract consequence summary

```r
consequence_summary <- extractConsequenceSummary(
    mySwitchList
)

consequence_summary
```

This summarises the predicted consequences associated with the analysed switches.

### 21.3 Extract splicing summary

```r
splicing_summary <- extractSplicingSummary(
    mySwitchList
)

splicing_summary
```

This provides a summary of alternative splicing patterns associated with the transcript-level analysis.

### 21.4 Genome-wide consequence analysis

```r
extractConsequenceGenomeWide(
    mySwitchList
)
```

This helps investigate the distribution of predicted functional consequences across the analysed transcriptome.

### 21.5 Enrichment analysis

```r
extractConsequenceEnrichment(
    mySwitchList
)
```

This can be used to investigate whether particular predicted consequences are enriched among the analysed switches.

Interpret enrichment results in the context of the tested gene and transcript background.

---

## 22. Interpret an isoform switch biologically

Consider a hypothetical gene involved in cell signalling.

The gene produces two transcript isoforms:

```text
CONTROL

Isoform A:
Contains Domain 1 and Domain 2

Isoform B:
Contains Domain 1 only


TREATED

Isoform A:
Reduced abundance

Isoform B:
Increased abundance
```

Suppose Isoform A is dominant in control cells, whereas Isoform B becomes dominant in treated cells.

The switch may indicate a change in the predicted protein structure.

### Questions to investigate

1. Which gene is affected?
2. Which transcript isoforms are involved?
3. Which isoform is dominant in each condition?
4. Does total gene expression also change?
5. Does the switch alter the coding sequence?
6. Is an ORF gained or lost?
7. Are protein domains affected?
8. Could the switch alter protein localisation?
9. Is there supporting evidence from protein-level studies?
10. Is the result consistent across biological replicates?

### Developmental biology applications

Isoform switching can be investigated in:

- Embryonic development.
- Stem-cell differentiation.
- Cell-fate specification.
- Early embryogenesis.
- Implantation.
- Placental development.
- Reproductive biology.
- Tissue regeneration.

For example, a transcript isoform that becomes more abundant during differentiation may encode a protein with a different regulatory or structural property.

However, computational predictions alone cannot establish that the switch causes a developmental phenotype.

---

## 23. Difference between DEXSeq, rMATS and IsoformSwitchAnalyzeR

These tools are related but answer different questions.

| Tool | Main analysis | Main output |
|---|---|---|
| DEXSeq | Differential exon usage | Exon-level statistical results |
| rMATS | Differential alternative splicing events | SE, A5SS, A3SS, MXE and RI events |
| IsoformSwitchAnalyzeR | Differential isoform usage and predicted consequences | Isoform switches and functional annotations |

### 23.1 DEXSeq

DEXSeq investigates whether exon usage changes between conditions.

It is useful for identifying exons with differential usage.

### 23.2 rMATS

rMATS identifies defined alternative splicing events.

It estimates inclusion levels and tests differences between conditions.

### 23.3 IsoformSwitchAnalyzeR

IsoformSwitchAnalyzeR focuses on transcript isoform usage and potential functional consequences.

It can help investigate whether a change in transcript composition may affect the resulting protein.

### Why combine these approaches?

Using complementary methods can provide different levels of evidence.

For example:

```text
DEXSeq
   |
   v
Identify differential exon usage

rMATS
   |
   v
Identify alternative splicing events

IsoformSwitchAnalyzeR
   |
   v
Identify transcript isoform switches
and predicted functional consequences
```

Agreement between methods can strengthen confidence in a candidate event, but their results are not directly interchangeable.

---

## 24. Troubleshooting

### Problem 1: Salmon quantification files cannot be found

Possible causes:

- Incorrect parent directory.
- Incorrect sample directory structure.
- Missing `quant.sf` files.
- Incorrect file permissions.

Check:

```bash
find quantification -name "quant.sf"
```

Confirm that each sample has a valid quantification file.

### Problem 2: Transcript identifiers do not match

Possible causes:

- Different transcriptome releases.
- Different transcript FASTA and GTF files.
- Transcript version suffix differences.
- Identifier formatting differences.

Check the transcript identifiers in all input files.

Do not remove transcript version suffixes or alter identifiers without understanding the consequences.

### Problem 3: Import fails because of annotation mismatch

Possible causes:

- Quantification and annotation use different transcript references.
- Missing transcripts.
- Incompatible chromosome naming.
- Different annotation releases.

Confirm that the transcriptome FASTA, GTF and quantification reference are consistent.

### Problem 4: Very few isoform switches are detected

Possible causes:

- Low sequencing depth.
- Low transcript expression.
- Limited biological replication.
- High variation between replicates.
- Strict filtering.
- Small changes in isoform usage.

Review the quantification and filtering steps before concluding that no switches exist.

### Problem 5: No significant switches are detected

Possible explanations:

- No strong differential isoform usage.
- High biological variability.
- Insufficient statistical power.
- Multiple-testing correction.
- Incorrect experimental design.

A lack of significant switches does not automatically indicate that the workflow failed.

### Problem 6: ORF analysis fails

Possible causes:

- Missing transcript sequences.
- Incorrect FASTA identifiers.
- Incomplete annotation.
- Missing coding-region information.

Check that the transcript FASTA and annotation are compatible.

### Problem 7: Functional annotation is missing

Possible causes:

- External annotation tools have not been run.
- Required annotation files are missing.
- Protein sequences could not be generated.
- Tool output formats are incompatible.

Check each annotation step separately.

### Problem 8: Different tools identify different switches

Different tools use different statistical models, input requirements and definitions of transcript or splicing events.

Differences are not necessarily evidence of an error.

Compare the underlying transcript structures, sample design and supporting read evidence.

---

## 25. Reproducibility and record keeping

Record the following information:

### Transcript quantification

- Quantification tool.
- Software version.
- Transcriptome reference.
- Index-building parameters.
- Library type.
- Read type.
- Quantification settings.

### IsoformSwitchAnalyzeR

- R version.
- Bioconductor version.
- IsoformSwitchAnalyzeR version.
- Import function and settings.
- GTF annotation source and release.
- Transcript FASTA source and release.
- Sample design.
- Filtering settings.
- Statistical testing method.
- Significance thresholds.
- External annotation tools and versions.

### Suggested project structure

```text
Isoform_Switch_Analysis/
|
|-- quantification/
|
|-- reference/
|   |-- annotation.gtf
|   |-- transcripts.fa
|
|-- metadata/
|   |-- sample_design.csv
|
|-- scripts/
|   |-- salmon_quantification.sh
|   |-- isoform_switch_analysis.R
|
|-- results/
|   |-- switch_summary/
|   |-- significant_switches/
|   |-- consequence_analysis/
|
|-- plots/
|
|-- logs/
```

Keep the original Salmon quantification files and the complete analysis object.

Do not retain only the filtered significant switches.

---

## 26. Final workflow checklist

### Reference preparation

- [ ] Transcript FASTA available.
- [ ] GTF annotation available.
- [ ] Reference versions checked.
- [ ] Transcript identifiers checked.
- [ ] Salmon index generated.

### Quantification

- [ ] Salmon installed.
- [ ] Each sample quantified separately.
- [ ] Quantification files generated.
- [ ] `quant.sf` files checked.
- [ ] Library type reviewed.

### Sample information

- [ ] Sample design matrix prepared.
- [ ] Biological replicates identified.
- [ ] Conditions assigned correctly.
- [ ] Relevant batch or covariate information recorded.

### IsoformSwitchAnalyzeR

- [ ] Package installed.
- [ ] Quantification imported.
- [ ] `switchAnalyzeRlist` created.
- [ ] GTF and FASTA compatibility checked.
- [ ] Low-expression filtering performed.
- [ ] Differential isoform usage tested.
- [ ] Significant switches extracted.
- [ ] ORF analysis performed.
- [ ] Functional annotation added where appropriate.
- [ ] Switch consequences analysed.
- [ ] Plots generated.
- [ ] Results interpreted biologically.

### Reproducibility

- [ ] Software versions recorded.
- [ ] Reference versions recorded.
- [ ] Parameters documented.
- [ ] Original quantification files retained.
- [ ] Final results saved.
- [ ] Limitations documented.

---

## 27. Chapter summary

In this chapter, we learned how to analyse transcript-level expression and isoform switching using IsoformSwitchAnalyzeR.

The main workflow included:

1. Understanding transcript isoforms.
2. Distinguishing gene-level and transcript-level expression.
3. Understanding isoform switching.
4. Quantifying transcript abundance using Salmon.
5. Preparing transcript quantification files.
6. Creating a sample design matrix.
7. Importing transcript-level data into R.
8. Creating a `switchAnalyzeRlist`.
9. Filtering low-expression isoforms.
10. Performing differential isoform usage testing.
11. Identifying isoform switches.
12. Analysing open reading frames.
13. Investigating predicted protein-domain and functional changes.
14. Visualising isoform switches.
15. Interpreting potential biological consequences.

The key concept is that a gene can maintain similar overall expression while changing the relative abundance of its transcript isoforms.

IsoformSwitchAnalyzeR helps identify these changes and investigate their predicted consequences.

Computational predictions should be treated as hypotheses that require additional biological evidence.

---

## 28. References and documentation

- IsoformSwitchAnalyzeR Bioconductor package: https://bioconductor.org/packages/IsoformSwitchAnalyzeR/
- Official IsoformSwitchAnalyzeR vignette: https://bioconductor.org/packages/release/bioc/vignettes/IsoformSwitchAnalyzeR/inst/doc/IsoformSwitchAnalyzeR.html
- IsoformSwitchAnalyzeR GitHub repository: https://github.com/kvittingseerup/IsoformSwitchAnalyzeR
- Salmon documentation: https://salmon.readthedocs.io/
- Kallisto: https://pachterlab.github.io/kallisto/
- RSEM: https://deweylab.github.io/RSEM/
- StringTie: https://ccb.jhu.edu/software/stringtie/
- Bioconductor: https://bioconductor.org/
- DEXSeq: https://bioconductor.org/packages/DEXSeq/
- satuRn: https://bioconductor.org/packages/satuRn/
