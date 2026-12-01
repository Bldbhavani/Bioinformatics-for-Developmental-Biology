
# 02. Bulk RNA-seq Data Sources, GEO, SRA and Data Acquisition

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Identify public repositories containing RNA-seq datasets.
- Understand the purpose of NCBI GEO, SRA and ENA.
- Understand the different accession numbers used in public sequencing repositories.
- Search for bulk RNA-seq experiments using GEO.
- Interpret study descriptions and sample metadata.
- Identify raw sequencing data and processed expression data.
- Use the SRA Run Selector to identify sequencing runs.
- Download sequencing data using the NCBI SRA Toolkit.
- Convert SRA files into FASTQ files.
- Understand paired-end and single-end FASTQ outputs.
- Verify downloaded files and organise them for downstream analysis.

---

## 2. Why use public RNA-seq datasets?

RNA-seq experiments generate large amounts of sequencing data.

Public repositories allow researchers to access previously generated datasets and use them for further analysis.

Public RNA-seq data can be used to:

- Reanalyse published experiments.
- Validate findings from previous studies.
- Compare gene expression between biological conditions.
- Investigate gene expression across tissues.
- Study disease-associated transcriptional changes.
- Explore developmental gene expression.
- Practise bioinformatics workflows.
- Generate new hypotheses from existing datasets.

### 2.1 Why are public datasets useful?

Consider a researcher interested in gene expression during early embryonic development.

Generating a new RNA-seq dataset may require:

- Biological samples.
- Ethical approvals, where applicable.
- Laboratory facilities.
- RNA extraction.
- Library preparation.
- Sequencing.
- Computational resources.

Instead, the researcher may find a suitable public dataset and perform an independent computational analysis.

This can reduce experimental costs and provide access to previously generated data.

However, public datasets must be evaluated carefully before analysis. The experimental design, sample characteristics and data quality should match the research question.

---

## 3. Major public repositories for RNA-seq data

Several repositories provide access to publicly available sequencing datasets.

### 3.1 NCBI Gene Expression Omnibus (GEO)

**GEO** is a public repository maintained by the National Center for Biotechnology Information (NCBI).

Website:

https://www.ncbi.nlm.nih.gov/geo/

GEO contains functional genomics data, including:

- Bulk RNA-seq.
- Single-cell RNA-seq.
- Microarray expression data.
- ChIP-seq.
- ATAC-seq.
- DNA methylation data.
- Other functional genomics experiments.

GEO records provide information about the study, samples, experimental conditions and associated data files.

For sequencing studies, GEO commonly links raw sequencing data to the Sequence Read Archive (SRA).

GEO may also provide processed data files, such as gene expression matrices or count tables.

### 3.2 NCBI Sequence Read Archive (SRA)

The **Sequence Read Archive (SRA)** is an NCBI repository for high-throughput sequencing data.

Website:

https://www.ncbi.nlm.nih.gov/sra

SRA provides access to sequencing data from different experimental technologies.

For RNA-seq, SRA is commonly used to obtain raw sequencing reads.

The archived data are generally accessed through run accession numbers.

SRA Toolkit can download sequencing runs and convert archived data into FASTQ files.

### 3.3 European Nucleotide Archive (ENA)

The **European Nucleotide Archive (ENA)** is maintained by EMBL-EBI.

Website:

https://www.ebi.ac.uk/ena/browser/home

ENA provides access to nucleotide sequence data, including:

- Raw sequencing reads.
- Sequence assemblies.
- Sample information.
- Study information.
- Sequencing experiment records.

ENA is part of the international nucleotide sequence data-sharing framework and exchanges sequence data with other major archives.

It can be used to retrieve sequencing data in FASTQ format when files are available.

### 3.4 Repository comparison

| Repository | Main purpose | Common use in RNA-seq |
|---|---|---|
| GEO | Functional genomics data and experimental metadata | Find studies, samples and processed expression data |
| SRA | Raw high-throughput sequencing data | Retrieve raw sequencing reads |
| ENA | Nucleotide sequence archive | Retrieve raw reads and sequence metadata |

These repositories are connected through international data-sharing arrangements, so the same sequencing experiment may have related records in more than one repository.

### 3.5 Important websites

- NCBI GEO: https://www.ncbi.nlm.nih.gov/geo/
- NCBI SRA: https://www.ncbi.nlm.nih.gov/sra
- NCBI BioProject: https://www.ncbi.nlm.nih.gov/bioproject/
- ENA Browser: https://www.ebi.ac.uk/ena/browser/home

---

## 4. Understanding GEO accession numbers

GEO uses different accession numbers to identify studies, samples and platforms.

Understanding these identifiers is essential when navigating GEO records.

### 4.1 GSE — GEO Series

A GSE accession identifies a GEO Series.

It represents a study or collection of related samples.

Example:

```text
GSE123456
```

A Series record generally contains:

- Study title.
- Study description.
- Experimental design.
- Sample records.
- Organism information.
- Data availability.
- Links to related records.

A GSE record is usually a useful starting point when searching for an RNA-seq experiment.

### 4.2 GSM — GEO Sample

A GSM accession identifies an individual GEO Sample.

Example:

```text
GSM1234567
```

A sample record may include:

- Sample title.
- Organism.
- Tissue or cell type.
- Experimental condition.
- Treatment information.
- Source characteristics.
- Library preparation information.
- Links to associated sequencing data.

A single GSE study usually contains multiple GSM sample records.

### 4.3 GPL — GEO Platform

A GPL accession identifies a GEO Platform.

Example:

```text
GPL12345
```

A platform describes the technology or measurement platform used in an experiment.

For example:

- Microarray platform.
- Sequencing platform.
- Other molecular measurement technologies.

Not every sequencing experiment has a conventional GPL record.

### 4.4 GDS — GEO DataSet

A GDS accession identifies a curated GEO DataSet.

GDS records represent selected and curated GEO experiments that meet the relevant GEO DataSet criteria.

Not every GSE has a corresponding GDS record.

### 4.5 Summary

| Accession | Meaning | Identifies |
|---|---|---|
| GSE | GEO Series | Study |
| GSM | GEO Sample | Individual sample |
| GPL | GEO Platform | Measurement platform |
| GDS | GEO DataSet | Curated dataset |

---

## 5. Understanding SRA accession numbers

SRA uses several accession types to identify different levels of sequencing information.

### 5.1 SRP — SRA Study

An SRP accession identifies an SRA study.

Example:

```text
SRP123456
```

It represents a sequencing study containing related experiments and runs.

### 5.2 SRX — SRA Experiment

An SRX accession identifies an SRA Experiment.

It describes the sequencing experiment and associated library information.

It may include:

- Library strategy.
- Library source.
- Library selection.
- Library layout.
- Sequencing platform.
- Instrument information.

### 5.3 SRR — SRA Run

An SRR accession identifies an individual sequencing run.

Example:

```text
SRR12345678
```

The SRR accession is commonly used when downloading raw sequencing data.

A single biological sample can have more than one sequencing run.

For example, a sample may have been sequenced across multiple runs or lanes.

### 5.4 SRS — SRA Sample

An SRS accession identifies an SRA Sample record.

It describes the biological material associated with the sequencing experiment.

### 5.5 PRJNA — BioProject

A PRJNA accession identifies an NCBI BioProject.

Example:

```text
PRJNA123456
```

A BioProject groups related biological and sequencing experiments under a larger research project.

### 5.6 Accession relationship

A simplified relationship is:

```text
BioProject
    |
    v
Study
    |
    v
Sample
    |
    v
Experiment
    |
    v
Run
```

Example accession types:

```text
PRJNA123456
    |
    v
SRP123456
    |
    v
SRS123456
    |
    v
SRX123456
    |
    v
SRR12345678
```

This is a simplified representation. A study may contain multiple samples, experiments and runs. The exact relationships should be checked in the repository records.

### 5.7 GEO and SRA identifiers

A sequencing experiment may have both GEO and SRA accession numbers.

For example:

| Repository | Example identifier | Purpose |
|---|---|---|
| GEO | GSE123456 | Study record |
| GEO | GSM1234567 | Sample record |
| SRA | SRP123456 | Sequencing study |
| SRA | SRX123456 | Sequencing experiment |
| SRA | SRR12345678 | Sequencing run |

The identifiers above are illustrative.

**Important:** Do not assume that a GSE accession can be downloaded directly as a FASTQ file. Identify the associated SRA run accessions first.

---

## 6. Searching for bulk RNA-seq datasets in GEO

GEO can be searched using keywords, organism names, disease terms, tissue types and experimental conditions.

### 6.1 Open GEO

Visit:

https://www.ncbi.nlm.nih.gov/geo/

Enter a search query related to the research question.

Example:

```text
bulk RNA-seq human breast cancer
```

Other examples:

```text
mouse embryonic development RNA-seq
```

```text
human endometrium RNA-seq
```

```text
gene expression treatment control RNA-seq
```

```text
mouse liver RNA-seq
```

### 6.2 Search using specific biological terms

A broad search may return many unrelated datasets.

A more specific search can improve the results.

Consider including:

- Organism.
- Tissue.
- Cell type.
- Disease.
- Developmental stage.
- Experimental condition.
- Sequencing method.

For example:

```text
Homo sapiens endometrial tissue bulk RNA-seq
```

### 6.3 Identify the correct study

Open a GSE record and review the study description.

Check:

1. Study title.
2. Summary.
3. Overall experimental design.
4. Organism.
5. Sample characteristics.
6. Number of samples.
7. Sequencing technology.
8. Raw sequencing data availability.
9. Processed data availability.
10. Publication information.

Do not select a dataset based only on its title.

The experimental details must match the research question.

---

## 7. Evaluating GEO sample metadata

Sample metadata provide the biological context needed to interpret sequencing data.

Before downloading any files, understand the samples included in the experiment.

### 7.1 Important metadata fields

| Metadata field | Why it matters |
|---|---|
| Sample ID | Identifies each sample |
| Organism | Identifies the species |
| Tissue | Identifies the biological material |
| Cell type | Provides cellular context |
| Condition | Identifies the experimental group |
| Treatment | Describes the experimental exposure |
| Replicate | Identifies biological replication |
| Developmental stage | Important for developmental studies |
| Sex | May be relevant to the research question |
| Age | May influence gene expression |
| Library strategy | Identifies the sequencing approach |
| Library layout | Identifies single-end or paired-end sequencing |
| Platform | Identifies the sequencing technology |

### 7.2 Example sample metadata

Consider a hypothetical RNA-seq study.

| Sample ID | Organism | Tissue | Condition | Replicate |
|---|---|---|---|---:|
| GSM001 | Mouse | Liver | Control | 1 |
| GSM002 | Mouse | Liver | Control | 2 |
| GSM003 | Mouse | Liver | Control | 3 |
| GSM004 | Mouse | Liver | Treatment | 1 |
| GSM005 | Mouse | Liver | Treatment | 2 |
| GSM006 | Mouse | Liver | Treatment | 3 |

This is an illustrative sample table.

The sample labels must be verified against the original study record.

### 7.3 Check biological replicates

Determine whether the study contains independent biological replicates.

For example:

- Three independent control animals.
- Three independent treated animals.

This is different from sequencing the same biological sample three times.

Technical sequencing runs should not automatically be treated as independent biological replicates.

### 7.4 Identify potential confounding variables

Check whether samples differ in:

- Age.
- Sex.
- Tissue source.
- Treatment duration.
- Collection date.
- Experimental batch.
- Sequencing run.

These factors may influence the interpretation of differential expression results.

### 7.5 Important metadata warning

Public datasets do not always contain complete or consistently formatted metadata.

If a required experimental detail is missing, consult:

- The GEO study description.
- Individual GSM records.
- The associated publication.
- Supplementary methods.
- Linked BioProject and SRA records.

Do not invent missing sample information.

---

## 8. Raw sequencing data versus processed expression data

GEO and other repositories may provide different types of data files.

It is important to understand which files are required for a particular analysis.

### 8.1 Raw sequencing data

Raw sequencing data are generally stored as FASTQ files or archived sequencing files that can be converted into FASTQ.

FASTQ files contain:

- Read identifiers.
- Nucleotide sequences.
- Base quality scores.

They are used for read-level analysis.

### 8.2 Processed expression data

Processed data may include:

- Gene count matrices.
- Normalised expression matrices.
- Transcript abundance estimates.
- FPKM values.
- TPM values.
- Differential expression result tables.

These files have already undergone some degree of computational processing.

### 8.3 Raw versus processed data

| Feature | Raw data | Processed data |
|---|---|---|
| Typical format | FASTQ | CSV, TSV, TXT |
| Information | Sequencing reads and quality scores | Gene or transcript expression estimates |
| Read-level QC | Possible | Not possible from a count matrix alone |
| Alignment | Can be performed | Usually already performed if counts are provided |
| Quantification | Can be performed | Usually already performed |
| Reanalysis | Allows a complete read-level workflow | Limited by available processing information |

### 8.4 Which data should you download?

For learning a complete bulk RNA-seq workflow:

**Download raw FASTQ files when:**

- You want to practise FastQC.
- You want to perform read trimming.
- You want to practise genome alignment.
- You want to perform gene-level quantification.
- You want to understand the complete computational workflow.

**Download processed count matrices when:**

- You want to practise DESeq2 or edgeR.
- You want to focus on differential expression.
- Raw sequencing data are too large for your available storage.
- The original count data and necessary metadata are available.

**Important:** Normalised expression values such as TPM or FPKM should not be substituted for raw counts when using standard DESeq2 count-based differential expression workflows.

---

## 9. Finding raw sequencing runs through GEO

A GEO Series record often provides links to related SRA records.

### 9.1 Open the GEO Series record

1. Search for a suitable GSE accession.
2. Open the Series record.
3. Review the study description.
4. Scroll through the sample information.
5. Identify the SRA-related links.

### 9.2 Open the SRA Run Selector

The SRA Run Selector provides a table of sequencing runs associated with a study.

From the relevant GEO or SRA record:

1. Open the SRA link.
2. Navigate to the Run Selector.
3. Review the available sequencing runs.
4. Identify the runs associated with the samples of interest.

The Run Selector can provide information such as:

- Run accession.
- Sample accession.
- Experiment accession.
- Library layout.
- Sequencing platform.
- Number of spots.
- Total bases.
- Other run-level metadata.

### 9.3 Download the run accession list

Select the runs you want to analyse.

Use the Run Selector's download option to obtain a list of run accessions.

An example file named `SRR_Acc_List.txt` may contain:

```text
SRR12345678
SRR12345679
SRR12345680
SRR12345681
```

These are illustrative accessions, not real dataset recommendations.

### 9.4 Check the run-to-sample relationship

Before downloading:

- Confirm which GSM sample each SRR belongs to.
- Confirm the experimental condition.
- Check whether multiple runs belong to the same biological sample.
- Check whether the run is single-end or paired-end.
- Confirm the number of biological replicates.
- Check the sequencing platform and read layout.

Do not assume that one SRR accession always equals one biological sample.

---

## 10. Understanding single-end and paired-end sequencing files

The sequencing layout determines how FASTQ files are generated.

### 10.1 Single-end sequencing

Single-end sequencing reads one end of each DNA fragment.

A single-end run commonly produces one FASTQ file.

Example:

```text
SRR12345678.fastq
```

### 10.2 Paired-end sequencing

Paired-end sequencing reads both ends of each DNA fragment.

It commonly produces two FASTQ files:

```text
SRR12345678_1.fastq
SRR12345678_2.fastq
```

The files represent:

- R1: Read 1.
- R2: Read 2.

The two reads originate from opposite ends of the same library fragment.

### 10.3 Comparison

| Feature | Single-end | Paired-end |
|---|---|---|
| Reads per fragment | One | Two |
| FASTQ files per run | Usually one | Usually two |
| File naming | R1 or single FASTQ | R1 and R2 |
| Alignment information | One read end | Two read ends |
| Typical advantage | Simpler and often less expensive | Additional mapping and fragment information |

### 10.4 Why is paired-end information important?

Paired-end data provide information about both ends of a sequenced fragment.

This can improve:

- Mapping across repetitive regions.
- Alignment confidence in some situations.
- Transcript reconstruction.
- Detection of certain splice junctions.
- Estimation of fragment length.

The benefits depend on the library, read length and analysis method.

---

## 11. Downloading sequencing data using the SRA Toolkit

The NCBI SRA Toolkit is a collection of command-line tools used to access and process sequencing data from SRA.

Official documentation:

https://github.com/ncbi/sra-tools

Important tools include:

| Tool | Purpose |
|---|---|
| `prefetch` | Downloads SRA run data |
| `fasterq-dump` | Converts SRA data into FASTQ |
| `vdb-validate` | Checks the integrity of downloaded SRA data |
| `vdb-config` | Configures SRA Toolkit settings |

### 11.1 Check whether SRA Toolkit is installed

Open Ubuntu.

Run:

```bash
which prefetch
```

```bash
which fasterq-dump
```

Check the version:

```bash
fasterq-dump --version
```

If the commands are not found, install the SRA Toolkit using the official NCBI installation instructions.

Installation documentation:

https://github.com/ncbi/sra-tools/wiki/01.-Downloading-SRA-Toolkit

The toolkit is available for Linux, macOS and Windows.

After installation, ensure that the executable directory is available through the system PATH.

### 11.2 Configure SRA Toolkit

Run:

```bash
vdb-config -i
```

This opens the interactive configuration interface.

Review the configuration and temporary storage settings.

For large sequencing runs, make sure that:

- The download location has enough free space.
- The temporary directory has enough space.
- The toolkit can access the internet.
- The output directory is writable.

The exact configuration options depend on the installed toolkit version.

### 11.3 Create a project directory

Create a directory for the downloaded sequencing data:

```bash
mkdir -p ~/Bulk_RNAseq_Project/{metadata,sra,fastq,logs,temp}
```

Navigate to the project:

```bash
cd ~/Bulk_RNAseq_Project
```

Check the directory structure:

```bash
find . -maxdepth 1 -type d | sort
```

### 11.4 Download one SRA run using `prefetch`

For illustration, the following command uses a placeholder accession.

Replace it with a real SRR accession obtained from the Run Selector.

```bash
prefetch SRR12345678 --output-directory sra
```

The command downloads the run data into the specified directory.

**Important:** The example accession is not a verified public dataset. Use the actual accession from your selected study.

### 11.5 Validate the downloaded SRA file

After downloading:

```bash
vdb-validate sra/SRR12345678/SRR12345678.sra
```

Validation helps check whether the downloaded SRA data are intact.

The exact output depends on the run and toolkit version.

### 11.6 Convert SRA data into FASTQ

Use `fasterq-dump`:

```bash
fasterq-dump sra/SRR12345678/SRR12345678.sra \
    --split-files \
    --outdir fastq \
    --temp temp \
    -e 4 \
    -p
```

Explanation:

| Option | Purpose |
|---|---|
| `--split-files` | Separates paired-end reads into separate FASTQ files |
| `--outdir` | Specifies the FASTQ output directory |
| `--temp` | Specifies temporary storage |
| `-e 4` | Uses four worker threads |
| `-p` | Displays progress |

For paired-end data, the command generally produces:

```text
SRR12345678_1.fastq
SRR12345678_2.fastq
```

For single-end data, it generally produces one FASTQ file.

The output depends on the run's actual library layout.

### 11.7 Compress the FASTQ files

`fasterq-dump` commonly produces uncompressed FASTQ files.

Compress them using gzip:

```bash
gzip fastq/*.fastq
```

The files will become:

```text
SRR12345678_1.fastq.gz
SRR12345678_2.fastq.gz
```

Compression reduces storage requirements.

### 11.8 Check the downloaded files

List the FASTQ files:

```bash
ls -lh fastq/
```

Check their file sizes:

```bash
du -sh fastq/
```

Check the compressed file types:

```bash
file fastq/*.fastq.gz
```

Test gzip integrity:

```bash
gzip -t fastq/*.fastq.gz
```

If the files pass the gzip integrity test, no output or error is normally displayed.

### 11.9 Count FASTQ records

A FASTQ file contains four lines per read record.

For a compressed FASTQ file:

```bash
zcat fastq/SRR12345678_1.fastq.gz | wc -l
```

Calculate the number of reads:

```bash
zcat fastq/SRR12345678_1.fastq.gz | wc -l | awk '{print $1/4}'
```

For paired-end data, repeat the check for R2.

The R1 and R2 files should contain corresponding read pairs.

For very large files, decompressing through `zcat` can take time. Use this check when you need to verify read counts, not as a routine replacement for file integrity checks.

---

## 12. Downloading multiple sequencing runs

A study may contain many SRR accessions.

Instead of downloading each run manually, an accession list can be used.

### 12.1 Create an accession list

Create:

`metadata/SRR_Acc_List.txt`

Example:

```text
SRR12345678
SRR12345679
SRR12345680
```

Replace these illustrative values with real accessions.

### 12.2 Download multiple runs using `prefetch`

```bash
prefetch --option-file metadata/SRR_Acc_List.txt \
    --output-directory sra
```

This downloads the listed runs.

### 12.3 Convert multiple runs

Create a Bash script:

`download_and_convert.sh`

```bash
#!/bin/bash

set -euo pipefail

mkdir -p sra fastq temp logs

while read -r accession
do
    [[ -z "$accession" ]] && continue

    echo "Processing $accession"

    fasterq-dump "sra/$accession/$accession.sra" \
        --split-files \
        --outdir fastq \
        --temp temp \
        -e 4 \
        -p \
        2>&1 | tee "logs/${accession}_fasterq.log"

done < metadata/SRR_Acc_List.txt

echo "FASTQ conversion completed."
```

Make the script executable:

```bash
chmod +x download_and_convert.sh
```

Run:

```bash
./download_and_convert.sh
```

After conversion, compress the FASTQ files:

```bash
gzip fastq/*.fastq
```

**Important:** This is a simple sequential example. It assumes that the `prefetch` downloads have already completed and that each accession is stored in the expected directory structure. For large projects, check available storage and handle failed runs individually.

---

## 13. Estimating storage requirements

Sequencing files can be large.

Before downloading a dataset, estimate how much storage will be needed.

### 13.1 Check available disk space

In Ubuntu:

```bash
df -h
```

This displays available storage for mounted filesystems.

Check the size of your project:

```bash
du -sh ~/Bulk_RNAseq_Project
```

### 13.2 Why does FASTQ conversion require extra space?

The SRA archive is compressed.

During conversion, `fasterq-dump` produces FASTQ files that may be considerably larger than the original archived data.

Temporary files may also be generated during conversion.

Therefore, storage planning should consider:

- Downloaded SRA files.
- Converted FASTQ files.
- Temporary conversion files.
- Compressed FASTQ files.
- Downstream trimmed FASTQ files.
- Alignment files.
- Count matrices and reports.

### 13.3 Practical storage advice

- Download only the samples required for the analysis.
- Check the run sizes before downloading.
- Use a project directory on a filesystem with sufficient space.
- Avoid keeping unnecessary duplicate FASTQ files.
- Remove temporary files only after confirming that conversion completed successfully.
- Preserve the original raw data when storage permits.

---

## 14. Alternative: Downloading FASTQ files from ENA

ENA provides access to sequencing data and can offer direct FASTQ download links when the files are available.

Website:

https://www.ebi.ac.uk/ena/browser/home

### 14.1 Search ENA

1. Open the ENA Browser.
2. Search using an accession such as SRR, ERR or DRR.
3. Open the relevant run record.
4. Review the sample and experiment information.
5. Locate the available FASTQ files or download links.

### 14.2 Download using a direct URL

If ENA provides a valid FASTQ download URL, it can be downloaded using `wget`.

Example:

```bash
wget "FASTQ_DOWNLOAD_URL" -O sample_R1.fastq.gz
```

Replace `FASTQ_DOWNLOAD_URL` with the actual URL displayed by ENA.

For paired-end data, identify and download both R1 and R2 files.

### 14.3 Verify the downloaded file

```bash
file sample_R1.fastq.gz
```

```bash
gzip -t sample_R1.fastq.gz
```

If the repository provides an MD5 checksum, compare it with the downloaded file:

```bash
md5sum sample_R1.fastq.gz
```

Use the checksum supplied by the repository for comparison.

Do not assume that every ENA record has identical download options or file availability.

---

## 15. Organising downloaded FASTQ files

Consistent file naming is important for downstream processing.

### 15.1 Recommended file naming

For paired-end sequencing:

```text
Control_1_R1.fastq.gz
Control_1_R2.fastq.gz

Control_2_R1.fastq.gz
Control_2_R2.fastq.gz

Treatment_1_R1.fastq.gz
Treatment_1_R2.fastq.gz

Treatment_2_R1.fastq.gz
Treatment_2_R2.fastq.gz
```

For single-end sequencing:

```text
Control_1.fastq.gz
Control_2.fastq.gz
Treatment_1.fastq.gz
Treatment_2.fastq.gz
```

### 15.2 Keep a mapping table

Maintain a table connecting original run accessions to biological samples.

Example:

| Sample ID | Condition | GEO Sample | SRA Run | Read layout |
|---|---|---|---|---|
| Control_1 | Control | GSM001 | SRR001 | Paired-end |
| Control_2 | Control | GSM002 | SRR002 | Paired-end |
| Treatment_1 | Treatment | GSM003 | SRR003 | Paired-end |
| Treatment_2 | Treatment | GSM004 | SRR004 | Paired-end |

The accessions above are illustrative.

If a sample contains multiple sequencing runs, record every run and its relationship to the biological sample.

### 15.3 Why retain original accession names?

Original accession identifiers help maintain traceability.

They allow researchers to connect downloaded files to:

- Repository records.
- Original sequencing experiments.
- Sample metadata.
- Published studies.

If files are renamed for analysis, retain the original accession in the metadata table.

---

## 16. Common data acquisition problems

| Problem | Possible reason | What to check |
|---|---|---|
| GEO search returns irrelevant studies | Search query is too broad | Add organism, tissue and experiment details |
| Raw FASTQ files are not visible in GEO | Raw reads may be stored in SRA | Open the linked SRA record |
| `prefetch` command not found | SRA Toolkit is not installed or PATH is incorrect | Check installation and PATH |
| Download fails | Network interruption or incomplete download | Retry `prefetch` |
| `fasterq-dump` fails | Insufficient disk space or invalid input | Check storage and downloaded SRA data |
| Conversion takes a long time | Large sequencing run or limited resources | Check file size, threads and storage |
| Only one FASTQ file is generated | Run may be single-end | Check library layout in SRA metadata |
| R1 and R2 files are missing | Incorrect run or conversion settings | Check run layout and command options |
| FASTQ files are very large | Uncompressed output | Compress using gzip |
| Sample names are unclear | Repository metadata is incomplete | Review GSM, SRA and publication records |
| Several runs belong to one sample | Multiple sequencing runs or lanes | Map all runs to the same biological sample |

### Important troubleshooting principles

- Never rename an arbitrary file to `.fastq` simply because its extension looks incorrect.
- Check the actual file format before changing file names.
- Do not assume that every SRR run represents an independent biological replicate.
- Do not delete an incomplete download before checking whether it can be resumed.
- Do not begin downstream analysis until the correct samples and sequencing layout have been verified.

---

## 17. Practical workflow checklist

Before starting downstream analysis, confirm the following.

### Dataset selection

- [ ] The study matches the research question.
- [ ] The organism is correct.
- [ ] The tissue or cell type is appropriate.
- [ ] The experimental conditions are understood.
- [ ] Biological replicates are identified.
- [ ] Potential confounding variables have been reviewed.

### Repository information

- [ ] GSE accession is recorded, if applicable.
- [ ] GSM sample accessions are recorded, if applicable.
- [ ] SRA run accessions are recorded.
- [ ] Study and publication information are saved.
- [ ] Sample metadata are available.

### Data acquisition

- [ ] Raw or processed data requirements are clear.
- [ ] Single-end or paired-end layout is confirmed.
- [ ] Downloaded files correspond to the intended samples.
- [ ] Downloaded data have been checked for integrity.
- [ ] Sufficient storage is available.
- [ ] Original run identifiers are retained.

### Project organisation

- [ ] FASTQ files are stored in the correct directory.
- [ ] R1 and R2 files are correctly paired.
- [ ] Sample metadata are saved.
- [ ] File names are consistent.
- [ ] Download and conversion logs are retained.

---

## 18. Key takeaways

- Public repositories provide access to previously generated sequencing data.
- GEO is useful for discovering functional genomics studies and sample metadata.
- SRA is commonly used to retrieve raw sequencing data.
- ENA provides another route to access sequencing reads.
- GSE identifies a GEO Series, GSM identifies a GEO Sample and SRR identifies an SRA Run.
- A biological sample may have multiple sequencing runs.
- Raw FASTQ data and processed expression matrices serve different purposes.
- The SRA Toolkit provides tools such as `prefetch` and `fasterq-dump`.
- Paired-end sequencing generally produces separate R1 and R2 FASTQ files.
- Metadata must be checked before downloading and analysing data.
- Storage planning is important because FASTQ files can be large.
- Every downloaded file should remain traceable to its original repository accession.

---

## 19. References and further reading

1. NCBI Gene Expression Omnibus (GEO).  
   https://www.ncbi.nlm.nih.gov/geo/

2. GEO Frequently Asked Questions.  
   https://www.ncbi.nlm.nih.gov/geo/info/faq.html

3. GEO Data Download Documentation.  
   https://www.ncbi.nlm.nih.gov/geo/info/download.html

4. NCBI Sequence Read Archive (SRA).  
   https://www.ncbi.nlm.nih.gov/sra

5. NCBI SRA Toolkit.  
   https://github.com/ncbi/sra-tools

6. SRA Toolkit: `prefetch` and `fasterq-dump` documentation.  
   https://github.com/ncbi/sra-tools/wiki/08.-prefetch-and-fasterq-dump

7. European Nucleotide Archive (ENA).  
   https://www.ebi.ac.uk/ena/browser/home

8. NCBI BioProject.  
   https://www.ncbi.nlm.nih.gov/bioproject/

---

**End of Chapter 02**
