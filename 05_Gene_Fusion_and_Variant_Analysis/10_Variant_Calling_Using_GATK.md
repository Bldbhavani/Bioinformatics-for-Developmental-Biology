
# 10. Variant Calling Using GATK

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the purpose of variant calling in WES analysis.
- Explain how sequencing reads provide evidence of genetic variants.
- Distinguish between germline and somatic variants.
- Understand the role of GATK in variant analysis.
- Identify the BAM and reference files required for variant calling.
- Understand the importance of reference genome consistency.
- Understand base quality score recalibration (BQSR).
- Perform germline variant calling using GATK HaplotypeCaller.
- Understand GVCF output and joint genotyping.
- Perform somatic variant calling using GATK Mutect2.
- Understand the purpose of FilterMutectCalls.
- Interpret basic VCF fields.
- Prepare variant files for downstream filtering and annotation.

---

## 2. Introduction to variant calling

After sequencing reads have been aligned to a reference genome, the next step is to identify differences between the sample DNA and the reference sequence.

These differences are called genetic variants.

Variant calling is the process of identifying potential genetic variations using sequencing evidence.

Examples include:

- Single-nucleotide variants (SNVs).
- Insertions.
- Deletions.
- Small insertion-deletion variants (indels).

### Example

Reference sequence:

```text
ATGCTAGCTAGC
```

Sample sequence:

```text
ATGCTGGCTAGC
```

The sequences differ at one nucleotide.

Reference:

```text
ATGCTA G CTAGC
```

Sample:

```text
ATGCTG G CTAGC
```

The A-to-G difference represents a single-nucleotide substitution.

A variant caller examines sequencing reads to determine whether such differences are supported by sufficient evidence.

### Why is variant calling important?

Variant calling helps researchers:

- Identify genetic differences between samples and reference genomes.
- Detect potentially disease-associated variants.
- Study inherited genetic variation.
- Identify mutations in tumour samples.
- Investigate genetic mechanisms underlying disease.
- Generate candidate variants for further interpretation.

---

## 3. Where does variant calling fit into WES analysis?

The WES workflow includes several stages.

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
Read alignment
     BWA-MEM
       |
       v
SAM processing
       |
       v
BAM conversion and sorting
       |
       v
Duplicate marking
       |
       v
Alignment quality control
       |
       v
Variant calling
       |
       v
Variant filtering
       |
       v
Variant annotation
       |
       v
Biological interpretation
```

This chapter focuses on variant calling using GATK.

---

## 4. Introduction to GATK

GATK stands for **Genome Analysis Toolkit**.

It is a software toolkit developed by the Broad Institute for analysing high-throughput sequencing data.

GATK provides tools for:

- Variant discovery.
- Variant calling.
- Variant filtering.
- Base quality score recalibration.
- Genotype refinement.
- Somatic mutation analysis.

It is widely used in germline and somatic variant analysis workflows.

### Important GATK tools

| Tool | Purpose |
|---|---|
| HaplotypeCaller | Germline variant calling |
| GenotypeGVCFs | Joint genotyping from GVCF files |
| Mutect2 | Somatic variant calling |
| FilterMutectCalls | Filtering somatic variant calls |
| BaseRecalibrator | Estimates systematic base-quality score errors |
| ApplyBQSR | Applies base quality score recalibration |
| SelectVariants | Selects variants from a VCF |
| VariantFiltration | Applies filtering criteria to variants |
| GatherVcfs | Combines compatible VCF files |

The choice of tool depends on the biological question and experimental design.

---

## 5. Germline and somatic variants

Before choosing a variant caller, it is important to understand the difference between germline and somatic variants.

### 5.1 Germline variants

Germline variants are genetic changes that are present in the germline and may be inherited from parents.

They can be present throughout the body, although their observed allele fractions may vary due to biological and technical factors.

Examples include inherited variants associated with:

- Cystic fibrosis.
- Sickle cell disease.
- Some hereditary cancer syndromes.

Germline variant analysis is commonly performed using GATK HaplotypeCaller.

### 5.2 Somatic variants

Somatic variants arise in cells during an individual's lifetime.

They are not necessarily inherited.

They may be present only in a subset of cells or tissues.

Somatic variants are particularly important in cancer research.

Examples include mutations affecting:

- Tumour suppressor genes.
- Oncogenes.
- DNA repair genes.
- Cell signalling pathways.

Somatic variant analysis is commonly performed using GATK Mutect2.

### 5.3 Comparison

| Feature | Germline variants | Somatic variants |
|---|---|---|
| Origin | Germline | Acquired in cells |
| Inheritance | May be inherited | Usually not inherited |
| Distribution | May be widespread in the body | May be restricted to particular tissues or cell populations |
| Common analysis | HaplotypeCaller | Mutect2 |
| Matched normal | Useful in some study designs | Particularly valuable for tumour-normal analysis |

### Important

HaplotypeCaller and Mutect2 are designed for different biological questions.

They should not be treated as interchangeable variant callers.

---

## 6. Understanding the input files

Variant calling requires correctly prepared alignment data and reference resources.

### Common input files

| File | Purpose |
|---|---|
| Reference FASTA | Reference genome sequence |
| Reference FASTA index (`.fai`) | Allows efficient reference access |
| Sequence dictionary (`.dict`) | Contains reference sequence metadata |
| BAM | Aligned sequencing reads |
| BAM index (`.bai`) | Allows efficient regional access |
| Known-sites VCF | Known variants used in some recalibration workflows |
| Germline resource | Population variant resource used by Mutect2 |
| Panel of normals | Helps identify recurrent technical artefacts in somatic analysis |

### Example directory structure

```text
WES_Analysis/
|
|-- reference/
|   |
|   |-- GRCh38/
|       |
|       |-- GRCh38.fa
|       |-- GRCh38.fa.fai
|       |-- GRCh38.dict
|
|-- alignment/
|   |
|   |-- sample_A_markdup.bam
|   |-- sample_A_markdup.bam.bai
|
|-- variants/
|
|-- logs/
```

### Important

The reference assembly used during alignment must match the assembly used during variant calling.

For example, do not align reads against GRCh38 and then perform variant calling using a GRCh37 reference.

---

## 7. Prepare the reference genome for GATK

GATK requires reference-related index files.

We will use the reference genome prepared in the previous chapters.

Move to the project directory:

```bash
cd ~/WES_Analysis
```

Set the reference path:

```bash
REF="reference/GRCh38/GRCh38.fa"
```

Check that the FASTA file exists:

```bash
ls -lh "$REF"
```

### 7.1 Generate the FASTA index

If it does not already exist, run:

```bash
samtools faidx "$REF"
```

This generates:

```text
GRCh38.fa.fai
```

### 7.2 Generate the sequence dictionary

GATK uses a sequence dictionary containing reference sequence metadata.

Generate it using:

```bash
gatk CreateSequenceDictionary \
    -R "$REF" \
    -O reference/GRCh38/GRCh38.dict
```

This generates:

```text
GRCh38.dict
```

### 7.3 Check the reference files

```bash
ls -lh reference/GRCh38/
```

The directory should contain:

```text
GRCh38.fa
GRCh38.fa.fai
GRCh38.dict
```

BWA index files should also remain available for alignment.

**Important:** The FASTA index, sequence dictionary and BWA index are different resources. They serve different purposes.

---

## 8. Check the BAM input

Before variant calling, confirm that the alignment file is available.

Example:

```text
alignment/sample_A_markdup.bam
```

Set the BAM path:

```bash
BAM="alignment/sample_A_markdup.bam"
```

Check the BAM file:

```bash
ls -lh "$BAM"
```

Check the BAM index:

```bash
ls -lh "${BAM}.bai"
```

If the BAM index is missing, create it:

```bash
samtools index "$BAM"
```

### Check BAM integrity

```bash
samtools quickcheck "$BAM"
```

A successful check normally produces no output.

### Inspect the BAM header

```bash
samtools view -H "$BAM"
```

Check the read groups:

```bash
samtools view -H "$BAM" | grep "^@RG"
```

Confirm that the sample identifier is correct.

### Check alignment statistics

```bash
samtools flagstat "$BAM"
```

Review the output before proceeding.

---

## 9. Base Quality Score Recalibration (BQSR)

Base quality scores describe the confidence associated with individual sequencing base calls.

However, sequencing technologies can introduce systematic errors.

For example:

- Certain sequencing cycles may have higher error rates.
- Specific sequence contexts may affect base-calling accuracy.
- Machine-related effects may influence quality estimates.

Base Quality Score Recalibration (BQSR) is a GATK process that models systematic patterns of base-quality score errors.

It uses known variant sites to help distinguish genuine biological variation from sequencing-related mismatches.

### Why is BQSR useful?

BQSR can improve the accuracy of reported base-quality scores before variant calling.

The process involves two main steps:

1. BaseRecalibrator.
2. ApplyBQSR.

### Important requirement

BQSR generally requires a known-sites variant resource compatible with the reference genome.

For example, a known-sites VCF used with GRCh38 must be appropriate for GRCh38.

Do not use an arbitrary VCF from a different assembly.

BQSR is not automatically appropriate for every dataset. The decision depends on the sequencing platform, pipeline requirements and availability of suitable known-sites resources.

---

## 10. Run BaseRecalibrator

First, identify a suitable known-sites VCF.

Example placeholder path:

```bash
KNOWN_SITES="reference/GRCh38/known_sites.vcf.gz"
```

The file must be an actual, compatible known-sites resource.

Set the output table:

```bash
RECAL_TABLE="alignment/sample_A_recal_data.table"
```

Run:

```bash
gatk BaseRecalibrator \
    -R "$REF" \
    -I "$BAM" \
    --known-sites "$KNOWN_SITES" \
    -O "$RECAL_TABLE"
```

### Explanation

| Parameter | Purpose |
|---|---|
| `BaseRecalibrator` | Estimates systematic quality-score errors |
| `-R` | Reference genome |
| `-I` | Input BAM |
| `--known-sites` | Known variant resource |
| `-O` | Recalibration table output |

The output is a recalibration table.

### Inspect the output

```bash
ls -lh "$RECAL_TABLE"
```

The table stores information used in the next step.

---

## 11. Apply BQSR

Use `ApplyBQSR` to generate a recalibrated BAM.

Set the output path:

```bash
RECAL_BAM="alignment/sample_A_recalibrated.bam"
```

Run:

```bash
gatk ApplyBQSR \
    -R "$REF" \
    -I "$BAM" \
    --bqsr-recal-file "$RECAL_TABLE" \
    -O "$RECAL_BAM"
```

Index the recalibrated BAM:

```bash
samtools index "$RECAL_BAM"
```

Set the recalibrated BAM as the input for subsequent variant calling:

```bash
BAM="$RECAL_BAM"
```

### Important

If the selected pipeline does not require BQSR, use the appropriate duplicate-marked BAM instead.

Do not run BQSR without a suitable known-sites resource or simply because it appears in another workflow.

---

## 12. Germline variant calling using HaplotypeCaller

HaplotypeCaller is a GATK tool used for germline variant discovery.

It identifies potential variants by examining aligned sequencing reads and evaluating possible haplotypes in active genomic regions.

### What is a haplotype?

A haplotype is a combination of genetic variants present together on a single DNA molecule or chromosome.

HaplotypeCaller uses local assembly to evaluate possible sequence configurations in regions where variation is suspected.

This helps it detect:

- Single-nucleotide variants.
- Insertions.
- Deletions.
- Nearby combinations of variants.

### Why use HaplotypeCaller?

It is commonly used to identify germline variants from WES and whole-genome sequencing data.

### Basic workflow

```text
Aligned BAM
     |
     v
HaplotypeCaller
     |
     v
GVCF output
     |
     v
GenotypeGVCFs
     |
     v
Jointly genotyped VCF
     |
     v
Variant filtering
     |
     v
Variant annotation
```

---

## 13. Understand VCF and GVCF

Before running HaplotypeCaller, it is important to distinguish between VCF and GVCF.

### VCF

VCF stands for Variant Call Format.

It stores information about genetic variants.

A VCF generally contains records describing variant positions and alleles.

### GVCF

GVCF is a genomic VCF produced by GATK in reference-confidence mode.

It contains variant information and additional reference-confidence information across genomic regions.

GVCF files are commonly used as intermediate files for joint genotyping.

### Why use GVCF?

For multi-sample germline studies, each sample can first be processed independently to generate a GVCF.

These GVCFs can then be combined during joint genotyping.

This helps evaluate genotypes across samples consistently.

---

## 14. Run HaplotypeCaller in GVCF mode

Create the variants directory if it does not exist:

```bash
mkdir -p variants/germline
```

Set the output path:

```bash
GVCF="variants/germline/sample_A.g.vcf.gz"
```

Run:

```bash
gatk HaplotypeCaller \
    -R "$REF" \
    -I "$BAM" \
    -O "$GVCF" \
    -ERC GVCF
```

### Explanation

| Parameter | Purpose |
|---|---|
| `HaplotypeCaller` | Performs germline variant calling |
| `-R` | Reference genome |
| `-I` | Input BAM |
| `-O` | Output GVCF |
| `-ERC GVCF` | Enables GVCF reference-confidence output |

The output is:

```text
sample_A.g.vcf.gz
```

The exact output content depends on the sample and sequencing data.

### Important

The command above illustrates GVCF generation for one sample.

For a multi-sample study, generate a GVCF for each sample before joint genotyping.

---

## 15. Joint genotyping using GenotypeGVCFs

When multiple samples are analysed, their GVCF files can be combined and jointly genotyped.

This is commonly performed using:

- CombineGVCFs, or
- GenomicsDBImport followed by GenotypeGVCFs.

The best approach depends on the number of samples and the analysis workflow.

### 15.1 Example: one sample

For a small one-sample demonstration, the GVCF can be used directly for genotyping.

```bash
gatk GenotypeGVCFs \
    -R "$REF" \
    -V variants/germline/sample_A.g.vcf.gz \
    -O variants/germline/sample_A_genotyped.vcf.gz
```

### 15.2 Example: combine multiple GVCFs

For a small cohort, CombineGVCFs can combine sample GVCFs.

Example:

```bash
gatk CombineGVCFs \
    -R "$REF" \
    -V variants/germline/sample_A.g.vcf.gz \
    -V variants/germline/sample_B.g.vcf.gz \
    -V variants/germline/sample_C.g.vcf.gz \
    -O variants/germline/cohort.g.vcf.gz
```

Then run joint genotyping:

```bash
gatk GenotypeGVCFs \
    -R "$REF" \
    -V variants/germline/cohort.g.vcf.gz \
    -O variants/germline/cohort_genotyped.vcf.gz
```

### 15.3 Larger cohorts

For larger cohorts, GenomicsDBImport is commonly used to import GVCFs into a GenomicsDB workspace before joint genotyping.

This is more scalable than combining many GVCFs into a single intermediate file.

The workflow requires a suitable interval list or genomic interval definition.

### Important

Joint genotyping is not the same as simply merging independently called VCF files.

It evaluates genotype information across samples using the GVCF reference-confidence data.

---

## 16. Somatic variant calling using Mutect2

Mutect2 is a GATK tool designed to identify somatic mutations.

It is commonly used in cancer sequencing analysis.

Unlike germline variant calling, somatic analysis aims to identify mutations acquired in tumour cells.

### Tumour-normal sequencing

A common design includes:

- Tumour sample.
- Matched normal sample.

The matched normal helps distinguish tumour-specific variants from inherited variants.

### Example

```text
Patient
  |
  |-- Tumour DNA
  |
  |-- Normal DNA
```

By comparing tumour and normal sequencing data, potential somatic variants can be identified.

### Why is matched normal useful?

It helps identify:

- Inherited germline variants.
- Tumour-specific mutations.
- Variants shared between tumour and normal tissue.

Matched normal data can improve somatic variant interpretation.

However, tumour-only analysis is also possible when a matched normal sample is unavailable, although additional uncertainty remains.

---

## 17. Run Mutect2 for tumour-normal analysis

Create the somatic output directory:

```bash
mkdir -p variants/somatic
```

Set the input paths:

```bash
TUMOR_BAM="alignment/tumor_markdup.bam"
NORMAL_BAM="alignment/normal_markdup.bam"
```

Set the output path:

```bash
SOMATIC_VCF="variants/somatic/tumor_unfiltered.vcf.gz"
```

Run:

```bash
gatk Mutect2 \
    -R "$REF" \
    -I "$TUMOR_BAM" \
    -I "$NORMAL_BAM" \
    -normal NORMAL_SAMPLE \
    -tumor TUMOR_SAMPLE \
    -O "$SOMATIC_VCF"
```

### Explanation

| Parameter | Purpose |
|---|---|
| `Mutect2` | Performs somatic variant calling |
| `-R` | Reference genome |
| `-I` | Input BAM files |
| `-normal` | Matched normal sample identifier |
| `-tumor` | Tumour sample identifier |
| `-O` | Output VCF |

The sample identifiers must match the sample names in the BAM read group metadata.

Check them using:

```bash
samtools view -H "$TUMOR_BAM" | grep "^@RG"
```

And:

```bash
samtools view -H "$NORMAL_BAM" | grep "^@RG"
```

### Important

The example assumes that both BAM files contain the expected sample metadata.

Use the actual sample identifiers from the BAM headers.

---

## 18. Mutect2 supporting resources

Mutect2 can use additional resources to improve somatic variant analysis.

Common resources include:

### 18.1 Germline resource

A population-based germline resource helps Mutect2 evaluate the probability that a variant is inherited rather than somatic.

Example:

```bash
GERMLINE_RESOURCE="reference/GRCh38/af-only-gnomad.vcf.gz"
```

The resource must be compatible with the reference assembly.

### 18.2 Panel of normals

A panel of normals (PoN) is generated from normal samples.

It helps identify recurrent technical artefacts that may appear across sequencing samples.

Example:

```bash
PON="reference/GRCh38/pon.vcf.gz"
```

### 18.3 Use the resources in Mutect2

An example command is:

```bash
gatk Mutect2 \
    -R "$REF" \
    -I "$TUMOR_BAM" \
    -I "$NORMAL_BAM" \
    -normal NORMAL_SAMPLE \
    -tumor TUMOR_SAMPLE \
    --germline-resource "$GERMLINE_RESOURCE" \
    --panel-of-normals "$PON" \
    -O "$SOMATIC_VCF"
```

### Important

The germline resource and panel of normals are optional inputs depending on the workflow.

Do not use placeholder paths as though they were real files.

Obtain the appropriate resources for the selected reference assembly and document their versions.

---

## 19. Filter somatic variants using FilterMutectCalls

Mutect2 produces candidate somatic variant calls.

These calls require additional filtering.

GATK provides FilterMutectCalls for this purpose.

### Why is filtering necessary?

Not every candidate variant represents a genuine somatic mutation.

Potential sources of false-positive calls include:

- Sequencing errors.
- Mapping artefacts.
- Contamination.
- Low-quality evidence.
- Germline variation.
- Other technical effects.

FilterMutectCalls evaluates candidate calls using statistical and technical evidence.

### Run FilterMutectCalls

```bash
gatk FilterMutectCalls \
    -R "$REF" \
    -V variants/somatic/tumor_unfiltered.vcf.gz \
    -O variants/somatic/tumor_filtered.vcf.gz
```

### Explanation

| Parameter | Purpose |
|---|---|
| `FilterMutectCalls` | Filters candidate somatic variants |
| `-R` | Reference genome |
| `-V` | Input Mutect2 VCF |
| `-O` | Filtered VCF |

### Understand FILTER values

A filtered VCF may contain records with:

```text
PASS
```

or filtering labels indicating why a record did not pass.

Do not automatically interpret every non-PASS record as biologically irrelevant.

Review the filtering annotations and analysis objectives.

---

## 20. Additional Mutect2 workflow outputs

A complete somatic workflow may include additional analysis steps.

For example:

- Estimating contamination.
- Identifying tumour sample orientation artefacts.
- Evaluating read support.
- Reviewing matched-normal evidence.
- Inspecting candidate variants.

These steps depend on the study design and the available sequencing data.

A simplified somatic workflow is:

```text
Tumour BAM
     |
     |
Normal BAM
     |
     v
   Mutect2
     |
     v
Candidate somatic VCF
     |
     v
FilterMutectCalls
     |
     v
Filtered somatic VCF
     |
     v
Variant annotation
     |
     v
Biological interpretation
```

For a production-quality tumour analysis, follow the complete GATK somatic best-practices workflow appropriate to the data.

---

## 21. Understand the VCF output format

VCF stands for Variant Call Format.

It is a standard format for storing genetic variant information.

A VCF file contains:

1. Metadata lines.
2. A column header.
3. Variant records.

### Example VCF header

```text
##fileformat=VCFv4.2
##reference=GRCh38
#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT sample_A
```

### Important VCF columns

| Column | Description |
|---|---|
| CHROM | Chromosome or reference sequence |
| POS | Variant position |
| ID | Variant identifier |
| REF | Reference allele |
| ALT | Alternate allele |
| QUAL | Variant quality score |
| FILTER | Filtering status |
| INFO | Additional variant information |
| FORMAT | Genotype field definitions |
| Sample column | Sample-specific genotype information |

### Example variant record

```text
chr1  123456  .  A  G  100  PASS  .  GT:DP  0/1:40
```

This is an illustrative example, not an actual result.

Interpretation:

- `chr1`: Chromosome 1.
- `123456`: Genomic position.
- `A`: Reference allele.
- `G`: Alternate allele.
- `100`: Quality score.
- `PASS`: Passed the applied filter.
- `GT`: Genotype field.
- `DP`: Read depth.
- `0/1`: Heterozygous genotype.
- `40`: Read depth value reported for this genotype field.

The exact fields available depend on the variant caller and output configuration.

---

## 22. Understanding genotype notation

Genotype information describes the alleles observed in a sample.

Common diploid genotype representations include:

| Genotype | Meaning |
|---|---|
| `0/0` | Homozygous reference |
| `0/1` | Heterozygous |
| `1/1` | Homozygous alternate |
| `./.` | Missing genotype |

The numbers represent alleles:

- `0` = Reference allele.
- `1` = First alternate allele.
- `2` = Second alternate allele, when present.

A forward slash indicates an unphased genotype.

A vertical bar indicates a phased genotype.

For example:

```text
0|1
```

indicates that the alleles have phase information.

---

## 23. Inspect VCF files

GATK commonly produces compressed VCF files ending in:

```text
.vcf.gz
```

These files are often accompanied by an index.

### View the VCF header

```bash
bcftools view -h variants/germline/sample_A_genotyped.vcf.gz
```

### View variant records

```bash
bcftools view -H variants/germline/sample_A_genotyped.vcf.gz | head
```

### Count variant records

```bash
bcftools view -H variants/germline/sample_A_genotyped.vcf.gz | wc -l
```

### Check whether BCFtools is installed

```bash
which bcftools
```

Check its version:

```bash
bcftools --version
```

BCFtools is a separate toolkit used for working with VCF and BCF files.

If it is not installed, one possible Ubuntu installation method is:

```bash
sudo apt update
sudo apt install bcftools -y
```

### Important

Do not confuse the number of VCF records with the number of clinically relevant variants.

A VCF may contain many candidate calls that require filtering and annotation.

---

## 24. Important variant-calling considerations

### 24.1 Sequencing depth

Sequencing depth describes the number of reads covering a genomic position.

Low coverage can reduce confidence in variant detection.

### 24.2 Allele balance

Allele balance describes the relative support for reference and alternate alleles.

For a diploid heterozygous variant, approximately balanced support may be expected under suitable conditions.

However, actual allele balance can vary due to:

- Sequencing bias.
- Mapping bias.
- Copy-number changes.
- Tumour purity.
- Biological variation.

### 24.3 Mapping quality

Poorly mapped reads may provide unreliable variant evidence.

### 24.4 Base quality

Low-quality base calls can increase the possibility of false-positive variant calls.

### 24.5 Reference assembly

The reference assembly must remain consistent throughout the workflow.

### 24.6 Sample contamination

Contamination can affect genotype and variant interpretation.

### 24.7 Capture coverage

WES targets selected genomic regions.

Not all genomic positions are covered equally.

Some regions may have insufficient coverage for reliable variant detection.

---

## 25. Organise variant-calling outputs

A recommended directory structure is:

```text
WES_Analysis/
|
|-- variants/
|   |
|   |-- germline/
|   |   |
|   |   |-- sample_A.g.vcf.gz
|   |   |-- sample_A_genotyped.vcf.gz
|   |   |-- cohort.g.vcf.gz
|   |   |-- cohort_genotyped.vcf.gz
|   |
|   |-- somatic/
|       |
|       |-- tumor_unfiltered.vcf.gz
|       |-- tumor_filtered.vcf.gz
|
|-- logs/
|
|-- alignment/
|
|-- reference/
```

Keep germline and somatic results separate.

This makes it easier to identify the biological question associated with each analysis.

---

## 26. Troubleshooting

| Problem | Possible cause | What to check |
|---|---|---|
| GATK command not found | GATK not installed or not in PATH | Check `which gatk` |
| Reference index missing | FASTA index not generated | Run `samtools faidx` |
| Sequence dictionary missing | GATK dictionary not generated | Run `CreateSequenceDictionary` |
| BAM index missing | BAM not indexed | Run `samtools index` |
| Reference mismatch error | Inconsistent reference assemblies | Check reference files and metadata |
| Missing read group information | Read groups were not added | Inspect BAM header |
| BQSR fails | Incompatible or missing known-sites resource | Check resource assembly and file |
| HaplotypeCaller fails | Invalid input BAM or reference | Inspect BAM and GATK logs |
| GVCF output missing | Incorrect command or insufficient resources | Inspect command and error messages |
| GenotypeGVCFs fails | Incompatible GVCF or reference | Check input GVCFs and assembly |
| Mutect2 sample-name error | Incorrect tumour or normal identifier | Check BAM read group sample names |
| FilterMutectCalls fails | Invalid input VCF or missing resources | Inspect Mutect2 output and logs |

### Useful commands

Check GATK:

```bash
gatk --version
```

Check reference files:

```bash
ls -lh reference/GRCh38/
```

Check BAM files:

```bash
ls -lh alignment/
```

Check variant outputs:

```bash
ls -lh variants/
```

Check available disk space:

```bash
df -h
```

Check available memory:

```bash
free -h
```

---

## 27. Chapter summary

Variant calling identifies potential genetic differences between sequencing data and a reference genome.

Key points:

- Variant calling is performed after read alignment and BAM processing.
- Germline variants may be inherited.
- Somatic variants arise in cells during an individual's lifetime.
- GATK is a widely used toolkit for variant analysis.
- HaplotypeCaller is used for germline variant calling.
- GVCF output supports joint genotyping.
- GenotypeGVCFs produces genotyped VCF output.
- Mutect2 is used for somatic variant calling.
- Matched normal samples help identify tumour-specific variants.
- FilterMutectCalls filters candidate somatic calls.
- BQSR models systematic base-quality score errors.
- VCF files store variant information.
- Genotype notation describes the alleles observed in a sample.
- Coverage, mapping quality and base quality affect variant confidence.
- Reference genome consistency is essential throughout the workflow.

The next chapter will focus on filtering, interpreting and annotating variants using VCF tools and Ensembl Variant Effect Predictor (VEP).

---

## 28. Further reading and official documentation

- [GATK documentation](https://gatk.broadinstitute.org/)
- [GATK HaplotypeCaller](https://gatk.broadinstitute.org/hc/en-us/articles/360037225632-HaplotypeCaller)
- [GATK Mutect2](https://gatk.broadinstitute.org/hc/en-us/articles/360037593851-Mutect2)
- [GATK FilterMutectCalls](https://gatk.broadinstitute.org/hc/en-us/articles/360037423891-FilterMutectCalls)
- [GATK germline short variant discovery](https://gatk.broadinstitute.org/hc/en-us/articles/360035890471-Germline-short-variant-discovery-SNPs-Indels)
- [GATK somatic short variant discovery](https://gatk.broadinstitute.org/hc/en-us/articles/360035894731-Somatic-short-variant-discovery-SNVs-Indels)
- [VCF format specifications](https://samtools.github.io/hts-specs/VCFv4.3.pdf)
- [BCFtools documentation](https://samtools.github.io/bcftools/bcftools.html)

---

## 29. Completion checklist

- [ ] Understand the purpose of variant calling.
- [ ] Distinguish germline and somatic variants.
- [ ] Understand the role of GATK.
- [ ] Identify the required reference and BAM files.
- [ ] Prepare the reference FASTA index.
- [ ] Generate the GATK sequence dictionary.
- [ ] Check BAM integrity and indexing.
- [ ] Understand BQSR.
- [ ] Understand HaplotypeCaller.
- [ ] Run HaplotypeCaller in GVCF mode.
- [ ] Understand GVCF and VCF formats.
- [ ] Understand joint genotyping.
- [ ] Understand the purpose of GenotypeGVCFs.
- [ ] Understand Mutect2.
- [ ] Understand tumour-normal analysis.
- [ ] Identify supporting resources used by Mutect2.
- [ ] Understand FilterMutectCalls.
- [ ] Inspect VCF headers and records.
- [ ] Understand genotype notation.
- [ ] Understand coverage, allele balance and mapping quality.
- [ ] Organise germline and somatic outputs separately.
- [ ] Preserve commands, logs and reference metadata.
