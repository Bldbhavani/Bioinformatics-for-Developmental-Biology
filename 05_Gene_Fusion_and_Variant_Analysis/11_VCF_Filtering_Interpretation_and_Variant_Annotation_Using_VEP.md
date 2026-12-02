
# 11. VCF Filtering, Interpretation and Variant Annotation Using VEP

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the structure of a VCF file.
- Identify important VCF columns and fields.
- Distinguish variant-level and genotype-level information.
- Understand variant quality metrics.
- Examine VCF files using command-line tools.
- Understand the difference between variant selection and variant filtration.
- Apply appropriate filtering strategies to candidate variants.
- Distinguish germline and somatic variant interpretation.
- Understand the purpose of variant annotation.
- Install and use Ensembl Variant Effect Predictor (VEP).
- Annotate variants using gene and transcript information.
- Interpret variant consequences and prediction scores.
- Understand population allele frequencies and clinical annotations.
- Prepare an annotated variant table for downstream interpretation.

---

## 2. Introduction to variant filtering and annotation

In the previous stages of WES analysis, sequencing reads were:

1. Checked using FastQC.
2. Trimmed using Cutadapt when necessary.
3. Aligned to a reference genome using BWA-MEM.
4. Processed into sorted and indexed BAM files.
5. Examined using SAMtools.

The next major stage is variant analysis.

Variant calling identifies genomic positions where the sample differs from the reference genome.

The output is commonly stored in a Variant Call Format (VCF) file.

However, a raw VCF may contain many variant records, including:

- Single nucleotide variants (SNVs).
- Insertions.
- Deletions.
- Variants with uncertain quality.
- Variants in non-coding regions.
- Variants with different predicted functional consequences.

Not every detected variant is biologically important.

Therefore, two important steps are required:

**Variant filtering:** Identifying records that meet defined quality or analysis criteria.

**Variant annotation:** Adding biological information to variants to help understand their potential effects.

### Overall workflow

```text
Variant calling
      |
      v
Raw VCF file
      |
      v
VCF inspection
      |
      v
Quality assessment
      |
      v
Variant filtering
      |
      v
Filtered VCF
      |
      v
Variant annotation
       VEP
      |
      v
Annotated VCF / TSV
      |
      v
Candidate variant prioritisation
      |
      v
Biological interpretation
```

---

## 3. Introduction to VCF format

VCF stands for Variant Call Format.

It is a standard text-based format used to store genetic variants identified from sequencing data.

VCF files contain information about:

- Chromosome.
- Genomic position.
- Reference allele.
- Alternate allele.
- Variant quality.
- Filtering status.
- Additional annotations.
- Sample genotype information.

VCF files may be stored in uncompressed or compressed formats.

Common extensions:

```text
.vcf
.vcf.gz
```

A compressed VCF is commonly accompanied by an index file, such as:

```text
.vcf.gz.tbi
```

The index allows efficient access to genomic regions.

---

## 4. Understanding the structure of a VCF file

A VCF file contains two main sections:

1. Header information.
2. Variant records.

### 4.1 Header information

Header lines begin with `#`.

They describe:

- VCF version.
- Reference genome information.
- Software used to generate the file.
- Definitions of INFO fields.
- Definitions of FORMAT fields.
- Sample identifiers.

Example:

```text
##fileformat=VCFv4.2
##reference=GRCh38
##source=ExampleVariantCaller
#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT Sample_A
```

The header provides information required to interpret the variant records.

### 4.2 Variant records

Each variant record describes a genomic position where a variant was identified.

Example:

```text
chr1  123456  .  A  G  60  PASS  DP=40;AF=0.50  GT:DP:GQ  0/1:40:99
```

This is an illustrative example. Actual annotations and field availability depend on the variant caller.

---

## 5. The eight standard VCF columns

A VCF variant record contains eight required columns.

Additional columns may contain genotype information.

| Column | Name | Description |
|---|---|---|
| 1 | CHROM | Chromosome or reference sequence |
| 2 | POS | Genomic position |
| 3 | ID | Variant identifier, if available |
| 4 | REF | Reference allele |
| 5 | ALT | Alternate allele |
| 6 | QUAL | Variant quality score |
| 7 | FILTER | Filtering status |
| 8 | INFO | Additional variant annotations |

### 5.1 CHROM

Identifies the chromosome or reference sequence.

Example:

```text
chr1
chr2
chrX
chrY
```

The exact naming convention depends on the reference assembly.

### 5.2 POS

Indicates the genomic position of the variant.

Example:

```text
123456
```

This coordinate is interpreted relative to the reference assembly used in the analysis.

### 5.3 ID

Contains an identifier for the variant.

For example:

```text
rs123456
```

This may represent a dbSNP reference SNP identifier.

A period (`.`) indicates that an identifier is not available in that field.

### 5.4 REF

Represents the reference allele at the genomic position.

Example:

```text
A
```

### 5.5 ALT

Represents the alternate allele identified in the sample.

Example:

```text
G
```

If the reference allele is A and the alternate allele is G, the variant can be represented as A>G.

### 5.6 QUAL

Represents the variant quality score assigned by the caller.

A higher QUAL value generally indicates stronger evidence against the hypothesis that the site is reference-only, according to the caller's model.

It should not be interpreted as a universal measure of clinical significance.

### 5.7 FILTER

Indicates whether the variant passed the filters applied during variant calling or subsequent filtration.

Common values include:

| FILTER value | Meaning |
|---|---|
| PASS | Passed the applied filters |
| . | No filter information recorded |
| Other label | Failed a named filter |

A PASS record is not automatically a pathogenic or clinically important variant.

### 5.8 INFO

Contains additional information about the variant.

Examples include:

- DP: Read depth.
- AF: Allele frequency.
- AC: Alternate allele count.
- AN: Total allele number.
- MQ: Mapping quality, when provided.
- Other caller-specific annotations.

The available fields depend on the variant caller and pipeline.

---

## 6. Understanding genotype information

VCF files may contain additional columns describing sample-specific genotypes.

The FORMAT column defines the fields stored in each sample column.

Example:

```text
FORMAT: GT:AD:DP:GQ:PL

Sample_A: 0/1:20,18:38:99:450,0,480
```

### Important FORMAT fields

| Field | Meaning |
|---|---|
| GT | Genotype |
| AD | Allelic depths |
| DP | Read depth |
| GQ | Genotype quality |
| PL | Phred-scaled genotype likelihoods |

### 6.1 GT — Genotype

The GT field describes the genotype assigned to the sample.

For a diploid organism:

| Genotype | Interpretation |
|---|---|
| 0/0 | Homozygous reference |
| 0/1 | Heterozygous alternate |
| 1/1 | Homozygous alternate |
| ./ . | Missing genotype |

The actual genotype notation may vary for haploid regions and other biological contexts.

A slash (`/`) indicates an unphased genotype.

A vertical bar (`|`) indicates a phased genotype.

### 6.2 AD — Allelic depth

AD describes the number of reads supporting each allele.

Example:

```text
AD = 20,18
```

This indicates:

- 20 reads supporting the reference allele.
- 18 reads supporting the alternate allele.

### 6.3 DP — Read depth

DP represents the read depth reported for the genotype or site.

The exact definition can depend on the caller.

Higher depth generally provides more sequencing evidence, but depth alone does not guarantee a reliable genotype.

### 6.4 GQ — Genotype quality

GQ represents the confidence in the genotype assignment.

Higher GQ generally indicates greater confidence.

### 6.5 PL — Phred-scaled genotype likelihoods

PL represents genotype likelihoods on a Phred-scaled scale.

Lower PL values indicate more likely genotypes.

These values are interpreted relative to the possible genotypes at the site.

---

## 7. Introduction to variant quality assessment

Before filtering variants, examine the evidence supporting each call.

Important metrics may include:

- QUAL.
- DP.
- GQ.
- Allele depth.
- Allele balance.
- Mapping quality.
- Strand bias.
- Variant allele frequency.
- Caller-specific filter annotations.

Not every metric is available in every VCF.

### 7.1 Variant depth

Depth describes the amount of sequencing evidence supporting a genomic position.

A variant supported by very few reads may be less reliable than one supported by adequate independent reads.

However, adequate depth depends on the experiment and the genomic region.

### 7.2 Variant allele frequency

Variant allele frequency (VAF) describes the proportion of reads supporting the alternate allele.

A simplified calculation is:

\[
VAF = \frac{\text{Alternate allele reads}}{\text{Reference reads}+\text{Alternate reads}}
\]

Example:

```text
Reference reads = 30
Alternate reads = 10

VAF = 10 / (30 + 10)

VAF = 0.25
```

The VAF is 0.25 or 25%.

### Important considerations

VAF is not the same as population allele frequency.

- VAF describes the proportion of sequencing evidence supporting an alternate allele in a sample.
- Population allele frequency describes how common an allele is in a population database.

VAF interpretation depends on:

- Germline or somatic status.
- Tumour purity.
- Copy-number changes.
- Local sequencing depth.
- Allelic imbalance.
- Technical artefacts.

### 7.3 Allele balance

For a heterozygous germline variant in a diploid region, an alternate allele fraction around 0.5 may be expected under suitable conditions.

However, deviations can occur because of:

- Mapping bias.
- Sequencing bias.
- Copy-number variation.
- Contamination.
- Biological mosaicism.
- Sampling variation.

Do not use a single allele-balance threshold as a universal rule.

### 7.4 Strand bias

A variant supported predominantly by reads from only one sequencing direction may require further investigation.

Strand-bias metrics help assess whether support for a variant is balanced across sequencing orientations.

---

## 8. Inspect VCF files using command-line tools

Move to the WES project directory:

```bash
cd ~/WES_Analysis
```

Create directories for variant analysis:

```bash
mkdir -p variants/raw
mkdir -p variants/filtered
mkdir -p variants/annotated
mkdir -p variants/reports
```

Example structure:

```text
variants/
|
|-- raw/
|-- filtered/
|-- annotated/
|-- reports/
```

Assume the raw VCF file is:

```text
variants/raw/sample_A.vcf.gz
```

### 8.1 Check the VCF file

```bash
ls -lh variants/raw/
```

### 8.2 Inspect the header

For an uncompressed VCF:

```bash
head -n 30 variants/raw/sample_A.vcf
```

For a compressed VCF:

```bash
zcat variants/raw/sample_A.vcf.gz | head -n 30
```

### 8.3 Display variant records

```bash
zcat variants/raw/sample_A.vcf.gz | grep -v "^#" | head
```

This displays the first few variant records without the header.

### 8.4 Count variant records

For a compressed VCF:

```bash
zgrep -vc "^#" variants/raw/sample_A.vcf.gz
```

For an uncompressed VCF:

```bash
grep -vc "^#" variants/raw/sample_A.vcf
```

These commands count variant records, not necessarily individual alternate alleles in multiallelic records.

### 8.5 Check sample names

```bash
zgrep "^#CHROM" variants/raw/sample_A.vcf.gz
```

This helps confirm the sample identifiers stored in the VCF.

---

## 9. Introduction to variant filtering

Variant filtering reduces the number of records that need further investigation.

It helps identify variants that meet predefined quality or analysis criteria.

However, filtering should be appropriate for the variant-calling method and study design.

### Common filtering approaches

1. Quality-based filtering.
2. Read-depth filtering.
3. Genotype-quality filtering.
4. Allele-balance assessment.
5. Variant-type selection.
6. Population-frequency filtering.
7. Functional-consequence filtering.
8. Clinical or biological prioritisation.

### Important distinction

**Variant filtration** labels records according to whether they meet specified conditions.

**Variant selection** extracts a subset of records based on defined criteria.

These are related but different operations.

---

## 10. Filtering using GATK VariantFiltration

GATK provides a tool called `VariantFiltration`.

It applies filtering expressions to variant records based on annotations in the VCF.

Variants that fail a filter are retained in the output but receive a label in the FILTER column.

### General command

```bash
gatk VariantFiltration \
    -R reference/GRCh38/GRCh38.fa \
    -V variants/raw/sample_A.vcf.gz \
    -O variants/filtered/sample_A_filtered.vcf.gz \
    --filter-name "LowQuality" \
    --filter-expression "QUAL < 30"
```

### Explanation

| Parameter | Purpose |
|---|---|
| `gatk VariantFiltration` | Runs the variant filtration tool |
| `-R` | Reference genome |
| `-V` | Input VCF |
| `-O` | Output VCF |
| `--filter-name` | Label assigned to failing records |
| `--filter-expression` | Condition used to identify records that fail |

The threshold in this example is illustrative only.

It is not a universal WES filtering recommendation.

### Apply multiple independent filters

Example:

```bash
gatk VariantFiltration \
    -R reference/GRCh38/GRCh38.fa \
    -V variants/raw/sample_A.vcf.gz \
    -O variants/filtered/sample_A_filtered.vcf.gz \
    --filter-name "LowQuality" \
    --filter-expression "QUAL < 30" \
    --filter-name "LowDepth" \
    --filter-expression "DP < 10"
```

This applies two separate filters.

Records that fail a filter receive the corresponding filter label.

### Important

The INFO fields used in expressions must exist in the VCF.

Check the VCF header before using a field such as DP or MQ.

The DP field may be recorded in INFO, FORMAT or both, depending on the caller.

A FORMAT-level filter requires genotype-level filtering options rather than assuming that a site-level expression will evaluate the sample field.

---

## 11. Understand hard filtering and model-based filtering

There are two broad approaches to variant filtering.

### 11.1 Hard filtering

Hard filtering uses predefined thresholds.

Example:

```text
QUAL below a chosen threshold
DP below a chosen threshold
```

Variants failing the conditions are labelled as filtered.

Advantages:

- Easy to understand.
- Straightforward to reproduce.
- Useful for smaller datasets or specific workflows.

Limitations:

- Thresholds may not suit every dataset.
- Different variant types may require different criteria.
- A threshold can remove genuine variants if applied inappropriately.

### 11.2 Model-based filtering

Some variant-calling workflows use statistical models to evaluate variant quality.

For example, GATK provides Variant Quality Score Recalibration (VQSR) for supported germline workflows.

VQSR evaluates multiple annotations using a statistical model trained with suitable known variant resources.

It is not appropriate for every dataset.

The suitability of VQSR depends on:

- Sample size.
- Variant callset characteristics.
- Available training resources.
- Variant type.
- Analysis design.

### Important

Do not apply arbitrary hard-filtering thresholds and describe the resulting variants as definitively reliable.

Filtering strategies must be justified by the data and the intended analysis.

---

## 12. Germline and somatic variant filtering

Variant filtering differs depending on the type of study.

### 12.1 Germline variant analysis

Germline variants are inherited or present in the organism's germline.

They are generally analysed using workflows such as GATK HaplotypeCaller.

Filtering may consider:

- Variant quality.
- Read depth.
- Genotype quality.
- Allele balance.
- Mapping quality.
- Population allele frequency.
- Predicted functional consequence.

### 12.2 Somatic variant analysis

Somatic variants arise in non-germline cells and may be identified in tumour samples.

They are commonly analysed using tools such as GATK Mutect2.

Somatic variant interpretation may require:

- Tumour sequencing evidence.
- Matched normal sequencing, when available.
- Tumour purity.
- Variant allele frequency.
- Strand bias.
- Mapping quality.
- Panel-of-normals information.
- Population databases.
- Somatic filtering annotations.

For Mutect2 workflows, `FilterMutectCalls` is an important step for filtering candidate somatic calls.

Example:

```bash
gatk FilterMutectCalls \
    -R reference/GRCh38/GRCh38.fa \
    -V variants/raw/sample_A_mutect2.vcf.gz \
    -O variants/filtered/sample_A_somatic_filtered.vcf.gz
```

This command assumes that the input was produced by a compatible Mutect2 workflow.

It is not a substitute for the complete somatic analysis pipeline.

### Important distinction

Do not apply a germline filtering strategy automatically to a somatic callset.

The biological interpretation and evidence requirements are different.

---

## 13. Select specific variant types using GATK

Sometimes only a particular type of variant is required.

GATK provides `SelectVariants` for selecting records from a VCF.

### Select SNPs

```bash
gatk SelectVariants \
    -R reference/GRCh38/GRCh38.fa \
    -V variants/filtered/sample_A_filtered.vcf.gz \
    --select-type-to-include SNP \
    -O variants/filtered/sample_A_snps.vcf.gz
```

### Select INDELs

```bash
gatk SelectVariants \
    -R reference/GRCh38/GRCh38.fa \
    -V variants/filtered/sample_A_filtered.vcf.gz \
    --select-type-to-include INDEL \
    -O variants/filtered/sample_A_indels.vcf.gz
```

### Why separate SNPs and INDELs?

Different variant types may have different:

- Quality characteristics.
- Calling behaviour.
- Filtering requirements.
- Biological consequences.

Separating them can make downstream analysis easier.

---

## 14. Select variants using annotation fields

GATK `SelectVariants` can select records based on available INFO annotations.

Example:

```bash
gatk SelectVariants \
    -R reference/GRCh38/GRCh38.fa \
    -V variants/filtered/sample_A_filtered.vcf.gz \
    --select "QUAL > 30" \
    -O variants/filtered/sample_A_quality_selected.vcf.gz
```

The example selects records with QUAL greater than 30.

### Important

Selection expressions must use fields that exist in the input VCF.

For complex expressions, examine the field definitions and missing-value behaviour.

Do not confuse selecting a subset of records with labelling records as filtered.

---

## 15. Introduction to variant annotation

After quality filtering, variants need biological annotation.

Variant annotation adds information that helps explain where a variant occurs and what effect it may have.

Annotation can include:

- Gene name.
- Transcript identifier.
- Exon or intron location.
- Coding consequence.
- Amino-acid change.
- Protein consequence.
- Population allele frequency.
- Clinical significance.
- Functional prediction scores.

### Why is annotation important?

A genomic variant by itself does not explain its biological relevance.

For example:

```text
chr1:123456 A>G
```

This describes a genomic change.

Annotation may reveal that the variant:

- Occurs within a particular gene.
- Changes a coding sequence.
- Produces an amino-acid substitution.
- Alters a splice site.
- Has been previously reported in a clinical database.

This information helps prioritise variants for further investigation.

---

## 16. Introduction to Ensembl Variant Effect Predictor (VEP)

Ensembl Variant Effect Predictor, commonly called VEP, is a tool used to predict the effects of genetic variants on genes, transcripts and proteins.

VEP can annotate variants using Ensembl reference data.

### Main functions

VEP can provide:

- Gene identifiers.
- Transcript identifiers.
- Consequence terms.
- Protein consequences.
- Amino-acid substitutions.
- Coding sequence changes.
- Known variant identifiers.
- Population allele frequencies, when available.
- Clinical annotations, when available.
- Functional prediction scores, when supported.

### Why use VEP?

VEP converts genomic variant records into biologically interpretable annotations.

For example, a variant may be classified as:

- Synonymous variant.
- Missense variant.
- Stop-gained variant.
- Frameshift variant.
- Splice donor variant.
- Splice acceptor variant.
- Intronic variant.
- Upstream or downstream gene variant.

These consequence terms help determine which variants deserve further investigation.

---

## 17. Install VEP

VEP can be installed using the Ensembl installation instructions.

Official documentation:

https://www.ensembl.org/info/docs/tools/vep/index.html

The installation method depends on the operating system and environment.

For a Linux environment, Ensembl provides an installer and supports the installation of caches and plugins.

Before installation, check:

- Available disk space.
- Perl installation.
- Required dependencies.
- Reference assembly.
- Cache version.
- Network access for downloading resources.

### Check Perl

```bash
perl --version
```

### Check whether VEP is installed

```bash
which vep
```

If installed:

```bash
vep --help
```

Record the VEP version:

```bash
vep --version
```

### Important

VEP cache versions are associated with Ensembl releases.

The cache, annotation resources and reference assembly must be compatible with the intended analysis.

---

## 18. Understand VEP input requirements

VEP accepts different input formats, including:

- VCF.
- Ensembl default format.
- HGVS notation.
- Other supported variant representations.

For this workflow, we will use a VCF file.

Example:

```text
variants/filtered/sample_A_filtered.vcf.gz
```

### Reference assembly consistency

If the VCF was generated using GRCh38, the VEP annotation must use the corresponding assembly and compatible annotation resources.

Do not annotate GRCh38 coordinates using a GRCh37 cache without an appropriate coordinate conversion workflow.

### Important metadata to retain

Record:

- Reference assembly.
- VEP version.
- Ensembl release.
- Cache version.
- Input VCF.
- Annotation options.
- Plugin versions, if used.

---

## 19. Understand VEP cache

VEP can use local cache files for annotation.

A cache contains precomputed annotation information.

Using a local cache can make annotation more efficient and can support offline analysis.

### Why use a cache?

A local cache helps:

- Reduce repeated database queries.
- Improve annotation efficiency.
- Support offline annotation.
- Improve reproducibility when versions are recorded.

### Install a cache

The exact cache installation command depends on the VEP installer version and selected assembly.

An example VEP cache installation command is:

```bash
vep_install \
    -a cf \
    -s homo_sapiens \
    -y GRCh38
```

Here:

| Option | Purpose |
|---|---|
| `-a cf` | Requests cache and FASTA installation |
| `-s homo_sapiens` | Selects the human species |
| `-y GRCh38` | Selects the reference assembly |

Check the installer help and available releases before running this command.

Cache downloads can require substantial disk space.

### Important

Use a cache compatible with the VEP release and reference assembly used in the analysis.

Do not assume that a cache from a different Ensembl release will produce identical annotations.

---

## 20. Run VEP on a VCF file

Once VEP and the appropriate cache are installed, annotate the filtered VCF.

### Basic annotation command

```bash
vep \
    -i variants/filtered/sample_A_filtered.vcf.gz \
    -o variants/annotated/sample_A_vep.vcf \
    --vcf \
    --cache \
    --offline \
    --assembly GRCh38 \
    --everything
```

### Explanation

| Parameter | Purpose |
|---|---|
| `vep` | Runs Variant Effect Predictor |
| `-i` | Input variant file |
| `-o` | Output annotation file |
| `--vcf` | Writes output in VCF format |
| `--cache` | Uses the local VEP cache |
| `--offline` | Avoids database connections |
| `--assembly GRCh38` | Specifies the reference assembly |
| `--everything` | Requests a broad set of supported annotation fields |

The exact annotations returned depend on the installed VEP version, cache and available resources.

### Important

The `--everything` option requests a broad annotation set. It does not mean every possible clinical or functional annotation will be available for every variant.

---

## 21. Generate a tab-delimited VEP output

VEP can also generate tab-delimited output.

This can be convenient for reviewing and processing annotations.

Example:

```bash
vep \
    -i variants/filtered/sample_A_filtered.vcf.gz \
    -o variants/annotated/sample_A_vep.txt \
    --tab \
    --cache \
    --offline \
    --assembly GRCh38 \
    --everything
```

### VCF output vs tab-delimited output

| Feature | VCF output | Tab-delimited output |
|---|---|---|
| Format | VCF | Tab-separated text |
| Original variant representation | Preserved in VCF structure | Represented in table columns |
| INFO annotations | Added to VCF INFO field | Displayed as columns |
| Sample genotype fields | Can be retained | Not intended as a replacement for the complete sample-level VCF |
| Spreadsheet review | Less convenient | Often easier |

Keep the original filtered VCF as well as the annotated output.

---

## 22. Understand VEP consequence annotations

VEP reports consequence terms that describe how a variant relates to a gene or transcript.

### Important consequence categories

| Consequence | Meaning |
|---|---|
| `transcript_ablation` | Transcript is deleted or disrupted |
| `splice_acceptor_variant` | Variant affects a splice acceptor site |
| `splice_donor_variant` | Variant affects a splice donor site |
| `stop_gained` | Variant introduces a premature stop codon |
| `frameshift_variant` | Variant changes the reading frame |
| `stop_lost` | Variant removes a normal stop codon |
| `start_lost` | Variant disrupts the translation start codon |
| `missense_variant` | Variant changes an amino acid |
| `synonymous_variant` | Variant does not change the encoded amino acid |
| `intron_variant` | Variant occurs within an intron |
| `UTR_variant` | Variant occurs in an untranslated region |
| `upstream_gene_variant` | Variant occurs upstream of a gene |
| `downstream_gene_variant` | Variant occurs downstream of a gene |
| `intergenic_variant` | Variant occurs between genes |

The full Sequence Ontology consequence vocabulary contains additional terms.

### 22.1 Synonymous variant

A nucleotide change occurs in a coding sequence but does not change the encoded amino acid.

Example:

```text
Original codon: GAA
Changed codon:  GAG

Both encode glutamic acid.
```

A synonymous variant is not automatically functionally neutral.

Some synonymous changes can affect splicing, RNA stability or translation.

### 22.2 Missense variant

A nucleotide change causes an amino-acid substitution.

Example:

```text
Original codon: GAA
Changed codon:  GCA

Glutamic acid -> Alanine
```

The biological effect depends on the protein, residue and molecular context.

### 22.3 Stop-gained variant

A nucleotide change introduces a premature stop codon.

This can result in a shortened protein or transcript degradation through nonsense-mediated decay.

### 22.4 Frameshift variant

An insertion or deletion changes the reading frame.

This can alter the amino-acid sequence downstream of the variant.

### 22.5 Splice-site variants

These variants affect sequences involved in RNA splicing.

They may alter exon inclusion, intron removal or transcript structure.

---

## 23. Understand transcript-specific annotation

A gene may have several transcripts.

A single genomic variant can therefore produce different predicted consequences depending on the transcript.

For example, a variant may:

- Affect a coding exon in one transcript.
- Occur in an intron of another transcript.
- Occur outside a third transcript.

This is why VEP may report multiple annotation consequences for one genomic variant.

### Why transcript selection matters

Transcript choice can influence:

- Predicted coding consequences.
- Protein positions.
- Amino-acid substitutions.
- Clinical interpretation.

A biologically relevant transcript may depend on:

- Tissue expression.
- Known disease-associated transcripts.
- MANE transcript annotations.
- Canonical transcript designation.
- Experimental evidence.

Do not assume that the first transcript reported is always the most biologically relevant.

### MANE transcripts

MANE stands for Matched Annotation from NCBI and EMBL-EBI.

MANE provides matched transcript and protein sequences between RefSeq and Ensembl/GENCODE for selected human transcripts.

MANE Select transcripts are useful reference transcripts for consistent clinical and biological annotation.

---

## 24. Understand VEP annotation fields

Common VEP annotations include:

| Field | Description |
|---|---|
| Uploaded_variation | Original variant identifier or representation |
| Location | Genomic location |
| Allele | Alternate allele |
| Gene | Ensembl gene identifier |
| Feature | Transcript or feature identifier |
| Feature_type | Type of annotated feature |
| Consequence | Predicted consequence |
| cDNA_position | Position in the transcript cDNA |
| CDS_position | Position in the coding sequence |
| Protein_position | Position in the protein |
| Amino_acids | Amino-acid change |
| Codons | Codon change |
| Existing_variation | Known variant identifier, if available |
| IMPACT | Predicted consequence impact category |
| SYMBOL | Gene symbol, when available |
| BIOTYPE | Transcript or gene biotype |

The exact output fields depend on the selected VEP options.

### IMPACT categories

VEP groups many consequences into broad impact categories.

| Impact | General meaning |
|---|---|
| HIGH | Consequences likely to have substantial effects on protein function |
| MODERATE | Consequences that may alter protein function |
| LOW | Consequences generally predicted to have limited protein effects |
| MODIFIER | Consequences with no readily predicted protein impact |

These categories are prioritisation aids, not clinical classifications.

A HIGH impact annotation does not automatically mean that a variant is pathogenic.

---

## 25. Population allele frequency

Population databases help determine how common a variant is among individuals in studied populations.

One commonly used resource is gnomAD.

The Genome Aggregation Database (gnomAD) provides population variation information from large sequencing datasets.

### Why is population frequency useful?

It helps distinguish:

- Common variants.
- Rare variants.
- Very rare variants.
- Variants not observed in the available reference datasets.

A rare variant may be more interesting in some disease studies, but rarity alone does not establish pathogenicity.

### Example interpretation

| Population frequency | General interpretation |
|---|---|
| High frequency | Common variant |
| Low frequency | Rare variant |
| Very low frequency | Very rare variant |
| Not observed | No frequency recorded in that dataset |

Population frequency must be interpreted using:

- Relevant ancestry groups.
- Database coverage.
- Allele quality.
- Disease prevalence.
- Inheritance pattern.
- Penetrance.

### Important

Population allele frequency and sample VAF are different measurements.

Do not confuse them during variant interpretation.

---

## 26. Functional prediction scores

Some annotation resources provide computational predictions of possible variant effects.

Examples include:

- SIFT.
- PolyPhen-2.
- CADD.
- SpliceAI, when available through supported resources or plugins.

### 26.1 SIFT

SIFT predicts whether an amino-acid substitution is likely to affect protein function.

It uses evolutionary conservation and related information.

### 26.2 PolyPhen-2

PolyPhen-2 predicts the possible impact of amino-acid substitutions on protein structure and function.

### 26.3 CADD

Combined Annotation Dependent Depletion (CADD) integrates multiple annotations into a score used to prioritise potentially deleterious variants.

### 26.4 SpliceAI

SpliceAI is a deep-learning tool that predicts the effects of genetic variants on RNA splicing.

It can help identify variants that may alter splice-site usage.

### Important limitations

These are computational predictions.

They do not prove that a variant causes a biological or clinical effect.

Different prediction tools may produce conflicting results.

Experimental evidence and clinical interpretation are required where appropriate.

---

## 27. Clinical annotation

Clinical databases can provide information about previously reported variants and their clinical interpretations.

One widely used resource is ClinVar.

ClinVar collects information about the relationships between genetic variants and health conditions.

VEP can report clinical annotations when the relevant data are available.

Common clinical significance categories include:

- Pathogenic.
- Likely pathogenic.
- Uncertain significance.
- Likely benign.
- Benign.

### Variant of uncertain significance (VUS)

A VUS is a variant for which the available evidence is insufficient to classify it confidently as pathogenic or benign.

A VUS should not automatically be treated as disease-causing.

### Important distinction

Clinical significance is not the same as predicted molecular consequence.

For example:

- Missense describes a coding consequence.
- Pathogenic describes a clinical classification based on evidence.

A missense variant can be benign, pathogenic or uncertain.

---

## 28. Prioritise candidate variants

After annotation, candidate variants can be prioritised using multiple evidence types.

Possible considerations include:

1. Variant quality.
2. Read depth.
3. Genotype quality.
4. Allele balance.
5. Variant type.
6. Gene relevance.
7. Transcript relevance.
8. Predicted consequence.
9. Population frequency.
10. Clinical evidence.
11. Inheritance pattern.
12. Biological and experimental evidence.

### Example prioritisation framework

| Criterion | Question |
|---|---|
| Quality | Is the variant supported by reliable sequencing evidence? |
| Depth | Is there adequate read coverage? |
| Allele balance | Is the observed allele distribution plausible? |
| Gene | Is the gene relevant to the biological question? |
| Consequence | Does the variant affect a coding or regulatory region? |
| Transcript | Is the affected transcript relevant? |
| Population frequency | Is the variant compatible with the disease or study model? |
| Clinical evidence | Has the variant been reported previously? |
| Functional evidence | Is there experimental evidence supporting an effect? |

### Example

Suppose an analysis identifies three candidate variants:

| Variant | Consequence | Population frequency | Initial interpretation |
|---|---|---|---|
| Variant A | Synonymous | Common | Lower initial priority |
| Variant B | Missense | Rare | Requires further assessment |
| Variant C | Frameshift | Very rare | Potentially high priority |

This is an illustrative prioritisation example, not a real dataset result.

Variant C may deserve investigation, but its biological and clinical significance cannot be established from consequence and frequency alone.

---

## 29. Examine VEP output

For VCF output, VEP annotations are commonly stored in an INFO field called `CSQ`.

Inspect the annotated VCF header:

```bash
grep "^##INFO=<ID=CSQ" \
    variants/annotated/sample_A_vep.vcf
```

This displays the CSQ field definition and the annotation column order.

Inspect variant records:

```bash
grep -v "^#" \
    variants/annotated/sample_A_vep.vcf | head
```

For a compressed VCF:

```bash
zcat variants/annotated/sample_A_vep.vcf.gz | head
```

### Important

The CSQ field contains structured annotations.

The order of annotation values is defined in the VCF header.

Always inspect the header before interpreting individual CSQ values.

Do not assume that every VEP output uses an identical set or order of fields.

---

## 30. Extract useful VEP information

The tab-delimited VEP output can be easier to inspect.

For example:

```bash
head variants/annotated/sample_A_vep.txt
```

To inspect available column names:

```bash
head -n 1 variants/annotated/sample_A_vep.txt
```

To search for a particular gene symbol:

```bash
grep "GENE_SYMBOL" \
    variants/annotated/sample_A_vep.txt
```

Replace `GENE_SYMBOL` with the gene of interest.

### Extract variants with missense consequences

```bash
grep "missense_variant" \
    variants/annotated/sample_A_vep.txt
```

### Extract variants with frameshift consequences

```bash
grep "frameshift_variant" \
    variants/annotated/sample_A_vep.txt
```

These simple text searches are useful for exploration.

For formal analysis, parse the tab-delimited output using a suitable script or workflow that respects the VEP column definitions and transcript-level records.

---

## 31. Compare annotated variants across samples

In studies with multiple samples, annotated variant files can be compared.

This can help identify:

- Shared variants.
- Sample-specific variants.
- Variants present in a subset of samples.
- Differences in genotype.
- Potential candidate variants.

However, comparisons require consistent:

- Reference assembly.
- Variant representation.
- Normalisation.
- Annotation release.
- Filtering criteria.

### Example questions

- Is a variant present in all samples?
- Is a variant specific to one sample?
- Does a variant occur in a biologically relevant gene?
- Does the same variant affect the same transcript in different samples?

A difference in variant representation does not always indicate a true biological difference.

Multiallelic variants and complex indels may require normalisation before comparison.

---

## 32. Preserve original and processed VCF files

Do not overwrite the original VCF.

Keep separate files for:

- Raw variant calls.
- Filtered variant calls.
- Annotated variants.
- Candidate variant tables.

Example:

```text
variants/
|
|-- raw/
|   |
|   |-- sample_A.vcf.gz
|
|-- filtered/
|   |
|   |-- sample_A_filtered.vcf.gz
|   |-- sample_A_snps.vcf.gz
|   |-- sample_A_indels.vcf.gz
|
|-- annotated/
|   |
|   |-- sample_A_vep.vcf
|   |-- sample_A_vep.txt
|
|-- reports/
    |
    |-- sample_A_variant_summary.txt
```

Preserving the original VCF makes it possible to revisit the analysis if filtering or annotation settings change.

---

## 33. Reproducibility and documentation

Variant filtering and annotation depend on software versions, reference assemblies and annotation databases.

Record the following:

| Information | Example |
|---|---|
| Input VCF | sample_A.vcf.gz |
| Reference assembly | GRCh38 |
| Variant caller | GATK HaplotypeCaller or Mutect2 |
| Filtering tool | GATK VariantFiltration or FilterMutectCalls |
| Filtering parameters | Recorded expressions and thresholds |
| Annotation tool | Ensembl VEP |
| VEP version | Installed version |
| Ensembl cache | Recorded release |
| Annotation options | `--cache --offline --assembly GRCh38` |
| Output | Annotated VCF or TSV |

### Why is this important?

It allows researchers to:

- Reproduce variant filtering.
- Understand why variants were excluded.
- Compare annotation releases.
- Identify differences between software versions.
- Trace candidate variants back to original sequencing evidence.

---

## 34. Troubleshooting

| Problem | Possible cause | What to check |
|---|---|---|
| VCF file not found | Incorrect path | Check the variants directory |
| Compressed VCF cannot be read | Corrupted or incomplete file | Check file integrity |
| GATK filtration fails | Missing annotation field | Inspect the VCF header |
| Unexpected number of filtered variants | Inappropriate threshold | Review filtering expressions |
| Variant selection returns no records | Incorrect expression or variant type | Check available annotations |
| VEP command not found | VEP not installed or PATH issue | Check `which vep` |
| VEP cache unavailable | Cache not installed | Check cache directory |
| Assembly mismatch | Incompatible VCF and cache | Verify GRCh37/GRCh38 |
| VEP reports no consequence | Invalid input or annotation issue | Check input representation and cache |
| Multiple VEP records for one variant | Multiple transcript consequences | Examine transcript identifiers |
| Clinical annotation missing | No available database record | Check ClinVar and VEP options |
| Functional score missing | Unsupported or unavailable annotation | Check plugin and cache requirements |

### Useful commands

Check VCF files:

```bash
ls -lh variants/raw/
```

Check the VCF header:

```bash
grep "^##" variants/annotated/sample_A_vep.vcf | head
```

Check VEP installation:

```bash
which vep
```

Check VEP version:

```bash
vep --version
```

Check GATK installation:

```bash
gatk --version
```

Check available disk space:

```bash
df -h
```

---

## 35. Chapter summary

VCF filtering and annotation help convert raw variant calls into biologically interpretable information.

Key points:

- VCF is a standard format for storing genetic variants.
- The eight required columns describe variant location, alleles, quality, filtering and annotations.
- FORMAT fields contain sample-level genotype information.
- DP, GQ, AD and PL provide useful genotype evidence.
- VAF describes the proportion of reads supporting an alternate allele.
- Population allele frequency and VAF are different measurements.
- Variant filtration applies quality-based criteria.
- Variant selection extracts records that meet specified criteria.
- GATK provides VariantFiltration and SelectVariants.
- Somatic workflows require appropriate tools such as FilterMutectCalls.
- VEP predicts the effects of variants on genes and transcripts.
- Consequence annotations include missense, synonymous, frameshift and splice-site variants.
- Transcript selection affects interpretation.
- Population databases and clinical databases provide additional evidence.
- Computational prediction scores do not establish pathogenicity.
- Candidate variants should be prioritised using multiple evidence types.
- Reference assemblies, software versions and filtering parameters must be recorded.

The next chapter will bring the WES workflow together, from raw sequencing reads through variant calling, annotation, reporting and troubleshooting.

---

## 36. Further reading and official documentation

- [VCF format specifications](https://samtools.github.io/hts-specs/VCFv4.3.pdf)
- [Ensembl VEP documentation](https://www.ensembl.org/info/docs/tools/vep/index.html)
- [VEP command-line options](https://www.ensembl.org/info/docs/tools/vep/script/vep_options.html)
- [GATK VariantFiltration](https://gatk.broadinstitute.org/hc/en-us/articles/27007982861595-VariantFiltration)
- [GATK SelectVariants](https://gatk.broadinstitute.org/hc/en-us/articles/30332021749275-SelectVariants)
- [GATK documentation](https://gatk.broadinstitute.org/)
- [gnomAD](https://gnomad.broadinstitute.org/)
- [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/)
- [MANE project](https://www.ncbi.nlm.nih.gov/refseq/MANE/)

---

## 37. Completion checklist

- [ ] Understand the purpose of VCF files.
- [ ] Identify the eight standard VCF columns.
- [ ] Understand INFO and FORMAT fields.
- [ ] Interpret GT, AD, DP, GQ and PL.
- [ ] Understand variant quality metrics.
- [ ] Calculate variant allele frequency.
- [ ] Distinguish VAF from population allele frequency.
- [ ] Inspect VCF headers and records.
- [ ] Count variant records.
- [ ] Understand hard filtering.
- [ ] Understand model-based filtering.
- [ ] Distinguish germline and somatic filtering.
- [ ] Use GATK VariantFiltration.
- [ ] Use GATK SelectVariants.
- [ ] Understand the purpose of variant annotation.
- [ ] Install and check VEP.
- [ ] Understand VEP cache requirements.
- [ ] Run VEP on a filtered VCF.
- [ ] Generate tab-delimited VEP output.
- [ ] Interpret consequence annotations.
- [ ] Understand transcript-specific annotation.
- [ ] Interpret population frequency information.
- [ ] Understand functional prediction scores.
- [ ] Understand clinical annotation categories.
- [ ] Prioritise candidate variants using multiple evidence types.
- [ ] Preserve original and processed VCF files.
- [ ] Record software versions and analysis parameters.
