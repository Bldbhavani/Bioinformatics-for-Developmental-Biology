
# Chapter 02: DNA Methylation Patterns, CpG Sites and Genomic Distribution

## 1. Introduction

DNA methylation is not distributed uniformly across the genome.

Some genomic regions contain many methylated CpG sites, while other regions remain relatively unmethylated.

The methylation pattern depends on several factors, including:

- Genomic location.
- Cell type.
- Developmental stage.
- Gene activity.
- Chromatin organisation.
- Environmental and biological conditions.

Understanding where DNA methylation occurs is essential for interpreting epigenomic datasets.

For example, increased methylation at a promoter-associated CpG island may be associated with transcriptional repression, whereas gene-body methylation can occur in actively transcribed genes.

This chapter covers:

- CpG dinucleotides.
- CpG density and distribution.
- CpG islands, shores, shelves and open sea regions.
- Promoter methylation.
- Gene-body methylation.
- Enhancer methylation.
- Repetitive DNA methylation.
- Strand-specific methylation concepts.
- Genomic annotations and methylation profiles.
- Practical inspection of methylation regions.

---

## 2. Understanding CpG Sites

A CpG site is a DNA sequence in which cytosine is followed by guanine on the same DNA strand.

The letter p represents the phosphate linkage between the two nucleotides.

```text
5' - C - G - 3'
       |
   Phosphate
```

The cytosine in a CpG site can undergo DNA methylation.

The methylated form is called 5-methylcytosine (5mC).

### 2.1 Why are CpG sites important?

CpG sites are important because they are common locations of DNA methylation in mammalian genomes.

Their methylation can influence:

- Promoter activity.
- Gene regulation.
- Genomic imprinting.
- Repetitive element repression.
- Developmental processes.
- Cell identity.

### 2.2 CpG is not the same as GpC

The order of the nucleotides matters.

| Sequence | Meaning |
|---|---|
| CpG | Cytosine followed by guanine |
| GpC | Guanine followed by cytosine |

CpG methylation generally refers to modification of the cytosine within a CpG dinucleotide.

---

## 3. Why Is CpG Methylation Common in Mammals?

In mammalian genomes, many CpG sites are methylated.

However, CpG sites are less frequent than expected in much of the genome.

One important reason is the chemical instability of methylated cytosine.

### 3.1 Deamination of 5-methylcytosine

5-methylcytosine can undergo spontaneous deamination.

This converts 5-methylcytosine into thymine.

```text
5-methylcytosine
        |
        | Deamination
        v
Thymine
```

If this change is not repaired, it can become a permanent C-to-T mutation after DNA replication.

Over evolutionary time, this contributes to the reduced frequency of CpG dinucleotides in many genomic regions.

### 3.2 Why are CpG islands different?

Some regions, particularly many promoter-associated CpG islands, retain relatively high CpG density.

These regions are often maintained in an unmethylated state in many cell types.

However, methylation patterns depend on genomic context and cell identity.

---

## 4. CpG Density

CpG density describes how frequently CpG sites occur within a genomic region.

A region with a high concentration of CpG sites has high CpG density.

A region with relatively few CpG sites has low CpG density.

### 4.1 Factors used to identify CpG-rich regions

Traditional CpG island definitions commonly consider:

- Region length.
- GC content.
- Observed-to-expected CpG ratio.

A widely used historical definition identifies regions that are:

- Longer than approximately 200 base pairs.
- Greater than approximately 50% GC.
- Have an observed-to-expected CpG ratio greater than 0.6.

These are conventional criteria rather than universal biological boundaries.

Different software packages and databases may use different definitions.

### 4.2 Observed-to-expected CpG ratio

The observed-to-expected CpG ratio compares the number of observed CpG dinucleotides with the number expected based on the frequency of cytosine and guanine.

A simplified expression is:

\[
\text{CpG observed/expected}
=
\frac{N_{CpG}\times L}{N_C\times N_G}
\]

Where:

- \(N_{CpG}\) = number of observed CpG dinucleotides.
- \(L\) = sequence length.
- \(N_C\) = number of cytosines.
- \(N_G\) = number of guanines.

The exact calculation depends on the sequence window and convention used.

### 4.3 Why calculate CpG density?

CpG density helps identify regions that may have distinct methylation patterns.

It is useful for:

- CpG island annotation.
- Promoter studies.
- Methylation profiling.
- Comparing regulatory regions.
- Identifying CpG-rich genomic features.

---

## 5. CpG Islands

CpG islands are genomic regions with relatively high CpG density.

They are frequently located near gene promoters.

### 5.1 Common characteristics

CpG islands often show:

- High GC content.
- High CpG density.
- Relatively low methylation in many normal somatic cell types.
- Association with gene promoters.

However, not every CpG island is located at a promoter, and not every promoter contains a CpG island.

### 5.2 CpG island methylation

The methylation status of a CpG island can be associated with gene regulation.

For example:

```text
Promoter CpG island:

Low methylation
      |
      v
Promoter may remain accessible
      |
      v
Gene may be transcriptionally active
```

In another context:

```text
Promoter CpG island:

High methylation
      |
      v
Recruitment of methylation-associated
repressive proteins may occur
      |
      v
Reduced transcription may occur
```

These are general patterns, not guaranteed outcomes.

### 5.3 Biological importance

CpG islands are important in:

- Developmental gene regulation.
- Promoter activity.
- Cell differentiation.
- Genomic imprinting.
- Cancer-associated gene silencing.

---

## 6. CpG Shores, Shelves and Open Sea Regions

CpG islands are surrounded by regions that can also show biologically meaningful methylation variation.

### 6.1 CpG shores

CpG shores are regions immediately adjacent to CpG islands.

They are commonly defined as extending approximately 2 kilobases on either side of an island.

They can show:

- Tissue-specific methylation.
- Cell-type-specific methylation.
- Development-associated changes.
- Disease-associated changes.

### 6.2 CpG shelves

CpG shelves are located further away from CpG islands.

A common convention defines shelves as the regions approximately 2–4 kilobases from an island.

### 6.3 Open sea regions

Open sea refers to genomic regions outside the defined CpG islands, shores and shelves.

These regions often have lower CpG density.

They may include:

- Intergenic regions.
- Gene bodies.
- Distal regulatory regions.
- Repetitive genomic regions.

### 6.4 Comparison

| Region | General definition | Common characteristic |
|---|---|---|
| CpG island | CpG-rich genomic region | Frequently promoter-associated |
| CpG shore | Approximately 0–2 kb from an island | Often tissue-specific methylation variation |
| CpG shelf | Approximately 2–4 kb from an island | Can contain regulatory methylation differences |
| Open sea | Outside these defined regions | Often lower CpG density |

These classifications are commonly used in methylation-array analysis.

The exact annotation depends on the reference database and definition used.

### 6.5 Conceptual diagram

```text
Open sea
   |
   v
CpG shelf
   |
   v
CpG shore
   |
   v
CpG ISLAND
   |
   v
CpG shore
   |
   v
CpG shelf
   |
   v
Open sea
```

---

## 7. Promoter DNA Methylation

A promoter is a regulatory region associated with the initiation of transcription.

It is located near the transcription start site (TSS) of a gene.

Some promoters contain CpG islands.

### 7.1 Promoter methylation and transcription

Promoter methylation can be associated with transcriptional repression.

Possible mechanisms include:

1. Methylation alters the ability of certain transcription factors to bind DNA.
2. Methyl-CpG-binding proteins recognise methylated DNA.
3. These proteins can recruit repressive chromatin-associated complexes.
4. Local chromatin organisation may become less favourable for transcription.
5. Gene expression may decrease.

### 7.2 Example

Consider a hypothetical developmental gene.

```text
Condition A:

Promoter methylation: Low
Gene expression: High


Condition B:

Promoter methylation: High
Gene expression: Low
```

This pattern is consistent with promoter-associated repression.

However, correlation between methylation and expression does not independently establish causation.

### 7.3 Important considerations

Promoter methylation should be interpreted with:

- Gene-expression measurements.
- Chromatin accessibility.
- Histone modification data.
- Cell-type information.
- Genomic annotations.

---

## 8. Gene-Body DNA Methylation

Gene-body methylation refers to methylation within the transcribed region of a gene.

This includes regions such as:

- Exons.
- Introns.
- Other internal gene-associated regions.

### 8.1 Gene-body methylation and expression

Unlike promoter methylation, gene-body methylation is frequently observed in actively transcribed genes.

Its relationship with transcription is complex.

Potential associations include:

- Transcriptional activity.
- Suppression of inappropriate internal transcription initiation.
- Alternative promoter regulation.
- Transcript processing.
- Cell-type-specific gene regulation.

### 8.2 Example

```text
Gene A:

Promoter methylation: Low
Gene-body methylation: Moderate
Gene expression: High
```

This pattern is biologically possible.

Therefore, high gene-body methylation should not automatically be interpreted as gene silencing.

### 8.3 Why is this important?

If a researcher measures methylation across an entire gene without separating promoter and gene-body regions, the biological interpretation may become misleading.

Always examine the location of the methylated CpG sites.

---

## 9. Enhancer DNA Methylation

Enhancers are regulatory DNA regions that can influence transcription from gene promoters.

They may be located:

- Upstream of a gene.
- Downstream of a gene.
- Within introns.
- Far away from their target genes.

Enhancer activity depends on multiple regulatory features.

### 9.1 Enhancer methylation

DNA methylation at enhancer regions can be associated with enhancer activity.

In many contexts:

- Active enhancers are relatively hypomethylated.
- Inactive enhancers may show higher methylation.

However, these patterns are not universal.

### 9.2 Additional enhancer features

Researchers often examine:

- Chromatin accessibility.
- H3K27ac.
- H3K4me1.
- Transcription factor binding.
- Enhancer RNA.
- Candidate enhancer-promoter interactions.

### 9.3 Example

Suppose an enhancer is associated with a developmental gene.

```text
Control:

Enhancer methylation: Higher
Enhancer accessibility: Lower
Gene expression: Lower


Differentiating cells:

Enhancer methylation: Lower
Enhancer accessibility: Higher
Gene expression: Higher
```

This combination supports a candidate relationship between enhancer activation and gene expression.

Further evidence is required to establish the enhancer's functional role.

---

## 10. DNA Methylation in Repetitive Elements

The genome contains many repetitive DNA sequences.

These include:

- Long interspersed nuclear elements (LINEs).
- Short interspersed nuclear elements (SINEs).
- Long terminal repeats (LTRs).
- Endogenous retroviral sequences.
- Satellite DNA.

Some repetitive elements have the potential to produce RNA or contribute to genomic instability.

DNA methylation helps suppress inappropriate transcription from many repetitive regions.

### 10.1 Why is methylation important?

Methylation of repetitive DNA can contribute to:

- Suppression of transposable element activity.
- Genome stability.
- Regulation of repetitive sequences.
- Protection against inappropriate transcription.

### 10.2 Global hypomethylation

Reduced methylation across repetitive elements or other genomic regions is sometimes observed in cancer.

It can be associated with:

- Increased transposable element activity.
- Genomic instability.
- Altered transcription.

However, global hypomethylation and local promoter hypermethylation can occur simultaneously.

---

## 11. DNA Methylation Across Genomic Contexts

Different genomic regions show different methylation patterns.

| Genomic context | Common methylation pattern | Possible biological significance |
|---|---|---|
| Promoter CpG island | Often unmethylated | Permissive promoter regulation |
| Repressed promoter | May be highly methylated | Transcriptional repression |
| Gene body | Frequently methylated | Associated with transcription and gene regulation |
| Active enhancer | Often relatively hypomethylated | May support enhancer activity |
| Repetitive DNA | Frequently methylated | Suppression of repetitive elements |
| Imprinted region | Parent-specific methylation | Parent-of-origin-dependent expression |

These are broad associations.

The exact pattern depends on cell type, developmental stage, genomic context and biological condition.

---

## 12. Strand-Specific DNA Methylation

DNA is double-stranded.

CpG sites are usually represented as symmetric sites because the complementary strand also contains a CpG at the corresponding position.

For example:

```text
Forward strand:
5' - C G - 3'
     | |
3' - G C - 5'
Reverse strand
```

The cytosine on each strand can be methylated.

### 12.1 Symmetric methylation

When both complementary cytosines are methylated, the CpG site is symmetrically methylated.

This pattern is important for maintenance methylation.

### 12.2 Hemimethylation

Hemimethylation occurs when one strand is methylated but the complementary strand is not.

It can occur after DNA replication before maintenance methylation is completed.

DNMT1 preferentially recognises hemimethylated DNA.

### 12.3 Non-CpG methylation

DNA methylation can also occur outside CpG sites.

Examples include:

- CpA.
- CpT.
- CpC.

These are collectively described as non-CpG methylation.

Non-CpG methylation is particularly relevant in certain cell types, including embryonic stem cells and some neuronal populations.

It is often discussed as mCH, where H represents A, C or T.

---

## 13. DNA Methylation in Different Cell Types

Methylation patterns vary across cell populations.

For example:

- Embryonic stem cells.
- Neural cells.
- Muscle cells.
- Immune cells.
- Germ cells.
- Placental cells.

Each cell type has characteristic regulatory requirements.

### 13.1 Cell-type-specific methylation

A genomic region may be methylated in one cell type and relatively unmethylated in another.

This can contribute to differences in gene expression and cell identity.

### 13.2 Why study cell-type-specific methylation?

Bulk tissue methylation measurements combine information from multiple cell populations.

A change in methylation may reflect:

1. A true methylation change within a cell type.
2. A change in the proportions of different cell types.
3. Both effects.

Single-cell or cell-type-resolved approaches can help distinguish these possibilities.

---

## 14. DNA Methylation and Developmental Regulation

DNA methylation patterns change during embryonic development.

These changes contribute to the establishment of distinct cellular identities.

### 14.1 Early embryonic development

Early development involves extensive methylation reprogramming.

Different parental genomes undergo distinct early reprogramming processes, and methylation patterns change as embryonic development progresses.

### 14.2 Lineage specification

As cells become committed to particular lineages, methylation patterns are remodelled.

For example:

```text
Early developmental cell
          |
          v
Lineage specification
          |
          v
Changes in regulatory DNA methylation
          |
          v
Cell-type-specific gene regulation
          |
          v
Differentiated cell
```

### 14.3 Germline development

Germ cells undergo extensive epigenetic reprogramming.

This includes erasure and subsequent establishment of DNA methylation patterns.

These processes are important for:

- Germ cell development.
- Genomic imprinting.
- Reproductive function.
- Normal embryonic development in the next generation.

---

## 15. Practical: Inspecting CpG Sites in a Genome

This section introduces basic ways to investigate CpG sites and genomic annotations.

The examples use R and Bioconductor.

### 15.1 Install required packages

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "Biostrings",
  "BSgenome.Hsapiens.UCSC.hg38",
  "GenomicRanges",
  "GenomeInfoDb"
))
```

Package availability and installation requirements depend on the installed R and Bioconductor versions.

### 15.2 Load packages

```r
library(Biostrings)
library(BSgenome.Hsapiens.UCSC.hg38)
library(GenomicRanges)
library(GenomeInfoDb)
```

### 15.3 Access the reference genome

```r
genome <- BSgenome.Hsapiens.UCSC.hg38
```

This example uses human GRCh38.

For mouse data, use a matching mouse reference genome.

### 15.4 Extract a genomic sequence

```r
sequence <- getSeq(
  genome,
  "chr1",
  start = 100000,
  end = 101000
)
```

### 15.5 Count CpG sites

```r
cpg_count <- vcountPattern(
  "CG",
  sequence
)

cpg_count
```

This counts occurrences of the CpG dinucleotide in the extracted sequence.

### 15.6 Calculate GC content

```r
gc_content <- letterFrequency(
  sequence,
  letters = c("G", "C"),
  as.prob = TRUE
)

gc_content
```

Add the G and C proportions:

```r
total_gc <- sum(gc_content)

total_gc
```

The result represents the GC proportion of the extracted sequence.

### 15.7 Calculate observed-to-expected CpG ratio

```r
sequence_length <- width(sequence)

c_count <- letterFrequency(
  sequence,
  letters = "C"
)

g_count <- letterFrequency(
  sequence,
  letters = "G"
)

observed_cpg <- vcountPattern(
  "CG",
  sequence
)

expected_cpg <- (
  as.numeric(c_count) *
  as.numeric(g_count)
) / as.numeric(sequence_length)

cpg_oe <- observed_cpg / expected_cpg

cpg_oe
```

This is a simplified sequence-level calculation.

For formal CpG island annotation, use a defined algorithm and document its criteria.

---

## 16. Practical: Create a Genomic Region

Genomic ranges represent genomic intervals in R.

The GenomicRanges package provides the `GRanges` class.

### 16.1 Create a genomic range

```r
region <- GRanges(
  seqnames = "chr1",
  ranges = IRanges(
    start = 100000,
    end = 101000
  )
)
```

### 16.2 Inspect the region

```r
region
```

### 16.3 Check its length

```r
width(region)
```

### 16.4 Important coordinate considerations

Different genomic file formats may use different coordinate conventions.

For example:

- BED uses zero-based, half-open intervals.
- GRanges uses one-based, closed intervals.

This difference is important when transferring genomic coordinates between files and R objects.

Incorrect coordinate conversion can shift regions by one base.

---

## 17. Practical: Understand a Methylation Table

DNA methylation datasets often contain information about individual CpG sites or genomic regions.

Example:

| Chromosome | Position | Methylated reads | Unmethylated reads |
|---|---:|---:|---:|
| chr1 | 100001 | 8 | 2 |
| chr1 | 100002 | 3 | 7 |
| chr1 | 100003 | 10 | 0 |

### 17.1 Calculate methylation percentage

The basic calculation is:

\[
\text{Methylation percentage}
=
\frac{\text{Methylated reads}}
{\text{Methylated reads}+\text{Unmethylated reads}}
\times 100
\]

### 17.2 Example in R

```r
methylation_data <- data.frame(
  chromosome = c("chr1", "chr1", "chr1"),
  position = c(100001, 100002, 100003),
  methylated = c(8, 3, 10),
  unmethylated = c(2, 7, 0)
)
```

Calculate the percentage:

```r
methylation_data$methylation_percentage <- (
  methylation_data$methylated /
  (
    methylation_data$methylated +
    methylation_data$unmethylated
  )
) * 100
```

Inspect:

```r
methylation_data
```

### 17.3 Interpretation

A methylation percentage of:

- 0% means no methylated reads were observed.
- 50% means equal methylated and unmethylated read counts.
- 100% means all informative reads were methylated.

These percentages describe the observed reads.

They do not necessarily mean that the same percentage of cells carries the modification.

The interpretation depends on sample composition, sequencing depth, assay characteristics and biological context.

---

## 18. Common Interpretation Errors

### Error 1: Assuming all CpG islands are unmethylated

Many promoter-associated CpG islands are unmethylated in normal cells.

However, some CpG islands can be methylated in particular tissues, developmental stages or disease contexts.

### Error 2: Assuming all DNA methylation represses transcription

The effect depends on genomic location.

Promoter methylation is often associated with repression, whereas gene-body methylation can occur in actively transcribed genes.

### Error 3: Treating all non-CpG regions as biologically unimportant

Open sea regions and CpG-poor regions can contain important regulatory elements.

### Error 4: Ignoring cell composition

A methylation difference in bulk tissue may result from changes in cell proportions rather than a true change within individual cell types.

### Error 5: Ignoring genomic coordinates

Incorrect genome assembly or coordinate conventions can result in incorrect genomic annotation.

### Error 6: Comparing methylation percentages without considering coverage

A methylation percentage calculated from two reads is much less reliable than the same percentage calculated from many informative reads.

Always consider sequencing coverage.

---

## 19. Best Practices

1. Confirm the genome assembly before analysing methylation data.
2. Use consistent genomic coordinate conventions.
3. Distinguish CpG islands, shores, shelves and open sea regions.
4. Separate promoter, gene-body and enhancer methylation.
5. Consider cell-type-specific methylation patterns.
6. Examine methylation coverage alongside methylation percentages.
7. Consider non-CpG methylation where biologically relevant.
8. Avoid assuming that methylation always represses transcription.
9. Integrate methylation data with gene expression where possible.
10. Document the CpG island definition and annotation source.
11. Consider cell composition in bulk tissue studies.
12. Preserve sample-level biological replicate information.

---

## 20. Key Takeaways

1. CpG sites contain cytosine followed by guanine on the same DNA strand.
2. CpG methylation is a major form of DNA methylation in mammals.
3. CpG density varies across genomic regions.
4. CpG islands are relatively CpG-rich regions and are frequently associated with promoters.
5. CpG shores and shelves are adjacent regions that can show important methylation variation.
6. Open sea regions include many CpG-poor genomic regions.
7. Promoter methylation is often associated with reduced transcription.
8. Gene-body methylation can occur in actively transcribed genes.
9. Enhancer methylation can be associated with changes in regulatory activity.
10. Repetitive DNA methylation helps maintain genome stability.
11. Methylation patterns vary between cell types and developmental stages.
12. Methylation percentages must be interpreted alongside sequencing coverage.
13. Genomic coordinates and reference assemblies must be consistent.
14. Integrating methylation with gene expression and chromatin accessibility improves biological interpretation.

---

## 21. References and Documentation

1. UCSC Genome Browser: https://genome.ucsc.edu/
2. NCBI Genome: https://www.ncbi.nlm.nih.gov/datasets/genome/
3. Bioconductor: https://www.bioconductor.org/
4. Biostrings Documentation: https://bioconductor.org/packages/Biostrings/
5. GenomicRanges Documentation: https://bioconductor.org/packages/GenomicRanges/
6. Illumina DNA Methylation Resources: https://www.illumina.com/
7. Bird A. (2002). DNA methylation patterns and epigenetic memory. *Genes & Development*.
8. Deaton AM and Bird A. (2011). CpG islands and the regulation of transcription. *Genes & Development*.
9. Jones PA. (2012). Functions of DNA methylation: islands, start sites, gene bodies and beyond. *Nature Reviews Genetics*.
10. Smith ZD and Meissner A. (2013). DNA methylation: roles in mammalian development. *Nature Reviews Genetics*.
