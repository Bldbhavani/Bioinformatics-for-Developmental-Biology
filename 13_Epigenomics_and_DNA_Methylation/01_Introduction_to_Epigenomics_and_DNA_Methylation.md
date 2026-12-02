
# Chapter 01: Introduction to Epigenomics and DNA Methylation

## 1. Introduction

The genome contains the DNA instructions required for the development, maintenance and functioning of an organism.

However, almost every cell in an organism contains broadly the same DNA sequence, while different cell types perform very different functions.

For example:

- Neurons transmit electrical and chemical signals.
- Muscle cells generate force and movement.
- Liver cells perform metabolic functions.
- Epithelial cells form protective tissue barriers.
- Stem cells can self-renew and differentiate into specialised cell types.

These differences cannot be explained by DNA sequence alone.

Cells also regulate how their genetic information is organised, accessed and used.

One important layer of this regulation is **epigenetics**.

Epigenetic mechanisms influence gene activity through changes in chromatin organisation and chemical modifications to DNA and histone proteins, without requiring a change in the underlying DNA sequence.

DNA methylation is one of the most extensively studied epigenetic modifications.

This chapter introduces:

- Epigenetics and epigenomics.
- The relationship between DNA sequence and gene regulation.
- Chromatin organisation.
- Major epigenetic mechanisms.
- DNA methylation.
- Biological functions of DNA methylation.
- DNA methylation in development and disease.
- Common experimental approaches used to study epigenetic modifications.

---

## 2. What Is Epigenetics?

Epigenetics refers to mechanisms that influence gene activity and cellular characteristics without changing the underlying DNA sequence.

The term is commonly used to describe regulatory information associated with DNA and chromatin.

### 2.1 A simple example

Consider two cells:

```text
Cell A: Neuron

Cell B: Muscle cell
```

Both cells contain broadly the same genome.

However, they express different groups of genes.

Some genes are active in neurons but inactive in muscle cells.

Other genes are active in muscle cells but inactive in neurons.

Differences in gene regulation contribute to these specialised cellular identities.

Epigenetic mechanisms help establish and maintain these patterns of gene activity.

### 2.2 Important characteristics

Epigenetic regulation can influence:

- Gene expression.
- Chromatin accessibility.
- Cell differentiation.
- Cellular identity.
- Developmental processes.
- Responses to environmental signals.
- Maintenance of specialised cellular states.

Some epigenetic states can persist through cell division.

However, epigenetic marks are not necessarily permanent. They can be established, removed or modified during development and in response to biological conditions.

---

## 3. What Is Epigenomics?

Epigenomics is the genome-wide study of epigenetic modifications and chromatin-associated regulatory features.

While epigenetics can refer to an individual regulatory mechanism or modification, epigenomics investigates these features across large portions of the genome or the entire genome.

### 3.1 Epigenetics versus epigenomics

| Term | Meaning |
|---|---|
| Genetics | Study of DNA sequence, genes and inheritance |
| Epigenetics | Study of regulatory mechanisms that influence gene activity without changing the underlying DNA sequence |
| Epigenomics | Genome-wide investigation of epigenetic modifications and chromatin states |
| Transcriptomics | Genome-wide study of RNA transcripts |
| Genomics | Study of the genome and its sequence or organisation |

### 3.2 Example

Suppose researchers want to investigate how stem cells differentiate into specialised cells.

They may study:

- DNA methylation across the genome.
- Histone modifications.
- Chromatin accessibility.
- Gene expression.
- Regulatory interactions.

Combining these measurements helps researchers understand how the regulatory landscape changes during differentiation.

---

## 4. DNA Sequence and Epigenetic Regulation

The DNA sequence contains the genetic information of a cell.

However, not every gene needs to be active at the same time.

Cells use regulatory mechanisms to control which genes are accessible and expressed.

### 4.1 Genetic changes

Genetic changes involve alterations to the DNA sequence.

Examples include:

- Single nucleotide variants.
- Insertions.
- Deletions.
- Copy number changes.
- Structural variants.

### 4.2 Epigenetic changes

Epigenetic changes involve modifications to DNA-associated regulatory information.

Examples include:

- DNA methylation.
- Histone modifications.
- Chromatin remodelling.
- Changes in chromatin organisation.

### 4.3 Comparison

| Feature | Genetic variation | Epigenetic modification |
|---|---|---|
| DNA sequence | Changes | Not necessarily changed |
| Examples | Mutation, insertion, deletion | DNA methylation, histone modification |
| Main effect | Can alter genetic information or function | Can influence gene regulation and chromatin state |
| Reversibility | Depends on the type of sequence change | Many epigenetic marks can be dynamically modified |
| Measurement | DNA sequencing and genotyping | Bisulfite sequencing, ChIP-seq, ATAC-seq and related methods |

A genetic change can also influence epigenetic regulation.

The two types of regulation are connected rather than completely independent.

---

## 5. Organisation of DNA Inside the Cell

To understand epigenetic regulation, it is important to understand how DNA is packaged.

In eukaryotic cells, DNA is organised inside the nucleus.

The DNA molecule is extremely long relative to the size of the nucleus.

It is therefore packaged with proteins to form chromatin.

### 5.1 What is chromatin?

Chromatin is a complex of DNA, histone proteins and other associated proteins.

It helps organise DNA and regulate access to genomic regions.

### 5.2 Nucleosomes

The basic repeating unit of chromatin is the nucleosome.

A nucleosome consists of DNA wrapped around a histone protein complex.

The histone core contains:

- Two copies of histone H2A.
- Two copies of histone H2B.
- Two copies of histone H3.
- Two copies of histone H4.

Approximately 147 base pairs of DNA are wrapped around the histone octamer.

Linker DNA connects neighbouring nucleosomes.

### 5.3 Chromatin organisation

```text
DNA double helix
       |
       v
DNA wrapped around histones
       |
       v
Nucleosomes
       |
       v
Chromatin fibres and higher-order organisation
       |
       v
Chromosome organisation
```

This packaging allows DNA to fit inside the nucleus and contributes to the regulation of genomic activity.

---

## 6. Euchromatin and Heterochromatin

Chromatin can exist in different structural and functional states.

Two commonly described states are euchromatin and heterochromatin.

### 6.1 Euchromatin

Euchromatin is generally less compact.

Characteristics include:

- Greater accessibility to regulatory proteins.
- Enrichment for many actively transcribed regions.
- Greater accessibility for transcriptional machinery.

However, not every accessible region is actively transcribed.

### 6.2 Heterochromatin

Heterochromatin is generally more compact.

Characteristics include:

- Reduced accessibility in many regions.
- Enrichment for transcriptionally repressed regions.
- Important roles in genome stability and repetitive DNA regulation.

Some heterochromatic regions are constitutive, while others can change according to cell type and developmental state.

### 6.3 Comparison

| Feature | Euchromatin | Heterochromatin |
|---|---|---|
| Structure | Generally less compact | Generally more compact |
| Accessibility | Often higher | Often lower |
| Transcription | Often associated with active genes | Often associated with repression |
| Regulatory state | Can support transcription | Often restricts transcription |

These are broad patterns rather than absolute rules.

Chromatin organisation is dynamic, and transcriptional activity depends on multiple regulatory factors.

---

## 7. Major Epigenetic Mechanisms

Several mechanisms contribute to epigenetic regulation.

### 7.1 DNA methylation

DNA methylation involves the addition of a methyl group to DNA.

In mammals, it most commonly occurs at cytosine bases followed by guanine bases.

These sites are known as CpG sites.

DNA methylation can influence:

- Gene transcription.
- Promoter activity.
- Transposable element repression.
- Genomic imprinting.
- X-chromosome inactivation.
- Developmental regulation.

### 7.2 Histone modifications

Histone proteins can undergo chemical modifications.

Examples include:

- Acetylation.
- Methylation.
- Phosphorylation.
- Ubiquitination.

These modifications can influence chromatin structure and the recruitment of regulatory proteins.

### 7.3 Chromatin remodelling

Chromatin remodelling complexes use energy, commonly from ATP hydrolysis, to alter nucleosome positioning or organisation.

This can change the accessibility of DNA to transcription factors and other proteins.

### 7.4 Non-coding RNA

Non-coding RNAs are RNA molecules that do not primarily function as protein-coding transcripts.

Some non-coding RNAs participate in gene regulation and chromatin-associated processes.

Examples include:

- Long non-coding RNAs.
- Small regulatory RNAs.
- MicroRNAs.

Not all non-coding RNA mechanisms are classified as epigenetic. Their regulatory effects depend on the specific mechanism.

### 7.5 Summary

| Mechanism | Main feature |
|---|---|
| DNA methylation | Addition of methyl groups to DNA |
| Histone modification | Chemical modification of histone proteins |
| Chromatin remodelling | Changes in nucleosome positioning and chromatin organisation |
| Non-coding RNA regulation | RNA-mediated control of gene expression and chromatin-associated processes |

---

## 8. What Is DNA Methylation?

DNA methylation is a chemical modification in which a methyl group is added to a DNA base.

In mammalian cells, the most extensively studied form is methylation of cytosine at the fifth carbon position.

This modification is called **5-methylcytosine (5mC)**.

### 8.1 Structure

A methyl group consists of:

```text
CH3
```

During DNA methylation, this methyl group is added to the cytosine base.

```text
Cytosine
    |
    | Addition of a methyl group
    v
5-methylcytosine (5mC)
```

The DNA sequence itself remains unchanged.

The chemical modification alters the regulatory properties of the DNA.

### 8.2 CpG sites

In mammalian genomes, DNA methylation is particularly common at CpG sites.

CpG means:

- C = Cytosine.
- p = Phosphate linkage.
- G = Guanine.

A CpG site consists of a cytosine nucleotide followed by a guanine nucleotide on the same DNA strand.

The cytosine is the base that can undergo methylation.

### 8.3 Why are CpG sites important?

CpG sites are important because their methylation patterns are associated with:

- Promoter regulation.
- Gene expression.
- Development.
- Genomic imprinting.
- Repetitive element repression.
- Disease-associated epigenetic changes.

---

## 9. CpG Islands, Shores and Shelves

CpG sites are not distributed uniformly across the genome.

Some genomic regions contain a high concentration of CpG sites.

These regions are called CpG islands.

### 9.1 CpG islands

CpG islands are genomic regions with relatively high CpG density and GC content.

They are commonly found near gene promoters.

Many promoter-associated CpG islands are unmethylated in cells where the corresponding genes are active or capable of being activated.

However, promoter CpG island methylation can be associated with transcriptional repression.

### 9.2 CpG shores

CpG shores are regions located close to CpG islands.

They can show substantial tissue-specific and cell-type-specific methylation variation.

### 9.3 CpG shelves

CpG shelves are regions located further away from CpG islands than shores.

### 9.4 Conceptual organisation

```text
CpG shelf
    |
    v
CpG shore
    |
    v
CpG island
    |
    v
CpG shore
    |
    v
CpG shelf
```

### 9.5 Biological significance

Different genomic regions can have different methylation patterns.

For example:

- Promoter methylation may be associated with transcriptional repression.
- Gene-body methylation can occur in actively transcribed genes.
- Enhancer methylation can be associated with regulatory activity.
- Repetitive DNA methylation helps suppress unwanted transcription.

Therefore, DNA methylation should always be interpreted in its genomic context.

---

## 10. How Is DNA Methylation Established?

DNA methylation is established and maintained by specialised enzymes called DNA methyltransferases.

These enzymes transfer methyl groups to DNA.

### 10.1 DNMT1

DNMT1 is commonly described as the maintenance DNA methyltransferase.

Its major role is to maintain DNA methylation patterns after DNA replication.

When DNA replicates, the newly synthesised strand initially lacks the methylation pattern present on the parental strand.

DNMT1 preferentially recognises hemimethylated DNA and helps restore the methylation pattern.

### 10.2 DNMT3A and DNMT3B

DNMT3A and DNMT3B are important de novo DNA methyltransferases.

They establish new DNA methylation patterns.

These enzymes are important during:

- Early embryonic development.
- Cell differentiation.
- Establishment of tissue-specific methylation patterns.

### 10.3 DNMT3L

DNMT3L is a regulatory protein that supports DNMT3A and DNMT3B activity in particular biological contexts.

It does not function as a conventional catalytic DNA methyltransferase.

It is important in germline methylation and genomic imprinting.

### 10.4 Summary

| Enzyme | Main function |
|---|---|
| DNMT1 | Maintenance of DNA methylation |
| DNMT3A | De novo DNA methylation |
| DNMT3B | De novo DNA methylation |
| DNMT3L | Regulatory support for de novo methylation in specific contexts |

---

## 11. How Is DNA Methylation Removed?

DNA methylation can be lost through passive or active mechanisms.

### 11.1 Passive demethylation

Passive demethylation occurs when methylation is not properly maintained during successive rounds of DNA replication.

If maintenance methylation is reduced or absent, methylation can become diluted across cell divisions.

### 11.2 Active demethylation

Active demethylation involves enzymatic processes that modify methylated cytosine.

The TET family of enzymes plays an important role.

The main members are:

- TET1.
- TET2.
- TET3.

These enzymes oxidise 5-methylcytosine through several intermediates.

The major products include:

1. 5-hydroxymethylcytosine (5hmC).
2. 5-formylcytosine (5fC).
3. 5-carboxylcytosine (5caC).

Further processing, including DNA repair pathways, can restore unmodified cytosine.

### 11.3 Conceptual pathway

```text
5-methylcytosine (5mC)
          |
          | TET enzymes
          v
5-hydroxymethylcytosine (5hmC)
          |
          v
5-formylcytosine (5fC)
          |
          v
5-carboxylcytosine (5caC)
          |
          v
DNA repair and replacement
          |
          v
Unmodified cytosine
```

The pathway can involve additional biochemical steps and intermediates.

### 11.4 Important distinction

5hmC is not simply identical to unmethylated cytosine.

It is a distinct DNA modification with its own biological distribution and potential regulatory significance.

This distinction becomes important when selecting DNA methylation measurement methods.

---

## 12. DNA Methylation and Gene Expression

DNA methylation can influence transcription, but its effect depends on the genomic location and biological context.

### 12.1 Promoter methylation

DNA methylation at promoter-associated CpG islands is often associated with reduced gene expression.

Possible mechanisms include:

- Interference with transcription factor binding.
- Recruitment of methyl-CpG-binding proteins.
- Recruitment of chromatin-associated repressive complexes.
- Changes in local chromatin organisation.

### 12.2 Gene-body methylation

DNA methylation within gene bodies can be observed in actively transcribed genes.

Its relationship with gene expression is complex.

Gene-body methylation may be associated with transcriptional activity, alternative promoter regulation and suppression of inappropriate transcription initiation.

It should not automatically be interpreted as gene repression.

### 12.3 Enhancer methylation

Enhancers are regulatory DNA regions that can influence transcription from promoters.

Enhancer methylation can be associated with changes in enhancer activity.

However, enhancer function also depends on:

- Transcription factor binding.
- Histone modifications.
- Chromatin accessibility.
- Three-dimensional chromatin organisation.

### 12.4 Summary

| Genomic location | Possible relationship |
|---|---|
| Promoter CpG island | Methylation is often associated with repression |
| Gene body | May occur in actively transcribed genes |
| Enhancer | Methylation can be associated with reduced or altered enhancer activity |
| Repetitive DNA | Methylation helps suppress unwanted transcription |

**Important:** DNA methylation is not a universal ON/OFF switch for gene expression.

Always consider the genomic location, cell type and other regulatory information.

---

## 13. DNA Methylation During Development

DNA methylation is dynamically regulated during development.

It contributes to the establishment and maintenance of cellular identity.

### 13.1 Early embryonic development

Following fertilisation, the embryo undergoes extensive epigenetic reprogramming.

DNA methylation patterns are extensively remodelled during early development.

These changes help establish a regulatory landscape compatible with embryonic development.

### 13.2 Implantation and early development

During early development, methylation patterns are progressively established and maintained in different embryonic cell populations.

These patterns contribute to developmental gene regulation.

### 13.3 Cell differentiation

As cells differentiate, they acquire distinct gene-expression programmes.

DNA methylation patterns can change during this process.

For example:

- Genes required for a particular lineage may remain accessible and relatively unmethylated at relevant regulatory regions.
- Genes associated with alternative lineages may acquire repressive methylation patterns.
- Tissue-specific regulatory elements may undergo changes in methylation.

### 13.4 Germline development

DNA methylation undergoes extensive reprogramming during germ cell development.

New methylation patterns are established in the developing germline.

These processes are important for genomic imprinting and reproductive development.

### 13.5 Why is this important?

Studying DNA methylation during development can help investigate:

- Cell fate decisions.
- Stem cell differentiation.
- Embryonic lineage specification.
- Germ cell development.
- Genomic imprinting.
- Developmental abnormalities.

---

## 14. Genomic Imprinting

Genomic imprinting is an epigenetic phenomenon in which gene expression depends on whether an allele was inherited from the mother or the father.

At imprinted regions, one parental allele may be expressed more strongly or exclusively, while the other is repressed.

DNA methylation is an important mechanism involved in establishing and maintaining many imprinting patterns.

### 14.1 Example

Consider a gene with two parental copies:

```text
Maternal allele: Methylated
Paternal allele: Unmethylated
```

Depending on the regulatory region and gene, this may result in preferential expression from the paternal allele.

The actual expression pattern depends on the specific imprinted locus.

### 14.2 Biological significance

Genomic imprinting is important in:

- Embryonic development.
- Placental development.
- Growth regulation.
- Metabolic development.
- Reproductive biology.

Abnormal imprinting can contribute to developmental disorders.

---

## 15. DNA Methylation and Disease

Abnormal DNA methylation patterns have been associated with several diseases.

### 15.1 Cancer

Cancer cells can show widespread changes in DNA methylation.

Common patterns include:

**Global hypomethylation**

- Reduced methylation across parts of the genome.
- Can contribute to genomic instability.
- May allow inappropriate activation of repetitive elements.

**Promoter hypermethylation**

- Increased methylation at selected gene promoters.
- Can contribute to transcriptional silencing.
- May affect tumour suppressor genes.

### 15.2 Developmental disorders

Abnormal methylation or imprinting patterns can contribute to disorders involving growth and development.

Examples include:

- Prader-Willi syndrome.
- Angelman syndrome.
- Beckwith-Wiedemann syndrome.
- Silver-Russell syndrome.

The molecular causes differ between these disorders and may involve imprinting defects, deletions, uniparental disomy or other genetic and epigenetic mechanisms.

### 15.3 Other biological contexts

DNA methylation is also investigated in:

- Ageing.
- Autoimmune disease.
- Neurological disorders.
- Metabolic disorders.
- Reproductive biology.
- Developmental abnormalities.

An association between methylation and disease does not automatically establish that methylation caused the disease.

---

## 16. How Is DNA Methylation Studied?

Several experimental techniques are used to investigate DNA methylation.

### 16.1 Bisulfite sequencing

Bisulfite sequencing is a widely used method for measuring DNA methylation.

Sodium bisulfite treatment chemically converts most unmethylated cytosines into uracil.

During subsequent PCR and sequencing, these are generally read as thymine.

5-methylcytosine is largely protected from this conversion under standard conditions.

This difference allows methylation patterns to be inferred.

### 16.2 Conceptual example

Before treatment:

```text
DNA sequence:
C G A C G T
```

After bisulfite treatment:

```text
Unmethylated C:
Converted to U
```

After PCR and sequencing:

```text
Unmethylated C:
Read as T

Methylated C:
Generally remains C
```

The comparison between the reference sequence and sequencing results provides information about cytosine methylation.

### 16.3 Whole-genome bisulfite sequencing

Whole-genome bisulfite sequencing (WGBS) measures DNA methylation across much of the genome.

It can provide base-resolution methylation information.

It is useful for:

- Genome-wide methylation profiling.
- Developmental epigenetics.
- Disease-associated methylation analysis.
- Comparing methylation patterns between conditions.

### 16.4 Reduced representation bisulfite sequencing

Reduced representation bisulfite sequencing (RRBS) uses restriction enzymes to enrich for selected genomic regions, particularly CpG-rich regions.

It provides a more targeted and often less expensive alternative to WGBS.

However, it does not provide uniform coverage across the whole genome.

### 16.5 Methylation arrays

DNA methylation microarrays measure methylation at predefined CpG sites.

They are commonly used for:

- Disease studies.
- Tissue comparisons.
- Epigenome-wide association studies.
- DNA methylation biomarker research.

They do not measure every CpG site in the genome.

### 16.6 Summary

| Method | Main purpose |
|---|---|
| WGBS | Genome-wide, base-resolution methylation profiling |
| RRBS | Enriched profiling of selected CpG-rich regions |
| Methylation arrays | Measurement of predefined CpG sites |
| Targeted bisulfite sequencing | Detailed analysis of selected genomic regions |

---

## 17. DNA Methylation Versus Chromatin Accessibility

DNA methylation and chromatin accessibility provide complementary information.

### DNA methylation

Measures the presence of methylated cytosines at genomic positions.

### Chromatin accessibility

Measures how accessible genomic regions are to enzymes or other molecular processes.

### Comparison

| Feature | DNA methylation | ATAC-seq |
|---|---|---|
| Main measurement | DNA methylation | Chromatin accessibility |
| Common assay | Bisulfite sequencing | ATAC-seq |
| Data type | Methylated and unmethylated cytosine measurements | Accessible genomic intervals |
| Main biological information | DNA modification patterns | Regulatory-region accessibility |
| Typical output | Methylation percentages or counts | Peak coordinates and accessibility counts |

### Why combine them?

Researchers can investigate whether changes in DNA methylation are associated with changes in chromatin accessibility.

For example:

```text
Promoter region:

Control:
Lower methylation
Higher accessibility

Treatment:
Higher methylation
Lower accessibility
```

This pattern may be consistent with transcriptional repression.

However, the relationship is not universal and requires additional evidence, such as gene-expression measurements.

---

## 18. Important Terms to Remember

| Term | Meaning |
|---|---|
| Epigenetics | Regulation of gene activity without changing the underlying DNA sequence |
| Epigenomics | Genome-wide study of epigenetic modifications |
| Chromatin | DNA and associated proteins |
| Nucleosome | DNA wrapped around a histone octamer |
| Euchromatin | Generally less compact chromatin |
| Heterochromatin | Generally more compact chromatin |
| DNA methylation | Addition of a methyl group to DNA |
| 5mC | 5-methylcytosine |
| CpG site | Cytosine followed by guanine in the DNA sequence |
| CpG island | Region enriched in CpG sites |
| DNMT1 | Maintenance DNA methyltransferase |
| DNMT3A/3B | De novo DNA methyltransferases |
| TET enzymes | Enzymes involved in oxidation of 5mC |
| 5hmC | 5-hydroxymethylcytosine |
| WGBS | Whole-genome bisulfite sequencing |
| RRBS | Reduced representation bisulfite sequencing |

---

## 19. Key Takeaways

1. Epigenetic mechanisms influence gene regulation without requiring changes to the underlying DNA sequence.
2. Epigenomics investigates epigenetic modifications across the genome.
3. Chromatin consists of DNA and associated proteins.
4. Nucleosomes are the basic repeating units of chromatin.
5. Euchromatin is generally less compact, while heterochromatin is generally more compact.
6. Major epigenetic mechanisms include DNA methylation, histone modification and chromatin remodelling.
7. DNA methylation in mammals commonly occurs at CpG sites.
8. DNMT1 maintains methylation patterns during DNA replication.
9. DNMT3A and DNMT3B establish new methylation patterns.
10. TET enzymes contribute to active DNA demethylation pathways.
11. DNA methylation can influence gene expression differently depending on genomic location.
12. DNA methylation is dynamically regulated during embryonic development and differentiation.
13. Genomic imprinting involves parent-of-origin-dependent gene expression.
14. Bisulfite sequencing is widely used to study DNA methylation.
15. DNA methylation and chromatin accessibility provide complementary information about gene regulation.

---

## 20. References and Documentation

1. National Center for Biotechnology Information (NCBI): https://www.ncbi.nlm.nih.gov/
2. ENCODE Project: https://www.encodeproject.org/
3. Roadmap Epigenomics Project: https://www.roadmapepigenomics.org/
4. International Human Epigenome Consortium: https://ihec-epigenomes.org/
5. UCSC Genome Browser: https://genome.ucsc.edu/
6. Bioconductor: https://www.bioconductor.org/
7. Bird A. (2002). DNA methylation patterns and epigenetic memory. *Genes & Development*.
8. Smith ZD and Meissner A. (2013). DNA methylation: roles in mammalian development. *Nature Reviews Genetics*.
9. Greenberg MVC and Bourc'his D. (2019). The diverse roles of DNA methylation in mammalian development and disease. *Nature Reviews Molecular Cell Biology*.
10. Lister R et al. (2009). Human DNA methylomes at base resolution show widespread epigenomic differences. *Nature*.
