
# Chapter 06: Motif Analysis and Transcription Factor Binding Inference

## 1. Introduction

After identifying accessible chromatin regions through peak calling, the next step is to investigate which transcription factors may regulate those regions.

Transcription factors (TFs) are proteins that recognise specific DNA sequence patterns and regulate gene expression by binding to regulatory DNA elements.

In scATAC-seq, accessible chromatin regions can be examined for known transcription factor recognition sequences, called **DNA motifs**.

Motif analysis helps identify potential transcription factors associated with accessible chromatin in different cell populations.

However, detecting a motif does not prove that a transcription factor is expressed, bound to DNA, or actively regulating a gene.

This chapter covers:

- DNA motifs and transcription factor recognition.
- Position frequency matrices and position weight matrices.
- Motif databases and sequence logos.
- Motif scanning and enrichment analysis.
- Transcription factor motif activity using chromVAR.
- DNA footprinting.
- Tools used for motif analysis.
- Interpretation and limitations of TF binding inference.

---

## 2. Biological Purpose of Motif Analysis

Different cell types have different gene expression programmes.

These differences are partly controlled by transcription factors that activate or repress specific genes.

For example:

- A stem cell population may contain accessible regulatory regions associated with pluripotency factors.
- A differentiated epithelial population may contain accessible regions associated with epithelial identity.
- A developing tissue may show changes in transcription factor-associated accessibility during cell differentiation.

Motif analysis helps answer questions such as:

1. Which transcription factors may recognise accessible chromatin regions?
2. Are particular transcription factor motifs enriched in one cell type?
3. Do different cell populations show different patterns of motif accessibility?
4. Which transcription factor families may be associated with a biological condition?
5. Are changes in chromatin accessibility consistent with changes in regulatory programmes?

### Important distinction

Motif analysis identifies potential regulatory sequence recognition sites.

It does not directly measure transcription factor protein abundance or prove transcription factor binding.

---

## 3. What Is a DNA Motif?

A DNA motif is a short, recurring DNA sequence pattern recognised by a transcription factor or a group of related transcription factors.

A transcription factor recognises particular nucleotide patterns through interactions between its DNA-binding domain and the DNA sequence.

For example, a transcription factor may preferentially recognise a sequence containing:

```text
AGGTCA
```

This is a simplified example of a DNA sequence pattern, not a universal recognition sequence.

Motifs are often variable rather than identical at every position.

For example:

```text
Sequence 1: A G G T C A
Sequence 2: A G A T C A
Sequence 3: A G G T T A
Sequence 4: A G G T C G
```

A transcription factor may recognise all these sequences with different binding preferences.

Therefore, motif analysis uses statistical models rather than searching only for one exact DNA sequence.

---

## 4. Motif Databases

Motif databases contain experimentally derived or computationally curated information about transcription factor DNA-binding preferences.

They provide reference motifs that can be searched against genomic sequences.

### 4.1 JASPAR

JASPAR is a widely used open-access database of transcription factor binding profiles.

It provides:

- Transcription factor motif matrices.
- DNA-binding sequence preferences.
- Motif identifiers.
- Transcription factor names and families.
- Information about the organisms and collections represented.

Website:

https://jaspar.genereg.net/

### 4.2 Why use a motif database?

Without a reference database, a DNA sequence pattern cannot easily be linked to a known transcription factor.

Motif databases allow researchers to compare accessible DNA regions against previously characterised transcription factor recognition patterns.

### 4.3 Database versioning

Motif databases are updated over time.

For reproducibility, record:

- Database name.
- Database release or version.
- Organism.
- Motif collection.
- Genome assembly used for the analysis.
- Software and software version.

Do not assume that motif identifiers or database contents remain unchanged between releases.

---

## 5. Position Frequency Matrices (PFMs)

A position frequency matrix describes how frequently each nucleotide occurs at each position in a collection of aligned DNA sequences.

The four nucleotide bases are:

- A: Adenine
- C: Cytosine
- G: Guanine
- T: Thymine

Example:

```text
Position    A    C    G    T
1          80   10    5    5
2          10   70   10   10
3          10   10   70   10
4          60   10   10   20
5          10   10   10   70
```

Each row represents a position in the motif.

Each value represents the number of times a nucleotide was observed at that position.

### 5.1 Understanding the matrix

At position 1:

- A occurs 80 times.
- C occurs 10 times.
- G occurs 5 times.
- T occurs 5 times.

This indicates a strong preference for adenine at position 1.

At position 3:

- G occurs 70 times.
- The other nucleotides occur less frequently.

Therefore, guanine is preferred at this position.

### 5.2 Normalising a PFM

A PFM can be converted into a position probability matrix by dividing each nucleotide count by the total number of sequences.

For example:

If adenine occurs 80 times among 100 sequences:

```text
P(A) = 80 / 100 = 0.80
```

The resulting probability matrix describes the relative frequency of each nucleotide at each position.

---

## 6. Position Weight Matrices (PWMs)

A position weight matrix represents the relative preference for each nucleotide at each position in a DNA motif.

PWMs are commonly used for computational motif scanning.

They are generally calculated using nucleotide probabilities compared with background nucleotide frequencies.

A simplified log-odds score is:

```text
Score = log2(P(base at position) / P(background base))
```

Where:

- P(base at position) is the probability of a nucleotide at a particular motif position.
- P(background base) is the expected background probability of that nucleotide.

A high score indicates that the nucleotide is more strongly preferred at that position than expected from the background sequence.

### 6.1 Why use a PWM?

A PWM allows researchers to:

- Search DNA sequences for possible transcription factor binding sites.
- Score candidate motif matches.
- Account for variation within a motif.
- Compare candidate sequences against known transcription factor preferences.

### 6.2 PWM limitations

A standard PWM generally assumes that nucleotide preferences at different motif positions are independent.

However, some transcription factors recognise DNA sequences in which neighbouring nucleotide positions influence one another.

A PWM is therefore a useful approximation rather than a complete representation of every DNA-binding mechanism.

---

## 7. Understanding Sequence Logos

A sequence logo is a graphical representation of a DNA motif.

It displays:

- The nucleotide preferred at each position.
- The relative frequency of each nucleotide.
- The information content at each position.

Example concept:

```text
Position 1:  A is strongly preferred
Position 2:  C is moderately preferred
Position 3:  G is strongly preferred
Position 4:  A and T are both observed
```

In a sequence logo:

- Each position contains stacked nucleotide letters.
- Larger letters indicate stronger representation.
- Smaller letters indicate weaker representation.
- The total height of the stack reflects information content.

<ins>Interpretation:</ins>

A position containing one very large nucleotide letter has a strong sequence preference.

A position containing several similarly sized letters is more variable.

Sequence logos help researchers understand why a transcription factor recognises some DNA sequences more strongly than others.

---

## 8. Motif Scanning in Accessible Chromatin Regions

After peak calling, accessible genomic regions are represented by genomic intervals.

These intervals can be converted into DNA sequences using the reference genome.

Motif scanning compares the sequences against known transcription factor motifs.

### 8.1 Required inputs

Typical inputs include:

| Input | Purpose |
|---|---|
| Peak BED file | Defines accessible genomic regions |
| Reference genome | Provides DNA sequences |
| Motif database | Provides transcription factor motifs |
| Genome assembly | Ensures coordinates match the reference |
| Background regions | Used for appropriate enrichment comparisons |

### 8.2 General workflow

```text
Peak calling
     |
     v
Accessible peak regions
     |
     v
Extract DNA sequences
     |
     v
Load transcription factor motifs
     |
     v
Scan sequences for motif matches
     |
     v
Generate motif occurrence results
     |
     v
Perform motif enrichment analysis
     |
     v
Interpret potential regulatory factors
```

### 8.3 Important genome assembly consideration

The peak coordinates and reference genome must match.

For example:

- GRCh38 coordinates must be used with a compatible human reference genome.
- mm10 coordinates must be used with the corresponding mouse reference genome.
- mm39 coordinates must be used with the corresponding mouse reference genome.

Mixing genome assemblies can result in incorrect sequence extraction or failed analyses.

---

## 9. Motif Enrichment Analysis

Motif enrichment analysis identifies motifs that occur more frequently in a selected set of genomic regions than in an appropriate background set.

For example, researchers may compare:

- Peaks from one cell population.
- Peaks from another cell population.
- A selected set of condition-associated peaks.
- A suitable background set of accessible or genomic regions.

### 9.1 Foreground regions

Foreground regions are the peaks being investigated.

Example:

```text
Foreground:
Peaks accessible in trophoblast cells
```

### 9.2 Background regions

Background regions provide a comparison against which motif enrichment is assessed.

A background should be selected carefully.

Using all genomic regions without considering their properties may introduce bias.

Important characteristics include:

- GC content.
- Peak length.
- Genomic composition.
- Accessibility-related selection.
- Technical properties of the peak-calling process.

### 9.3 Example interpretation

Suppose motif enrichment identifies:

| Motif | Enrichment result |
|---|---|
| Motif A | Enriched |
| Motif B | Not enriched |
| Motif C | Enriched |

This indicates that motifs A and C occur more frequently in the foreground peaks relative to the selected background.

It does not prove that the corresponding transcription factors are actively binding those regions.

### 9.4 Statistical interpretation

Motif enrichment methods may use statistical tests to assess whether motif occurrence is higher than expected.

Common reported quantities include:

- Enrichment score.
- P-value.
- Adjusted P-value.
- False discovery rate.
- Number of motif-containing regions.

Multiple testing correction is important because many motifs are tested simultaneously.

A low adjusted P-value supports statistical enrichment under the assumptions of the method.

It does not establish biological activity by itself.

---

## 10. Tools for Motif Analysis

Several tools are commonly used for transcription factor motif analysis in ATAC-seq and scATAC-seq.

### 10.1 HOMER

HOMER is a software suite used for motif discovery and enrichment analysis.

It can:

- Identify known motifs.
- Discover enriched sequence patterns.
- Compare foreground and background regions.
- Generate motif enrichment reports.

Website:

http://homer.ucsd.edu/homer/

### 10.2 Signac

Signac is an R package designed for analysing single-cell chromatin data.

It supports:

- Motif information in chromatin assays.
- Motif scanning and annotation workflows.
- Motif enrichment analysis.
- Integration with Seurat objects.
- Chromatin accessibility visualisation.

Documentation:

https://stuartlab.org/signac/

### 10.3 chromVAR

chromVAR estimates transcription factor motif-associated accessibility patterns across single cells.

It calculates deviation scores that account for expected accessibility and sequence-related biases.

It is particularly useful for comparing motif-associated accessibility across cell populations.

Documentation:

https://greenleaflab.github.io/chromVAR/

### 10.4 TOBIAS

TOBIAS is a computational toolkit for transcription factor footprinting analysis using ATAC-seq data.

It can:

- Correct Tn5 insertion bias.
- Identify potential transcription factor footprints.
- Compare inferred binding patterns.
- Support transcription factor occupancy inference.

Documentation:

https://github.com/loosolab/TOBIAS

### 10.5 Tool comparison

| Tool | Main purpose |
|---|---|
| HOMER | Motif discovery and enrichment |
| Signac | Single-cell chromatin analysis and motif workflows |
| chromVAR | Motif-associated accessibility deviation scores |
| TOBIAS | ATAC-seq footprinting and binding inference |
| JASPAR | Reference transcription factor motif database |

These tools address related but different analytical questions.

They should not be treated as interchangeable.

---

## 11. Motif Analysis Using Signac

Signac can be used to add transcription factor motif information to a chromatin assay within a Seurat object.

The following example illustrates the workflow.

It assumes that:

- A Seurat object containing a chromatin assay already exists.
- Peak coordinates are available.
- The genome assembly is known.
- The required reference genome and motif database are accessible.

### 11.1 Load packages

```r
library(Seurat)
library(Signac)
library(JASPAR2024)
library(TFBSTools)
library(BSgenome.Hsapiens.UCSC.hg38)
library(BSgenome)
```

The example uses a human GRCh38 reference genome.

For mouse data, use the appropriate mouse reference genome package and matching genome assembly.

### 11.2 Obtain transcription factor motifs

```r
pfm <- getMatrixSet(
  JASPAR2024,
  opts = list(
    collection = "CORE",
    tax_group = "vertebrates",
    all_versions = FALSE
  )
)
```

This retrieves transcription factor motif matrices from the selected JASPAR collection.

### 11.3 Add motif information

Assume that the chromatin assay is named `peaks`.

```r
DefaultAssay(seurat_obj) <- "peaks"

seurat_obj <- AddMotifs(
  object = seurat_obj,
  genome = BSgenome.Hsapiens.UCSC.hg38,
  pfm = pfm
)
```

`AddMotifs()` associates motif information with the genomic regions in the chromatin assay.

It does not directly demonstrate that a transcription factor is bound to DNA.

### 11.4 Check motif information

```r
Motifs(seurat_obj[["peaks"]])
```

Inspect the returned motif information and confirm that the expected motif data are available.

### 11.5 Perform motif enrichment

For a differential accessibility result, motif enrichment can be performed on selected differentially accessible regions.

For example:

```r
da_peaks <- FindMarkers(
  object = seurat_obj,
  ident.1 = "CellType_A",
  ident.2 = "CellType_B",
  assay = "peaks",
  test.use = "LR",
  min.pct = 0.05,
  latent.vars = "nCount_peaks"
)
```

This is an illustrative differential accessibility comparison. It requires suitable identities, a correctly configured chromatin assay and an appropriate analysis design.

Select peaks using a justified statistical threshold:

```r
significant_peaks <- rownames(
  da_peaks[
    da_peaks$p_val_adj < 0.05 &
    da_peaks$avg_log2FC > 0,
  ]
)
```

The precise fold-change column can differ between Seurat versions and analysis methods. Check the column names before using this code.

```r
colnames(da_peaks)
```

Run motif enrichment:

```r
enriched_motifs <- FindMotifs(
  object = seurat_obj,
  features = significant_peaks
)
```

Inspect the results:

```r
head(enriched_motifs)
```

The result identifies motifs enriched among the selected peaks relative to the background used by the method.

It does not directly identify experimentally confirmed transcription factor binding.

---

## 12. Transcription Factor Motif Activity Using chromVAR

Motif enrichment identifies motifs overrepresented in a selected set of peaks.

However, researchers often want to compare motif-associated accessibility at the single-cell level.

chromVAR addresses this question.

### 12.1 What is chromVAR?

chromVAR is a computational method that estimates variability in chromatin accessibility associated with transcription factor motifs.

It calculates deviation scores for motif-associated accessibility across cells.

These scores help identify cell populations in which regions containing a particular motif show relatively higher or lower accessibility than expected.

### 12.2 Why is bias correction important?

Different genomic regions may have different accessibility-related characteristics.

For example:

- GC content can influence sequencing and accessibility measurements.
- Some regions may have higher baseline accessibility.
- Sequencing depth varies between cells.

chromVAR uses background peak sets matched for relevant characteristics to help account for such biases.

This improves the interpretation of motif-associated accessibility patterns.

### 12.3 General chromVAR workflow

```text
scATAC-seq fragment data
          |
          v
Peak accessibility matrix
          |
          v
Motif annotation
          |
          v
Match background peaks
          |
          v
Calculate accessibility deviations
          |
          v
Obtain motif deviation scores
          |
          v
Compare cells and cell populations
```

### 12.4 Interpreting deviation scores

A positive deviation score indicates that motif-associated regions are more accessible than expected under the model.

A negative deviation score indicates lower accessibility than expected.

A deviation score is not a direct measurement of transcription factor concentration or DNA-binding occupancy.

### 12.5 Example biological interpretation

Suppose a cell population shows higher chromVAR deviation scores for a particular transcription factor motif.

This suggests that genomic regions containing that motif are relatively more accessible in that population.

If the corresponding transcription factor is also expressed, this provides additional evidence supporting a potential regulatory role.

However, independent validation is still needed.

---

## 13. Conceptual chromVAR Analysis in R

The chromVAR workflow generally uses a chromatin accessibility count matrix and motif annotations.

The following illustrates the major steps using a Signac chromatin assay.

```r
library(Signac)
library(chromVAR)
library(BSgenome.Hsapiens.UCSC.hg38)
library(JASPAR2024)
library(TFBSTools)
```

### 13.1 Prepare the motif database

```r
pfm <- getMatrixSet(
  JASPAR2024,
  opts = list(
    collection = "CORE",
    tax_group = "vertebrates"
  )
)
```

### 13.2 Add motif information

```r
DefaultAssay(seurat_obj) <- "peaks"

seurat_obj <- AddMotifs(
  object = seurat_obj,
  genome = BSgenome.Hsapiens.UCSC.hg38,
  pfm = pfm
)
```

### 13.3 Run chromVAR

```r
seurat_obj <- RunChromVAR(
  object = seurat_obj,
  genome = BSgenome.Hsapiens.UCSC.hg38
)
```

The function calculates motif-associated accessibility deviations and adds the results as a chromatin assay, commonly named `chromvar`.

Check the assay names:

```r
Assays(seurat_obj)
```

### 13.4 Visualise motif-associated accessibility

```r
DefaultAssay(seurat_obj) <- "chromvar"

DimPlot(
  seurat_obj,
  group.by = "cell_type"
)
```

This displays the cells using the existing dimensional reduction coordinates, with the specified cell-type grouping.

To examine a particular motif, identify its motif name or identifier from the chromVAR assay features:

```r
head(rownames(seurat_obj[["chromvar"]]))
```

Then use an available motif identifier:

```r
FeaturePlot(
  seurat_obj,
  features = "MOTIF_ID"
)
```

Replace `MOTIF_ID` with an actual feature name present in the assay.

### Important

The code is a workflow template, not a guarantee that every Seurat or Signac version uses identical function arguments or assay structures.

Check the installed package documentation and inspect your object before running the analysis.

---

## 14. Comparing Motif Activity Across Cell Types

Motif-associated accessibility can be compared across annotated cell populations.

For example:

```text
Cell population A:
Higher accessibility deviation for Motif X

Cell population B:
Lower accessibility deviation for Motif X

Cell population C:
Intermediate accessibility deviation for Motif X
```

This suggests that motif-associated chromatin accessibility differs across the populations.

### 14.1 Biological interpretation

A motif with higher accessibility deviation in a particular cell population may be associated with:

- Cell identity.
- Cell differentiation.
- Developmental transitions.
- Response to environmental signals.
- Condition-specific regulatory changes.

### 14.2 Important statistical considerations

When comparing groups:

- Consider biological replicates.
- Account for sequencing depth and technical variation.
- Avoid treating individual cells as independent biological replicates.
- Consider donor, sample and batch effects.
- Use an appropriate statistical model.
- Apply multiple testing correction.

For studies with multiple biological samples, sample-level or pseudobulk approaches may be more appropriate than relying exclusively on cell-level comparisons.

---

## 15. Transcription Factor Footprinting

Motif analysis identifies DNA sequence patterns that could be recognised by transcription factors.

Footprinting attempts to identify regions where transcription factor binding may protect DNA from transposase insertion.

### 15.1 Principle of footprinting

ATAC-seq uses the Tn5 transposase enzyme to insert sequencing adapters into accessible chromatin.

When a transcription factor is bound to DNA, it may physically protect a small region from Tn5 insertion.

This can produce a local reduction in Tn5 insertion events within a larger accessible region.

The resulting pattern is called a transcription factor footprint.

### 15.2 Conceptual representation

```text
Accessible chromatin region:

Tn5 insertions:  | | | | | | | | | |

Potential TF-bound region:

Tn5 insertions:  | | |   [ TF ]   | | |
```

The protected region may show fewer insertions compared with its surrounding DNA.

### 15.3 Why perform footprinting?

Footprinting can provide additional evidence about potential transcription factor occupancy.

It can help investigate:

- Potential transcription factor binding sites.
- Differences in inferred binding between cell populations.
- Condition-associated regulatory changes.
- Candidate transcription factors for further investigation.

### 15.4 Important limitations

Footprinting is not a direct measurement of protein-DNA binding.

The observed insertion pattern can be influenced by:

- Tn5 sequence preference.
- Sequencing depth.
- Local chromatin accessibility.
- Nucleosome positioning.
- DNA sequence composition.
- Cell population heterogeneity.
- The footprinting algorithm.

Therefore, a footprint should be interpreted as computational evidence of possible occupancy rather than definitive proof.

---

## 16. TOBIAS for Transcription Factor Footprinting

TOBIAS is a software toolkit designed for analysing transcription factor footprints from ATAC-seq data.

Its workflow includes several stages.

### 16.1 Bias correction

The Tn5 enzyme has sequence preferences.

These preferences can produce insertion patterns that resemble footprints even when no transcription factor is bound.

TOBIAS estimates and corrects for this bias.

### 16.2 Footprint scoring

The software identifies patterns consistent with transcription factor protection.

### 16.3 Differential binding analysis

Potential footprint signals can be compared across conditions.

### 16.4 General workflow

```text
ATAC-seq BAM files
        |
        v
Tn5 bias correction
        |
        v
Corrected insertion signal
        |
        v
Footprint scoring
        |
        v
Motif matching
        |
        v
Differential binding analysis
        |
        v
Candidate transcription factor occupancy
```

### 16.5 Example command structure

TOBIAS commands depend on the installed version and the exact input files.

A simplified example of the bias-correction stage is:

```bash
TOBIAS ATACorrect \
  --bam sample.bam \
  --genome reference.fa \
  --peaks peaks.bed \
  --outdir TOBIAS_output
```

The output directory contains corrected accessibility-related signal files and other intermediate outputs.

A footprint-scoring step can then be performed using the corrected signal:

```bash
TOBIAS ScoreBigwig \
  --signal TOBIAS_output/sample_corrected.bw \
  --regions peaks.bed \
  --output TOBIAS_output/sample_footprints.bw
```

The exact options and expected inputs should be checked against the installed TOBIAS version.

Official documentation:

https://github.com/loosolab/TOBIAS

---

## 17. Linking Transcription Factor Motifs to Target Genes

A major objective of regulatory genomics is to understand which genes may be controlled by particular transcription factors.

Motif analysis alone does not establish which gene a motif-containing peak regulates.

Researchers can combine several types of information.

### 17.1 Peak-to-gene annotation

Accessible peaks can be annotated according to their genomic location.

For example:

- Promoter regions.
- Gene bodies.
- Intronic regions.
- Intergenic regions.
- Candidate enhancers.

A nearby gene may be considered a potential target, but proximity does not prove a regulatory relationship.

### 17.2 Gene expression information

RNA-seq or scRNA-seq data can be used to examine whether a candidate transcription factor and its potential target genes are expressed.

### 17.3 Peak-to-gene links

Methods that integrate chromatin accessibility and gene expression can identify candidate relationships between regulatory regions and genes.

For example, a distal accessible region may show an association with the expression of a particular gene.

### 17.4 Integrated evidence

A stronger regulatory hypothesis may be supported by:

1. An accessible chromatin peak.
2. A transcription factor motif within the peak.
3. Motif-associated accessibility in a specific cell population.
4. Expression of the corresponding transcription factor.
5. A plausible link between the peak and a target gene.
6. Supporting experimental evidence.

### Important

The nearest gene is not necessarily the target gene of a regulatory peak.

Enhancers can regulate genes located far away, sometimes skipping nearby genes.

---

## 18. Distinguishing Four Different Analytical Results

These methods answer different questions.

| Analysis | Main question | What it provides |
|---|---|---|
| Motif enrichment | Which motifs are overrepresented in selected peaks? | Enriched DNA sequence motifs |
| chromVAR | Which motifs show variable accessibility across cells? | Motif-associated deviation scores |
| Footprinting | Which motif-containing regions show patterns consistent with TF protection? | Candidate occupancy patterns |
| Experimental validation | Is the transcription factor actually bound or functionally regulating the region? | Direct or functional supporting evidence, depending on the assay |

### Example

Suppose a transcription factor motif is enriched in trophoblast-specific accessible regions.

chromVAR also shows higher deviation scores for that motif in trophoblast cells.

Footprinting identifies a potential protected region at several motif-containing peaks.

Together, these results support a hypothesis that the transcription factor may participate in trophoblast regulatory activity.

However, experimental validation is needed to establish binding and function.

---

## 19. Experimental Validation of Transcription Factor Binding

Computational analysis can identify candidate transcription factors and regulatory regions.

Experimental methods can provide additional evidence.

Examples include:

### 19.1 ChIP-seq

Chromatin immunoprecipitation followed by sequencing.

It identifies genomic regions associated with a selected protein using an antibody-based enrichment approach.

### 19.2 CUT&RUN

An antibody directs a nuclease to a target protein associated with chromatin.

The resulting DNA fragments can be sequenced to identify candidate binding locations.

### 19.3 CUT&Tag

An antibody-linked transposase targets a protein of interest and inserts sequencing adapters near its associated DNA.

### 19.4 Reporter assays

Reporter assays can test whether a candidate regulatory sequence influences gene expression.

For example, a wild-type sequence and a motif-mutated sequence can be compared.

### 19.5 Perturbation experiments

A transcription factor can be knocked down, knocked out or otherwise perturbed.

The effect on target gene expression or cellular behaviour can then be measured.

No single validation method answers every question. The method should match the biological hypothesis.

---

## 20. Practical Exercise: Interpreting Motif Results

Consider the following hypothetical motif enrichment results.

```text
Motif_ID    Cell_Type       Adjusted_P_value
MOTIF_A     Cell_Type_A     0.001
MOTIF_B     Cell_Type_A     0.420
MOTIF_C     Cell_Type_B     0.008
MOTIF_D     Cell_Type_B     0.030
```

### Questions

1. Which motifs are significantly enriched using an adjusted P-value threshold of 0.05?
2. Which motifs are associated with Cell_Type_A?
3. Which motifs are associated with Cell_Type_B?
4. Does motif enrichment prove that the corresponding transcription factors are binding?
5. What additional analysis could help investigate motif-associated accessibility across individual cells?
6. What additional evidence could help support transcription factor occupancy?

### Suggested interpretation

- MOTIF_A is significantly enriched in Cell_Type_A.
- MOTIF_B is not significant at the selected threshold.
- MOTIF_C and MOTIF_D are significantly enriched in Cell_Type_B.
- Enrichment does not prove actual transcription factor binding.
- chromVAR can help investigate motif-associated accessibility across cells.
- Footprinting and experimental assays can provide additional evidence about occupancy.

These values are hypothetical and are provided only for practice.

---

## 21. Practical Exercise: Understanding the Analysis Workflow

Arrange the following steps in the correct order:

```text
A. Identify enriched transcription factor motifs
B. Generate accessible chromatin peaks
C. Extract DNA sequences from peak regions
D. Select a suitable motif database
E. Interpret candidate transcription factors
F. Compare foreground and background regions
```

Suggested order:

```text
B -> C -> D -> F -> A -> E
```

The exact computational implementation may combine or reorder some of these operations, but the conceptual workflow remains similar.

---

## 22. Common Problems and Troubleshooting

### Problem 1: No motifs are significantly enriched

Possible causes:

- Insufficient number of peaks.
- Weak biological differences.
- Poor background selection.
- Inappropriate motif database.
- Incorrect genome assembly.
- Limited statistical power.

Possible solutions:

- Check peak quality.
- Review foreground and background selection.
- Confirm the genome assembly.
- Check motif database compatibility.
- Examine the number and length of input regions.

### Problem 2: Too many motifs are enriched

Possible causes:

- Large or biased peak sets.
- Inappropriate background regions.
- Similar motifs recognised by related transcription factors.
- High GC-content differences.
- Multiple-testing issues.

Possible solutions:

- Improve background matching.
- Examine motif similarity.
- Review adjusted P-values.
- Consider biological relevance and independent evidence.

### Problem 3: Motif results do not match gene expression

Possible causes:

- Motif presence does not prove TF expression.
- TF activity may be regulated post-transcriptionally.
- Related transcription factors may recognise similar motifs.
- Chromatin accessibility and transcription can be regulated at different levels.
- The motif-containing region may regulate a different gene.

Possible solutions:

- Examine TF RNA expression.
- Compare motif-associated accessibility.
- Investigate candidate peak-to-gene links.
- Consider protein-level evidence.

### Problem 4: Footprinting results are unclear

Possible causes:

- Low sequencing depth.
- Tn5 insertion bias.
- Poor peak quality.
- Weak or heterogeneous occupancy.
- Incorrect reference genome.
- Inappropriate footprinting parameters.

Possible solutions:

- Check sequencing quality and depth.
- Apply appropriate Tn5 bias correction.
- Verify genome compatibility.
- Examine the surrounding accessibility signal.
- Avoid interpreting weak footprint patterns as definitive binding.

### Problem 5: Signac motif analysis fails

Possible causes:

- Missing genome package.
- Incorrect peak coordinates.
- Missing motif information.
- Incompatible package versions.
- Incorrect chromatin assay configuration.

Possible solutions:

```r
sessionInfo()
```

Check the assay:

```r
Assays(seurat_obj)
```

Check the genomic ranges:

```r
granges(seurat_obj[["peaks"]])
```

Check motif information:

```r
Motifs(seurat_obj[["peaks"]])
```

Confirm that the reference genome and peak coordinates use the same assembly.

---

## 23. Best Practices

1. Use a suitable and documented transcription factor motif database.
2. Confirm genome assembly compatibility before extracting sequences.
3. Use appropriate foreground and background regions.
4. Consider GC content and other sequence-related biases.
5. Apply multiple testing correction.
6. Distinguish motif enrichment from transcription factor binding.
7. Use chromVAR when investigating motif-associated accessibility across single cells.
8. Interpret footprinting results cautiously.
9. Integrate motif results with gene expression and peak-to-gene information.
10. Consider biological replicates and sample-level variation.
11. Record package versions, motif database versions and analysis parameters.
12. Validate important regulatory hypotheses experimentally.

---

## 24. Reproducibility Checklist

Before reporting motif analysis, record:

```text
[ ] Genome assembly
[ ] Peak-calling method
[ ] Peak file used
[ ] Motif database and version
[ ] Motif scanning or enrichment tool
[ ] Foreground peak selection
[ ] Background peak selection
[ ] Sequence bias considerations
[ ] Statistical test
[ ] Multiple testing correction
[ ] Software versions
[ ] Biological replicate information
[ ] Interpretation limitations
```

For chromVAR, additionally record:

```text
[ ] Accessibility matrix used
[ ] Motif annotation source
[ ] Background peak strategy
[ ] chromVAR version
[ ] Cell metadata and grouping
[ ] Statistical comparison method
```

For footprinting, additionally record:

```text
[ ] ATAC-seq BAM files
[ ] Reference genome
[ ] Tn5 bias correction method
[ ] Peak regions
[ ] Footprinting software and version
[ ] Footprint-scoring parameters
```

---

## 25. Key Takeaways

- DNA motifs are sequence patterns recognised by transcription factors.
- PFMs describe nucleotide frequencies at each motif position.
- PWMs describe nucleotide preferences using position-specific scores.
- JASPAR is a commonly used transcription factor motif database.
- Motif scanning identifies candidate motif occurrences in accessible regions.
- Motif enrichment identifies motifs overrepresented in selected peak sets.
- Signac supports motif analysis within single-cell chromatin workflows.
- chromVAR estimates variability in motif-associated chromatin accessibility across cells.
- Footprinting identifies patterns that may indicate transcription factor protection of DNA.
- TOBIAS supports Tn5 bias correction and footprinting analysis.
- Motif enrichment, chromVAR deviations and footprinting are not direct proof of transcription factor binding.
- Integrating chromatin accessibility, gene expression, regulatory links and experimental validation produces stronger biological evidence.

---

## 26. References and Documentation

1. JASPAR Database: https://jaspar.genereg.net/
2. Signac Documentation: https://stuartlab.org/signac/
3. chromVAR Documentation: https://greenleaflab.github.io/chromVAR/
4. HOMER Documentation: http://homer.ucsd.edu/homer/
5. TOBIAS Repository: https://github.com/loosolab/TOBIAS
6. JASPAR2024 R Package: https://bioconductor.org/packages/JASPAR2024/
7. TFBSTools Documentation: https://bioconductor.org/packages/TFBSTools/
8. BSgenome Documentation: https://bioconductor.org/packages/BSgenome/
9. Schep AN et al. (2017). chromVAR: Inferring transcription-factor-associated accessibility from single-cell epigenomic data. *Nature Methods*.
10. Bentsen M et al. (2020). ATAC-seq footprinting unravels kinetics of transcription factor binding during zygotic genome activation. *Nature Communications*.
