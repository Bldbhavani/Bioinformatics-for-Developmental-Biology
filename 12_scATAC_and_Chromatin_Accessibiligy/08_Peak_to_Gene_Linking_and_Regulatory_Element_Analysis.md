
# Chapter 08: Peak-to-Gene Linking and Regulatory Element Analysis

## 1. Introduction

In previous chapters, we learned how to:

- Generate and process scATAC-seq data.
- Perform quality control.
- Identify accessible chromatin regions.
- Call peaks.
- Analyse transcription factor motifs.
- Identify differentially accessible regions.

The next step is to investigate which genes may be regulated by these accessible genomic regions.

This is called **peak-to-gene linking**.

A peak represents a genomic region with evidence of chromatin accessibility. Some peaks overlap promoters, while others occur in distal regulatory regions such as enhancers.

An accessible region may influence the expression of a gene located nearby or considerably farther away.

Peak-to-gene linking attempts to identify candidate relationships between accessible chromatin regions and gene expression.

This chapter covers:

- Regulatory elements and their functions.
- Promoters, enhancers and other regulatory regions.
- Why the nearest gene is not always the target.
- Peak-to-gene linking principles.
- Correlation-based linking.
- Signac `LinkPeaks()`.
- Visualising peak-to-gene relationships.
- Integrating accessibility with gene expression.
- Limitations and experimental validation.

---

## 2. What Are Regulatory Elements?

Regulatory elements are DNA regions that influence gene expression.

They contain binding sites for transcription factors and other regulatory proteins.

Important regulatory elements include:

1. Promoters.
2. Enhancers.
3. Silencers.
4. Insulators.
5. Other transcription factor-associated regulatory regions.

These elements help control when, where and how strongly genes are expressed.

### 2.1 Promoters

A promoter is a regulatory DNA region generally located near the transcription start site (TSS) of a gene.

It helps recruit transcriptional machinery and supports the initiation of transcription.

Promoters commonly contain:

- Transcription factor binding sites.
- RNA polymerase-associated recruitment sites.
- Core promoter elements.
- Other regulatory sequence motifs.

Promoter accessibility is often associated with transcriptional activity, although an accessible promoter does not guarantee active transcription.

### 2.2 Enhancers

Enhancers are regulatory DNA elements that can increase the transcription of target genes.

They can be located:

- Upstream of a gene.
- Downstream of a gene.
- Within introns.
- In intergenic regions.
- At considerable distances from the gene they regulate.

Enhancers can interact with promoters through three-dimensional chromatin organisation.

An enhancer may therefore regulate a gene that is not the nearest gene in the linear genome sequence.

### 2.3 Silencers

Silencers are regulatory regions that can reduce gene transcription.

They may recruit transcriptional repressors or other regulatory proteins.

### 2.4 Insulators

Insulators can influence interactions between regulatory elements and promoters.

Some insulator-associated proteins, such as CTCF, contribute to chromatin organisation and help establish boundaries between regulatory domains.

---

## 3. Understanding Promoter and Enhancer Regulation

Promoters and enhancers have different roles.

| Feature | Promoter | Enhancer |
|---|---|---|
| Main function | Supports transcription initiation | Increases gene transcription |
| Typical location | Near the TSS | Can be near or far from the gene |
| Orientation | Usually associated with gene orientation | Often functions independently of orientation |
| Chromatin accessibility | Frequently accessible at active promoters | Frequently accessible at active enhancers |
| Gene association | Usually associated with a specific transcription unit | May regulate one or more genes |

### Important distinction

These are general characteristics rather than absolute rules.

Promoters can also have enhancer-like functions, and regulatory regions can have context-dependent activities.

---

## 4. Why Peak-to-Gene Linking Is Necessary

After peak calling, a researcher may identify thousands of accessible genomic regions.

However, identifying an accessible peak does not reveal which gene it regulates.

Consider the following example:

```text
Chromosome region:

Gene A        Peak 1             Gene B
  |-------------|------------------|
```

Peak 1 may be located closer to Gene A.

However, it could potentially regulate Gene B through a long-range enhancer-promoter interaction.

Therefore, simply assigning each peak to its nearest gene can produce incorrect regulatory associations.

Peak-to-gene linking uses additional information to identify candidate relationships.

### Main questions

1. Which genes may be associated with a particular accessible peak?
2. Does accessibility at a regulatory region correlate with gene expression?
3. Are distal peaks associated with changes in gene expression?
4. Which regulatory regions may contribute to cell-type-specific gene expression?
5. Which candidate regulatory relationships should be investigated experimentally?

---

## 5. Principles of Peak-to-Gene Linking

Peak-to-gene linking can use several types of evidence.

### 5.1 Genomic proximity

A peak located near a gene's transcription start site may be a candidate regulatory region.

For example:

```text
Peak 1 -> Gene A
```

Proximity is useful for generating initial candidate relationships.

However, distance alone is insufficient to establish regulation.

### 5.2 Accessibility and expression correlation

If accessibility at a peak increases when expression of a gene increases, the two measurements may be positively correlated.

Example:

| Cell | Peak accessibility | Gene expression |
|---|---:|---:|
| Cell 1 | 2 | 3 |
| Cell 2 | 4 | 5 |
| Cell 3 | 6 | 7 |
| Cell 4 | 8 | 9 |

The two measurements increase together.

This suggests a positive association.

A negative correlation is also possible.

For example, higher accessibility at a regulatory region may be associated with lower expression of a gene under some biological conditions.

### 5.3 Genomic distance

Methods may restrict candidate peak-to-gene relationships to a defined genomic window.

This reduces the number of potential relationships that must be tested.

However, a strict distance threshold can miss long-range regulatory interactions.

### 5.4 Regulatory annotations

Additional information can improve interpretation.

Examples include:

- Promoter annotations.
- Enhancer annotations.
- Histone modification profiles.
- Transcription factor motifs.
- Chromatin interaction data.
- Gene expression measurements.

Combining these evidence types can produce stronger regulatory hypotheses.

---

## 6. Peak-to-Gene Linking Using Signac

Signac provides a function called:

```r
LinkPeaks()
```

It identifies potential relationships between chromatin accessibility peaks and gene expression.

The method examines the relationship between accessibility at a peak and expression of nearby genes across cells.

It also considers relevant background characteristics, including GC content and peak accessibility, when assessing the association.

### 6.1 Requirements

Before using `LinkPeaks()`, the Seurat object should contain:

- A chromatin accessibility assay.
- A gene expression assay.
- Appropriate cell-level metadata.
- Compatible genomic coordinates.
- Gene annotations.

The chromatin assay is commonly named `peaks`.

The gene expression assay is commonly named `RNA`.

### 6.2 Load packages

```r
library(Seurat)
library(Signac)
library(GenomeInfoDb)
```

### 6.3 Check the assays

Assume the combined object is named:

```r
seurat_obj
```

Inspect its assays:

```r
Assays(seurat_obj)
```

Expected assays may include:

```text
RNA
peaks
```

The actual assay names depend on how the object was created.

### 6.4 Set the chromatin assay

```r
DefaultAssay(seurat_obj) <- "peaks"
```

### 6.5 Inspect metadata

```r
head(seurat_obj@meta.data)
```

Check that the cells have appropriate annotations.

For example:

```r
table(seurat_obj$cell_type)
```

### 6.6 Run LinkPeaks()

```r
links <- LinkPeaks(
  object = seurat_obj,
  peak.assay = "peaks",
  expression.assay = "RNA",
  distance = 500000
)
```

Here:

- `object` is the Seurat object containing both assays.
- `peak.assay` identifies the chromatin accessibility assay.
- `expression.assay` identifies the gene expression assay.
- `distance` defines the maximum genomic distance considered for candidate peak-to-gene links, in base pairs.

The example uses a 500 kb window.

This is an analysis parameter, not a universal biological boundary.

### 6.7 What does the function produce?

The function adds peak-to-gene link information to the chromatin assay.

These links represent candidate associations between genomic regions and genes.

They are not experimentally confirmed enhancer-promoter interactions.

---

## 7. Understanding Peak-to-Gene Linking Results

After running `LinkPeaks()`, inspect the returned link information.

```r
Links(seurat_obj[["peaks"]])
```

The link information contains genomic relationships between peaks and genes, together with statistical information.

Depending on the Signac version, metadata may include:

- Peak identifier.
- Linked gene.
- Correlation score.
- P-value.
- Adjusted P-value.
- Other annotation information.

Inspect the returned object:

```r
peak_gene_links <- Links(seurat_obj[["peaks"]])

head(mcols(peak_gene_links))
```

Check the available columns:

```r
colnames(mcols(peak_gene_links))
```

### 7.1 Positive correlation

A positive correlation indicates that cells with greater accessibility at a peak tend to show higher expression of the associated gene.

Possible interpretation:

- The region may participate in transcriptional activation.
- The region may be an active enhancer.
- The region may be associated with an active promoter.

This is an association, not proof of causality.

### 7.2 Negative correlation

A negative correlation indicates that cells with greater accessibility at a peak tend to show lower expression of the associated gene.

Possible explanations include:

- Repressive regulatory mechanisms.
- Indirect regulatory relationships.
- Cell-state differences.
- Confounding biological variation.

Negative correlations should not automatically be interpreted as direct repression.

### 7.3 Statistical significance

A statistically supported correlation provides evidence that the observed association is unlikely under the method's statistical null model.

However, statistical significance does not establish that the peak directly controls the gene.

---

## 8. Visualising Peak-to-Gene Links

Signac provides a function called:

```r
CoveragePlot()
```

It can display chromatin accessibility and gene expression information around a selected genomic region.

Example:

```r
CoveragePlot(
  object = seurat_obj,
  region = "GENE_NAME",
  features = "GENE_NAME",
  expression.assay = "RNA",
  group.by = "cell_type"
)
```

Replace `GENE_NAME` with a gene available in the reference annotation.

This can help compare:

- Chromatin accessibility.
- Gene expression.
- Genomic position.
- Cell-type-specific patterns.

### 8.1 Plotting peak-to-gene links

Signac also provides:

```r
LinkPlot()
```

Example:

```r
LinkPlot(
  object = seurat_obj,
  region = "GENE_NAME",
  links = "peaks"
)
```

The plot displays candidate peak-to-gene relationships within the selected genomic region.

Check the installed Signac documentation for the supported plotting arguments in your version.

### 8.2 Interpreting the plot

A link connecting a distal peak to a gene indicates a candidate association identified by the analysis.

The link should be interpreted alongside:

- Peak accessibility.
- Gene expression.
- Genomic location.
- Motif information.
- Cell-type identity.
- Independent regulatory evidence.

---

## 9. Identifying Candidate Enhancers

Not every accessible peak is an enhancer.

An accessible region may be:

- A promoter.
- An enhancer.
- An insulator-associated region.
- Another regulatory element.
- An accessible region without a known regulatory function.

Candidate enhancer identification requires additional evidence.

### 9.1 Common enhancer-associated features

Researchers may examine:

- Accessibility in ATAC-seq data.
- H3K27ac enrichment.
- H3K4me1 enrichment.
- Transcription factor binding.
- Enhancer-associated RNA.
- Chromatin interaction with promoters.

H3K27ac and H3K4me1 are commonly used histone marks when characterising enhancer-associated chromatin.

Their presence provides supporting evidence but does not independently prove enhancer function.

### 9.2 Enhancer identification workflow

```text
Accessible chromatin peaks
          |
          v
Remove or annotate promoter-overlapping peaks
          |
          v
Identify candidate distal regulatory regions
          |
          v
Examine enhancer-associated histone marks
          |
          v
Analyse transcription factor motifs
          |
          v
Link candidate regions to genes
          |
          v
Prioritise potential enhancers
          |
          v
Experimental validation
```

### Important

A distal accessible peak should be called a candidate enhancer unless functional evidence supports its enhancer activity.

---

## 10. Promoter Annotation Using Signac

Promoter regions can be identified using gene annotations and transcription start site coordinates.

Signac provides:

```r
ClosestFeature()
```

This function identifies the nearest annotated feature for genomic regions.

Example:

```r
peak_annotations <- ClosestFeature(
  object = seurat_obj,
  regions = granges(seurat_obj[["peaks"]])
)
```

Inspect the output:

```r
head(peak_annotations)
```

The result can help identify:

- Nearby genes.
- Feature names.
- Genomic locations.
- Distances to annotated features.

### 10.1 Understanding the output

A peak may overlap a promoter or lie within a gene body.

Alternatively, it may be located in an intergenic region.

The nearest feature is useful for annotation, but it should not be assumed to be the functional target gene.

---

## 11. Integrating Peak-to-Gene Links With Motif Analysis

Peak-to-gene linking can be combined with motif analysis to investigate potential transcriptional regulation.

For example:

```text
Accessible peak
      |
      v
Contains a transcription factor motif
      |
      v
Shows accessibility-expression correlation
      |
      v
Linked to a candidate target gene
      |
      v
Supports a regulatory hypothesis
```

Suppose:

1. A distal peak is accessible in a particular cell population.
2. The peak contains a motif recognised by transcription factor X.
3. chromVAR shows higher motif-associated accessibility in that cell population.
4. The peak is correlated with expression of Gene A.
5. Transcription factor X is also expressed in the same population.

Together, these observations suggest a potential regulatory relationship involving transcription factor X and Gene A.

However, the evidence remains computational and associative.

Additional experiments are needed to demonstrate direct binding and regulatory function.

---

## 12. Integrating Chromatin Accessibility With Gene Expression

scATAC-seq and scRNA-seq provide complementary information.

| scATAC-seq | scRNA-seq |
|---|---|
| Measures chromatin accessibility | Measures RNA expression |
| Identifies accessible regulatory regions | Identifies expressed genes |
| Helps identify potential promoters and enhancers | Helps identify transcriptional output |
| Can reveal potential regulatory changes | Can reveal gene-expression changes |

When both measurements are available, researchers can investigate whether accessibility changes are associated with gene-expression changes.

### 12.1 Multiome data

Single-cell multiome experiments can measure gene expression and chromatin accessibility in the same cell.

This provides a more direct way to examine relationships between accessibility and expression at the single-cell level.

However, the measurements still represent associations and do not establish regulatory causality.

### 12.2 Separate scRNA-seq and scATAC-seq datasets

When the assays come from separate experiments, integration requires additional care.

Potential problems include:

- Different cell populations.
- Different sample compositions.
- Different sequencing technologies.
- Different biological conditions.
- Batch effects.
- Differences in cell annotation.

Cell-type labels or integration methods can help establish comparable populations, but they do not make separate measurements equivalent to paired measurements from the same cell.

---

## 13. Chromatin Interaction Data and Long-Range Regulation

Some regulatory regions influence genes located far away along the chromosome.

Three-dimensional chromatin organisation allows distant DNA regions to interact physically.

Methods used to study chromatin interactions include:

- Hi-C.
- Capture Hi-C.
- promoter capture Hi-C.
- HiChIP.
- Micro-C.

These methods can provide evidence of physical chromatin interactions.

### 13.1 Why is this important?

A peak may be hundreds of kilobases away from a gene but still interact with its promoter.

Therefore, combining accessibility data with chromatin interaction data can improve the identification of candidate enhancer-target relationships.

### 13.2 Important distinction

A physical chromatin interaction does not automatically demonstrate that the interaction changes gene expression.

It provides additional structural evidence that should be integrated with functional data.

---

## 14. Alternative Approaches to Peak-to-Gene Linking

Several approaches can be used to associate regulatory regions with genes.

| Method | Main principle | Main use |
|---|---|---|
| Nearest-gene annotation | Genomic distance | Initial candidate assignment |
| Correlation-based linking | Accessibility-expression association | Candidate regulatory relationships |
| Signac LinkPeaks | Correlation with background adjustment | Single-cell peak-to-gene linking |
| Chromatin interaction assays | Physical interaction | Long-range regulatory relationships |
| Enhancer databases | Previously annotated regulatory evidence | Candidate enhancer-gene relationships |

No single method is sufficient for every biological question.

Combining independent evidence is generally more informative.

---

## 15. Interpreting a Hypothetical Regulatory Example

Consider a hypothetical developmental cell population.

The analysis identifies the following:

```text
Peak P1:
Accessible in Cell Type A

Motif:
Transcription Factor X motif detected

chromVAR:
Higher motif deviation in Cell Type A

Peak-to-gene link:
P1 associated with Gene A expression

RNA expression:
Gene A expressed in Cell Type A
```

### Interpretation

These findings support a hypothesis that Peak P1 may be a regulatory region associated with Gene A in Cell Type A.

Transcription Factor X may participate in the regulatory programme because its motif is present and motif-associated accessibility is higher in the same cell population.

However, several questions remain:

1. Is Transcription Factor X actually bound to Peak P1?
2. Does Peak P1 function as an enhancer?
3. Does Peak P1 directly regulate Gene A?
4. Does changing Peak P1 alter Gene A expression?
5. Are there other genes regulated by Peak P1?

These questions require additional evidence.

---

## 16. Experimental Validation of Peak-to-Gene Relationships

Computational methods identify candidate regulatory relationships.

Experimental validation is necessary to establish function.

### 16.1 CRISPR interference (CRISPRi)

CRISPRi uses a catalytically inactive Cas9 protein, often fused to a transcriptional repressor, to reduce regulatory activity at a selected DNA region.

Researchers can target a candidate enhancer and measure the effect on gene expression.

### 16.2 CRISPR deletion

A candidate regulatory region can be deleted using genome-editing methods.

The effect on the candidate target gene can then be examined.

### 16.3 Reporter assays

A candidate regulatory sequence can be placed near a reporter gene.

Researchers can compare reporter activity between:

- Wild-type sequences.
- Mutated sequences.
- Different experimental conditions.

### 16.4 ChIP-seq, CUT&RUN and CUT&Tag

These methods can provide evidence of transcription factor or histone-mark association with a genomic region.

### 16.5 Chromosome conformation assays

Methods such as Hi-C and Capture Hi-C can investigate physical interactions between candidate regulatory regions and promoters.

The most appropriate validation method depends on the biological hypothesis.

---

## 17. Common Problems and Troubleshooting

### Problem 1: LinkPeaks() does not identify links

Possible causes:

- Missing RNA assay.
- Missing chromatin assay.
- Incompatible genomic coordinates.
- Incorrect gene annotation.
- Insufficient variation in accessibility.
- Insufficient variation in gene expression.
- Too few suitable cells.

Check the assays:

```r
Assays(seurat_obj)
```

Check the chromatin ranges:

```r
granges(seurat_obj[["peaks"]])
```

Check expression features:

```r
head(rownames(seurat_obj[["RNA"]]))
```

Confirm that the RNA and chromatin assays use compatible genome annotations.

### Problem 2: Too many candidate peak-to-gene links

Possible causes:

- Large genomic search window.
- Many accessible peaks.
- Broad expression variation.
- Similar cell populations.
- Correlations driven by cell identity.

Possible solutions:

- Review the distance parameter.
- Examine statistical significance.
- Compare results within biologically meaningful populations.
- Consider potential confounding.
- Use independent regulatory evidence.

### Problem 3: Peak-to-gene links disagree with nearest-gene annotation

This is not necessarily an error.

Possible explanations:

- The peak regulates a distal gene.
- The nearest gene is not the functional target.
- Multiple genes may be associated with a regulatory region.
- Correlation patterns may reflect indirect relationships.

Inspect the genomic region and available regulatory evidence before deciding which relationship is more plausible.

### Problem 4: Accessibility and gene expression do not correlate

Possible causes:

- Regulatory changes occur before transcriptional changes.
- The peak affects another gene.
- Additional transcription factors are required.
- Expression is controlled by multiple regulatory elements.
- Technical variation affects the measurements.

A lack of correlation does not prove that a peak has no regulatory function.

### Problem 5: Results differ between cell types

Possible explanations:

- Cell-type-specific regulatory programmes.
- Differences in cell composition.
- Different levels of sequencing depth.
- Sample-specific variation.
- Different biological states.

Examine cell-type composition, sample metadata and technical quality before drawing biological conclusions.

---

## 18. Best Practices

1. Use compatible chromatin and gene expression assays.
2. Confirm genome assembly compatibility.
3. Use gene annotations appropriate for the organism and genome assembly.
4. Distinguish promoters from distal regulatory regions.
5. Do not assign peaks to genes using distance alone.
6. Interpret correlation-based links as associations.
7. Consider cell identity and sample variation when interpreting correlations.
8. Integrate motif information with peak-to-gene links.
9. Use histone marks and chromatin interaction data where available.
10. Avoid calling every accessible distal peak an enhancer.
11. Validate important regulatory relationships experimentally.
12. Record genomic windows and linking parameters.
13. Report the limitations of computational peak-to-gene inference.

---

## 19. Practical Exercise: Interpreting Peak-to-Gene Links

Consider the following hypothetical results:

| Peak | Candidate gene | Correlation | Adjusted P-value |
|---|---|---:|---:|
| Peak 1 | Gene A | 0.75 | 0.001 |
| Peak 2 | Gene B | -0.62 | 0.004 |
| Peak 3 | Gene C | 0.10 | 0.600 |

### Questions

1. Which peak-gene associations are statistically significant at an adjusted P-value threshold of 0.05?
2. Which association is positively correlated?
3. Which association is negatively correlated?
4. Does a positive correlation prove that the peak activates the gene?
5. Why might a peak be linked to a gene that is not its nearest gene?
6. What experiment could help test whether Peak 1 regulates Gene A?

### Suggested interpretation

- Peak 1–Gene A and Peak 2–Gene B are statistically significant under the selected threshold.
- Peak 1 shows a positive association.
- Peak 2 shows a negative association.
- Correlation does not establish causality.
- Long-range regulatory interactions can connect distal peaks to genes.
- CRISPRi targeting Peak 1 could help investigate its functional relationship with Gene A.

All values are hypothetical and are intended for practice only.

---

## 20. Reproducibility Checklist

Before reporting peak-to-gene linking, record:

```text
[ ] Genome assembly
[ ] Gene annotation source and version
[ ] Chromatin accessibility assay
[ ] Gene expression assay
[ ] Peak set used
[ ] Number of cells included
[ ] Cell population definitions
[ ] Sample metadata
[ ] Peak-to-gene linking method
[ ] Genomic distance threshold
[ ] Correlation method
[ ] Statistical significance threshold
[ ] Multiple-testing correction
[ ] Software and package versions
[ ] Independent supporting evidence
[ ] Experimental validation status
```

For enhancer interpretation, additionally record:

```text
[ ] Peak genomic location
[ ] Promoter overlap status
[ ] Candidate enhancer evidence
[ ] Histone modification evidence
[ ] Transcription factor motif information
[ ] Chromatin interaction evidence
[ ] Candidate target gene
```

---

## 21. Key Takeaways

- Regulatory elements influence gene expression.
- Promoters are generally located near transcription start sites.
- Enhancers can act at considerable distances from target genes.
- The nearest gene is not always the regulated gene.
- Peak-to-gene linking identifies candidate relationships between accessible regions and genes.
- Signac provides `LinkPeaks()` for correlation-based peak-to-gene analysis.
- `CoveragePlot()` and `LinkPlot()` help visualise accessibility and candidate regulatory links.
- Motif analysis can provide information about potential transcription factor recognition sites.
- Gene expression provides complementary evidence about transcriptional activity.
- Chromatin interaction assays can support the investigation of long-range regulation.
- Computational associations do not establish regulatory causality.
- Functional validation is important for confirming enhancer and target-gene relationships.

---

## 22. References and Documentation

1. Signac Documentation: https://stuartlab.org/signac/
2. Signac LinkPeaks Documentation: https://stuartlab.org/signac/reference/linkpeaks
3. Signac CoveragePlot Documentation: https://stuartlab.org/signac/reference/coverageplot
4. Seurat Documentation: https://satijalab.org/seurat/
5. ENCODE Project: https://www.encodeproject.org/
6. JASPAR Database: https://jaspar.genereg.net/
7. chromVAR Documentation: https://greenleaflab.github.io/chromVAR/
8. Fulco CP et al. (2019). Activity-by-contact model of enhancer-promoter regulation from thousands of CRISPR perturbations. *Nature Genetics*.
9. Nasser J et al. (2021). Genome-wide enhancer maps link risk variants to disease genes. *Nature*.
10. Schep AN et al. (2017). chromVAR: Inferring transcription-factor-associated accessibility from single-cell epigenomic data. *Nature Methods*.
