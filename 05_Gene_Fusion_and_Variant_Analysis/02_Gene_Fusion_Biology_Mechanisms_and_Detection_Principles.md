
# 02. Gene Fusion Biology, Mechanisms and Detection Principles

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain how chromosomal rearrangements can produce gene fusions.
- Describe the major mechanisms responsible for fusion formation.
- Understand the relationship between DNA rearrangements and fusion transcripts.
- Distinguish reciprocal and non-reciprocal translocations.
- Explain the importance of fusion breakpoints and reading frames.
- Understand the roles of 5′ and 3′ fusion partners.
- Distinguish split reads, spanning reads and discordant read pairs.
- Explain how sequencing evidence supports a candidate fusion.
- Recognise the limitations of computational fusion detection.

---

## 2. What happens during a gene fusion?

Genes are normally located at specific positions within chromosomes.

A gene fusion can occur when a genomic rearrangement brings regions from two different genes together.

The resulting rearranged DNA may be transcribed into a fusion RNA molecule.

In some cases, the fusion RNA is translated into a fusion protein.

The process can be represented as:

```text
Normal chromosomes
       |
       v
Chromosomal rearrangement
       |
       v
Two gene regions become joined
       |
       v
Fusion gene
       |
       v
Fusion transcript
       |
       v
Possible fusion protein
       |
       v
Altered cellular function
```

Not every gene fusion produces a functional protein.

Some fusion events may produce unstable transcripts, non-coding transcripts or transcripts that are not translated.

The biological consequence depends on the genes involved and the structure of the fusion.

---

## 3. Mechanisms of gene fusion formation

Gene fusions can arise through different types of genomic rearrangements.

### 3.1 Chromosomal translocation

A translocation occurs when a chromosome segment moves to another chromosome or a different location.

A translocation involving two chromosomes can bring regions from two different genes together.

Example:

```text
Before translocation:

Chromosome 1:  [ Gene A -------- ]
Chromosome 2:  [ Gene B -------- ]


After translocation:

Chromosome 1:  [ Gene A | Gene B ]
Chromosome 2:  [ Gene B | Gene A ]
```

The resulting arrangement may generate a fusion gene.

Some translocations are reciprocal, meaning that segments are exchanged between chromosomes.

However, not every translocation produces a functional fusion.

### 3.2 Chromosomal inversion

An inversion occurs when a chromosome segment breaks, rotates by approximately 180 degrees and is reinserted.

This can change the orientation and arrangement of genes.

If the rearrangement brings two gene regions together in a suitable orientation, a fusion may form.

```text
Before inversion:

A --- B --- C --- D --- E


After inversion:

A --- D --- C --- B --- E
```

The diagram is simplified. The actual outcome depends on the positions of the breakpoints and gene orientations.

### 3.3 Chromosomal deletion

A deletion occurs when a chromosome segment is lost.

If a deletion removes the region between two genes, the remaining DNA segments may become directly adjacent.

Example:

```text
Before deletion:

Gene A --- Intervening region --- Gene B


After deletion:

Gene A --- Gene B
```

The newly adjacent gene regions may form a fusion gene if the orientation and breakpoints are compatible.

### 3.4 Insertion and complex rearrangements

A chromosome segment may be inserted into another genomic location.

Complex rearrangements can involve multiple chromosomes or several breakpoints.

These events may create complicated fusion structures that are difficult to resolve using short sequencing reads.

---

## 4. Gene fusion versus read-through transcription

Not every fusion transcript necessarily results from a chromosomal rearrangement.

Read-through transcription is another mechanism that can produce transcripts containing sequences from neighbouring genes.

This can happen when transcription continues beyond the normal termination region of one gene and includes sequence from an adjacent gene.

### Comparison

| Feature | Rearrangement-associated fusion | Read-through transcript |
|---|---|---|
| Main mechanism | Genomic structural alteration | Transcription across neighbouring genes |
| DNA rearrangement | Usually present | Not required |
| Fusion-like RNA | Possible | Possible |
| Interpretation | May indicate a structural genomic event | May reflect transcriptional activity |

This distinction is important because RNA-seq can identify fusion-like transcripts without necessarily proving that a DNA-level rearrangement occurred.

Additional evidence may be needed to establish the underlying mechanism.

---

## 5. Reciprocal and non-reciprocal gene fusions

### 5.1 Reciprocal translocation

A reciprocal translocation involves the exchange of chromosome segments between two chromosomes.

Depending on the breakpoints and gene orientation, it may generate two derivative chromosomes.

Both rearranged chromosomes can potentially contain fusion genes.

However, both reciprocal products are not necessarily expressed or detected.

### 5.2 Non-reciprocal rearrangement

A non-reciprocal rearrangement involves a chromosome change that does not produce a corresponding reciprocal exchange.

It may generate one detectable fusion product.

### Important point

The presence of a reciprocal chromosomal rearrangement does not guarantee that both fusion transcripts will be expressed.

Expression depends on promoter activity, gene orientation, transcript structure and other regulatory factors.

---

## 6. Structure of a fusion gene

A fusion gene contains regions originating from two different genes.

For example:

```text
Gene A:

Exon 1 --- Exon 2 --- Exon 3


Gene B:

Exon 1 --- Exon 2 --- Exon 3


Possible fusion:

Gene A Exon 1 --- Gene A Exon 2 --- Gene B Exon 2 --- Gene B Exon 3
```

The exact fusion structure depends on the genomic breakpoints and the RNA processing that follows.

### 6.1 Fusion breakpoint

A breakpoint is the position at which the original genomic arrangement is disrupted.

For a fusion involving Gene A and Gene B, the breakpoint defines where the sequence from one gene ends and the sequence from the other begins.

Breakpoints are important because they help determine:

- Which portions of the genes are retained.
- Which exons are included.
- Whether the transcript is structurally plausible.
- Whether the coding sequence remains intact.

### 6.2 Fusion partners

The two genes involved in a fusion are called fusion partners.

A fusion may be written as:

```text
GENE_A--GENE_B
```

The order of the partners is meaningful in many fusion reports.

It commonly reflects the 5′ and 3′ orientation of the fusion transcript, although naming conventions should be checked for the particular tool or database.

---

## 7. The importance of 5′ and 3′ fusion partners

Genes have a direction of transcription.

The 5′ end is associated with the beginning of a transcript, while the 3′ end is associated with its end.

A fusion transcript may contain:

- The 5′ portion of Gene A.
- The 3′ portion of Gene B.

Example:

```text
Normal Gene A:

5′ ---------------------- 3′


Normal Gene B:

5′ ---------------------- 3′


Fusion transcript:

5′ [Gene A portion] | [Gene B portion] 3′
```

The retained regions can influence the biological function of the fusion.

For example:

- The 5′ partner may contribute a promoter or oligomerisation domain.
- The 3′ partner may contribute a kinase or other functional domain.
- The fusion may alter normal protein regulation.

These are possible mechanisms, not universal rules for every fusion.

---

## 8. In-frame and out-of-frame fusions

One important feature of a protein-coding fusion is whether the resulting coding sequence remains in frame.

### 8.1 In-frame fusion

An in-frame fusion preserves the reading frame across the fusion junction.

This means the joined coding sequence can potentially be translated into a continuous protein.

```text
Gene A coding sequence
          |
          v
      Fusion junction
          |
          v
Gene B coding sequence
          |
          v
Continuous reading frame
          |
          v
Possible fusion protein
```

An in-frame fusion may preserve functional protein domains from both partners.

### 8.2 Out-of-frame fusion

An out-of-frame fusion disrupts the reading frame.

This can introduce premature stop codons or produce an abnormal protein sequence.

The resulting transcript may also be degraded through mechanisms such as nonsense-mediated decay.

### Important considerations

An in-frame prediction does not automatically mean that a functional fusion protein is produced.

Protein expression and function require additional biological evidence.

Similarly, an out-of-frame fusion should not automatically be dismissed without considering transcript structure and possible alternative mechanisms.

---

## 9. Biological consequences of gene fusions

Gene fusions can affect cellular function in several ways.

### 9.1 Abnormal activation of signalling pathways

A fusion may produce a protein with altered activity.

For example, a fusion involving a kinase domain may result in abnormal signalling activity.

This can affect pathways involved in:

- Cell proliferation.
- Cell survival.
- Differentiation.
- Cell migration.
- Cell-cycle regulation.

### 9.2 Altered gene regulation

A fusion may place a gene under the control of a different promoter or regulatory region.

This can change the expression level or expression pattern of the affected gene.

### 9.3 Loss of normal protein regulation

A fusion may remove regions responsible for controlling protein activity.

This can result in abnormal protein localisation, stability or signalling.

### 9.4 Formation of abnormal protein domains

A fusion protein may combine functional regions that are normally present in separate proteins.

The resulting protein may have a new or altered biological activity.

---

## 10. Examples of biologically important gene fusions

Some gene fusions are well-established in human disease research.

| Fusion | Associated disease context | Biological relevance |
|---|---|---|
| BCR::ABL1 | Chronic myeloid leukaemia | Constitutively active tyrosine kinase signalling |
| PML::RARA | Acute promyelocytic leukaemia | Disrupted myeloid differentiation |
| EWSR1::FLI1 | Ewing sarcoma | Altered transcriptional regulation |
| TMPRSS2::ERG | Prostate cancer | Altered ERG expression regulation |
| KIF5B::RET | Some lung cancers | Abnormal RET kinase signalling |

These examples illustrate how different fusion events can contribute to disease through different molecular mechanisms.

A fusion should always be interpreted in the context of the disease, sample type and supporting evidence.

---

## 11. How sequencing reads reveal gene fusions

After sequencing, the raw reads are examined for evidence that sequences from two different genomic regions are connected.

Two important concepts are:

1. Split reads.
2. Discordant paired-end reads.

A third useful term is spanning fragments.

### 11.1 Split reads

A split read is a single sequencing read that contains sequence from both fusion partners.

Part of the read aligns to Gene A, while the remaining part aligns to Gene B.

Example:

```text
One sequencing read:

Read 1:
[ Gene A sequence | Gene B sequence ]


Alignment:

Gene A region:  [--------]
Gene B region:           [--------]


Interpretation:

The read crosses the fusion junction.
```

Split reads provide direct evidence of the fusion junction at the read level.

They can help identify the precise transcript junction.

### 11.2 Discordant paired-end reads

In paired-end sequencing, two reads originate from opposite ends of the same sequenced fragment.

Normally, their alignment positions and orientations are expected to follow a particular pattern.

A discordant pair has an alignment relationship that differs from the expected pattern.

Example:

```text
Paired-end fragment:

Read 1 -------------------- Read 2
   |                           |
   v                           v
Gene A                      Gene B
```

If the two reads map to different genes, this may support a fusion candidate.

However, discordant pairs can also result from other structural events, mapping errors or repetitive regions.

### 11.3 Spanning fragments

A spanning fragment is a paired-end fragment whose reads support the connection between two fusion partners.

The paired reads may map to different sides of the fusion junction even when neither individual read crosses the junction.

Spanning-fragment evidence is therefore different from a split read.

### Comparison

| Evidence type | Description | What it supports |
|---|---|---|
| Split read | One read aligns across the fusion junction | Direct junction evidence |
| Discordant pair | Paired reads have an unexpected alignment relationship | Possible connection between two regions |
| Spanning fragment | A paired-end fragment supports the fusion across its two reads | Evidence connecting fusion partners |

The terminology and exact counting methods can differ between software tools.

---

## 12. Why paired-end sequencing is useful

Paired-end sequencing generates two reads from opposite ends of a DNA or cDNA fragment.

This provides additional information compared with single-end sequencing.

Advantages include:

- Better support for identifying unexpected alignment patterns.
- Improved mapping information in some repetitive regions.
- Evidence from fragments spanning fusion junctions.
- Additional information about the relative positions of mapped reads.

However, paired-end sequencing does not guarantee that every fusion will be detected.

Detection still depends on read length, sequencing depth, transcript abundance, library preparation and the location of the fusion breakpoint.

---

## 13. RNA-seq versus WES evidence for fusion detection

Gene fusions can be investigated using both RNA-seq and DNA sequencing data, but the evidence is different.

### RNA-seq

RNA-seq detects fusion transcripts.

It can provide evidence that:

- The fusion is transcribed.
- The fusion junction is present in RNA.
- The transcript may be expressed in the sample.

RNA-seq is therefore particularly useful for identifying expressed gene fusions.

### WES

WES examines genomic DNA from captured exonic regions.

It may identify supporting reads when the rearrangement involves regions covered by the exome capture design.

However, WES may miss fusion breakpoints located in introns or other regions not adequately captured.

It is not a comprehensive structural-variant detection method.

### Comparison

| Feature | RNA-seq | WES |
|---|---|---|
| Material analysed | RNA-derived library | Genomic DNA |
| Detects expressed fusion transcripts | Yes | No, not directly |
| Can provide fusion junction evidence | Yes | Possible through genomic read evidence |
| Breakpoint coverage | Depends on transcript expression and read coverage | Depends on exome capture coverage |
| Main limitation | Unexpressed fusions may be missed | Breakpoints outside captured regions may be missed |

For a suspected fusion, RNA and DNA evidence can complement one another.

---

## 14. Factors affecting fusion detection

Not every fusion event is detected by sequencing.

Several factors influence detection sensitivity.

### 14.1 Sequencing depth

Higher sequencing depth can increase the number of reads supporting a fusion.

Lowly expressed fusion transcripts may be missed when sequencing depth is insufficient.

### 14.2 Read length

Longer reads may provide more sequence information across a fusion junction.

Short reads can be difficult to map uniquely in repetitive or highly similar genomic regions.

### 14.3 Fusion transcript expression

RNA-seq detects transcripts present in the sample.

A genomic fusion that is not expressed may not generate detectable RNA-seq evidence.

### 14.4 RNA quality

Degraded RNA can reduce the quality and complexity of the sequencing library.

This can affect fusion detection.

### 14.5 Mapping ambiguity

Some genes contain repetitive or highly similar regions.

Reads from these regions may map to multiple locations, making fusion identification difficult.

### 14.6 Library preparation

Different library preparation methods can influence transcript representation and detection sensitivity.

### 14.7 Reference genome and annotation

Incorrect or incompatible reference resources can affect alignment and fusion prediction.

The reference genome, transcript annotation and software versions should be documented.

---

## 15. Why fusion predictions require validation

A computational tool produces candidate fusion events based on sequencing evidence.

A predicted fusion is not automatically a confirmed biological event.

Potential false-positive predictions can arise from:

- Mapping errors.
- Repetitive sequences.
- Read-through transcription.
- Low-complexity regions.
- Sequencing artefacts.
- Contamination.
- Incorrect transcript annotations.

### Evidence to examine

Before interpreting a candidate fusion, investigate:

1. Number of supporting split reads.
2. Number of supporting spanning fragments.
3. Fusion breakpoint coordinates.
4. Exon structure of both partners.
5. Mapping quality.
6. Whether the fusion is in frame, if relevant.
7. Whether the event has been previously reported.
8. Whether it is biologically plausible in the sample context.

### Experimental validation

Depending on the research question, possible validation approaches include:

- RT-PCR across the fusion junction.
- Sanger sequencing of the amplified junction.
- Fluorescence in situ hybridisation (FISH).
- DNA-level structural-variant analysis.
- Additional RNA or protein-based assays.

The appropriate validation method depends on the type of fusion and the biological question.

---

## 16. Practical exercise: Understanding fusion evidence

Consider the following hypothetical observations:

```text
Candidate fusion: GENE_A--GENE_B

Split reads: 12
Spanning fragments: 8
Fusion junction: Exon 4 of GENE_A to Exon 2 of GENE_B
```

These observations suggest that sequencing reads support a possible fusion between the two genes.

However, the counts alone do not prove that the fusion is biologically functional.

### Questions

1. What is a split read?
2. What is a spanning fragment?
3. Why might a discordant paired-end read support a fusion?
4. Why does a fusion transcript not always prove a DNA rearrangement?
5. What information can be obtained from the fusion breakpoint?
6. Why should mapping quality be examined?
7. What additional experiment could validate the fusion junction?
8. Why might a fusion detected in RNA-seq be absent from WES results?

---

## 17. Chapter summary

Gene fusions can arise through chromosomal rearrangements or, in some cases, transcriptional mechanisms such as read-through transcription.

Important concepts:

- Translocations, inversions and deletions can generate fusion genes.
- Fusion partners contribute different regions to a fusion transcript.
- Breakpoints determine which gene regions are joined.
- In-frame fusions may produce continuous protein-coding sequences.
- Split reads directly support a fusion junction.
- Discordant paired-end reads can support a connection between different genomic regions.
- Spanning fragments provide additional evidence across a fusion.
- RNA-seq identifies expressed fusion transcripts.
- WES can provide evidence of some genomic rearrangements but has capture-related limitations.
- Computational fusion predictions require careful interpretation and, where appropriate, experimental validation.

The next chapter will introduce the practical computational approaches used to detect gene fusions from sequencing data.

---

## 18. Further reading and documentation

- [STAR-Fusion GitHub repository](https://github.com/STAR-Fusion/STAR-Fusion)
- [STAR-Fusion documentation](https://github.com/STAR-Fusion/STAR-Fusion/wiki)
- [Arriba GitHub repository](https://github.com/suhrig/arriba)
- [FusionCatcher GitHub repository](https://github.com/ndaniel/fusioncatcher)
- [Ensembl Genome Browser](https://www.ensembl.org/)
- [NCBI Gene database](https://www.ncbi.nlm.nih.gov/gene/)
- [Integrative Genomics Viewer (IGV)](https://igv.org/)

---

## 19. Completion checklist

- [ ] Explain how chromosomal rearrangements produce gene fusions.
- [ ] Describe translocations, inversions and deletions.
- [ ] Distinguish rearrangement-associated fusions from read-through transcripts.
- [ ] Understand reciprocal and non-reciprocal rearrangements.
- [ ] Identify 5′ and 3′ fusion partners.
- [ ] Explain the importance of fusion breakpoints.
- [ ] Distinguish in-frame and out-of-frame fusions.
- [ ] Describe biological consequences of gene fusions.
- [ ] Explain split reads and discordant paired-end reads.
- [ ] Understand spanning-fragment evidence.
- [ ] Compare RNA-seq and WES fusion evidence.
- [ ] Identify factors affecting fusion detection.
- [ ] Explain why computational fusion predictions require validation.
