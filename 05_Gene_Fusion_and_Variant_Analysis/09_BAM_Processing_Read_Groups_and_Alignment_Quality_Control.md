
# 09. BAM Processing, Read Groups and Alignment Quality Control

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the difference between SAM and BAM formats.
- Explain why SAM files are converted into BAM files.
- Install and check SAMtools.
- Convert SAM files into BAM files.
- Sort BAM files by genomic coordinates.
- Index sorted BAM files.
- Understand the importance of read group metadata.
- Inspect read group information.
- Understand duplicate reads and duplicate marking.
- Examine alignment statistics using SAMtools.
- Understand mapping quality and properly mapped reads.
- Generate basic alignment quality-control summaries.
- Prepare BAM files for downstream variant calling.

---

## 2. Introduction to BAM processing

In the previous chapter, we used BWA-MEM to align sequencing reads against a reference genome.

BWA-MEM generated SAM files containing alignment information.

However, SAM files are text-based and can become very large.

For downstream genomic analysis, SAM files are commonly converted into BAM files.

BAM is a compressed binary representation of SAM.

BAM files are more efficient to store and process.

### Why is BAM processing necessary?

BAM processing prepares alignment data for downstream tools.

It includes:

1. Converting SAM to BAM.
2. Sorting BAM files.
3. Indexing sorted BAM files.
4. Checking read group metadata.
5. Assessing alignment quality.
6. Marking duplicate reads when required.

### Overall workflow

```text
BWA-MEM alignment
       |
       v
     SAM file
       |
       v
SAM to BAM conversion
       |
       v
    BAM file
       |
       v
Coordinate sorting
       |
       v
 Sorted BAM file
       |
       v
 BAM indexing
       |
       v
Alignment quality control
       |
       v
Duplicate marking
       |
       v
Prepared BAM file
       |
       v
Variant calling
```

---

## 3. Understanding SAM and BAM formats

### 3.1 SAM format

SAM stands for Sequence Alignment/Map.

It is a text-based format used to store sequencing alignment information.

Example:

```text
READ_001  99  chr1  1000  60  100M  =  1200  300  ATGCGT...  IIIIII...
```

SAM files are human-readable and can be inspected using text-processing commands.

However, they can occupy substantial storage space.

### 3.2 BAM format

BAM stands for Binary Alignment/Map.

It stores the same fundamental alignment information as SAM, but in compressed binary form.

BAM files are:

- Smaller than their corresponding SAM files.
- More efficient for storage.
- Suitable for genomic analysis tools.
- Suitable for indexing and regional access.

### 3.3 SAM vs BAM

| Feature | SAM | BAM |
|---|---|---|
| Format | Text | Binary |
| Human-readable | Yes | No, not directly |
| Storage | Usually larger | Usually smaller |
| Compression | Not inherently compressed | Compressed representation |
| Indexing | Not normally indexed for random access | Can be indexed after sorting |
| Common use | Inspecting alignment records | Downstream analysis |

### 3.4 CRAM format

CRAM is another compressed alignment format.

It can provide more efficient storage than BAM by using reference-based compression.

CRAM workflows require the appropriate reference sequence.

For this handbook, we will use BAM files.

---

## 4. Introduction to SAMtools

SAMtools is a widely used command-line toolkit for working with SAM, BAM and CRAM files.

It supports several alignment-processing operations.

### Main SAMtools functions

| Command | Purpose |
|---|---|
| `samtools view` | Convert, filter and inspect alignment files |
| `samtools sort` | Sort alignment records |
| `samtools index` | Index sorted BAM or CRAM files |
| `samtools flagstat` | Summarise alignment flags |
| `samtools stats` | Generate detailed alignment statistics |
| `samtools idxstats` | Summarise mapped and unmapped reads by reference |
| `samtools depth` | Calculate sequencing depth |
| `samtools quickcheck` | Perform a quick file integrity check |
| `samtools markdup` | Mark duplicate reads |

### Check installation

```bash
which samtools
```

Check the version:

```bash
samtools --version
```

If SAMtools is not installed, one possible installation method on Ubuntu is:

```bash
sudo apt update
sudo apt install samtools -y
```

Check again:

```bash
samtools --version
```

For reproducible analysis, record the installed version.

---

## 5. Convert SAM to BAM

BWA-MEM generated a SAM file in the previous chapter.

Example:

```text
alignment/sample_A.sam
```

We will convert it into BAM format.

### Basic conversion command

```bash
samtools view \
    -b \
    -o alignment/sample_A.bam \
    alignment/sample_A.sam
```

### Explanation

| Parameter | Purpose |
|---|---|
| `samtools view` | Reads and processes alignment files |
| `-b` | Writes BAM format |
| `-o` | Specifies the output filename |
| Final argument | Input SAM file |

The output is:

```text
alignment/sample_A.bam
```

### Alternative: convert and filter unmapped reads

The `-F` option can exclude records with specified SAM flags.

For example:

```bash
samtools view \
    -b \
    -F 4 \
    -o alignment/sample_A_mapped.bam \
    alignment/sample_A.sam
```

Here, `-F 4` excludes records carrying the unmapped flag.

**Important:** Do not automatically remove unmapped reads from every analysis. Whether they should be retained depends on the downstream workflow.

For the standard processing workflow, retain the complete alignment file unless a filtering step is specifically required.

### Check the output

```bash
ls -lh alignment/
```

You should see the original SAM and the new BAM file.

---

## 6. Sort BAM files

After conversion, BAM files should generally be sorted by genomic coordinate for indexing and many downstream operations.

### What is BAM sorting?

Sorting arranges alignment records according to their reference sequence and genomic position.

Example:

```text
Unsorted BAM:

chr2    position 500
chr1    position 900
chr1    position 100
chr2    position 200
```

After coordinate sorting:

```text
chr1    position 100
chr1    position 900
chr2    position 200
chr2    position 500
```

The exact order of reference sequences follows the reference sequence dictionary.

### Why is sorting important?

Coordinate-sorted BAM files are required for common indexing and genomic region-access operations.

They are also expected by many downstream processing tools.

### Sort the BAM file

```bash
samtools sort \
    -o alignment/sample_A_sorted.bam \
    alignment/sample_A.bam
```

### Explanation

| Parameter | Purpose |
|---|---|
| `samtools sort` | Sorts alignment records |
| `-o` | Specifies the output BAM file |
| First file | Sorted output |
| Second file | Input BAM |

### Use multiple threads

```bash
samtools sort \
    -@ 4 \
    -o alignment/sample_A_sorted.bam \
    alignment/sample_A.bam
```

Here:

```text
-@ 4
```

requests additional threads for processing.

The available resources should be considered before selecting the thread count.

### Check the sorted BAM

```bash
ls -lh alignment/sample_A_sorted.bam
```

---

## 7. Index the sorted BAM file

After sorting, create an index for the BAM file.

### What is BAM indexing?

A BAM index allows tools to access specific genomic regions without reading the entire file sequentially.

For example, a researcher may want to inspect reads aligned to:

```text
chr1:100000-200000
```

The BAM index helps retrieve the relevant region efficiently.

### Create the index

```bash
samtools index alignment/sample_A_sorted.bam
```

This generally creates:

```text
sample_A_sorted.bam.bai
```

### Check the index

```bash
ls -lh alignment/
```

You should see both:

```text
sample_A_sorted.bam
sample_A_sorted.bam.bai
```

### Alternative index filename

You can specify the output index filename:

```bash
samtools index \
    alignment/sample_A_sorted.bam \
    alignment/sample_A_sorted.bai
```

### Important

Create the index after sorting the BAM file.

If the BAM file is modified after indexing, the index may no longer correspond to the file and should be regenerated.

---

## 8. Check BAM file integrity

SAMtools provides a command to perform a quick integrity check.

```bash
samtools quickcheck alignment/sample_A_sorted.bam
```

A successful check normally produces no output.

If an error appears, investigate whether the BAM file is truncated or otherwise invalid.

### Check BAM header

```bash
samtools view -H alignment/sample_A_sorted.bam
```

This displays the header information.

Common header records include:

| Header | Purpose |
|---|---|
| `@HD` | Header information |
| `@SQ` | Reference sequence dictionary |
| `@RG` | Read group information |
| `@PG` | Program information |

### Check a few alignment records

```bash
samtools view alignment/sample_A_sorted.bam | head
```

SAMtools converts the binary BAM records into SAM text for display.

---

## 9. Understanding read groups

Read groups identify the origin of sequencing reads.

They provide important metadata about the sample, sequencing library and sequencing platform.

Read groups are represented by `@RG` header records.

### Common read group fields

| Tag | Description |
|---|---|
| `ID` | Unique read group identifier |
| `SM` | Sample identifier |
| `LB` | Library identifier |
| `PL` | Sequencing platform |
| `PU` | Platform unit |

### Example

```text
@RG ID:sample_A SM:sample_A LB:library_A PL:ILLUMINA PU:run1
```

### Why are read groups important?

Read groups help downstream tools understand which sample and library produced each sequencing read.

They are especially important when:

- Multiple samples are analysed.
- Multiple sequencing libraries belong to one sample.
- Data from different sequencing runs are combined.
- Duplicate marking is performed.
- Variant-calling tools use sample metadata.

### Inspect read groups

Run:

```bash
samtools view -H alignment/sample_A_sorted.bam | grep "^@RG"
```

If read groups were added during BWA-MEM alignment, the corresponding header should contain an `@RG` record.

---

## 10. Add or replace read groups using Picard or GATK

If read groups were not added during alignment, they may need to be added using an appropriate tool.

One option is Picard's `AddOrReplaceReadGroups`.

Picard is a toolkit for processing high-throughput sequencing data.

The same functionality is also available through GATK installations that include Picard tools.

### Example command using GATK

```bash
gatk AddOrReplaceReadGroups \
    -I alignment/sample_A_sorted.bam \
    -O alignment/sample_A_rg.bam \
    -RGID sample_A \
    -RGLB library_A \
    -RGPL ILLUMINA \
    -RGPU run1 \
    -RGSM sample_A
```

### Explanation

| Parameter | Purpose |
|---|---|
| `-I` | Input BAM |
| `-O` | Output BAM |
| `-RGID` | Read group identifier |
| `-RGLB` | Library identifier |
| `-RGPL` | Sequencing platform |
| `-RGPU` | Platform unit |
| `-RGSM` | Sample identifier |

### Important considerations

- Use the correct sample identifier.
- Use the correct library information.
- Use the actual sequencing platform.
- Assign unique read group IDs where appropriate.
- Do not overwrite original alignment files.
- Ensure the read group metadata accurately represent the experiment.

The command above creates a new BAM file.

### Sort and index the resulting BAM

After adding or replacing read groups, ensure that the BAM is coordinate-sorted and indexed.

```bash
samtools sort \
    -o alignment/sample_A_rg_sorted.bam \
    alignment/sample_A_rg.bam
```

Then:

```bash
samtools index alignment/sample_A_rg_sorted.bam
```

Inspect the header:

```bash
samtools view -H alignment/sample_A_rg_sorted.bam | grep "^@RG"
```

**Important:** If read groups were already added correctly during BWA-MEM alignment, do not run this step unnecessarily. Replacing read groups can overwrite existing metadata.

---

## 11. Understanding duplicate reads

Duplicate reads are sequencing reads that represent the same original DNA fragment or have identical alignment coordinates.

Duplicates can arise during library preparation and amplification.

### Why do duplicates occur?

Common causes include:

- PCR amplification.
- Limited library complexity.
- High sequencing depth.
- Targeted enrichment.
- Optical duplication during sequencing.

### Why are duplicates important in WES?

WES targets selected genomic regions.

Some regions may receive substantially more sequencing coverage than others.

PCR amplification can cause certain DNA fragments to be represented multiple times.

This may affect the apparent amount of independent sequencing evidence supporting a variant.

Duplicate marking helps downstream tools identify potentially duplicated fragments.

### Duplicate reads are not always errors

In targeted sequencing, high duplication levels can occur because of enrichment and uneven coverage.

Therefore, duplication should be interpreted in the context of the experiment.

---

## 12. Mark duplicate reads

SAMtools provides the `markdup` command to mark duplicate reads.

Before using it, the alignment file must be coordinate-sorted and processed to identify template coordinates.

A common SAMtools workflow is:

1. Name-collate or name-sort the BAM.
2. Fix mate information.
3. Coordinate-sort the resulting BAM.
4. Mark duplicates.

### Step 1: Name-collate the BAM file

```bash
samtools collate \
    -o alignment/sample_A_namecollated.bam \
    alignment/sample_A_sorted.bam
```

Name collation groups records from the same template together.

### Step 2: Fix mate information

```bash
samtools fixmate \
    -m \
    alignment/sample_A_namecollated.bam \
    alignment/sample_A_fixmate.bam
```

The `-m` option adds mate-score tags used by `markdup`.

### Step 3: Coordinate-sort the BAM file

```bash
samtools sort \
    -o alignment/sample_A_fixmate_sorted.bam \
    alignment/sample_A_fixmate.bam
```

### Step 4: Mark duplicates

```bash
samtools markdup \
    alignment/sample_A_fixmate_sorted.bam \
    alignment/sample_A_markdup.bam
```

### Step 5: Index the duplicate-marked BAM

```bash
samtools index alignment/sample_A_markdup.bam
```

### Important distinction

`samtools markdup` marks duplicates by default; it does not remove them.

Marked duplicate records carry the duplicate flag.

To remove duplicates, an additional option is required:

```bash
samtools markdup \
    -r \
    alignment/sample_A_fixmate_sorted.bam \
    alignment/sample_A_deduplicated.bam
```

Here, `-r` removes duplicate records instead of simply marking them.

Do not remove duplicates automatically.

Follow the requirements of the downstream variant-calling workflow.

For many GATK workflows, duplicate marking is performed while retaining the duplicate reads with the duplicate flag.

### Alternative: Picard MarkDuplicates

Picard also provides a duplicate-marking tool.

Example:

```bash
gatk MarkDuplicates \
    -I alignment/sample_A_rg_sorted.bam \
    -O alignment/sample_A_markdup.bam \
    -M alignment/sample_A_duplicate_metrics.txt
```

This creates:

- A duplicate-marked BAM file.
- A duplicate metrics file.

Use one appropriate duplicate-marking workflow rather than applying multiple duplicate-marking methods unnecessarily.

---

## 13. Assess alignment quality using SAMtools

After BAM processing, alignment quality should be examined.

SAMtools provides several commands for summarising alignment information.

The most commonly used commands include:

- `flagstat`
- `stats`
- `idxstats`
- `depth`
- `quickcheck`

These commands provide complementary information.

---

## 14. Use samtools flagstat

`samtools flagstat` produces a summary based on SAM alignment flags.

Run:

```bash
samtools flagstat alignment/sample_A_markdup.bam
```

Example categories include:

- Total reads.
- Secondary alignments.
- Supplementary alignments.
- Duplicate reads.
- Mapped reads.
- Properly paired reads.
- Reads with themselves and their mates mapped.

### Important terms

**Mapped reads:** Reads that have an alignment to the reference.

**Unmapped reads:** Reads that could not be aligned.

**Properly paired reads:** Read pairs that satisfy the aligner's pairing criteria.

**Duplicate reads:** Reads marked as duplicates.

### Understanding the results

A higher mapped-read percentage generally indicates that more reads have aligned to the reference.

However, mapping percentage alone does not establish that an experiment has good coverage or reliable variant-calling performance.

---

## 15. Use samtools stats

`samtools stats` generates a more detailed alignment summary.

Run:

```bash
samtools stats alignment/sample_A_markdup.bam \
    > logs/sample_A_alignment_stats.txt
```

Inspect the report:

```bash
less logs/sample_A_alignment_stats.txt
```

The report may include:

- Raw and filtered read counts.
- Mapping statistics.
- Read length distribution.
- Insert-size information.
- Mismatch statistics.
- Error-rate estimates.
- Coverage-related summaries.

The exact available statistics depend on the file and SAMtools version.

### Why is this useful?

Detailed alignment statistics help identify unexpected differences between samples.

For example:

- One sample may have substantially fewer mapped reads.
- One sample may have a different insert-size distribution.
- One sample may show unusual mismatch levels.

These observations should be investigated rather than interpreted in isolation.

---

## 16. Use samtools idxstats

`samtools idxstats` reports alignment statistics for each reference sequence.

Run:

```bash
samtools idxstats alignment/sample_A_markdup.bam
```

It reports:

- Reference sequence name.
- Reference sequence length.
- Number of mapped reads.
- Number of unmapped reads associated with the reference.

This helps examine how reads are distributed across chromosomes or reference sequences.

**Note:** The BAM file should be indexed before using this command.

---

## 17. Examine sequencing depth using samtools depth

Sequencing depth describes how many reads cover a particular genomic position.

For example:

```text
Position 1000: 25 reads
Position 1001: 30 reads
Position 1002: 18 reads
```

These values represent the depth at individual genomic positions.

### Generate depth information

```bash
samtools depth alignment/sample_A_markdup.bam \
    > logs/sample_A_depth.txt
```

Inspect the output:

```bash
head logs/sample_A_depth.txt
```

The output generally contains:

| Column | Description |
|---|---|
| 1 | Reference sequence |
| 2 | Genomic position |
| 3 | Depth |

### Calculate average depth across reported positions

The following command calculates the mean of the depth values in the third column:

```bash
awk '{sum += $3; n++} END {if (n > 0) print sum/n}' \
    logs/sample_A_depth.txt
```

This is the mean depth across positions reported by the command.

By default, `samtools depth` may omit zero-depth positions. Therefore, this value should not automatically be interpreted as the average depth across the entire genome or all targeted exome bases.

For WES, target-region coverage should be assessed using the appropriate capture target intervals.

---

## 18. Understanding mapping quality

Mapping quality, or MAPQ, represents the aligner's confidence in the placement of a read.

A high MAPQ generally indicates that the read has a more confident placement.

A low MAPQ can occur when:

- A read maps to multiple genomic locations.
- A sequence belongs to a repetitive region.
- The alignment is ambiguous.
- The read contains insufficient information for confident placement.

### Why is MAPQ important?

Variant callers use alignment evidence to evaluate genomic variation.

Poorly mapped reads can introduce uncertainty.

However, filtering thresholds should be selected according to the analysis pipeline rather than chosen arbitrarily.

---

## 19. Inspect alignment regions using SAMtools

SAMtools can retrieve alignments from a particular genomic region when the BAM file is indexed.

Example:

```bash
samtools view \
    alignment/sample_A_markdup.bam \
    chr1:100000-200000
```

This retrieves alignments overlapping the specified region.

The reference sequence name must match the BAM header.

For example, if the reference uses chromosome identifiers without the `chr` prefix, use the corresponding identifier.

### Save regional alignment output

```bash
samtools view \
    alignment/sample_A_markdup.bam \
    chr1:100000-200000 \
    > logs/sample_A_region.sam
```

This can be useful when investigating a genomic region of interest.

---

## 20. Final BAM processing workflow

A typical processing sequence is:

```text
sample_A.sam
      |
      v
SAM to BAM conversion
      |
      v
sample_A.bam
      |
      v
Coordinate sorting
      |
      v
sample_A_sorted.bam
      |
      v
Read group verification
      |
      v
Duplicate marking preparation
      |
      v
Duplicate marking
      |
      v
sample_A_markdup.bam
      |
      v
BAM indexing
      |
      v
Alignment quality control
      |
      v
Prepared BAM file
```

The exact order of operations may vary depending on the pipeline.

For example, read groups can be added during alignment or in a separate processing step.

Duplicate marking should be performed using a method appropriate for the selected downstream workflow.

---

## 21. Recommended directory structure

After completing this chapter, the alignment directory may contain:

```text
WES_Analysis/
|
|-- alignment/
|   |
|   |-- sample_A.sam
|   |-- sample_A.bam
|   |-- sample_A_sorted.bam
|   |-- sample_A_sorted.bam.bai
|   |-- sample_A_markdup.bam
|   |-- sample_A_markdup.bam.bai
|
|-- logs/
    |
    |-- sample_A_bwa.log
    |-- sample_A_alignment_stats.txt
    |-- sample_A_depth.txt
```

You do not need to retain every intermediate file indefinitely.

However, preserve the raw inputs and the important final outputs.

Document any intermediate files that are removed to save storage space.

---

## 22. Troubleshooting

| Problem | Possible cause | What to check |
|---|---|---|
| SAMtools command not found | SAMtools not installed | Check `which samtools` |
| BAM conversion fails | Invalid SAM file | Inspect BWA output and file integrity |
| Sorting fails | Insufficient memory or disk space | Check `free -h` and `df -h` |
| BAM indexing fails | BAM is not coordinate-sorted | Sort the BAM file |
| Index is missing | Index command was not run | Run `samtools index` |
| Read groups are missing | They were not added during alignment | Inspect the BAM header |
| Duplicate marking fails | Incorrect preparation of BAM file | Check sorting and mate information |
| `idxstats` fails | BAM index missing or invalid | Recreate the index |
| Regional query fails | Incorrect chromosome name | Inspect the BAM header |
| High duplication | PCR amplification or library complexity | Review library preparation and metrics |
| Low mapping percentage | Reference mismatch or poor read quality | Check reference assembly and alignment logs |

### Useful commands

Check SAMtools version:

```bash
samtools --version
```

Check available disk space:

```bash
df -h
```

Check available memory:

```bash
free -h
```

Check BAM integrity:

```bash
samtools quickcheck alignment/sample_A_sorted.bam
```

Check BAM index:

```bash
ls alignment/*.bai
```

Check read groups:

```bash
samtools view -H alignment/sample_A_sorted.bam | grep "^@RG"
```

---

## 23. Chapter summary

BAM processing prepares aligned sequencing reads for downstream genomic analysis.

Key points:

- SAM is a text-based alignment format.
- BAM is its compressed binary representation.
- SAMtools is used to process SAM, BAM and CRAM files.
- SAM files are converted to BAM format.
- BAM files are coordinate-sorted.
- Sorted BAM files are indexed for efficient regional access.
- Read groups identify samples, libraries and sequencing platforms.
- Duplicate marking identifies potentially duplicated sequencing fragments.
- Duplicate reads should not automatically be removed.
- `samtools flagstat` summarises alignment flags.
- `samtools stats` provides detailed alignment statistics.
- `samtools idxstats` summarises mapped and unmapped reads by reference sequence.
- `samtools depth` calculates read depth at genomic positions.
- Mapping quality helps assess confidence in read placement.
- BAM files must be prepared consistently for downstream variant calling.

The next chapter will introduce variant calling using GATK, including germline and somatic variant analysis.

---

## 24. Further reading and official documentation

- [SAMtools documentation](https://www.htslib.org/doc/samtools.html)
- [SAM/BAM format specifications](https://samtools.github.io/hts-specs/)
- [Picard documentation](https://broadinstitute.github.io/picard/)
- [GATK documentation](https://gatk.broadinstitute.org/)
- [BWA documentation](https://github.com/lh3/bwa)

---

## 25. Completion checklist

- [ ] Understand SAM and BAM formats.
- [ ] Understand the purpose of SAMtools.
- [ ] Check SAMtools installation.
- [ ] Convert SAM to BAM.
- [ ] Sort BAM files by genomic coordinates.
- [ ] Index sorted BAM files.
- [ ] Check BAM file integrity.
- [ ] Inspect BAM headers.
- [ ] Understand read group metadata.
- [ ] Verify read groups.
- [ ] Understand duplicate reads.
- [ ] Understand duplicate marking.
- [ ] Perform duplicate marking using an appropriate workflow.
- [ ] Run `samtools flagstat`.
- [ ] Run `samtools stats`.
- [ ] Run `samtools idxstats`.
- [ ] Calculate sequencing depth.
- [ ] Understand mapping quality.
- [ ] Retrieve alignments from a genomic region.
- [ ] Preserve alignment logs and important outputs.
- [ ] Prepare BAM files for variant calling.
