
# 05. Reference-Based and Automated Cell Type Annotation

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain reference-based cell-type annotation.
- Understand how automated annotation tools work.
- Distinguish marker-based annotation from reference-based annotation.
- Understand reference mapping and label transfer.
- Identify commonly used annotation tools.
- Perform basic annotation using SingleR.
- Understand CellTypist and its prediction workflow.
- Understand reference mapping in Seurat.
- Interpret prediction scores and uncertainty.
- Recognise limitations of automated annotation.
- Combine automated predictions with biological validation.

---

## 2. Introduction

Manual cell-type annotation uses known marker genes and biological knowledge to assign identities to cell clusters.

However, manual annotation can become challenging when:

- The dataset contains many clusters.
- Cell populations are closely related.
- Marker genes are not well characterised.
- The tissue contains specialised cell populations.
- The dataset contains rare or previously uncharacterised cells.

Reference-based and automated annotation methods help address these challenges.

These methods compare the gene-expression profiles of cells in a query dataset with previously annotated reference data.

The reference dataset contains cells with known or previously assigned identities.

The computational method uses similarities in gene-expression patterns to predict the identities of cells in the query dataset.

### Basic concept

```text
Reference dataset
(known cell identities)
          |
          v
Reference gene-expression profiles
          |
          |
          v
     Comparison
          ^
          |
Query single-cell dataset
(unknown cell identities)
          |
          v
Predicted cell-type labels
          |
          v
Biological validation
```

---

## 3. What is a reference dataset?

A reference dataset is a previously generated dataset containing gene-expression information and cell-type annotations.

It may come from:

- A published single-cell RNA-seq study.
- A public cell atlas.
- A tissue-specific reference project.
- A well-characterised experimental dataset.
- A curated cell-type database.

### Example

A reference dataset may contain:

| Cell barcode | EPCAM | COL1A1 | PECAM1 | Reference label |
|---|---:|---:|---:|---|
| Cell 1 | High | Low | Low | Epithelial |
| Cell 2 | Low | High | Low | Fibroblast |
| Cell 3 | Low | Low | High | Endothelial |

A new dataset may contain cells with unknown identities.

The annotation method compares their expression profiles with those in the reference.

### Query dataset

The dataset that requires annotation is called the query dataset.

### Reference dataset

The dataset containing previously assigned identities is called the reference dataset.

### Important terminology

| Term | Meaning |
|---|---|
| Reference | Dataset with known or curated cell labels |
| Query | Dataset requiring annotation |
| Label transfer | Assigning reference labels to query cells |
| Reference mapping | Mapping query cells into a reference framework |
| Prediction score | Numerical support for a predicted label |
| Annotation uncertainty | Lack of clear evidence for one identity |

---

## 4. How automated annotation works

Different annotation tools use different algorithms.

However, many methods follow a general workflow.

### Step 1: Prepare the query dataset

The query dataset should contain suitable gene-expression measurements and cell identifiers.

### Step 2: Prepare the reference dataset

The reference should contain:

- Gene-expression information.
- Cell identities.
- Gene identifiers compatible with the query.
- Appropriate tissue and biological context.

### Step 3: Match genes

The tool identifies genes shared between the reference and query datasets.

### Step 4: Compare expression profiles

The algorithm compares gene-expression patterns.

Depending on the tool, it may use:

- Correlation.
- Nearest-neighbour approaches.
- Classification models.
- Reference projection.
- Statistical similarity.
- Learned gene-expression signatures.

### Step 5: Predict cell identities

The method assigns a candidate cell label to each query cell.

### Step 6: Evaluate prediction confidence

Some methods provide scores, probabilities or uncertainty estimates.

### Step 7: Validate predictions

Researchers examine marker genes, biological context and alternative identities.

### Important

Different tools do not use identical algorithms or produce directly comparable scores.

A prediction score of 0.8 from one tool does not necessarily have the same interpretation as 0.8 from another.

---

## 5. Choosing an appropriate reference dataset

Reference quality strongly influences annotation accuracy.

A reference should ideally match the query dataset in several ways.

### 5.1 Tissue compatibility

A reference from the same tissue is generally more appropriate than one from an unrelated tissue.

### 5.2 Species compatibility

Human and mouse datasets can have different gene identifiers and expression patterns.

Cross-species annotation requires appropriate gene mapping and biological interpretation.

### 5.3 Developmental stage

Gene expression changes during development.

An adult tissue reference may not accurately represent embryonic or fetal cell populations.

### 5.4 Experimental technology

Differences in sequencing platforms, library preparation and gene detection can influence comparisons.

### 5.5 Cell-type coverage

The reference should contain the populations expected in the query dataset.

A reference that lacks a rare or specialised population may assign that population to an incorrect known category.

### 5.6 Annotation quality

Reference labels should be supported by reliable biological evidence.

Poorly annotated reference data can produce misleading predictions.

### Reference-selection checklist

- [ ] Same or biologically relevant tissue.
- [ ] Compatible species.
- [ ] Appropriate developmental stage.
- [ ] Suitable sequencing technology.
- [ ] Relevant cell populations represented.
- [ ] Reliable reference annotations.
- [ ] Compatible gene identifiers.

---

## 6. Common automated annotation tools

Several tools are widely used for single-cell annotation.

### 6.1 SingleR

SingleR compares query-cell expression profiles with reference expression profiles.

It uses reference-based similarity and classification procedures to assign cell labels.

It can use:

- Public reference datasets.
- Custom reference datasets.
- Cell-level reference profiles.
- Labelled reference information.

### 6.2 CellTypist

CellTypist is an automated cell-type annotation method that uses machine-learning models.

It provides pretrained models for selected tissues and biological contexts.

Its workflow includes:

1. Prepare the query expression matrix.
2. Select a suitable pretrained model.
3. Run cell-type prediction.
4. Examine predicted labels and scores.
5. Review uncertain predictions.

### 6.3 Seurat reference mapping and label transfer

Seurat provides methods for mapping query datasets to reference datasets.

It supports:

- Reference preparation.
- Anchor identification.
- Label transfer.
- Query mapping.
- Projection into reference dimensionality-reduction spaces.

### 6.4 scmap

scmap provides reference-based approaches for assigning cell identities using gene-expression similarity.

It includes methods for mapping cells to reference cells or reference clusters.

### 6.5 Azimuth

Azimuth provides reference-based cell annotation workflows built around Seurat mapping approaches.

It offers curated reference maps for selected tissues and cell populations.

### Comparison

| Tool | General approach | Main use |
|---|---|---|
| SingleR | Reference-based expression comparison | Assign cell labels |
| CellTypist | Machine-learning classification | Automated annotation |
| Seurat | Anchor-based mapping and label transfer | Map query to reference |
| scmap | Similarity-based mapping | Assign reference labels |
| Azimuth | Curated reference mapping | Guided annotation of supported tissues |

The tools differ in supported data types, reference requirements and prediction outputs.

---

## 7. SingleR: reference-based cell annotation

SingleR is an R package for assigning cell labels using annotated reference datasets.

It compares the expression profiles of query cells with reference profiles.

### 7.1 Install SingleR

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("SingleR")
```

Install a reference dataset package:

```r
BiocManager::install("celldex")
```

### 7.2 Load the packages

```r
library(SingleR)
library(celldex)
library(SingleCellExperiment)
```

### 7.3 Load a reference dataset

For example, the Human Primary Cell Atlas reference:

```r
ref <- celldex::HumanPrimaryCellAtlasData()
```

Inspect the reference:

```r
ref
```

Check the available labels:

```r
table(ref$label.main)
```

### 7.4 Prepare the query dataset

SingleR can work with a `SingleCellExperiment` object.

If the query is stored as a Seurat object:

```r
library(Seurat)
library(SeuratObject)

query_sce <- as.SingleCellExperiment(seurat_object)
```

### 7.5 Run SingleR

```r
predictions <- SingleR(
    test = query_sce,
    ref = ref,
    labels = ref$label.main
)
```

This performs cell-level annotation using the selected reference labels.

### 7.6 Examine predictions

```r
head(predictions$labels)
```

Check the predicted label counts:

```r
table(predictions$labels)
```

### 7.7 Examine prediction scores

```r
head(predictions$scores)
```

The scores represent the similarity or support calculated by the SingleR method.

They should not automatically be interpreted as calibrated probabilities.

### 7.8 Add predictions to Seurat metadata

```r
seurat_object$SingleR_label <- predictions$labels
```

Check the result:

```r
table(seurat_object$SingleR_label)
```

Visualise the predictions:

```r
DimPlot(
    seurat_object,
    group.by = "SingleR_label",
    label = TRUE
)
```

### 7.9 Cluster-level annotation

SingleR can also perform annotation at the cluster level.

```r
cluster_predictions <- SingleR(
    test = query_sce,
    ref = ref,
    labels = ref$label.main,
    clusters = seurat_object$seurat_clusters
)
```

Cluster-level annotation compares aggregated cluster expression profiles with reference labels.

### Important

The Human Primary Cell Atlas is a reference resource, not a universal reference for every tissue or developmental stage.

Check whether its cell populations are appropriate for the query dataset.

---

## 8. CellTypist: machine-learning-based annotation

CellTypist is a Python-based tool that uses trained machine-learning models for cell-type classification.

It provides models for selected biological systems and cell populations.

### 8.1 Install CellTypist

```bash
pip install celltypist
```

If working in a Python environment, activate the appropriate environment before installing.

### 8.2 Import packages

```python
import scanpy as sc
import celltypist
```

### 8.3 Load the query dataset

```python
adata = sc.read_h5ad(
    "single_cell_data.h5ad"
)
```

Inspect the dataset:

```python
print(adata)
```

### 8.4 Inspect available models

```python
celltypist.models.models_description()
```

Choose a model that matches the tissue and biological context.

### 8.5 Run annotation

Example:

```python
predictions = celltypist.annotate(
    adata,
    model="Immune_All_Low.pkl",
    majority_voting=True
)
```

The model name above is an example of a CellTypist model. Confirm that the model is available in the installed version before running the analysis.

### 8.6 Examine predictions

```python
predictions.predicted_labels.head()
```

### 8.7 Examine probability information

```python
predictions.probability_matrix.head()
```

### 8.8 Add predictions to AnnData

```python
adata = predictions.to_adata()
```

The resulting object includes prediction information in its metadata.

Inspect the available columns:

```python
adata.obs.columns
```

### 8.9 Visualise predicted labels

Identify the relevant prediction column:

```python
print(adata.obs.columns)
```

Then visualise the appropriate label column:

```python
sc.pl.umap(
    adata,
    color="majority_voting"
)
```

The exact prediction columns depend on the CellTypist result and selected settings.

### Important

CellTypist predictions depend on the model used.

An immune-cell model should not be assumed to annotate an entire developmental or reproductive tissue accurately.

---

## 9. Reference mapping and label transfer using Seurat

Seurat provides an anchor-based approach for transferring information from a reference dataset to a query dataset.

The general workflow includes:

1. Prepare reference and query objects.
2. Identify anchors between them.
3. Transfer reference labels.
4. Examine predicted labels and prediction scores.

### 9.1 Prepare the reference and query

The reference object must contain a metadata column with known cell-type labels.

For example:

```r
table(reference$cell_type)
```

The query object contains cells requiring annotation.

### 9.2 Identify transfer anchors

```r
anchors <- FindTransferAnchors(
    reference = reference,
    query = query,
    dims = 1:30
)
```

The selected dimensions should be appropriate for the analysis and reference-query relationship.

### 9.3 Transfer cell-type labels

```r
predictions <- TransferData(
    anchorset = anchors,
    refdata = reference$cell_type,
    dims = 1:30
)
```

### 9.4 Add predictions to the query

```r
query <- AddMetaData(
    query,
    metadata = predictions
)
```

### 9.5 Examine transferred labels

```r
table(query$predicted.id)
```

### 9.6 Examine prediction scores

```r
summary(query$prediction.score.max)
```

### 9.7 Visualise predictions

```r
DimPlot(
    query,
    group.by = "predicted.id",
    label = TRUE
)
```

### Important

The transferred label is a prediction based on the reference.

It is not independent experimental confirmation of the cell identity.

Also, prediction scores are method-specific and should be interpreted according to the Seurat documentation.

---

## 10. Comparing manual and automated annotation

Manual and automated approaches provide complementary evidence.

| Feature | Manual annotation | Automated annotation |
|---|---|---|
| Main evidence | Marker genes and biological knowledge | Similarity to references or trained models |
| Human interpretation | Directly involved | Required for validation |
| Reference requirement | Not always | Usually required |
| Large datasets | Can be time-consuming | Often more scalable |
| Novel populations | Can recognise unusual marker patterns | May assign the closest known label |
| Tissue-specific knowledge | Important | Important for reference selection |
| Main limitation | Subjectivity and knowledge gaps | Reference and model limitations |

### Recommended strategy

Use automated annotation to generate candidate labels.

Then compare the predictions with:

- Differential-expression results.
- Known marker genes.
- Expression visualisations.
- Tissue-specific biological knowledge.
- Published studies.

Agreement between independent evidence sources increases confidence, although it does not guarantee correctness.

---

## 11. Understanding prediction uncertainty

Automated annotation tools may produce uncertain or conflicting predictions.

For example:

```text
Cell 1 → Fibroblast
Cell 2 → Endothelial cell
Cell 3 → Macrophage
Cell 4 → Uncertain
```

Some tools provide prediction scores or probability estimates.

### High-confidence predictions

A prediction may be more convincing when:

- One label is strongly supported.
- Alternative labels have substantially weaker support.
- Marker genes agree with the predicted identity.
- The reference is biologically appropriate.

### Low-confidence predictions

A prediction may be uncertain when:

- Several labels receive similar scores.
- The cell is poorly represented in the reference.
- The cell has an unusual expression profile.
- The cell may represent a transitional state.
- The reference does not contain the relevant population.

### Example

Consider the following hypothetical predictions:

| Cell | Fibroblast score | Endothelial score |
|---|---:|---:|
| A | 0.92 | 0.08 |
| B | 0.55 | 0.45 |
| C | 0.10 | 0.90 |

Cell A has stronger support for a fibroblast label.

Cell C has stronger support for an endothelial label.

Cell B is ambiguous and should be reviewed.

These values are illustrative and do not represent actual SingleR or CellTypist outputs.

### Important

Do not apply the same numerical confidence threshold to every annotation tool.

Understand what each tool's score represents.

---

## 12. What happens when the reference does not contain the correct cell type?

A major limitation of reference-based annotation is incomplete reference coverage.

Suppose the query dataset contains a specialised developmental cell population that is absent from the reference.

The algorithm may assign it to the closest available population.

For example:

```text
Actual query population:
Unrepresented specialised cell type

Available reference labels:
Epithelial
Fibroblast
Endothelial
Immune
```

The method may produce one of these available labels even though none is appropriate.

This is sometimes described as a closed-set classification problem: the model must choose among the labels it has been given.

### Recommended approach

- Examine prediction uncertainty.
- Review marker genes.
- Check the biological context.
- Consider whether a relevant reference is missing.
- Compare with additional references.
- Retain an unresolved label when evidence is insufficient.

Never assume that every predicted label is correct simply because the software returned it.

---

## 13. Evaluating automated annotation results

Use several criteria to evaluate predictions.

### 13.1 Marker agreement

Do the predicted identities match the expected marker genes?

### 13.2 Reference suitability

Does the reference represent the correct tissue, species and developmental stage?

### 13.3 Cluster consistency

Do cells in the same cluster generally receive biologically consistent labels?

### 13.4 Prediction uncertainty

Are there cells with ambiguous or conflicting predictions?

### 13.5 Biological plausibility

Are the predicted populations consistent with the tissue being investigated?

### 13.6 Independent validation

Where possible, compare with:

- Published studies.
- Protein-level evidence.
- Flow cytometry.
- Immunofluorescence.
- Histology.
- Spatial transcriptomics.

Automated annotation should be treated as one source of evidence rather than a final biological conclusion.

---

## 14. Common problems and troubleshooting

### Problem 1: Many cells receive the same predicted label

Possible causes:

- Reference lacks relevant populations.
- Query contains a dominant cell population.
- The reference is too broad.
- Closely related cell types are difficult to distinguish.

Solution:

Review the reference coverage and compare marker expression.

### Problem 2: Predicted labels conflict with known markers

Possible causes:

- Inappropriate reference.
- Incorrect gene identifiers.
- Species differences.
- Technical differences between datasets.
- Poorly represented cell populations.

Solution:

Check gene matching, reference quality and marker evidence.

### Problem 3: Low prediction scores

Possible causes:

- Unrepresented cell populations.
- Transitional cell states.
- Poor reference-query similarity.
- Low-quality expression profiles.

Solution:

Review QC, compare alternative references and retain uncertain labels where appropriate.

### Problem 4: Missing genes during reference comparison

Possible causes:

- Different gene naming conventions.
- Ensembl IDs versus gene symbols.
- Different genome annotations.
- Incomplete gene overlap.

Solution:

Check gene identifiers and harmonise them carefully before analysis.

### Problem 5: Automated annotation gives overly specific labels

Possible causes:

- Highly detailed reference categories.
- Model limitations.
- Closely related cell populations.

Solution:

Consider whether the query data support the same level of detail. Use a broader label when necessary.

---

## 15. Practical exercise

Use a QC-processed and clustered single-cell dataset.

### Part A: Prepare the query dataset

Check:

- Gene identifiers.
- Cell metadata.
- Expression matrix.
- Quality-control status.
- Species and tissue information.

### Part B: Select a reference

Find a reference dataset with appropriate:

- Tissue.
- Species.
- Developmental stage.
- Cell-type coverage.

Record why the reference was selected.

### Part C: Run an annotation tool

Choose one method:

- SingleR.
- CellTypist.
- Seurat label transfer.

### Part D: Examine predictions

Record:

- Predicted labels.
- Prediction scores.
- Uncertain populations.
- Distribution of predicted identities.

### Part E: Compare with manual annotation

Prepare a comparison table:

| Cluster | Manual annotation | Automated prediction | Agreement |
|---|---|---|---|
| 0 | Actual label | Predicted label | Yes/No |
| 1 | Actual label | Predicted label | Yes/No |
| 2 | Actual label | Predicted label | Yes/No |

### Part F: Investigate disagreements

For clusters with conflicting labels:

1. Review marker genes.
2. Check prediction scores.
3. Examine the reference dataset.
4. Compare alternative references.
5. Review the biological context.

### Part G: Prepare the final annotation

Assign labels only when supported by sufficient evidence.

Retain uncertain or unresolved populations for further investigation.

---

## 16. Self-assessment questions

1. What is a reference dataset?
2. What is the difference between a reference and a query dataset?
3. What is label transfer?
4. How does automated annotation compare gene-expression profiles?
5. Why is reference quality important?
6. What is SingleR?
7. What type of approach does CellTypist use?
8. What is Seurat label transfer?
9. What is the purpose of FindTransferAnchors()?
10. What information can prediction scores provide?
11. Why are prediction scores from different tools not directly comparable?
12. What happens when a query population is absent from the reference?
13. Why should manual and automated annotations be compared?
14. What is an unresolved cell population?
15. Why is automated annotation not equivalent to experimental validation?

---

## 17. Key points to remember

- Reference-based annotation compares query cells with previously annotated reference data.
- The reference contains known or curated cell identities.
- The query contains cells requiring annotation.
- SingleR performs reference-based cell-label assignment.
- CellTypist uses machine-learning models.
- Seurat supports anchor-based reference mapping and label transfer.
- scmap and Azimuth provide additional reference-based approaches.
- Reference suitability strongly affects prediction quality.
- Prediction scores are method-specific.
- Missing reference populations can lead to incorrect assignments.
- Automated predictions should be checked against marker genes and biological context.
- Manual and automated approaches are complementary.
- Uncertain populations should not be assigned unsupported identities.

---

## 18. References and further reading

1. Aran D et al. (2019). Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage. *Nature Immunology*.
   https://doi.org/10.1038/s41590-018-0276-y

2. Domínguez Conde C et al. (2022). Cross-tissue immune cell analysis reveals tissue-specific features in humans. *Science*.
   https://doi.org/10.1126/science.abl5197

3. SingleR documentation:
   https://bioconductor.org/packages/SingleR/

4. celldex documentation:
   https://bioconductor.org/packages/celldex/

5. CellTypist documentation:
   https://www.celltypist.org/

6. CellTypist GitHub repository:
   https://github.com/Teichlab/celltypist

7. Seurat documentation — FindTransferAnchors:
   https://satijalab.org/seurat/reference/findtransferanchors

8. Seurat documentation — TransferData:
   https://satijalab.org/seurat/reference/transferdata

9. scmap documentation:
   https://bioconductor.org/packages/scmap/

10. Azimuth:
    https://azimuth.hubmapconsortium.org/
