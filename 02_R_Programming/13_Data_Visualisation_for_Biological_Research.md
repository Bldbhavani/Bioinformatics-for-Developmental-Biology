
# 13. Data Visualisation for Biological Research

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Explain why data visualisation is important in biological research.
- Understand the principles of effective scientific figures.
- Create plots using base R and ggplot2.
- Generate scatter plots, box plots, violin plots and bar plots.
- Visualise gene expression data.
- Create histograms and density plots.
- Generate correlation heatmaps.
- Create PCA plots.
- Understand the purpose of volcano plots and heatmaps.
- Customise plot titles, axes, legends and themes.
- Save high-quality figures for scientific reports and publications.

---

## 2. Introduction to data visualisation

Data visualisation is the graphical representation of data.

In biological research, visualisation helps researchers identify patterns, compare experimental groups and communicate findings.

For example, gene expression data may contain thousands of genes measured across multiple samples.

A table can provide the numerical values, but a plot can make differences and patterns easier to recognise.

### 2.1 Why is data visualisation important?

Data visualisation helps researchers:

- Identify patterns and trends.
- Compare experimental groups.
- Detect outliers.
- Examine distributions.
- Understand relationships between variables.
- Identify possible batch effects.
- Communicate scientific results.
- Explore complex biological datasets.

### 2.2 Common types of biological visualisations

| Plot | Common purpose |
|---|---|
| Scatter plot | Examine relationships between two variables |
| Bar plot | Compare values or categories |
| Box plot | Compare distributions between groups |
| Violin plot | Examine the shape of distributions |
| Histogram | Examine the distribution of a variable |
| Density plot | Display a smoothed distribution |
| Heatmap | Visualise patterns across genes and samples |
| Volcano plot | Display differential expression results |
| PCA plot | Visualise major sources of variation |
| Correlation heatmap | Display relationships between variables |

---

## 3. Introduction to ggplot2

`ggplot2` is a widely used R package for creating statistical graphics.

It is part of the tidyverse.

Install the package:

```r
install.packages("ggplot2")
```

Load it:

```r
library(ggplot2)
```

### 3.1 Understanding the grammar of graphics

ggplot2 uses a layered approach to construct plots.

A typical ggplot2 command contains:

```r
ggplot(data, aes(x, y)) +
  geom_point()
```

The main components are:

| Component | Purpose |
|---|---|
| `ggplot()` | Defines the dataset |
| `aes()` | Maps variables to visual properties |
| `geom_*()` | Defines the type of graphical representation |
| `labs()` | Adds titles and axis labels |
| `theme()` | Customises plot appearance |
| `scale_*()` | Controls how values are displayed |

### 3.2 Understanding aes()

`aes()` stands for aesthetic mappings.

It connects variables in the dataset to visual properties.

Examples include:

- `x`: Horizontal axis.
- `y`: Vertical axis.
- `colour`: Colour of graphical elements.
- `fill`: Interior fill colour.
- `size`: Size of graphical elements.
- `shape`: Shape of points.

---

## 4. Preparing a biological dataset

Before creating plots, prepare a dataset.

For this chapter, we will use artificial gene expression measurements.

```r
library(ggplot2)

gene_data <- data.frame(

  Gene = c(
    "LAMA3",
    "LDHA",
    "TP53",
    "MYC",
    "EGFR",
    "SOX2"
  ),

  Control = c(
    100, 120, 80, 90, 110, 70
  ),

  Treated = c(
    150, 180, 75, 130, 160, 100
  )

)

gene_data
```

This dataset contains expression measurements for six genes under two conditions.

### 4.1 Convert the data into long format

Long-format data are often convenient for plotting with ggplot2.

Install and load `tidyr`:

```r
install.packages("tidyr")

library(tidyr)
```

Convert the dataset:

```r
gene_data_long <- pivot_longer(

  gene_data,

  cols = c(Control, Treated),

  names_to = "Condition",

  values_to = "Expression"

)
```

Inspect the data:

```r
head(gene_data_long)
```

The resulting table contains three columns:

- `Gene`
- `Condition`
- `Expression`

Each row represents one gene measurement under one condition.

---

## 5. Creating scatter plots

A scatter plot displays the relationship between two numerical variables.

Each point represents one observation.

Scatter plots are useful for:

- Comparing gene expression measurements.
- Examining correlations.
- Identifying unusual observations.
- Exploring relationships between experimental variables.

### 5.1 Basic scatter plot

```r
scatter_data <- data.frame(

  Control = c(
    10, 20, 30, 40, 50
  ),

  Treated = c(
    15, 25, 35, 45, 60
  )

)

ggplot(
  scatter_data,
  aes(
    x = Control,
    y = Treated
  )
) +

  geom_point()
```

### 5.2 Customising point size

```r
ggplot(
  scatter_data,
  aes(
    x = Control,
    y = Treated
  )
) +

  geom_point(
    size = 3
  )
```

### 5.3 Adding a trend line

```r
ggplot(
  scatter_data,
  aes(
    x = Control,
    y = Treated
  )
) +

  geom_point() +

  geom_smooth(
    method = "lm",
    se = TRUE
  )
```

Here:

- `method = "lm"` fits a linear model.
- `se = TRUE` displays the confidence band around the fitted line.

### 5.4 Adding labels

```r
ggplot(
  scatter_data,
  aes(
    x = Control,
    y = Treated
  )
) +

  geom_point() +

  labs(
    title = "Control versus Treated Expression",
    x = "Control Expression",
    y = "Treated Expression"
  )
```

---

## 6. Creating bar plots

Bar plots display values across categories.

They are commonly used to compare counts, frequencies or summary measurements.

### 6.1 Basic bar plot

```r
ggplot(
  gene_data,
  aes(
    x = Gene,
    y = Control
  )
) +

  geom_col()
```

`geom_col()` uses the numerical values supplied in the dataset.

### 6.2 Comparing control and treated expression

First, convert the data into long format as shown earlier.

```r
ggplot(
  gene_data_long,
  aes(
    x = Gene,
    y = Expression,
    fill = Condition
  )
) +

  geom_col(
    position = "dodge"
  )
```

`position = "dodge"` places the bars beside one another.

### 6.3 Understanding geom_bar() and geom_col()

| Function | Purpose |
|---|---|
| `geom_bar()` | Counts observations in each category by default |
| `geom_col()` | Uses numerical values already present in the dataset |

Example using `geom_bar()`:

```r
ggplot(
  gene_data_long,
  aes(x = Condition)
) +

  geom_bar()
```

This counts the number of observations in each condition.

Example using `geom_col()`:

```r
ggplot(
  gene_data,
  aes(
    x = Gene,
    y = Control
  )
) +

  geom_col()
```

This displays the supplied control expression values.

**Important:** For biological measurements, show individual observations and their variability where possible. A bar showing only a mean can hide the underlying distribution.

---

## 7. Creating box plots

A box plot summarises the distribution of numerical data.

It displays:

- Median.
- First quartile.
- Third quartile.
- Interquartile range.
- Potential outliers.

Box plots are commonly used to compare experimental groups.

### 7.1 Basic box plot

```r
ggplot(
  gene_data_long,
  aes(
    x = Condition,
    y = Expression
  )
) +

  geom_boxplot()
```

### 7.2 Grouping by gene

```r
ggplot(
  gene_data_long,
  aes(
    x = Gene,
    y = Expression,
    fill = Condition
  )
) +

  geom_boxplot()
```

### 7.3 Adding individual data points

```r
ggplot(
  gene_data_long,
  aes(
    x = Condition,
    y = Expression
  )
) +

  geom_boxplot() +

  geom_jitter(
    width = 0.1,
    alpha = 0.7
  )
```

This displays individual observations over the box plots.

### 7.4 Interpreting a box plot

- The central line represents the median.
- The box represents the interquartile range.
- Whiskers extend according to the box plot's whisker rule.
- Points outside the whiskers are displayed as potential outliers.

A potential outlier is not automatically an erroneous measurement. Investigate it before deciding whether it should be excluded.

---

## 8. Creating violin plots

A violin plot displays the distribution of numerical measurements using a smoothed density shape.

It can show differences in distribution that may not be obvious from a box plot alone.

### 8.1 Basic violin plot

```r
ggplot(
  gene_data_long,
  aes(
    x = Condition,
    y = Expression
  )
) +

  geom_violin()
```

### 8.2 Adding a box plot inside the violin

```r
ggplot(
  gene_data_long,
  aes(
    x = Condition,
    y = Expression
  )
) +

  geom_violin() +

  geom_boxplot(
    width = 0.1
  )
```

### 8.3 Adding individual observations

```r
ggplot(
  gene_data_long,
  aes(
    x = Condition,
    y = Expression
  )
) +

  geom_violin() +

  geom_jitter(
    width = 0.1,
    alpha = 0.7
  )
```

### When should violin plots be used?

They are useful when comparing distributions across groups, particularly when there are enough observations to estimate the distribution meaningfully.

---

## 9. Creating histograms

A histogram displays the frequency distribution of a numerical variable.

It groups observations into intervals called bins.

### 9.1 Create artificial expression measurements

```r
set.seed(123)

expression_values <- data.frame(

  Expression = rnorm(
    1000,
    mean = 100,
    sd = 20
  )

)
```

### 9.2 Create a histogram

```r
ggplot(
  expression_values,
  aes(x = Expression)
) +

  geom_histogram(
    bins = 30
  )
```

### 9.3 Change the number of bins

```r
ggplot(
  expression_values,
  aes(x = Expression)
) +

  geom_histogram(
    bins = 50
  )
```

The number of bins influences how much detail is visible in the distribution.

Too few bins may hide important patterns.

Too many bins may make the plot difficult to interpret.

### 9.4 Interpreting a histogram

A histogram can help identify:

- Approximately symmetric distributions.
- Skewed distributions.
- Multiple peaks.
- Unusual values.
- Possible differences between datasets.

---

## 10. Creating density plots

A density plot provides a smoothed representation of a numerical distribution.

### 10.1 Basic density plot

```r
ggplot(
  expression_values,
  aes(x = Expression)
) +

  geom_density()
```

### 10.2 Comparing two groups

```r
density_data <- data.frame(

  Expression = c(
    rnorm(500, 100, 15),
    rnorm(500, 130, 20)
  ),

  Condition = rep(
    c("Control", "Treated"),
    each = 500
  )

)
```

Create the plot:

```r
ggplot(
  density_data,
  aes(
    x = Expression,
    fill = Condition
  )
) +

  geom_density(
    alpha = 0.4
  )
```

This allows the distributions of the two groups to be compared.

---

## 11. Creating correlation plots and heatmaps

Correlation analysis examines the strength and direction of relationships between numerical variables.

A correlation matrix contains correlation coefficients for pairs of variables.

### 11.1 Create a numerical dataset

```r
correlation_data <- data.frame(

  Gene_A = c(10, 20, 30, 40, 50),

  Gene_B = c(15, 25, 35, 45, 55),

  Gene_C = c(50, 40, 30, 20, 10),

  Gene_D = c(12, 22, 28, 43, 48)

)
```

### 11.2 Calculate the correlation matrix

```r
correlation_matrix <- cor(
  correlation_data,
  method = "pearson"
)

correlation_matrix
```

### 11.3 Convert the matrix into long format

```r
correlation_long <- as.data.frame(
  as.table(correlation_matrix)
)

colnames(correlation_long) <- c(
  "Gene_1",
  "Gene_2",
  "Correlation"
)
```

### 11.4 Create a correlation heatmap

```r
ggplot(
  correlation_long,
  aes(
    x = Gene_1,
    y = Gene_2,
    fill = Correlation
  )
) +

  geom_tile() +

  geom_text(
    aes(label = round(Correlation, 2))
  ) +

  labs(
    title = "Gene Correlation Heatmap"
  ) +

  theme_minimal()
```

### 11.5 Interpreting correlation coefficients

| Correlation | Interpretation |
|---|---|
| +1 | Perfect positive correlation |
| 0 | No linear correlation |
| -1 | Perfect negative correlation |

**Important:** Correlation does not establish causation. Also, a zero Pearson correlation does not necessarily mean that two variables have no relationship; their relationship may be nonlinear.

---

## 12. Creating gene expression heatmaps

A heatmap represents numerical values using colours.

In gene expression analysis, heatmaps are often used to visualise expression patterns across genes and samples.

### 12.1 Create an expression matrix

```r
expression_matrix <- matrix(

  c(
    10, 20, 30, 40,
    15, 25, 35, 45,
    50, 40, 30, 20,
    60, 50, 40, 30
  ),

  nrow = 4,

  byrow = TRUE
)

rownames(expression_matrix) <- c(
  "Gene_A",
  "Gene_B",
  "Gene_C",
  "Gene_D"
)

colnames(expression_matrix) <- c(
  "Control_1",
  "Control_2",
  "Treated_1",
  "Treated_2"
)
```

### 12.2 Install pheatmap

```r
install.packages("pheatmap")
```

Load it:

```r
library(pheatmap)
```

### 12.3 Create a heatmap

```r
pheatmap(
  expression_matrix
)
```

### 12.4 Scale expression values by gene

```r
pheatmap(
  expression_matrix,
  scale = "row"
)
```

Row scaling standardises each gene across the samples.

This helps compare relative expression patterns between samples.

### 12.5 Understanding heatmap scaling

| Scaling | Meaning |
|---|---|
| `none` | Displays original values |
| `row` | Standardises values across each row |
| `column` | Standardises values across each column |

**Important:** Row-scaled heatmaps display relative patterns, not absolute expression levels. They should not be interpreted as raw expression measurements.

For real RNA-seq data, use an appropriate transformation or normalised expression measure before visualisation.

---

## 13. Creating volcano plots

A volcano plot is commonly used to visualise differential gene expression results.

It combines:

- Log2 fold change.
- Statistical significance.

The horizontal axis represents log2 fold change.

The vertical axis usually represents negative log10 of the p-value or adjusted p-value.

### 13.1 Understanding the axes

**X-axis: Log2 fold change**

- Positive values indicate increased expression in the treated group.
- Negative values indicate decreased expression in the treated group.
- Zero indicates no fold change.

**Y-axis: -log10(p-value)**

Higher values indicate smaller p-values.

### 13.2 Create artificial differential expression results

```r
set.seed(123)

volcano_data <- data.frame(

  Gene = paste0(
    "Gene_",
    1:100
  ),

  log2FC = rnorm(
    100,
    mean = 0,
    sd = 1.5
  ),

  p_value = runif(
    100,
    min = 0.0001,
    max = 1
  )

)
```

Calculate negative log10 p-values:

```r
volcano_data$neg_log10_p <- -log10(
  volcano_data$p_value
)
```

### 13.3 Classify genes

```r
volcano_data$Significance <- ifelse(

  volcano_data$p_value < 0.05 &
    volcano_data$log2FC > 1,

  "Upregulated",

  ifelse(

    volcano_data$p_value < 0.05 &
      volcano_data$log2FC < -1,

    "Downregulated",

    "Not significant"

  )

)
```

### 13.4 Create the volcano plot

```r
ggplot(
  volcano_data,
  aes(
    x = log2FC,
    y = neg_log10_p,
    colour = Significance
  )
) +

  geom_point() +

  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed"
  ) +

  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +

  labs(
    title = "Volcano Plot",
    x = "Log2 Fold Change",
    y = "-Log10 P-value"
  ) +

  theme_minimal()
```

### 13.5 Interpreting a volcano plot

- Points on the right represent genes with positive fold changes.
- Points on the left represent genes with negative fold changes.
- Points higher on the plot have smaller p-values.
- Points meeting both thresholds are classified as upregulated or downregulated in this example.

**Important:** This exercise uses artificial p-values and fold changes. In a real differential expression analysis, use adjusted p-values or FDR for significance assessment and an appropriate statistical method such as DESeq2 or edgeR.

---

## 14. Creating PCA plots

Principal Component Analysis (PCA) is a dimensionality reduction technique.

It transforms correlated variables into a smaller number of uncorrelated variables called principal components.

PCA is frequently used to explore variation in gene expression datasets.

### 14.1 Why use PCA?

PCA helps researchers:

- Explore similarities between samples.
- Identify major sources of variation.
- Detect unusual samples.
- Investigate possible batch effects.
- Visualise high-dimensional data in fewer dimensions.

### 14.2 Create an expression matrix

```r
pca_data <- matrix(

  c(
    10, 12, 15, 40, 42, 45,
    20, 22, 25, 50, 52, 55,
    30, 32, 35, 60, 62, 65,
    15, 18, 20, 45, 48, 50,
    25, 28, 30, 55, 58, 60
  ),

  nrow = 5,

  byrow = TRUE
)

rownames(pca_data) <- paste0(
  "Gene_",
  1:5
)

colnames(pca_data) <- paste0(
  "Sample_",
  1:6
)
```

### 14.3 Transpose the matrix

For this example:

- Rows represent genes.
- Columns represent samples.

The `prcomp()` function expects observations in rows and variables in columns.

Therefore, transpose the expression matrix.

```r
pca_result <- prcomp(
  t(pca_data),
  scale. = TRUE
)
```

### 14.4 Inspect PCA results

```r
summary(pca_result)
```

This displays the proportion of variance explained by each principal component.

### 14.5 Extract sample coordinates

```r
pca_coordinates <- as.data.frame(
  pca_result$x
)
```

### 14.6 Add sample information

```r
pca_coordinates$Sample <- rownames(
  pca_coordinates
)

pca_coordinates$Condition <- c(
  "Control",
  "Control",
  "Control",
  "Treated",
  "Treated",
  "Treated"
)
```

### 14.7 Create the PCA plot

```r
ggplot(
  pca_coordinates,
  aes(
    x = PC1,
    y = PC2,
    colour = Condition
  )
) +

  geom_point(
    size = 3
  ) +

  labs(
    title = "PCA of Gene Expression Data",
    x = "Principal Component 1",
    y = "Principal Component 2"
  ) +

  theme_minimal()
```

### 14.8 Interpreting PCA plots

- Samples close together have similar coordinates in the displayed components.
- Samples far apart differ along one or both displayed components.
- PC1 explains the largest proportion of variance.
- PC2 explains the next largest proportion, subject to the PCA model.

**Important:** PCA shows patterns of variation, but it does not automatically identify the biological or technical cause of those patterns.

For real RNA-seq analysis, use appropriate normalisation and transformation before PCA.

---

## 15. Customising plots

Scientific figures should be clear, readable and appropriately labelled.

ggplot2 provides several tools for customisation.

### 15.1 Adding a title and axis labels

```r
ggplot(
  gene_data_long,
  aes(
    x = Gene,
    y = Expression
  )
) +

  geom_col() +

  labs(
    title = "Gene Expression Analysis",
    subtitle = "Comparison of expression measurements",
    x = "Gene",
    y = "Expression level",
    caption = "Illustrative dataset"
  )
```

### 15.2 Changing the theme

```r
ggplot(
  gene_data_long,
  aes(
    x = Gene,
    y = Expression,
    fill = Condition
  )
) +

  geom_col(
    position = "dodge"
  ) +

  theme_minimal()
```

Other commonly used themes include:

```r
theme_classic()

theme_bw()

theme_light()

theme_dark()
```

### 15.3 Rotating axis labels

```r
ggplot(
  gene_data_long,
  aes(
    x = Gene,
    y = Expression
  )
) +

  geom_col() +

  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )
```

### 15.4 Adding a legend title

```r
ggplot(
  gene_data_long,
  aes(
    x = Gene,
    y = Expression,
    fill = Condition
  )
) +

  geom_col(
    position = "dodge"
  ) +

  labs(
    fill = "Experimental Group"
  )
```

---

## 16. Saving plots

Plots can be saved in different formats.

Common formats include:

- PNG.
- JPEG.
- PDF.
- SVG.

### 16.1 Save as PNG

```r
ggsave(
  "gene_expression_plot.png",
  width = 8,
  height = 6,
  dpi = 300
)
```

### 16.2 Save as PDF

```r
ggsave(
  "gene_expression_plot.pdf",
  width = 8,
  height = 6
)
```

### 16.3 Save a specific plot object

```r
expression_plot <- ggplot(
  gene_data_long,
  aes(
    x = Gene,
    y = Expression,
    fill = Condition
  )
) +

  geom_col(
    position = "dodge"
  )

ggsave(
  "gene_expression_plot.png",
  plot = expression_plot,
  width = 8,
  height = 6,
  dpi = 300
)
```

**Best practice:** Save figures using descriptive file names and keep them in a dedicated results folder.

---

## 17. Practical exercise: Create a gene expression visualisation workflow

This exercise combines several visualisation methods.

### Step 1. Create artificial data

```r
set.seed(123)

expression_data <- data.frame(

  Gene = rep(
    c("Gene_A", "Gene_B", "Gene_C", "Gene_D"),
    each = 6
  ),

  Condition = rep(
    rep(c("Control", "Treated"), each = 3),
    times = 4
  ),

  Expression = c(

    rnorm(3, 100, 10),
    rnorm(3, 150, 12),

    rnorm(3, 80, 8),
    rnorm(3, 120, 10),

    rnorm(3, 150, 15),
    rnorm(3, 100, 12),

    rnorm(3, 50, 5),
    rnorm(3, 75, 8)

  )

)
```

### Step 2. Inspect the dataset

```r
head(expression_data)

str(expression_data)

table(expression_data$Condition)
```

### Step 3. Create a box plot

```r
box_plot <- ggplot(
  expression_data,
  aes(
    x = Condition,
    y = Expression
  )
) +

  geom_boxplot() +

  geom_jitter(
    width = 0.1
  ) +

  labs(
    title = "Expression Distribution",
    x = "Condition",
    y = "Expression"
  ) +

  theme_classic()

box_plot
```

### Step 4. Create a gene-wise comparison plot

```r
gene_plot <- ggplot(
  expression_data,
  aes(
    x = Gene,
    y = Expression,
    fill = Condition
  )
) +

  geom_boxplot() +

  labs(
    title = "Gene Expression by Condition",
    x = "Gene",
    y = "Expression"
  ) +

  theme_minimal()

gene_plot
```

### Step 5. Create a density plot

```r
density_plot <- ggplot(
  expression_data,
  aes(
    x = Expression,
    fill = Condition
  )
) +

  geom_density(
    alpha = 0.4
  ) +

  labs(
    title = "Expression Distribution by Condition",
    x = "Expression",
    y = "Density"
  )

density_plot
```

### Step 6. Save the plots

```r
ggsave(
  "expression_boxplot.png",
  box_plot,
  width = 7,
  height = 5,
  dpi = 300
)

ggsave(
  "gene_comparison.png",
  gene_plot,
  width = 8,
  height = 5,
  dpi = 300
)

ggsave(
  "expression_density.png",
  density_plot,
  width = 7,
  height = 5,
  dpi = 300
)
```

You have now created three different visualisations from the same biological dataset.

---

## 18. Common mistakes and troubleshooting

| Problem | Possible reason | Solution |
|---|---|---|
| Plot does not appear | Incorrect ggplot command or object not printed in some contexts | Print the plot object |
| Variables not found | Incorrect column names | Check using `names()` |
| Incorrect bar heights | Used `geom_bar()` instead of `geom_col()` | Use the appropriate geometry |
| PCA gives an error | Incorrect data orientation or non-numeric columns | Check matrix dimensions and transpose when necessary |
| Heatmap shows unexpected patterns | Incorrect scaling or untransformed values | Check input values and scaling method |
| Volcano plot shows misleading significance | Raw p-values or incorrect thresholds | Use appropriate adjusted p-values and statistical results |
| Axis labels overlap | Too many categories or long labels | Rotate labels or adjust figure dimensions |
| Figure is blurry | Low image resolution | Save PNG at an appropriate DPI or use PDF/SVG |
| Density plot looks unusual | Too few observations or unsuitable bandwidth | Inspect the data and density settings |

---

## 19. Best practices for scientific visualisation

1. Select the plot type according to the research question.
2. Label axes clearly.
3. Include meaningful titles.
4. Display individual observations when appropriate.
5. Show variability rather than only group averages.
6. Avoid unnecessary decorative elements.
7. Use consistent visual styles across related figures.
8. Choose colours that are distinguishable and accessible.
9. Check that plots accurately represent the underlying data.
10. Label transformed or normalised values correctly.
11. Avoid interpreting correlation as causation.
12. Use adjusted p-values when presenting multiple-testing results.
13. Save publication-quality figures.
14. Record the code used to generate every figure.
15. Never alter figure scales or omit observations in a way that misrepresents the findings.

---

## 20. Key takeaways

- Data visualisation makes complex biological data easier to explore and communicate.
- ggplot2 creates plots using a layered grammar of graphics.
- `aes()` maps variables to visual properties.
- `geom_point()` creates scatter plots.
- `geom_col()` displays supplied numerical values.
- `geom_boxplot()` compares distributions.
- `geom_violin()` displays distribution shapes.
- `geom_histogram()` displays frequency distributions.
- `geom_density()` displays smoothed distributions.
- Heatmaps display patterns across genes and samples.
- Volcano plots display fold changes and statistical significance.
- PCA helps explore variation across samples.
- `ggsave()` exports figures in different formats.

---

## 21. Useful documentation and references

- ggplot2: https://ggplot2.tidyverse.org/
- ggplot2 book: https://ggplot2-book.org/
- tidyr: https://tidyr.tidyverse.org/
- pheatmap: https://cran.r-project.org/package=pheatmap
- R Graphics: https://stat.ethz.ch/R-manual/R-devel/library/graphics/html/00Index.html
- R documentation: https://www.r-project.org/

---
