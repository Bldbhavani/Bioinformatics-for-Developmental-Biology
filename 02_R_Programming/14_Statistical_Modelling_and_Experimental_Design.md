
# 14. Statistical Modelling and Experimental Design

## 1. Learning objectives

By the end of this chapter, you should be able to:

- Understand the importance of experimental design in biological research.
- Distinguish biological and technical replicates.
- Identify independent, paired and repeated-measures experimental designs.
- Understand explanatory and response variables.
- Build and interpret linear models in R.
- Understand analysis of variance (ANOVA).
- Explore categorical and continuous predictors.
- Understand confounding variables and interaction effects.
- Interpret model coefficients, confidence intervals and p-values.
- Recognise common statistical problems in biological datasets.
- Understand why appropriate statistical methods are essential for reliable conclusions.

---

## 2. Introduction to experimental design

Experimental design is the process of planning an experiment so that the research question can be answered reliably.

A good experimental design considers:

- The research hypothesis.
- Experimental groups.
- Control groups.
- Sample size.
- Biological replicates.
- Technical replicates.
- Experimental conditions.
- Potential confounding variables.
- The statistical method that will be used.

Statistical analysis cannot compensate for a poorly designed experiment.

For example, if all control samples are processed on one day and all treated samples are processed on another day, it may be difficult to distinguish treatment effects from day-to-day technical variation.

### 2.1 Example: Gene expression experiment

Suppose we want to investigate whether a treatment changes the expression of a gene.

We divide biological samples into two groups:

- Control group.
- Treated group.

We measure gene expression in both groups.

The research question is:

Does the treatment change gene expression compared with the control condition?

A suitable experimental design should include independent biological samples in both groups.

---

## 3. Understanding experimental variables

An experiment usually contains different types of variables.

### 3.1 Independent variable

An independent variable is the variable that is changed or used to define experimental groups.

Examples:

- Treatment condition.
- Drug concentration.
- Temperature.
- Time point.
- Genotype.

### 3.2 Dependent variable

A dependent variable is the outcome being measured.

Examples:

- Gene expression.
- Cell viability.
- Protein concentration.
- Cell proliferation.
- Tumour volume.

### 3.3 Continuous variables

Continuous variables can take a range of numerical values.

Examples:

- Gene expression measurements.
- Cell diameter.
- Body weight.
- Temperature.
- Drug concentration.

### 3.4 Categorical variables

Categorical variables represent groups or categories.

Examples:

- Control and treated.
- Male and female.
- Wild-type and knockout.
- Healthy and diseased.

### 3.5 Confounding variables

A confounding variable is associated with both the explanatory variable and the outcome and can distort the apparent relationship between them.

For example, suppose we investigate whether a treatment changes gene expression.

However:

- Control samples are collected in the morning.
- Treated samples are collected in the evening.

Time of collection may influence the measured expression.

If collection time is not considered, the apparent treatment effect may be partly explained by the collection time.

---

## 4. Biological and technical replicates

Understanding replication is essential in biological research.

### 4.1 Biological replicates

Biological replicates are independent biological units.

Examples:

- Cells obtained from independent animals.
- Independent patient samples.
- Separate biological cultures.
- Independent tissue samples.

Biological replicates capture biological variation.

### 4.2 Technical replicates

Technical replicates are repeated measurements of the same biological material.

Examples:

- Measuring the same sample multiple times.
- Running the same sample in multiple qPCR wells.
- Repeating the same assay on the same extracted material.

Technical replicates help assess measurement variability.

### 4.3 Why are they different?

Imagine collecting tissue from three independent animals.

Each tissue sample is measured three times using the same assay.

| Biological sample | Technical measurements |
|---|---|
| Animal 1 | 3 |
| Animal 2 | 3 |
| Animal 3 | 3 |

There are:

- 3 biological replicates.
- 9 technical measurements.

There are not 9 independent biological replicates.

Treating technical measurements as independent biological samples can cause pseudoreplication.

### 4.4 What is pseudoreplication?

Pseudoreplication occurs when non-independent observations are incorrectly treated as independent replicates.

This can lead to:

- Artificially increased sample sizes.
- Underestimated standard errors.
- Misleading p-values.
- Overconfident statistical conclusions.

For experiments with repeated measurements or nested samples, appropriate aggregation or statistical models may be required.

---

## 5. Common experimental designs

### 5.1 Independent-group design

Different biological samples are assigned to different groups.

Example:

- Control animals.
- Treated animals.

Each animal contributes an independent observation.

### 5.2 Paired design

The same biological unit is measured under two conditions or at two time points.

Example:

- Gene expression before treatment.
- Gene expression after treatment.

Measurements from the same individual are related.

A paired statistical test accounts for this relationship.

### 5.3 Repeated-measures design

The same biological unit is measured repeatedly across multiple time points or conditions.

Example:

- Cell viability measured at 0, 24, 48 and 72 hours.
- Tumour volume measured weekly in the same animals.

Repeated measurements from the same unit are not independent.

A repeated-measures or mixed-effects model may be appropriate.

### 5.4 Factorial design

A factorial experiment investigates two or more factors simultaneously.

Example:

A study investigates:

- Treatment: control or drug.
- Genotype: wild-type or knockout.

This creates four experimental groups:

| Genotype | Treatment |
|---|---|
| Wild-type | Control |
| Wild-type | Drug |
| Knockout | Control |
| Knockout | Drug |

A factorial design can investigate:

- The main effect of treatment.
- The main effect of genotype.
- The interaction between treatment and genotype.

---

## 6. Introduction to statistical modelling

A statistical model describes the relationship between an outcome and one or more explanatory variables.

For example, we may investigate whether treatment condition predicts gene expression.

A simple linear model can be written as:

\[
Y = \beta_0 + \beta_1X + \epsilon
\]

Where:

- \(Y\) = response variable.
- \(X\) = explanatory variable.
- \(\beta_0\) = intercept.
- \(\beta_1\) = regression coefficient.
- \(\epsilon\) = residual error.

The model estimates how the response changes with the explanatory variable.

### 6.1 Why use statistical models?

Statistical models help researchers:

- Quantify relationships between variables.
- Estimate treatment effects.
- Account for multiple explanatory variables.
- Compare experimental groups.
- Investigate interactions.
- Estimate uncertainty.
- Make predictions within the model's appropriate scope.

---

## 7. Creating a dataset for statistical modelling

We will use artificial gene expression data.

```r
set.seed(123)

gene_data <- data.frame(

  Sample = paste0(
    "Sample_",
    1:40
  ),

  Condition = rep(
    c("Control", "Treated"),
    each = 20
  ),

  Expression = c(

    rnorm(
      20,
      mean = 100,
      sd = 15
    ),

    rnorm(
      20,
      mean = 130,
      sd = 18
    )

  )

)

head(gene_data)
```

Inspect the dataset:

```r
str(gene_data)

summary(gene_data)

table(gene_data$Condition)
```

We have:

- 20 control observations.
- 20 treated observations.
- One numerical response variable: expression.
- One categorical explanatory variable: condition.

---

## 8. Introduction to linear regression

Linear regression examines the relationship between a numerical response variable and one or more explanatory variables.

### 8.1 Simple linear regression

Create a dataset:

```r
set.seed(123)

growth_data <- data.frame(

  Concentration = seq(
    0,
    10,
    length.out = 30
  )

)

growth_data$Cell_Growth <- 50 +
  5 * growth_data$Concentration +
  rnorm(30, 0, 5)
```

This artificial dataset represents a possible relationship between treatment concentration and cell growth.

### 8.2 Fit a linear model

```r
model <- lm(
  Cell_Growth ~ Concentration,
  data = growth_data
)
```

`lm()` fits a linear model.

The formula:

```r
Cell_Growth ~ Concentration
```

means that cell growth is modelled as a function of concentration.

### 8.3 Examine model results

```r
summary(model)
```

The output includes:

- Estimated coefficients.
- Standard errors.
- t-statistics.
- p-values.
- Residual standard error.
- R-squared.
- Adjusted R-squared.
- Overall model F-statistic.

### 8.4 Interpret the coefficients

The model estimates:

- Intercept: predicted cell growth when concentration is zero.
- Slope: estimated change in cell growth for each one-unit increase in concentration.

A positive slope indicates that cell growth tends to increase as concentration increases.

A negative slope indicates that cell growth tends to decrease as concentration increases.

### 8.5 Visualise the regression

```r
library(ggplot2)

ggplot(
  growth_data,
  aes(
    x = Concentration,
    y = Cell_Growth
  )
) +

  geom_point() +

  geom_smooth(
    method = "lm",
    se = TRUE
  ) +

  labs(
    title = "Concentration and Cell Growth",
    x = "Concentration",
    y = "Cell Growth"
  ) +

  theme_classic()
```

---

## 9. Multiple linear regression

Multiple linear regression investigates the relationship between one numerical response variable and two or more explanatory variables.

For example, gene expression may be influenced by:

- Treatment.
- Age.
- Temperature.
- Collection time.

The model can be written as:

\[
Y = \beta_0 + \beta_1X_1 + \beta_2X_2 + \epsilon
\]

Where:

- \(Y\) = response variable.
- \(X_1\) and \(X_2\) = explanatory variables.
- \(\beta_0\) = intercept.
- \(\beta_1\) and \(\beta_2\) = estimated coefficients.
- \(\epsilon\) = residual error.

### 9.1 Create a dataset

```r
set.seed(123)

experiment_data <- data.frame(

  Expression = rnorm(
    40,
    mean = 100,
    sd = 15
  ),

  Age = runif(
    40,
    min = 20,
    max = 60
  ),

  Treatment = rep(
    c("Control", "Treated"),
    each = 20
  )

)
```

### 9.2 Fit a multiple linear model

```r
multiple_model <- lm(

  Expression ~ Age + Treatment,

  data = experiment_data

)
```

### 9.3 Examine the results

```r
summary(multiple_model)
```

The model estimates the association between each explanatory variable and expression while accounting for the other included variable.

### 9.4 Important interpretation

A coefficient describes the estimated relationship with the response while holding the other modelled predictors constant.

This does not automatically establish causation.

The validity of the interpretation depends on the study design, measurement quality and model assumptions.

---

## 10. Understanding categorical variables in regression

Categorical variables can be included in linear models.

For example:

```r
gene_data$Condition <- factor(
  gene_data$Condition,
  levels = c("Control", "Treated")
)
```

Fit a model:

```r
condition_model <- lm(

  Expression ~ Condition,

  data = gene_data

)
```

R generally uses treatment contrasts by default.

With Control as the reference group:

- The intercept represents the estimated mean expression in the Control group.
- The Treatment coefficient represents the estimated difference between Treated and Control.

Inspect the results:

```r
summary(condition_model)
```

This is one way to estimate the difference between two independent groups.

---

## 11. Introduction to analysis of variance (ANOVA)

Analysis of variance (ANOVA) is used to compare group means.

It is commonly used when comparing three or more groups.

### 11.1 One-way ANOVA

One-way ANOVA investigates whether the mean of a numerical response differs across levels of one categorical explanatory variable.

Example:

A researcher compares cell viability under three treatment conditions:

- Control.
- Low dose.
- High dose.

### 11.2 Create an example dataset

```r
set.seed(123)

cell_data <- data.frame(

  Treatment = rep(
    c("Control", "Low_Dose", "High_Dose"),
    each = 15
  ),

  Viability = c(

    rnorm(15, 100, 10),

    rnorm(15, 90, 10),

    rnorm(15, 70, 12)

  )

)
```

### 11.3 Fit a one-way ANOVA model

```r
anova_model <- aov(

  Viability ~ Treatment,

  data = cell_data

)
```

### 11.4 Examine the ANOVA results

```r
summary(anova_model)
```

The ANOVA tests whether there is evidence that at least one group mean differs.

A statistically significant overall ANOVA does not identify which specific groups differ.

### 11.5 Perform post-hoc comparisons

Tukey's Honest Significant Difference test can be used for pairwise comparisons following an appropriate ANOVA.

```r
TukeyHSD(anova_model)
```

This provides pairwise comparisons between the treatment groups.

### 11.6 Visualise the groups

```r
ggplot(
  cell_data,
  aes(
    x = Treatment,
    y = Viability
  )
) +

  geom_boxplot() +

  geom_jitter(
    width = 0.1
  ) +

  labs(
    title = "Cell Viability Across Treatments",
    x = "Treatment",
    y = "Cell Viability"
  ) +

  theme_classic()
```

---

## 12. Two-way ANOVA and interaction effects

Two-way ANOVA investigates two categorical explanatory variables.

It can estimate:

- The main effect of the first factor.
- The main effect of the second factor.
- The interaction between the two factors.

### 12.1 Example: Treatment and genotype

Suppose we investigate cell proliferation in:

- Wild-type control.
- Wild-type treated.
- Knockout control.
- Knockout treated.

Create the dataset:

```r
set.seed(123)

factorial_data <- data.frame(

  Genotype = rep(
    c("Wild_Type", "Knockout"),
    each = 20
  ),

  Treatment = rep(
    rep(
      c("Control", "Treated"),
      each = 10
    ),
    times = 2
  )

)

factorial_data$Proliferation <- with(

  factorial_data,

  100 +
    ifelse(Genotype == "Knockout", -10, 0) +
    ifelse(Treatment == "Treated", 20, 0) +
    rnorm(40, 0, 8)

)
```

### 12.2 Fit a two-way ANOVA model

```r
two_way_model <- aov(

  Proliferation ~ Genotype * Treatment,

  data = factorial_data

)
```

The `*` operator includes:

- Genotype main effect.
- Treatment main effect.
- Genotype-by-treatment interaction.

### 12.3 Examine the results

```r
summary(two_way_model)
```

### 12.4 Understanding interactions

An interaction occurs when the effect of one variable depends on the level of another variable.

For example:

A treatment may increase proliferation in wild-type cells but have a smaller effect in knockout cells.

This suggests that the treatment effect may depend on genotype.

### 12.5 Visualise the interaction

```r
ggplot(
  factorial_data,
  aes(
    x = Treatment,
    y = Proliferation,
    colour = Genotype,
    group = Genotype
  )
) +

  stat_summary(
    fun = mean,
    geom = "line"
  ) +

  stat_summary(
    fun = mean,
    geom = "point",
    size = 3
  ) +

  labs(
    title = "Genotype and Treatment Interaction",
    x = "Treatment",
    y = "Mean Proliferation"
  ) +

  theme_classic()
```

The figure displays group means. It does not replace examination of the fitted model and its uncertainty.

---

## 13. Understanding model assumptions

Statistical models rely on assumptions.

These assumptions should be checked before interpreting the results.

### 13.1 Linear relationship

For ordinary linear regression, the expected response should be adequately described by a linear relationship with the model predictors.

### 13.2 Independence

Observations should be independent under the assumed model.

Repeated measurements, related samples and technical replicates may violate this assumption.

### 13.3 Residual distribution

For conventional linear-model inference, residuals are generally expected to be approximately normally distributed.

This is an assumption about model residuals, not a requirement that every explanatory variable or the raw response must be normally distributed.

### 13.4 Homogeneity of variance

Residual variance should be approximately constant across fitted values.

This is also called homoscedasticity.

### 13.5 Checking model diagnostics

Use:

```r
par(mfrow = c(2, 2))

plot(model)

par(mfrow = c(1, 1))
```

The diagnostic plots include:

1. Residuals versus fitted values.
2. Normal Q-Q plot.
3. Scale-location plot.
4. Residuals versus leverage.

### 13.6 Interpreting diagnostic plots

| Plot | What to examine |
|---|---|
| Residuals vs fitted | Nonlinearity and unequal variance |
| Normal Q-Q | Departures from residual normality |
| Scale-location | Changes in residual spread |
| Residuals vs leverage | Potentially influential observations |

A single diagnostic plot should not be used in isolation.

If assumptions are not appropriate, consider transformations, alternative models or methods designed for the data structure.

---

## 14. Understanding p-values and confidence intervals

### 14.1 P-values

A p-value measures how incompatible the observed data are with a specified null hypothesis under the statistical model.

A small p-value may provide evidence against the null hypothesis.

However, a p-value does not measure:

- The size of a biological effect.
- The probability that the null hypothesis is true.
- The probability that the result will be replicated.
- The biological importance of the finding.

### 14.2 Confidence intervals

A confidence interval describes uncertainty around an estimated parameter.

For example, a 95% confidence interval is produced by a procedure that, under its assumptions, covers the true parameter in 95% of repeated samples.

A confidence interval provides information about:

- The estimated effect.
- The precision of the estimate.
- The range of values compatible with the data and model.

### 14.3 Extracting confidence intervals in R

```r
confint(model)
```

This calculates confidence intervals for model coefficients.

### 14.4 Comparing effect estimates and p-values

A statistically significant result may have a small effect.

A biologically meaningful effect may not reach statistical significance if the study has limited precision or sample size.

Interpret statistical evidence alongside effect size, uncertainty and biological context.

---

## 15. Multiple testing in biological research

Biological datasets often involve testing thousands of genes.

If many statistical tests are performed, some may appear significant by chance.

This is called the multiple-testing problem.

### 15.1 Common correction methods

| Method | Purpose |
|---|---|
| Bonferroni | Controls family-wise error rate |
| Holm | Stepwise family-wise error correction |
| Benjamini-Hochberg | Controls false discovery rate under its standard assumptions |
| Benjamini-Yekutieli | Controls false discovery rate under more general dependence conditions |

### 15.2 Applying corrections in R

```r
p_values <- c(
  0.001,
  0.01,
  0.03,
  0.04,
  0.20
)
```

Bonferroni correction:

```r
p.adjust(
  p_values,
  method = "bonferroni"
)
```

Holm correction:

```r
p.adjust(
  p_values,
  method = "holm"
)
```

Benjamini-Hochberg correction:

```r
p.adjust(
  p_values,
  method = "BH"
)
```

Benjamini-Yekutieli correction:

```r
p.adjust(
  p_values,
  method = "BY"
)
```

### 15.3 Understanding FDR

False discovery rate (FDR) is the expected proportion of false discoveries among the findings declared significant under the procedure's assumptions.

FDR control is widely used in high-dimensional biological analyses, including differential gene expression.

---

## 16. Introduction to mixed-effects models

Some biological experiments contain repeated or grouped observations.

For example:

- Multiple measurements from the same animal.
- Multiple cells from the same patient.
- Several tissue samples from the same individual.
- Repeated measurements across time.

These observations may not be independent.

Mixed-effects models can account for such structures by including fixed and random effects.

### 16.1 Fixed effects

Fixed effects represent variables whose effects are of direct interest.

Examples:

- Treatment.
- Genotype.
- Time point.

### 16.2 Random effects

Random effects represent variation associated with grouping factors.

Examples:

- Individual animal.
- Patient.
- Experimental batch.
- Culture preparation.

### 16.3 Example using lme4

Install:

```r
install.packages("lme4")
```

Load:

```r
library(lme4)
```

Create repeated-measures data:

```r
set.seed(123)

repeated_data <- data.frame(

  Animal = rep(
    paste0("Animal_", 1:10),
    each = 3
  ),

  Time = rep(
    c(0, 24, 48),
    times = 10
  )

)

animal_effect <- rnorm(
  10,
  mean = 0,
  sd = 5
)

repeated_data$Response <- 50 +
  0.5 * repeated_data$Time +
  rep(animal_effect, each = 3) +
  rnorm(30, 0, 3)
```

Fit a random-intercept model:

```r
mixed_model <- lmer(

  Response ~ Time + (1 | Animal),

  data = repeated_data

)
```

Examine the results:

```r
summary(mixed_model)
```

### 16.4 Understanding the formula

```r
Response ~ Time + (1 | Animal)
```

This means:

- `Response` is the outcome.
- `Time` is a fixed effect.
- `(1 | Animal)` allows each animal to have its own random intercept.

This accounts for repeated measurements clustered within animals.

**Important:** This is an introductory example. The appropriate random-effects structure depends on the experimental design and the number of independent biological units.

---

## 17. Choosing an appropriate statistical method

The statistical method should be selected according to the research question and experimental design.

| Research question | Possible method |
|---|---|
| Compare two independent groups | Welch's t-test |
| Compare paired measurements | Paired t-test |
| Compare three or more independent groups | One-way ANOVA |
| Compare two categorical factors | Two-way ANOVA |
| Examine a linear relationship | Linear regression |
| Account for repeated measurements | Repeated-measures or mixed-effects model |
| Compare non-normally distributed independent groups | Wilcoxon rank-sum test |
| Compare non-normally distributed paired measurements | Wilcoxon signed-rank test |
| Analyse thousands of genes | DESeq2, edgeR or another appropriate high-dimensional method |

This table is a starting point, not a substitute for checking assumptions and data structure.

---

## 18. Practical exercise: Analyse a treatment experiment

This exercise combines experimental design, linear modelling, ANOVA and visualisation.

### Step 1. Create the experimental dataset

```r
set.seed(123)

experiment <- data.frame(

  Sample = paste0(
    "Sample_",
    1:60
  ),

  Treatment = rep(
    c("Control", "Low_Dose", "High_Dose"),
    each = 20
  )

)

experiment$Cell_Viability <- c(

  rnorm(20, 100, 10),

  rnorm(20, 90, 10),

  rnorm(20, 70, 12)

)
```

### Step 2. Inspect the dataset

```r
head(experiment)

str(experiment)

summary(experiment)

table(experiment$Treatment)
```

### Step 3. Calculate descriptive statistics

```r
aggregate(

  Cell_Viability ~ Treatment,

  data = experiment,

  FUN = mean

)
```

Calculate standard deviations:

```r
aggregate(

  Cell_Viability ~ Treatment,

  data = experiment,

  FUN = sd

)
```

### Step 4. Visualise the groups

```r
library(ggplot2)

ggplot(
  experiment,
  aes(
    x = Treatment,
    y = Cell_Viability
  )
) +

  geom_boxplot() +

  geom_jitter(
    width = 0.1
  ) +

  theme_classic()
```

### Step 5. Fit an ANOVA model

```r
experiment_model <- aov(

  Cell_Viability ~ Treatment,

  data = experiment

)
```

### Step 6. Examine the ANOVA results

```r
summary(experiment_model)
```

### Step 7. Perform pairwise comparisons

```r
TukeyHSD(
  experiment_model
)
```

### Step 8. Fit a linear model

```r
linear_model <- lm(

  Cell_Viability ~ Treatment,

  data = experiment

)
```

### Step 9. Examine the model

```r
summary(linear_model)

confint(linear_model)
```

### Step 10. Check model diagnostics

```r
par(mfrow = c(2, 2))

plot(linear_model)

par(mfrow = c(1, 1))
```

### Step 11. Interpret the results

Consider the following questions:

- Which treatment group has the highest mean cell viability?
- Is there evidence of a difference among the treatment groups?
- Which pairwise comparisons are statistically significant?
- What is the estimated difference between each treatment and the reference group?
- Are the model assumptions reasonably satisfied?
- Does the observed effect appear biologically meaningful?

**Important:** The dataset is simulated for learning. It does not represent a real biological experiment.

---

## 19. Common mistakes and troubleshooting

| Problem | Possible reason | Solution |
|---|---|---|
| Incorrect statistical test | Experimental design not considered | Identify whether observations are independent, paired or repeated |
| Very small p-value | Pseudoreplication or large sample size | Check the independent experimental unit |
| Model coefficients difficult to interpret | Reference category not understood | Inspect factor levels and contrasts |
| Significant ANOVA but unclear group differences | ANOVA only tests the overall group effect | Use suitable post-hoc comparisons |
| Non-random residual pattern | Possible model misspecification | Examine transformations or alternative models |
| Unequal residual variance | Heteroscedasticity | Consider an appropriate alternative model |
| Correlated repeated observations | Independence assumption violated | Consider mixed-effects models |
| Many significant genes | Multiple testing not accounted for | Apply an appropriate correction |
| Wide confidence intervals | Limited precision or sample size | Examine study design and uncertainty |

---

## 20. Best practices for biological experimental analysis

1. Define the research question before choosing a statistical test.
2. Identify the true biological experimental unit.
3. Distinguish biological and technical replicates.
4. Avoid pseudoreplication.
5. Include suitable control groups.
6. Randomise samples where possible.
7. Balance experimental groups across batches.
8. Record relevant metadata.
9. Identify potential confounding variables.
10. Select statistical methods according to the experimental design.
11. Check model assumptions.
12. Report effect sizes and confidence intervals where appropriate.
13. Correct for multiple testing when performing many statistical tests.
14. Consider biological importance alongside statistical significance.
15. Record the analysis code and software versions.
16. Report exclusions and missing data transparently.

---

## 21. Key takeaways

- Experimental design determines how reliably a biological question can be investigated.
- Biological replicates represent independent biological units.
- Technical replicates measure repeated observations of the same material.
- Pseudoreplication occurs when dependent observations are treated as independent.
- Linear regression examines relationships between explanatory and response variables.
- Multiple regression includes several explanatory variables.
- ANOVA compares group means.
- Two-way ANOVA can investigate interactions between two factors.
- Model assumptions should be evaluated.
- Confidence intervals describe uncertainty around estimates.
- Multiple-testing correction is essential in high-dimensional analyses.
- Mixed-effects models can account for grouped and repeated observations.
- Statistical significance does not automatically indicate biological importance.

---

## 22. Useful documentation and references

- R statistical modelling: https://stat.ethz.ch/R-manual/R-devel/library/stats/html/00Index.html
- `lm()`: https://stat.ethz.ch/R-manual/R-devel/library/stats/html/lm.html
- `aov()`: https://stat.ethz.ch/R-manual/R-devel/library/stats/html/aov.html
- `TukeyHSD()`: https://stat.ethz.ch/R-manual/R-devel/library/stats/html/TukeyHSD.html
- lme4: https://cran.r-project.org/package=lme4
- R documentation: https://www.r-project.org/

---
