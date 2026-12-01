
# 07. Statistical Analysis Fundamentals in R

## 1. Learning Objectives

By the end of this chapter, you should be able to:

- Understand the role of statistics in biological research.
- Distinguish between descriptive and inferential statistics.
- Calculate mean, median, mode, variance and standard deviation.
- Understand distributions and sampling.
- Distinguish between population and sample.
- Understand the null and alternative hypotheses.
- Interpret p-values and significance levels.
- Understand confidence intervals.
- Perform common statistical tests in R.
- Compare two experimental groups.
- Understand correlation and regression.
- Interpret statistical outputs in a biological context.
- Recognise the limitations of common statistical tests.

---

## 2. Introduction to Statistics in Biological Research

Statistics is the branch of mathematics concerned with collecting, organising, analysing and interpreting data.

Biological experiments generate measurements that often vary between samples.

For example, gene-expression measurements may differ because of:

- Biological variation between individuals.
- Differences between experimental conditions.
- Technical variation.
- Sample preparation.
- Measurement limitations.
- Experimental errors.

Statistics helps researchers understand this variation and evaluate whether observed patterns are consistent with a biological effect.

### 2.1 Example: Comparing Gene Expression

Imagine an experiment investigating whether a treatment changes LAMA3 expression.

Expression measurements:

| Sample | Control | Treated |
|---|---:|---:|
| 1 | 100 | 150 |
| 2 | 110 | 160 |
| 3 | 95 | 155 |
| 4 | 105 | 165 |
| 5 | 90 | 170 |

Questions we may investigate:

- Is average expression different between the groups?
- How much variation exists within each group?
- Is the observed difference statistically significant?
- How large is the difference?
- How uncertain is our estimate?

Statistics provides methods to answer these questions.

**Important:** These are artificial measurements for learning statistical concepts, not experimental results.

---

## 3. Types of Statistics

Statistics is commonly divided into two major categories.

### 3.1 Descriptive Statistics

Descriptive statistics summarise and describe the characteristics of a dataset.

Examples include:

- Mean.
- Median.
- Mode.
- Minimum and maximum.
- Range.
- Variance.
- Standard deviation.
- Quartiles.

Example:

```r
expression <- c(100, 110, 95, 105, 90)

mean(expression)

median(expression)

min(expression)

max(expression)
```

These functions describe the measurements but do not establish whether a treatment caused a change.

### 3.2 Inferential Statistics

Inferential statistics uses sample data to draw conclusions about a larger population.

Examples include:

- Hypothesis testing.
- Confidence intervals.
- t-tests.
- Analysis of variance.
- Correlation tests.
- Regression analysis.

In biological research, inferential statistics can help evaluate whether observed differences are compatible with a specified null hypothesis.

---

## 4. Population and Sample

Understanding population and sample is essential for interpreting biological experiments.

### 4.1 Population

A population refers to the complete group of individuals or observations that a research question concerns.

Example:

All embryos belonging to a defined experimental population.

### 4.2 Sample

A sample is a smaller subset selected from the population.

Example:

Ten embryos collected for an experiment.

### 4.3 Why Sampling Matters

Researchers usually cannot measure every member of a population.

Instead, they collect samples and use statistical methods to estimate population characteristics.

A sample should be:

- Relevant to the research question.
- Collected using an appropriate experimental design.
- Sufficiently large for the intended analysis.
- Representative of the population where possible.
- Independent where the statistical method requires independence.

### 4.4 Biological and Technical Replicates

**Biological replicates**

Independent biological units representing biological variation.

Examples:

- Different animals.
- Different patients.
- Independent cell culture experiments.
- Independent embryo samples, when embryos are the appropriate experimental units.

**Technical replicates**

Repeated measurements of the same biological material.

Examples:

- Repeated qPCR measurements from the same cDNA sample.
- Repeated measurements of the same protein sample.

Technical replicates help assess measurement precision but do not automatically increase the number of independent biological replicates.

**Important:** Treating technical replicates as independent biological observations can lead to pseudoreplication and misleading statistical conclusions.

---

## 5. Measures of Central Tendency

Measures of central tendency describe the centre of a dataset.

The three common measures are:

1. Mean.
2. Median.
3. Mode.

### 5.1 Mean

The mean is the arithmetic average.

Formula:

\[
\bar{x} = \frac{\sum x_i}{n}
\]

Where:

- \(x_i\) represents each observation.
- \(n\) represents the number of observations.

Example:

```r
expression <- c(100, 110, 95, 105, 90)

mean(expression)
```

Expected output:

```text
100
```

The average expression is 100.

### 5.2 Median

The median is the middle value after observations are arranged in ascending order.

```r
median(expression)
```

Expected output:

```text
100
```

For an even number of observations, the median is the average of the two middle values.

```r
median(c(10, 20, 30, 40))
```

Expected output:

```text
25
```

### 5.3 Mode

The mode is the most frequently occurring value.

Base R does not provide a direct statistical mode function. The `mode()` function in R reports an object's storage type, not its most frequent value.

We can calculate the statistical mode using:

```r
expression <- c(10, 20, 20, 30, 40, 20, 50)

frequency <- table(expression)

names(frequency)[
    frequency == max(frequency)
]
```

Expected output:

```text
"20"
```

The mode is 20.

A dataset can have more than one mode or no unique mode.

### 5.4 Compare Mean and Median

```r
expression <- c(10, 12, 15, 18, 20, 100)

mean(expression)

median(expression)
```

The value 100 is much higher than the other observations.

This affects the mean more strongly than the median.

**Interpretation:** The median can be a more representative measure of the centre when data are strongly skewed or contain extreme observations.

---

## 6. Measures of Dispersion

Dispersion describes how spread out observations are.

Two datasets can have the same mean but very different variability.

### 6.1 Range

Range is the difference between the maximum and minimum values.

\[
\text{Range} = \text{Maximum} - \text{Minimum}
\]

```r
expression <- c(100, 110, 95, 105, 90)

range(expression)

diff(range(expression))
```

Expected output of `diff(range(expression))`:

```text
20
```

### 6.2 Variance

Variance measures how much observations vary around the mean.

Sample variance:

\[
s^2 = \frac{\sum (x_i-\bar{x})^2}{n-1}
\]

In R:

```r
var(expression)
```

R's `var()` function calculates sample variance using \(n-1\) in the denominator.

### 6.3 Standard Deviation

Standard deviation measures the spread of observations around the mean in the original measurement units.

\[
s = \sqrt{s^2}
\]

In R:

```r
sd(expression)
```

### 6.4 Calculate All Descriptive Statistics

```r
expression <- c(100, 110, 95, 105, 90)

mean(expression)

median(expression)

min(expression)

max(expression)

range(expression)

var(expression)

sd(expression)
```

### 6.5 Compare Two Datasets

```r
group_A <- c(100, 105, 110, 95, 90)

group_B <- c(60, 90, 110, 130, 110)

mean(group_A)

mean(group_B)

sd(group_A)

sd(group_B)
```

The two groups have the same mean but different variability.

**Important:** A mean alone does not adequately describe a biological dataset. Always consider the spread and distribution of observations.

---

## 7. Understanding Data Distributions

A probability distribution describes how values are distributed.

Understanding distributions helps determine which statistical methods may be appropriate.

### 7.1 Normal Distribution

A normal distribution is a symmetrical, bell-shaped distribution.

Its characteristics include:

- Mean and median are equal.
- Most observations occur near the centre.
- Fewer observations occur far from the centre.
- The distribution is symmetrical.

The normal distribution is also called the Gaussian distribution.

### 7.2 Generate Normally Distributed Data

Use `rnorm()`.

```r
set.seed(123)

normal_data <- rnorm(
    n = 1000,
    mean = 100,
    sd = 15
)
```

Arguments:

- `n`: number of observations.
- `mean`: expected mean.
- `sd`: standard deviation.

`set.seed()` makes the random example reproducible.

### 7.3 Visualise the Normal Distribution

```r
hist(
    normal_data,
    probability = TRUE,
    main = "Normal Distribution",
    xlab = "Value"
)

curve(
    dnorm(
        x,
        mean = 100,
        sd = 15
    ),
    add = TRUE
)
```

The histogram displays simulated observations, while the curve represents the theoretical normal density.

### 7.4 Other Common Distributions

| Distribution | Description | Example application |
|---|---|---|
| Normal | Symmetrical continuous distribution | Some measurement errors |
| Binomial | Number of successes in fixed trials | Success/failure outcomes |
| Poisson | Counts of events in a defined interval | Count-based event modelling |
| Negative binomial | Overdispersed count distribution | RNA-seq count modelling |
| Uniform | Equal probability over an interval | Simulated random values |

RNA-seq raw counts commonly show overdispersion relative to a simple Poisson model. Negative binomial models are therefore widely used in bulk RNA-seq differential expression methods.

### 7.5 Generate a Poisson Distribution

```r
poisson_data <- rpois(
    n = 1000,
    lambda = 5
)

hist(
    poisson_data,
    main = "Poisson Distribution",
    xlab = "Count"
)
```

### 7.6 Generate a Binomial Distribution

```r
binomial_data <- rbinom(
    n = 1000,
    size = 10,
    prob = 0.5
)

hist(
    binomial_data,
    main = "Binomial Distribution",
    xlab = "Number of Successes"
)
```

---

## 8. Sampling and Random Numbers

Sampling is the process of selecting observations from a population.

R provides several functions for generating random samples.

### 8.1 Generate Random Numbers

```r
set.seed(123)

sample_values <- rnorm(
    n = 10,
    mean = 50,
    sd = 10
)

print(sample_values)
```

### 8.2 Randomly Select Observations

```r
sample(
    1:100,
    size = 10
)
```

This selects 10 values from 1 to 100 without replacement by default.

### 8.3 Sample With Replacement

```r
sample(
    1:10,
    size = 20,
    replace = TRUE
)
```

With replacement, the same value can be selected more than once.

### 8.4 Understand Reproducibility

```r
set.seed(123)

sample(1:100, 5)
```

Running the same code again with the same seed and sampling procedure produces the same result.

This is important when generating simulated data or performing reproducible computational analyses.

---

## 9. Introduction to Hypothesis Testing

Hypothesis testing is a statistical method used to evaluate evidence against a specified null hypothesis.

It is commonly used when comparing experimental groups.

### 9.1 Null Hypothesis

The null hypothesis, written as \(H_0\), represents the hypothesis being tested.

Example:

There is no difference in mean LAMA3 expression between the control and treated groups.

\[
H_0: \mu_{\text{control}} =
\mu_{\text{treated}}
\]

### 9.2 Alternative Hypothesis

The alternative hypothesis, written as \(H_1\) or \(H_A\), represents a difference or effect that is inconsistent with the null hypothesis.

For a two-sided comparison:

\[
H_1: \mu_{\text{control}} \neq
\mu_{\text{treated}}
\]

### 9.3 One-Sided and Two-Sided Tests

**Two-sided test**

Tests whether a difference exists in either direction.

Example:

Treated expression differs from control expression.

**One-sided test**

Tests for a difference in one specified direction.

Example:

Treated expression is greater than control expression.

The direction must be scientifically justified and specified before examining the results.

### 9.4 Significance Level

The significance level is represented by alpha (\(\alpha\)).

A commonly used value is:

\[
\alpha = 0.05
\]

This is the threshold used to define statistical significance under a particular testing procedure.

### 9.5 Understanding P-values

A p-value is the probability, assuming the null hypothesis and statistical model are correct, of obtaining a test statistic at least as extreme as the observed one.

For example:

- p = 0.20: the result is not statistically significant at 0.05.
- p = 0.04: the result is statistically significant at 0.05.
- p = 0.001: the result is statistically significant at 0.05.

**Important:**

A p-value does not tell us:

- The probability that the null hypothesis is true.
- The probability that the result occurred purely by chance.
- The size of the biological effect.
- Whether the result is biologically important.

Statistical significance and biological significance are different concepts.

---

## 10. Confidence Intervals

A confidence interval provides a range of plausible values for an unknown population parameter under a specified statistical procedure.

A 95% confidence interval is often used in biological research.

In repeated sampling, 95% of intervals constructed using the same valid procedure would contain the true parameter.

### 10.1 Calculate a Confidence Interval Using a t-test

```r
expression <- c(100, 110, 95, 105, 90)

t.test(expression)
```

By default, `t.test()` performs a one-sample t-test against a population mean of zero.

The output includes:

- Test statistic.
- Degrees of freedom.
- P-value.
- Confidence interval.
- Estimated mean.

### 10.2 Understand the Confidence Interval

A confidence interval provides information about the uncertainty of an estimate.

A narrow interval generally indicates greater precision than a wide interval, assuming the same parameter and valid analysis.

A confidence interval should always be interpreted in the context of the study design and statistical assumptions.

---

## 11. Comparing Two Experimental Groups

One common objective in biological research is to compare measurements between two groups.

R provides several statistical tests for this purpose.

### 11.1 Create a Practice Dataset

```r
control <- c(
    100, 110, 95, 105, 90
)

treated <- c(
    150, 160, 155, 165, 170
)
```

### 11.2 Calculate Group Means

```r
mean(control)

mean(treated)
```

### 11.3 Calculate Group Standard Deviations

```r
sd(control)

sd(treated)
```

### 11.4 Calculate the Difference Between Means

```r
mean(treated) - mean(control)
```

This gives the observed difference between the group means.

---

## 12. Independent Two-Sample t-test

A t-test is used to compare means under specified statistical assumptions.

An independent two-sample t-test is appropriate when comparing two independent groups with numerical measurements.

### 12.1 Perform a Welch Two-Sample t-test

```r
t.test(
    treated,
    control
)
```

R uses Welch's two-sample t-test by default.

Welch's test does not require the two population variances to be equal.

### 12.2 Specify the Alternative Hypothesis

Two-sided test:

```r
t.test(
    treated,
    control,
    alternative = "two.sided"
)
```

Treated greater than control:

```r
t.test(
    treated,
    control,
    alternative = "greater"
)
```

### 12.3 Understand the Output

The test output includes:

- t-statistic.
- Degrees of freedom.
- P-value.
- Confidence interval.
- Estimated group means.

Interpretation should consider the effect size, uncertainty, study design and assumptions, not just the p-value.

### 12.4 Equal-Variance t-test

If equal population variances are scientifically justified, the pooled two-sample t-test can be performed using:

```r
t.test(
    treated,
    control,
    var.equal = TRUE
)
```

Do not automatically assume equal variances.

### 12.5 When to Use an Independent t-test

Use an independent t-test when:

- The two groups contain independent observations.
- The outcome is numerical.
- The observations are appropriately sampled.
- The distributional assumptions are sufficiently reasonable for the test.

For very small samples, normality and unusual observations deserve particular attention.

---

## 13. Paired t-test

A paired t-test is used when two measurements are related or matched.

Examples:

- Measurements before and after treatment in the same individual.
- Measurements from matched experimental units.
- Repeated measurements from the same biological sample.

### 13.1 Create Paired Data

```r
before <- c(
    100, 110, 95, 105, 90
)

after <- c(
    120, 130, 115, 125, 110
)
```

### 13.2 Perform a Paired t-test

```r
t.test(
    after,
    before,
    paired = TRUE
)
```

### 13.3 Understand the Difference

An independent t-test assumes the groups contain independent observations.

A paired t-test evaluates the differences within matched pairs.

The key assumption for a paired t-test concerns the distribution of the within-pair differences.

**Important:** Do not use a paired test simply because the two groups have the same number of observations. There must be a genuine pairing or matching structure.

---

## 14. One-Sample t-test

A one-sample t-test compares the sample mean with a specified reference value.

Example:

Test whether the average measurement differs from 100.

```r
expression <- c(
    105, 110, 95, 115, 100
)

t.test(
    expression,
    mu = 100
)
```

Here:

- `expression` contains the observations.
- `mu = 100` specifies the reference mean.

The test evaluates whether the sample provides evidence that the population mean differs from 100.

---

## 15. Non-Parametric Tests

Non-parametric tests are statistical methods that do not rely on the same distributional assumptions as classical parametric tests.

They are useful in certain situations involving skewed data, ordinal measurements or small samples.

However, they still have assumptions and do not automatically solve every problem with non-normal data.

### 15.1 Wilcoxon Rank-Sum Test

The Wilcoxon rank-sum test is commonly used to compare two independent groups.

It is also known as the Mann–Whitney U test.

```r
wilcox.test(
    treated,
    control
)
```

It compares the distributions of the two groups using ranks.

It should not automatically be interpreted as a test of medians unless additional distributional assumptions are appropriate.

### 15.2 Wilcoxon Signed-Rank Test

This test is used for paired observations.

```r
wilcox.test(
    after,
    before,
    paired = TRUE
)
```

It evaluates the paired differences using ranks.

### 15.3 Compare Common Tests

| Statistical test | Application |
|---|---|
| One-sample t-test | Compare one sample mean with a reference |
| Independent t-test | Compare two independent group means |
| Paired t-test | Compare two related measurements |
| Wilcoxon rank-sum | Compare two independent groups using ranks |
| Wilcoxon signed-rank | Compare paired observations using ranks |

The choice of test depends on the experimental design, outcome type and assumptions.

---

## 16. Analysis of Variance (ANOVA)

Analysis of variance (ANOVA) is used to compare means across multiple groups.

A one-way ANOVA evaluates whether there is evidence that at least one group mean differs from the others.

### 16.1 Create a Three-Group Dataset

```r
control <- c(100, 110, 105, 95, 100)

low_dose <- c(120, 125, 130, 115, 120)

high_dose <- c(150, 160, 155, 165, 150)
```

### 16.2 Combine the Data

```r
expression <- c(
    control,
    low_dose,
    high_dose
)

condition <- factor(
    rep(
        c(
            "Control",
            "Low_Dose",
            "High_Dose"
        ),
        each = 5
    )
)

anova_data <- data.frame(
    condition,
    expression
)

print(anova_data)
```

### 16.3 Perform One-Way ANOVA

```r
anova_model <- aov(
    expression ~ condition,
    data = anova_data
)

summary(anova_model)
```

### 16.4 Interpret the ANOVA Result

The ANOVA output includes:

- Degrees of freedom.
- Sum of squares.
- Mean squares.
- F-statistic.
- P-value.

A statistically significant result suggests that not all group means are equal.

It does not identify which specific groups differ.

### 16.5 Perform Post-Hoc Comparisons

Use Tukey's Honest Significant Difference test.

```r
TukeyHSD(anova_model)
```

This performs pairwise comparisons while controlling the family-wise error rate under the procedure's assumptions.

### 16.6 Visualise the Groups

```r
boxplot(
    expression ~ condition,
    data = anova_data,
    main = "Expression Across Experimental Groups",
    xlab = "Condition",
    ylab = "Expression"
)
```

### 16.7 Important ANOVA Assumptions

Common assumptions include:

- Independent observations.
- Approximately normally distributed model residuals.
- Similar residual variances across groups.

The experimental design and residual diagnostics should be considered before interpreting ANOVA results.

---

## 17. Correlation Analysis

Correlation measures the strength and direction of association between two variables.

### 17.1 Pearson Correlation

Pearson correlation measures linear association between numerical variables.

Its coefficient ranges from -1 to +1.

| Correlation | Interpretation |
|---|---|
| +1 | Perfect positive linear association |
| 0 | No linear association |
| -1 | Perfect negative linear association |

Example:

```r
gene_A <- c(10, 20, 30, 40, 50)

gene_B <- c(15, 25, 35, 45, 55)

cor(
    gene_A,
    gene_B,
    method = "pearson"
)
```

### 17.2 Perform a Pearson Correlation Test

```r
cor.test(
    gene_A,
    gene_B,
    method = "pearson"
)
```

The output includes:

- Correlation estimate.
- Test statistic.
- P-value.
- Confidence interval.

### 17.3 Spearman Correlation

Spearman correlation measures the strength of a monotonic relationship using ranks.

```r
cor.test(
    gene_A,
    gene_B,
    method = "spearman"
)
```

It is useful when a relationship is monotonic but not necessarily linear.

### 17.4 Kendall Correlation

```r
cor.test(
    gene_A,
    gene_B,
    method = "kendall"
)
```

Kendall correlation is another rank-based measure of association.

### 17.5 Correlation in Gene-Expression Analysis

Researchers may investigate whether expression of two genes is associated across samples.

For example:

- Gene A expression increases alongside Gene B expression.
- Gene A expression decreases as Gene B expression increases.
- No clear association is observed.

However, correlation does not demonstrate that one gene regulates the other.

Potential confounders, sample composition and experimental conditions can influence observed correlations.

---

## 18. Linear Regression

Linear regression models the relationship between a numerical outcome and one or more explanatory variables.

### 18.1 Simple Linear Regression

The general equation is:

\[
Y = \beta_0 + \beta_1X + \epsilon
\]

Where:

- \(Y\) is the outcome variable.
- \(X\) is the explanatory variable.
- \(\beta_0\) is the intercept.
- \(\beta_1\) is the slope.
- \(\epsilon\) represents residual variation.

### 18.2 Create Practice Data

```r
developmental_time <- c(
    0, 2, 4, 6, 8, 10
)

gene_expression <- c(
    10, 15, 22, 30, 38, 45
)

development_data <- data.frame(
    time = developmental_time,
    expression = gene_expression
)
```

### 18.3 Fit a Linear Model

```r
model <- lm(
    expression ~ time,
    data = development_data
)

summary(model)
```

### 18.4 Understand the Output

The `summary()` function provides:

- Regression coefficients.
- Standard errors.
- t-statistics.
- P-values.
- Residual standard error.
- R-squared.
- Adjusted R-squared.
- Overall model F-statistic.

### 18.5 Extract Regression Coefficients

```r
coef(model)
```

### 18.6 Predict Expression

```r
predict(
    model,
    newdata = data.frame(
        time = c(12, 14)
    )
)
```

This estimates expression values at the specified time points using the fitted linear model.

These are model-based predictions, not experimentally observed values.

### 18.7 Visualise the Regression

```r
plot(
    development_data$time,
    development_data$expression,
    xlab = "Developmental Time",
    ylab = "Gene Expression",
    main = "Linear Regression"
)

abline(
    model,
    lwd = 2
)
```

### 18.8 Important Regression Assumptions

Common assumptions for ordinary least-squares linear regression include:

- Linear relationship between predictors and expected outcome.
- Independent errors.
- Approximately constant residual variance.
- Residuals approximately normally distributed for conventional small-sample inference.

Check model diagnostics rather than relying only on the regression summary.

---

## 19. Statistical Significance and Multiple Testing

In biological research, many statistical tests may be performed simultaneously.

For example, an RNA-seq experiment may test thousands of genes.

Testing thousands of hypotheses increases the chance of obtaining false-positive results.

### 19.1 Multiple Testing Problem

Suppose 10,000 genes are tested using a significance threshold of 0.05.

If all null hypotheses were true and the tests were valid, approximately 5% of tests could be expected to produce p-values below 0.05 by chance.

That would be approximately 500 nominally significant results.

This is why multiple-testing correction is important.

### 19.2 Bonferroni Correction

The Bonferroni correction adjusts the significance threshold according to the number of tests.

\[
\alpha_{\text{adjusted}} =
\frac{\alpha}{m}
\]

Where:

- \(\alpha\) is the original significance level.
- \(m\) is the number of tests.

Example:

```r
p_values <- c(
    0.001,
    0.01,
    0.03,
    0.04,
    0.20
)

p.adjust(
    p_values,
    method = "bonferroni"
)
```

Bonferroni controls the family-wise error rate but can be conservative when many tests are performed.

### 19.3 Benjamini-Hochberg Correction

The Benjamini-Hochberg method controls the false discovery rate (FDR).

```r
p.adjust(
    p_values,
    method = "BH"
)
```

This method is widely used in genomics because it offers a practical approach to controlling false discoveries across many simultaneous tests.

### 19.4 Other Multiple-Testing Methods

```r
p.adjust(
    p_values,
    method = "holm"
)

p.adjust(
    p_values,
    method = "BY"
)
```

Common methods:

| Method | Purpose |
|---|---|
| Bonferroni | Controls family-wise error rate |
| Holm | Stepwise family-wise error correction |
| BH | Controls false discovery rate under its assumptions |
| BY | Controls false discovery rate under more general dependence conditions |

### 19.5 P-value Versus Adjusted P-value

| Measure | Meaning |
|---|---|
| p-value | Result from an individual statistical test |
| Adjusted p-value | P-value modified to account for multiple testing |
| FDR | Expected proportion of false discoveries among rejected hypotheses, under the procedure's framework |

For RNA-seq differential expression, adjusted p-values are generally more appropriate than uncorrected p-values when interpreting thousands of gene-level tests.

---

## 20. Statistical Analysis of Biological Data: Practical Exercise

We will combine descriptive statistics, visualisation and hypothesis testing.

### 20.1 Create a Dataset

```r
gene_expression <- data.frame(
    condition = rep(
        c("Control", "Treated"),
        each = 6
    ),
    expression = c(
        100, 110, 95, 105, 90, 100,
        150, 160, 155, 165, 170, 160
    )
)

print(gene_expression)
```

### 20.2 Calculate Descriptive Statistics

```r
aggregate(
    expression ~ condition,
    data = gene_expression,
    FUN = mean
)
```

Calculate standard deviation:

```r
aggregate(
    expression ~ condition,
    data = gene_expression,
    FUN = sd
)
```

### 20.3 Visualise the Data

```r
boxplot(
    expression ~ condition,
    data = gene_expression,
    main = "Gene Expression Comparison",
    xlab = "Condition",
    ylab = "Expression"
)
```

### 20.4 Perform a Statistical Test

```r
t.test(
    expression ~ condition,
    data = gene_expression
)
```

This performs a Welch two-sample t-test by default.

### 20.5 Interpret the Result

Consider:

1. Which group has the higher mean?
2. How large is the observed difference?
3. What is the p-value?
4. What is the confidence interval?
5. Is the result statistically significant at the chosen threshold?
6. Are the test assumptions reasonable?
7. Is the observed difference biologically meaningful?

Do not interpret the p-value in isolation.

### 20.6 Important Limitation

This example uses a small artificial dataset.

A real gene-expression experiment requires appropriate biological replication, experimental design, data normalisation and a statistical method suited to the measurement type.

For RNA-seq raw counts, a standard t-test on unprocessed counts is generally not an appropriate substitute for a dedicated differential-expression workflow.

---

## 21. Common Errors and Troubleshooting

### 21.1 Missing Values in Statistical Tests

Example:

```r
expression <- c(100, 110, NA, 105, 90)

mean(expression)
```

The result is `NA`.

Inspect missing values:

```r
is.na(expression)

sum(is.na(expression))
```

Calculate the mean after excluding missing values:

```r
mean(
    expression,
    na.rm = TRUE
)
```

For statistical tests, understand how missing observations are handled before interpreting the result.

### 21.2 Insufficient Observations

Some statistical tests require a minimum number of observations.

Check:

```r
length(control)

length(treated)
```

Very small samples can produce unstable estimates and limited statistical power.

### 21.3 Incorrect Paired Test

A paired test requires genuinely matched observations.

Check the experimental design before using:

```r
t.test(
    treated,
    control,
    paired = TRUE
)
```

### 21.4 Incorrect Data Type

Check:

```r
class(expression)

str(expression)
```

Convert data only when the values genuinely represent numerical measurements.

### 21.5 Correlation Cannot Be Calculated

Possible causes include:

- Missing values.
- Constant variables.
- Non-numerical values.
- Too few complete observations.

Check:

```r
summary(gene_A)

summary(gene_B)

sd(gene_A)

sd(gene_B)
```

### 21.6 Misinterpreting a Non-Significant Result

A non-significant result does not prove that there is no biological effect.

It may reflect:

- A genuinely small effect.
- High biological variability.
- Insufficient sample size.
- Measurement limitations.
- Low statistical power.

Interpret the effect estimate and confidence interval alongside the p-value.

---

## 22. Best Practices

1. Understand the experimental design before choosing a statistical test.
2. Identify the correct biological experimental unit.
3. Distinguish biological replicates from technical replicates.
4. Inspect distributions and potential outliers.
5. Report descriptive statistics alongside inferential statistics.
6. Check assumptions appropriate to the chosen method.
7. Report effect sizes and confidence intervals where appropriate.
8. Do not interpret p-values as probabilities that hypotheses are true.
9. Apply multiple-testing correction when conducting many simultaneous tests.
10. Distinguish statistical significance from biological significance.
11. Do not remove observations solely because they affect statistical significance.
12. Document all statistical methods and parameters.
13. Consider the limitations of small sample sizes.
14. Use statistical methods appropriate for the data type.
15. Keep the analysis reproducible.

---

## 23. Key Takeaways

- Descriptive statistics summarise datasets.
- Inferential statistics helps evaluate evidence about populations.
- Mean and median describe central tendency.
- Variance and standard deviation describe variability.
- Distributions help guide statistical modelling.
- Biological replicates represent independent biological variation.
- Technical replicates do not automatically count as independent biological samples.
- Hypothesis testing evaluates evidence against a null hypothesis.
- A p-value does not measure biological importance.
- Confidence intervals describe uncertainty around estimates.
- Independent t-tests compare independent groups.
- Paired t-tests compare matched observations.
- Non-parametric tests use rank-based approaches.
- ANOVA compares means across multiple groups.
- Correlation measures association.
- Regression models relationships between variables.
- Multiple-testing correction is essential in large-scale genomics.
- Adjusted p-values and FDR are widely used in differential-expression analysis.

---

## 24. References and Further Reading

1. R Statistics Documentation: https://stat.ethz.ch/R-manual/R-devel/library/stats/html/00Index.html
2. R Introduction Manual: https://cran.r-project.org/doc/manuals/r-release/R-intro.html
3. R Project: https://www.r-project.org/
4. R for Data Science: https://r4ds.hadley.nz/
5. Bioconductor: https://bioconductor.org/
6. DESeq2 Documentation: https://bioconductor.org/packages/DESeq2/
7. edgeR Documentation: https://bioconductor.org/packages/edgeR/
