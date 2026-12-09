---
title: "TST: Statistical Tests"
---

# TST: Statistical Tests

This is the API documentation for statistical hypothesis tests.

:::{note}
The corresponding auto-documentation for the module can be found [here](../src/fsml_tst.rst).
:::

## Student t-test (1 sample)

### `fsml_ttest_1sample`

#### Description
The 1-sample t-test determines if the sample mean has the value specified in the null hypothesis.

The null hypothesis {math}`H_{0}` and alternative hypothesis {math}`H_{1}` can be written as:
{math}`H_{0}`: {math}`\bar{x}  =  \mu_0`, and {math}`H_{1}`: {math}`\bar{x} \neq \mu_0`

The optional argument `h1` lets you specify your alternative hypothesis further as "greater than" (`h1 = "gt"`), "less than" (`h1 = "lt"`), or "two-sided" (`h1 = "two"`).

The test statstic {math}`t` is calculated as follows:
$$ t = \frac{\bar{x} - \mu_0}{s / \sqrt{n}}$$
where {math}`x` (`x`) are sample observations,
{math}`\bar{x}` is the sample mean,
{math}`s` is the sample standard deviation,
{math}`n` is the sample size, and
{math}`\mu_0` (`mu0`) is the population mean (null hypothesis expected value).

The procedure computes the test statistic {math}`t` (`t`),
the degrees of freedom `df` ({math}`\nu = n - 1`), and
the p-value (`p`).

#### Syntax
`call fsml_ttest_1sample(x, mu0, t, df, p [, h1])`

#### Parameters
`x`: A rank-1 array of type `real`.

`mu0`: A scalar of type `real`.

`h1`: An optional argument and `character` string. If passed, it must be one of the following: *"lt"*, *"gt"*, or *"two"*. If not passed, it will default to *"two"*.

Invalid argument values will result in the return of a sentinel value.

#### Returns
`t`: A scalar of the same type as `x`.

`df`: A scalar of the same type as `x`.

`p`: A scalar of the same type as `x`.


## Paired sample t-test

### `fsml_ttest_paired`

#### Description
The paired sample t-test (or dependent sample t-test) determines if
the mean difference between two sample sets are zero.
It is mathematically equivalent to the 1-sample t-test conducted
on the difference vector {math}`d` with {math}`\mu_0 = 0`.

The null hypothesis {math}`H_{0}` and alternative hypothesis {math}`H_{1}` can be written as:
{math}`H_{0}`: {math}`\bar{d}  =  0`, and {math}`H_{1}`: {math}`\bar{d} \neq 0`

The optional argument `h1` lets you specify your alternative hypothesis further as "greater than" (`h1 = "gt"`), "less than" (`h1 = "lt"`), or "two-sided" (`h1 = "two"`).

The test statstic {math}`t` is calculated as follows:
$$ t = \frac{\bar{d} - 0}{s_d / \sqrt{n}}$$
where {math}`\bar{d}` is the mean of the differences between the sample sets (`x1` and `x2`),
{math}`s_d` is the standard deviation of the differences, and
{math}`n` is the number of paired samples.

The procedure computes the test statistic {math}`t` (`t`),
the degrees of freedom `df` ({math}`\nu = n - 1`), and
the p-value (`p`).

#### Syntax
`call fsml_ttest_paired(x1, x2, t, df, p [, h1])`

#### Parameters
`x1`: A rank-1 array of type `real`. It must be the same size as `x2`.

`x2`: A rank-1 array of type `real`. It must be the same size as `x1`.

`h1`: An optional argument and `character` string. If passed, it must be one of the following: *"lt"*, *"gt"*, or *"two"*. If not passed, it will default to *"two"*.

Invalid argument values will result in the return of a sentinel value.

#### Returns
`t`: A scalar of the same type as `x`.

`df`: A scalar of the same type as `x`.

`p`: A scalar of the same type as `x`.


## Pooled and Welch's t-test (2 sample)

### `fsml_ttest_2sample`

#### Description
The 2-sample t-test determines if two population means {math}`\mu_1` and {math}`\mu_2` are the same.
The procedure handles 2-sample t-tests for equal variances and Welch's t-tests for unequal variances.

The null hypothesis {math}`H_{0}` and alternative hypothesis {math}`H_{1}` can be written as:
{math}`H_{0}`: {math}`\mu_1 \ = \mu_2`, and {math}`H_{1}`: {math}`\mu_1 \ \neq \mu_2`

The optional argument `h1` lets you specify your alternative hypothesis further as "greater than" (`h1 = "gt"`), "less than" (`h1 = "lt"`), or "two-sided" (`h1 = "two"`).

The procedure computes the test statistic {math}`t` (`t`),
the degrees of freedom {math}`\nu` (`df`), and
the p-value (`p`).

The procedure defaults to Welch's t-test for unequal variances (`eq_var = .false.`) if not specified differently.
In this case, the test statstic {math}`t` (`t`) is calculated as follows:
$$t = \frac{\bar{x}_1 - \bar{x}_2}{\sqrt{\frac{s^2_1}{n_1} + \frac{s^2_2}{n_2} }} $$
where {math}`\bar{x}_1` and {math}`\bar{x}_2` are the sample means
{math}`s^2_1` and {math}`s^2_2` are the sample standard deviations, and
{math}`n_1` and {math}`n_1` are the sample sizes.

The degrees of freedom {math}`\nu` (`df`) is approximated with the Welch–Satterthwaite equation:
$$ \nu = \frac{\left( \frac{s_1^2}{n_1} + \frac{s_2^2}{n_2} \right)^2} {\frac{\left( \frac{s_1^2}{n_1} \right)^2}{n_1 - 1} + \frac{\left( \frac{s_2^2}{n_2} \right)^2}{n_2 - 1}} $$

If variances are assumed to be equal (`eq_var = .true.`),
the procedure conducts a 2 sample t-test for equal variances, using the pooled standard
deviation {math}`s_p` to calculate the t-statistic:
$$ t = \frac{\bar{x}_1 - \bar{x}_2}{s_p \sqrt{\frac{1}{n_1} + \frac{1}{n_2}}} $$

In case of assumed equal variances, the degrees of freedom (`df`) is calculated as follows:
$$ \nu = n_1 + n_2 - 2 $$

#### Syntax
`call fsml_ttest_2sample(x1, x2, t, df, p [, eq_var, h1])`

#### Parameters
`x1`: A rank-1 array of type `real`.

`x2`: A rank-1 array of type `real`.

`eq_var`: An optional argument of type `logical`. If not passed, it will default to *false*.

`h1`: An optional argument and `character` string. If passed, it must be one of the following: *"lt"*, *"gt"*, or *"two"*. If not passed, it will default to *"two"*.

Invalid argument values will result in the return of a sentinel value.

#### Returns
`t`: A scalar of the same type as `x`.

`df`: A scalar of the same type as `x`.

`p`: A scalar of the same type as `x`.


## Analysis of variance (one way)

### `fsml_anova_1way`

#### Description
The one-way ANOVA (Analysis of Variance) tests whether three or more population means
{math}`\mu_1, \mu_2, \dots, \mu_k` are equal.

The null hypothesis {math}`H_0` and alternative hypothesis {math}`H_1` are defined as:
{math}`H_0`: {math}`\mu_1 = \mu_2 = \cdots = \mu_k`, and
{math}`H_1`: At least one {math}`\mu_j` differs from the others.

The data is passed to the procedure as a rank-2 array `x`, where each column is a group of observations.
The procedure partitions the total variability in the data ( {math}`SS_{total}` ) into
variability between groups ( {math}`SS_{between}`; variability explained by groups ), and
variability within groups ( {math}`SS_{within}`; unexplained or residual variability ), so that
$$ SS_{total} =  SS_{between} + SS_{within} $$

The F-statistic (`f`) is the ratio of the mean sum of squares between groups
to the mean sum of squares within groups:
$$ F = \frac{SS_{between} / (k - 1)}{SS_{within} / (n - k)} $$
where {math}`k` is the number of groups, {math}`n` is the total number of observations,
{math}`SS_{between}` is the sum of squares between groups, and
{math}`SS_{within}` is the sum of squares within groups.

The degrees of freedom are {math}`\nu_1 = k - 1` between groups (`df_b`)
and {math}`\nu_2 = n - k` within groups (`df_w`).

The resulting p-value (`p`) is computed from the F-distribution:
$$ p = P(F_{\nu_1, \nu_2} > F_{observed}) = 1 - \text{CDF}(F_{observed}) $$

The ANOVA makes the assumptions that
a) the groups are independent,
b) the observations within each group are normally distributed, and
c) The variances within groups are equal.

#### Syntax
`call fsml_anova_1way(x, f, df_b, df_w, p)`

#### Parameters
`x`: A rank-2 array of type `real`. It must have at least 2 rows and 2 columns.

Invalid argument values will result in the return of a sentinel value.

#### Returns
`f`: A scalar of the same type as `x`.

`df_b`: A scalar of the same type as `x`.

`df_w`: A scalar of the same type as `x`.

`p`: A scalar of the same type as `x`.


## Wilcoxon signed-rank (1 sample)

### `fsml_signedrank_1sample`

#### Description
The 1-sample Wilcoxon signed rank test is a non-parametric test that
determines if data (`x`) comes from a symmetric population with centre {math}`mu_0` (`mu0`).
It can be regarded as a non-parametric version of the 1-sample t-test.

If the data consists of independent and similarly distributed samples
from distribution {math}`D`, the null hypothesis {math}`H_0` can be expressed as:

{math}`D` is symmetric around {math}`\mu = \mu_0`.

The default alternative hypothesis {math}`H_1` is two-sided and also be
set explicitly (`h1 = "two"`). It can be expressed as:

{math}`D` is symmetric around {math}`\mu \neq \mu_0`

If the alternative hypothesis is set to "greater than" (`h1 = "gt"`), it is:

{math}`D` is symmetric around {math}`\mu > \mu_0`

If the alternative hypothesis is set to "less than" (`h1 = "lt"`), it is:

{math}`D` is symmetric around {math}`\mu < \mu_0`

The test statistic {math}`W` (`w`) is the smaller of the sum of positive and
negative signed ranks:
$$ W = \min \left( \sum_{d_i > 0} R_i, \sum_{d_i < 0} R_i \right) $$

The procedure computes the W statistic (`w`) and the p-value (`p`).

The procedure takes into consideration tied ranks.

#### Syntax
`call fsml_signedrank_1sample(x, mu0, w, p [,h1])`

#### Parameters
`x`: A rank-1 array of type `real`.

`mu0`: A scalar of type `real`.

`h1`: An optional argument and `character` string. If passed, it must be one of the following: *"lt"*, *"gt"*, or *"two"*. If not passed, it will default to *"two"*.

Invalid argument values will result in the return of a sentinel value.

#### Returns
`w`: A scalar of the same type as `x`.

`p`: A scalar of the same type as `x`.


## Wilcoxon signed-rank (paired)

### `fsml_signedrank_paired`

#### Description
The Wilcoxon signed rank test is a non-parametric test that determines
if two related paired samples {math}`x_1` and
{math}`x_2` (`x1` and `x2`) come from the same distribution.
It can be regarded as a non-parametric version of the paired t-test.

The Wilcoxon signed rank test is mathematically equivalent to the
1-sample Wilcoxon signed rank test conducted on the difference vector
{math}`d = x_1 - x_2` with {math}`mu_0` set to zero. Consequently, the
the null hypothesis {math}`H_0`  can be expressed as:

Samples {math}`x_1 - x_2` are symmetric around {math}`\mu = 0`.

The default alternative hypothesis {math}`H_1` is two-sided and also be
set explicitly (`h1 = "two"`). It can be expressed as:

Samples {math}`x_1 - x_2` are symmetric around {math}`\mu \neq 0`

If the alternative hypothesis is set to "greater than" (`h1 = "gt"`), it is:

Samples {math}`x_1 - x_2` are symmetric around {math}`\mu > 0`

If the alternative hypothesis is set to "less than" (`h1 = "lt"`), it is:

Samples {math}`x_1 - x_2` are symmetric around {math}`\mu < 0`

The test statistic {math}`W` (`w`) is the smaller of the sum of positive and
negative signed ranks:
$$ W = \min \left( \sum_{d_i > 0} R_i, \sum_{d_i < 0} R_i \right) $$

The procedure computes the W statistic (`w`) and the p-value (`p`).

The procedure takes into consideration tied ranks.

#### Syntax
`call fsml_signedrank_paired(x1, x2, w, p [,h1])`

#### Parameters
`x1`: A rank-1 array of type `real`. It must be the same size as `x2`.

`x2`: A rank-1 array of type `real`. It must be the same size as `x1`.

`h1`: An optional argument and `character` string. If passed, it must be one of the following: *"lt"*, *"gt"*, or *"two"*. If not passed, it will default to *"two"*.

Invalid argument values will result in the return of a sentinel value.

#### Returns
`w`: A scalar of the same type as `x`.

`p`: A scalar of the same type as `x`.


## Mann–Whitney U rank-sum (2 sample)

### `fsml_ranksum`

#### Description
The ranks sum test (Wilcoxon rank-sum test or Mann–Whitney U test) is a
non-parametric test to determine if two independent samples {math}`x_1` and
{math}`x_2` (`x1` and `x2`) are have the same distribution.
It is the non-parametric equivalent of the 2-sample t-test.

The null hypothesis {math}`H_{0}` and alternative hypothesis {math}`H_{1}` can be written as:
{math}`H_0`: the distributions of {math}`x_1` and {math}`x_2` are equal.
{math}`H_1`: the distributions of {math}`x_1` and {math}`x_2` are not equal.

The Mann–Whitney U statistic is calculated for each sample as follows:
$$ U_i = R_i - \frac{n_i \cdot (n_i + 1)}{2} $$
where {math}`R_i` is the sum of ranks of sample set {math}`i`
and {math}`n_i` is the sample size of sample set {math}`i`.
The final U statistic is:
$$ U = \min(U_1, U_2) $$

The procedure computes the U statistic (`u`) and the p-value (`p`).

The procedure takes into consideration tied ranks.

#### Syntax
`call fsml_ranksum(x1, x2, u, p [,h1])`

#### Parameters
`x1`: A rank-1 array of type `real`.

`x2`: A rank-1 array of type `real`.

`h1`: An optional argument and `character` string. If passed, it must be one of the following: *"lt"*, *"gt"*, or *"two"*. If not passed, it will default to *"two"*.

Invalid argument values will result in the return of a sentinel value.

#### Returns
`u`: A scalar of the same type as `x`.

`p`: A scalar of the same type as `x`.


## Kruskall Wallis H test

### `fsml_kruskalwallis`

#### Description
The Kruskal-Wallis H-test is used to determine whether samples originate from the same
distribution without assuming normality. It is therefore considered a nonparametric
alternative to the one-way ANOVA (Analysis of Variance).

The null hypothesis {math}`H_0` and alternative hypothesis {math}`H_1` are defined as:
{math}`H_0`: The populations have the same distribution (medians are equal), and
{math}`H_1`: At least one population differs from the others.

The data is passed to the procedure as a rank-2 array `x`, where each column is a group of observations.
All values are ranked across the entire dataset, with tied values assigned the average rank.

The Kruskal-Wallis H-statistic (`h`) is computed as:
$$ H = \frac{12}{n(n+1)} \sum_{j=1}^{k} \frac{R_j^2}{n_j} - 3(n+1) $$

where:
- {math}`n` is the total number of observations,
- {math}`k` is the number of groups,
- {math}`n_j` is the number of observations in group {math}`j`, and
- {math}`R_j` is the sum of ranks in group {math}`j`.

The degrees of freedom are:
$$ \nu = k - 1 $$
and returned as `df`.

The p-value (`p`) is computed from the chi-squared distribution:
$$ p = P(\chi^2_{\nu} > H_{observed}) = 1 - \text{CDF}(H_{observed}) $$

The Kruskal-Wallis test assumes that:
a) all groups are independent,
b) the response variable is ordinal or continuous,
c) the group distributions have the same shape,
and d) observations are independent both within and between groups.

#### Syntax
`call fsml_kruskalwallis(x, h, df, p)`

#### Parameters
`x`: A rank-2 array of type `real`. It must have at least 2 rows and 2 columns.

Invalid argument values will result in the return of a sentinel value.

#### Returns
`h`: A scalar of the same type as `x`.

`df`: A scalar of the same type as `x`.

`p`: A scalar of the same type as `x`.


## Examples

```{literalinclude} ../../../example/example_tst.f90
:language: fortran
```
