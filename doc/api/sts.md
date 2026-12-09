---
title: "STS: Basic Statistics"
---

# STS: Basic Statistics

This is the API documentation for all population and sample statistics procedures.

:::{note}
The corresponding auto-documentation for the module can be found [here](../src/fsml_sts.rst).
:::

## Mean

### `fsml_mean`

#### Description
The procedure computes the arithmetic mean.
$$ \bar{x} = \frac{1}{n} \cdot \sum_{i=1}^{n} x_i $$
where {math}`n` is the size of (or number of observations in) vector `x`,
{math}`x_i` are individual elements in `x`, and
{math}`\bar{x}` is the arithmetic mean of `x`.

#### Syntax
`result = fsml_mean(x)`

#### Parameters
`x`: A rank-1 array of type `real`. Must have a length of at least 2.

Invalid argument values will result in the return of a sentinel value.

#### Returns
The result is a scalar and the same type as `x`.

## Median

### `fsml_median`

#### Description
The procedure computes median of vector `x` and handles tied ranks.

#### Syntax
`result = fsml_median(x)`

#### Parameters
`x`: A rank-1 array of type `real`. Must have a length of at least 2.

Invalid argument values will result in the return of a sentinel value.

#### Returns
The result is a scalar and the same type as `x`.

## Variance

### `fsml_var`

#### Description
The procedure computes the population or sample variance (depending on passed arguments).
$$ \operatorname{var}(x) = \frac{1}{n - \nu} \cdot \sum_{i=1}^{n} (x_i - \bar{x})^2 $$
where {math}`n` is the size of (or number of observations in) vector `x`,
{math}`x_i` are individual elements in `x`,
{math}`\nu` (`ddf`) is a degrees of freedom adjustment
(`ddf = 0.0` for population variance, `ddf = 1.0` for sample variance), and
{math}`\bar{x}` is the arithmetic mean of `x`.

#### Syntax
`result = fsml_var(x [,ddf])`

#### Parameters
`x`: A rank-1 array of type `real`.

`ddf`: An optional argument and scalar of type `real`. If passed, it must be either *0.0* or *1.0*. It will default to *0.0* if not passed.

Invalid argument values will result in the return of a sentinel value.

#### Returns
The result is a scalar and the same type as `x`.

## Standard Deviation

### `fsml_std`

#### Description
The procedure computes the population or sample standard deviation (depending on passed arguments).
$$ \sigma = \sqrt{\operatorname{var}(x)} = \sqrt{ \frac{1}{n - \nu} \cdot \sum_{i=1}^{n} (x_i - \bar{x})^2 } $$
where {math}`\operatorname{var}(x)` is the variance of vector `x`,
{math}`n` is the size of (or number of observations in) vector `x`,
{math}`x_i` are individual elements in `x`, and
{math}`\nu` (`ddf`) is a degrees of freedom adjustment
(`ddf = 0.0` for population variance, `ddf = 1.0` for sample variance).

#### Syntax
`result = fsml_std(x [,ddf])`

#### Parameters
`x`: A rank-1 array of type `real`.

`ddf`: An optional argument and scalar of type `real`. If passed, it must be either *0.0* or *1.0*. It will default to *0.0* if not passed.

Invalid argument values will result in the return of a sentinel value.

#### Returns
The result is a scalar and the same type as `x`.

## Covariance

### `fsml_cov`

#### Description
The procedure computes the population or sample covariance (depending on passed arguments).
$$ \operatorname{cov}(x, y) = \frac{1}{n - \nu} \cdot \sum_{i=1}^{n} (x_i - \bar{x}) \cdot (y_i - \bar{y}) $$
where {math}`n` is the size of (or number of observations in) vectors `x` and `y`,
{math}`x_i` and `y_i` are individual elements in `x` and `y`,
{math}`\nu` (`ddf`) is a degrees of freedom adjustment
(`ddf = 0.0` for population variance, `ddf = 1.0` for sample variance), and
{math}`\bar{x}` and {math}`\bar{y}` are the arithmetic means of `x` and `y`.

Vectors `x` and `y` must be the same size.

#### Syntax
`result = fsml_cov(x, y [,ddf])`

#### Parameters
`x`: A rank-1 array of type `real`. It must be the same size as `y`.

`y`: A rank-1 array of type `real`. It must be the same size as `x`.

`ddf`: An optional argument and scalar of type `real`. If passed, it must be either *0.0* or *1.0*. It will default to *0.0* if not passed.

Invalid argument values will result in the return of a sentinel value.

#### Returns
The result is a scalar and the same type as `x` and `y`.

## Slope (Regression Coefficient)

### `fsml_slope`

#### Description
The procedure computes the regression coefficient/slope for 
an ordinary least squares regression.
$$ m = \frac{\operatorname{cov}(x, y)}{\operatorname{var}(x)} $$
where {math}`m` is the slope of the regression line (linear slope),
{math}`\operatorname{cov}(x, y)` is the covariance of `x` and `y`, and
{math}`\operatorname{var}(x)` is the variance of `x`.

The y-intercept ({math}`c`) can be calculated as 
$$ c = \bar{y} - m \cdot \bar{x} $$ 

where {math}`\bar{y}` and {math}`\bar{x}` are the mean of {math}`y` and {math}`x`, respectively. Therefore, it can be computed as `c = fsml_mean(y) - fsml_slope(x,y) * fsml_mean(x)`, where `c` is a scalar of type `real`.

Vectors `x` and `y` must be the same size.

#### Syntax
`result = fsml_slope(x, y)`

#### Parameters
`x`: A rank-1 array of type `real`. It must be the same size as `y`.

`y`: A rank-1 array of type `real`. It must be the same size as `x`.

Invalid argument values will result in the return of a sentinel value.

#### Returns
The result is a scalar and the same type as `x` and `y`.

## Pearson Correlation Coefficient

### `fsml_pcc`

#### Description
The procedure computes the Pearson correlation coefficient (PCC).
$$ \rho_{x,y} = \frac{\operatorname{cov}(x, y)}{\sigma_x \cdot \sigma_y} $$
where {math}`\rho_{x,y}` is the Pearson correlation coefficient for vectors `x` and `y`,
{math}`\operatorname{cov}(x, y)` is the covariance of `x` and `y`, and
{math}`\sigma_{x}` and {math}`\sigma_{y}` are the standard deviations of `x` and `y`.

Vectors `x` and `y` must be the same size.

#### Syntax
`result = fsml_pcc(x, y)`

#### Parameters
`x`: A rank-1 array of type `real`. It must be the same size as `y`.

`y`: A rank-1 array of type `real`. It must be the same size as `x`.

Invalid argument values will result in the return of a sentinel value.

#### Returns
The result is a scalar and the same type as `x` and `y`.

## Spearman Rank Correlation Coefficient

### `fsml_scc`

#### Description
The procedure computes the Spearman rank correlation coefficient (SCC).
The procedure gets the ranks of vectors `x` and `y`, then
calculates the Pearson correlation coefficient on these ranks.

Vectors `x` and `y` must be the same size.

#### Syntax
`result = fsml_scc(x, y)`

#### Parameters
`x`: A rank-1 array of type `real`. It must be the same size as `y`.

`y`: A rank-1 array of type `real`. It must be the same size as `x`.

Invalid argument values will result in the return of a sentinel value.

#### Returns
The result is a scalar and the same type as `x` and `y`.

## Quantile

### `fsml_quantile`

#### Description
The procedure computes the quantile value for a given dataset (array). It uses
the Hyndman & Fan (1996) type 7 percentile definition:
$$ h = (n - 1) \cdot p + 1 $$
$$ Q(p) = x[k] + f \cdot ( x[k+1] - x[k] ) $$
where {math}`k = floor(h)`, and  {math}`f = h - k`.

It returns the quantile value {math}`Q(p)` (`q`) for a given data vector `x` and specified quantile {math}`p` (`p`), which must have a value between *0.0* and *1.0*.

#### Syntax
`result = fsml_quantile(x, p)`

#### Parameters
`x`: A rank-1 array of type `real`.

`p`: A scalar of type `real`. It must be between *0.0* or *1.0*.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar and the same type as `p`.

## Examples

```{literalinclude} ../../../example/example_sts.f90
:language: fortran
```
