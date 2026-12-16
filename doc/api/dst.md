---
title: "DST: Statistical Distributions"
---

# DST: Statistical Distributions

This is the API documentation for all statistical distribution procedures.
There is a probability density function (PDF), cumulative distribution function (CDF), and quantile function or percent point function (PPF) for each distribution.

:::{note}
The corresponding auto-documentation for the module can be found [here](../src/fsml_dst.rst).
:::

## Normal Distribution

### `fsml_norm_pdf`

#### Description
Probability density function for the normal distribution.
$$ f(x) = \frac{1}{\sigma \cdot \sqrt{2 \cdot \pi}} e^{ -\frac{1}{2} \cdot \left( \frac{x - \mu}{\sigma} \right)^2 } $$

The location parameter {math}`\mu` (`mu`) and scale parameter {math}`\sigma` (`sigma`) are optional arguments.

#### Syntax
`result = fsml_norm_pdf(x [, mu, sigma, logscale])`

#### Parameters
`x`: A scalar of type `real`.

`mu`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`sigma`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`logscale`: An optional argument of type `logical`. If passed, the procedure returns the log density. It is recommended for greater numerical stability.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.



### `fsml_norm_cdf`

#### Description
Cumulative distribution function {math}`F(x) = \mathbb{P}(X \leq x)` for normal distribution.

The location parameter {math}`\mu` (`mu`), scale parameter {math}`\sigma` (`sigma`), and tail option (`tail`) are optional arguments.

#### Syntax
`result = fsml_norm_cdf(x [, mu, sigma, tail])`

#### Parameters
`x`: A scalar of type `real`.

`mu`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`sigma`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`tail`: An optional argument and `character` string. If passed, it must be one of the following: *"left"*, *"right"*, *"two"*, or *"confidence"*. If not passed, it will default to *"left"*.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_norm_ppf`

#### Description
Percent point function/quantile function {math}`Q(p) = {F}_{x}^{-1}(p)` for normal distribution.

It computes the position (`x`) based on the probability (`p`).
The location parameter {math}`\mu` (`mu`) and scale parameter {math}`\sigma` (`sigma`) are optional arguments.

**Note:** The procedure uses bisection method.
Conditions p=0.0 and p=1.0 cannot return negative and positive infinity;
will return large negative or positive numbers (highly dependent on the tolerance threshold).

#### Syntax
`result = fsml_norm_ppf(p [, mu, sigma])`

#### Parameters
`p`: A scalar of type `real`. It must be between *0.0* and *1.0*.

`mu`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`sigma`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `p`.


## Student's t Distribution


### `fsml_t_pdf`

#### Description
Probability density function for student t distribution.
Uses intrinsic gamma function (Fortran 2008 and later).
$$ f(x) = \frac{\Gamma\left(\frac{\nu + 1}{2}\right)}{\sqrt{\nu \cdot \pi}\, \cdot \Gamma\left(\frac{\nu}{2}\right)} \left(1 + \frac{x^2}{\nu}\right)^{-\frac{\nu + 1}{2}} $$
where  {math}`v` = degrees of freedom (`df`) and {math}`\Gamma` is the gamma function.

The location parameter {math}`\mu` (`mu`) and scale parameter {math}`\sigma` (`sigma`) are optional arguments.

#### Syntax
`result = fsml_t_pdf(x, df [, mu, sigma, logscale])`

#### Parameters
`x`: A scalar of type `real`.

`df`: A scalar of type `real`. It must be *1.0* or higher.

`mu`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`sigma`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`logscale`: An optional argument of type `logical`. If passed, the procedure returns the log density. It is recommended for greater numerical stability.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_t_cdf`

#### Description
Cumulative distribution function {math}`F(x) = \mathbb{P}(X \leq x)` for student t distribution.

The location parameter {math}`\mu` (`mu`), scale parameter {math}`\sigma` (`sigma`), and tail option (`tail`) are optional arguments.

#### Syntax
`result = fsml_t_cdf(x, df [, mu, sigma, tail])`

#### Parameters
`x`: A scalar of type `real`.

`df`: A scalar of type `real`. It must be *1.0* or higher.

`mu`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`sigma`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`tail`: An optional argument and `character` string. If passed, it must be one of the following: *"left"*, *"right"*, *"two"*, or *"confidence"*. If not passed, it will default to *"left"*.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_t_ppf`

#### Description
Percent point function/quantile function {math}`Q(p) = {F}_{x}^{-1}(p)` for t distribution.

It computes the position (`x`) based on the probability (`p`) and degrees of freedom (`df`).
The location parameter {math}`\mu` (`mu`) and scale parameter {math}`\sigma` (`sigma`) are optional arguments.

**Note:** The procedure uses bisection method.
Conditions p=0.0 and p=1.0 cannot return negative and positive infinity;
will return large negative or positive numbers (highly dependent on the tolerance threshold).

#### Syntax
`result = fsml_t_ppf(p, df [, mu, sigma])`

#### Parameters
`p`: A scalar of type `real`. It must be between *0.0* and *1.0*.

`df`: A scalar of type `real`. It must be *1.0* or higher.

`mu`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`sigma`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `p`.


## Gamma Distribution


### `fsml_gamma_pdf`

#### Description
Probability density function for gamma distribution.
Uses intrinsic exp function.
$$ f(x) = \frac{\lambda^\alpha}{\Gamma(\alpha)} \cdot x^{\alpha - 1} \cdot e^{-\lambda \cdot x}, \quad x > 0, \ \alpha > 0, \ \lambda > 0 $$

The equation can also be expressed with the scale parameter {math}`\beta`, which is the inverse of the rate parameter {math}`\lambda`, so that {math}`\beta =  \frac{1}{\lambda}`.

$$ f(x) = \frac{1}{\Gamma(\alpha) \, \beta^\alpha} \cdot x^{\alpha - 1} \cdot e^{-x/\beta}, \quad x > 0,\ \alpha > 0,\ \beta > 0 $$

The scale parameters {math}`\alpha` (`alpha`) and {math}`\beta` (`beta`) and the location parameter (`loc`) are optional arguments. The location parameter will shift the distribution in the manner that {math}`\mu` does for the normal distribution.


#### Syntax
`result = fsml_gamma_pdf(x [, alpha, beta, loc, logscale])`

#### Parameters
`x`: A scalar of type `real`.

`alpha`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`beta`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`loc`:  A scalar of type `real`.

`logscale`: An optional argument of type `logical`. If passed, the procedure returns the log density. It is recommended for greater numerical stability.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_gamma_cdf`

#### Description
Cumulative distribution function {math}`F(x) = \mathbb{P}(X \leq x)` for gamma distribution.

The scale parameters {math}`\alpha` (`alpha`) and {math}`\beta` (`beta`), the location parameter (`loc`), and tail option (`tail`) are optional arguments. The location parameter will shift the distribution in the manner that {math}`\mu` does for the normal distribution.

#### Syntax
`result = fsml_gamma_cdf(x [, alpha, beta, loc, tail])`

#### Parameters
`x`: A scalar of type `real`.

`alpha`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`beta`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`loc`:  A scalar of type `real`.

`tail`: An optional argument and `character` string. If passed, it must be one of the following: *"left"*, *"right"*, *"two"*, or *"confidence"*. If not passed, it will default to *"left"*.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_gamma_ppf`

#### Description
Percent point function/quantile function {math}`Q(p) = {F}_{x}^{-1}(p)` for gamma distribution.

It computes the position (`x`) based on the probability (`p`).
The scale parameters {math}`\alpha` (`alpha`) and {math}`\beta` (`beta`) and the location parameter (`loc`)  are optional arguments. The location parameter will shift the distribution in the manner that {math}`\mu` does for the normal distribution.

**Note:** The procedure uses bisection method.

#### Syntax
`result = fsml_gamma_ppf(p [, alpha, beta, loc])`

#### Parameters
`p`: A scalar of type `real`. It must be between *0.0* and *1.0*.

`alpha`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`beta`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`loc`:  A scalar of type `real`.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `p`.


## Exponential Distribution


### `fsml_exp_pdf`

#### Description
Probability density function for exponential distribution.
Uses intrinsic exp function.
$$ f(x) = \lambda \cdot e^{-\lambda \cdot x}, \quad x \geq 0, \ \lambda > 0 $$

The rate parameter {math}`\lambda` (`lambda`) and location parameter (`loc`) are optional arguments. The location parameter will shift the distribution in the manner that {math}`\mu` does for the normal distribution.

#### Syntax
`result = fsml_exp_pdf(x [, lambda, loc, logscale])`

#### Parameters
`x`: A scalar of type `real`.

`lambda`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`loc`:  A scalar of type `real`.

`logscale`: An optional argument of type `logical`. If passed, the procedure returns the log density. It is recommended for greater numerical stability.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_exp_cdf`

#### Description
Cumulative distribution function {math}`F(x) = \mathbb{P}(X \leq x)` for exponential distribution.

The rate parameter {math}`\lambda` (`lambda`), location parameter (`loc`), and tail option (`tail`) are optional arguments. The location parameter will shift the distribution in the manner that {math}`\mu` does for the normal distribution.

#### Syntax
`result = fsml_exp_cdf(x [, lambda, loc, tail])`

#### Parameters
`x`: A scalar of type `real`.

`lambda`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`loc`:  A scalar of type `real`.

`tail`: An optional argument and `character` string. If passed, it must be one of the following: *"left"*, *"right"*, *"two"*, or *"confidence"*. If not passed, it will default to *"left"*.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_exp_ppf`

#### Description
Percent point function/quantile function {math}`Q(p) = {F}_{x}^{-1}(p)` for exponential distribution.
Procedure uses bisection method. `p` should be between 0.0 and 1.0.

It computes the position (`x`) based on the probability (`p`).
The rate parameter {math}`\lambda` (`lambda`) and location parameter (`loc`) are optional arguments. The location parameter will shift the distribution in the manner that {math}`\mu` does for the normal distribution.

#### Syntax
`result = fsml_exp_ppf(p [, lambda, loc])`

#### Parameters
`p`: A scalar of type `real`.

`lambda`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`loc`:  A scalar of type `real`.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `p`.


## Chi-Squared Distribution


### `fsml_chi2_pdf`

#### Description
Probability density function for the chi-squared distribution.
Uses intrinsic exp and gamma function.
$$ f(x) = \frac{x^{\frac{k}{2} - 1} \cdot e^{ - \frac{x}{2} }}{2^{\frac{k}{2}} \cdot \Gamma\left(\frac{k}{2}\right)}, \quad x \geq 0, \ k > 0 $$
where {math}`k` = degrees of freedom (`df`) and {math}`\Gamma` is the gamma function.

The procedure calculates the probability based on the provided parameters `x` and `df`.
The location (`loc`) and scale parameter (`scale`) are optional arguments. The parameters `loc` and `scale` shift and scale the distribution, respectively, by a specified factor.

#### Syntax
`result = fsml_chi2_pdf(x, df [, loc, scale, logscale])`

#### Parameters
`x`: A scalar of type `real`.

`df`: A scalar of type `real`. It must be *1.0* or higher.

`loc`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`scale`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`logscale`: An optional argument of type `logical`. If passed, the procedure returns the log density. It is recommended for greater numerical stability.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_chi2_cdf`

#### Description
Cumulative distribution function {math}`F(x) = \mathbb{P}(X \leq x)` for the chi-squared distribution.

The procedure calculates the probability based on the provided parameters `x` and `df`.
The location (`loc`), scale parameter (`scale`), and tail option (`tail`) arguments are optional arguments. The parameters `loc` and `scale` shift and scale the distribution, respectively, by a specified factor.

#### Syntax
`result = fsml_chi2_cdf(x, df [, loc, scale, tail])`

#### Parameters
`x`: A scalar of type `real`.

`df`: A scalar of type `real`. It must be *1.0* or higher.

`loc`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`scale`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`tail`: An optional argument and `character` string. If passed, it must be one of the following: *"left"*, *"right"*, *"two"*, or *"confidence"*. If not passed, it will default to *"left"*.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_chi2_ppf`

#### Description
Percent point function/quantile function {math}`Q(p) = {F}_{x}^{-1}(p)` for the chi-squared distribution.
Uses the bisection method for numerical inversion of the CDF.

It computes the position (`x`) based on the probability (`p`) and degrees of freedom (`df`).
The location (`loc`) and scale parameter (`scale`) are optional arguments. The parameters `loc` and  `scale` shift and scale the distribution, respectively, by a specified factor.

#### Syntax
`result = fsml_chi2_ppf(p, df [, loc, scale])`

#### Parameters
`p`: A scalar of type `real`.

`df`: A scalar of type `real`. It must be *1.0* or higher.

`loc`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`scale`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `p`.


## F Distribution

### `fsml_f_pdf`

#### Description
Probability density function for the F distribution.
$$ f(x) = \frac{1}{\mathrm{B}\left(\frac{d_1}{2}, \frac{d_2}{2}\right)} \cdot \left( \frac{d_1}{d_2} \right)^{ \frac{d_1}{2} } \cdot \frac{x^{ \frac{d_1}{2} - 1}}{\left(1 + \frac{d_1}{d_2} x \right)^{ \frac{d_1 + d_2}{2} }}, \quad x > 0 $$
where {math}`d_1` = numerator degrees of freedom, {math}`d_2` = denominator degrees of freedom and {math}`B` is the complete beta function.
(Uses intrinsic gamma function for beta.)

The F distribution is the distribution of {math}`X = \frac{U_1/d_1}{U_2/d_2}`, where {math}`U_1` and {math}`U_2` are are random variables with chi-square distributions with {math}`d_1` (`d1`) and {math}`d_2` (`d1`) degrees of freedom, respectively.

The procedure calculates the probability based on the provided parameters `x`, `d1`, and `d2`.
The location (`loc`) and scale parameter (`scale`) are optional arguments. The parameters `loc` and `scale` shift and scale the distribution, respectively, by a specified factor.

#### Syntax
`result = fsml_f_pdf(x, d1, d2 [, loc, scale, logscale])`

#### Parameters
`x`: A scalar of type `real`.

`d1`: A scalar of type `real`. It must be *1.0* or higher.

`d2`: A scalar of type `real`. It must be *1.0* or higher.

`loc`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`scale`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`logscale`: An optional argument of type `logical`. If passed, the procedure returns the log density. It is recommended for greater numerical stability.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_f_cdf`

#### Description
Cumulative density function {math}`F(x) = \mathbb{P}(X \leq x)` for the F distribution.

The procedure calculates the probability based on the provided parameters `x`, `d1`, and `d2`.
The location (`loc`), scale parameter (`scale`), and tail option (`tail`) arguments are optional arguments. The parameters `loc` and `scale` shift and scale the distribution, respectively, by a specified factor.

#### Syntax
`result = fsml_f_cdf(x, d1, d2 [, loc, scale, tail])`

#### Parameters

`x`: A scalar of type `real`.

`d1`: A scalar of type `real`. It must be *1.0* or higher.

`d2`: A scalar of type `real`. It must be *1.0* or higher.

`loc`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`scale`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`tail`: An optional argument and `character` string. If passed, it must be one of the following: *"left"*, *"right"*, *"two"*, or *"confidence"*. If not passed, it will default to *"left"*.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_f_ppf`

#### Description
Percent point function / quantile function {math}`Q(p) = F^{-1}(p)` for the F distribution.
Uses the bisection method to numerically invert the CDF.

It computes the position (`x`) based on the probability (`p`) and degrees of freedom (`d1` and `d2`).
The location (`loc`) and scale parameter (`scale`) are optional arguments. The parameters `loc` and  `scale` shift and scale the distribution, respectively, by a specified factor.

#### Syntax
`result = fsml_f_ppf(p, d1, d2 [, loc, scale])`

#### Parameters
`p`: A scalar of type `real`.

`d1`: A scalar of type `real`. It must be *1.0* or higher.

`d2`: A scalar of type `real`. It must be *1.0* or higher.

`loc`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`scale`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `p`.


## Generalised Pareto Distribution


### `fsml_gpd_pdf`

#### Description
Probability density function for generalised pareto distribution.
$$ f(x) = \frac{1}{\sigma} \cdot \left ( 1 + \frac{\xi \cdot (x - \mu)}{\sigma} \right)^{-\frac{1}{\xi} - 1}, \quad x \geq \mu, \ \sigma > 0, \ \xi \in \mathbb{R} $$
where {math}`\xi`(`xi`) is a shape parameter, {math}`\mu` (`mu`) is the location, and {math}`\sigma` (`sigma`) is the scale parameter.

The procedure calculates the probability based on the provided parameters `x` and `xi`.
The location (`mu`) and scale parameter (`sigma`) are optional arguments.

#### Syntax
`result = fsml_gpd_pdf(x, xi [, mu, sigma, logscale])`

#### Parameters
`x`: A scalar of type `real`.

`xi`: A scalar of type `real`.

`mu`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`sigma`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`logscale`: An optional argument of type `logical`. If passed, the procedure returns the log density. It is recommended for greater numerical stability.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_gpd_cdf`

#### Description
Cumulative distribution function {math}`F(x) = \mathbb{P}(X \leq x)` for generalised pareto distribution.

The procedure calculates the probability based on the provided parameters `x` and `xi`.
The location (`mu`) and scale parameter (`sigma`), and tail option (`tail`) are optional arguments.

#### Syntax
`result = fsml_gpd_cdf(x, xi [, mu, sigma, tail])`

#### Parameters
`x`: A scalar of type `real`.

`xi`: A scalar of type `real`.

`mu`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`sigma`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`tail`: An optional argument and `character` string. If passed, it must be one of the following: *"left"*, *"right"*, *"two"*, or *"confidence"*. If not passed, it will default to *"left"*.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_gpd_ppf`

#### Description
Percent point function/quantile function {math}`Q(p) = {F}_{x}^{-1}(p)` for generalised pareto distribution.
Procedure uses bisection method. `p` must be between 0.0 and 1.0.

It computes the position (`x`) based on the probability (`p`) and `xi`.
The location parameter {math}`\mu` (`mu`) and scale parameter {math}`\sigma` (`sigma`) are optional arguments.

#### Syntax
`result = fsml_gpd_ppf(p, xi [, mu, sigma])`

#### Parameters
`p`: A scalar of type `real`.

`xi`: A scalar of type `real`.

`mu`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`sigma`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `p`.


## Logistic Distribution


### `fsml_logistic_pdf`

#### Description
Probability density function for logistic distribution.
$$ f(x) = \frac{e^{-(x-\mu)/s}}{s\left(1 + e^{-(x-\mu)/s}\right)^2} $$
where {math}`\mu` (`mu`) is the location and mean, and {math}`s` (`scale`) is the scale parameter.

The procedure calculates the probability based on the provided parameter `x`.
The location (`mu`) and scale parameter (`scale`) are optional arguments.

#### Syntax
`result = fsml_logistic_pdf(x, [, mu, scale, logscale])`

#### Parameters
`x`: A scalar of type `real`.

`mu`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`scale`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`logscale`: An optional argument of type `logical`. If passed, the procedure returns the log density. It is recommended for greater numerical stability.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_logistic_cdf`

#### Description
Cumulative distribution function {math}`F(x) = \mathbb{P}(X \leq x)` for logistic distribution.

The procedure calculates the probability based on the provided parameter `x`.
The location (`mu`) and scale parameter (`scale`), and tail option (`tail`) are optional arguments.

#### Syntax
`result = fsml_logistic_cdf(x, [, mu, scale, tail])`

#### Parameters
`x`: A scalar of type `real`.

`mu`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`scale`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`tail`: An optional argument and `character` string. If passed, it must be one of the following: *"left"*, *"right"*, *"two"*, or *"confidence"*. If not passed, it will default to *"left"*.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_logistic_ppf`

#### Description
Percent point function/quantile function {math}`Q(p) = {F}_{x}^{-1}(p)` for logistic distribution.

It computes the position (`x`) based on the probability (`p`). `p` must be between 0.0 and 1.0.
The location parameter (`mu`) and scale parameter (`scale`) are optional arguments.

#### Syntax
`result = fsml_logistic_ppf(p, [, mu, scale])`

#### Parameters
`p`: A scalar of type `real`.

`mu`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`scale`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `p`.


## Log-Logistic Distribution


### `fsml_llogistic_pdf`

#### Description
Probability density function for log-logistic distribution.
$$ f(x) = \frac{\frac{\beta}{\alpha}\left(\frac{x}{\alpha}\right)^{\beta-1}}{\left(1 + \left(\frac{x}{\alpha}\right)^{\beta}\right)^2} $$
where {math}`\alpha` (`alpha`) is the scale parameter, and {math}`\beta` (`beta`) is the shape parameter.


The procedure calculates the probability based on the provided parameter `x`.
The scale (`alpha`), shape (`beta`) and location (`loc`) parameters are optional arguments.

#### Syntax
`result = fsml_llogistic_pdf(x, [, alpha, beta, loc, logscale])`

#### Parameters
`x`: A scalar of type `real`.

`alpha`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`beta`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`loc`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`logscale`: An optional argument of type `logical`. If passed, the procedure returns the log density. It is recommended for greater numerical stability.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_llogistic_cdf`

#### Description
Cumulative distribution function {math}`F(x) = \mathbb{P}(X \leq x)` for logistic distribution.

The procedure calculates the probability based on the provided parameter `x`.
The scale (`alpha`), shape (`beta`) and location (`loc`) parameters and tail option (`tail`) are optional arguments.

#### Syntax
`result = fsml_llogistic_cdf(x, [, alpha, beta, loc, tail])`

#### Parameters
`x`: A scalar of type `real`.

`alpha`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`beta`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`loc`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

`tail`: An optional argument and `character` string. If passed, it must be one of the following: *"left"*, *"right"*, *"two"*, or *"confidence"*. If not passed, it will default to *"left"*.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `x`.


### `fsml_llogistic_ppf`

#### Description
Percent point function/quantile function {math}`Q(p) = {F}_{x}^{-1}(p)` for logistic distribution.

It computes the position (`x`) based on the probability (`p`). `p` must be between 0.0 and 1.0.
The scale (`alpha`), shape (`beta`) and location (`loc`) parameters are optional arguments.

#### Syntax
`result = fsml_llogistic_ppf(p, [, alpha, beta, loc])`

#### Parameters
`p`: A scalar of type `real`.

`alpha`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`beta`: An optional argument and positive scalar of type `real`. If passed, it must be non-zero positive. It will default to *1.0* if not passed.

`loc`: An optional argument and scalar of type `real`. It will default to *0.0* if not passed.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns
The result is a scalar of the same type as `p`.


## Multivariate Normal Distribution

### `fsml_mvnorm_pdf`

#### Description

Probability density function for the multivariate normal distribution.

$$
f(\mathbf{x}) = \frac{1}{\sqrt{(2\pi)^n |\boldsymbol{\Sigma}|}} \cdot e^{-\frac{1}{2}(\mathbf{x}-\boldsymbol{\mu})^T \boldsymbol{\Sigma}^{-1}(\mathbf{x}-\boldsymbol{\mu})}
$$

where (n) is the number of dimensions, {math}`\boldsymbol{\mu}` is the mean vector (`mu`), and {math}`\boldsymbol{\Sigma}` is the covariance matrix (`sigma`).

The location parameter {math}`\boldsymbol{\mu}` (`mu`) and covariance matrix {math}`\boldsymbol{\Sigma}` (`sigma`) are optional arguments.

#### Syntax

`result = fsml_mvnorm_pdf(x [, mu, sigma, logscale])`

#### Parameters

`x`: A one-dimensional array of type `real`.

`mu`: An optional argument and one-dimensional array of type `real`. It will default to a zero vector if not passed.

`sigma`: An optional argument and two-dimensional array of type `real`. If passed, it must be symmetric and positive definite. It will default to an identity matrix if not passed.

`logscale`: An optional argument of type `logical`. If passed, the procedure returns the log density. It is recommended for greater numerical stability.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns

The result is a scalar of type `real`.


### `fsml_mvnorm_cdf`

#### Description

Cumulative distribution function \{math}`F(\mathbf{x}) = \mathbb{P}(X_1 \leq x_1,\ldots,X_n \leq x_n)\` for the multivariate normal distribution.

The location parameter {math}`\boldsymbol{\mu}` (`mu`) and covariance matrix {math}`\boldsymbol{\Sigma}` (`sigma`) are optional arguments.

The procedure uses Cholesky factorisation and Genz's transformation for numerical integration. Randomised Halton sequences are used for integration.

The integration is adaptive; convergence tolerances and maximum number of samples can be specified by passing them as optional arguments.

#### Syntax

`result = fsml_mvnorm_cdf(x [, mu, sigma, abs_tol, rel_tol, max_samples, abs_error])`

#### Parameters

`x`: A one-dimensional array of type `real`.

`mu`: An optional argument and one-dimensional array of type `real`. It will default to a zero vector if not passed.

`sigma`: An optional argument and two-dimensional array of type `real`. If passed, it must be symmetric and positive definite. It will default to an identity matrix if not passed.

`abs_tol`: An optional argument and positive scalar of type `real`. It will default to *1.0e-5* if not passed.

`rel_tol`: An optional argument and positive scalar of type `real`. It will default to *1.0e-5* if not passed.

`max_samples`: An optional argument and positive scalar of type `integer`. It specifies the maximum number of integration samples per replicate. It will default to *16384* if not passed.

Invalid argument values will result in the return of a sentinel value (NaN).

#### Returns

The result is a scalar of type `real`.


## Examples

```{literalinclude} ../../../example/example_dst.f90
:language: fortran
```
