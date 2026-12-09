---
title: "API Reference"
---

# API Reference

This is a guide to FSML's public API (Application Programming Interface).


# Structure

The FSML procedures are categorised into several thematic modules:

:::{figure} ../../media/fig/modules.png
:alt: FSML modules
:align: center
:width: 50%

FSML has six thematic modules.
:::


- `STS`: Basic statistics for describing and understanding data (e.g., mean, variance, correlation)
- `TST`: Parametric and non-parametric hypothesis tests (e.g., Mann–Whitney U , analysis of variance)
- `LIN`: Procedures relying heavily on linear algebra (e.g., principal component analysis, ridge regression, linear discriminant analysis)
- `NLP`: Non-linear and algorithmic procedures (e.g., k-means clustering)
- `DST`: Statistical distributions (e.g., Student's t distribution); probability density function (PDF), cumulative distribution function (CDF), and percent point function (PPF)
- `DAT`: Data manipulation and processing (e.g., sampling)

While the public interfaces do not include these as prefixes, the handbook makes use of these
categories to give it more structure. If you are interested in exploring the code, you will
recognise these in module and procedure names.

:::{note}
Interfaces with the prefix `fsml_` are part of the public API and provided through the [fsml interface](../src/fsml.rst).
:::


# Coverage

The following procedures are currently covered and have a public interface. The links will take you directly to the documentation for the API.

| Basic Statistics (STS)                           |
| ------------------------------------------------ |
| [Mean](./sts.md#fsml_mean)                       |
| [Median](./sts.md#fsml_median)                   |
| [Variance](./sts.md#fsml_var)                    |
| [Standard deviation](./sts.md#fsml_std)          |
| [Covariance](./sts.md#fsml_cov)                  |
| [Slope (Regression)](./sts.md#fsml_slope)        |
| [Correlation (Pearson)](./sts.md#fsml_pcc)       |
| [Correlation (Spearman rank)](./sts.md#fsml_scc) |
| [Quantile](./sts.md#fsml_quantile)               |


| Statisical Hypothesis Tests (TST)                                   |
| ------------------------------------------------------------------- |
| [Student t-test (1 sample)](./tst.md#fsml_ttest_1sample)            |
| [Paired sample t-test](./tst.md#fsml_ttest_paired)                  |
| [Pooled t-test (2 sample)](./tst.md#fsml_ttest_2sample)             |
| [Welch's t-test (2 sample)](./tst.md#fsml_ttest_2sample)            |
| [Analysis of variance (one way)](./tst.md#fsml_anova_1way)          |
| [Wilcoxon signed-rank (1 sample)](./tst.md#fsml_signedrank_1sample) |
| [Wilcoxon signed-rank (paired)](./tst.md#fsml_signedrank_paired)    |
| [Mann–Whitney U rank-sum (2 sample)](./tst.md#fsml_ranksum)         |
| [Kruskall Wallis H test](./tst.md#fsml_kruskalwallis)               |


| Linear Procedures (LIN)                                           |
| ----------------------------------------------------------------- |
| [Principal Component Analysis](./lin.md#fsml_pca)                 |
| [Empirical Orthogonal Functions](./lin.md#fsml_eof)               |
| [Linear Discriminant Analysis (2-Class)](./lin.md#fsml_lda_2class)|
| [Ordinary Least Squares Regression](./lin.md#fsml_ols)            |
| [Ridge Regression](./lin.md#fsml_ridge)                           |
| [Manhattan Distance](./lin.md#fsml_manhattan)                     |
| [Chebyshev Distance](./lin.md#fsml_chebyshev)                     |
| [Euclidean Distance](./lin.md#fsml_euclidean)                     |
| [Mahalanobis Distance](./lin.md#fsml_mahalanobis)                 |


| Non-Linear Procedures (NLP)                         |
| --------------------------------------------------- |
| [Hierarchical Clustering](./nlp.md#fsml_hclust)     |
| [K-Means Clustering](./nlp.md#fsml_kmeans)          |
| [Hybrid H/K-Means Clustering](./nlp.md#fsml_hkmeans)|


| Statistical Distribution Functions (DST)            |
| --------------------------------------------------- |
| [Normal PDF](./dst.md#fsml_norm_pdf)                |
| [Normal CDF](./dst.md#fsml_norm_cdf)                |
| [Normal PPF](./dst.md#fsml_norm_ppf)                |
| [Student's t PDF](./dst.md#fsml_t_pdf)              |
| [Student's t CDF](./dst.md#fsml_t_cdf)              |
| [Student's t PPF](./dst.md#fsml_t_ppf)              |
| [Gamma PDF](./dst.md#fsml_gamma_pdf)                |
| [Gamma CDF](./dst.md#fsml_gamma_cdf)                |
| [Gamma PPF](./dst.md#fsml_gamma_ppf)                |
| [Exponential PDF](./dst.md#fsml_exp_pdf)            |
| [Exponential CDF](./dst.md#fsml_exp_cdf)            |
| [Exponential PPF](./dst.md#fsml_exp_ppf)            |
| [Chi-squared PDF](./dst.md#fsml_chi2_pdf)           |
| [Chi-squared CDF](./dst.md#fsml_chi2_cdf)           |
| [Chi-squared PPF](./dst.md#fsml_chi2_ppf)           |
| [F PDF](./dst.md#fsml_f_pdf)                        |
| [F CDF](./dst.md#fsml_f_cdf)                        |
| [F PPF](./dst.md#fsml_f_ppf)                        |
| [Generalised Pareto PDF](./dst.md#fsml_gpd_pdf)     |
| [Generalised Pareto CDF](./dst.md#fsml_gpd_cdf)     |
| [Generalised Pareto PPF](./dst.md#fsml_gpd_ppf)     |
| [Logistic PDF](./dst.md#fsml_logistic_pdf)          |
| [Logistic CDF](./dst.md#fsml_logistic_cdf)          |
| [Logistic PPF](./dst.md#fsml_logistic_ppf)          |
| [Log-Logistic PDF](./dst.md#fsml_llogistic_pdf)     |
| [Log-Logistic CDF](./dst.md#fsml_llogistic_cdf)     |
| [Log-Logistic PPF](./dst.md#fsml_llogistic_ppf)     |
| [Multivariate Normal PDF](./dst.md#fsml_mvnorm_pdf) |
| [Multivariate Normal CDF](./dst.md#fsml_mvnorm_cdf) |


| Data Manipulation and Processing (DAT)                     |
| ---------------------------------------------------------- |
| [Fixed-N Sampling](./dat.md#fsml_sample_n)                 |
| [Probabilistic (Poisson) Sampling](./dat.md#fsml_sample_p) |
| [K-Fold Sampling](./dat.md#fsml_sample_k)                  |


```{toctree}
:maxdepth: 1
:hidden:

dat
dst
lin
nlp
sts
tst
```

