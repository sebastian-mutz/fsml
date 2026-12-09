# Fortran Statistics and Machine Learning

[![DOI](https://joss.theoj.org/papers/10.21105/joss.09058/status.svg)](https://doi.org/10.21105/joss.09058)
[![GitHub](https://img.shields.io/github/license/sebastian-mutz/fsml)](https://github.com/sebastian-mutz/fsml/blob/main/LICENCE)
[![Website](https://img.shields.io/badge/website-fsml.mutz.science-purple)](https://fsml.mutz.science)
<!--![95%](https://progress-bar.xyz/95?title=Alpha)-->

## Description

`FSML` (Fortran Statistics and Machine Learning) is a scientific toolkit consisting of common statistical and machine learning procedures, including basic statistics (e.g., mean, variance, correlation), common statistical tests (e.g., t-test, Mann–Whitney U), linear parametric methods and models (e.g., multiple OLS regression, discriminant analysis), and non-linear statistical and machine learning procedures (e.g., k-means clustering).

## Key features

 - Common statistics and machine learning techniques (as used in modern research).
 - Familiar/intuitive interface (similarities to popular Python or R libs).
 - Core procedures are kept pure (to simplify parallelisation and testing), while impure wrappers handle optional arguments and errors for safe conventional use.
 - Minimal requirements/dependencies (Fortran 2008 or later, and stdlib).

## Modules

FSML has six thematic modules: Basic statistics (STS), hypothesis tests (TST), linear procedures (LIN), non-linear procedures (NLP), statistical distribution functions (DST), and data manipulation (DAT).

![FSML modules. \label{fig:fig1}](doc/media/fig/modules.png)

# Handbook

The [FSML Handbook](https://fsml.mutz.science/index.html). includes a short tutorial, detailed API documentation, as well as information for contributors and licence (MIT) details.

# Development

### Aims and Scope

The aim is to create an easy-to-use library for modern Fortran applications that covers many statistics and machine learning procedures that are commonly used in research.

### Background

`FSML` started as an effort to rewrite, re-structure, clean-up, and enhance old Fortran code I've written in the past 15 years, and to bundle and publish it as a well organised and well documented library.

The published research below uses some of the code that was reworked for this project:

- [Mutz and Ehlers (2019)](https://doi.org/10.5194/esurf-7-663-2019) (k-means and hierarchical clustering, and discriminant analysis).
- [Mutz et al. (2015)](https://doi.org/10.1007/s00382-015-2663-5) (multiple regression in cross validation and bootstrap setting, principal component analysis, and Bayesian classifier).

### Progress

Currently covered are procedures for basic statistics (STS), statistical distributions (DST), statistical tests (TST), procedures that rely heavily on linear algebra (LIN), and non-linear algorithmic procedures (NLP). See the full list [here](https://fsml.mutz.science/api/index.html). Additionally planned are machine learning framework extensions (e.g., cross-validation) and further additions to the NLP module.

# Distribution, Installation, Testing

`FSML` is offered as an [FPM](https://fpm.fortran-lang.org/) package with examples and tests.

# Reference

Mutz, S. G., (2025). FSML – A Modern Fortran Statistics and Machine Learning Library. Journal of Open Source Software, 10(116), 9058, [https://doi.org/10.21105/joss.09058](https://doi.org/10.21105/joss.09058)

**BibTex**:
```bibtex
@article{Mutz2025,
author = {Mutz, Sebastian Gerhard},
title = {FSML – A Modern Fortran Statistics and Machine Learning Library},
year = {2025},
journal = {Journal of Open Source Software},
publisher = {The Open Journal},
volume = {10},
number = {116},
pages = {9058},
doi = {10.21105/joss.09058},
url = {https://doi.org/10.21105/joss.09058} }
```



