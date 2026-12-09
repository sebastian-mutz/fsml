Fortran Statistics & Machine Learning
=====================================



Get Started
-----------

.. grid:: 1 2 3 4
   :gutter: 4

   .. grid-item-card:: Handbook
      :img-top: media/fig/FSML_handbook.png
      :img-alt: Handbook
      :link: handbook/index
      :link-type: doc

      This is the manual for the software. It includes a information about the library, a tutorial, a contributor guide, and more.

   .. grid-item-card:: API Reference
      :img-top: media/fig/FSML_api.png
      :img-alt: API Reference
      :link: api/index
      :link-type: doc

      This is the API documentation. It includes in-depth descriptions of all procedures and how to use them.

   .. grid-item-card:: Modules
      :img-top: media/fig/FSML_mod.png
      :img-alt: Modules
      :link: src/index
      :link-type: doc

      An in-depth look at modules, procedures and interfaces. This documentation is automatically generated from code.

..    .. grid-item-card:: Showcase
..       :link: src/index
..       :link-type: doc
..
..       A few application examples that not only demonstrate the use of individual procedures, but also show how these can be combined for research.


Description
-----------

`FSML` (Fortran Statistics and Machine Learning) is a scientific toolkit consisting of common statistical and machine learning procedures, including basic statistics (e.g., mean, variance, correlation), common statistical tests (e.g., t-test, Mann–Whitney U), linear parametric methods and models (e.g., multiple OLS regression, discriminant analysis), and non-linear statistical and machine learning procedures (e.g., k-means clustering).

Key features
............

 - Common statistics and machine learning techniques (as used in modern research).
 - Familiar/intuitive interface (similarities to popular Python or R libs).
 - Core procedures are kept pure (to simplify parallelisation and testing), while impure wrappers handle optional arguments and errors for safe conventional use.
 - Minimal requirements/dependencies (Fortran 2008 or later, and stdlib).
 - `FSML` is offered as an `FPM <https://fpm.fortran-lang.org/>`__ package for easy integration into your project.

Aims and Scope
..............

The aim is to create an easy-to-use library for modern Fortran applications that covers many statistics and machine learning procedures that are commonly used in research.

Background
..........

`FSML` started as an effort to rewrite, re-structure, clean-up, and enhance old Fortran code I've written in the past 15 years, and to bundle and publish it as a well organised and well documented library. Example of published research that uses some of the code that was reworked for this project include `Mutz and Ehlers (2019) <https://doi.org/10.5194/esurf-7-663-2019>`__ (k-means and hierarchical clustering, and discriminant analysis) and `Mutz et al. (2015) <https://doi.org/10.1007/s00382-015-2663-5>`__ (multiple regression in cross validation and bootstrap setting, principal component analysis, and Bayesian classifier).

Reference
---------

**Cite as:**

Mutz, S. G., (2025). FSML – A Modern Fortran Statistics and Machine Learning Library. Journal of Open Source Software, 10(116), 9058, `https://doi.org/10.21105/joss.09058 <https://doi.org/10.21105/joss.09058>`__

**Bibtex:**

.. code-block:: bibtex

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


.. toctree::
   :hidden:
   :caption: Handbook
   :maxdepth: 1

   handbook/index

.. toctree::
   :hidden:
   :caption: API
   :maxdepth: 1

   api/index

.. toctree::
   :hidden:
   :caption: Source
   :maxdepth: 1

   src/index
