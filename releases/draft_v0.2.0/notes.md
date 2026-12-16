# FSML v0.2.0 Brutus (alpha)

## Changelog
The following has changed since the last release (v0.1.0):

### API Changes

:warning: *Warning*: Minor changes to API and procedure names:

- [x] API changes for 2D regression slope to avoid ambiguity: `fsml_trend` => `fsml_slope`. Docs are updated accordingly. ([2659da3](https://github.com/sebastian-mutz/fsml/commit/2659da31312f99ccc1ff927c041bd0f1b51826d5), [75e895d](https://github.com/sebastian-mutz/fsml/commit/75e895d3f4a78bfb40101993f762253bc620816b)) [contributed by @sebastian-mutz]
- [x] API changes for PDF distribution functions: The optional argument `logscale=.true.` can be passed, so the function calls `*_logpdf_core` procedures and returns log densities. ([11a4f39](https://github.com/sebastian-mutz/fsml/commit/11a4f3923a0f5fddd9d6028068198c20c52448ec), [193c5b3](https://github.com/sebastian-mutz/fsml/commit/193c5b3a806e06caef86ee809ab7a4a076a00521), [28d9818](https://github.com/sebastian-mutz/fsml/commit/28d9818268eba2aec166143e7f5c440ecd3def58), [5966e18](https://github.com/sebastian-mutz/fsml/commit/5966e189fb7db31aa2d9fc18f98ecad975a93c2b)) [contributed by @sebastian-mutz]


### Bug Fixes
- [x] Fixed gamma distribution loc bug and removed redundant arg checks in pure procedure ([f578d27](https://github.com/sebastian-mutz/fsml/commit/f578d27fba2518bb9b0f66056f2a59fb233fbf25)) [contributed by @sebastian-mutz]


### Documentation System
- [x] The project has migrated to sphinx as a documentation system. It now uses Fortran-lang's [sphinx-fortran-domain](https://github.com/fortran-lang/sphinx-fortran-domain). [53473d5](https://github.com/sebastian-mutz/fsml/commit/53473d53482c8f1c6a0323f6054f36a199035734) [contributed by @sebastian-mutz]


### New Features

#### LIN module
- [ ] Added Least Absolute Shrinkage and Selection Operator (LASSO) regression [contributed by @loiseaujc].
- [ ] Added Canonical Correlation Analysis (CCA) [contributed by @loiseaujc].
- [x] Added Manhattan Distance ([0a17c15](https://github.com/sebastian-mutz/fsml/commit/0a17c15dcc14e72d5844de3c2cd264852b0d2757)) [contributed by @sebastian-mutz].
- [x] Added Chebyshev Distance ([d5b3455](https://github.com/sebastian-mutz/fsml/commit/d5b3455a2dec6ee4511aed2ea22d68f59c4c30f8)) [contributed by @sebastian-mutz].
- [x] Added Euclidean Distance ([0a17c15](https://github.com/sebastian-mutz/fsml/commit/0a17c15dcc14e72d5844de3c2cd264852b0d2757)) [contributed by @sebastian-mutz].

#### STS module
- [x] Added function to compute quantile/percentile value (based on Hyndman & Fan (1996) type 7 index). ([562d9af](https://github.com/sebastian-mutz/fsml/commit/562d9af29dccff7c25de1766039ecd304ffc33c4), [a0c67ef](https://github.com/sebastian-mutz/fsml/commit/a0c67ef4b85275220860381db073199b33797884), [262f21b](https://github.com/sebastian-mutz/fsml/commit/262f21b31b47b06267d06a2e43899eed0cc4858b)) [contributed by @sebastian-mutz]

#### DST module
- [x] Added logistic distribution PDF, CDF, and PPF. ([3f81edb](https://github.com/sebastian-mutz/fsml/commit/3f81edb9e9ecfe48a34a2d4a75115fb909d9cccc), [3ae5c64](https://github.com/sebastian-mutz/fsml/commit/3ae5c6413967e13ff11495414b4d83f26f103453), [a287f34](https://github.com/sebastian-mutz/fsml/commit/a287f34ca90b05c863bb840351e641e5f36cab02), [080bf3b](https://github.com/sebastian-mutz/fsml/commit/080bf3b2f8cc6da3158bcdc05418d3c9792835c7)) [contributed by @sebastian-mutz]
- [x] Added log-logistic distribution PDF, CDF, and PPF. ([3ad09b9](https://github.com/sebastian-mutz/fsml/commit/3ad09b9107c1aaa6f5d0516491d32a1ac3d7999), [3ae5c64](https://github.com/sebastian-mutz/fsml/commit/3ae5c6413967e13ff11495414b4d83f26f103453), [a287f34](https://github.com/sebastian-mutz/fsml/commit/a287f34ca90b05c863bb840351e641e5f36cab02), [080bf3b](https://github.com/sebastian-mutz/fsml/commit/080bf3b2f8cc6da3158bcdc05418d3c9792835c7)) [contributed by @sebastian-mutz]
- [x] Added multivariate normal PDF and CDF ([37a62e9](https://github.com/sebastian-mutz/fsml/commit/37a62e9c07890eceb994ead510ff654c66f82874), [4de9d12](https://github.com/sebastian-mutz/fsml/commit/4de9d12dd598884fb7236c66859e97cb7ec4ee30)) [contributed by @sebastian-mutz]
- [x] Added log PDF core functions all distributions; `logscale=.true.` argument will access these core functions and return log densities through regular `fsml_` interfaces. ([11a4f39](https://github.com/sebastian-mutz/fsml/commit/11a4f3923a0f5fddd9d6028068198c20c52448ec), [193c5b3](https://github.com/sebastian-mutz/fsml/commit/193c5b3a806e06caef86ee809ab7a4a076a00521), [28d9818](https://github.com/sebastian-mutz/fsml/commit/28d9818268eba2aec166143e7f5c440ecd3def58), [5966e18](https://github.com/sebastian-mutz/fsml/commit/5966e189fb7db31aa2d9fc18f98ecad975a93c2b), [5966e18](https://github.com/sebastian-mutz/fsml/commit/5966e189fb7db31aa2d9fc18f98ecad975a93c2b)) [contributed by @sebastian-mutz]

#### NLP module
- [ ] Implemented Lance-Williams algorithm for clustering; more efficient than re-computing Mahalanobis distance [contributed by @sebastian-mutz]

#### DAT module
- [x] Added procedure for fixed-n sampling of a rank-1 array ([9f5761a](https://github.com/sebastian-mutz/fsml/commit/9f5761ac30121d27f9029a1f53b7e0cf91781708), [bfb8410](https://github.com/sebastian-mutz/fsml/commit/bfb8410198aacbcafef8497569a3d0ecaca78b5d), [8ed1542](https://github.com/sebastian-mutz/fsml/commit/8ed154287753662a615d5e502aa5fcbc21586d04)) [contributed by @sebastian-mutz]
- [x] Added procedure for probabilistic (Poisson) sampling of a rank-1 array ([9f5761a](https://github.com/sebastian-mutz/fsml/commit/9f5761ac30121d27f9029a1f53b7e0cf91781708), [bfb8410](https://github.com/sebastian-mutz/fsml/commit/bfb8410198aacbcafef8497569a3d0ecaca78b5d), [8ed1542](https://github.com/sebastian-mutz/fsml/commit/8ed154287753662a615d5e502aa5fcbc21586d04)) [contributed by @sebastian-mutz]
- [x] Added procedure for k-fold sampling of a rank-1 array ([7284ed9](https://github.com/sebastian-mutz/fsml/commit/7284ed9648e8a9c34f241761821470caa98f352e)) [contributed by @sebastian-mutz]

#### UTL module
- [x] Added general Genz integration algorithm ([37a62e9](https://github.com/sebastian-mutz/fsml/commit/37a62e9c07890eceb994ead510ff654c66f82874)) [contributed by @sebastian-mutz]
- [x] Added Halton sequence generator ([37a62e9](https://github.com/sebastian-mutz/fsml/commit/37a62e9c07890eceb994ead510ff654c66f82874)) [contributed by @sebastian-mutz]
- [x] Added radical inverse procedure ([37a62e9](https://github.com/sebastian-mutz/fsml/commit/37a62e9c07890eceb994ead510ff654c66f82874)) [contributed by @sebastian-mutz]
- [x] Added prime number generator ([37a62e9](https://github.com/sebastian-mutz/fsml/commit/37a62e9c07890eceb994ead510ff654c66f82874)) [contributed by @sebastian-mutz]
- The four procedures above support the implementation of the multivariate normal distribution CDF.


#### IOP module
- [x] New module for input, output, parsing. Moved I/O procedures from `DAT` to `IOP` (see notes on refactoring).


## Other Changes
- [x] Function name changes for 2D regression slope to avoid ambiguity and remain consistent with API changes: `f_sts_trend` => `f_sts_slope_core` => `f_sts_slope_core`. ([2659da3](https://github.com/sebastian-mutz/fsml/commit/2659da31312f99ccc1ff927c041bd0f1b51826d5)) [contributed by @sebastian-mutz]
- [x] `fsml_slope` documentation: Added a note on how to compute the corresponding y-intercept. ([395471b](https://github.com/sebastian-mutz/fsml/commit/395471b8faa6cb4210b030a117a16aff4375954c))
- [x] **Refactoring** ([468eb08](https://github.com/sebastian-mutz/fsml/commit/468eb08b22d8bc58083964f1490efd71da8bfce9), [3fb7008](https://github.com/sebastian-mutz/fsml/commit/3fb7008eefc0b7122e59cbb59a0b5f0bb7d4c23b), and [9dd4d1b](https://github.com/sebastian-mutz/fsml/commit/9dd4d1b627517e25be937b18848d93c846e9432d)) [contributed by @sebastian-mutz]
    - Renamed `s_utl_sort` => `s_dat_sort` and `s_utl_rank` => `s_dat_rank` and moved to `DAT` module. References and `use` statements are updated throughout the library. 
    - `DAT` module now reserved for data manipulation and processing (e.g., subsampling, filtering, sorting). `s_dat_sort` and `s_dat_rank` moved to this module.
    - I/O procedure renamed `s_dat_read_csv` => `s_iop_read_csv` and moved from `DAT` to new `IOP` module for input, output, parsing.
    - Updated folder structure; folders for definitions/ini, utilities, and core modules. 
- [x] Cleaned up `use` statements (all => only) ([3d954c5](https://github.com/sebastian-mutz/fsml/commit/3d954c5aa9b1641068a3850e1e4807dce8805f79)) [contributed by @sebastian-mutz]
- [x] Added basic distance tests ([3760845](https://github.com/sebastian-mutz/fsml/commit/3760845cca1a1c00e02c36adb3a8a1bcaaa76895)) [contributed by @sebastian-mutz]


## New Contributors
- @loiseaujc/[Jean-Christophe Loiseau](https://loiseaujc.github.io/) (PRs).


## Communication
- [x] Conference Presentation: FSML's development approach was presented at the EGU 2026 General Assembly session ["Scientific software development in the Geosciences: good practices, pitfalls and solutions"](https://www.egu26.eu/session/57206) to encourage more sustainable development practices in the scientific community. [contributed by @sebastian-mutz]
- [ ] Blog post: This blog post is a brief development update, providing more context and background. [contributed by @sebastian-mutz]


## Application Spotlight
- @Khadar146/Khadar Dahir Abdisalan used FSML's distribution functions to statistically model future droughts in Somaliland. <p align="left">  <img src="img/khadar.png" alt="Shifting SPEI index under sceneario SSP5-8.5." width="300"> </p>


