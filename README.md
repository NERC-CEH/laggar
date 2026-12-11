<!-- badges: start -->
[![R-CMD-check](https://github.com/NERC-CEH/laggar/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/NERC-CEH/laggar/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/NERC-CEH/laggar/graph/badge.svg)](https://app.codecov.io/gh/NERC-CEH/laggar)
<!-- badges: end -->

# laggar <a href="https://nerc-ceh.github.io/laggar/"><img src="man/figures/logo.png" align="right" height="102" alt="laggar website" /></a>

Code for creating matrices of environmental variables at varying lags, to enable scalar-on-function regression within the mgcv pacakge. The statistical method follows the method of Miller et al ([2025](https://doi.org/10.48550/arXiv.2508.07915)).

To install the package, use the following code:


```
# install.packages("remotes")
remotes::install_github("NERC-CEH/laggar")
```

