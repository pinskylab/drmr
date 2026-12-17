# MCMC convergence diagnostics for `adrm` and `sdm` objects

MCMC convergence diagnostics for `adrm` and `sdm` objects

## Usage

``` r
mcmc_diag(x, ...)

# S3 method for class 'drmrmodels'
mcmc_diag(x, ...)

# S3 method for class 'drmrdiag'
summary(object, ...)
```

## Arguments

- x:

  An object of class `drmrmodels` (`adrm` or `sdm`). Typically, the
  output of a
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  or
  [`fit_sdm()`](https://pinskylab.github.io/drmr/reference/fit_sdm.md)
  call.

- ...:

  For `mcmc_diag()`, additional arguments passed to the `$summary()`
  method of the underlying `cmdstanr` object.
  [`summary()`](https://rdrr.io/r/base/summary.html) ignores them.

- object:

  An object of class `drmrdiag`, the output of `mcmc_diag()`.

## Value

`mcmc_diag()` returns an object of class `"drmrdiag"`.
[`summary()`](https://rdrr.io/r/base/summary.html) prints the parameters
with possible convergence problems and returns them invisibly, as a
`list`.

## Author

lcgodoy
