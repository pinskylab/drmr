# Stock-Recruitment Curves for DD Models

Computes expected recruitment across a grid of Spawning Stock Biomass
(density) values, optionally conditioned on environmental regimes.

## Usage

``` r
dd_curves(object, ...)

# S3 method for class 'adrm'
dd_curves(
  object,
  density_grid = NULL,
  newdata = NULL,
  n_pts = 100,
  summary = TRUE,
  prob = 0.9,
  ...
)
```

## Arguments

- object:

  The output from the
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  function.

- ...:

  Additional arguments passed to methods.

- density_grid:

  A numeric vector of density values to evaluate. If `NULL`, a default
  sequence is generated from 0 to the maximum observed response.

- newdata:

  An optional `data.frame` of environmental covariates. Each row
  represents a distinct environmental regime.

- n_pts:

  Integer. Number of points for the default `density_grid` when it is
  not provided. Defaults to 100.

- summary:

  Logical. If `TRUE` (the default), returns the quantiles of the
  posterior predictions. If `FALSE`, returns the raw posterior draws.

- prob:

  A numeric scalar in \\(0, 1)\\ specifying the probability mass of the
  equal-tailed credible interval. Defaults to `0.9`, which produces a
  90% credible interval (i.e., the 5th and 95th percentiles) together
  with the median.

## Value

A `data.frame` of class `dd_curve` (if `summary = TRUE`) containing the
Stock-Recruitment evaluations.

## Details

The function builds the design matrix again from `newdata`. Terms that
depend on the data, such as
[`scale()`](https://rdrr.io/r/base/scale.html) or
[`poly()`](https://rdrr.io/r/stats/poly.html), take their values from
`newdata`, not from the training data. To standardize a covariate, use
the mean and standard deviation from the training data. A factor must
have the same levels as in the training data.

## Author

lcgodoy
