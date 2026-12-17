# Relationships between covariates and demographic processes

Evaluates and summarizes the relationships between explanatory variables
and recruitment, survival, or absence probability from a fitted DRM
model, or from the prior draws of
[`prior_pred_drm()`](https://pinskylab.github.io/drmr/reference/prior_pred_drm.md).

## Usage

``` r
effects_drm(object, ...)

# S3 method for class 'adrm'
effects_drm(
  object,
  process = c("rec", "surv", "pabs"),
  variable,
  newdata = NULL,
  n_pts = 100,
  summary = TRUE,
  prob = 0.9,
  ...
)

# S3 method for class 'prior_pred_drm'
effects_drm(
  object,
  process = c("rec", "surv", "pabs"),
  variable,
  newdata = NULL,
  n_pts = 100,
  summary = TRUE,
  prob = 0.9,
  ...
)
```

## Arguments

- object:

  The output of
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  or of
  [`prior_pred_drm()`](https://pinskylab.github.io/drmr/reference/prior_pred_drm.md).

- ...:

  Additional arguments passed to methods.

- process:

  A character string indicating the process to evaluate: `"rec"`
  (recruitment), `"surv"` (survival), or `"pabs"` (probability of
  absence).

- variable:

  A character vector with the name(s) of the focal variable(s) to
  examine.

- newdata:

  An optional `data.frame` containing the values for the focal
  variable(s). If `NULL`, a grid is generated automatically based on the
  observed range in the model matrix.

- n_pts:

  An integer specifying the number of points to generate for the
  sequence of each focal variable when `newdata` is `NULL`. Default is
  100.

- summary:

  Logical. If `TRUE` (the default), returns the quantiles of the
  posterior predictions. If `FALSE`, returns the raw posterior draws.

- prob:

  A numeric scalar in \\(0, 1)\\ specifying the probability mass of the
  equal-tailed credible interval. Defaults to `0.9`, which produces a
  90% credible interval (i.e., the 5th and 95th percentiles) together
  with the median.

## Value

A `data.frame` with the posterior summaries (or draws) for the specified
process. If `summary = TRUE`, it also receives the class `eff_drm` to
enable automated plotting.

## Details

The `effects_drm` function computes the predicted relationships across a
sequence of values for a focal variable (or variables), holding all
other non-focal variables in the model matrix at zero.

For `process = "pabs"`, the function uses the link function of the
model: the logit link, or the complementary log-log link when the model
has `cloglog = 1`. When the model has `rho_mu = 1` (the default), the
probability of absence also depends on the expected density \\\mu\\
through the term \\\xi \log(\mu)\\. The function leaves out this term,
so the curve is the probability of absence when \\\mu = 1\\.

For `process = "surv"`, the model must have `est_surv = 1`.

For the output of
[`prior_pred_drm()`](https://pinskylab.github.io/drmr/reference/prior_pred_drm.md),
the function uses the prior draws of the coefficients, so the intervals
are prior intervals. It uses all the draws, including those that
`nonfinite` flags: their parameter values are valid draws from the
priors.

When `summary = TRUE`, the function calculates an equal-tailed credible
interval and the median using
[`quantile2`](https://mc-stan.org/posterior/reference/quantile2.html),
which is highly optimized for posterior draws.

The function builds the design matrix again from `newdata`. Terms that
depend on the data, such as
[`scale()`](https://rdrr.io/r/base/scale.html) or
[`poly()`](https://rdrr.io/r/stats/poly.html), take their values from
`newdata`, not from the training data. To standardize a covariate, use
the mean and standard deviation from the training data. A factor must
have the same levels as in the training data.

## Author

lcgodoy
