# Simulate from a DRM given a data list and parameters

The engine behind
[`sim_drm()`](https://pinskylab.github.io/drmr/reference/sim_drm.md) and
[`prior_pred_drm()`](https://pinskylab.github.io/drmr/reference/prior_pred_drm.md).
It follows the transformed parameters block of `drm.stan` and the random
number generator `drmsdm_rng`.

## Usage

``` r
model_sim(dat, pars)
```

## Arguments

- dat:

  a `list` created by
  [`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md).
  The function ignores the response `y`.

- pars:

  a named `list` of parameters. See
  [`sim_drm()`](https://pinskylab.github.io/drmr/reference/sim_drm.md).

## Value

A `list` with the elements below. Vectors follow the row order of `dat`:
by site, then by time.

- `y`: simulated densities.

- `mu`: expected density, \\\mu\_{t, i}\\.

- `rho`: probability of a zero, \\\rho\_{t, i}\\.

- `log_rec`: log-recruitment linear predictor, \\\psi\_{t, i}\\, with
  its random effects.

- `surv`: survival before fishing mortality, \\s\_{t, i}\\.

- `lambda`: expected density by age, time, and site.

- `pars`: `pars` plus the random effects drawn.

## Author

lcgodoy
