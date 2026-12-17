# Draw parameters from the priors in drm.stan

Draws one set of parameters from the priors in the model block of
`drm.stan`. The names and scales are the ones that
[`sim_drm()`](https://pinskylab.github.io/drmr/reference/sim_drm.md)
expects.

## Usage

``` r
prior_pars(dat)
```

## Arguments

- dat:

  a `list` created by
  [`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md),
  or the `data` element of a
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  output.

## Value

a named `list` of parameters.

## See also

[`prior_pred_drm()`](https://pinskylab.github.io/drmr/reference/prior_pred_drm.md),
[`sim_drm()`](https://pinskylab.github.io/drmr/reference/sim_drm.md)

## Author

lcgodoy
