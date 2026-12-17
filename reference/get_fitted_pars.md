# Names of the fitted parameters that a function needs

Lists the parameters to take from the draws of a fitted DRM (or SDM).
[`summary()`](https://rdrr.io/r/base/summary.html),
[`mcmc_diag()`](https://pinskylab.github.io/drmr/reference/mcmc_diag.md),
and [`draws()`](https://pinskylab.github.io/drmr/reference/draws.md)
(which the plot method uses) start from the list that
`get_fitted_pars()` gives.
[`predict()`](https://rdrr.io/r/stats/predict.html) uses the same list,
but for a DRM it drops `sigma_i`, which `predict.stan` does not need.
`fitted_pars_lambda()` gives the inputs that
[`ages_edens()`](https://pinskylab.github.io/drmr/reference/age_dens.md)
and
[`get_adults()`](https://pinskylab.github.io/drmr/reference/get_adults.md)
need, and `fitted_pars_ll()` gives the inputs that
[`log_lik()`](https://pinskylab.github.io/drmr/reference/loglik.md) and
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) need.

## Usage

``` r
get_fitted_pars(dat, model = "drm")

fitted_pars_drm(dat)

fitted_pars_sdm(dat)

fitted_pars_lambda(dat)

fitted_pars_ll(dat)
```

## Arguments

- dat:

  A `list` containing the data and prior parameters, typically generated
  by
  [`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md)
  or
  [`make_data_sdm()`](https://pinskylab.github.io/drmr/reference/make_data_sdm.md).

- model:

  A `character` string specifying the model type. Must be either "drm"
  or "sdm". Defaults to "drm".

## Value

a `character` vector with the names of the parameters.

## Details

`fitted_pars_lambda()` also needs the element `proj` in `dat`: 1 if the
densities are also computed for new data, and 0 otherwise.

## Author

lcgodoy
