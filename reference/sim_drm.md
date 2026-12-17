# Simulate data from a dynamic range model

Simulates densities from the DRM that
[`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
fits, for known parameter values. Use it for parameter-recovery studies
and other simulation studies. The data, column, family, formula, and
`...` arguments are the same as in
[`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md). To
fit the simulated data, call
[`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md) on
`sim$data` with the same arguments, plus `y_col` and `seed`, and without
`pars`.

## Usage

``` r
sim_drm(
  .data,
  time_col,
  site_col,
  pars,
  family = "gamma",
  formula_zero = ~1,
  formula_rec = ~1,
  formula_surv = NULL,
  y_col = "y",
  ...
)
```

## Arguments

- .data:

  A `data frame` containing the data for the model. The function sorts
  the rows by site and then by time.

- time_col:

  A `character` specifying the name of the column in `.data` that
  contains the time variable.

- site_col:

  A `character` specifying the name of the column in `.data` that
  contains the site variable.

- pars:

  a named `list` with the true parameter values. See Details.

- family:

  a `character` specifying the family of the probability distribution
  assumed for density. The options are:

  - `"gamma"` (default): gamma parametrized in terms of its mean;

  - `"lognormal"`: log-normal parametrized in terms of its mean;

  - `"loglogistic"`: log-logistic parametrized in terms of its median
    (usual parametrization) and shape `phi`. Its mean is finite only
    when `phi` \> 1.

- formula_zero:

  A `formula` specifying the model for the zero inflation component.
  Defaults to `~ 1` (intercept only).

- formula_rec:

  A `formula` specifying the model for the recruitment component.
  Defaults to `~ 1` (intercept only).

- formula_surv:

  A `formula` specifying the model for the survival component. If `NULL`
  (the default), no survival component is included.

- y_col:

  name of the column for the simulated densities. The function replaces
  an existing column with this name.

- ...:

  passed on to
  [`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md).
  For example: `n_ages`, `f_mort` (one row per age and one column per
  time point), `m`, `init_data`, `age_selectivity`, `ages_movement`,
  `adj_mat`, `areas`, `amat`, `weight`, and `.toggles`.

## Value

A `list` with four elements:

- `data`: `.data` sorted by site and time, with the simulated densities
  in column `y_col`.

- `latent`: a `data.frame` with the true latent values for each row of
  `data`: `psi` (log-recruitment linear predictor), `surv` (survival
  before fishing mortality), `mu` (expected density), and `rho`
  (probability of a zero).

- `lambda`: an `array` with the true expected density by age, time, and
  site. `lambda[1, , ]` is the recruitment.

- `pars`: `pars` plus the random effects drawn.

## Details

The function builds the model data with
[`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md).
Then it follows `drm.stan` step by step. Call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first to make the
results reproducible.

Give `pars` on the natural scale: standard deviations, not their
logarithms, and `alpha`, not its inverse hyperbolic tangent. The
exception is `log_init`, which holds the log-densities at the first time
point: ages 2 to `n_ages` without density dependence, and ages 1 to
`n_ages` with it. The elements that you need depend on the toggles:

- `beta_r` and `beta_t`: always.

- `phi`: always.

- `beta_s`: when `est_surv = 1`.

- `xi` (negative): when `rho_mu = 1`.

- `kappa`: when `rec_dd` is `"ricker"` or `"bh"`.

- `zeta`: when `movement = 1`.

- `log_init`: when `est_init = 1`. Otherwise, the simulation uses
  `init_data` from
  [`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md).

- `init_scale` (positive): when `minit = 2`.

- `alpha` and `sigma_t`: when `ar_re` is not `"none"`.

- `sigma_i`: when `iid_re` is not `"none"`.

- `sigma_s`: when `sp_re` is not `"none"`.

To fix a random effect instead of drawing it, give `z_t` (one value per
time point), `z_i`, or `z_s` (one value per site; the values of `z_i`
must sum to zero, and those of `z_s` must sum to zero within each
connected group of sites; sites with no neighbors are not constrained).

The data must have one row for each site and time point, and the time
points must be consecutive integers. To study missing surveys, set some
simulated values to `NA` before you fit the model.

## See also

[`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md),
[`ages_edens()`](https://pinskylab.github.io/drmr/reference/age_dens.md)

## Author

lcgodoy

## Examples

``` r
set.seed(2026)
grid <- expand.grid(site = 1:5, time = 1:30)
grid$temp <- rnorm(nrow(grid))
sim <- sim_drm(grid,
               time_col = "time",
               site_col = "site",
               formula_rec = ~ 1 + temp,
               formula_surv = ~ 1,
               n_ages = 4,
               .toggles = list(est_surv = 1, rho_mu = 0),
               pars = list(beta_r = c(1, 0.5), beta_s = 1,
                           beta_t = -2, phi = 5))
head(sim$data)
#>   site time       temp         y
#> 1    1    1  0.5205891  7.334160
#> 2    1    2 -2.5160890  3.003538
#> 3    1    3 -0.4082147  4.472121
#> 4    1    4  1.3470015 10.681315
#> 5    1    5 -0.3286720  6.150410
#> 6    1    6  1.9080838  3.452020
```
