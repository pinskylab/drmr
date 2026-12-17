# Simulate from the prior predictive distribution of a DRM

Simulates densities from the prior predictive distribution of the DRM
that
[`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
fits. Use it for prior predictive checks: before you fit the model,
compare the simulated densities with the observed densities, or with
what you know about the species. The data, column, family, formula, and
`...` arguments are the same as in
[`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md).

## Usage

``` r
prior_pred_drm(
  .data,
  time_col,
  site_col,
  n_draws = 100,
  family = "gamma",
  formula_zero = ~1,
  formula_rec = ~1,
  formula_surv = NULL,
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

- n_draws:

  number of draws from the prior predictive distribution.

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

- ...:

  passed on to
  [`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md).
  For example: `n_ages`, `f_mort` (one row per age and one column per
  time point), `m`, `init_data`, `age_selectivity`, `ages_movement`,
  `adj_mat`, `areas`, `amat`, `weight`, `.toggles`, and `.priors`.

## Value

An object of class `prior_pred_drm`: a `list` with seven elements.

- `y_rep`: a `matrix` of simulated densities, with one row per draw and
  one column per row of `data`. You can use it as the `yrep` argument of
  the `ppc_*` functions in the bayesplot package.

- `pars`: a `draws_df` object (see
  [`posterior::as_draws_df()`](https://mc-stan.org/posterior/reference/draws_df.html))
  with one row per draw. It holds the parameters and the random effects.
  The names are the ones in the draws of a
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  output, for example `"phi[1]"` and `"beta_s[1,1]"`. The parameters are
  on their natural scale, except the scale of the initial densities with
  `minit = 2`. It is on the log scale, as `"log_init_scale[1]"`. With
  density-dependent recruitment, `"kappa[1]"` holds the
  density-dependence parameter.

- `data`: `.data` sorted by site and time.

- `nonfinite`: a `logical` vector with one value per draw. A value is
  `TRUE` when the draw has an `Inf`, `NaN`, or `NA` value in its
  simulated densities, expected densities, or probabilities of a zero.

- `priors`: a named `list` with the prior hyperparameters.

- `formulas`: a named `list` with `formula_zero`, `formula_rec`, and
  `formula_surv`.

- `model_data`: the `list` that
  [`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md)
  created, as in the `data` element of a
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  output.

To plot how recruitment, survival, or the probability of absence changes
with a covariate under the priors, use
[`effects_drm()`](https://pinskylab.github.io/drmr/reference/effects_drm.md)
on this object.

## Details

For each draw, the function draws one set of parameters from the priors
in `drm.stan`. Then it simulates densities as
[`sim_drm()`](https://pinskylab.github.io/drmr/reference/sim_drm.md)
does. The function builds the model data with
[`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md),
so `.priors` in `...` sets the priors. It does not use the observed
densities. Call [`set.seed()`](https://rdrr.io/r/base/Random.html) first
to make the results reproducible.

Priors with heavy tails can give extreme draws. Such a draw can overflow
and give `Inf`, `NaN`, or `NA` values. The function does not stop for
these draws. It flags them in `nonfinite` and gives one warning with
their number.

The data must have one row for each site and time point, and the time
points must be consecutive integers. The function is for the DRM only.

## See also

[`sim_drm()`](https://pinskylab.github.io/drmr/reference/sim_drm.md),
[`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md),
[`effects_drm()`](https://pinskylab.github.io/drmr/reference/effects_drm.md)

## Author

lcgodoy

## Examples

``` r
set.seed(2026)
pp <- prior_pred_drm(sum_fl,
                     time_col = "year",
                     site_col = "patch",
                     n_draws = 100,
                     formula_zero = ~ 1 + c_hauls,
                     formula_rec = ~ 1 + c_stemp + I(c_stemp * c_stemp),
                     n_ages = 4)
dim(pp$y_rep)
#> [1] 100 350
## proportion of zeros in each draw and in the data
summary(rowMeans(pp$y_rep == 0))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0000  0.1571  0.4971  0.4638  0.6736  0.9543 
mean(pp$data$dens == 0)
#> [1] 0.34
## recruitment as a function of bottom temperature, under the priors
plot(effects_drm(pp, process = "rec", variable = "c_stemp"))
```
