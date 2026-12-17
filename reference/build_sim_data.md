# Build the model data for a simulation

Checks that the survival formula agrees with the `est_surv` toggle,
builds the design matrices from `.data`, and calls
[`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md).
The response is a placeholder, so the output holds no data on densities.

## Usage

``` r
build_sim_data(
  .data,
  time_col,
  site_col,
  family,
  formula_zero,
  formula_rec,
  formula_surv,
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
  `adj_mat`, `areas`, `amat`, `weight`, and `.toggles`.

## Value

a `list` created by
[`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md).

## See also

[`sim_drm()`](https://pinskylab.github.io/drmr/reference/sim_drm.md)

## Author

lcgodoy
