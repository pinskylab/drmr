# Make data for DRM stan models

This function creates the `list` used as the input for the `stan` model.

## Usage

``` r
make_data(
  y,
  time,
  site,
  init_data = numeric(0),
  f_mort,
  m = -log(0.7),
  x_t,
  x_m,
  x_r,
  n_ages = 2,
  age_selectivity,
  ages_movement,
  adj_mat = matrix(0, ncol = 1, nrow = 1),
  areas = NULL,
  amat = NULL,
  weight = NULL,
  .toggles,
  .priors,
  family = "gamma"
)
```

## Arguments

- y:

  a `numeric vector` of species' densities.

- time:

  a `vector` indicating the time point associated to each element of
  `y`.

- site:

  a `vector` indicating the sites associated to each element of `y`.

- init_data:

  an optional vector with the log-densities at the first time point.
  Without density dependence, give ages 2 to `n_ages` (length
  `n_ages - 1`). With density dependence, give ages 1 to `n_ages`
  (length `n_ages`).

- f_mort:

  an optional `matrix` informing the instantaneous fishing mortality
  rates at each age (rows) and time point (columns).

- m:

  a `numeric` value corresponding to the instantaneous natural mortality
  rate. The default value for this is `-log(.7)`, as it implies a
  survival rate of 0.70 between age classes.

- x_t:

  a design `matrix` of variables associated to the probability of
  absence at each site/time.

- x_m:

  a design `matrix` of variables associated to survival.

- x_r:

  a design `matrix` of variables associated to recruitment.

- n_ages:

  an `integer` indicating the number of ages for the underlying
  population dynamic model.

- age_selectivity:

  a `numeric vector` with `n_ages` elements, where each element
  indicates the selectivity of a respective age. All the elements of
  this vector must lie between 0 and 1.

- ages_movement:

  An `integer` or a `numeric vector` specifying the ages at which
  individuals of the focal species are assumed to move. If
  `ages_movement` is an integer, individuals younger than this age are
  considered static (non-moving). If `ages_movement` is a numeric vector
  of length `n_ages`, it indicates movement capability for each age
  group. A value of `0` indicates the corresponding age group is static,
  while `1` indicates movement is allowed. For example,
  `c(0, 0, 1, 1, 0)` specifies that age groups 1, 2, and 5 are static,
  while 3 and 4 are mobile. If you omit `ages_movement`, age 1
  (recruits) is static and all other age groups move. This default is
  the same as `ages_movement = 2`.

- adj_mat:

  an adjacency `matrix` of dimensions `sites` \\\times\\ `sites`. Its
  elements are 1 if two sites are neighbors and zero otherwise. Its rows
  and columns follow the order of `levels(factor(site))`. Movement uses
  the values: entry \\(i, j)\\ is the relative rate at which individuals
  at site \\i\\ move to site \\j\\, and each row is scaled to sum to 1.
  The ICAR random effects (`sp_re`) use only which entries are positive,
  in either direction. If the sites form more than one connected group,
  each group gets its own sum-to-zero constraint and scaling factor, and
  each site with no neighbors gets an independent effect
  (Freni-Sterrantino et al., 2018). See
  [`icar_data()`](https://pinskylab.github.io/drmr/reference/icar_data.md).

- areas:

  an optional `numeric vector` with the area of each site. All values
  must be positive. `NULL` (the default) means an area of 1 for each
  site, with a warning when the model uses the areas. Two parts of the
  model use `areas`:

  - Movement converts density to abundance (density times area), moves
    the abundance, and converts it back to density. So movement does not
    change the total abundance. Individuals at a site with no neighbors
    stay at that site.

  - Density dependence with `acc_dd = 1` uses the mean SSB density of
    the region, weighted by area.

  Only the ratios between areas matter, so any unit works. We recommend
  a named vector: the function matches the names to the site names and
  ignores extra names. An unnamed vector must follow the order of
  `levels(factor(site))`, which is also the order of the rows of
  `adj_mat`.

- amat:

  a `numeric vector` of length `n_ages` specifying the maturity-at-age.

- weight:

  a `numeric vector` of length `n_ages` specifying the weight-at-age.

- .toggles:

  a `list` of toggles for model components. The components are:

  - `rho_mu`: 1 to explicitly relate rho to mu and 0 otherwise.

  - `cloglog`: 1 to use the complementary log-log and 0 for the logit
    link function for the absence probabilities.

  - `movement`: 1 to allow for (adjacent) movement; 0 for static.

  - `est_surv`: 1 to estimate mortality and 0 otherwise.

  - `est_init`: 1 to estimate initial values for lambda and 0 otherwise.

  - `minit`: 1 to use mortality to estimate initial age classes and 0
    otherwise. With density-dependent recruitment, 1 starts from the
    equilibrium age structure at the first time point, and 2 starts from
    the equilibrium age structure times a scale \\d\\ that the model
    estimates, with \\\log d \sim N(\\`pr_linit_scale_mu`,
    `pr_linit_scale_sd`\\)\\. The value 2 needs density-dependent
    recruitment.

  - `rec_dd`: "ricker" for Ricker, "bh" for Beverton-Holt, and "none"
    (default) for no density dependence.

  - `acc_dd`: 0 for recruitment to depend on the SSB of the patch
    (default), and 1 for recruitment to depend on the "global" (i.e.,
    the whole study region) SSB. The global SSB is the mean SSB density
    of the patches, weighted by `areas`.

  - `ar_re`: a `character`. It assumes one of the following values:
    "none" no AR, "rec" AR(1) for recruitment, "surv" AR(1) for survival
    (only works when `est_surv` is on), "dens" AR(1) for density.

  - `iid_re`: a `character`. It assumes one of the following values:
    "none" no IID random effect, "rec" IID random effect for
    recruitment, "surv" IID random effect for survival (only works when
    `est_surv` is on), "dens" IID random effect for density.

  - `sp_re`: a `character`. It assumes one of the following values:
    "none" no ICAR random effect, "rec" ICAR random effect for
    recruitment, "surv" ICAR random effect for survival (only works when
    `est_surv` is on), "dens" ICAR random effect for density.

- .priors:

  a `list` of priors hyperparameters. A prior of the regression
  coefficients (`pr_beta_*`) takes one value, which applies to all the
  coefficients, or one value for each column of its design matrix. The
  scales of the priors on the random effect SDs (`pr_sigma_*_scale`)
  must be positive.

- family:

  a `character` specifying the family of the probability distribution
  assumed for density. The options are:

  - `"gamma"` (default): gamma parametrized in terms of its mean;

  - `"lognormal"`: log-normal parametrized in terms of its mean;

  - `"loglogistic"`: log-logistic parametrized in terms of its median
    (usual parametrization) and shape `phi`. Its mean is finite only
    when `phi` \> 1.

## Value

A `list` containing the data and settings to be used as input for the
Stan model.

## Details

The function sorts the data by site and then by time.

## Author

lcgodoy
