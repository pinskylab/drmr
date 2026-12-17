# Make data for SDM stan models

This function creates the `list` used as the input for the `stan` model.

## Usage

``` r
make_data_sdm(
  y,
  time,
  site,
  x_t,
  x,
  adj_mat = matrix(0, ncol = 1, nrow = 1),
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

- x_t:

  a design `matrix` of variables associated to the probability of
  absence at each site/time.

- x:

  a design `matrix` of variables associated to the non-zero densities.

- adj_mat:

  an adjacency `matrix` of dimensions `sites` \\\times\\ `sites`. Its
  elements are 1 if two sites are neighbors and zero otherwise. Its rows
  and columns follow the order of `levels(factor(site))`. The ICAR
  random effects (`sp_re`) use only which entries are positive, in
  either direction. If the sites form more than one connected group,
  each group gets its own sum-to-zero constraint and scaling factor, and
  each site with no neighbors gets an independent effect
  (Freni-Sterrantino et al., 2018). See
  [`icar_data()`](https://pinskylab.github.io/drmr/reference/icar_data.md).

- .toggles:

  a `list` of toggles for model components. The components are:

  - `cloglog`: 1 to use the complementary log-log and 0 for the logit
    link function for the absence probabilities.

  - `ar_re`: 1 to incorporate an AR(1) process to density and 0
    otherwise.

  - `iid_re`: 1 to incorporate a site specific IID random effect to
    density and 0 otherwise.

  - `sp_re`: 1 to incorporate a site specific ICAR random effect to
    density and 0 otherwise.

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
