# Density-dependent recruitment as in drm.stan

Density-dependent recruitment as in drm.stan

## Usage

``` r
dd_rec(psi, ssb, kappa, rec_dd)
```

## Arguments

- psi:

  log-recruitment linear predictor at one time point, one value per
  site.

- ssb:

  spawning stock biomass at the previous time point, one value per site.

- kappa:

  density-dependence parameter.

- rec_dd:

  0 for Ricker and 1 for Beverton-Holt.

## Value

a `numeric` vector of expected recruits. Recruits are zero where `ssb`
is not above `1e-10`.

## Author

lcgodoy
