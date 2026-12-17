# Simulate observed densities as in drm.stan

Follows `drmsdm_rng` in `lpdfs.stanfunctions`. Each value is zero with
probability `rho`. Otherwise, it comes from the family that `likelihood`
selects.

## Usage

``` r
sim_obs(mu, rho, likelihood, phi)
```

## Arguments

- mu:

  a `numeric` vector. It is the mean for codes 1 and 2, and the median
  for code 3.

- rho:

  a `numeric` vector with the probabilities of a zero.

- likelihood:

  1 (log-normal), 2 (gamma), or 3 (log-logistic).

- phi:

  the additional parameter of the likelihood.

## Value

a `numeric` vector with the same length as `mu`.

## Author

lcgodoy
