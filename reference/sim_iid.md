# Simulate an IID random effect as in drm.stan

Draws a sum-to-zero vector with marginal standard deviation `sigma`.
This is the prior on `z_i` in `drm.stan`.

## Usage

``` r
sim_iid(n_sites, sigma)
```

## Arguments

- n_sites:

  number of sites (at least 2).

- sigma:

  marginal standard deviation.

## Value

a `numeric` vector of length `n_sites` that sums to zero.

## Author

lcgodoy
