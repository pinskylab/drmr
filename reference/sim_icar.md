# Simulate an ICAR random effect as in drm.stan

Draws `w` as in the prior on `w_s` in `drm.stan`. Within each connected
group of sites, `w` has the Gaussian density proportional to
\\\exp\\-0.5 \sum_k (w\_{n\_{1k}} - w\_{n\_{2k}})^2\\\\, where
\\(n\_{1k}, n\_{2k})\\ is column \\k\\ of `neighbors`, and sums to zero.
A site with no neighbors gets an independent standard normal value. The
function returns `sigma * w / sqrt(scaling)`, which is `z_s` in
`drm.stan`.

## Usage

``` r
sim_icar(neighbors, n_sites, sigma, scaling)
```

## Arguments

- neighbors:

  a `matrix` with 2 rows. Each column is a pair of neighbors, and each
  pair appears once (see
  [`icar_data()`](https://pinskylab.github.io/drmr/reference/icar_data.md)).

- n_sites:

  number of sites.

- sigma:

  standard deviation parameter (`sigma_s`).

- scaling:

  one scaling factor per site, from
  [`icar_data()`](https://pinskylab.github.io/drmr/reference/icar_data.md).

## Value

a `numeric` vector of length `n_sites`.

## Author

lcgodoy
