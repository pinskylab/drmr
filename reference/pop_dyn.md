# Simulate population dynamics

Computes the expected density by age, time, and site. The function
follows the Stan functions `simplest`, `simplest_movement`,
`pop_rec_dd`, and `pop_rec_dd_movement` in `age_struct.stanfunctions`.

## Usage

``` r
pop_dyn(
  log_rec,
  log_surv,
  f,
  init,
  minit = 0,
  init_scale = 1,
  rec_dd = 2,
  kappa = NULL,
  amat = NULL,
  weight = NULL,
  acc_dd = 0,
  zeta = NULL,
  adj_mat = NULL,
  ages_movement = NULL,
  areas = NULL
)
```

## Arguments

- log_rec:

  a `n_time` by `n_sites` `matrix` with the log-recruitment linear
  predictor (\\\psi\_{t, i}\\).

- log_surv:

  a `n_time` by `n_sites` `matrix` with the log-survival (\\\log s\_{t,
  i}\\).

- f:

  a `n_ages` by `n_time` `matrix` with the instantaneous fishing
  mortality rates.

- init:

  a `numeric` vector with the log-densities at the first time point:
  ages 2 to `n_ages` without density dependence, and ages 1 to `n_ages`
  with it.

- minit:

  1 to start from the age structure that survival implies at the first
  time point (with density dependence, the equilibrium age structure),
  and 0 to use `init`. With density dependence, 2 starts from the
  equilibrium age structure times `init_scale`.

- init_scale:

  a positive scale for the equilibrium densities. The function uses it
  only if `minit = 2`.

- rec_dd:

  0 for Ricker, 1 for Beverton-Holt, and 2 for no density dependence.

- kappa:

  density-dependence parameter.

- amat:

  maturity-at-age vector.

- weight:

  weight-at-age vector.

- acc_dd:

  1 to use the area-weighted mean SSB density of the whole region, and 0
  to use the SSB density of each site.

- zeta:

  probability of staying at the same site. `NULL` means no movement.

- adj_mat:

  a `n_sites` by `n_sites` adjacency `matrix`.

- ages_movement:

  a 0/1 vector of length `n_ages`. A value of 1 means the age group
  moves.

- areas:

  a positive `numeric` vector with the area of each site. `NULL` means 1
  for each site.

## Value

an `array` of expected densities with dimensions `n_ages`, `n_time`, and
`n_sites`.

## Details

These details follow the Stan code on purpose:

- Without density dependence, recruitment at the first time point is
  `exp(log_rec[1, ])`.

- With density dependence, `minit = 1` starts from the equilibrium age
  structure (see
  [`dd_init_eq()`](https://pinskylab.github.io/drmr/reference/dd_init_eq.md)),
  `minit = 2` multiplies that age structure by `init_scale`, and
  `minit = 0` takes the densities of ages 1 to `n_ages` from `init`.

- Movement is `zeta * x + (1 - zeta) * solve(A) %*% t(W) %*% A %*% x`,
  where `W` is the row-standardized adjacency matrix and `A` is
  `diag(areas)`. So the `(1 - zeta)` share of the abundance at each site
  moves to its neighbors in proportion to the values in its row of
  `adj_mat` (in equal parts for a 0/1 matrix), and the total abundance
  (density times area) stays the same. For a site with no neighbors, `W`
  has a 1 on the diagonal, so its individuals stay there.

- With `acc_dd = 1`, the SSB is the mean SSB density of the sites,
  weighted by `areas`.

## Author

lcgodoy
