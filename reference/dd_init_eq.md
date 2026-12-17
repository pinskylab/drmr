# Equilibrium age structure with density-dependent recruitment

Computes the expected densities at the first time point for a population
at equilibrium. The function follows the Stan function `dd_init_eq` in
`age_struct.stanfunctions`.

## Usage

``` r
dd_init_eq(log_rec1, log_surv1, f1, mat_weight, kappa, rec_dd, acc_dd, areas)
```

## Arguments

- log_rec1:

  a `numeric` vector with the log-recruitment linear predictor at the
  first time point. It has one value for each site.

- log_surv1:

  a `numeric` vector with the log-survival at the first time point. It
  has one value for each site.

- f1:

  a `numeric` vector with the fishing mortality rates at the first time
  point. It has one value for each age.

- mat_weight:

  a `numeric` vector with the maturity times the weight at each age.

- kappa:

  density-dependence parameter.

- rec_dd:

  0 for Ricker and 1 for Beverton-Holt.

- acc_dd:

  1 to use the area-weighted mean SSB density of the whole region, and 0
  to use the SSB density of each site.

- areas:

  a positive `numeric` vector with the area of each site.

## Value

a `n_ages` by `n_sites` `matrix` with the expected densities.

## Details

The function uses the survival and recruitment rates of the first time
point, and it ignores movement. The survivorship \\\ell\_{a, i}\\ is the
fraction of recruits at site \\i\\ that survive to age \\a\\. The
spawning biomass per recruit is the sum of \\m_a w_a \ell\_{a, i}\\ over
the ages. The equilibrium recruitment \\R\\ solves \\R = h(\textrm{sbpr}
\times R)\\, where \\h\\ is the Ricker or the Beverton-Holt function. If
the population cannot persist, \\R = 0\\.

## Author

lcgodoy
