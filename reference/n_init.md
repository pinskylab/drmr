# Number of initial log-densities

With density dependence, the first time point needs the densities of
ages 1 to `n_ages`. Without it, recruitment gives the density of age 1,
so the first time point needs ages 2 to `n_ages` only.

## Usage

``` r
n_init(n_ages, rec_dd)
```

## Arguments

- n_ages:

  an `integer` indicating the number of ages for the underlying
  population dynamic model.

- rec_dd:

  0 for Ricker, 1 for Beverton-Holt, and 2 for no density dependence.

## Value

A `numeric` scalar.

## Author

lcgodoy
