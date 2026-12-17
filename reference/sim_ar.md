# Simulate a zero-mean AR(1) process

Follows `drm.stan`: \\z_1 = \sigma w_1\\ and \\z_t = \alpha z\_{t - 1} +
\sigma w_t\\, where the \\w_t\\ are independent standard normal draws.
The first value does not come from the stationary distribution.

## Usage

``` r
sim_ar(n_time, alpha, sigma)
```

## Arguments

- n_time:

  number of time points.

- alpha:

  autocorrelation parameter, between -1 and 1.

- sigma:

  conditional standard deviation.

## Value

a `numeric` vector of length `n_time`.

## Author

lcgodoy
