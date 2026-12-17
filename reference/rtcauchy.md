# Random number generation from a truncated Cauchy distribution

Generates random numbers from a truncated Cauchy distribution. With
`location = 0` and the default `range`, this is the half-Cauchy
distribution.

## Usage

``` r
rtcauchy(n, location = 0, scale = 1, range = c(0, Inf))
```

## Arguments

- n:

  An `integer` specifying the number of random numbers to generate.

- location:

  A `numeric` scalar representing the location of the underlying Cauchy
  distribution. Defaults to 0.

- scale:

  A `numeric` scalar representing the scale of the underlying Cauchy
  distribution. Defaults to 1.

- range:

  A `numeric vector` of length 2 specifying the lower and upper
  truncation bounds. Defaults to `c(0, Inf)`, indicating truncation from
  below at 0.

## Value

A `numeric vector` of length `n` containing random numbers drawn from
the specified truncated Cauchy distribution.

## See also

[`stats::rcauchy()`](https://rdrr.io/r/stats/Cauchy.html),
[`stats::qcauchy()`](https://rdrr.io/r/stats/Cauchy.html)

## Author

lcgodoy
