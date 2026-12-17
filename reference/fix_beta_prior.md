# Match prior hyperparameters to the coefficients

Gives one hyperparameter for each column of a design matrix. A single
value applies to all the columns.

## Usage

``` r
fix_beta_prior(x, k, default, name)
```

## Arguments

- x:

  a `numeric` vector of hyperparameters.

- k:

  the number of columns of the design matrix.

- default:

  the value to use when `x` is empty.

- name:

  the name of the prior, for the error message.

## Value

A `numeric` vector with `k` elements. When `k` is 1, it is an `array` of
size 1, as Stan needs.

## Author

lcgodoy
