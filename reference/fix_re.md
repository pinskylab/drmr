# Random effects verbose to code

Random effects verbose to code

## Usage

``` r
fix_re(
  x,
  name = "random effect toggle",
  codes = c(none = 0, rec = 1, surv = 2, dens = 3)
)
```

## Arguments

- x:

  a `character` or `numeric` scalar.

- name:

  the name of the toggle, for the error message.

- codes:

  a named `numeric` vector with the valid codes.

## Value

A `numeric` scalar.

## Author

lcgodoy
