# Random effects for one target process

Random effects for one target process

## Usage

``` r
re_at(pars, dat, target)
```

## Arguments

- pars:

  a named `list` of parameters. See
  [`sim_drm()`](https://pinskylab.github.io/drmr/reference/sim_drm.md).

- dat:

  a `list` created by
  [`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md),
  or the `data` element of a
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  output.

- target:

  1 for recruitment, 2 for survival, and 3 for density.

## Value

a `numeric` vector with one value for each row of `dat`.

## Author

lcgodoy
