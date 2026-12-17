# Check the parameters of a simulation

Check the parameters of a simulation

## Usage

``` r
check_sim_pars(pars, dat)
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

## Value

`pars`, invisibly. The function stops if `pars` does not fit the model
that `dat` defines.

## Author

lcgodoy
