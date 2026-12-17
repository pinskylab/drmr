# Draw the random effects of a simulation

Draws `z_t`, `z_i`, and `z_s` as in `drm.stan`, unless `pars` already
contains them.

## Usage

``` r
draw_re(pars, dat)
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

`pars` with the random effects added.

## Author

lcgodoy
