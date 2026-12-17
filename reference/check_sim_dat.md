# Check a data list before a simulation

Check a data list before a simulation

## Usage

``` r
check_sim_dat(dat)
```

## Arguments

- dat:

  a `list` created by
  [`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md),
  or the `data` element of a
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  output.

## Value

`dat`, invisibly. The function stops if it cannot simulate from `dat`.

## Author

lcgodoy
