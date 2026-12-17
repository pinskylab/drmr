# Site areas for the Stan models

Site areas for the Stan models

## Usage

``` r
get_areas(dat)
```

## Arguments

- dat:

  the `data` element of an `adrm` object.

## Value

The `areas` element of `dat`. A fit from an earlier version of drmr has
no `areas`, so the function returns 1 for each site.
