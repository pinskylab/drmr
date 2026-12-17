# Generates an adjacency matrix

Generates an adjacency matrix

## Usage

``` r
gen_adj(x)
```

## Arguments

- x:

  the patches: an `sf` or `sfc` object with one polygon per patch. For
  1-D patches, `x` can also be a vector with one element per patch, in
  their order along the line.

## Value

An adjacency `matrix`. A patch with no neighbors, such as an island,
gets a row and a column of zeros.

## Author

lcgodoy
