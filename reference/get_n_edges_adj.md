# Number of non-zero entries of the movement matrix

Number of non-zero entries of the movement matrix

## Usage

``` r
get_n_edges_adj(dat)
```

## Arguments

- dat:

  a `list` with the elements `movement` and `adj_mat`, such as the
  output of
  [`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md)
  or the `data` element of an `adrm` object.

## Value

The number of non-zero entries of the movement matrix that the Stan
models build: one for each non-zero entry of `adj_mat` (two for each
pair of neighbors in a symmetric matrix), plus one on the diagonal for
each site with no neighbors. It is 0 without movement. Fits from earlier
versions of drmr stored a smaller count, so the functions that reuse a
fit call this function instead.
