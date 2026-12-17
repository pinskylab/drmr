# Check an adjacency matrix

Check an adjacency matrix

## Usage

``` r
check_adj_mat(adj_mat, n_sites)
```

## Arguments

- adj_mat:

  adjacency `matrix`.

- n_sites:

  number of sites.

## Value

`adj_mat`, invisibly. The function stops if `adj_mat` does not have one
row and one column per site, or if it has values that are missing,
infinite, or negative.

## Author

lcgodoy
