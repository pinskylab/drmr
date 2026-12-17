# Get nodes for ICAR spatial random effects

Two sites are neighbors if either entry of `adj` for the pair is
positive. The diagonal is ignored.

## Usage

``` r
get_nodes(adj)
```

## Arguments

- adj:

  adjacency `matrix`. Two sites are neighbors if either entry for the
  pair is positive. Weights and the diagonal are ignored.

## Value

A `list` containing the number of edges and the neighbors. Each pair of
neighbors appears once, so the ICAR precision is the graph Laplacian,
the matrix that
[`get_scaling()`](https://pinskylab.github.io/drmr/reference/get_scaling.md)
uses.

## Author

lcgodoy
