# Data for the ICAR spatial random effects

Follows Freni-Sterrantino et al. (2018) for graphs that are not
connected. Each connected component with two or more sites gets its own
sum-to-zero constraint and its own scaling factor. The scaling makes the
geometric mean of the marginal variances of the scaled effect equal to 1
in each component. The marginal variance of a site depends on its
position in the graph. Each site with no neighbors gets an independent
standard normal effect. So `sigma_s` is a typical marginal standard
deviation of the spatial effect.

## Usage

``` r
icar_data(adj)
```

## Arguments

- adj:

  adjacency `matrix`. Two sites are neighbors if either entry for the
  pair is positive. Weights and the diagonal are ignored.

## Value

A `list` with the ICAR inputs for the Stan models: `N_edges`,
`neighbors`, `scaling` (one value per site: the scaling factor of its
component, or 1 for a site with no neighbors), `n_comp_s` (number of
components with two or more sites), `comp_size_s` (their sizes), and
`comp_order_s` (the sites, component by component, with the sites
without neighbors last).

## References

Freni-Sterrantino, A., Ventrucci, M., and Rue, H. (2018). A note on
intrinsic conditional autoregressive models for disconnected graphs.
*Spatial and Spatio-temporal Epidemiology*, 26, 25-34.

## Author

lcgodoy
