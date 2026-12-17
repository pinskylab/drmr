# Plot Diagnostics for DRM Models

Provides trace and density plots for the posterior draws of a DRM (or
SDM) model.

## Usage

``` r
# S3 method for class 'drmrmodels'
plot(x, variables = NULL, type = c("trace", "density"), ask = NULL, ...)
```

## Arguments

- x:

  An object of class `drmrmodels` (`adrm` or `sdm`). Typically, the
  output of a
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  or
  [`fit_sdm()`](https://pinskylab.github.io/drmr/reference/fit_sdm.md)
  call.

- variables:

  An optional character vector of parameter names to plot. If `NULL`,
  plots all.

- type:

  A character vector specifying which plots to draw: `"trace"`,
  `"density"`, or both.

- ask:

  Logical; if `TRUE`, the user is prompted before displaying the next
  plot. If `NULL` (the default), it is calculated dynamically based on
  the current graphical layout.

- ...:

  Additional graphical parameters passed to `plot`.
