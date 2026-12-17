# Summary method for `pred_drmr` objects

Summary method for `pred_drmr` objects

## Usage

``` r
# S3 method for class 'pred_drmr'
summary(object, probs = c(0.05, 0.5, 0.95), ...)
```

## Arguments

- object:

  An object of class `pred_drmr`.

- probs:

  A numeric vector of quantiles to calculate. Defaults to c(0.05, 0.5,
  0.95).

- ...:

  Additional arguments passed to the `$summary()` method of the
  underlying `cmdstanr` object.
