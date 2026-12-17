# Summary method for `aesd` objects

Summary method for `aesd` objects

## Usage

``` r
# S3 method for class 'aesd'
summary(object, probs = c(0.05, 0.5, 0.95), ...)
```

## Arguments

- object:

  An object of class `aesd`.

- probs:

  A numeric vector of quantiles to calculate. Defaults to c(0.05, 0.5,
  0.95).

- ...:

  Additional arguments passed to the `$summary()` method of the
  underlying `cmdstanr` object.
