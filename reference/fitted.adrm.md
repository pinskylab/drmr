# DRM fitted values

Calculates the "fitted values" associated to an `adrm` object. These
fitted values are useful for "hindcasts" and posterior predictive
checks.

## Usage

``` r
# S3 method for class 'adrm'
fitted(object, type = "predictive", cores = 1, ...)
```

## Arguments

- object:

  The output from the
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  function.

- type:

  type of predictions to be computed. Admitted values are

  - `"predictive"` (default): posterior predictive distribution;

  - `"expected"`: theoretical mean of the posterior predictive
    distribution;

  - `"latent"`: latent density (i.e., disregarding the observation
    error);

- cores:

  number of threads used for the computations. If four chains were used
  to fit the model, then four (or less) threads are recommended.

- ...:

  additional parameters to be passed to `$generate_quantities`

## Value

an object of class `"CmdStanGQ"` containing samples for the posterior
predictive distribution for the observed data.

## Author

lcgodoy
