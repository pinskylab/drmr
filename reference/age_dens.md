# Age-specific expected densities based on DRM.

Age-specific expected densities based on DRM.

## Usage

``` r
ages_edens(object, newdata = NULL, f_test = NULL, cores = 1)
```

## Arguments

- object:

  The output from the
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  function.

- newdata:

  a `data.frame` with the dataset at which we wish to obtain
  predictions.

- f_test:

  a `matrix` informing the instantaneous fishing mortality rates at each
  age (rows) and time point (columns).

- cores:

  number of threads used for the computations. If four chains were used
  to fit the model, then four (or less) threads are recommended.

## Value

an object of class `"CmdStanGQ"` containing samples for the posterior
predictive distribution for forecasting.

## Details

The function builds the design matrices again from `newdata`. Terms that
depend on the data, such as
[`scale()`](https://rdrr.io/r/base/scale.html) or
[`poly()`](https://rdrr.io/r/stats/poly.html), take their values from
`newdata`, not from the training data. To standardize a covariate, use
the mean and standard deviation from the training data. A factor must
have the same levels as in the training data.

## Author

lcgodoy
