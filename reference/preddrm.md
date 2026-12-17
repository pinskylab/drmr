# Predictions based on DRM.

Considering a new dataset (across the same sites), computes predictions
based on a fitted DRM.

## Usage

``` r
# S3 method for class 'adrm'
predict(
  object,
  newdata,
  past_data,
  f_test,
  type = "predictive",
  seed = 1,
  cores = 1,
  ...
)
```

## Arguments

- object:

  The output from the
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  function.

- newdata:

  a `data.frame` with the dataset at which we wish to obtain
  predictions.

- past_data:

  a `data.frame` with the dataset from the last year used in model
  fitting. Only needed when `f_test` is not missing or when estimating
  survival.

- f_test:

  a `matrix` informing the instantaneous fishing mortality rates at each
  age (rows) and time point (columns).

- type:

  type of predictions to be computed. Admitted values are

  - `"predictive"` (default): posterior predictive distribution;

  - `"expected"`: theoretical mean of the posterior predictive
    distribution;

  - `"latent"`: latent density (i.e., disregarding the observation
    error);

- seed:

  a seed used for the predictions. Predictions are obtained through
  Monte Carlo samples from the posterior predictive distribution.
  Therefore, a `seed` is needed to ensure the results' reproducibility.

- cores:

  number of threads used for the computations. If four chains were used
  to fit the model, then four (or less) threads are recommended.

- ...:

  additional parameters to be passed to `$generate_quantities`

## Value

an object of class `"CmdStanGQ"` containing samples for the posterior
predictive distribution for predictions.

## Details

The function sorts `newdata` by site, in the site order of the training
data, and then by time. Each site used to fit `object` must appear
exactly once in each year of `newdata`. The years in `newdata` must be
consecutive and must start in the year after the last training year.

The function builds the design matrices again from `newdata`. Terms that
depend on the data, such as
[`scale()`](https://rdrr.io/r/base/scale.html) or
[`poly()`](https://rdrr.io/r/stats/poly.html), take their values from
`newdata`, not from the training data. To standardize a covariate, use
the mean and standard deviation from the training data. A factor must
have the same levels as in the training data.

## See also

[`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)

## Author

lcgodoy
