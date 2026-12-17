# Predictions based on SDM.

Considering a new dataset (across the same sites), computes predictions
based on a fitted SDM.

## Usage

``` r
# S3 method for class 'sdm'
predict(object, newdata, type = "predictive", seed = 1, cores = 1, ...)
```

## Arguments

- object:

  The output of a
  [fit_sdm](https://pinskylab.github.io/drmr/reference/fit_sdm.md) call.

- newdata:

  a `data.frame` with the dataset at which we wish to obtain
  predictions.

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

An object of class `CmdStanGQ` (from the `instantiate` package)
containing samples for the posterior predictive distribution for
predictions.

## Details

The function sorts `newdata` by site and time. Each site used to fit
`object` must appear exactly once in each year of `newdata`. All years
in `newdata` must come after the last training year. The years can have
gaps: the AR term, if any, also steps through the missing years.

The function builds the design matrices again from `newdata`. Terms that
depend on the data, such as
[`scale()`](https://rdrr.io/r/base/scale.html) or
[`poly()`](https://rdrr.io/r/stats/poly.html), take their values from
`newdata`, not from the training data. To standardize a covariate, use
the mean and standard deviation from the training data. A factor must
have the same levels as in the training data.

## See also

[`fit_sdm()`](https://pinskylab.github.io/drmr/reference/fit_sdm.md)

## Author

lcgodoy
