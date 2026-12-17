# SDM fitted values

Calculates the log-likelihood associated to a `sdm` obkect.

## Usage

``` r
# S3 method for class 'sdm'
fitted(object, type = "predictive", cores = 1, ...)
```

## Arguments

- object:

  The output of a
  [fit_sdm](https://pinskylab.github.io/drmr/reference/fit_sdm.md) call.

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
