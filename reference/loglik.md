# Computing the log-likelihood function fot `adrm` and `sdm` objets.

Computing the log-likelihood function fot `adrm` and `sdm` objets.

## Usage

``` r
log_lik(x, cores = 1)

# S3 method for class 'adrm'
log_lik(x, cores = 1)

# S3 method for class 'sdm'
log_lik(x, cores = 1)
```

## Arguments

- x:

  An object of class `drmrmodels` (`adrm` or `sdm`). Typically, the
  output of a
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  or
  [`fit_sdm()`](https://pinskylab.github.io/drmr/reference/fit_sdm.md)
  call.

- cores:

  number of threads used for the computations. If four chains were used
  to fit the model, then four (or less) threads are recommended.

## Value

an object of class `"CmdStanGQ"` containing the log-likelihood function
evaluated at each data point given each sample from the posterior.

## Author

lcgodoy
