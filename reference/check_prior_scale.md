# Check the scales of priors

Stops with an error unless each named hyperparameter is a single finite
number greater than 0. Stan accepts a scale of 0 in the data block, so
this check is stricter than Stan's.

## Usage

``` r
check_prior_scale(priors, scale_names)
```

## Arguments

- priors:

  a named `list` of prior hyperparameters.

- scale_names:

  a `character` vector with the names of the scales to check.

## Value

`priors`, unchanged and invisibly.

## Author

lcgodoy
