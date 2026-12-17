# Extract and Summarize Age-Specific Densities

Parses the `gq` element of the
[`ages_edens()`](https://pinskylab.github.io/drmr/reference/age_dens.md)
output to return a data frame of age-specific densities, indexed by age,
time, and patch.

## Usage

``` r
summarise_adens(object, ages = NULL, probs = c(0.05, 0.5, 0.95))
```

## Arguments

- object:

  An object of class `CmdStanGQ`.

- ages:

  An optional vector of integers. If provided, the output is filtered to
  include only these specific ages.

- probs:

  A numeric vector of quantiles to calculate. Defaults to c(0.05, 0.5,
  0.95).

## Value

A `data.frame` containing the summary statistics and parsed indices
(age, time, patch).
