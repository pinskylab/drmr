# Density of adults in reproductive age

Computes posterior samples of the density (or abundance, depending on
the response variable) of **adults in reproductive age** at each site
and time point used to fit an `adrm` object. When the weight at age
(`weight`) is provided at the time of fitting, the output is the
**biomass** of adults in reproductive age instead, a quantity known as
the Spawning Stock Biomass (SSB) in fisheries science.

## Usage

``` r
get_adults(object, ...)

# S3 method for class 'adrm'
get_adults(object, cores = 1, ...)
```

## Arguments

- object:

  The output from the
  [`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
  function.

- ...:

  additional parameters to be passed to `$generate_quantities`

- cores:

  number of threads used for the computations. If four chains were used
  to fit the model, then four (or less) threads are recommended.

## Value

An object of class `pred_drmr`, which is a `list` with the elements:

- `gq`: a `"CmdStanGQ"` object containing the posterior samples of the
  adults in reproductive age (variable `adults`).

- `spt`: a `data.frame` identifying the site and time associated with
  each element of `adults`.

Its `summary` method returns a `data.frame` with posterior summaries for
each site and time point.

## Details

For each site \\s\\ and time \\t\\, the adults in reproductive age are
given by \$\$\sum\_{a = 1}^{A} m_a w_a \lambda\_{a, t, s},\$\$ where
\\\lambda\_{a, t, s}\\ is the expected density at age \\a\\ (see
[`ages_edens()`](https://pinskylab.github.io/drmr/reference/age_dens.md)),
\\m_a\\ is the maturity at age (`amat`), and \\w_a\\ is the weight at
age (`weight`). If `amat` was not provided at the time of fitting, all
ages are assumed to be in reproductive age. Similarly, if `weight` was
not provided, \\w_a = 1\\ for all ages. See
[`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md)
for details.

When density dependence is enabled, this is the quantity driving
recruitment: the adults at time \\t\\ produce the recruits at time \\t +
1\\. If recruitment depends on the adults from the whole region
(`acc_dd = 1`), the relevant quantity at each time point is the mean of
the adults across sites, weighted by the site areas (see the `areas`
argument of
[`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md)).
Contrasting these samples with the curves from
[`dd_curves()`](https://pinskylab.github.io/drmr/reference/dd_curves.md)
helps assess the range of densities (or biomass) informing the
density-dependence relationship.

The adults are computed from the latent age-specific densities.
Therefore, they do not account for the selectivity at age, the
observation error, or random effects acting directly on the density
(i.e., `"dens"`).

## See also

[`dd_curves()`](https://pinskylab.github.io/drmr/reference/dd_curves.md),
[`ages_edens()`](https://pinskylab.github.io/drmr/reference/age_dens.md),
[`make_data()`](https://pinskylab.github.io/drmr/reference/make_data.md)

## Author

lcgodoy

## Examples

``` r
# \donttest{
if (instantiate::stan_cmdstan_exists()) {
  data(sum_fl)
  fit <- fit_drm(.data = sum_fl,
                 y_col = "y",
                 time_col = "year",
                 site_col = "patch",
                 .toggles = list(rec_dd = "ricker"),
                 seed = 2025)
  summary(get_adults(fit))
}
#> Running MCMC with 4 sequential chains...
#> 
#> Chain 1 Iteration:    1 / 2000 [  0%]  (Warmup) 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: Exception: gamma_lpdf: Inverse scale parameter[2] is 0, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 1 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: Exception: gamma_lpdf: Inverse scale parameter[2] is 0, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 1 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: Exception: gamma_lpdf: Inverse scale parameter[2] is 0, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 1 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: Exception: gamma_lpdf: Inverse scale parameter[3] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 1 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: Exception: gamma_lpdf: Inverse scale parameter[3] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 1 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: Exception: gamma_lpdf: Inverse scale parameter[3] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 1 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: Exception: gamma_lpdf: Inverse scale parameter[2] is 0, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 1 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 1 Exception: Exception: gamma_lpdf: Inverse scale parameter[3] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 1 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 1 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 1 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 1 
#> Chain 1 Iteration:  100 / 2000 [  5%]  (Warmup) 
#> Chain 1 Iteration:  200 / 2000 [ 10%]  (Warmup) 
#> Chain 1 Iteration:  300 / 2000 [ 15%]  (Warmup) 
#> Chain 1 Iteration:  400 / 2000 [ 20%]  (Warmup) 
#> Chain 1 Iteration:  500 / 2000 [ 25%]  (Warmup) 
#> Chain 1 Iteration:  600 / 2000 [ 30%]  (Warmup) 
#> Chain 1 Iteration:  700 / 2000 [ 35%]  (Warmup) 
#> Chain 1 Iteration:  800 / 2000 [ 40%]  (Warmup) 
#> Chain 1 Iteration:  900 / 2000 [ 45%]  (Warmup) 
#> Chain 1 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
#> Chain 1 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
#> Chain 1 Iteration: 1100 / 2000 [ 55%]  (Sampling) 
#> Chain 1 Iteration: 1200 / 2000 [ 60%]  (Sampling) 
#> Chain 1 Iteration: 1300 / 2000 [ 65%]  (Sampling) 
#> Chain 1 Iteration: 1400 / 2000 [ 70%]  (Sampling) 
#> Chain 1 Iteration: 1500 / 2000 [ 75%]  (Sampling) 
#> Chain 1 Iteration: 1600 / 2000 [ 80%]  (Sampling) 
#> Chain 1 Iteration: 1700 / 2000 [ 85%]  (Sampling) 
#> Chain 1 Iteration: 1800 / 2000 [ 90%]  (Sampling) 
#> Chain 1 Iteration: 1900 / 2000 [ 95%]  (Sampling) 
#> Chain 1 Iteration: 2000 / 2000 [100%]  (Sampling) 
#> Chain 1 finished in 3.7 seconds.
#> Chain 2 Iteration:    1 / 2000 [  0%]  (Warmup) 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: Exception: gamma_lpdf: Inverse scale parameter[2] is 0, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 2 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: Exception: gamma_lpdf: Inverse scale parameter[2] is 0, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 2 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: Exception: gamma_lpdf: Inverse scale parameter[3] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 2 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: Exception: gamma_lpdf: Inverse scale parameter[3] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 2 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: Exception: gamma_lpdf: Inverse scale parameter[3] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 2 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: Exception: gamma_lpdf: Inverse scale parameter[3] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 2 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 2 Exception: Exception: gamma_lpdf: Inverse scale parameter[2] is 0, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 2 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 2 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 2 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 2 
#> Chain 2 Iteration:  100 / 2000 [  5%]  (Warmup) 
#> Chain 2 Iteration:  200 / 2000 [ 10%]  (Warmup) 
#> Chain 2 Iteration:  300 / 2000 [ 15%]  (Warmup) 
#> Chain 2 Iteration:  400 / 2000 [ 20%]  (Warmup) 
#> Chain 2 Iteration:  500 / 2000 [ 25%]  (Warmup) 
#> Chain 2 Iteration:  600 / 2000 [ 30%]  (Warmup) 
#> Chain 2 Iteration:  700 / 2000 [ 35%]  (Warmup) 
#> Chain 2 Iteration:  800 / 2000 [ 40%]  (Warmup) 
#> Chain 2 Iteration:  900 / 2000 [ 45%]  (Warmup) 
#> Chain 2 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
#> Chain 2 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
#> Chain 2 Iteration: 1100 / 2000 [ 55%]  (Sampling) 
#> Chain 2 Iteration: 1200 / 2000 [ 60%]  (Sampling) 
#> Chain 2 Iteration: 1300 / 2000 [ 65%]  (Sampling) 
#> Chain 2 Iteration: 1400 / 2000 [ 70%]  (Sampling) 
#> Chain 2 Iteration: 1500 / 2000 [ 75%]  (Sampling) 
#> Chain 2 Iteration: 1600 / 2000 [ 80%]  (Sampling) 
#> Chain 2 Iteration: 1700 / 2000 [ 85%]  (Sampling) 
#> Chain 2 Iteration: 1800 / 2000 [ 90%]  (Sampling) 
#> Chain 2 Iteration: 1900 / 2000 [ 95%]  (Sampling) 
#> Chain 2 Iteration: 2000 / 2000 [100%]  (Sampling) 
#> Chain 2 finished in 5.1 seconds.
#> Chain 3 Iteration:    1 / 2000 [  0%]  (Warmup) 
#> Chain 3 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 3 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 3 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 3 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 3 
#> Chain 3 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 3 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 3 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 3 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 3 
#> Chain 3 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 3 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 3 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 3 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 3 
#> Chain 3 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 3 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 3 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 3 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 3 
#> Chain 3 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 3 Exception: Exception: gamma_lpdf: Inverse scale parameter[3] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 3 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 3 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 3 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 3 
#> Chain 3 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 3 Exception: Exception: gamma_lpdf: Inverse scale parameter[3] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 3 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 3 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 3 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 3 
#> Chain 3 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 3 Exception: Exception: gamma_lpdf: Inverse scale parameter[4] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 3 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 3 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 3 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 3 
#> Chain 3 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 3 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 3 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 3 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 3 
#> Chain 3 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 3 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 3 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 3 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 3 
#> Chain 3 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 3 Exception: Exception: gamma_lpdf: Inverse scale parameter[3] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 3 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 3 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 3 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 3 
#> Chain 3 Iteration:  100 / 2000 [  5%]  (Warmup) 
#> Chain 3 Iteration:  200 / 2000 [ 10%]  (Warmup) 
#> Chain 3 Iteration:  300 / 2000 [ 15%]  (Warmup) 
#> Chain 3 Iteration:  400 / 2000 [ 20%]  (Warmup) 
#> Chain 3 Iteration:  500 / 2000 [ 25%]  (Warmup) 
#> Chain 3 Iteration:  600 / 2000 [ 30%]  (Warmup) 
#> Chain 3 Iteration:  700 / 2000 [ 35%]  (Warmup) 
#> Chain 3 Iteration:  800 / 2000 [ 40%]  (Warmup) 
#> Chain 3 Iteration:  900 / 2000 [ 45%]  (Warmup) 
#> Chain 3 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
#> Chain 3 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
#> Chain 3 Iteration: 1100 / 2000 [ 55%]  (Sampling) 
#> Chain 3 Iteration: 1200 / 2000 [ 60%]  (Sampling) 
#> Chain 3 Iteration: 1300 / 2000 [ 65%]  (Sampling) 
#> Chain 3 Iteration: 1400 / 2000 [ 70%]  (Sampling) 
#> Chain 3 Iteration: 1500 / 2000 [ 75%]  (Sampling) 
#> Chain 3 Iteration: 1600 / 2000 [ 80%]  (Sampling) 
#> Chain 3 Iteration: 1700 / 2000 [ 85%]  (Sampling) 
#> Chain 3 Iteration: 1800 / 2000 [ 90%]  (Sampling) 
#> Chain 3 Iteration: 1900 / 2000 [ 95%]  (Sampling) 
#> Chain 3 Iteration: 2000 / 2000 [100%]  (Sampling) 
#> Chain 3 finished in 3.9 seconds.
#> Chain 4 Rejecting initial value:
#> Chain 4   Log probability evaluates to log(0), i.e. negative infinity.
#> Chain 4   Stan can't start sampling from this initial value.
#> Chain 4 Iteration:    1 / 2000 [  0%]  (Warmup) 
#> Chain 4 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 4 Exception: Exception: gamma_lpdf: Inverse scale parameter[2] is 0, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 4 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 4 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 4 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 4 
#> Chain 4 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 4 Exception: Exception: gamma_lpdf: Inverse scale parameter[2] is 0, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 4 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 4 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 4 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 4 
#> Chain 4 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 4 Exception: Exception: gamma_lpdf: Inverse scale parameter[3] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 4 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 4 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 4 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 4 
#> Chain 4 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 4 Exception: Exception: gamma_lpdf: Inverse scale parameter[3] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 4 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 4 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 4 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 4 
#> Chain 4 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 4 Exception: Exception: gamma_lpdf: Inverse scale parameter[6] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 4 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 4 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 4 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 4 
#> Chain 4 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 4 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 4 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 4 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 4 
#> Chain 4 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 4 Exception: gamma_lpdf: Random variable is 0, but must be positive finite! (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 428, column 2 to column 52)
#> Chain 4 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 4 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 4 
#> Chain 4 Iteration:  100 / 2000 [  5%]  (Warmup) 
#> Chain 4 Iteration:  200 / 2000 [ 10%]  (Warmup) 
#> Chain 4 Iteration:  300 / 2000 [ 15%]  (Warmup) 
#> Chain 4 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 4 Exception: Exception: gamma_lpdf: Inverse scale parameter[11] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 4 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 4 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 4 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 4 
#> Chain 4 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:
#> Chain 4 Exception: Exception: gamma_lpdf: Inverse scale parameter[9] is inf, but must be positive finite! (in '/tmp/RtmpILo0BJ/pkg-lib18b316b7d2ac/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
#> Chain 4 '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 2, column 0) (in '/tmp/RtmpCfObuG/model-25c06ee196e5.stan', line 430, column 2 to line 433, column 34)
#> Chain 4 If this warning occurs sporadically, such as for highly constrained variable types like covariance matrices, then the sampler is fine,
#> Chain 4 but if this warning occurs often then your model may be either severely ill-conditioned or misspecified.
#> Chain 4 
#> Chain 4 Iteration:  400 / 2000 [ 20%]  (Warmup) 
#> Chain 4 Iteration:  500 / 2000 [ 25%]  (Warmup) 
#> Chain 4 Iteration:  600 / 2000 [ 30%]  (Warmup) 
#> Chain 4 Iteration:  700 / 2000 [ 35%]  (Warmup) 
#> Chain 4 Iteration:  800 / 2000 [ 40%]  (Warmup) 
#> Chain 4 Iteration:  900 / 2000 [ 45%]  (Warmup) 
#> Chain 4 Iteration: 1000 / 2000 [ 50%]  (Warmup) 
#> Chain 4 Iteration: 1001 / 2000 [ 50%]  (Sampling) 
#> Chain 4 Iteration: 1100 / 2000 [ 55%]  (Sampling) 
#> Chain 4 Iteration: 1200 / 2000 [ 60%]  (Sampling) 
#> Chain 4 Iteration: 1300 / 2000 [ 65%]  (Sampling) 
#> Chain 4 Iteration: 1400 / 2000 [ 70%]  (Sampling) 
#> Chain 4 Iteration: 1500 / 2000 [ 75%]  (Sampling) 
#> Chain 4 Iteration: 1600 / 2000 [ 80%]  (Sampling) 
#> Chain 4 Iteration: 1700 / 2000 [ 85%]  (Sampling) 
#> Chain 4 Iteration: 1800 / 2000 [ 90%]  (Sampling) 
#> Chain 4 Iteration: 1900 / 2000 [ 95%]  (Sampling) 
#> Chain 4 Iteration: 2000 / 2000 [100%]  (Sampling) 
#> Chain 4 finished in 3.5 seconds.
#> 
#> All 4 chains finished successfully.
#> Mean chain execution time: 4.0 seconds.
#> Total execution time: 16.4 seconds.
#> 
#> Warning: 296 of 4000 (7.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Running standalone generated quantities after 4 MCMC chains, 1 chain at a time ...
#> 
#> Chain 1  Elapsed Time: 0.111 seconds (Generated Quantities) 
#> Chain 1 finished in 0.0 seconds.
#> Chain 2  Elapsed Time: 0.108 seconds (Generated Quantities) 
#> Chain 2 finished in 0.0 seconds.
#> Chain 3  Elapsed Time: 0.108 seconds (Generated Quantities) 
#> Chain 3 finished in 0.0 seconds.
#> Chain 4  Elapsed Time: 0.108 seconds (Generated Quantities) 
#> Chain 4 finished in 0.0 seconds.
#> 
#> All 4 chains finished successfully.
#> Mean chain execution time: 0.0 seconds.
#> Total execution time: 1.0 seconds.
#>     patch year     mean        sd     rhat    ess_bulk        q5      q50
#> 1       1 1982  1.01000  0.000000       NA          NA  1.010000  1.01000
#> 2       1 1983 13.16202  5.251847 1.537594    7.178370  7.740714 11.03533
#> 3       1 1984 62.07014 12.628970 1.082697   35.207267 43.377190 59.47848
#> 4       1 1985 53.27675 15.111072 1.528986    7.190087 28.778976 57.62592
#> 5       1 1986 33.31859  8.978395 1.464730    7.755691 22.378880 32.53106
#> 6       1 1987 62.97844 12.798401 1.200055   14.126943 46.442062 61.05786
#> 7       1 1988 48.02998 12.704275 1.528262    7.184182 27.036574 51.63600
#> 8       1 1989 37.68482  9.084458 1.474340    7.651315 23.934026 38.11088
#> 9       1 1990 59.83598 12.688092 1.410304    8.370611 41.424494 59.15394
#> 10      1 1991 44.92083 12.369025 1.528133    7.166186 23.463263 48.53195
#> 11      1 1992 42.90486  8.110128 1.310315   10.028919 28.118619 43.40048
#> 12      1 1993 55.18364 13.193888 1.508123    7.353614 32.813845 56.40758
#> 13      1 1994 43.07557 12.589139 1.528663    7.165225 21.925465 46.95848
#> 14      1 1995 48.22311  6.468482 1.076551   36.481463 36.958779 48.54996
#> 15      1 1996 51.30767 12.976067 1.526748    7.182683 30.093030 54.01384
#> 16      1 1997 42.50006 12.635323 1.528775    7.171523 22.070748 46.48851
#> 17      1 1998 51.68188  5.440515 1.047239 1026.246843 43.202477 51.55512
#> 18      1 1999 48.74820 12.232652 1.527989    7.157046 28.783140 51.85742
#> 19      1 2000 42.91668 12.446686 1.528376    7.182052 22.521823 46.78353
#> 20      1 2001 52.79029  5.569814 1.033714  118.768993 44.492179 52.41844
#> 21      1 2002 46.95944 11.899254 1.528197    7.166691 26.619645 50.41301
#> 22      1 2003 44.22113 11.679718 1.528577    7.177238 23.517611 47.58644
#> 23      1 2004 51.98300  6.839678 1.176678   15.580977 40.309727 51.88518
#> 24      1 2005 45.53254 12.364595 1.528217    7.169311 23.212358 49.46551
#> 25      1 2006 46.60525  9.792639 1.502141    7.366520 27.021281 48.56768
#> 26      1 2007 49.98758  8.877022 1.377409    8.747884 32.245857 51.21308
#> 27      1 2008 44.58080 13.039391 1.529479    7.180721 22.029750 49.00860
#> 28      1 2009 49.51197  7.301381 1.250796   11.650604 36.326610 49.55671
#> 29      1 2010 48.15931 10.327563 1.481561    7.540727 29.627866 50.55210
#> 30      1 2011 44.32982 13.272049 1.527332    7.195071 22.174271 48.87828
#> 31      1 2012 51.41604  5.775515 1.056145   51.667668 43.155987 51.10276
#> 32      1 2013 47.03340 11.012226 1.521124    7.217494 28.086583 49.97657
#> 33      1 2014 44.71672 12.946263 1.527532    7.171405 22.336060 49.04934
#> 34      1 2015 51.70068  5.811339 1.050903   65.602387 42.889082 51.80086
#> 35      1 2016 46.22927 11.619503 1.528093    7.172426 25.338977 49.62772
#> 36      2 1982  1.01000  0.000000       NA          NA  1.010000  1.01000
#> 37      2 1983 13.16202  5.251847 1.537594    7.178370  7.740714 11.03533
#> 38      2 1984 62.07014 12.628970 1.082697   35.207267 43.377190 59.47848
#> 39      2 1985 53.27675 15.111072 1.528986    7.190087 28.778976 57.62592
#> 40      2 1986 33.31859  8.978395 1.464730    7.755691 22.378880 32.53106
#> 41      2 1987 62.97844 12.798401 1.200055   14.126943 46.442062 61.05786
#> 42      2 1988 48.02998 12.704275 1.528262    7.184182 27.036574 51.63600
#> 43      2 1989 37.68482  9.084458 1.474340    7.651315 23.934026 38.11088
#> 44      2 1990 59.83598 12.688092 1.410304    8.370611 41.424494 59.15394
#> 45      2 1991 44.92083 12.369025 1.528133    7.166186 23.463263 48.53195
#> 46      2 1992 42.90486  8.110128 1.310315   10.028919 28.118619 43.40048
#> 47      2 1993 55.18364 13.193888 1.508123    7.353614 32.813845 56.40758
#> 48      2 1994 43.07557 12.589139 1.528663    7.165225 21.925465 46.95848
#> 49      2 1995 48.22311  6.468482 1.076551   36.481463 36.958779 48.54996
#> 50      2 1996 51.30767 12.976067 1.526748    7.182683 30.093030 54.01384
#> 51      2 1997 42.50006 12.635323 1.528775    7.171523 22.070748 46.48851
#> 52      2 1998 51.68188  5.440515 1.047239 1026.246843 43.202477 51.55512
#> 53      2 1999 48.74820 12.232652 1.527989    7.157046 28.783140 51.85742
#> 54      2 2000 42.91668 12.446686 1.528376    7.182052 22.521823 46.78353
#> 55      2 2001 52.79029  5.569814 1.033714  118.768993 44.492179 52.41844
#> 56      2 2002 46.95944 11.899254 1.528197    7.166691 26.619645 50.41301
#> 57      2 2003 44.22113 11.679718 1.528577    7.177238 23.517611 47.58644
#> 58      2 2004 51.98300  6.839678 1.176678   15.580977 40.309727 51.88518
#> 59      2 2005 45.53254 12.364595 1.528217    7.169311 23.212358 49.46551
#> 60      2 2006 46.60525  9.792639 1.502141    7.366520 27.021281 48.56768
#> 61      2 2007 49.98758  8.877022 1.377409    8.747884 32.245857 51.21308
#> 62      2 2008 44.58080 13.039391 1.529479    7.180721 22.029750 49.00860
#> 63      2 2009 49.51197  7.301381 1.250796   11.650604 36.326610 49.55671
#> 64      2 2010 48.15931 10.327563 1.481561    7.540727 29.627866 50.55210
#> 65      2 2011 44.32982 13.272049 1.527332    7.195071 22.174271 48.87828
#> 66      2 2012 51.41604  5.775515 1.056145   51.667668 43.155987 51.10276
#> 67      2 2013 47.03340 11.012226 1.521124    7.217494 28.086583 49.97657
#> 68      2 2014 44.71672 12.946263 1.527532    7.171405 22.336060 49.04934
#> 69      2 2015 51.70068  5.811339 1.050903   65.602387 42.889082 51.80086
#> 70      2 2016 46.22927 11.619503 1.528093    7.172426 25.338977 49.62772
#> 71      3 1982  1.01000  0.000000       NA          NA  1.010000  1.01000
#> 72      3 1983 13.16202  5.251847 1.537594    7.178370  7.740714 11.03533
#> 73      3 1984 62.07014 12.628970 1.082697   35.207267 43.377190 59.47848
#> 74      3 1985 53.27675 15.111072 1.528986    7.190087 28.778976 57.62592
#> 75      3 1986 33.31859  8.978395 1.464730    7.755691 22.378880 32.53106
#> 76      3 1987 62.97844 12.798401 1.200055   14.126943 46.442062 61.05786
#> 77      3 1988 48.02998 12.704275 1.528262    7.184182 27.036574 51.63600
#> 78      3 1989 37.68482  9.084458 1.474340    7.651315 23.934026 38.11088
#> 79      3 1990 59.83598 12.688092 1.410304    8.370611 41.424494 59.15394
#> 80      3 1991 44.92083 12.369025 1.528133    7.166186 23.463263 48.53195
#> 81      3 1992 42.90486  8.110128 1.310315   10.028919 28.118619 43.40048
#> 82      3 1993 55.18364 13.193888 1.508123    7.353614 32.813845 56.40758
#> 83      3 1994 43.07557 12.589139 1.528663    7.165225 21.925465 46.95848
#> 84      3 1995 48.22311  6.468482 1.076551   36.481463 36.958779 48.54996
#> 85      3 1996 51.30767 12.976067 1.526748    7.182683 30.093030 54.01384
#> 86      3 1997 42.50006 12.635323 1.528775    7.171523 22.070748 46.48851
#> 87      3 1998 51.68188  5.440515 1.047239 1026.246843 43.202477 51.55512
#> 88      3 1999 48.74820 12.232652 1.527989    7.157046 28.783140 51.85742
#> 89      3 2000 42.91668 12.446686 1.528376    7.182052 22.521823 46.78353
#> 90      3 2001 52.79029  5.569814 1.033714  118.768993 44.492179 52.41844
#> 91      3 2002 46.95944 11.899254 1.528197    7.166691 26.619645 50.41301
#> 92      3 2003 44.22113 11.679718 1.528577    7.177238 23.517611 47.58644
#> 93      3 2004 51.98300  6.839678 1.176678   15.580977 40.309727 51.88518
#> 94      3 2005 45.53254 12.364595 1.528217    7.169311 23.212358 49.46551
#> 95      3 2006 46.60525  9.792639 1.502141    7.366520 27.021281 48.56768
#> 96      3 2007 49.98758  8.877022 1.377409    8.747884 32.245857 51.21308
#> 97      3 2008 44.58080 13.039391 1.529479    7.180721 22.029750 49.00860
#> 98      3 2009 49.51197  7.301381 1.250796   11.650604 36.326610 49.55671
#> 99      3 2010 48.15931 10.327563 1.481561    7.540727 29.627866 50.55210
#> 100     3 2011 44.32982 13.272049 1.527332    7.195071 22.174271 48.87828
#> 101     3 2012 51.41604  5.775515 1.056145   51.667668 43.155987 51.10276
#> 102     3 2013 47.03340 11.012226 1.521124    7.217494 28.086583 49.97657
#> 103     3 2014 44.71672 12.946263 1.527532    7.171405 22.336060 49.04934
#> 104     3 2015 51.70068  5.811339 1.050903   65.602387 42.889082 51.80086
#> 105     3 2016 46.22927 11.619503 1.528093    7.172426 25.338977 49.62772
#> 106     4 1982  1.01000  0.000000       NA          NA  1.010000  1.01000
#> 107     4 1983 13.16202  5.251847 1.537594    7.178370  7.740714 11.03533
#> 108     4 1984 62.07014 12.628970 1.082697   35.207267 43.377190 59.47848
#> 109     4 1985 53.27675 15.111072 1.528986    7.190087 28.778976 57.62592
#> 110     4 1986 33.31859  8.978395 1.464730    7.755691 22.378880 32.53106
#> 111     4 1987 62.97844 12.798401 1.200055   14.126943 46.442062 61.05786
#> 112     4 1988 48.02998 12.704275 1.528262    7.184182 27.036574 51.63600
#> 113     4 1989 37.68482  9.084458 1.474340    7.651315 23.934026 38.11088
#> 114     4 1990 59.83598 12.688092 1.410304    8.370611 41.424494 59.15394
#> 115     4 1991 44.92083 12.369025 1.528133    7.166186 23.463263 48.53195
#> 116     4 1992 42.90486  8.110128 1.310315   10.028919 28.118619 43.40048
#> 117     4 1993 55.18364 13.193888 1.508123    7.353614 32.813845 56.40758
#> 118     4 1994 43.07557 12.589139 1.528663    7.165225 21.925465 46.95848
#> 119     4 1995 48.22311  6.468482 1.076551   36.481463 36.958779 48.54996
#> 120     4 1996 51.30767 12.976067 1.526748    7.182683 30.093030 54.01384
#> 121     4 1997 42.50006 12.635323 1.528775    7.171523 22.070748 46.48851
#> 122     4 1998 51.68188  5.440515 1.047239 1026.246843 43.202477 51.55512
#> 123     4 1999 48.74820 12.232652 1.527989    7.157046 28.783140 51.85742
#> 124     4 2000 42.91668 12.446686 1.528376    7.182052 22.521823 46.78353
#> 125     4 2001 52.79029  5.569814 1.033714  118.768993 44.492179 52.41844
#> 126     4 2002 46.95944 11.899254 1.528197    7.166691 26.619645 50.41301
#> 127     4 2003 44.22113 11.679718 1.528577    7.177238 23.517611 47.58644
#> 128     4 2004 51.98300  6.839678 1.176678   15.580977 40.309727 51.88518
#> 129     4 2005 45.53254 12.364595 1.528217    7.169311 23.212358 49.46551
#> 130     4 2006 46.60525  9.792639 1.502141    7.366520 27.021281 48.56768
#> 131     4 2007 49.98758  8.877022 1.377409    8.747884 32.245857 51.21308
#> 132     4 2008 44.58080 13.039391 1.529479    7.180721 22.029750 49.00860
#> 133     4 2009 49.51197  7.301381 1.250796   11.650604 36.326610 49.55671
#> 134     4 2010 48.15931 10.327563 1.481561    7.540727 29.627866 50.55210
#> 135     4 2011 44.32982 13.272049 1.527332    7.195071 22.174271 48.87828
#> 136     4 2012 51.41604  5.775515 1.056145   51.667668 43.155987 51.10276
#> 137     4 2013 47.03340 11.012226 1.521124    7.217494 28.086583 49.97657
#> 138     4 2014 44.71672 12.946263 1.527532    7.171405 22.336060 49.04934
#> 139     4 2015 51.70068  5.811339 1.050903   65.602387 42.889082 51.80086
#> 140     4 2016 46.22927 11.619503 1.528093    7.172426 25.338977 49.62772
#> 141     5 1982  1.01000  0.000000       NA          NA  1.010000  1.01000
#> 142     5 1983 13.16202  5.251847 1.537594    7.178370  7.740714 11.03533
#> 143     5 1984 62.07014 12.628970 1.082697   35.207267 43.377190 59.47848
#> 144     5 1985 53.27675 15.111072 1.528986    7.190087 28.778976 57.62592
#> 145     5 1986 33.31859  8.978395 1.464730    7.755691 22.378880 32.53106
#> 146     5 1987 62.97844 12.798401 1.200055   14.126943 46.442062 61.05786
#> 147     5 1988 48.02998 12.704275 1.528262    7.184182 27.036574 51.63600
#> 148     5 1989 37.68482  9.084458 1.474340    7.651315 23.934026 38.11088
#> 149     5 1990 59.83598 12.688092 1.410304    8.370611 41.424494 59.15394
#> 150     5 1991 44.92083 12.369025 1.528133    7.166186 23.463263 48.53195
#> 151     5 1992 42.90486  8.110128 1.310315   10.028919 28.118619 43.40048
#> 152     5 1993 55.18364 13.193888 1.508123    7.353614 32.813845 56.40758
#> 153     5 1994 43.07557 12.589139 1.528663    7.165225 21.925465 46.95848
#> 154     5 1995 48.22311  6.468482 1.076551   36.481463 36.958779 48.54996
#> 155     5 1996 51.30767 12.976067 1.526748    7.182683 30.093030 54.01384
#> 156     5 1997 42.50006 12.635323 1.528775    7.171523 22.070748 46.48851
#> 157     5 1998 51.68188  5.440515 1.047239 1026.246843 43.202477 51.55512
#> 158     5 1999 48.74820 12.232652 1.527989    7.157046 28.783140 51.85742
#> 159     5 2000 42.91668 12.446686 1.528376    7.182052 22.521823 46.78353
#> 160     5 2001 52.79029  5.569814 1.033714  118.768993 44.492179 52.41844
#> 161     5 2002 46.95944 11.899254 1.528197    7.166691 26.619645 50.41301
#> 162     5 2003 44.22113 11.679718 1.528577    7.177238 23.517611 47.58644
#> 163     5 2004 51.98300  6.839678 1.176678   15.580977 40.309727 51.88518
#> 164     5 2005 45.53254 12.364595 1.528217    7.169311 23.212358 49.46551
#> 165     5 2006 46.60525  9.792639 1.502141    7.366520 27.021281 48.56768
#> 166     5 2007 49.98758  8.877022 1.377409    8.747884 32.245857 51.21308
#> 167     5 2008 44.58080 13.039391 1.529479    7.180721 22.029750 49.00860
#> 168     5 2009 49.51197  7.301381 1.250796   11.650604 36.326610 49.55671
#> 169     5 2010 48.15931 10.327563 1.481561    7.540727 29.627866 50.55210
#> 170     5 2011 44.32982 13.272049 1.527332    7.195071 22.174271 48.87828
#> 171     5 2012 51.41604  5.775515 1.056145   51.667668 43.155987 51.10276
#> 172     5 2013 47.03340 11.012226 1.521124    7.217494 28.086583 49.97657
#> 173     5 2014 44.71672 12.946263 1.527532    7.171405 22.336060 49.04934
#> 174     5 2015 51.70068  5.811339 1.050903   65.602387 42.889082 51.80086
#> 175     5 2016 46.22927 11.619503 1.528093    7.172426 25.338977 49.62772
#> 176     6 1982  1.01000  0.000000       NA          NA  1.010000  1.01000
#> 177     6 1983 13.16202  5.251847 1.537594    7.178370  7.740714 11.03533
#> 178     6 1984 62.07014 12.628970 1.082697   35.207267 43.377190 59.47848
#> 179     6 1985 53.27675 15.111072 1.528986    7.190087 28.778976 57.62592
#> 180     6 1986 33.31859  8.978395 1.464730    7.755691 22.378880 32.53106
#> 181     6 1987 62.97844 12.798401 1.200055   14.126943 46.442062 61.05786
#> 182     6 1988 48.02998 12.704275 1.528262    7.184182 27.036574 51.63600
#> 183     6 1989 37.68482  9.084458 1.474340    7.651315 23.934026 38.11088
#> 184     6 1990 59.83598 12.688092 1.410304    8.370611 41.424494 59.15394
#> 185     6 1991 44.92083 12.369025 1.528133    7.166186 23.463263 48.53195
#> 186     6 1992 42.90486  8.110128 1.310315   10.028919 28.118619 43.40048
#> 187     6 1993 55.18364 13.193888 1.508123    7.353614 32.813845 56.40758
#> 188     6 1994 43.07557 12.589139 1.528663    7.165225 21.925465 46.95848
#> 189     6 1995 48.22311  6.468482 1.076551   36.481463 36.958779 48.54996
#> 190     6 1996 51.30767 12.976067 1.526748    7.182683 30.093030 54.01384
#> 191     6 1997 42.50006 12.635323 1.528775    7.171523 22.070748 46.48851
#> 192     6 1998 51.68188  5.440515 1.047239 1026.246843 43.202477 51.55512
#> 193     6 1999 48.74820 12.232652 1.527989    7.157046 28.783140 51.85742
#> 194     6 2000 42.91668 12.446686 1.528376    7.182052 22.521823 46.78353
#> 195     6 2001 52.79029  5.569814 1.033714  118.768993 44.492179 52.41844
#> 196     6 2002 46.95944 11.899254 1.528197    7.166691 26.619645 50.41301
#> 197     6 2003 44.22113 11.679718 1.528577    7.177238 23.517611 47.58644
#> 198     6 2004 51.98300  6.839678 1.176678   15.580977 40.309727 51.88518
#> 199     6 2005 45.53254 12.364595 1.528217    7.169311 23.212358 49.46551
#> 200     6 2006 46.60525  9.792639 1.502141    7.366520 27.021281 48.56768
#> 201     6 2007 49.98758  8.877022 1.377409    8.747884 32.245857 51.21308
#> 202     6 2008 44.58080 13.039391 1.529479    7.180721 22.029750 49.00860
#> 203     6 2009 49.51197  7.301381 1.250796   11.650604 36.326610 49.55671
#> 204     6 2010 48.15931 10.327563 1.481561    7.540727 29.627866 50.55210
#> 205     6 2011 44.32982 13.272049 1.527332    7.195071 22.174271 48.87828
#> 206     6 2012 51.41604  5.775515 1.056145   51.667668 43.155987 51.10276
#> 207     6 2013 47.03340 11.012226 1.521124    7.217494 28.086583 49.97657
#> 208     6 2014 44.71672 12.946263 1.527532    7.171405 22.336060 49.04934
#> 209     6 2015 51.70068  5.811339 1.050903   65.602387 42.889082 51.80086
#> 210     6 2016 46.22927 11.619503 1.528093    7.172426 25.338977 49.62772
#> 211     7 1982  1.01000  0.000000       NA          NA  1.010000  1.01000
#> 212     7 1983 13.16202  5.251847 1.537594    7.178370  7.740714 11.03533
#> 213     7 1984 62.07014 12.628970 1.082697   35.207267 43.377190 59.47848
#> 214     7 1985 53.27675 15.111072 1.528986    7.190087 28.778976 57.62592
#> 215     7 1986 33.31859  8.978395 1.464730    7.755691 22.378880 32.53106
#> 216     7 1987 62.97844 12.798401 1.200055   14.126943 46.442062 61.05786
#> 217     7 1988 48.02998 12.704275 1.528262    7.184182 27.036574 51.63600
#> 218     7 1989 37.68482  9.084458 1.474340    7.651315 23.934026 38.11088
#> 219     7 1990 59.83598 12.688092 1.410304    8.370611 41.424494 59.15394
#> 220     7 1991 44.92083 12.369025 1.528133    7.166186 23.463263 48.53195
#> 221     7 1992 42.90486  8.110128 1.310315   10.028919 28.118619 43.40048
#> 222     7 1993 55.18364 13.193888 1.508123    7.353614 32.813845 56.40758
#> 223     7 1994 43.07557 12.589139 1.528663    7.165225 21.925465 46.95848
#> 224     7 1995 48.22311  6.468482 1.076551   36.481463 36.958779 48.54996
#> 225     7 1996 51.30767 12.976067 1.526748    7.182683 30.093030 54.01384
#> 226     7 1997 42.50006 12.635323 1.528775    7.171523 22.070748 46.48851
#> 227     7 1998 51.68188  5.440515 1.047239 1026.246843 43.202477 51.55512
#> 228     7 1999 48.74820 12.232652 1.527989    7.157046 28.783140 51.85742
#> 229     7 2000 42.91668 12.446686 1.528376    7.182052 22.521823 46.78353
#> 230     7 2001 52.79029  5.569814 1.033714  118.768993 44.492179 52.41844
#> 231     7 2002 46.95944 11.899254 1.528197    7.166691 26.619645 50.41301
#> 232     7 2003 44.22113 11.679718 1.528577    7.177238 23.517611 47.58644
#> 233     7 2004 51.98300  6.839678 1.176678   15.580977 40.309727 51.88518
#> 234     7 2005 45.53254 12.364595 1.528217    7.169311 23.212358 49.46551
#> 235     7 2006 46.60525  9.792639 1.502141    7.366520 27.021281 48.56768
#> 236     7 2007 49.98758  8.877022 1.377409    8.747884 32.245857 51.21308
#> 237     7 2008 44.58080 13.039391 1.529479    7.180721 22.029750 49.00860
#> 238     7 2009 49.51197  7.301381 1.250796   11.650604 36.326610 49.55671
#> 239     7 2010 48.15931 10.327563 1.481561    7.540727 29.627866 50.55210
#> 240     7 2011 44.32982 13.272049 1.527332    7.195071 22.174271 48.87828
#> 241     7 2012 51.41604  5.775515 1.056145   51.667668 43.155987 51.10276
#> 242     7 2013 47.03340 11.012226 1.521124    7.217494 28.086583 49.97657
#> 243     7 2014 44.71672 12.946263 1.527532    7.171405 22.336060 49.04934
#> 244     7 2015 51.70068  5.811339 1.050903   65.602387 42.889082 51.80086
#> 245     7 2016 46.22927 11.619503 1.528093    7.172426 25.338977 49.62772
#> 246     8 1982  1.01000  0.000000       NA          NA  1.010000  1.01000
#> 247     8 1983 13.16202  5.251847 1.537594    7.178370  7.740714 11.03533
#> 248     8 1984 62.07014 12.628970 1.082697   35.207267 43.377190 59.47848
#> 249     8 1985 53.27675 15.111072 1.528986    7.190087 28.778976 57.62592
#> 250     8 1986 33.31859  8.978395 1.464730    7.755691 22.378880 32.53106
#> 251     8 1987 62.97844 12.798401 1.200055   14.126943 46.442062 61.05786
#> 252     8 1988 48.02998 12.704275 1.528262    7.184182 27.036574 51.63600
#> 253     8 1989 37.68482  9.084458 1.474340    7.651315 23.934026 38.11088
#> 254     8 1990 59.83598 12.688092 1.410304    8.370611 41.424494 59.15394
#> 255     8 1991 44.92083 12.369025 1.528133    7.166186 23.463263 48.53195
#> 256     8 1992 42.90486  8.110128 1.310315   10.028919 28.118619 43.40048
#> 257     8 1993 55.18364 13.193888 1.508123    7.353614 32.813845 56.40758
#> 258     8 1994 43.07557 12.589139 1.528663    7.165225 21.925465 46.95848
#> 259     8 1995 48.22311  6.468482 1.076551   36.481463 36.958779 48.54996
#> 260     8 1996 51.30767 12.976067 1.526748    7.182683 30.093030 54.01384
#> 261     8 1997 42.50006 12.635323 1.528775    7.171523 22.070748 46.48851
#> 262     8 1998 51.68188  5.440515 1.047239 1026.246843 43.202477 51.55512
#> 263     8 1999 48.74820 12.232652 1.527989    7.157046 28.783140 51.85742
#> 264     8 2000 42.91668 12.446686 1.528376    7.182052 22.521823 46.78353
#> 265     8 2001 52.79029  5.569814 1.033714  118.768993 44.492179 52.41844
#> 266     8 2002 46.95944 11.899254 1.528197    7.166691 26.619645 50.41301
#> 267     8 2003 44.22113 11.679718 1.528577    7.177238 23.517611 47.58644
#> 268     8 2004 51.98300  6.839678 1.176678   15.580977 40.309727 51.88518
#> 269     8 2005 45.53254 12.364595 1.528217    7.169311 23.212358 49.46551
#> 270     8 2006 46.60525  9.792639 1.502141    7.366520 27.021281 48.56768
#> 271     8 2007 49.98758  8.877022 1.377409    8.747884 32.245857 51.21308
#> 272     8 2008 44.58080 13.039391 1.529479    7.180721 22.029750 49.00860
#> 273     8 2009 49.51197  7.301381 1.250796   11.650604 36.326610 49.55671
#> 274     8 2010 48.15931 10.327563 1.481561    7.540727 29.627866 50.55210
#> 275     8 2011 44.32982 13.272049 1.527332    7.195071 22.174271 48.87828
#> 276     8 2012 51.41604  5.775515 1.056145   51.667668 43.155987 51.10276
#> 277     8 2013 47.03340 11.012226 1.521124    7.217494 28.086583 49.97657
#> 278     8 2014 44.71672 12.946263 1.527532    7.171405 22.336060 49.04934
#> 279     8 2015 51.70068  5.811339 1.050903   65.602387 42.889082 51.80086
#> 280     8 2016 46.22927 11.619503 1.528093    7.172426 25.338977 49.62772
#> 281     9 1982  1.01000  0.000000       NA          NA  1.010000  1.01000
#> 282     9 1983 13.16202  5.251847 1.537594    7.178370  7.740714 11.03533
#> 283     9 1984 62.07014 12.628970 1.082697   35.207267 43.377190 59.47848
#> 284     9 1985 53.27675 15.111072 1.528986    7.190087 28.778976 57.62592
#> 285     9 1986 33.31859  8.978395 1.464730    7.755691 22.378880 32.53106
#> 286     9 1987 62.97844 12.798401 1.200055   14.126943 46.442062 61.05786
#> 287     9 1988 48.02998 12.704275 1.528262    7.184182 27.036574 51.63600
#> 288     9 1989 37.68482  9.084458 1.474340    7.651315 23.934026 38.11088
#> 289     9 1990 59.83598 12.688092 1.410304    8.370611 41.424494 59.15394
#> 290     9 1991 44.92083 12.369025 1.528133    7.166186 23.463263 48.53195
#> 291     9 1992 42.90486  8.110128 1.310315   10.028919 28.118619 43.40048
#> 292     9 1993 55.18364 13.193888 1.508123    7.353614 32.813845 56.40758
#> 293     9 1994 43.07557 12.589139 1.528663    7.165225 21.925465 46.95848
#> 294     9 1995 48.22311  6.468482 1.076551   36.481463 36.958779 48.54996
#> 295     9 1996 51.30767 12.976067 1.526748    7.182683 30.093030 54.01384
#> 296     9 1997 42.50006 12.635323 1.528775    7.171523 22.070748 46.48851
#> 297     9 1998 51.68188  5.440515 1.047239 1026.246843 43.202477 51.55512
#> 298     9 1999 48.74820 12.232652 1.527989    7.157046 28.783140 51.85742
#> 299     9 2000 42.91668 12.446686 1.528376    7.182052 22.521823 46.78353
#> 300     9 2001 52.79029  5.569814 1.033714  118.768993 44.492179 52.41844
#> 301     9 2002 46.95944 11.899254 1.528197    7.166691 26.619645 50.41301
#> 302     9 2003 44.22113 11.679718 1.528577    7.177238 23.517611 47.58644
#> 303     9 2004 51.98300  6.839678 1.176678   15.580977 40.309727 51.88518
#> 304     9 2005 45.53254 12.364595 1.528217    7.169311 23.212358 49.46551
#> 305     9 2006 46.60525  9.792639 1.502141    7.366520 27.021281 48.56768
#> 306     9 2007 49.98758  8.877022 1.377409    8.747884 32.245857 51.21308
#> 307     9 2008 44.58080 13.039391 1.529479    7.180721 22.029750 49.00860
#> 308     9 2009 49.51197  7.301381 1.250796   11.650604 36.326610 49.55671
#> 309     9 2010 48.15931 10.327563 1.481561    7.540727 29.627866 50.55210
#> 310     9 2011 44.32982 13.272049 1.527332    7.195071 22.174271 48.87828
#> 311     9 2012 51.41604  5.775515 1.056145   51.667668 43.155987 51.10276
#> 312     9 2013 47.03340 11.012226 1.521124    7.217494 28.086583 49.97657
#> 313     9 2014 44.71672 12.946263 1.527532    7.171405 22.336060 49.04934
#> 314     9 2015 51.70068  5.811339 1.050903   65.602387 42.889082 51.80086
#> 315     9 2016 46.22927 11.619503 1.528093    7.172426 25.338977 49.62772
#> 316    10 1982  1.01000  0.000000       NA          NA  1.010000  1.01000
#> 317    10 1983 13.16202  5.251847 1.537594    7.178370  7.740714 11.03533
#> 318    10 1984 62.07014 12.628970 1.082697   35.207267 43.377190 59.47848
#> 319    10 1985 53.27675 15.111072 1.528986    7.190087 28.778976 57.62592
#> 320    10 1986 33.31859  8.978395 1.464730    7.755691 22.378880 32.53106
#> 321    10 1987 62.97844 12.798401 1.200055   14.126943 46.442062 61.05786
#> 322    10 1988 48.02998 12.704275 1.528262    7.184182 27.036574 51.63600
#> 323    10 1989 37.68482  9.084458 1.474340    7.651315 23.934026 38.11088
#> 324    10 1990 59.83598 12.688092 1.410304    8.370611 41.424494 59.15394
#> 325    10 1991 44.92083 12.369025 1.528133    7.166186 23.463263 48.53195
#> 326    10 1992 42.90486  8.110128 1.310315   10.028919 28.118619 43.40048
#> 327    10 1993 55.18364 13.193888 1.508123    7.353614 32.813845 56.40758
#> 328    10 1994 43.07557 12.589139 1.528663    7.165225 21.925465 46.95848
#> 329    10 1995 48.22311  6.468482 1.076551   36.481463 36.958779 48.54996
#> 330    10 1996 51.30767 12.976067 1.526748    7.182683 30.093030 54.01384
#> 331    10 1997 42.50006 12.635323 1.528775    7.171523 22.070748 46.48851
#> 332    10 1998 51.68188  5.440515 1.047239 1026.246843 43.202477 51.55512
#> 333    10 1999 48.74820 12.232652 1.527989    7.157046 28.783140 51.85742
#> 334    10 2000 42.91668 12.446686 1.528376    7.182052 22.521823 46.78353
#> 335    10 2001 52.79029  5.569814 1.033714  118.768993 44.492179 52.41844
#> 336    10 2002 46.95944 11.899254 1.528197    7.166691 26.619645 50.41301
#> 337    10 2003 44.22113 11.679718 1.528577    7.177238 23.517611 47.58644
#> 338    10 2004 51.98300  6.839678 1.176678   15.580977 40.309727 51.88518
#> 339    10 2005 45.53254 12.364595 1.528217    7.169311 23.212358 49.46551
#> 340    10 2006 46.60525  9.792639 1.502141    7.366520 27.021281 48.56768
#> 341    10 2007 49.98758  8.877022 1.377409    8.747884 32.245857 51.21308
#> 342    10 2008 44.58080 13.039391 1.529479    7.180721 22.029750 49.00860
#> 343    10 2009 49.51197  7.301381 1.250796   11.650604 36.326610 49.55671
#> 344    10 2010 48.15931 10.327563 1.481561    7.540727 29.627866 50.55210
#> 345    10 2011 44.32982 13.272049 1.527332    7.195071 22.174271 48.87828
#> 346    10 2012 51.41604  5.775515 1.056145   51.667668 43.155987 51.10276
#> 347    10 2013 47.03340 11.012226 1.521124    7.217494 28.086583 49.97657
#> 348    10 2014 44.71672 12.946263 1.527532    7.171405 22.336060 49.04934
#> 349    10 2015 51.70068  5.811339 1.050903   65.602387 42.889082 51.80086
#> 350    10 2016 46.22927 11.619503 1.528093    7.172426 25.338977 49.62772
#>          q95
#> 1    1.01000
#> 2   22.34132
#> 3   84.04240
#> 4   72.68353
#> 5   49.41169
#> 6   85.78876
#> 7   64.40299
#> 8   52.34984
#> 9   81.66256
#> 10  60.46918
#> 11  55.62328
#> 12  75.35257
#> 13  58.75690
#> 14  58.89701
#> 15  69.37935
#> 16  58.30921
#> 17  61.32623
#> 18  64.87735
#> 19  58.56760
#> 20  62.87733
#> 21  62.25912
#> 22  59.23909
#> 23  63.27735
#> 24  60.96303
#> 25  60.22067
#> 26  62.93200
#> 27  60.49464
#> 28  60.92339
#> 29  62.31126
#> 30  60.45481
#> 31  61.40056
#> 32  61.60618
#> 33  60.59455
#> 34  61.72598
#> 35  61.10210
#> 36   1.01000
#> 37  22.34132
#> 38  84.04240
#> 39  72.68353
#> 40  49.41169
#> 41  85.78876
#> 42  64.40299
#> 43  52.34984
#> 44  81.66256
#> 45  60.46918
#> 46  55.62328
#> 47  75.35257
#> 48  58.75690
#> 49  58.89701
#> 50  69.37935
#> 51  58.30921
#> 52  61.32623
#> 53  64.87735
#> 54  58.56760
#> 55  62.87733
#> 56  62.25912
#> 57  59.23909
#> 58  63.27735
#> 59  60.96303
#> 60  60.22067
#> 61  62.93200
#> 62  60.49464
#> 63  60.92339
#> 64  62.31126
#> 65  60.45481
#> 66  61.40056
#> 67  61.60618
#> 68  60.59455
#> 69  61.72598
#> 70  61.10210
#> 71   1.01000
#> 72  22.34132
#> 73  84.04240
#> 74  72.68353
#> 75  49.41169
#> 76  85.78876
#> 77  64.40299
#> 78  52.34984
#> 79  81.66256
#> 80  60.46918
#> 81  55.62328
#> 82  75.35257
#> 83  58.75690
#> 84  58.89701
#> 85  69.37935
#> 86  58.30921
#> 87  61.32623
#> 88  64.87735
#> 89  58.56760
#> 90  62.87733
#> 91  62.25912
#> 92  59.23909
#> 93  63.27735
#> 94  60.96303
#> 95  60.22067
#> 96  62.93200
#> 97  60.49464
#> 98  60.92339
#> 99  62.31126
#> 100 60.45481
#> 101 61.40056
#> 102 61.60618
#> 103 60.59455
#> 104 61.72598
#> 105 61.10210
#> 106  1.01000
#> 107 22.34132
#> 108 84.04240
#> 109 72.68353
#> 110 49.41169
#> 111 85.78876
#> 112 64.40299
#> 113 52.34984
#> 114 81.66256
#> 115 60.46918
#> 116 55.62328
#> 117 75.35257
#> 118 58.75690
#> 119 58.89701
#> 120 69.37935
#> 121 58.30921
#> 122 61.32623
#> 123 64.87735
#> 124 58.56760
#> 125 62.87733
#> 126 62.25912
#> 127 59.23909
#> 128 63.27735
#> 129 60.96303
#> 130 60.22067
#> 131 62.93200
#> 132 60.49464
#> 133 60.92339
#> 134 62.31126
#> 135 60.45481
#> 136 61.40056
#> 137 61.60618
#> 138 60.59455
#> 139 61.72598
#> 140 61.10210
#> 141  1.01000
#> 142 22.34132
#> 143 84.04240
#> 144 72.68353
#> 145 49.41169
#> 146 85.78876
#> 147 64.40299
#> 148 52.34984
#> 149 81.66256
#> 150 60.46918
#> 151 55.62328
#> 152 75.35257
#> 153 58.75690
#> 154 58.89701
#> 155 69.37935
#> 156 58.30921
#> 157 61.32623
#> 158 64.87735
#> 159 58.56760
#> 160 62.87733
#> 161 62.25912
#> 162 59.23909
#> 163 63.27735
#> 164 60.96303
#> 165 60.22067
#> 166 62.93200
#> 167 60.49464
#> 168 60.92339
#> 169 62.31126
#> 170 60.45481
#> 171 61.40056
#> 172 61.60618
#> 173 60.59455
#> 174 61.72598
#> 175 61.10210
#> 176  1.01000
#> 177 22.34132
#> 178 84.04240
#> 179 72.68353
#> 180 49.41169
#> 181 85.78876
#> 182 64.40299
#> 183 52.34984
#> 184 81.66256
#> 185 60.46918
#> 186 55.62328
#> 187 75.35257
#> 188 58.75690
#> 189 58.89701
#> 190 69.37935
#> 191 58.30921
#> 192 61.32623
#> 193 64.87735
#> 194 58.56760
#> 195 62.87733
#> 196 62.25912
#> 197 59.23909
#> 198 63.27735
#> 199 60.96303
#> 200 60.22067
#> 201 62.93200
#> 202 60.49464
#> 203 60.92339
#> 204 62.31126
#> 205 60.45481
#> 206 61.40056
#> 207 61.60618
#> 208 60.59455
#> 209 61.72598
#> 210 61.10210
#> 211  1.01000
#> 212 22.34132
#> 213 84.04240
#> 214 72.68353
#> 215 49.41169
#> 216 85.78876
#> 217 64.40299
#> 218 52.34984
#> 219 81.66256
#> 220 60.46918
#> 221 55.62328
#> 222 75.35257
#> 223 58.75690
#> 224 58.89701
#> 225 69.37935
#> 226 58.30921
#> 227 61.32623
#> 228 64.87735
#> 229 58.56760
#> 230 62.87733
#> 231 62.25912
#> 232 59.23909
#> 233 63.27735
#> 234 60.96303
#> 235 60.22067
#> 236 62.93200
#> 237 60.49464
#> 238 60.92339
#> 239 62.31126
#> 240 60.45481
#> 241 61.40056
#> 242 61.60618
#> 243 60.59455
#> 244 61.72598
#> 245 61.10210
#> 246  1.01000
#> 247 22.34132
#> 248 84.04240
#> 249 72.68353
#> 250 49.41169
#> 251 85.78876
#> 252 64.40299
#> 253 52.34984
#> 254 81.66256
#> 255 60.46918
#> 256 55.62328
#> 257 75.35257
#> 258 58.75690
#> 259 58.89701
#> 260 69.37935
#> 261 58.30921
#> 262 61.32623
#> 263 64.87735
#> 264 58.56760
#> 265 62.87733
#> 266 62.25912
#> 267 59.23909
#> 268 63.27735
#> 269 60.96303
#> 270 60.22067
#> 271 62.93200
#> 272 60.49464
#> 273 60.92339
#> 274 62.31126
#> 275 60.45481
#> 276 61.40056
#> 277 61.60618
#> 278 60.59455
#> 279 61.72598
#> 280 61.10210
#> 281  1.01000
#> 282 22.34132
#> 283 84.04240
#> 284 72.68353
#> 285 49.41169
#> 286 85.78876
#> 287 64.40299
#> 288 52.34984
#> 289 81.66256
#> 290 60.46918
#> 291 55.62328
#> 292 75.35257
#> 293 58.75690
#> 294 58.89701
#> 295 69.37935
#> 296 58.30921
#> 297 61.32623
#> 298 64.87735
#> 299 58.56760
#> 300 62.87733
#> 301 62.25912
#> 302 59.23909
#> 303 63.27735
#> 304 60.96303
#> 305 60.22067
#> 306 62.93200
#> 307 60.49464
#> 308 60.92339
#> 309 62.31126
#> 310 60.45481
#> 311 61.40056
#> 312 61.60618
#> 313 60.59455
#> 314 61.72598
#> 315 61.10210
#> 316  1.01000
#> 317 22.34132
#> 318 84.04240
#> 319 72.68353
#> 320 49.41169
#> 321 85.78876
#> 322 64.40299
#> 323 52.34984
#> 324 81.66256
#> 325 60.46918
#> 326 55.62328
#> 327 75.35257
#> 328 58.75690
#> 329 58.89701
#> 330 69.37935
#> 331 58.30921
#> 332 61.32623
#> 333 64.87735
#> 334 58.56760
#> 335 62.87733
#> 336 62.25912
#> 337 59.23909
#> 338 63.27735
#> 339 60.96303
#> 340 60.22067
#> 341 62.93200
#> 342 60.49464
#> 343 60.92339
#> 344 62.31126
#> 345 60.45481
#> 346 61.40056
#> 347 61.60618
#> 348 60.59455
#> 349 61.72598
#> 350 61.10210
# }
```
