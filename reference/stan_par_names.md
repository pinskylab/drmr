# Name the parameters of a simulation as in drm.stan

Turns a `list` of parameters into a named `numeric` vector. The names
are the ones in the draws of a
[`fit_drm()`](https://pinskylab.github.io/drmr/reference/fit_drm.md)
output. For example, `phi` becomes `"phi[1]"`, because `drm.stan`
declares it as an array of size 1. Also, `beta_s` becomes
`"beta_s[1,1]"`, `"beta_s[1,2]"`, and so on, because `drm.stan` declares
it as an array of one vector. The function changes `init_scale` to
`"log_init_scale[1]"`, with the value `log(init_scale)`. In `drm.stan`,
`log_init_scale` is a parameter, and `init_scale` is a local variable
that is not in the draws.

## Usage

``` r
stan_par_names(pars)
```

## Arguments

- pars:

  a named `list` of parameters, as in the `pars` element of
  [`model_sim()`](https://pinskylab.github.io/drmr/reference/model_sim.md).

## Value

a named `numeric` vector.

## Author

lcgodoy
