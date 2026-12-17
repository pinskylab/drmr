# Algorithms

## TL; DR

This document demonstrates how to modify the algorithm used for
inference in our models. In general, the default algorithm (the NUTS
from `Stan`) represents the gold standard, but it is slow. For initial
screening (or even cross-validation), one can rely on the other
algorithms showcased in this vignette. They tend to be faster, and
produce reliable point estimates but have a weaker performance in
quantifying the uncertainty around their estimates.

## Setup

The setup and data-processing for this vignette is the same as in the
“Advanced features” vignette. For further details, see
[`vignette("advanced-features", "drmr")`](https://pinskylab.github.io/drmr/articles/advanced-features.md).
Unlike the examples in that vignette, we will not split the data into
train and test, but rather just look at parameters’ estimates obtained
through different algorithms.

``` r

library(drmr)
library(sf) ## "mapping"
```

    Linking to GEOS 3.14.1, GDAL 3.12.2, PROJ 9.7.1; sf_use_s2() is TRUE

``` r

library(ggplot2) ## graphs
library(bayesplot) ## and more graphs
```

    This is bayesplot version 1.17.0

    - Online documentation and vignettes at mc-stan.org/bayesplot

    - bayesplot theme set to bayesplot::theme_default()

       * Does _not_ affect other ggplot2 plots

       * See ?bayesplot_theme_set for details on theme setting

``` r

library(dplyr)
```


    Attaching package: 'dplyr'

    The following object is masked from 'package:drmr':

        between

    The following objects are masked from 'package:stats':

        filter, lag

    The following objects are masked from 'package:base':

        intersect, setdiff, setequal, union

``` r

## loads the data
data(sum_fl)

## mortality rates
fmat <-
  system.file("fmat.rds", package = "drmr") |>
  readRDS()

shp_sum_fl <- system.file("maps/sum_fl.shp", package = "drmr") |>
  st_read()
```

    Reading layer `sum_fl' from data source
      `/home/runner/work/_temp/Library/drmr/maps/sum_fl.shp' using driver `ESRI Shapefile'
    Simple feature collection with 10 features and 3 fields
    Geometry type: MULTIPOLYGON
    Dimension:     XY
    Bounding box:  xmin: -75.77033 ymin: 35.18407 xmax: -65.67583 ymax: 44.4013
    Geodetic CRS:  WGS 84

``` r

## constructing adjacency matrix
adj_mat <- gen_adj(st_buffer(st_geometry(shp_sum_fl),
                             dist = 2500))

## patch areas (km^2), named by patch
patch_areas <- sum_fl |>
  distinct(patch, area_km2)
patch_areas <- setNames(patch_areas$area_km2, patch_areas$patch)
```

> For an extensive list of the variables present in this dataset run:
> [`?sum_fl`](https://pinskylab.github.io/drmr/reference/sum_fl.md).

## Fitting a model using different algorithms

We will start with the default algorithm (NUTS). By default, it runs 4
chains sequentially, with a warmup period od 1000 samples and,
subsequently, 1000 samples per chain. Here, we are running two chains in
parallel, with a warmup of 500 and drawing 500 samples.

``` r

nuts_args <- list(parallel_chains = 2,
                  chains = 2,
                  iter_sampling = 500,
                  iter_warmup = 500,
                  show_messages = FALSE,
                  show_exceptions = FALSE)

drm_nuts <-
  fit_drm(.data = sum_fl,
          y_col = "dens", ## response variable: density
          time_col = "year", ## vector of time points
          site_col = "patch",
          family = "gamma",
          seed = 2026,
          formula_zero = ~ 1 + c_hauls,
          formula_rec = ~ 1 + c_stemp + I(c_stemp * c_stemp),
          formula_surv = ~ 1,
          f_mort = fmat[, -1],
          n_ages = NROW(fmat),
          adj_mat = adj_mat, ## A matrix for movement routine
          areas = patch_areas, ## patch areas for movement
          ages_movement = c(0, 0,
                            rep(1, 8),
                            rep(0, 6)), ## ages 3 to 10 move
          .toggles = list(movement = 1,
                          est_surv = 1,
                          est_init = 0,
                          minit = 1),
          algo_args = nuts_args)
```

Next, we obtain samples from the *variational* posterior using Stan’s
Automatic Differentiation Variational Inference (ADVI) algorithm (for
for details see [this
link](https://mc-stan.org/docs/cmdstan-guide/variational_config.html)).

``` r

## in our tests, this algorithm has been the least stable so far.

advi_args <- list(show_messages = FALSE,
                  show_exceptions = FALSE,
                  iter = 10^4, ## maximum number of iterations (optimization)
                  draws = 4000) ## number of samples from the posterior

drm_advi <-
  update(drm_nuts,
         algo_args = advi_args,
         algorithm = "vb") ## vb stands for variational Bayes
```

Another algorithm option is the
[Pathfinder](https://mc-stan.org/docs/cmdstan-guide/pathfinder_config.html).
Pathfinder also relies on variational inference. It is usually better
than ADVI, especially when the posteriors (in the unconstrained space)
are not unimodal and bell-shaped. We will demonstrate how the inference
algorithm can be updated using the `update` method:

``` r

path_args <- list(show_messages = FALSE,
                  show_exceptions = FALSE,
                  max_lbfgs_iters = 10^4)

drm_path <-
  update(drm_nuts,
         algo_args = path_args,
         algorithm = "pathfinder")
```

It is also possible to obtain samples from a Laplace approximation of
the posterior as follows:

``` r

lapl_args <- list(show_messages = FALSE,
                  show_exceptions = FALSE)

drm_lapl <-
  update(drm_nuts,
         algo_args = lapl_args,
         algorithm = "laplace")
```

    Rejecting initial value:
      Log probability evaluates to log(0), i.e. negative infinity.
      Stan can't start sampling from this initial value.
    Initial log joint probability = -9650.89
        Iter      log prob        ||dx||      ||grad||       alpha      alpha0  # evals  Notes
    Exception: Exception: gamma_lpdf: Inverse scale parameter[1] is inf, but must be positive finite! (in '/tmp/RtmpE6Qzd0/pkg-lib18c142947ac5/drmr/bin/stan/utils/lpdfs.stanfunctions', line 95, column 4, included from
    '/tmp/RtmpHFCoSO/model-27a01e601a8d.stan', line 2, column 0) (in '/tmp/RtmpHFCoSO/model-27a01e601a8d.stan', line 430, column 2 to line 433, column 34)
    Error evaluating model log probability: Non-finite gradient.
          99       84.2605     0.0200764       12.8812           1           1      125
        Iter      log prob        ||dx||      ||grad||       alpha      alpha0  # evals  Notes
         199        86.387    0.00368313        10.153      0.4242           1      248
        Iter      log prob        ||dx||      ||grad||       alpha      alpha0  # evals  Notes
         299       86.9462     0.0155874       15.3291      0.3651           1      364
        Iter      log prob        ||dx||      ||grad||       alpha      alpha0  # evals  Notes
         399       87.0107    0.00371835       5.18505           1           1      488
        Iter      log prob        ||dx||      ||grad||       alpha      alpha0  # evals  Notes
         467       87.0197   3.76498e-05      0.058205      0.2814      0.2814      571
    Optimization terminated normally:
      Convergence detected: relative gradient magnitude is below tolerance
    Finished in  0.3 seconds.

The code below computes the parameter estimates for each of the methods,
and then makes a graph to compare them.

``` r

bind_rows(
    mutate(summary(drm_nuts)$estimates, algo = "nuts"),
    mutate(summary(drm_advi)$estimates, algo = "advi"),
    mutate(summary(drm_path)$estimates, algo = "path"),
    mutate(summary(drm_lapl)$estimates, algo = "lapl")
) |>
  ggplot(data = _,
         aes(x = q50,
             y = algo)) +
  geom_linerange(aes(xmin = q5, xmax = q95)) +
  geom_point() +
  facet_wrap(~ variable, scales = "free_x") +
  theme_bw()
```

![](algos_files/figure-html/parest-1.png)

In general, variational inference methods are known for underestimating
the uncertainty around the parameter estimates. We can also look at the
estimated relationship between environment and recruitment for each of
those methods:

``` r

effects_drm(drm_nuts, "rec", "c_stemp") |>
  plot() +
  labs(title = "nuts")
effects_drm(drm_path, "rec", "c_stemp") |>
  plot() +
  labs(title = "path")
effects_drm(drm_advi, "rec", "c_stemp") |>
  plot() +
  labs(title = "advi")
effects_drm(drm_lapl, "rec", "c_stemp") |>
  plot() +
  labs(title = "lapl")
```

![](algos_files/figure-html/envrec-1.png)

![](algos_files/figure-html/envrec-2.png)

![](algos_files/figure-html/envrec-3.png)

![](algos_files/figure-html/envrec-4.png)

## References
