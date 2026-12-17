# Summer Flounder

A dataset containing containing the number of fish caught at different
sites and timepoints. There is also a flag indicating how to split the
data into training and test datasets in our examples. In that case, we
reserve the last five years for assessing predictions. The variables
starting with `c_` are centered using the mean of the training period.

## Usage

``` r
sum_fl
```

## Format

A `data.frame` with 350 rows and 21 columns:

- patch:

  Patch code

- lat_floor:

  Lowest latitute associated with the current patch

- year:

  Year

- train_flag:

  Flag indicating sample units used for training in our examples.

- y:

  Number of fish caught

- n_hauls:

  Number of hauls used to catch the fish

- stemp:

  Sea surface temperature

- ssalin:

  Sea surface salinity

- btemp:

  Sea bottom temperature

- bsalin:

  Sea bottom salinity

- lat:

  Avg. latitude

- lon:

  Avg. longitude

- depth:

  Avg. depth

- area_km2:

  Area in km^2^

- dens:

  Hundreds of individuals per unit of area (`dens = 100 * y / area_km2`)

- c_stemp:

  Centered sea surface temperature

- c_ssalin:

  Centered sea surface salinity

- c_btemp:

  Centered sea bottom temperature

- c_bsalin:

  Centered sea bottom salinity

- c_lat:

  Centered avg. latitude

- c_lon:

  Centered avg. longitude

- time:

  Time (in years) starting at 0. That is, `time = years - min(years).`

## Source

<https://www.fisheries.noaa.gov/feature-story/2022-fall-bottom-trawl-survey-completed-northeast>

## Details

This dataset was also used in Fredston et. al 2026
[doi:10.32942/X24D00](https://doi.org/10.32942/X24D00)
