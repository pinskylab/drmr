# Modifying a named list

Safely modifies a named `list`.

## Usage

``` r
safe_modify(
  original,
  replacements,
  re_codes = c(none = 0, rec = 1, surv = 2, dens = 3)
)
```

## Arguments

- original:

  a named `list` with "original" parameters.

- replacements:

  a named `list` containing elements to be modified in the `original`
  `list`.

- re_codes:

  a named `numeric` vector with the valid codes of the random effect
  toggles (`ar_re`, `iid_re`, and `sp_re`).

## Value

The updated `original` list.

## Details

This function returns an error if any of the names found in the
`replacements` object are not in the `list` to be modified.

## Author

lcgodoy
