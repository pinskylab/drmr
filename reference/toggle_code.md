# Toggle value to code

Converts a toggle given as a name, such as `"rec"`, to its code. A valid
code passes unchanged. Any other value, including `TRUE` and `FALSE`,
stops with an error, so that a misspelled toggle is not ignored.

## Usage

``` r
toggle_code(x, codes, name)
```

## Arguments

- x:

  a `character` or `numeric` scalar.

- codes:

  a named `numeric` vector with the valid codes.

- name:

  the name of the toggle, for the error message.

## Value

A `numeric` scalar.

## Author

lcgodoy
