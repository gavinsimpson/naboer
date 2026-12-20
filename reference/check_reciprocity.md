# Check whether neighbourhoods are reciprocal

A pair is one-way if scoring row `i` leaves out row `j`, but scoring row
`j` keeps row `i` in the fit. This checks the actual omissions. It does
not change any folds. Checking all pairs can take time for large
neighbourhoods.

## Usage

``` r
check_reciprocity(x, examples = 5L)
```

## Arguments

- x:

  A fold design assessing each observation once in a fold of its own.

- examples:

  Maximum number of one-way pairs to show.

## Value

A list with the count `one_way` and an `examples` tibble of observation
row numbers, with columns `assessed` and `omitted`.

## See also

[`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md)

## Examples

``` r
d <- data.frame(day = as.Date(c("2024-02-29", "2024-03-30", "2024-05-01")))
month <- time_span(1, "months", "calendar")
f <- neighbourhoods(d, index = day, temporal = temporal_window(month))
check_reciprocity(f)
#> $one_way
#> [1] 1
#> 
#> $examples
#> # A tibble: 1 × 2
#>   assessed omitted
#>      <int>   <int>
#> 1        2       1
#> 
```
