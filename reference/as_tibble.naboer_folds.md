# Inspect folds as a tibble

Inspect folds as a tibble

## Usage

``` r
# S3 method for class 'naboer_folds'
as_tibble(
  x,
  ...,
  folds = NULL,
  membership = FALSE,
  .rows = NULL,
  .name_repair = "check_unique"
)
```

## Arguments

- x:

  A `naboer_folds` object.

- ...:

  Unused; must be empty.

- folds:

  Optional integer fold selection, defaulting to all folds.

- membership:

  Include assessment and omission list-columns. Defaults to FALSE so
  large designs are not expanded accidentally.

- .rows, .name_repair:

  Reserved tibble arguments.

## Value

A tibble with fold identifiers and analysis/assessment/omission counts.
`n_buffer` counts all omission-only observations, including unavailable
future or old observations in forecasting designs, not just spatial or
temporal dependence buffers. For forecasts, `origin` gives the actual
training cut-off and `domain` identifies the group by order of first
appearance in the data.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
tibble::as_tibble(f, folds = 3, membership = TRUE)
#> # A tibble: 1 × 8
#>   fold  n_assessment n_omission n_analysis n_buffer omitted_fraction assessment
#>   <chr>        <dbl>      <dbl>      <dbl>    <dbl>            <dbl> <list>    
#> 1 3                1          3          3        2              0.5 <int [1]> 
#> # ℹ 1 more variable: omission <list>
```
