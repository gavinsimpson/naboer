# Prepare observations in the order used by a fold object

Prepare observations in the order used by a fold object

## Usage

``` r
fold_data(x, data)
```

## Arguments

- x:

  A `naboer_folds` object.

- data:

  The observation data used to construct the folds, in their original
  row order.

## Value

A tibble in the exact order used by exported indices. For cubbles,
`attr(result, "naboer_source")` maps observations to source rows.

## Details

Supply the original data. The observation count is checked after
preparation. If you specified `id`, the folds store a fingerprint of the
ordered IDs. Their values, type and order must match when you reuse the
data. Other columns are not compared. Without `id`, check the order
yourself. For cubbles, preparation unfolds the observations and attaches
their spatial data. If a measurement has the same name as the site
geometry, the measurement keeps its name and the geometry gets a unique
name. Use `attr(result, "sf_column")` to find the active geometry
column. If other columns share a name but have different values, rename
one of them before constructing folds.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
fold_data(f, x)[assessment_indices(f, 3)[[1]], ]
#> # A tibble: 1 × 2
#>    time     y
#>   <int> <dbl>
#> 1     3     2
```
