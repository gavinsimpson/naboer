# Leave out one observation and its neighbours

Score one observation at a time. Leave it and its neighbours out of the
fit. Use `key` to identify a series. Use `.by` to restrict the search to
rows in the same group. With several windows, use `"intersection"` for
neighbours inside every window or `"union"` for those inside any window.
`neighborhoods()` is the US English spelling of this function.

## Usage

``` r
neighbourhoods(
  data,
  spatial = NULL,
  temporal = NULL,
  phylogenetic = NULL,
  combine = NULL,
  key = NULL,
  index = NULL,
  .by = NULL,
  within = NULL,
  id = NULL
)

neighborhoods(
  data,
  spatial = NULL,
  temporal = NULL,
  phylogenetic = NULL,
  combine = NULL,
  key = NULL,
  index = NULL,
  .by = NULL,
  within = NULL,
  id = NULL
)
```

## Arguments

- data:

  A data frame, tibble, sf object, tsibble or cubble.

- spatial:

  A
  [`spatial_window()`](https://gavinsimpson.github.io/naboer/reference/spatial_window.md)
  specification.

- temporal:

  A
  [`temporal_window()`](https://gavinsimpson.github.io/naboer/reference/temporal_window.md)
  specification.

- phylogenetic:

  A
  [`phylogenetic_window()`](https://gavinsimpson.github.io/naboer/reference/phylogenetic_window.md)
  specification.

- combine:

  Either `"intersection"` or `"union"`; required for multiple windows.

- key, index, .by, id:

  Tidy selections of series keys, temporal index, independent domains
  and observation identifiers.

- within:

  For temporal searches, `"key"` or `"domain"`. Required when purely
  temporal data contain multiple series. Defaults to `"domain"` for
  spatiotemporal searches.

## Value

A compact `naboer_folds` object.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
assessment_indices(f, 3)
#> [[1]]
#> [1] 3
#> 
omission_indices(f, 3)
#> [[1]]
#> [1] 2 3 4
#> 
```
