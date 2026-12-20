# Leave neighbours of the assessed rows out of training

Existing omissions are retained. Only assessment observations define
buffer centres; buffers do not recursively expand from other omitted
observations.

## Usage

``` r
buffer_folds(
  x,
  data,
  spatial = NULL,
  temporal = NULL,
  phylogenetic = NULL,
  combine = NULL,
  key = NULL,
  index = NULL,
  within = NULL
)
```

## Arguments

- x:

  A `naboer_folds` object.

- data:

  The observation data used to construct the folds, in their original
  row order.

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

- key, index:

  Optional tidy selections overriding the stored series key and temporal
  index for buffer construction.

- within:

  For temporal searches, `"key"` or `"domain"`. Required when purely
  temporal data contain multiple series. Defaults to `"domain"` for
  spatiotemporal searches.

## Value

A `naboer_folds` object with expanded omission membership.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
f <- buffer_folds(loo_folds(x), x, index = time,
  temporal = temporal_window(time_span(1)))
assessment_indices(f, 3)
#> [[1]]
#> [1] 3
#> 
omission_indices(f, 3)
#> [[1]]
#> [1] 2 3 4
#> 
```
