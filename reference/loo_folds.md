# Leave-one-observation-out folds

Leave-one-observation-out folds

## Usage

``` r
loo_folds(data, .by = NULL, id = NULL)
```

## Arguments

- data:

  A data frame, tibble, sf object, tsibble or cubble.

- .by:

  Select columns that limit searches for neighbours and define group
  names. If two networks both have a station called A, `.by = network`
  treats them as different stations. A fold can still include stations
  from both networks. Custom row numbers are used as supplied.

- id:

  Select a unique identifier to check the order of observations when you
  reuse the folds. See
  [`fold_data()`](https://gavinsimpson.github.io/naboer/reference/fold_data.md).

## Value

A compact `naboer_folds` object.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
assessment_indices(loo_folds(x), 3)
#> [[1]]
#> [1] 3
#> 
```
