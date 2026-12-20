# Random V-fold cross-validation

Random V-fold cross-validation

## Usage

``` r
vfold_folds(
  data,
  v = 10L,
  group = NULL,
  balance = TRUE,
  seed = NULL,
  .by = NULL,
  id = NULL
)
```

## Arguments

- data:

  A data frame, tibble, sf object, tsibble or cubble.

- v:

  Number of folds, at least two.

- group:

  Optional tidy selection of columns kept together during allocation.

- balance:

  With `TRUE`, allocate larger groups first to the fold with the fewest
  observations so far. The seed only breaks ties in group size. With
  `FALSE`, shuffle the groups and balance their number instead.

- seed:

  Optional local random seed; does not change the caller's RNG state.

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

## Details

`.by` qualifies group identities; it does not create a separate V-fold
schedule within each domain. Every observation is assessed once across
the requested `v` folds.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
assessment_indices(vfold_folds(x, v = 3, seed = 12))
#> [[1]]
#> [1] 2 3
#> 
#> [[2]]
#> [1] 1 6
#> 
#> [[3]]
#> [1] 4 5
#> 
```
