# Construct environmental cross-validation folds

Select numeric predictors for k-means clustering, or supply existing
strata. Clustering is performed separately in each independent domain.
Standardising predictors gives each nonconstant variable equal scale.
Constant predictors are reported and excluded within each domain. For
clustering, `v` is the number of clusters per domain, and each cluster
forms one holdout. Clusters can have unequal sizes. `balance` only
affects allocation of preexisting `strata`, not k-means clustering.

## Usage

``` r
environmental_folds(
  data,
  predictors = NULL,
  v = NULL,
  strata = NULL,
  standardise = TRUE,
  balance = TRUE,
  seed = NULL,
  .by = NULL,
  id = NULL
)
```

## Arguments

- data:

  An observation data frame.

- predictors:

  Numeric predictor columns, using tidy selection.

- v:

  Number of k-means clusters, or folds of whole existing strata.

- strata:

  Existing environmental strata columns, using tidy selection.

- standardise:

  Standardise numeric predictors before clustering.

- balance:

  With `TRUE`, allocate larger groups first to the fold with the fewest
  observations so far. The seed only breaks ties in group size. With
  `FALSE`, shuffle the groups and balance their number instead.

- seed:

  Optional local random seed.

- .by:

  Columns defining independent domains.

- id:

  Optional unique observation identifier column.

## Value

A `naboer_folds` object with one fold per group of observations.

## Examples

``` r
x <- data.frame(rain = c(2, 3, 4, 12, 13, 14))
assessment_indices(environmental_folds(x, rain, v = 2, seed = 10))
#> [[1]]
#> [1] 1 2 3
#> 
#> [[2]]
#> [1] 4 5 6
#> 
```
