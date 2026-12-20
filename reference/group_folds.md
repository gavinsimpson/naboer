# Hold out observational groups

Groups are identified by the combination of the selected columns. Select
all relevant levels, for example `group = c(region, site)`, for nested
groups. Groups never cross independent domains defined by `.by`.

## Usage

``` r
group_folds(
  data,
  group,
  v = NULL,
  balance = TRUE,
  seed = NULL,
  .by = NULL,
  id = NULL
)
```

## Arguments

- data:

  An observation data frame.

- group:

  Columns defining whole groups, using tidy selection.

- v:

  Number of folds. `NULL` leaves each group out in turn.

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

A `naboer_folds` object.

## Examples

``` r
x <- data.frame(site = rep(letters[1:3], each = 2))
assessment_indices(group_folds(x, group = site))
#> [[1]]
#> [1] 1 2
#> 
#> [[2]]
#> [1] 3 4
#> 
#> [[3]]
#> [1] 5 6
#> 
```
