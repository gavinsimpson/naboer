# Retrieve observation indices for folds

Retrieve observation indices for folds

## Usage

``` r
assessment_indices(x, folds = NULL)

omission_indices(x, folds = NULL)

analysis_indices(x, folds = NULL)
```

## Arguments

- x:

  A `naboer_folds` object.

- folds:

  Optional integer vector selecting folds. Defaults to all folds.

## Value

A list of integer vectors. Expanding all large folds can use substantial
memory.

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
analysis_indices(f, 3)
#> [[1]]
#> [1] 1 5 6
#> 
```
