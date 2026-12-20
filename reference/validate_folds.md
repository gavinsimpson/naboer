# Validate fold membership

Validate fold membership

## Usage

``` r
validate_folds(x)
```

## Arguments

- x:

  A `naboer_folds` object.

## Value

`x`, invisibly, or a structured error.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
validate_folds(loo_folds(x))
```
