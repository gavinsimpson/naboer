# Validate a packed mgcv neighbourhood structure

On mgcv versions before 1.9-7, the order of the folds can affect
standard errors. If each observation is assessed once in a fold of its
own, list the folds in observation order. Omit `sample` when using all
folds.
[`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md)
makes these adjustments when exporting a fold object. This function
checks an existing list without changing it.

## Usage

``` r
validate_nei(x, n)
```

## Arguments

- x:

  A list with `a`, `ma`, `d` and `md` components.

- n:

  Number of observations; required for checking upper bounds.

## Value

`x`, invisibly, or a structured error.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
validate_nei(as_nei(f), nrow(x))
```
