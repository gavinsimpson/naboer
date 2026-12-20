# Validate a packed mgcv neighbourhood structure

If each observation is assessed once in a fold of its own, list the
folds in observation order. Omit `sample` when using all folds.
[`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md)
makes these adjustments when exporting a fold object. This function
checks an existing list without changing it.

## Usage

``` r
validate_nei(x, n, target = NULL)
```

## Arguments

- x:

  A list with `a`, `ma`, `d` and `md` components.

- n:

  Number of observations used to fit the model.

- target:

  The default (`NULL`) and `"bam"` both limit the number of folds scored
  after sampling to the number of observations. Set `target = "gam"` to
  score more folds with `gam()`. Omit `sample` in that case. The
  returned list does not record the target.

## Value

`x`, invisibly, or a structured error.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
validate_nei(as_nei(f), nrow(x))
```
