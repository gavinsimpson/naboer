# Plot selected cross-validation folds

By default, plots use observation row numbers. Supplying the original
data lets the plot use spatial geometries or the temporal index when
available. Only requested folds are expanded. The `omitted` role denotes
omission-only observations; these can be dependence buffers, unavailable
future observations, or other exclusions.

## Usage

``` r
# S3 method for class 'naboer_folds'
autoplot(object, folds = 1L, ..., data = NULL, view = c("auto", "time"))
```

## Arguments

- object:

  A `naboer_folds` object.

- folds:

  Integer fold selection in panel order. Defaults to the first fold.

- ...:

  Unused; must be empty.

- data:

  Optional observation data used to construct the folds, in their
  original row order.

- view:

  Use `"auto"` for a map when geometry is available. Use `"time"` to
  show repeated visits at each location against the time index.
  Locations are numbered in order of first appearance.

## Value

A ggplot object.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
ggplot2::autoplot(f, folds = c(1, 3), data = x)
```
