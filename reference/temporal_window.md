# Describe an asymmetric temporal neighbourhood

Choose how far to look before and after each observation. The same span
applies in both directions unless you supply `after`. Both boundaries
are included. Elapsed windows, blocks and forecasts allow for rounding
at calculated boundaries. The allowance depends on the precision of the
timestamps and never exceeds 0.1% of the span. For very short intervals,
use elapsed seconds from a nearby origin to retain more precision.
Explicit forecast origins are exact.

## Usage

``` r
temporal_window(before, after = before)
```

## Arguments

- before, after:

  Temporal spans made with
  [`time_span()`](https://gavinsimpson.github.io/naboer/reference/time_span.md).

## Value

A temporal window specification.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
w <- temporal_window(before = time_span(2), after = time_span(0))
omission_indices(neighbourhoods(x, index = time, temporal = w), 3)
#> [[1]]
#> [1] 1 2 3
#> 
```
