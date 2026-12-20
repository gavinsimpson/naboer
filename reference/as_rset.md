# Convert between naboer folds and rsample resamples

Each split contains the rows used to fit the model and the rows whose
predictions you score. Rows left out only as a buffer belong to neither
set. Bootstrap samples with repeated training rows are unsupported.
Resamples must index individual observations. Convert nested cubbles to
their temporal face before creating resamples; spatial-row indices
cannot safely be reused after expanding nested temporal observations.
Exported manual rsets retain column metadata for series keys, index,
independent domains and observation identifiers. Import restores it
unless explicit tidy selections override it. External rsets can supply
these selections directly.

## Usage

``` r
as_rset(x, data, max_bytes = getOption("naboer.max_bytes", 1024^3))

from_rset(x, id = NULL, key = NULL, index = NULL, .by = NULL)
```

## Arguments

- x:

  A `naboer_folds` object for `as_rset()`, or an rsample `rset` for
  `from_rset()`.

- data:

  The observation data used to construct the folds, in their original
  row order.

- max_bytes:

  Maximum estimated storage for analysis and assessment indices exported
  to rsample, in bytes. Defaults to option `naboer.max_bytes`, or 1 GiB.
  The estimate excludes R object overhead. Use `Inf` to disable the
  memory guard after checking the design size.

- id:

  Optional unique observation identifier column, using tidy selection.

- key, index, .by:

  Tidy selections of series keys, temporal index and independent
  domains. Omitted selections restore metadata saved by `as_rset()`, or
  use native tsibble/cubble metadata where available.

## Value

`as_rset()` returns an rsample manual rset; `from_rset()` returns a
`naboer_folds` object.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
r <- as_rset(f, x)
rsample::analysis(r$splits[[3]])
#> # A tibble: 3 × 2
#>    time     y
#>   <int> <dbl>
#> 1     1     1
#> 2     5     6
#> 3     6     5
rsample::assessment(r$splits[[3]])
#> # A tibble: 1 × 2
#>    time     y
#>   <int> <dbl>
#> 1     3     2
omission_indices(from_rset(r), 3)
#> [[1]]
#> [1] 2 3 4
#> 
```
