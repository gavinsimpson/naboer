# Construct rolling-origin forecasting folds

The origin is the last time the model can use for training in this
group. Skip the gap, then score observations up to and including the end
of the horizon. Other groups can still supply later observations. Use a
shared origin for series you need to forecast at the same time.

## Usage

``` r
forecast_folds(
  data,
  initial = NULL,
  horizon,
  step = horizon,
  gap = NULL,
  window = c("expanding", "sliding"),
  lookback = NULL,
  origins = NULL,
  index = NULL,
  key = NULL,
  .by = NULL,
  id = NULL,
  within = NULL
)
```

## Arguments

- data:

  A data frame, tsibble, or cubble.

- initial:

  Initial training span, measured from the first observation. Required
  unless `origins` is supplied.

- horizon:

  Positive span assessed after each gap.

- step:

  Positive distance between generated origins; defaults to horizon.

- gap:

  Nonnegative span between training and assessment; defaults to zero in
  the same units and type as `horizon`.

- window:

  `"expanding"` or `"sliding"` training window.

- lookback:

  Positive training span for sliding windows. Training includes
  observations strictly after `origin - lookback` and through the
  origin.

- origins:

  Optional explicit index values. Generated origins require a complete
  horizon within the observed range; explicit origins require at least
  one assessment and one training observation in each domain.

- index, key, .by, id:

  Columns identifying time, series, independent domains, and unique
  observations. Use unquoted column names or tidy selections.

- within:

  Use `"domain"` for a shared cut-off across related series. Counting
  observations or using `"key"` requires one series per domain.

## Value

A `naboer_folds` object. Generated empty assessment windows are skipped.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
f <- forecast_folds(x, index = time, initial = time_span(2),
  gap = time_span(1), horizon = time_span(1))
tibble::as_tibble(f)
#> # A tibble: 2 × 8
#>   fold  n_assessment n_omission n_analysis n_buffer omitted_fraction origin
#>   <chr>        <dbl>      <dbl>      <dbl>    <dbl>            <dbl>  <dbl>
#> 1 1                1          3          3        2            0.5        3
#> 2 2                1          2          4        1            0.333      4
#> # ℹ 1 more variable: domain <int>
analysis_indices(f, 1)
#> [[1]]
#> [1] 1 2 3
#> 
assessment_indices(f, 1)
#> [[1]]
#> [1] 5
#> 
```
