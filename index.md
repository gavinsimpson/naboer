# naboer

[![R-CMD-check](https://github.com/gavinsimpson/naboer/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/gavinsimpson/naboer/actions/workflows/R-CMD-check.yaml)
[![Coverage](https://codecov.io/gh/gavinsimpson/naboer/branch/main/graph/badge.svg)](https://app.codecov.io/gh/gavinsimpson/naboer)

Suppose you want to predict a missing soil moisture reading. If nearby
days have very similar readings, you might leave them out of the fit
too. You still score the prediction for the missing day alone.

**naboer** helps you choose which observations to leave out and which
predictions to score. Use these choices to select smoothness with `mgcv`
or refit models with `rsample`.

Start with the [Lake Huron
example](https://gavinsimpson.github.io/naboer/articles/naboer.html) or
[see the folds in
pictures](https://gavinsimpson.github.io/naboer/articles/fold-designs.html).

## Installation

With R 4.4 or later and the `pak` package installed, run
`pak::pak("gavinsimpson/naboer")` to install the source from GitHub.

## Temporal neighbourhoods

These invented readings show how to specify a time window. Each fold
scores one reading. To predict the third reading at the north site we
leave out readings 1 to 5 there. All the south readings stay in the fit.
If both sites respond to the same weather, use `within = "domain"` to
leave out these times at both sites.

``` r

library("naboer")

observations <- tibble::tibble(
  site = rep(c("north", "south"), each = 30),
  time = rep(1:30, 2),
  response = sin(time / 5) + rep(c(0, 0.5), each = 30)
)

folds <- observations |>
  neighbourhoods(
    key = site, index = time, within = "key",
    temporal = temporal_window(time_span(2, "seconds"))
  )
tibble::as_tibble(folds, folds = 1:3, membership = TRUE)
nei <- as_nei(folds)

fit <- mgcv::gam(
  response ~ s(time, k = 8) + site,
  data = observations, method = "NCV", nei = nei,
  na.action = stats::na.fail
)
```

Keep the observation table separately from the fold object. For model
fitting, use the same observations in the same row order as the folds.
If you supply `data` to
[`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md),
it checks the row count. To check row order too, select a unique `id`
column when building the folds and include it in `data`.

Numeric time indices measure seconds. For dates, use `Date` or
`POSIXct`. A span of `time_span(1, "months", "calendar")` follows the
calendar. Use `time_span(3, "observations")` to count three rows within
a series. naboer reads the key and index from a tsibble or cubble.

## Choose a prediction task

| Task | Functions |
|----|----|
| Predict a missing reading without using nearby readings | [`neighbourhoods()`](https://gavinsimpson.github.io/naboer/reference/neighbourhoods.md), [`buffer_folds()`](https://gavinsimpson.github.io/naboer/reference/buffer_folds.md) |
| Predict at new places or during new periods | [`spatial_folds()`](https://gavinsimpson.github.io/naboer/reference/spatial_folds.md), [`temporal_folds()`](https://gavinsimpson.github.io/naboer/reference/temporal_folds.md), [`spatiotemporal_folds()`](https://gavinsimpson.github.io/naboer/reference/spatiotemporal_folds.md) |
| Forecast from a given date | [`forecast_folds()`](https://gavinsimpson.github.io/naboer/reference/forecast_folds.md) |
| Predict for new groups, environments or taxa | [`group_folds()`](https://gavinsimpson.github.io/naboer/reference/group_folds.md), [`environmental_folds()`](https://gavinsimpson.github.io/naboer/reference/environmental_folds.md), [`phylogenetic_folds()`](https://gavinsimpson.github.io/naboer/reference/phylogenetic_folds.md) |
| Use your own splits | [`custom_folds()`](https://gavinsimpson.github.io/naboer/reference/custom_folds.md), [`from_rset()`](https://gavinsimpson.github.io/naboer/reference/as_rset.md) |

## Space and time together

Install `sf` for site geometries. Use `units`, which comes with a
standard naboer installation, to specify distances for windows and
buffers. For spatiotemporal data, use a cubble to link repeated
measurements to site geometries. This example also requires `cubble`.

``` r

stations <- sf::st_as_sf(
  tibble::tibble(site = c("a", "b", "c"), x = c(0, 1000, 5000), y = 0),
  coords = c("x", "y"), crs = 32632
)
space <- neighbourhoods(
  stations, spatial = spatial_window(units::set_units(2, "km"))
)
measurements <- tibble::tibble(
  site = rep(stations$site, each = 10),
  date = rep(as.Date("2026-01-01") + 0:9, nrow(stations)),
  value = seq_len(nrow(stations) * 10)
)
observations <- cubble::make_cubble(
  spatial = stations, temporal = measurements, key = site, index = date
)
space_time <- observations |>
  neighbourhoods(
    spatial = spatial_window(units::set_units(2, "km")),
    temporal = temporal_window(time_span(1, "days")),
    combine = "intersection"
  )
```

Use `fold_data(space_time, observations)` to unfold the cubble into the
row order used by the folds for modelling.

Choose `"intersection"` to leave out observations close in both time and
space. With `"union"`, either condition is enough. Use `key` to identify
sites and `.by` to limit searches to the same group. For forecasts
across related sites, use a shared cut-off so later records at another
site cannot enter the fit.

## Inspect a few folds first

Use [`summary()`](https://rdrr.io/r/base/summary.html),
[`tibble::as_tibble()`](https://tibble.tidyverse.org/reference/as_tibble.html)
or
[`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).
Supply the observations as `data` to plot locations or times. Pass the
original observations to
[`buffer_folds()`](https://gavinsimpson.github.io/naboer/reference/buffer_folds.md)
and
[`as_rset()`](https://gavinsimpson.github.io/naboer/reference/as_rset.md)
too.

A small fold object can take much more memory to export. For example,
rsample stores nearly every row number for each leave-one-out split.
Both export functions estimate the space needed for row numbers first.
The default limit is 1 GiB. Set `max_bytes` for one call or use the
`naboer.max_bytes` option.

Prepare complete model data before building folds. Rebuild the design if
you change observations or their order. Choose the radius for your own
data and check the [accuracy of the
approximation](https://gavinsimpson.github.io/naboer/articles/naboer.html#check-the-approximation-for-large-omissions)
if your folds leave out many observations.

A standard installation includes `mgcv` for model fitting, `clock` for
calendar spans and `units` for distances. Install `sf` for spatial
neighbourhoods, `cubble` for observations stored in a cubble, `tsibble`
for indexed time series, `ape` for phylogenetic neighbourhoods or
`rsample` to import or export resamples. Diagnostic plots use `ggplot2`.
[Package site and worked
examples](https://gavinsimpson.github.io/naboer/).
