# Cross-validation fold designs

Grey circles mark the observations we use to fit the model
(**analysis**). We score predictions for the blue squares
(**assessment**). Orange diamonds mark rows we leave out of the fit
without scoring them. The squares and diamonds together show all the
rows we leave out (**omission**).

``` r

library("naboer")
library("tibble")
```

The spatial examples also use `sf` and `units`. The tree example uses
`ape`.

## What `nei` tells mgcv

Make eight observations and specify two folds with
[`custom_folds()`](https://gavinsimpson.github.io/naboer/reference/custom_folds.md).
Fold 1 scores the prediction for row 3. Fold 2 scores rows 4 and 5. Rows
3 and 4 are left out of fitting in both folds, and each is scored in a
different fold.

``` r

observations <- tibble(time = 1:8)
folds <- custom_folds(observations,
  assessment = list(3L, 4:5),
  omission = list(2:4, 3:6)
)
```

![Two folds over eight data rows. Fold 1 fits rows 1 and 5 through 8,
leaves out rows 2 and 4 without scoring, and scores row 3. Fold 2 fits
rows 1, 2, 7 and 8, leaves out rows 3 and 6 without scoring, and scores
rows 4 and
5.](fold-designs_files/figure-html/nei-membership-schematic-1.png)

[`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md)
packs the rows left out of fitting into `a` and the rows scored into
`d`, one fold after another. In each vector the numbers **inside the
boxes** are row numbers in `observations`. The numbers on the horizontal
axis are **positions in the packed vectors**. `ma` and `md` give the
last position for each fold in `a` and `d`, respectively. Each fold
starts one position after the previous endpoint, with the first fold
starting at position 1. Here `ma` is `c(3, 7)`, so the first fold uses
positions 1 to 3 in `a` and the second uses positions 4 to 7.

``` r

nei <- as_nei(folds)
nei[c("a", "ma", "d", "md")]
#> $a
#> [1] 2 3 4 3 4 5 6
#> 
#> $ma
#> [1] 3 7
#> 
#> $d
#> [1] 3 4 5
#> 
#> $md
#> [1] 1 3
```

![An omission strip a contains rows 2, 3, 4 for fold 1 and rows 3, 4, 5,
6 for fold 2. Its cumulative endpoints ma are 3 and 7. An assessment
strip d contains row 3 for fold 1 and rows 4 and 5 for fold 2. Its
cumulative endpoints md are 1 and
3.](fold-designs_files/figure-html/nei-packing-schematic-1.png)

For a given set of smoothing parameters, the NCV criterion uses
predictions from the fit with each fold’s `a` rows left out. It adds the
loss for the corresponding `d` rows, here row 3 from the first fold and
rows 4 and 5 from the second. mgcv calculates the leave-out predictions
through an approximation to refitting, chooses the smoothing parameters
by minimising the criterion, and uses all the data for the final model.
See [Assessment, omission and prediction
targets](https://gavinsimpson.github.io/naboer/articles/naboer.md) for a
worked fit.

Use
[`custom_folds()`](https://gavinsimpson.github.io/naboer/reference/custom_folds.md)
to supply membership directly or
[`from_rset()`](https://gavinsimpson.github.io/naboer/reference/as_rset.md)
to import existing `rsample` splits. In an imported split, rows outside
both the analysis and assessment sets are the extra omissions.

## Leave-one-out and random V-fold

Both designs score every observation once across the full set of folds.
[`loo_folds()`](https://gavinsimpson.github.io/naboer/reference/loo_folds.md)
holds out one observation at a time.
[`vfold_folds()`](https://gavinsimpson.github.io/naboer/reference/vfold_folds.md)
assigns observations to V folds and holds out one fold at a time. In
this example the random design has three folds, each with four
observations.

``` r

times <- tibble(day = 1:12, date = as.Date("2024-01-01") + day - 1L)
loo <- loo_folds(times)
random <- vfold_folds(times, v = 3, seed = 2026)
```

![Two rows of twelve observations. Leave-one-out assesses only
observation 5. Random three-fold assesses four observations scattered
along the row. All remaining observations are used for
fitting.](fold-designs_files/figure-html/schematic-basic-plot-1.png)

## Temporal neighbourhoods and blocks

Both examples leave out days 4 to 6 and use observations on either side
for fitting. The neighbourhood has a one-day radius and scores only the
focal day, day 5. The three-day temporal block scores all three held-out
days.

``` r

time_neighbours <- neighbourhoods(times,
  index = date, temporal = temporal_window(time_span(1, "days"))
)
time_blocks <- temporal_folds(times, index = date, size = time_span(3, "days"))
```

![Two timelines both leave out days 4 to 6. The neighbourhood assesses
day 5 and omits days 4 and 6 without assessing them. The block assesses
all three days. Earlier and later days are used for fitting in both
timelines.](fold-designs_files/figure-html/schematic-temporal-plot-1.png)

## Expanding and sliding forecasts

At the origin on day 6, the expanding window uses all observations
through that day, and the sliding window uses the most recent three
days. Both skip day 7 as a gap and score forecasts for days 8 and 9, the
two-day horizon. Days 10 to 12 are beyond that horizon and unavailable
for fitting at this origin. Moving the origin forward also moves the gap
and horizon.

``` r

origins <- times$date[c(6, 8)]
gap <- time_span(1, "days")
horizon <- time_span(2, "days")
expanding <- forecast_folds(times,
  index = date, origins = origins, gap = gap, horizon = horizon
)
sliding <- forecast_folds(times,
  index = date, origins = origins, gap = gap, horizon = horizon,
  window = "sliding", lookback = time_span(3, "days")
)
```

![Both forecast folds have their origin on day 6, omit day 7 as a gap,
assess days 8 and 9, and omit days 10 to 12 beyond the horizon. The
expanding window fits days 1 to 6. The sliding window fits days 4 to 6
and omits days 1 to
3.](fold-designs_files/figure-html/schematic-forecast-plot-1.png)

## Spatial holdouts and buffers

A spatial block fold scores all observations in a held-out region.
Adding a buffer leaves the assessment rows unchanged and removes nearby
observations from fitting. Here the circles mark the 120 m windows
around assessment sites. A focal spatial neighbourhood instead scores
one observation per fold.

``` r

sites <- tibble(
  site = LETTERS[1:12],
  easting = c(130, 250, 360, 430, 550, 720, 110, 250, 370, 450, 590, 730),
  northing = c(145, 340, 360, 350, 190, 80, 580, 710, 450, 460, 690, 550)
) |>
  sf::st_as_sf(coords = c("easting", "northing"), crs = 32631, remove = FALSE)

block_width <- 400
radius <- 120
site_window <- spatial_window(units::set_units(radius, "m"))
spatial_blocks <- spatial_folds(sites,
  size = units::set_units(block_width, "m"), origin = c(0, 0)
)
spatial_buffer <- buffer_folds(spatial_blocks, sites, spatial = site_window)
spatial_focal <- neighbourhoods(sites, spatial = site_window)
```

![Three maps of the same sites. A square block fold scores three sites
in its lower left cell. Buffering the block adds omitted sites across
its boundaries. The focal neighbourhood scores one site and omits only
its nearby
sites.](fold-designs_files/figure-html/schematic-spatial-plot-1.png)

## Spatiotemporal neighbourhoods

Every point represents one observation at a station on a day. Both folds
score station B on day 5. The spatial window reaches 140 m either side
of B and the time window reaches one day either side of the focal date.
With intersection, observations must be inside both windows to be
omitted. With union, being inside either window is enough.

``` r

stations <- tibble(
  station = LETTERS[1:5],
  easting = c(75, 200, 350, 520, 685),
  northing = 100
)
station_days <- merge(stations, data.frame(day = 1:9))
# Times are elapsed seconds. The observations fall at the middle of each day.
station_days$time <- 86400 * (station_days$day - 0.5)
station_days <- sf::st_as_sf(station_days,
  coords = c("easting", "northing"), crs = 32631, remove = FALSE
)
focal_row <- which(station_days$station == "B" & station_days$day == 5L)

station_radius <- 140
station_window <- spatial_window(units::set_units(station_radius, "m"))
day_window <- temporal_window(time_span(1, "days"))
near_in_both <- neighbourhoods(station_days,
  spatial = station_window, temporal = day_window,
  key = station, index = time, combine = "intersection"
)
near_in_either <- neighbourhoods(station_days,
  spatial = station_window, temporal = day_window,
  key = station, index = time, combine = "union"
)
```

![Two station-by-day grids. Both score station B on day five. In the
intersection panel, omissions fall in the overlap of the near-station
and near-date bands. In the union panel, omissions extend across both
bands.](fold-designs_files/figure-html/schematic-joint-plot-1.png)

## Spatiotemporal blocks

For the same stations and dates, use 400 m spatial blocks and three-day
time blocks. The crossed design holds out one spatial block during one
time block. The space-only design holds out a spatial block across all
dates. The time-only design holds out a time block across all stations.
Each panel shows the fold that includes station B on day 5.

``` r

block_designs <- lapply(c("crossed", "space", "time"), function(mode) {
  spatiotemporal_folds(station_days,
    spatial_size = units::set_units(block_width, "m"),
    temporal_size = time_span(3, "days"),
    spatial_origin = c(0, 0), temporal_origin = 0,
    mode = mode, key = station, index = time
  )
})
```

![Three station-by-day grids. Crossed blocks hold out stations A to C on
days four to six. Space-only blocks hold out those stations on every
day. Time-only blocks hold out those days at all
stations.](fold-designs_files/figure-html/schematic-crossed-plot-1.png)

## Observational groups

Use
[`group_folds()`](https://gavinsimpson.github.io/naboer/reference/group_folds.md)
to score every observation from one site together. For nested groups,
select all the columns that identify a group. Supply `v` to allocate
whole groups to a smaller number of folds.

``` r

visits <- tibble(
  site = rep(c("A", "B", "C"), each = 4),
  visit = rep(1:4, times = 3)
)
site_folds <- group_folds(visits, group = site)
```

![Two folds shown as sets of four visits to each of three sites. The
first fold assesses all visits to site A and the second assesses all
visits to site B. Each fold fits on visits to the other two
sites.](fold-designs_files/figure-html/schematic-groups-plot-1.png)

## Environmental clusters

[`environmental_folds()`](https://gavinsimpson.github.io/naboer/reference/environmental_folds.md)
can cluster observations by numeric predictors using k-means. Each
cluster becomes a holdout. Use `strata` to hold out existing
environmental categories such as habitat types.

``` r

climate <- tibble(
  temperature = c(10, 11, 12, 10.5, 15, 16, 17, 16.5, 22, 23, 25, 24),
  moisture = c(72, 77, 70, 65, 35, 43, 38, 31, 49, 57, 53, 45)
)
climate_folds <- environmental_folds(
  climate, predictors = c(temperature, moisture), v = 3, seed = 22
)
```

![Temperature and moisture scatterplots with three separated clusters.
One fold assesses all four observations in the cool, wet cluster.
Another assesses the four warmest observations. Each fold fits on the
remaining two
clusters.](fold-designs_files/figure-html/schematic-environments-plot-1.png)

## Phylogenetic clades and neighbourhoods

A clade fold scores all observations of its held-out taxa. A focal
neighbourhood scores one observation and excludes other observations
within the specified branch-length distance. Here oak and beech are two
units apart. Both are omitted from the fold fit in each panel.

``` r

tree <- ape::read.tree(text = "((oak:1,beech:1):2,(pine:1,fir:1):2);")
taxa <- tibble(taxon = tree$tip.label, tip_y = 4:1)
clade_folds <- phylogenetic_folds(
  taxa, tree, taxon, clades = list(c("oak", "beech"), c("pine", "fir"))
)
near_taxon <- neighbourhoods(
  taxa, phylogenetic = phylogenetic_window(tree, taxon, radius = 2)
)
```

![Two copies of a tree with oak and beech on one branch and pine and fir
on the other. The clade fold assesses oak and beech. The focal fold
assesses oak and omits beech without scoring it. Both folds fit on pine
and fir.](fold-designs_files/figure-html/schematic-phylogeny-plot-1.png)

[`phylogenetic_folds()`](https://gavinsimpson.github.io/naboer/reference/phylogenetic_folds.md)
can also hold out groups formed by complete-linkage clustering of
distances along the tree. Use `v` for a number of clusters or `height`
for the maximum allowed distance between two taxa in a cluster.
