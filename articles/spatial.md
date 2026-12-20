# Spatial and spatiotemporal data

``` r

library("naboer")
library("tibble")
library("mgcv")
library("units")

have_ggplot <- requireNamespace("ggplot2", quietly = TRUE)
have_spatial <- requireNamespace("sf", quietly = TRUE)
have_cubble <- have_spatial && requireNamespace("cubble", quietly = TRUE)
have_gratia <- have_cubble && requireNamespace("gratia", quietly = TRUE)

if (have_spatial) {
  library("sf")
}
if (have_cubble) {
  library("dplyr")
  library("cubble")
}
if (have_gratia) {
  library("gratia")
  library("ggplot2")
}
```

Use a distance window to assess observations individually while leaving
nearby observations out of the training data. Use spatial blocks to
assess all observations in an area together. You can also add a distance
buffer around the observations in each assessment block.

Install `sf` to work with station geometries. A standard naboer
installation includes `units` to specify distances. For raster data,
take the locations and values of the cells used for modelling and
represent those locations as `sf` points with the raster’s coordinate
reference system. If you already have fold memberships, supply their row
numbers with
[`custom_folds()`](https://gavinsimpson.github.io/naboer/reference/custom_folds.md).

## Choose smoothness for spatial data

Suppose you want to map daily maximum temperature where weather stations
are sparse. When choosing how smooth the map should be, you can score
the prediction at each station after leaving out that station and nearby
stations. Here we use records from Victoria and New South Wales,
Australia, on 15 January 2018. The data come from the Global Historical
Climatology Network Daily. Install `cubble` to use its copy of the data
and run this example. [Data
documentation](https://huizezhang-sherry.github.io/cubble/reference/climate-data.html),
[cubble paper](https://www.jstatsoft.org/article/view/v110i07).

Use `dplyr` to keep one row per station and retain stations with both
temperature and elevation recorded.

``` r

weather <- historical_tmax |>
  face_temporal() |>
  filter(date == as.Date("2018-01-15")) |>
  unfold(long, lat, elev) |>
  as_tibble() |>
  filter(is.finite(tmax), is.finite(elev))
```

Project station locations onto the Australian Albers grid (EPSG:3577) so
we can use distances in a common coordinate system. Save easting and
northing in kilometres as predictors for the model.

``` r

weather_points <- st_as_sf(weather, coords = c("long", "lat"), crs = 4326) |>
  st_transform(3577)
coordinates <- st_coordinates(weather_points) / 1000
weather_points$east_km <- coordinates[, "X"]
weather_points$north_km <- coordinates[, "Y"]
```

Make one fold per station. Each fold scores the target station and
leaves that station and all stations within 100 km out of the training
data. The radius illustrates a prediction task with few nearby stations.
For your own analysis, choose the distance to reflect where you expect
to make predictions or how far residual dependence extends.

``` r

weather_window <- spatial_window(set_units(100, "km"))
weather_folds <- neighbourhoods(weather_points, spatial = weather_window)
summary(weather_folds)$omission_size
#> [1] 1 8
```

Fit temperature as a function of elevation and a smooth surface over
easting and northing.
[`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md)
supplies the omitted and scored rows to mgcv’s
[`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) for quadratic
neighbourhood cross-validation (QNCV). The Gaussian model here has
quadratic loss, so QNCV gives the same smoothing criterion as
neighbourhood cross-validation (NCV). Fit on `weather_points` in the
same order used to build the folds. The folds determine how
[`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) chooses the smoothing
parameter. The returned model uses all the rows at the chosen
smoothness.

``` r

weather_formula <- tmax ~ elev + s(east_km, north_km, k = 20)
spatial_fit <- gam(weather_formula,
  data = weather_points, method = "QNCV",
  nei = as_nei(weather_folds),
  na.action = na.fail
)
```

Fit the same model with `method = "QNCV"` and leave `nei` unset to use
mgcv’s default leave-one-out criterion.

``` r

loo_fit <- gam(weather_formula,
  data = weather_points, method = "QNCV", na.action = na.fail
)
```

Use gratia’s
[`edf()`](https://gavinsimpson.github.io/gratia/reference/edf.html) to
compare the effective degrees of freedom of the spatial smooth in each
fit. Read the selected smoothing parameters from the fitted models’ `sp`
components.

``` r

tibble(
  criterion = c("Leave-one-out", "Spatial neighbourhoods"),
  smoothing_parameter = c(unname(loo_fit$sp), unname(spatial_fit$sp)),
  effective_degrees_of_freedom = c(edf(loo_fit)$.edf, edf(spatial_fit)$.edf)
)
#> # A tibble: 2 × 3
#>   criterion              smoothing_parameter effective_degrees_of_freedom
#>   <chr>                                <dbl>                        <dbl>
#> 1 Leave-one-out                       0.0485                        14.5 
#> 2 Spatial neighbourhoods              0.210                          9.90
```

Here the spatial neighbourhoods select a smoother surface, with about 10
effective degrees of freedom compared with about 14.5 under
leave-one-out.

Use `gratia` to predict maximum temperature across a grid at the median
station elevation. Use
[`too_far()`](https://gavinsimpson.github.io/gratia/reference/too_far.html)
to mask grid points farther than 0.1 from the nearest station after
scaling each coordinate to the interval from 0 to 1.

``` r

prediction_grid <- data_slice(spatial_fit,
  east_km = evenly(east_km, n = 60),
  north_km = evenly(north_km, n = 60),
  elev = median(weather_points$elev)
)
temperature <- add_fitted(prediction_grid, spatial_fit,
  value = "fitted_tmax", type = "response"
)
outside <- too_far(
  temperature$east_km, temperature$north_km,
  weather_points$east_km, weather_points$north_km, dist = 0.1
)
temperature$fitted_tmax[outside] <- NA_real_
```

Map the fitted temperatures with `ggplot2` and mark the weather
stations. The contours show locations with the same predicted maximum
temperature.

``` r

ggplot(temperature, aes(east_km, north_km)) +
  geom_raster(aes(fill = fitted_tmax)) +
  geom_contour(aes(z = fitted_tmax), colour = "white", alpha = 0.65, na.rm = TRUE) +
  geom_point(data = weather_points, shape = 21, size = 1.6, fill = "white") +
  scale_fill_viridis_c(na.value = "transparent") +
  coord_equal() +
  labs(x = "Easting (km)", y = "Northing (km)", fill = "Fitted maximum\ntemperature (°C)") +
  theme_minimal()
```

![Contour map of fitted maximum temperatures across southeastern
Australia, with weather station locations marked as
dots.](spatial_files/figure-html/plot-spatial-ncv-1.png)

## Assessing individual sites

Define a 200-metre window. You can specify the distance before supplying
any geometry.

``` r

site_window <- spatial_window(set_units(200, "m"))
```

Create six sites on a straight line in a projected coordinate reference
system (CRS) with coordinates in metres.

``` r

sites <- st_as_sf(
  tibble(
    site = letters[1:6], east = c(0, 100, 500, 1000, 2000, 3000), north = 0
  ),
  coords = c("east", "north"), crs = 32632
)
```

Use the window to construct folds. Each fold assesses one site and omits
that site and any others within 200 metres when fitting the model.

``` r

site_folds <- neighbourhoods(sites, spatial = site_window)
```

Compare the first three folds. Sites `a` and `b` are 100 metres apart,
so both are omitted from training when either is assessed. Site `c` is
more than 200 metres from every other site, so its fold omits only site
`c`.

``` r

as_tibble(site_folds, folds = 1:3)
#> # A tibble: 3 × 6
#>   fold  n_assessment n_omission n_analysis n_buffer omitted_fraction
#>   <chr>        <dbl>      <dbl>      <dbl>    <dbl>            <dbl>
#> 1 1                1          2          4        1            0.333
#> 2 2                1          2          4        1            0.333
#> 3 3                1          1          5        0            0.167
```

Distance windows use the original geometries, including lines and
polygons. Supply valid, non-empty geometries with a declared CRS.
Distances and grids use horizontal coordinates only. If your data use
Earth-centred, three-dimensional coordinates, transform them to a
geographic or projected CRS first. For longitude and latitude, `naboer`
uses the current spherical or ellipsoidal distance setting in `sf`, as
selected by
[`sf_use_s2()`](https://r-spatial.github.io/sf/reference/s2.html).

Distance windows and block assignments use the stored coordinates. If
you want your design to use rounded locations, round the coordinates
before constructing the folds.
[`fold_data()`](https://gavinsimpson.github.io/naboer/reference/fold_data.md)
preserves any `sf` precision attribute on the input.

## Assessing spatial blocks

Split the sites into 500-metre square blocks and assess the observations
in one occupied block at a time. The `origin` fixes the grid to the same
anchor if you repeat the analysis on a subset of these sites in the same
CRS.

``` r

blocks <- spatial_folds(sites, size = set_units(500, "m"), origin = c(0, 0))
```

Observations on either side of a block boundary can be close together.
Add a 100-metre buffer to omit nearby observations from training. The
`n_buffer` column counts observations left out of training solely
because of this buffer.

``` r

buffered <- buffer_folds(
  blocks, sites, spatial = spatial_window(set_units(100, "m"))
)
as_tibble(buffered)
#> # A tibble: 5 × 6
#>   fold  n_assessment n_omission n_analysis n_buffer omitted_fraction
#>   <chr>        <dbl>      <dbl>      <dbl>    <dbl>            <dbl>
#> 1 1                1          2          4        1            0.333
#> 2 2                2          3          3        1            0.5  
#> 3 3                1          1          5        0            0.167
#> 4 4                1          1          5        0            0.167
#> 5 5                1          1          5        0            0.167
```

Square cell boundaries pass through `origin = c(x, y)`. With
`shape = "hexagonal"`, a cell is centred on the anchor and `size` is the
distance between opposite edges. The default anchor is calculated from
the data extent.

You can also supply your own polygons with `regions`. By default, an
observation that intersects several cells or touches a shared boundary
goes in the first matching cell. Generated grids are ordered by row from
south to north, with cells in each row ordered west to east. Custom
regions follow their supplied order. If the interiors of custom regions
overlap, use `assignment` to name a column giving the region row number
for each observation. Each assigned region must intersect its
observation. The observations keep their original geometries.

To generate blocks from longitude and latitude,
[`spatial_folds()`](https://gavinsimpson.github.io/naboer/reference/spatial_folds.md)
projects the data onto a local azimuthal equidistant projection centred
on the study area. For large study areas, supply an appropriate
projected `grid_crs`. You must set `grid_crs` if the longitude range
exceeds 180 degrees, as can happen where a study area crosses the 180th
meridian. Geographic distance windows work across this boundary. Block
widths are measured in the grid’s projection, so their surface distances
may vary across a large study area.

Before creating a grid, `naboer` checks its estimated memory use against
the `naboer.max_bytes` option, which defaults to 1 GiB. A larger cell
size or a smaller study extent reduces the number of cells. For points
on a square grid, naboer only needs to store the edges along each axis.

## Repeated station observations

Suppose each site has one observation per day for ten days. Use `site`
as the series key and `date` as the time index.

``` r

observations <- sites[rep(seq_len(nrow(sites)), each = 10), ]
observations$date <- rep(as.Date("2024-01-01") + 0:9, nrow(sites))
```

Reuse the 200-metre spatial window and add a one-day window on either
side of the assessment date. Suppose we predict day 5 at site `b` (row
15). With `combine = "intersection"` we leave out days 4 to 6 at sites
`a` and `b`. With `combine = "union"` we leave out every day at those
two sites, plus days 4 to 6 at all the other sites.

``` r

day_window <- temporal_window(time_span(1, "days"))
joint <- neighbourhoods(
  observations,
  key = site, index = date,
  spatial = site_window, temporal = day_window, combine = "intersection"
)
either <- neighbourhoods(
  observations,
  key = site, index = date,
  spatial = site_window, temporal = day_window, combine = "union"
)
as_tibble(either, folds = 15)
#> # A tibble: 1 × 6
#>   fold  n_assessment n_omission n_analysis n_buffer omitted_fraction
#>   <chr>        <dbl>      <dbl>      <dbl>    <dbl>            <dbl>
#> 1 15               1         32         28       31            0.533
```

Inspect an assessment on the first day at site `a`, the fifth day at
site `b` and the last day at site `f`. The folds at the nearby sites `a`
and `b` omit records from both sites. The fold at site `f` omits records
from that site alone.

``` r

as_tibble(joint, folds = c(1, 15, 60))
#> # A tibble: 3 × 6
#>   fold  n_assessment n_omission n_analysis n_buffer omitted_fraction
#>   <chr>        <dbl>      <dbl>      <dbl>    <dbl>            <dbl>
#> 1 1                1          4         56        3           0.0667
#> 2 15               1          6         54        5           0.1   
#> 3 60               1          2         58        1           0.0333
```

To see all ten visits at each location, put the date on the horizontal
axis. Locations 1 to 6 correspond to sites `a` to `f` in order.

``` r

ggplot2::autoplot(joint, folds = 15, data = observations, view = "time")
```

![Day 5 at site b is scored. The other five visits on days 4 to 6 at
sites a and b are
omitted.](spatial_files/figure-html/joint-time-plot-1.png)

Temporal windows can span stations by default. Use `within = "key"` to
limit the temporal window to each station, or `.by` if both spatial and
temporal windows should be confined to independent groups. Distances
between fixed stations are reused across dates. If sites move, each
observation’s recorded geometry determines its neighbours.

To assess blocks instead of individual observations, use
[`spatiotemporal_folds()`](https://gavinsimpson.github.io/naboer/reference/spatiotemporal_folds.md).
`mode = "crossed"` assesses the observations in a spatial block during a
time block. `mode = "space"` holds out spatial blocks across all dates,
and `mode = "time"` holds out time blocks across stations.

## Fit a GAM to repeated weather observations

Return to the Australian weather stations. To predict a missing
temperature within the observed week, we can use records from other
dates at the same station as well as records from other stations. We
will use a cubble to keep the measurements linked to their station
locations.

Keep the records from 12 to 18 January 2018 at the stations used in the
spatial fit. The model uses `day` to track time within the week.

``` r

station_locations <- weather_points[c("id", "elev", "east_km", "north_km")]
daily_temperatures <- historical_tmax |>
  face_temporal() |>
  as_tibble() |>
  filter(
    id %in% station_locations$id,
    between(date, as.Date("2018-01-12"), as.Date("2018-01-18")),
    is.finite(tmax)
  ) |>
  mutate(day = as.numeric(date - min(date)))
```

Use each station’s `id` to link the daily measurements to the projected
locations. Set `date` as the time index.

``` r

cube <- make_cubble(
  spatial = station_locations, temporal = daily_temperatures,
  key = id, index = date
)
```

[`neighbourhoods()`](https://gavinsimpson.github.io/naboer/reference/neighbourhoods.md)
reads the key and index from the cubble. Each fold omits measurements
within 100 km and within one day of the target, then scores the target
measurement alone.

``` r

cube_folds <- neighbourhoods(
  cube, spatial = weather_window, temporal = day_window,
  combine = "intersection"
)
```

Supply the original cubble to
[`fold_data()`](https://gavinsimpson.github.io/naboer/reference/fold_data.md)
to get one row per station and date in the order used by the folds. Fit
a GAM with the same elevation and spatial terms as before, plus a smooth
for changes in temperature over the week across the region. Use the
joint neighbourhoods to select smoothness for the spatial surface and
the time trend.

``` r

cube_data <- fold_data(cube_folds, cube)
cube_nei <- as_nei(cube_folds)
cube_fit <- gam(
  tmax ~ elev + s(east_km, north_km, k = 20) + s(day, k = 7),
  data = cube_data, method = "QNCV", nei = cube_nei, na.action = na.fail
)
```

Use [`edf()`](https://gavinsimpson.github.io/gratia/reference/edf.html)
to see how much flexibility the fit assigns to the spatial surface and
to the change across days.

``` r

edf(cube_fit)
#> # A tibble: 2 × 2
#>   .smooth              .edf
#>   <chr>               <dbl>
#> 1 s(east_km,north_km)  5.24
#> 2 s(day)               5.49
```

You can pass a nested spatial cubble or its long temporal form. In both
cases,
[`fold_data()`](https://gavinsimpson.github.io/naboer/reference/fold_data.md)
returns one row per measurement with its original site geometry,
including polygons. If the site data contain several geometry columns,
the design uses the active geometry. The `naboer_source` attribute
identifies the original site row and position within the series for
nested data, or the original observation row for long data. Measurements
with missing coordinates remain available for purely temporal folds.

If several columns together identify a series, create a combined key
before constructing a cubble. With an `sf` object or tibble, you can
select the separate columns directly with `key`.
