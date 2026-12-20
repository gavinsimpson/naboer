# Specify a spatial neighbourhood

Distances are measured between the original geometries, including
polygons. Distances and grids use the horizontal coordinates only.
Projected Z (height) and M (measure) values stay in the data but do not
affect folds. Transform geocentric coordinates to a projected or
geographic CRS first. The current sf spherical/ellipsoidal setting is
respected and never changed. Distances use stored coordinates without
implicit precision rounding. To use rounded coordinates, transform them
explicitly before constructing folds.

## Usage

``` r
spatial_window(radius)
```

## Arguments

- radius:

  A nonnegative scalar with physical distance units, for example
  `units::set_units(5, "km")`.

## Value

A spatial window specification.

## Examples

``` r
d <- sf::st_as_sf(data.frame(x = c(0, 1, 5, 6), y = 0, t = 1:4),
  coords = c("x", "y"), crs = 3857)
w <- spatial_window(units::set_units(1, "m"))
omission_indices(neighbourhoods(d, spatial = w), 1)
#> [[1]]
#> [1] 1 2
#> 
```
