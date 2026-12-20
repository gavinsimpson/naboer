# Construct spatial cross-validation folds

Blocks are defined independently of buffers and fold counts. Shared
boundaries are assigned to the first region in deterministic grid/region
order. Features intersecting several blocks are also assigned to the
first intersected block. Assignments use the original observation
geometries. Geographic grids use a local azimuthal equidistant
projection centred on the data bounding box unless `grid_crs` is
supplied. Grids use horizontal coordinates only. Transform geocentric
coordinates before use. See
[`spatial_window()`](https://gavinsimpson.github.io/naboer/reference/spatial_window.md).

## Usage

``` r
spatial_folds(
  data,
  size = NULL,
  shape = c("square", "hexagonal"),
  regions = NULL,
  assignment = NULL,
  origin = NULL,
  grid_crs = NULL,
  v = NULL,
  balance = TRUE,
  seed = NULL,
  key = NULL,
  index = NULL,
  .by = NULL,
  id = NULL
)
```

## Arguments

- data:

  A data frame, tibble, sf object, tsibble, or cubble.

- size:

  A positive scalar with physical distance units, defining grid width.

- shape:

  Square or hexagonal grid cells.

- regions:

  Optional sf/sfc polygon regions instead of a generated grid.

- assignment:

  Optional tidy selection of a column containing integer region row
  numbers. Required to resolve overlapping custom regions.

- origin:

  Optional numeric x/y grid anchor in the grid CRS. The grid extends in
  both directions from the anchor: square cell boundaries pass through
  it, and a hexagonal cell is centred on it. By default, divide each
  minimum coordinate by the cell width, round down, then multiply by the
  width. Cells run west to east in rows from south to north.

- grid_crs:

  Optional projected CRS for generating grid cells.

- v:

  Optional number of folds to assign whole blocks to.

- balance:

  Balance observation counts when assigning whole blocks.

- seed:

  Optional local random seed.

- key, index, .by, id:

  Tidy selections of series keys, temporal index, independent domains,
  and observation identifiers.

## Value

A `naboer_folds` object.

## Examples

``` r
d <- sf::st_as_sf(data.frame(x = c(0, 1, 5, 6), y = 0, t = 1:4),
  coords = c("x", "y"), crs = 3857)
assessment_indices(spatial_folds(d, units::set_units(3, "m"), origin = c(-1, -1)))
#> [[1]]
#> [1] 1 2
#> 
#> [[2]]
#> [1] 3
#> 
#> [[3]]
#> [1] 4
#> 
```
