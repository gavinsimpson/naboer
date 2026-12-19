#' Specify a spatial neighbourhood
#'
#' Distances are measured between the original geometries, including polygons.
#' Distances and grids use the horizontal coordinates only. Projected Z
#' (height) and M (measure) values stay in the data but do not affect folds.
#' Transform geocentric coordinates to a projected or geographic CRS first.
#' The current sf spherical/ellipsoidal setting is respected and never changed.
#' Distances use stored coordinates without implicit precision rounding. To use
#' rounded coordinates, transform them explicitly before constructing folds.
#' @param radius A nonnegative scalar with physical distance units, for example
#'   `units::set_units(5, "km")`.
#' @return A spatial window specification.
#' @export
#' @examplesIf requireNamespace("sf", quietly = TRUE)
#' d <- sf::st_as_sf(data.frame(x = c(0, 1, 5, 6), y = 0, t = 1:4),
#'   coords = c("x", "y"), crs = 3857)
#' w <- spatial_window(units::set_units(1, "m"))
#' omission_indices(neighbourhoods(d, spatial = w), 1)
spatial_window <- function(radius) {
  if (!inherits(radius, "units") || length(radius) != 1L ||
    !is.finite(as.numeric(radius)) || as.numeric(radius) < 0) {
    abort_naboer("`radius` must be one finite, nonnegative distance with units.")
  }
  tryCatch(units::set_units(radius, "m"), error = function(e) {
    abort_naboer("`radius` must have physical distance units.")
  })
  structure(list(radius = radius), class = "naboer_spatial_window")
}

geometry_columns <- function(data) {
  cols <- names(data)[vapply(data, inherits, logical(1), "sfc")]
  active <- attr(data, "sf_column", exact = TRUE)
  if (length(active) == 1L && active %in% cols) active else cols
}

check_spatial_crs <- function(crs) {
  if (is.na(crs)) {
    abort_naboer("Spatial operations require a declared CRS. Set it with sf::st_set_crs().", "geometry")
  }
  if (grepl("geocentricX", crs$wkt, fixed = TRUE) ||
      grepl("+proj=geocent", crs$proj4string, fixed = TRUE)) {
    abort_naboer("Transform geocentric coordinates to a projected or geographic CRS with sf::st_transform().", "geometry")
  }
}

spatial_geometry <- function(ctx) {
  need_package("sf")
  cols <- geometry_columns(ctx$data)
  if (length(cols) != 1L) {
    abort_naboer("Spatial operations require one active sf geometry column.", "geometry")
  }
  geom <- ctx$data[[cols]]
  # GEOS predicates may apply sf precision rounding whereas st_distance() uses
  # stored coordinates. Use one coordinate interpretation throughout queries;
  # the canonical data retain their original geometry and precision metadata.
  geom <- sf::st_set_precision(geom, 0)
  check_spatial_crs(sf::st_crs(geom))
  geom <- sf::st_zm(geom)
  if (any(sf::st_is_empty(geom)) || anyNA(sf::st_is_valid(geom)) ||
    !all(sf::st_is_valid(geom))) {
    abort_naboer("Geometry must be nonempty and valid; repair it explicitly before constructing folds.", "geometry")
  }
  geom
}

spatial_engine <- function(geom) {
  if (!sf::st_is_longlat(geom)) "GEOS" else if (sf::sf_use_s2()) "s2" else "ellipsoidal"
}

spatial_filter_hits <- function(geom, rows, hits, radius, engine, limit = 100000L) {
  sizes <- lengths(hits)
  # With s2 disabled, sf rebuilds two geometries per pair in elementwise
  # mode. Use its one-to-many ellipsoidal calculation instead.
  if (engine == "ellipsoidal") {
    return(lapply(seq_along(rows), function(j) {
      ids <- hits[[j]]
      if (!length(ids)) return(integer())
      keep <- logical(length(ids))
      for (start in seq.int(1, length(ids), by = limit)) {
        i <- seq.int(start, min(length(ids), start + as.double(limit) - 1))
        d <- sf::st_distance(geom[rows[[j]]], geom[ids[i]])
        keep[i] <- as.numeric(d) <= radius
      }
      as.integer(ids[keep])
    }))
  }
  target <- as.integer(unlist(hits, use.names = FALSE))
  source <- rep.int(seq_along(rows), sizes)
  keep <- logical(length(target))
  if (length(target)) {
    for (start in seq.int(1, length(target), by = limit)) {
      i <- seq.int(start, min(length(target), start + as.double(limit) - 1))
      distances <- sf::st_distance(geom[rows[source[i]]], geom[target[i]], by_element = TRUE)
      keep[i] <- as.numeric(distances) <= radius
    }
  }
  unname(split(target[keep], factor(source[keep], levels = seq_along(rows))))
}

# Map neighbouring geometries to occupied groups in the current domain.
spatial_group_targets <- function(geometry, domains, membership) {
  targets <- vector("list", length(geometry))
  lookup <- integer(max(geometry))
  indexed <- inherits(membership, "naboer_index")
  for (groups in split(seq_along(geometry), domains)) {
    lookup[geometry[groups]] <- groups
    for (i in groups) {
      g <- geometry[[i]]
      neighbours <- if (indexed) index_get(membership, g) else membership[[g]]
      ids <- lookup[neighbours]
      targets[[i]] <- sort.int(ids[ids > 0L])
    }
    lookup[geometry[groups]] <- 0L
  }
  targets
}

# Query unique geometries first, then expand to observation rows only when needed.
spatial_membership <- function(ctx, window) {
  if (!inherits(window, "naboer_spatial_window")) {
    abort_naboer("`spatial` must be created with spatial_window().")
  }
  geom <- spatial_geometry(ctx)
  lookup <- as.integer(vctrs::vec_group_id(as.list(geom)))
  unique_geom <- geom[!duplicated(lookup)]
  membership <- vector("list", length(unique_geom))
  batch_size <- getOption("naboer.spatial_batch_size", 1000L)
  if (!is.numeric(batch_size) || length(batch_size) != 1L ||
    !is.finite(batch_size) || batch_size < 1 ||
    batch_size != floor(batch_size) || batch_size > .Machine$integer.max) {
    abort_naboer("`naboer.spatial_batch_size` must be a positive integer within the R index range.")
  }
  # Pad only the candidate search. The final distance check uses the exact
  # radius, even at zero. Geographic predicates work in metres on Earth.
  geographic <- sf::st_is_longlat(geom)
  if (geographic) {
    radius <- as.numeric(units::set_units(window$radius, "m"))
    search_radius <- radius + 1e-6 + 8 * .Machine$double.eps * radius
  } else {
    radius <- as.numeric(units::set_units(window$radius, sf::st_crs(geom)$ud_unit,
      mode = "standard"
    ))
    boxes <- if (radius == 0) {
      unique_geom
    } else {
      lapply(unique_geom, function(g) {
        b <- sf::st_bbox(g)
        pad <- 8 * .Machine$double.eps * max(abs(b), radius)
        xx <- c(b[[1L]] - radius - pad, b[[3L]] + radius + pad)
        yy <- c(b[[2L]] - radius - pad, b[[4L]] + radius + pad)
        sf::st_polygon(list(cbind(xx[c(1, 2, 2, 1, 1)], yy[c(1, 1, 2, 2, 1)])))
      })
    }
    if (!inherits(boxes, "sfc")) boxes <- sf::st_sfc(boxes, crs = sf::st_crs(geom))
  }
  # Bound the worst-case number of candidate pairs in a dense search.
  batch_size <- min(as.double(batch_size), max(1, floor(1e6 / length(unique_geom))))
  engine <- spatial_engine(geom)
  for (start in seq.int(1, length(unique_geom), by = batch_size)) {
    rows <- seq.int(start, min(length(unique_geom), start + batch_size - 1))
    hits <- if (geographic) {
      sf::st_is_within_distance(unique_geom[rows], unique_geom,
        dist = search_radius, sparse = TRUE
      )
    } else {
      sf::st_intersects(boxes[rows], unique_geom, sparse = TRUE)
    }
    membership[rows] <- spatial_filter_hits(unique_geom, rows, hits, radius, engine)
  }
  # Distinct domains may share a geometry, but never an omission set.
  pair <- group_ids(tibble::tibble(geometry = lookup, domain = ctx$domains), c("geometry", "domain"))
  group <- as.integer(pair)
  first <- match(seq_len(max(pair)), group)
  group_order <- order(group, seq_len(ctx$n))
  counts <- tabulate(group)
  group_ends <- cumsum(counts)
  group_starts <- c(1L, head(group_ends, -1L) + 1L)
  targets <- spatial_group_targets(lookup[first], ctx$domains[first], membership)
  target_sizes <- lengths(targets)
  targets <- as.integer(unlist(targets, use.names = FALSE))
  starts <- group_starts[targets]
  stops <- group_ends[targets]
  ends <- cumsum(as.double(target_sizes))
  accumulated <- c(0, cumsum(as.double(stops) - starts + 1))
  members <- structure(
    list(
      start = as.integer(starts), end = as.integer(stops),
      ends = ends, sizes = diff(c(0, accumulated[ends + 1])),
      order = group_order
    ),
    class = c("naboer_multiranges", "naboer_index")
  )
  out <- shared_index(members, group)
  out$group_members <- list_index(membership)
  out$observation_groups <- lookup
  out$fold_groups <- lookup
  out$domains <- ctx$domains
  out$observation_domains <- ctx$domains
  attr(out, "spatial_engine") <- spatial_engine(geom)
  out
}

#' Construct spatial cross-validation folds
#'
#' Blocks are defined independently of buffers and fold counts. Shared boundaries
#' are assigned to the first region in deterministic grid/region order. Features
#' intersecting several blocks are also assigned to the first intersected block.
#' Assignments use the original observation geometries. Geographic grids use a
#' local azimuthal equidistant projection centred on the data bounding box unless
#' `grid_crs` is supplied. Grids use horizontal coordinates only. Transform
#' geocentric coordinates before use. See [spatial_window()].
#' @param data A data frame, tibble, sf object, tsibble, or cubble.
#' @param size A positive scalar with physical distance units, defining grid width.
#' @param shape Square or hexagonal grid cells.
#' @param regions Optional sf/sfc polygon regions instead of a generated grid.
#' @param assignment Optional tidy selection of a column containing integer region
#'   row numbers. Required to resolve overlapping custom regions.
#' @param origin Optional numeric x/y grid anchor in the grid CRS. The grid
#'   extends in both directions from the anchor: square cell boundaries pass
#'   through it, and a hexagonal cell is centred on it. By default, divide
#'   each minimum coordinate by the cell width, round down, then multiply by
#'   the width. Cells run west to east in rows from south to north.
#' @param grid_crs Optional projected CRS for generating grid cells.
#' @param v Optional number of folds to assign whole blocks to.
#' @param balance Balance observation counts when assigning whole blocks.
#' @param seed Optional local random seed.
#' @param key,index,.by,id Tidy selections of series keys, temporal index,
#'   independent domains, and observation identifiers.
#' @return A `naboer_folds` object.
#' @export
#' @examplesIf requireNamespace("sf", quietly = TRUE)
#' d <- sf::st_as_sf(data.frame(x = c(0, 1, 5, 6), y = 0, t = 1:4),
#'   coords = c("x", "y"), crs = 3857)
#' assessment_indices(spatial_folds(d, units::set_units(3, "m"), origin = c(-1, -1)))
spatial_folds <- function(data, size = NULL, shape = c("square", "hexagonal"),
                          regions = NULL, assignment = NULL, origin = NULL,
                          grid_crs = NULL, v = NULL, balance = TRUE, seed = NULL,
                          key = NULL, index = NULL, .by = NULL, id = NULL) {
  ctx <- prepare_data(data,
    key = rlang::enquo(key), index = rlang::enquo(index),
    by = rlang::enquo(.by), id = rlang::enquo(id)
  )
  shape <- match.arg(shape)
  block <- spatial_blocks(
    ctx, size, shape, regions, rlang::enquo(assignment),
    origin, grid_crs
  )
  group_folds_from_blocks(ctx, block,
    v = v, balance = balance, seed = seed,
    spec = list(
      strategy = "spatial", size = size,
      shape = shape, origin = attr(block, "origin"),
      assignment = attr(block, "assignment"),
      grid_crs = attr(block, "grid_crs"),
      spatial_engine = attr(block, "spatial_engine")
    )
  )
}

spatial_blocks <- function(ctx, size = NULL, shape = "square", regions = NULL,
                           assignment = rlang::quo(NULL), origin = NULL,
                           grid_crs = NULL) {
  geom <- spatial_geometry(ctx)
  assigned <- select_cols(ctx$data, assignment, "assignment")
  block <- NULL
  if (length(assigned) > 1L) abort_naboer("`assignment` must select one column.")
  if (!is.null(regions)) {
    if (!inherits(regions, c("sf", "sfc"))) {
      abort_naboer("`regions` must be an sf or sfc polygon object.")
    }
    regions <- sf::st_set_precision(sf::st_geometry(regions), 0)
    if (is.na(sf::st_crs(regions)) || !length(regions) ||
      any(sf::st_is_empty(regions)) || !all(sf::st_is_valid(regions)) ||
      !all(sf::st_geometry_type(regions) %in% c("POLYGON", "MULTIPOLYGON"))) {
      abort_naboer("`regions` must contain nonempty valid polygons with a CRS.", "geometry")
    }
    check_spatial_crs(sf::st_crs(regions))
    regions <- sf::st_zm(sf::st_transform(regions, sf::st_crs(geom)))
    if (!length(assigned)) {
      if (sf::st_is_longlat(regions) && sf::sf_use_s2()) {
        hits <- sf::st_intersects(regions, sparse = TRUE, model = "closed")
        overlapping <- FALSE
        for (i in seq_along(hits)) {
          others <- hits[[i]][hits[[i]] > i]
          if (!length(others)) next
          intersection <- sf::st_intersection(regions[i], regions[others])
          if (any(as.numeric(sf::st_area(intersection)) > 0)) {
            overlapping <- TRUE
            break
          }
        }
      } else {
        intersections <- suppressMessages(sf::st_relate(regions, pattern = "T********", sparse = TRUE))
        overlapping <- any(lengths(intersections) > 1L)
      }
      if (overlapping) {
        abort_naboer("Custom regions overlap in their interiors; supply an explicit `assignment` column.", "geometry")
      }
    }
  } else {
    if (length(assigned)) abort_naboer("`assignment` requires custom `regions`.")
    width <- spatial_window(size)$radius
    if (as.numeric(width) <= 0) abort_naboer("Grid `size` must be positive.")
    if (!is.null(grid_crs)) {
      check_spatial_crs(sf::st_crs(grid_crs))
      if (isTRUE(sf::st_is_longlat(sf::st_crs(grid_crs)))) {
        abort_naboer("`grid_crs` must be projected.")
      }
      geom <- sf::st_transform(geom, grid_crs)
    }
    if (sf::st_is_longlat(geom)) {
      bb <- sf::st_bbox(geom)
      if (bb[[3]] - bb[[1]] > 180) {
        abort_naboer("This geographic extent spans more than 180 degrees of longitude; supply an appropriate projected `grid_crs` to resolve the grid across the antimeridian.", "geometry")
      }
      projection <- sprintf(
        "+proj=aeqd +lat_0=%.10f +lon_0=%.10f +datum=WGS84 +units=m",
        mean(bb[c(2, 4)]), mean(bb[c(1, 3)])
      )
      geom <- sf::st_transform(geom, projection)
    }
    if (sf::st_is_longlat(geom)) abort_naboer("`grid_crs` must be projected.")
    width <- as.numeric(units::set_units(width, sf::st_crs(geom)$ud_unit,
      mode = "standard"
    ))
    if (is.null(origin)) {
      origin <- floor(as.numeric(sf::st_bbox(geom)[c(1, 2)]) / width) * width
    }
    if (!is.numeric(origin) || length(origin) != 2L || any(!is.finite(origin))) {
      abort_naboer("`origin` must contain finite x and y grid coordinates.")
    }
    if (shape == "hexagonal") {
      regions <- spatial_hex_grid(geom, width, origin)
    } else {
      block <- spatial_square_blocks(geom, width, origin)
    }
  }
  if (length(assigned)) {
    block <- ctx$data[[assigned]]
    if (!is.numeric(block) || anyNA(block) || any(!is.finite(block)) ||
      any(block != floor(block)) ||
      any(block < 1L | block > length(regions))) {
      abort_naboer("`assignment` must contain valid integer region row numbers.")
    }
    matched <- sf::st_intersects(geom, regions, sparse = TRUE)
    if (any(!vapply(seq_along(block), function(i) block[[i]] %in% matched[[i]], logical(1)))) {
      abort_naboer("Each assigned region must intersect its observation geometry.")
    }
  } else if (is.null(block)) {
    block <- spatial_first_region(geom, regions)
  }
  block <- group_ids(tibble::tibble(domain = ctx$domains, block = block), c("domain", "block"))
  attr(block, "origin") <- origin
  attr(block, "grid_crs") <- sf::st_crs(geom)
  attr(block, "assignment") <- assigned
  attr(block, "spatial_engine") <- if (sf::st_is_longlat(geom) && sf::sf_use_s2()) "s2" else "GEOS"
  block
}

spatial_first_region <- function(geom, regions) {
  args <- list(geom, regions, sparse = TRUE)
  if (sf::st_is_longlat(geom) && sf::sf_use_s2()) args$model <- "closed"
  matched <- do.call(sf::st_intersects, args)
  if (any(lengths(matched) == 0L)) abort_naboer("Some observations do not intersect any spatial region.")
  vapply(matched, min, integer(1))
}

spatial_square_blocks <- function(geom, width, origin) {
  # Compute every edge from the anchor. Adding widths to an extent-dependent
  # offset can move a shared edge by a rounding error after subsetting.
  bb <- as.numeric(sf::st_bbox(geom))
  first <- floor((bb[1:2] - origin) / width) - 1
  last <- floor((bb[3:4] - origin) / width) + 1
  n <- last - first
  points <- inherits(geom, "sfc_POINT")
  if (points) {
    # Only the two edge vectors and their temporary work arrays are built.
    spatial_check_grid_size(sum(n + 1), bytes = 64)
    if (prod(n) > 2^53) {
      abort_naboer("Square cell numbers exceed the exact integer range. Increase `size`.", "overflow")
    }
  } else {
    spatial_check_grid_size(prod(n))
  }
  x <- origin[[1]] + seq.int(first[[1]], last[[1]]) * width
  y <- origin[[2]] + seq.int(first[[2]], last[[2]]) * width
  if (any(diff(x) <= 0) || any(diff(y) <= 0) ||
      x[1] >= bb[1] || y[1] >= bb[2] || max(x) < bb[3] || max(y) < bb[4]) {
    abort_naboer("Grid edges cannot be distinguished at this precision. Increase `size` or move `origin` closer to the data.", "geometry")
  }
  # Order cells from south to north and west to east. An open lower
  # endpoint assigns an edge point to the first intersected cell.
  if (points) {
    xy <- sf::st_coordinates(geom)
    col <- findInterval(xy[, 1], x, left.open = TRUE)
    row <- findInterval(xy[, 2], y, left.open = TRUE)
    return(col + (row - 1) * n[[1]])
  }
  cells <- lapply(seq_len(prod(n)) - 1, function(i) {
    col <- i %% n[[1]] + 1
    row <- i %/% n[[1]] + 1
    sf::st_polygon(list(cbind(
      x[col + c(0, 1, 1, 0, 0)], y[row + c(0, 0, 1, 1, 0)]
    )))
  })
  spatial_first_region(geom, sf::st_sfc(cells, crs = sf::st_crs(geom)))
}

#' Construct spatiotemporal block folds
#'
#' @inheritParams spatial_folds
#' @param spatial_size Spatial grid width with physical distance units.
#' @param temporal_size A time span specifying temporal block width.
#' @param mode Cross space and time blocks, or hold out space/time blocks alone.
#' @param spatial_origin,temporal_origin Origins for the respective block systems.
#' @param within Temporal grouping, `"key"` or `"domain"`; the default is
#'   `"domain"` so temporal blocks align across sites.
#' @return A `naboer_folds` object.
#' @export
#' @examplesIf requireNamespace("sf", quietly = TRUE)
#' d <- sf::st_as_sf(data.frame(x = c(0, 1, 5, 6), y = 0, t = 1:4),
#'   coords = c("x", "y"), crs = 3857)
#' f <- spatiotemporal_folds(d, units::set_units(3, "m"), time_span(2), index = t)
#' assessment_indices(f)
spatiotemporal_folds <- function(data, spatial_size = NULL, temporal_size = NULL,
                                 mode = c("crossed", "space", "time"),
                                 shape = c("square", "hexagonal"), regions = NULL,
                                 assignment = NULL, spatial_origin = NULL,
                                 temporal_origin = NULL, grid_crs = NULL,
                                 within = "domain", v = NULL, balance = TRUE,
                                 seed = NULL, key = NULL, index = NULL,
                                 .by = NULL, id = NULL) {
  mode <- match.arg(mode)
  shape <- match.arg(shape)
  ctx <- prepare_data(data,
    key = rlang::enquo(key), index = rlang::enquo(index),
    by = rlang::enquo(.by), id = rlang::enquo(id)
  )
  space <- if (mode != "time") {
    spatial_blocks(
      ctx, spatial_size, shape, regions, rlang::enquo(assignment),
      spatial_origin, grid_crs
    )
  }
  time <- if (mode != "space") temporal_blocks(ctx, temporal_size, temporal_origin, within)
  blocks <- switch(mode,
    space = space,
    time = time,
    crossed = group_ids(tibble::tibble(space = space, time = time), c("space", "time"))
  )
  group_folds_from_blocks(ctx, blocks,
    v = v, balance = balance, seed = seed,
    spec = list(
      strategy = "spatiotemporal", mode = mode,
      spatial_size = spatial_size,
      temporal_size = temporal_size, shape = shape,
      assignment = if (!is.null(space)) attr(space, "assignment") else character(),
      spatial_origin = if (!is.null(space)) attr(space, "origin"),
      temporal_origin = temporal_origin, within = within,
      grid_crs = if (!is.null(space)) attr(space, "grid_crs"),
      spatial_engine = if (!is.null(space)) attr(space, "spatial_engine")
    )
  )
}

# Public cubble accessors retain the original geometry and the long-form order.
cubble_data <- function(data) {
  need_package("cubble")
  key <- tsibble::key_vars(data)
  index <- cubble::index_var(data)
  nested <- inherits(data, "spatial_cubble_df")
  spatial_face <- cubble::spatial(data)
  spatial <- tibble::as_tibble(spatial_face)
  if (!length(key) || !all(key %in% names(spatial)) || anyDuplicated(spatial[key])) {
    abort_naboer("Cubble spatial keys must uniquely identify spatial records.", "alignment")
  }
  if (nested) {
    # The temporal face can sort tsibble-valued series. Carry each observation's
    # position through conversion, then recover its outer row from the key.
    column_names <- unique(c(names(data), unlist(lapply(data$ts, names), use.names = FALSE)))
    subrow_column <- tail(make.unique(c(column_names, ".naboer_source_subrow")), 1L)
    data$ts <- lapply(data$ts, function(series) {
      series[[subrow_column]] <- seq_len(nrow(series))
      series
    })
    long <- tibble::as_tibble(cubble::face_temporal(data))
  } else {
    long <- tibble::as_tibble(data)
  }
  site <- vctrs::vec_match(long[key], spatial[key])
  if (anyNA(site)) abort_naboer("Cubble observations have unmatched spatial keys.")
  if (nested) {
    source <- tibble::tibble(
      .source_row = site, .source_subrow = long[[subrow_column]]
    )
    long[[subrow_column]] <- NULL
  } else {
    source <- tibble::tibble(
      .source_row = seq_len(nrow(long)),
      .source_subrow = NA_integer_, .spatial_row = site
    )
  }
  active <- attr(spatial_face, "sf_column", exact = TRUE)
  for (column in setdiff(names(spatial), key)) {
    values <- vctrs::vec_slice(spatial[[column]], site)
    target <- column
    if (column %in% names(long)) {
      # unfold() may already have copied a site field to every observation.
      if (identical(long[[column]], values)) next
      if (!inherits(values, "sfc")) {
        abort_naboer(paste0(
          "Spatial and temporal values differ for `", column,
          "`. Rename one of the columns before combining the data."
        ), "alignment")
      }
      used <- union(names(long), names(spatial))
      target <- tail(make.unique(c(used, column)), 1L)
      if (identical(active, column)) active <- target
    }
    long[[target]] <- values
  }
  if (!any(vapply(long, inherits, logical(1), "sfc"))) {
    need_package("sf")
    coords <- cubble::coords(data)
    if (length(coords) == 2L && all(coords %in% names(long))) {
      original_crs <- sf::st_crs(spatial_face)
      if (is.na(original_crs)) original_crs <- sf::st_crs(data)
      # Coordinate-only cubbles can store the CRS without an sf geometry.
      declared <- attr(spatial_face, "crs", exact = TRUE)
      if (is.na(original_crs) && !is.null(declared)) {
        original_crs <- sf::st_crs(declared)
      }
      active <- tail(make.unique(c(names(long), "geometry")), 1L)
      converted <- sf::st_as_sf(long,
        coords = coords, crs = original_crs,
        sf_column_name = active, remove = FALSE, na.fail = FALSE
      )
      long <- tibble::as_tibble(converted)
    }
  }
  if (is.null(active)) active <- attr(long, "sf_column", exact = TRUE)
  if (length(active) == 1L && active %in% names(long) && inherits(long[[active]], "sfc")) {
    attr(long, "sf_column") <- active
  }
  list(data = long, key = key, index = index, source = source)
}

# Joint spatial/time intersection without expanding a domain-wide time window
# for each focal row. Query each neighbouring station's sorted time index with
# a vector of focal bounds, retaining each result as a range.
spatiotemporal_membership <- function(ctx, spatial, window, within = "domain") {
  if (!inherits(window, "naboer_temporal_window")) {
    abort_naboer("`temporal` must be constructed with temporal_window().")
  }
  if (window$before$type == "count") {
    return(combined_index(
      list(spatial, temporal_membership(ctx, window, within)),
      "intersection"
    ))
  }
  x <- temporal_check_index(ctx)
  domains <- temporal_domain_ids(ctx, within)
  geometry <- spatial$observation_groups
  groups <- group_ids(
    tibble::tibble(domain = domains, geometry = geometry),
    c("domain", "geometry")
  )
  order <- order(groups, x, seq_len(ctx$n))
  positions <- split(seq_len(ctx$n), groups[order])
  first <- vapply(positions, function(z) order[z[[1L]]], integer(1))
  first_geometry <- geometry[first]
  first_domain <- domains[first]
  targets <- spatial_group_targets(first_geometry, first_domain, spatial$group_members)
  bounds <- temporal_window_bounds(x, window)
  # Use the same time scale at every site in a temporal domain.
  anchors <- tapply(bounds$time, domains, min)
  starts <- stops <- focal <- list()
  edge <- 0L
  for (group in seq_along(positions)) {
    focal_rows <- order[positions[[group]]]
    anchor <- anchors[[first_domain[[group]]]]
    for (target in targets[[group]]) {
      target_positions <- positions[[target]]
      target_values <- bounds$time[order[target_positions]]
      interval <- temporal_window_positions(bounds, focal_rows, target_values, anchor)
      lo <- interval$start
      hi <- interval$end
      keep <- hi >= lo
      if (!any(keep)) next
      edge <- edge + 1L
      focal[[edge]] <- focal_rows[keep]
      starts[[edge]] <- as.integer(target_positions[[1L]] + lo[keep] - 1L)
      stops[[edge]] <- as.integer(target_positions[[1L]] + hi[keep] - 1L)
    }
  }
  focal <- unlist(focal, use.names = FALSE)
  starts <- unlist(starts, use.names = FALSE)
  stops <- unlist(stops, use.names = FALSE)
  range_order <- order(focal, starts)
  starts <- starts[range_order]
  stops <- stops[range_order]
  counts <- tabulate(focal, nbins = ctx$n)
  ends <- cumsum(as.double(counts))
  accumulated <- c(0, cumsum(as.double(stops) - starts + 1))
  sizes <- diff(c(0, accumulated[ends + 1]))
  structure(
    list(
      start = starts, end = stops, ends = ends,
      sizes = sizes, order = order
    ),
    class = c("naboer_multiranges", "naboer_index")
  )
}

# A global pointy-top lattice. Each shared vertex is computed from identical
# integer lattice coordinates, avoiding gaps from separately added offsets.
spatial_hex_grid <- function(geometry, width, origin) {
  bb <- sf::st_bbox(geometry)
  side <- width / sqrt(3)
  ystep <- 1.5 * side
  first <- ceiling((bb[[2]] - origin[[2]] - side) / ystep)
  last <- floor((bb[[4]] - origin[[2]] + side) / ystep)
  spatial_check_grid_size(last - first + 1)
  row <- seq.int(first, last)
  parity <- row %% 2
  left <- ceiling((bb[[1]] - origin[[1]]) / width - 0.5 - parity / 2)
  right <- floor((bb[[3]] - origin[[1]]) / width + 0.5 - parity / 2)
  counts <- pmax(0, right - left + 1)
  spatial_check_grid_size(sum(counts))
  # Rows are ordered south to north, and columns west to east. This ordering is
  # independent of the extent and resolves shared-boundary ties reproducibly.
  lattice_y <- rep.int(3 * row, counts)
  lattice_x <- unlist(lapply(seq_along(row), function(i) {
    if (!counts[[i]]) {
      return(numeric())
    }
    2 * seq.int(left[[i]], right[[i]]) + parity[[i]]
  }), use.names = FALSE)
  dx <- c(1, 0, -1, -1, 0, 1, 1)
  dy <- c(1, 2, 1, -1, -2, -1, 1)
  cells <- lapply(seq_along(lattice_x), function(i) {
    sf::st_polygon(list(cbind(
      origin[[1]] + (lattice_x[[i]] + dx) * width / 2,
      origin[[2]] + (lattice_y[[i]] + dy) * side / 2
    )))
  })
  sf::st_sfc(cells, crs = sf::st_crs(geometry))
}

# By default allow for each polygon, its coordinates and work arrays.
spatial_check_grid_size <- function(n, bytes = 1024) {
  limit <- getOption("naboer.max_bytes", 1024^3)
  if (!is.numeric(limit) || length(limit) != 1L || is.na(limit) || limit < 0) {
    abort_naboer("`naboer.max_bytes` must be nonnegative or Inf.")
  }
  if (!is.finite(n) || n > .Machine$integer.max) {
    abort_naboer("The spatial grid exceeds R's index range; increase `size` or reduce the extent.", "overflow")
  }
  if (n * bytes > limit) {
    abort_naboer("The spatial grid exceeds `naboer.max_bytes`; increase `size`, reduce the extent, or explicitly raise the limit.", "memory")
  }
  invisible(n)
}
