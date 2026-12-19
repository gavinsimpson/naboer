test_that("diagnostics count assessment coverage and buffer exclusions", {
  x <- tibble::tibble(time = 1:7)
  f <- custom_folds(x, list(c(2L, 3L), 3L), list(1:4, 2:4))
  s <- summary(f)
  expect_equal(s$unassessed, 5L)
  expect_equal(s$repeated_assessment, 1L)
  expect_equal(s$assessment_frequency$frequency, c(0, 1, 2, 0, 0, 0, 0))
  view <- tibble::as_tibble(f, membership = TRUE, folds = 2L)
  expect_equal(view$n_buffer, 2)
  expect_equal(view$assessment, list(3L))
  expect_false("assessment" %in% names(tibble::as_tibble(f)))
  expect_output(print(f), "7 observations; 2 folds")
  g <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
  expect_equal(summary(g)$assessment_frequency$frequency, rep(1, 7))
  expect_error(tibble::as_tibble(g, unused = 1), "must be empty")
})

test_that("buffers use assessment centres and preserve existing exclusions", {
  x <- tibble::tibble(time = 1:10)
  f <- custom_folds(x, list(3L), list(c(3L, 8L)))
  b <- buffer_folds(f, x, index = time, temporal = temporal_window(time_span(1)))
  expect_equal(omission_indices(b), list(c(2:4, 8L)))
  expect_equal(assessment_indices(b), list(3L))
  expect_error(buffer_folds(f, x), "at least one")
})

test_that("plotting returns valid temporal and spatial plots", {
  skip_if_not_installed("ggplot2")
  f <- loo_folds(tibble::tibble(time = 1:5))
  expect_s3_class(ggplot2::autoplot(f, folds = c(1, 2)), "ggplot")
  expect_error(ggplot2::autoplot(f, folds = integer()), "at least one")
  data <- tibble::tibble(time = seq(10L, 60L, by = 10L))
  g <- temporal_folds(data, time_span(2), index = time)
  expect_equal(ggplot2::layer_data(ggplot2::autoplot(g))$x, 1:6)
  expect_equal(ggplot2::layer_data(ggplot2::autoplot(g, data = data))$x, data$time)
  skip_if_not_installed("sf")
  spatial <- sf::st_as_sf(data.frame(x = 1:4, y = 0), coords = c("x", "y"), crs = 32632)
  p <- ggplot2::autoplot(loo_folds(spatial), data = spatial)
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("spatial plots use the active geometry column", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("sf")
  spatial <- sf::st_as_sf(
    data.frame(id = 1:3, x = 1:3, y = 0), coords = c("x", "y"), crs = 3857
  )
  spatial$alternate <- sf::st_geometry(spatial) + c(100, 0)
  spatial <- spatial[c("id", "alternate", "geometry")]
  plot <- ggplot2::autoplot(loo_folds(spatial), data = spatial)
  expect_identical(attr(plot$data, "sf_column", exact = TRUE), "geometry")
  expect_identical(sf::st_geometry(plot$data), sf::st_geometry(spatial))
})

test_that("single-window and combined neighbourhood contracts are explicit", {
  x <- tibble::tibble(time = c(3, 1, 5, 2, 4))
  expect_error(neighbourhoods(x), "at least one")
  expect_error(neighbourhoods(x,
    temporal = temporal_window(time_span(1)),
    spatial = list()
  ), "combine")
  f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
  expect_equal(omission_indices(f), lapply(x$time, function(t) which(abs(x$time - t) <= 1)))
  expect_equal(as_nei(f)$md, 1:5)
})

test_that("spatial-only public designs validate and export shared station ranges", {
  skip_if_not_installed("sf")
  skip_if_not_installed("units")
  x <- sf::st_as_sf(tibble::tibble(
    station = rep(1:4, each = 3), time = rep(1:3, 4),
    x = rep(c(0, 100, 200, 1000), each = 3), y = 0
  ), coords = c("x", "y"), crs = 32632)
  folds <- neighbourhoods(x, spatial = spatial_window(units::set_units(100, "m")))
  expected <- lapply(rep(c(0, 100, 200, 1000), each = 3), function(value) {
    which(abs(rep(c(0, 100, 200, 1000), each = 3) - value) <= 100)
  })
  expect_equal(omission_indices(folds), expected)
  expect_invisible(validate_folds(folds))
  packed <- as_nei(folds)
  expect_equal(packed$a, as.integer(unlist(expected, use.names = FALSE)))
  expect_equal(summary(folds)$assessment_frequency$frequency, rep(1, 12))
  broken <- folds
  broken$omission$lookup[1:3] <- broken$omission$lookup[10]
  expect_error(validate_folds(broken), "included", class = "naboer_error_indices")
})

test_that("forecast summaries respect unsorted multiple assessment ranges", {
  x <- tibble::tibble(time = c(9, 1, 7, 2, 8, 3, 6, 4, 5, 10))
  f <- forecast_folds(x, index = time, initial = time_span(3), horizon = time_span(2))
  expected <- tabulate(unlist(assessment_indices(f), use.names = FALSE), nrow(x))
  expect_equal(summary(f)$assessment_frequency$frequency, expected)
  skip_if_not_installed("ggplot2")
  plot <- ggplot2::autoplot(f, folds = 1L)
  roles <- as.character(plot$data$.naboer_role)
  expect_equal(which(roles == "analysis"), analysis_indices(f, 1L)[[1L]])
  expect_equal(which(roles == "assessment"), assessment_indices(f, 1L)[[1L]])
  expect_equal(which(roles == "omitted"), setdiff(
    omission_indices(f, 1L)[[1L]],
    assessment_indices(f, 1L)[[1L]]
  ))
})

test_that("maps draw assessments last and time panels preserve the fold order", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("sf")
  d <- sf::st_as_sf(data.frame(x = rep(1:2, each = 5), y = 0, time = rep(1:5, 2)),
    coords = c("x", "y"), crs = 3857)
  f <- neighbourhoods(d, index = time, spatial = spatial_window(units::set_units(0, "m")),
    temporal = temporal_window(time_span(1)), combine = "intersection")
  p <- ggplot2::autoplot(f, folds = c(3, 10, 1), data = d)
  expect_identical(levels(p$data$.naboer_fold), c("3", "10", "1"))
  expect_identical(p$labels$x, "Easting")
  layer <- ggplot2::layer_data(p)
  for (panel in split(layer$colour, layer$PANEL)) {
    expect_identical(tail(panel, 1), "#0072B2")
  }
  q <- ggplot2::autoplot(f, data = d, view = "time")
  expect_equal(length(unique(ggplot2::layer_data(q)$y)), 2L)
  expect_identical(q$labels$x, "time")
})

test_that("reciprocity checks count actual pairs regardless of fold order", {
  x <- data.frame(day = as.Date(c("2024-02-29", "2024-03-30", "2024-05-01")))
  f <- neighbourhoods(x, index = day, temporal = temporal_window(time_span(1, "months", "calendar")))
  expect_equal(check_reciprocity(f)$examples, tibble::tibble(assessed = 2L, omitted = 1L))
  perm <- custom_folds(x, as.list(3:1), list(3L, 1:2, 1L))
  expect_identical(check_reciprocity(f), check_reciprocity(perm))
  expect_equal(check_reciprocity(perm, 0)$one_way, 1)
  expect_equal(nrow(check_reciprocity(perm, 0)$examples), 0)
  expect_equal(check_reciprocity(loo_folds(x))$one_way, 0)
  expect_error(check_reciprocity(custom_folds(x, list(1L, 1L, 3L))), "once")
  expect_error(check_reciprocity(custom_folds(x, list(1:2, 3L))), "once")
})

test_that("forecast labels follow actual cut-offs in each domain", {
  x <- data.frame(day = as.Date("2024-01-01") + rep(0:5, 2), site = rep(c("z", "a"), each = 6))
  f <- forecast_folds(x, index = day, origins = x$day[c(4, 1)],
    horizon = time_span(1, "days"), .by = site)
  labels <- tibble::as_tibble(f, folds = c(4, 1, 3))
  expect_identical(labels$origin, x$day[c(4, 1, 1)])
  expect_equal(labels$domain, c(2, 1, 2))
  expect_false("origin" %in% names(tibble::as_tibble(loo_folds(x))))
})

test_that("combining panels preserves time classes and active spatial metadata", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("sf")
  d <- data.frame(day = as.Date("2024-01-01") + 0:4, x = 1:5, y = 0)
  d <- sf::st_as_sf(d, coords = c("x", "y"), crs = 3857, sf_column_name = "station")
  f <- temporal_folds(d, time_span(1, "days"), index = day)
  p <- ggplot2::autoplot(f, folds = c(2, 1), data = d)
  expect_identical(attr(p$data, "sf_column"), "station")
  expect_identical(p$data$.naboer_time, rep(d$day, 2))
  expect_equal(sf::st_crs(p$data), sf::st_crs(d))
})
