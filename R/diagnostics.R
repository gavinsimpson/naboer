index_frequency <- function(x, n) {
  if (inherits(x, "naboer_ranges")) {
    active <- x$end >= x$start
    delta <- tabulate(x$start[active], n + 1L) - tabulate(x$end[active] + 1L, n + 1L)
    freq <- cumsum(delta)[seq_len(n)]
    if (!is.null(x$order)) freq <- freq[x$inverse]
    return(freq)
  }
  if (inherits(x, "naboer_shared")) {
    weights <- tabulate(x$lookup, index_nfold(x$members))
    out <- numeric(n)
    for (i in which(weights > 0L)) {
      rows <- index_get(x$members, i)
      out[rows] <- out[rows] + weights[[i]]
    }
    return(out)
  }
  out <- numeric(n)
  for (i in seq_len(index_nfold(x))) {
    rows <- index_get(x, i)
    out[rows] <- out[rows] + 1
  }
  out
}

#' Inspect folds as a tibble
#' @param x A `naboer_folds` object.
#' @param ... Unused; must be empty.
#' @param folds Optional integer fold selection, defaulting to all folds.
#' @param membership Include assessment and omission list-columns. Defaults to
#'   FALSE so large designs are not expanded accidentally.
#' @param .rows,.name_repair Reserved tibble arguments.
#' @return A tibble with fold identifiers and analysis/assessment/omission counts.
#'   `n_buffer` counts all omission-only observations, including unavailable
#'   future or old observations in forecasting designs, not just spatial or
#'   temporal dependence buffers. For forecasts, `origin` gives the actual
#'   training cut-off and `domain` identifies the group by order of first
#'   appearance in the data.
#' @exportS3Method tibble::as_tibble
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
#' tibble::as_tibble(f, folds = 3, membership = TRUE)
as_tibble.naboer_folds <- function(x, ..., folds = NULL, membership = FALSE,
                                   .rows = NULL, .name_repair = "check_unique") {
  rlang::check_dots_empty()
  selected <- fold_selection(x, folds)
  aa <- index_sizes(x$assessment, selected)
  oo <- index_sizes(x$omission, selected)
  out <- tibble::tibble(
    fold = x$labels[selected], n_assessment = aa,
    n_omission = oo, n_analysis = x$ctx$n - oo,
    n_buffer = oo - aa, omitted_fraction = oo / x$ctx$n
  )
  if (identical(x$spec$strategy, "forecast")) {
    out$origin <- x$spec$origins[selected]
    out$domain <- x$spec$domains[selected]
  }
  if (isTRUE(membership)) {
    out$assessment <- assessment_indices(x, selected)
    out$omission <- omission_indices(x, selected)
  }
  out
}

#' Summarise a cross-validation design
#' @param object A `naboer_folds` object.
#' @param ... Unused; must be empty.
#' @return A list with design counts, fold-size ranges and an observation-level
#'   assessment-frequency tibble. Summary never expands membership list-columns.
#'   `buffer_size` counts omission-only observations, including forecasting
#'   exclusions outside the assessment horizon or training window.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
#' summary(f)$omission_size
summary.naboer_folds <- function(object, ...) {
  rlang::check_dots_empty()
  aa <- index_sizes(object$assessment)
  oo <- index_sizes(object$omission)
  freq <- index_frequency(object$assessment, object$ctx$n)
  list(
    strategy = object$spec$strategy, observations = object$ctx$n,
    folds = length(aa), assessment_size = range(aa), omission_size = range(oo),
    omitted_fraction = range(oo / object$ctx$n), buffer_size = range(oo - aa),
    unassessed = sum(freq == 0L), repeated_assessment = sum(freq > 1L),
    assessment_frequency = tibble::tibble(observation = seq_len(object$ctx$n), frequency = freq)
  )
}

#' @export
print.naboer_folds <- function(x, ...) {
  cat("<naboer_folds: ", x$spec$strategy, ">\n", sep = "")
  cat(
    format(x$ctx$n, big.mark = ","), "observations;",
    format(index_nfold(x$assessment), big.mark = ","), "folds\n"
  )
  invisible(x)
}

#' Plot selected cross-validation folds
#'
#' By default, plots use observation row numbers. Supplying the original data
#' lets the plot use spatial geometries or the temporal index when available.
#' Only requested folds are expanded.
#' The `omitted` role denotes omission-only observations; these can be dependence
#' buffers, unavailable future observations, or other exclusions.
#' @param object A `naboer_folds` object.
#' @param folds Integer fold selection in panel order. Defaults to the first fold.
#' @param view Use `"auto"` for a map when geometry is available. Use
#'   `"time"` to show repeated visits at each location against the time index.
#'   Locations are numbered in order of first appearance.
#' @param ... Unused; must be empty.
#' @param data Optional observation data used to construct the folds, in their
#'   original row order.
#' @return A ggplot object.
#' @exportS3Method ggplot2::autoplot
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
#' ggplot2::autoplot(f, folds = c(1, 3), data = x)
autoplot.naboer_folds <- function(object, folds = 1L, ..., data = NULL, view = c("auto", "time")) {
  view <- match.arg(view)
  need_package("ggplot2")
  rlang::check_dots_empty()
  selected <- fold_selection(object, folds)
  if (!length(selected)) abort_naboer("Select at least one fold to plot.")
  index <- if (is.null(data)) character() else object$ctx$index
  observations <- if (is.null(data)) {
    tibble::tibble(.rows = object$ctx$n)
  } else {
    fold_data(object, data)
  }
  geom <- geometry_columns(observations)
  if (view == "time" && !length(index)) {
    abort_naboer("Supply data with a recorded time index for the time view.")
  }
  if (view == "time" && length(geom)) {
    observations$.naboer_site <- factor(vctrs::vec_group_id(as.list(observations[[geom[[1L]]]])))
  }
  panels <- unique(object$labels[selected])
  pieces <- lapply(selected, function(i) {
    data <- observations
    role <- rep("analysis", object$ctx$n)
    role[index_get(object$omission, i)] <- "omitted"
    role[index_get(object$assessment, i)] <- "assessment"
    data$.naboer_role <- factor(role, c("analysis", "omitted", "assessment"))
    data$.naboer_fold <- factor(object$labels[[i]], levels = panels)
    data$.naboer_observation <- seq_len(object$ctx$n)
    if (length(index)) data$.naboer_time <- data[[index]]
    data
  })
  data <- vctrs::vec_rbind(!!!pieces)
  xlab <- if (length(index)) index else "Observation"
  ylab <- NULL
  if (length(geom) && view == "auto") {
    need_package("sf")
    data <- sf::st_as_sf(data, sf_column_name = geom[[1L]])
    geographic <- sf::st_is_longlat(data)
    xlab <- if (isTRUE(geographic)) "Longitude" else "Easting"
    ylab <- if (isTRUE(geographic)) "Latitude" else "Northing"
    p <- ggplot2::ggplot(data) +
      ggplot2::geom_sf(ggplot2::aes(colour = .data$.naboer_role),
        data = function(d) d[order(d$.naboer_role), ]
      )
  } else if (length(geom)) {
    ylab <- "Location"
    p <- ggplot2::ggplot(data, ggplot2::aes(
      x = .data$.naboer_time, y = .data$.naboer_site, colour = .data$.naboer_role
    )) + ggplot2::geom_point(data = function(d) d[order(d$.naboer_role), ])
  } else {
    if (!length(index)) data$.naboer_time <- data$.naboer_observation
    p <- ggplot2::ggplot(data, ggplot2::aes(
      x = .data$.naboer_time,
      y = .data$.naboer_role, colour = .data$.naboer_role
    )) +
      ggplot2::geom_point()
  }
  p + ggplot2::facet_wrap(ggplot2::vars(.data$.naboer_fold)) +
    ggplot2::scale_colour_manual(values = c(analysis = "#737373", omitted = "#E69F00", assessment = "#0072B2"), drop = FALSE) +
    ggplot2::labs(colour = "Role", x = xlab, y = ylab) +
    ggplot2::theme_minimal()
}

#' Check whether neighbourhoods are reciprocal
#'
#' A pair is one-way if scoring row `i` leaves out row `j`, but scoring
#' row `j` keeps row `i` in the fit. This checks the actual omissions.
#' It does not change any folds. Checking all pairs can take time for
#' large neighbourhoods.
#' @param x A fold design assessing each observation once in a fold of its own.
#' @param examples Maximum number of one-way pairs to show.
#' @return A list with the count `one_way` and an `examples` tibble of
#'   observation row numbers, with columns `assessed` and `omitted`.
#' @seealso [as_nei()]
#' @examples
#' d <- data.frame(day = as.Date(c("2024-02-29", "2024-03-30", "2024-05-01")))
#' month <- time_span(1, "months", "calendar")
#' f <- neighbourhoods(d, index = day, temporal = temporal_window(month))
#' check_reciprocity(f)
#' @export
check_reciprocity <- function(x, examples = 5L) {
  validate_folds(x)
  examples <- check_count(examples, "examples", 0L)
  n <- x$ctx$n
  if (index_nfold(x$assessment) != n || any(index_sizes(x$assessment) != 1L)) {
    abort_naboer("Assess each observation once in a fold of its own.")
  }
  focal <- vapply(seq_len(n), function(i) index_get(x$assessment, i), integer(1))
  if (anyDuplicated(focal)) abort_naboer("Assess each observation once in a fold of its own.")
  fold <- order(focal)
  total <- 0
  assessed <- omitted <- integer()
  for (i in seq_len(n)) {
    neighbours <- index_get(x$omission, fold[[i]])
    neighbours <- neighbours[neighbours != i]
    reverse <- vapply(fold[neighbours], function(j) {
      index_contains(x$omission, j, i)
    }, logical(1))
    missing <- neighbours[!reverse]
    total <- total + length(missing)
    if (length(assessed) < examples && length(missing)) {
      take <- head(missing, examples - length(assessed))
      assessed <- c(assessed, rep.int(i, length(take)))
      omitted <- c(omitted, take)
    }
  }
  list(one_way = total, examples = tibble::tibble(assessed = assessed, omitted = omitted))
}
