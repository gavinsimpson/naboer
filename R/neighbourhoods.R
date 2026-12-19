#' Leave out one observation and its neighbours
#'
#' Score one observation at a time. Leave it and its neighbours out of the
#' fit. Use `key` to identify a series. Use `.by` to restrict the search to
#' rows in the same group. With several windows, use `"intersection"` for
#' neighbours inside every window or `"union"` for those inside any window.
#' `neighborhoods()` is the US English spelling of this function.
#' @param data A data frame, tibble, sf object, tsibble or cubble.
#' @param spatial A [spatial_window()] specification.
#' @param temporal A [temporal_window()] specification.
#' @param phylogenetic A [phylogenetic_window()] specification.
#' @param combine Either `"intersection"` or `"union"`; required for multiple windows.
#' @param key,index,.by,id Tidy selections of series keys, temporal index,
#'   independent domains and observation identifiers.
#' @param within For temporal searches, `"key"` or `"domain"`. Required when
#'   purely temporal data contain multiple series. Defaults to `"domain"` for
#'   spatiotemporal searches.
#' @return A compact `naboer_folds` object.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
#' assessment_indices(f, 3)
#' omission_indices(f, 3)
neighbourhoods <- function(data, spatial = NULL, temporal = NULL, phylogenetic = NULL,
                           combine = NULL, key = NULL, index = NULL, .by = NULL,
                           within = NULL, id = NULL) {
  ctx <- prepare_data(data, rlang::enquo(key), rlang::enquo(index), rlang::enquo(.by), rlang::enquo(id))
  query <- window_query(ctx, spatial, temporal, phylogenetic, combine, within)
  new_folds(ctx, point_index(ctx$n), query$index,
    c(list(strategy = "neighbourhood"), query$spec))
}

window_query <- function(ctx, spatial, temporal, phylogenetic, combine, within) {
  count <- sum(!vapply(list(spatial, temporal, phylogenetic), is.null, logical(1)))
  if (!count) abort_naboer("Supply at least one window.")
  if (count > 1L && is.null(combine)) {
    abort_naboer("Choose `combine` for multiple buffer or neighbourhood windows.")
  }
  if (!is.null(combine)) combine <- match.arg(combine, c("intersection", "union"))
  parts <- list()
  if (!is.null(spatial)) parts$spatial <- spatial_membership(ctx, spatial)
  if (!is.null(spatial) && !is.null(temporal) && is.null(within)) within <- "domain"
  if (!is.null(phylogenetic)) parts$phylogenetic <- phylogenetic_membership(ctx, phylogenetic)
  if (!is.null(spatial) && !is.null(temporal) && is.null(phylogenetic) &&
      identical(combine, "intersection")) {
    index <- spatiotemporal_membership(ctx, parts$spatial, temporal, within)
  } else {
    if (!is.null(temporal)) parts$temporal <- temporal_membership(ctx, temporal, within)
    index <- if (count == 1L) parts[[1L]] else combined_index(parts, combine)
  }
  if (!is.null(temporal) && is.null(within)) within <- "domain"
  spec <- list(
    spatial = spatial, temporal = temporal, combine = combine, within = within,
    key = ctx$key, index = ctx$index, by = ctx$by,
    spatial_engine = attr(parts$spatial, "spatial_engine"),
    phylogenetic = if (!is.null(phylogenetic)) {
      list(taxon = attr(parts$phylogenetic, "taxon"), radius = phylogenetic$radius)
    }
  )
  list(index = index, spec = spec)
}

#' @rdname neighbourhoods
#' @export
neighborhoods <- neighbourhoods

#' Leave neighbours of the assessed rows out of training
#'
#' Existing omissions are retained. Only assessment observations define buffer
#' centres; buffers do not recursively expand from other omitted observations.
#' @param x A `naboer_folds` object.
#' @inheritParams neighbourhoods
#' @param data The observation data used to construct the folds, in their
#'   original row order.
#' @param key,index Optional tidy selections overriding the stored series key
#'   and temporal index for buffer construction.
#' @return A `naboer_folds` object with expanded omission membership.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' f <- buffer_folds(loo_folds(x), x, index = time,
#'   temporal = temporal_window(time_span(1)))
#' assessment_indices(f, 3)
#' omission_indices(f, 3)
buffer_folds <- function(x, data, spatial = NULL, temporal = NULL, phylogenetic = NULL,
                         combine = NULL, key = NULL, index = NULL, within = NULL) {
  validate_folds(x)
  ctx <- prepare_fold_context(x, data, key = rlang::enquo(key), index = rlang::enquo(index))
  query <- window_query(ctx, spatial, temporal, phylogenetic, combine, within)
  sets <- lapply(seq_len(index_nfold(x$assessment)), function(i) {
    centres <- index_get(x$assessment, i)
    additions <- buffer_members(query$index, centres)
    sort(unique(c(index_get(x$omission, i), additions)))
  })
  spec <- x$spec
  # Older objects may contain caller-owned regions or a taxon quosure.
  spec[c("regions", "clades")] <- NULL
  if (inherits(spec$phylogenetic, "naboer_phylogenetic_window")) spec$phylogenetic <- NULL
  if (!is.null(x$ctx$data) && !is.null(spec$blocks)) {
    spec$blocks <- as.integer(vctrs::vec_group_id(spec$blocks))
  }
  history <- spec[["buffers"]]
  if (is.null(history) && !is.null(spec[["buffer"]])) history <- list(spec[["buffer"]])
  spec$buffer <- query$spec
  spec$buffers <- c(history, list(spec$buffer))
  out <- new_folds(ctx, x$assessment, sets, spec)
  out$labels <- x$labels
  out
}

buffer_members <- function(index, centres) {
  if (inherits(index, "naboer_shared")) {
    centres <- unique(index$lookup[centres])
    index <- index$members
  }
  if (length(centres) == 1L) return(index_get(index, centres[[1L]]))
  if (inherits(index, "naboer_ranges")) {
    # Merge intervals in time order before expanding back to observation rows.
    start <- index$start[centres]
    end <- index$end[centres]
    sorted <- order(start)
    start <- start[sorted]
    end <- cummax(end[sorted])
    separate <- start[-1L] > head(end, -1L)
    positions <- unlist(Map(seq.int, start[c(TRUE, separate)], end[c(separate, TRUE)]),
      use.names = FALSE)
    if (!is.null(index$order)) positions <- index$order[positions]
    return(positions)
  }
  unlist(lapply(centres, function(i) index_get(index, i)), use.names = FALSE)
}
