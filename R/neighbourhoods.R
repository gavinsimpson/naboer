#' Construct focal-observation neighbourhoods
#'
#' Each observation is assessed once, omitting its dependence neighbourhood.
#' Multiple windows require explicit union or intersection. Series keys identify
#' observations; `.by` prevents dependence across independent domains.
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
neighbourhoods <- function(data, spatial = NULL, temporal = NULL, phylogenetic = NULL,
                           combine = NULL, key = NULL, index = NULL, .by = NULL,
                           within = NULL, id = NULL) {
  ctx <- prepare_data(data, rlang::enquo(key), rlang::enquo(index), rlang::enquo(.by), rlang::enquo(id))
  count <- sum(!vapply(list(spatial, temporal, phylogenetic), is.null, logical(1)))
  if (!count) abort_naboer("Supply at least one neighbourhood window; use loo_folds() for leave-one-out.")
  if (count > 1L && is.null(combine)) abort_naboer("Choose `combine = \"intersection\"` or `\"union\"` for multiple windows.")
  if (!is.null(combine)) combine <- match.arg(combine, c("intersection", "union"))
  parts <- list()
  if (!is.null(spatial)) parts$spatial <- spatial_membership(ctx, spatial)
  if (!is.null(temporal)) {
    if (is.null(within) && !is.null(spatial)) within <- "domain"
    parts$temporal <- temporal_membership(ctx, temporal, within)
  }
  if (!is.null(phylogenetic)) parts$phylogenetic <- phylogenetic_membership(ctx, phylogenetic)
  omit <- if (length(parts) == 1L) {
    parts[[1L]]
  } else if (
    identical(names(parts), c("spatial", "temporal")) && identical(combine, "intersection") &&
      temporal$before$type != "count"
  ) {
    spatiotemporal_membership(ctx, parts$spatial, temporal, within)
  } else {
    combined_index(parts, combine)
  }
  new_folds(
    ctx, point_index(ctx$n), omit,
    c(list(strategy = "neighbourhood"), window_spec(
      ctx, spatial, temporal, phylogenetic, combine, within, parts
    ))
  )
}

window_spec <- function(ctx, spatial, temporal, phylogenetic, combine, within, parts) {
  if (!is.null(temporal) && is.null(within)) within <- "domain"
  list(
    spatial = spatial, temporal = temporal, combine = combine, within = within,
    key = ctx$key, index = ctx$index, by = ctx$by,
    spatial_engine = attr(parts$spatial, "spatial_engine"),
    phylogenetic = if (!is.null(phylogenetic)) {
      list(taxon = attr(parts$phylogenetic, "taxon"), radius = phylogenetic$radius)
    }
  )
}

#' @rdname neighbourhoods
#' @export
neighborhoods <- neighbourhoods

#' Add dependence buffers around fold assessment observations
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
buffer_folds <- function(x, data, spatial = NULL, temporal = NULL, phylogenetic = NULL,
                         combine = NULL, key = NULL, index = NULL, within = NULL) {
  validate_folds(x)
  ctx <- prepare_fold_context(x, data, key = rlang::enquo(key), index = rlang::enquo(index))
  count <- sum(!vapply(list(spatial, temporal, phylogenetic), is.null, logical(1)))
  if (!count) abort_naboer("Supply at least one buffer window.")
  if (count > 1L && is.null(combine)) abort_naboer("Specify how multiple buffer windows combine.")
  if (!is.null(combine)) combine <- match.arg(combine, c("intersection", "union"))
  parts <- list()
  if (!is.null(spatial)) parts$spatial <- spatial_membership(ctx, spatial)
  if (!is.null(temporal)) {
    if (is.null(within) && !is.null(spatial)) within <- "domain"
    parts$temporal <- temporal_membership(ctx, temporal, within)
  }
  if (!is.null(phylogenetic)) parts$phylogenetic <- phylogenetic_membership(ctx, phylogenetic)
  neighbourhood <- if (length(parts) == 1L) parts[[1L]] else combined_index(parts, combine)
  sets <- lapply(seq_len(index_nfold(x$assessment)), function(i) {
    centres <- index_get(x$assessment, i)
    additions <- buffer_members(neighbourhood, centres)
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
  spec$buffer <- window_spec(ctx, spatial, temporal, phylogenetic, combine, within, parts)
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
