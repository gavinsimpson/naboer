#' Construct custom cross-validation folds
#'
#' Assessment observations are scored; omission observations are excluded from
#' fitting. Every assessment set must be a subset of its omission set. Indices
#' refer to [fold_data()] order and must be unique within a set.
#' @param data A data frame, tibble, sf object, tsibble or cubble.
#' @param assessment,omission Lists of observation indices, one vector per fold.
#'   Omission defaults to assessment.
#' @param .by Tidy selection of independent domain columns. These constrain
#'   generated dependence queries and qualify group/block identities. Custom
#'   indices and existing omissions are retained as supplied; V-fold allocation
#'   can combine whole blocks from several domains in one fold.
#' @param id Select a unique identifier to check the order of observations
#'   when you reuse the folds. See [fold_data()].
#' @return A compact `naboer_folds` object.
#' @export
#' @examples
#' x <- tibble::tibble(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' folds <- custom_folds(x, list(2L, 5L), list(1:3, 4:6))
#' as_nei(folds)
custom_folds <- function(data, assessment, omission = assessment, .by = NULL, id = NULL) {
  ctx <- prepare_data(data, by = rlang::enquo(.by), id = rlang::enquo(id))
  check_sets <- function(sets) {
    if (!is.list(sets)) abort_naboer("Supply membership as a list of numeric index vectors.", "indices")
    lapply(sets, function(z) {
      if (!is.numeric(z) || anyNA(z) || any(!is.finite(z)) ||
        any(z != floor(z)) || any(z < 1 | z > ctx$n) || anyDuplicated(z)) {
        abort_naboer("Indices must be unique whole numbers in the observation range.", "indices")
      }
      sort(as.integer(z))
    })
  }
  new_folds(ctx, check_sets(assessment), check_sets(omission), list(strategy = "custom"))
}

new_folds <- function(ctx, assessment, omission, spec = list()) {
  assessment <- list_index(assessment)
  x <- structure(
    list(
      ctx = ctx[c("n", "key", "index", "by", "id")], assessment = assessment,
      id_hash = if (length(ctx$id)) ordered_id_hash(ctx$data[[ctx$id]]),
      omission = list_index(omission), spec = spec,
      labels = as.character(seq_len(index_nfold(assessment)))
    ),
    class = "naboer_folds"
  )
  sizes <- checked_fold_sizes(x)
  if (inherits(x$omission, "naboer_combined")) x$omission$sizes <- sizes$omission
  x
}

#' Validate fold membership
#' @param x A `naboer_folds` object.
#' @return `x`, invisibly, or a structured error.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' validate_folds(loo_folds(x))
validate_folds <- function(x) {
  checked_fold_sizes(x)
  invisible(x)
}

checked_fold_sizes <- function(x, packing = FALSE) {
  if (!inherits(x, "naboer_folds") || !is.list(x$ctx) ||
    !inherits(x$assessment, "naboer_index") || !inherits(x$omission, "naboer_index")) {
    abort_naboer("Expected a `naboer_folds` object.", "structure")
  }
  if (!is.numeric(x$ctx$n) || length(x$ctx$n) != 1L || is.na(x$ctx$n) ||
    !is.finite(x$ctx$n) || x$ctx$n < 2 || x$ctx$n != floor(x$ctx$n)) {
    abort_naboer("The fold object must contain a valid observation count.", "structure")
  }
  validate_index(x$assessment, x$ctx$n)
  validate_index(x$omission, x$ctx$n)
  m <- index_nfold(x$assessment)
  if (!m || m != index_nfold(x$omission) || length(x$labels) != m) abort_naboer("Fold counts do not match.", "structure")
  assessment_sizes <- index_sizes(x$assessment)
  combined <- inherits(x$omission, "naboer_combined")
  # For new combined designs count membership during the validation pass.
  count <- combined && is.null(x$omission$sizes)
  omission_sizes <- if (count) numeric(m) else index_sizes(x$omission)
  if (anyNA(c(assessment_sizes, omission_sizes)) ||
    any(!is.finite(c(assessment_sizes, omission_sizes))) ||
    any(c(assessment_sizes, omission_sizes) < 0)) {
    abort_naboer("Membership sizes must be finite and nonnegative.", "indices")
  }
  if (any(assessment_sizes < 1)) abort_naboer("Assessment sets must be nonempty.", "indices")
  # Compact stores have vectorised validation; general sets are checked fold
  # by fold. No expanded list is retained during validation.
  a <- x$assessment
  o <- x$omission
  # When packing a cached focal design, check each size and focal row
  # as we write it. Plain validation still checks all the sets here.
  defer <- packing && combined && !count && identical(a, point_index(x$ctx$n))
  if (!defer && !validate_compact_membership(x)) {
    for (i in seq_len(m)) {
      aa <- index_get(a, i)
      oo <- index_get(o, i)
      if (count) omission_sizes[i] <- length(oo)
      if (length(oo) != omission_sizes[i]) abort_naboer("Inconsistent omission sizes.", "indices")
      if (anyNA(c(aa, oo)) || any(c(aa, oo) < 1L | c(aa, oo) > x$ctx$n) ||
        anyDuplicated(aa) || anyDuplicated(oo)) {
        abort_naboer("Invalid or duplicated membership indices.", "indices")
      }
      if (!all(aa %in% oo)) abort_naboer("Assessment must be included in omission.", "indices")
    }
  }
  if (any(omission_sizes >= x$ctx$n)) abort_naboer("Every fold must leave a nonempty analysis set.", "indices")
  list(assessment = assessment_sizes, omission = omission_sizes, check_focal = defer)
}

#' Leave-one-observation-out folds
#' @inheritParams custom_folds
#' @return A compact `naboer_folds` object.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' assessment_indices(loo_folds(x), 3)
loo_folds <- function(data, .by = NULL, id = NULL) {
  ctx <- prepare_data(data, by = rlang::enquo(.by), id = rlang::enquo(id))
  new_folds(ctx, point_index(ctx$n), point_index(ctx$n), list(strategy = "leave-one-out"))
}

#' Random V-fold cross-validation
#' @inheritParams custom_folds
#' @param v Number of folds, at least two.
#' @param group Optional tidy selection of columns kept together during allocation.
#' @inheritParams group_folds
#' @param seed Optional local random seed; does not change the caller's RNG state.
#' @details `.by` qualifies group identities; it does not create a separate
#'   V-fold schedule within each domain. Every observation is assessed once
#'   across the requested `v` folds.
#' @return A compact `naboer_folds` object.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' assessment_indices(vfold_folds(x, v = 3, seed = 12))
vfold_folds <- function(data, v = 10L, group = NULL, balance = TRUE, seed = NULL,
                        .by = NULL, id = NULL) {
  if (is.null(v)) abort_naboer("`v` must be a whole number >= 2.")
  ctx <- prepare_data(data, by = rlang::enquo(.by), id = rlang::enquo(id))
  cols <- select_cols(ctx$data, rlang::enquo(group), "group")
  if (length(cols) && anyNA(ctx$data[cols])) abort_naboer("Group columns contain missing values.", "missing")
  block <- if (length(cols)) group_ids(ctx$data, cols) else seq_len(ctx$n)
  group_folds_from_blocks(
    ctx, block, v, balance, seed,
    list(strategy = "vfold", group = cols)
  )
}

group_folds_from_blocks <- function(ctx, block, v = NULL, balance = TRUE, seed = NULL,
                                   spec = list()) {
  if (!is.logical(balance) || length(balance) != 1L || is.na(balance)) {
    abort_naboer("`balance` must be TRUE or FALSE.")
  }
  if (length(block) != ctx$n || anyNA(block)) abort_naboer("Blocks must identify every observation.", "indices")
  labels <- group_ids(tibble::tibble(domain = ctx$domains, block = block), c("domain", "block"))
  assignment <- labels
  if (!is.null(v)) {
    v <- check_count(v, "v", 2L)
    sizes <- tabulate(labels)
    if (v > length(sizes)) abort_naboer("`v` exceeds the number of blocks or groups.")
    ord <- with_seed(seed, sample.int(length(sizes)))
    out <- integer(length(sizes))
    if (!balance || all(sizes == sizes[[1L]])) {
      # Equal weights visit the least-loaded folds in cyclic order.
      out[ord] <- rep_len(seq_len(v), length(ord))
    } else {
      load <- numeric(v)
      for (j in ord[order(-sizes[ord], method = "radix")]) {
        k <- which.min(load)
        out[[j]] <- k
        load[[k]] <- load[[k]] + sizes[[j]]
      }
    }
    assignment <- out[labels]
  }
  sets <- unname(split(seq_len(ctx$n), assignment))
  spec$blocks <- labels
  spec$v <- v
  spec$balance <- balance
  if (!is.null(seed) || is.null(spec$seed)) spec$seed <- seed
  new_folds(ctx, sets, sets, spec)
}

#' Prepare observations in the order used by a fold object
#' @param x A `naboer_folds` object.
#' @param data The observation data used to construct the folds, in their
#'   original row order.
#' @details Supply the original data. The observation count is checked after
#'   preparation. If you specified `id`, the folds store a fingerprint of the
#'   ordered IDs. Their values, type and order must match when you reuse
#'   the data. Other columns are not compared. Without `id`, check the order
#'   yourself. For cubbles, preparation unfolds
#'   the observations and attaches their spatial data. If a measurement
#'   has the same name as the site geometry, the measurement keeps its name
#'   and the geometry gets a unique name. Use `attr(result, "sf_column")` to
#'   find the active geometry column. If other columns share a name but have
#'   different values, rename one of them before constructing folds.
#' @return A tibble in the exact order used by exported indices. For cubbles,
#'   `attr(result, "naboer_source")` maps observations to source rows.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
#' fold_data(f, x)[assessment_indices(f, 3)[[1]], ]
fold_data <- function(x, data) {
  ctx <- prepare_fold_context(x, data)
  out <- ctx$data
  if (!is.null(ctx$source)) attr(out, "naboer_source") <- ctx$source
  out
}

prepare_fold_context <- function(x, data, key = rlang::quo(NULL), index = rlang::quo(NULL)) {
  if (!inherits(x, "naboer_folds")) abort_naboer("Expected a `naboer_folds` object.", "structure")
  if (missing(data)) {
    abort_naboer("Supply the original observations in `data`.", "data")
  }
  ctx <- prepare_data(data, key = key, index = index, stored = x$ctx)
  check_fold_row_count(x, ctx$data)
  ctx
}

ordered_id_hash <- function(ids) rlang::hash(unname(ids))

check_fold_row_count <- function(x, data) {
  if (!is.data.frame(data) || nrow(data) != x$ctx$n) {
    abort_naboer("Data rows do not match fold observations.", "alignment")
  }
  id <- x$ctx$id
  if (!is.null(x$id_hash) && length(id) && id %in% names(data) &&
      !identical(x$id_hash, ordered_id_hash(data[[id]]))) {
    abort_naboer("Observation IDs or their order differ from the original folds.", "alignment")
  }
}

fold_selection <- function(x, folds) {
  if (is.null(folds)) {
    return(seq_len(index_nfold(x$assessment)))
  }
  if (!is.numeric(folds) || anyNA(folds) || any(folds != floor(folds)) ||
    any(folds < 1 | folds > index_nfold(x$assessment))) {
    abort_naboer("Invalid fold selection.", "indices")
  }
  as.integer(folds)
}

#' Retrieve observation indices for folds
#' @param x A `naboer_folds` object.
#' @param folds Optional integer vector selecting folds. Defaults to all folds.
#' @return A list of integer vectors. Expanding all large folds can use substantial memory.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
#' assessment_indices(f, 3)
#' omission_indices(f, 3)
#' analysis_indices(f, 3)
assessment_indices <- function(x, folds = NULL) {
  lapply(fold_selection(x, folds), function(i) sort(index_get(x$assessment, i)))
}

#' @rdname assessment_indices
#' @export
omission_indices <- function(x, folds = NULL) {
  lapply(fold_selection(x, folds), function(i) sort(index_get(x$omission, i)))
}

#' @rdname assessment_indices
#' @export
analysis_indices <- function(x, folds = NULL) {
  selected <- fold_selection(x, folds)
  o <- x$omission
  if (inherits(o, "naboer_temporal_complement")) {
    return(lapply(selected, function(i) {
      training <- seq.int(o$start[[i]], o$end[[i]])
      before <- seq_len(o$domain_start[[i]] - 1L)
      after <- o$domain_end[[i]] + seq_len(x$ctx$n - o$domain_end[[i]])
      sort.int(o$order[c(before, training, after)])
    }))
  }
  lapply(selected, function(i) setdiff(seq_len(x$ctx$n), index_get(o, i)))
}
