#' Export mgcv neighbourhood structures
#'
#' Use the result as the `nei` argument in `mgcv::gam()` or `mgcv::bam()`.
#' If you score a row in three folds, it contributes to the score three
#' times. Export needs at least two folds. To refit a single fold, use
#' [analysis_indices()] and [assessment_indices()] or [as_rset()].
#'
#' When each observation is assessed once in a fold of its own, export
#' puts the folds in observation order and updates any sample indices.
#' On some mgcv versions the order can affect standard errors or the
#' smoothness chosen by QNCV in a location-scale model. Export preserves
#' the order of grouped, partial and repeated assessments.
#'
#' If you select every fold, export omits `sample`. This avoids asking
#' `bam()` to reshuffle the folds when it already has the full set.
#'
#' With mgcv 1.9-4, supply at least two explicit fold numbers to sample
#' when a fold leaves out several rows. From 1.9-5 you can also give the
#' number of folds to sample. In both cases `bam()` needs the full list of
#' neighbours, even though it scores only the folds in the sample.
#'
#' The adjustment for dependence assumes each observation has a fold of
#' its own, neighbours are reciprocal and residual correlation beyond the
#' neighbourhood is negligible. Use [check_reciprocity()] to check pairs.
#' One-way neighbours can still be useful for choosing smoothness.
#'
#' In `gam()`, `jackknife = FALSE` selects standard Bayesian covariance,
#' which does not account for residual dependence. With mgcv 1.9-5 the
#' default adjustment can count an offset twice. The jackknife setting
#' has no effect on `bam()`. Even with reciprocal neighbours, check that
#' prediction standard errors from discrete `bam()` are finite and the
#' covariance matrix has no substantially negative eigenvalues.
#' With mgcv 1.9-5 sampling just one fold can also give a warning about
#' the maximum of an empty vector.
#' @param x A `naboer_folds` object.
#' @param sample For `bam()`, give a positive count or a vector of input
#'   fold numbers. A single number always means a count.
#' @param jackknife Covariance setting for `gam()`. Leave it at `NULL` to use
#'   mgcv's default. To request raw jackknife covariance with `TRUE`, each
#'   observation must be assessed once, in a fold that scores it alone.
#' @param max_bytes Maximum estimated packed output size in bytes. Defaults to
#'   option `naboer.max_bytes`, or 1 GiB. Use `Inf` to disable the memory guard.
#' @param data Optional modelling data. If the folds specify `id` and that
#'   column is present, check the ordered IDs. Otherwise check only the
#'   number of rows. Supply the data in the order used to build the folds.
#'   For cubbles, use the
#'   unfolded observations returned by [fold_data()].
#' @param target The default (`NULL`) and `"bam"` both limit the number of
#'   folds scored after sampling to the number of observations. Set
#'   `target = "gam"` to score more folds with `gam()`. Omit `sample` in
#'   that case. The returned list does not record the target.
#' @return A plain list with `a`, `ma`, `d`, `md`, and optional settings.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
#' assessment_indices(f, 3)
#' omission_indices(f, 3)
#' as_nei(f, data = x)
#'
#' repeated <- custom_folds(x, as.list(rep(1:6, 2)))
#' as_nei(repeated, target = "gam")
#' as_nei(repeated, target = "bam", sample = c(1L, 3L, 8L))
as_nei <- function(x, sample = NULL, jackknife = NULL,
                   max_bytes = getOption("naboer.max_bytes", 1024^3), data = NULL,
                   target = NULL) {
  sizes <- checked_fold_sizes(x, packing = TRUE)
  if (!is.null(data)) check_fold_row_count(x, data)
  m <- index_nfold(x$assessment)
  check_nei_fold_count(m)
  if (!is.null(jackknife) && (!is.logical(jackknife) || length(jackknife) != 1L || is.na(jackknife))) abort_naboer("`jackknife` must be NULL, TRUE or FALSE.")
  if (!is.numeric(max_bytes) || length(max_bytes) != 1L || is.na(max_bytes) || max_bytes < 0) abort_naboer("`max_bytes` must be nonnegative or Inf.")
  omission_sizes <- sizes$omission
  sample <- check_nei_sample(sample, m, x$ctx$n, target, omission_sizes, exporting = TRUE)
  assessment_sizes <- sizes$assessment
  lengths <- c(sum(assessment_sizes), sum(omission_sizes))
  if (any(lengths > .Machine$integer.max) || m > .Machine$integer.max) abort_naboer("The packed structure exceeds mgcv's integer index limit. Reduce the number or width of folds.", "overflow")
  bytes <- 4 * (sum(lengths) + 2 * m)
  if (bytes > max_bytes) abort_naboer(sprintf("Packed nei requires approximately %.1f MiB, exceeding `max_bytes`. Reduce the design or explicitly raise the limit.", bytes / 1024^2), "memory")
  d <- pack_index(x$assessment, sizes = assessment_sizes)
  fold_order <- NULL
  if (nei_complete_focal(d$values, d$ends, x$ctx$n)) {
    # With one assessment per observation, the assessment value identifies
    # the new fold position. Keep the selected observations when remapping.
    if (length(sample) > 1L) sample <- sort.int(d$values[sample])
    rows <- seq_len(x$ctx$n)
    if (!identical(d$values, rows)) {
      fold_order <- order(d$values)
      d$values <- rows
    }
  }
  a <- if (identical(x$assessment, x$omission)) d else
    pack_index(x$omission, folds = fold_order, sizes = omission_sizes, check_focal = sizes$check_focal)
  out <- list(a = a$values, ma = a$ends, d = d$values, md = d$ends)
  if (!is.null(sample)) out$sample <- sample
  if (!is.null(jackknife)) out$jackknife <- jackknife
  # Membership and sampling were checked before or during packing.
  validate_packed_nei(out, x$ctx$n, target, from_folds = TRUE)
  out
}

#' Validate a packed mgcv neighbourhood structure
#'
#' If each observation is assessed once in a fold of its own, list
#' the folds in observation order. Omit `sample` when using all folds.
#' [as_nei()] makes these adjustments when exporting a fold object.
#' This function checks an existing list without changing it.
#' @param x A list with `a`, `ma`, `d` and `md` components.
#' @param n Number of observations used to fit the model.
#' @inheritParams as_nei
#' @return `x`, invisibly, or a structured error.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
#' validate_nei(as_nei(f), nrow(x))
validate_nei <- function(x, n, target = NULL) {
  validate_packed_nei(x, n, target)
}

validate_packed_nei <- function(x, n, target, from_folds = FALSE) {
  n <- check_count(n, "n", 2L)
  required <- c("a", "ma", "d", "md")
  if (!is.list(x) || !all(required %in% names(x))) abort_naboer("Supply all of a, ma, d and md.", "structure")
  for (nm in required) {
    z <- x[[nm]]
    if (!is.numeric(z) || !length(z) || anyNA(z) || any(!is.finite(z)) ||
      any(z < 1 | z > .Machine$integer.max | z != floor(z))) {
      abort_naboer(paste0("Invalid `", nm, "` indices."), "indices")
    }
  }
  if (length(x$ma) != length(x$md) || any(diff(c(0, x$ma)) < 1) ||
    any(diff(c(0, x$md)) < 1) || tail(x$ma, 1) != length(x$a) ||
    tail(x$md, 1) != length(x$d) || any(x$a > n) || any(x$d > n)) {
    abort_naboer("Packed endpoints or observation bounds are invalid.", "indices")
  }
  check_nei_fold_count(length(x$ma))
  if (!from_folds) {
    check_nei_sample(x$sample, length(x$ma), n, target, diff(c(0, x$ma)))
    for (i in seq_along(x$ma)) {
      a <- x$a[seq.int(if (i == 1L) 1L else x$ma[[i - 1L]] + 1L, x$ma[[i]])]
      d <- x$d[seq.int(if (i == 1L) 1L else x$md[[i - 1L]] + 1L, x$md[[i]])]
      if (anyDuplicated(a) || anyDuplicated(d) || !all(d %in% a) || length(a) >= n) {
        abort_naboer("Invalid assessment/omission membership or empty analysis set.", "indices")
      }
    }
  }
  if (!is.null(x$jackknife) && (!is.logical(x$jackknife) || length(x$jackknife) != 1L || is.na(x$jackknife))) abort_naboer("Invalid jackknife setting.")
  complete <- nei_complete_focal(x$d, x$md, n)
  if (complete && !all(x$d == seq_len(n))) {
    abort_naboer(paste0(
      "Arrange the folds in observation order. ",
      "Export the original fold object with as_nei() to reorder the folds and update the sample indices."
    ), "compatibility")
  }
  if (isTRUE(x$jackknife) && !complete) {
    abort_naboer(paste0(
      "`jackknife = TRUE` requires one singleton assessment fold per observation. ",
      "Use `NULL` for mgcv's default or `FALSE` for its standard Bayesian covariance."
    ), "compatibility")
  }
  invisible(x)
}

check_nei_fold_count <- function(n) {
  if (n < 2L) {
    abort_naboer(paste0(
      "The tested mgcv integration requires at least two folds. ",
      "Keep single folds native for inspection or convert them with as_rset()."
    ), "compatibility")
  }
}

check_nei_sample <- function(sample, m, n, target, omission_sizes, exporting = FALSE) {
  if (!is.null(target) && (!is.character(target) || length(target) != 1L ||
    !target %in% c("gam", "bam"))) {
    abort_naboer('`target` must be NULL, "gam" or "bam".')
  }
  if (isTRUE(target == "gam")) {
    if (!is.null(sample)) abort_naboer("`gam()` scores all folds. Omit `sample`.")
    return(NULL)
  }
  scored <- m
  if (!is.null(sample)) {
    if (!is.numeric(sample) || !length(sample) || anyNA(sample) || any(!is.finite(sample)) ||
      any(sample != floor(sample)) || any(sample < 1 | sample > m) ||
      (length(sample) > 1L && anyDuplicated(sample))) {
      abort_naboer("`sample` must be a positive fold count or unique valid fold indices.")
    }
    scored <- if (length(sample) == 1L) sample else length(sample)
  }
  # Discrete bam returns one residual per scored fold in a buffer of n rows.
  if (scored > n) {
    abort_naboer(paste0(
      "`bam()` would score ", scored, " folds for ", n, " observations. ",
      "Use `sample` to select at most ", n, " folds for `bam()`, ",
      'or set `target = "gam"` and omit `sample` for `gam()`.'
    ), "compatibility")
  }
  if (is.null(sample)) return(NULL)
  if (scored == m) {
    if (exporting) return(NULL)
    abort_naboer("Omit `sample` when using all folds.", "compatibility")
  }
  if (length(sample) == 1L && nei_mgcv_version() < "1.9-5" &&
    any(omission_sizes != 1)) {
    abort_naboer(paste0(
      "Scalar `sample` for nonsingleton omissions requires mgcv 1.9-5 or later. ",
      "Supply at least two explicit fold numbers.",
      if (m <= n) " You can also omit `sample` to use all folds."
    ), "compatibility")
  }
  as.integer(sample)
}

nei_mgcv_version <- function() {
  package_version(getNamespaceVersion(loadNamespace("mgcv")))
}

nei_complete_focal <- function(d, md, n) {
  length(md) == n && length(d) == n && !anyDuplicated(d)
}
