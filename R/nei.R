#' Export mgcv neighbourhood structures
#'
#' The result is a plain list of one-based indices, with cumulative endpoints.
#' Repeated assessments retain their original weight. Neighbourhood sampling
#' preserves the complete structure needed by bam.
#' Export requires at least two folds for compatibility with the tested mgcv
#' integration. Single native folds remain usable for inspection and rsample.
#'
#' For compatibility with covariance calculations in affected versions of mgcv,
#' designs with one singleton assessment fold per observation are packed in
#' observation order. Explicit sample indices are translated from input fold
#' numbers to packed fold numbers. On these versions, a sample containing every
#' fold is exported without a sampling field.
#'
#' For nonsingleton omissions, sampling by count requires mgcv 1.9-5 or later
#' because 1.9-4 samples packed endpoints instead of fold numbers. With 1.9-4,
#' use at least two explicit fold numbers or use all folds.
#'
#' The adjustment for dependence assumes each observation has a fold of
#' its own, neighbours are reciprocal and residual correlation beyond the
#' neighbourhood is negligible. Use [check_reciprocity()] to check pairs.
#' One-way neighbours can still be useful for choosing smoothness.
#' In `gam()`, `jackknife = FALSE` selects standard Bayesian covariance,
#' which does not account for residual dependence. With mgcv 1.9-5 the
#' default adjustment can count an offset twice. In discrete `bam()`, check
#' that prediction standard errors are finite and the covariance matrix has
#' no substantially negative eigenvalues. Sampling just one fold can give a
#' warning when mgcv takes the maximum of an empty vector.
#' @param x A `naboer_folds` object.
#' @param sample Optional bam sampling specification: one positive count, or a
#'   vector of input fold numbers. A length-one value always means a count.
#' @param jackknife Optional logical gam covariance setting. `NULL` preserves
#'   mgcv's default by omitting the field. On versions that require focal folds
#'   in observation order, `TRUE` requires exactly one singleton assessment fold
#'   per observation.
#' @param max_bytes Maximum estimated packed output size in bytes; defaults to
#'   option `naboer.max_bytes`, or 1 GiB. Use `Inf` to disable the memory guard.
#' @param data Optional modelling data. If the folds specify `id` and that
#'   column is present, check the ordered IDs. Otherwise check only the
#'   number of rows. Supply the data
#'   in the observation order used to build the folds. For cubbles, use the
#'   unfolded observations returned by [fold_data()].
#' @return A plain list with `a`, `ma`, `d`, `md`, and optional settings.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
#' assessment_indices(f, 3)
#' omission_indices(f, 3)
#' as_nei(f, data = x)
as_nei <- function(x, sample = NULL, jackknife = NULL,
                   max_bytes = getOption("naboer.max_bytes", 1024^3), data = NULL) {
  sizes <- checked_fold_sizes(x, packing = TRUE)
  if (!is.null(data)) check_fold_row_count(x, data)
  m <- index_nfold(x$assessment)
  check_nei_fold_count(m)
  version <- nei_mgcv_version()
  needs_covariance_workaround <- nei_needs_covariance_workaround(version)
  if (!is.null(jackknife) && (!is.logical(jackknife) || length(jackknife) != 1L || is.na(jackknife))) abort_naboer("`jackknife` must be NULL, TRUE or FALSE.")
  if (!is.null(sample)) {
    if (!is.numeric(sample) || !length(sample) || anyNA(sample) || any(!is.finite(sample)) ||
      any(sample != floor(sample)) || any(sample < 1 | sample > m) ||
      (length(sample) > 1L && anyDuplicated(sample))) {
      abort_naboer("`sample` must be a positive fold count or unique valid fold indices.")
    }
    sample <- as.integer(sample)
    if (needs_covariance_workaround && nei_samples_all_folds(sample, m)) sample <- NULL
  }
  if (!is.numeric(max_bytes) || length(max_bytes) != 1L || is.na(max_bytes) || max_bytes < 0) abort_naboer("`max_bytes` must be nonnegative or Inf.")
  omission_sizes <- sizes$omission
  check_nei_scalar_sample(sample, omission_sizes, version)
  assessment_sizes <- sizes$assessment
  lengths <- c(sum(assessment_sizes), sum(omission_sizes))
  if (any(lengths > .Machine$integer.max) || m > .Machine$integer.max) abort_naboer("The packed structure exceeds mgcv's integer index limit. Reduce the number or width of folds.", "overflow")
  bytes <- 4 * (sum(lengths) + 2 * m)
  if (bytes > max_bytes) abort_naboer(sprintf("Packed nei requires approximately %.1f MiB, exceeding `max_bytes`. Reduce the design or explicitly raise the limit.", bytes / 1024^2), "memory")
  d <- pack_index(x$assessment, sizes = assessment_sizes)
  fold_order <- NULL
  if (needs_covariance_workaround && nei_complete_focal(d$values, d$ends, x$ctx$n)) {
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
  # Membership was checked before or during packing.
  validate_nei_version(out, x$ctx$n, version, membership_checked = TRUE)
  out
}

#' Validate a packed mgcv neighbourhood structure
#'
#' On mgcv versions before 1.9-7, the order of the folds can affect standard
#' errors. If each observation is assessed once in a fold of its own, list
#' the folds in observation order. Omit `sample` when using all folds.
#' [as_nei()] makes these adjustments when exporting a fold object.
#' This function checks an existing list without changing it.
#' @param x A list with `a`, `ma`, `d` and `md` components.
#' @param n Number of observations; required for checking upper bounds.
#' @return `x`, invisibly, or a structured error.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
#' validate_nei(as_nei(f), nrow(x))
validate_nei <- function(x, n) {
  validate_nei_version(x, n, nei_mgcv_version())
}

validate_nei_version <- function(x, n, version, membership_checked = FALSE) {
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
  if (!membership_checked) for (i in seq_along(x$ma)) {
    a <- x$a[seq.int(if (i == 1L) 1L else x$ma[[i - 1L]] + 1L, x$ma[[i]])]
    d <- x$d[seq.int(if (i == 1L) 1L else x$md[[i - 1L]] + 1L, x$md[[i]])]
    if (anyDuplicated(a) || anyDuplicated(d) || !all(d %in% a) || length(a) >= n) abort_naboer("Invalid assessment/omission membership or empty analysis set.", "indices")
  }
  if (!is.null(x$jackknife) && (!is.logical(x$jackknife) || length(x$jackknife) != 1L || is.na(x$jackknife))) abort_naboer("Invalid jackknife setting.")
  needs_covariance_workaround <- nei_needs_covariance_workaround(version)
  if (needs_covariance_workaround) {
    complete <- nei_complete_focal(x$d, x$md, n)
    if (complete && !all(x$d == seq_len(n))) {
      abort_naboer(paste0(
        "With this version of mgcv, arrange the folds in observation order. ",
        "Export the original fold object with as_nei() to reorder the folds and update the sample indices."
      ), "compatibility")
    }
    if (isTRUE(x$jackknife) && !complete) {
      abort_naboer(paste0(
        "`jackknife = TRUE` requires one singleton assessment fold per observation with this mgcv integration. ",
        "Use `NULL` for mgcv's default or `FALSE` for its standard Bayesian covariance."
      ), "compatibility")
    }
  }
  if (!is.null(x$sample)) {
    s <- x$sample
    if (!is.numeric(s) || !length(s) || anyNA(s) || any(!is.finite(s)) || any(s != floor(s)) ||
      any(s < 1 | s > length(x$ma)) || (length(s) > 1L && anyDuplicated(s))) {
      abort_naboer("Invalid sample setting.")
    }
    if (needs_covariance_workaround && nei_samples_all_folds(s, length(x$ma))) {
      abort_naboer("Omit `sample` when using all folds with this version of mgcv.", "compatibility")
    }
    check_nei_scalar_sample(s, diff(c(0, x$ma)), version)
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

nei_samples_all_folds <- function(sample, m) {
  length(sample) == m || (length(sample) == 1L && sample == m)
}

check_nei_scalar_sample <- function(sample, omission_sizes, version) {
  if (length(sample) == 1L && version < "1.9-5" &&
    any(omission_sizes != 1)) {
    abort_naboer(paste0(
      "Scalar `sample` for nonsingleton omissions requires mgcv 1.9-5 or later. ",
      "Supply at least two explicit fold numbers, or omit `sample` to use all folds."
    ), "compatibility")
  }
}

nei_mgcv_version <- function() {
  package_version(getNamespaceVersion(loadNamespace("mgcv")))
}

nei_needs_covariance_workaround <- function(version) {
  version < "1.9-7"
}

nei_complete_focal <- function(d, md, n) {
  length(md) == n && length(d) == n && !anyDuplicated(d)
}
