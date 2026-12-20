test_that("custom assessment and omission are distinct and export correctly", {
  x <- tibble::tibble(id = letters[1:8], y = 1:8)
  folds <- custom_folds(x, list(c(3L, 1L), 6L), list(c(4L, 1L, 3L), 5:7), id = id)
  expect_s3_class(folds, "naboer_folds")
  expect_invisible(validate_folds(folds))
  expect_equal(fold_data(folds, x), x)
  expect_equal(assessment_indices(folds), list(c(1L, 3L), 6L))
  expect_equal(omission_indices(folds, c(2L, 1L)), list(5:7, c(1L, 3L, 4L)))
  expect_equal(analysis_indices(folds), list(c(2L, 5:8), c(1:4, 8L)))
  expect_equal(assessment_indices(folds, integer()), list())
  nei <- as_nei(folds)
  expect_identical(nei, list(
    a = c(1L, 3L, 4L, 5:7), ma = c(3L, 6L),
    d = c(1L, 3L, 6L), md = c(2L, 3L)
  ))
  expect_invisible(validate_nei(nei, nrow(x)))
})

test_that("assessment repetition across folds preserves its criterion weight", {
  x <- tibble::tibble(y = 1:5)
  folds <- custom_folds(x, list(2L, 2L), list(1:2, 2:3))
  nei <- as_nei(folds)
  expect_identical(nei$d, c(2L, 2L))
  expect_identical(nei$md, 1:2)
})

test_that("LOO and random V-fold designs cover observations exactly once", {
  x <- tibble::tibble(group = rep(letters[1:6], each = 2), y = 1:12)
  loo <- loo_folds(x)
  expect_equal(assessment_indices(loo), as.list(1:12))
  expect_equal(as_nei(loo), list(a = 1:12, ma = 1:12, d = 1:12, md = 1:12))
  set.seed(100)
  old <- .Random.seed
  a <- vfold_folds(x, v = 3, group = group, seed = 12)
  expect_identical(.Random.seed, old)
  b <- vfold_folds(x, v = 3, group = group, seed = 12)
  expect_equal(assessment_indices(a), assessment_indices(b))
  expect_identical(a$spec$group, "group")
  expect_true(a$spec$balance)
  expect_identical(a$spec$seed, 12)
  expect_equal(sort(unlist(assessment_indices(a), use.names = FALSE)), 1:12)
  expect_equal(lengths(assessment_indices(a)), rep(4L, 3))
  expect_true(all(vapply(assessment_indices(a), function(i) {
    all(table(x$group[i]) == 2L)
  }, logical(1))))
  expect_length(assessment_indices(vfold_folds(x, v = 3, balance = FALSE, seed = 4)), 3)
  expect_error(vfold_folds(x, v = 0), "at least|>=")
  expect_error(vfold_folds(x, v = 7, group = group), "exceeds")
  expect_error(vfold_folds(x, v = 3, balance = NA), "TRUE or FALSE")
  expect_error(vfold_folds(x, v = 3, seed = -1), "seed")
})

test_that("construction and selection reject invalid memberships", {
  x <- tibble::tibble(y = 1:5)
  expect_error(custom_folds(x, 1:2), "list", class = "naboer_error_indices")
  for (bad in list(c(1L, 1L), 0L, 6L, 1.5, NA_integer_, Inf, "1")) {
    expect_error(custom_folds(x, list(bad)), class = "naboer_error_indices")
  }
  expect_error(custom_folds(x, list(integer())), "nonempty")
  expect_error(custom_folds(x, list(1L), list(2L)), "included")
  expect_error(custom_folds(x, list(1L), list(1:5)), "analysis")
  expect_error(custom_folds(x, list(1L), list(1L, 2L)), "counts")
  expect_error(custom_folds(x, list()), "counts")
  folds <- loo_folds(x)
  for (bad in list(0L, 6L, 1.5, NA_integer_, Inf, "a")) {
    expect_error(assessment_indices(folds, bad), class = "naboer_error_indices")
  }
  expect_error(fold_data(list(), x), class = "naboer_error_structure")
  expect_error(validate_folds(list()), class = "naboer_error_structure")
  invalid <- folds
  invalid$ctx$n <- NULL
  expect_error(validate_folds(invalid), class = "naboer_error_structure")
  invalid <- folds
  invalid$labels <- "one"
  expect_error(validate_folds(invalid), "counts")
})

test_that("data domains, identifiers and grouped input are explicit", {
  x <- tibble::tibble(id = letters[1:5], domain = c(1L, 1L, 2L, 2L, 2L), y = 1:5)
  expect_error(loo_folds(x[1, , drop = FALSE]), "two observations")
  bad <- x
  bad$id[[2]] <- bad$id[[1]]
  expect_error(loo_folds(bad, id = id), "uniquely", class = "naboer_error_alignment")
  bad <- x
  bad$domain[[2]] <- NA_integer_
  expect_error(loo_folds(bad, .by = domain), "missing", class = "naboer_error_missing")
  expect_error(loo_folds(x, id = c(id, y)), "at most one")
  folds <- loo_folds(x, id = id)
  expect_identical(as_nei(folds, data = x["y"]), as_nei(folds))
  expect_error(as_nei(folds, data = x[-1, ]), "rows", class = "naboer_error_alignment")
})

test_that("a supplied selector must match at least one column", {
  x <- tibble::tibble(site = rep(letters[1:3], each = 4), time = 1:12)
  expect_error(vfold_folds(x, v = 2, group = tidyselect::starts_with("group_"), seed = 42),
    "group.*no columns"
  )
  expect_error(vfold_folds(x, v = NULL), "v.*2")
  expect_error(loo_folds(x, .by = tidyselect::any_of("missing")), "[.]by.*no columns")
  expect_error(loo_folds(x, id = tidyselect::any_of("missing")), "id.*no columns")
  expect_error(temporal_folds(x, time_span(2), index = time, key = tidyselect::any_of("missing")),
    "key.*no columns"
  )
  expect_error(temporal_folds(x, time_span(2), index = tidyselect::any_of("missing")),
    "index.*no columns"
  )
  default <- vfold_folds(x, v = 2, seed = 42)
  explicit <- vfold_folds(x, v = 2, group = NULL, .by = NULL, id = NULL, seed = 42)
  expect_identical(default, explicit)
  expect_identical(fold_data(default, x), x)
  expect_error(fold_data(loo_folds(x, .by = site), x["time"]), "Missing columns.*site")
  expect_length(assessment_indices(group_folds(x, site, v = NULL)), 3L)
})

test_that("empty stored metadata takes precedence over inferred series columns", {
  skip_if_not_installed("tsibble")
  x <- tibble::tibble(site = rep(letters[1:3], each = 4), time = 1:12)
  series <- tsibble::as_tsibble(x, key = site, index = time)
  ctx <- prepare_fold_context(loo_folds(x), series)
  expect_identical(ctx$key, character())
  expect_identical(ctx$index, character())
  expect_identical(loo_folds(series)$ctx$key, "site")
})

test_that("packed export guards allocation and preserves optional settings", {
  folds <- loo_folds(tibble::tibble(y = 1:8))
  plain <- as_nei(folds)
  expect_null(plain$sample)
  expect_null(plain$jackknife)
  sampled <- as_nei(folds, sample = c(2L, 5L), jackknife = FALSE)
  expect_identical(sampled[c("a", "ma", "d", "md")], plain)
  expect_identical(sampled$sample, c(2L, 5L))
  expect_false(sampled$jackknife)
  expect_identical(as_nei(folds, sample = 3)$sample, 3L)
  expect_true(as_nei(folds, jackknife = TRUE)$jackknife)
  expect_error(as_nei(folds, max_bytes = 1), "exceed", class = "naboer_error_memory")
  expect_equal(as_nei(folds, max_bytes = Inf), plain)
  for (bad in list(-1, NA_real_, c(1, 2), "a")) {
    expect_error(as_nei(folds, max_bytes = bad), "max_bytes")
  }
  for (bad in list(0, NA_real_, c(1, 1), 9, 1.5, Inf, character(), integer(), rep(1L, 8))) {
    expect_error(as_nei(folds, sample = bad), "sample")
    expect_error(validate_nei(c(plain, list(sample = bad)), 8), "sample")
  }
  for (bad in list(1, NA, c(TRUE, FALSE))) {
    expect_error(as_nei(folds, jackknife = bad), "jackknife")
  }
  n <- 60000L
  starts <- rep(1L, n)
  ends <- rep(n - 1L, n)
  starts[[n]] <- 2L
  ends[[n]] <- n
  large <- new_folds(
    prepare_data(tibble::tibble(y = seq_len(n))), point_index(n),
    range_index(starts, ends)
  )
  expect_error(as_nei(large, max_bytes = Inf), "integer index", class = "naboer_error_overflow")
})

test_that("packed structure validation rejects broken endpoints and settings", {
  good <- as_nei(loo_folds(tibble::tibble(y = 1:5)))
  expect_error(validate_nei(list(), 5), "Supply all")
  expect_error(validate_nei(good, 1), "n")
  for (bad in list(NA_integer_, 0L, Inf, 1.5, "a")) {
    broken <- good
    broken$a <- bad
    expect_error(validate_nei(broken, 5), "Invalid.*indices")
  }
  broken <- good
  broken$ma[[2]] <- 1L
  expect_error(validate_nei(broken, 5), "endpoints")
  broken <- good
  broken$a[[1]] <- 6L
  expect_error(validate_nei(broken, 5), "bounds")
  broken <- good
  broken$d[[1]] <- 2L
  expect_error(validate_nei(broken, 5), "membership")
  broken <- good
  broken$jackknife <- NA
  expect_error(validate_nei(broken, 5), "jackknife")
  broken <- good
  broken$sample <- c(1L, 1L)
  expect_error(validate_nei(broken, 5), "sample")
})

test_that("mgcv compatibility checks reject single folds and gate scalar sampling", {
  data <- tibble::tibble(y = seq_len(8))
  one <- custom_folds(data, list(2L), list(1:3))
  expect_invisible(validate_folds(one))
  expect_equal(assessment_indices(one), list(2L))
  expect_error(as_nei(one), "at least two folds",
    class = "naboer_error_compatibility"
  )
  expect_error(validate_nei(list(a = 1:3, ma = 3L, d = 2L, md = 1L), 8),
    "at least two folds",
    class = "naboer_error_compatibility"
  )
  buffered <- custom_folds(data, list(2L, 5L, 7L), list(1:3, 4:6, 6:8))
  version <- package_version("1.9-4")
  testthat::local_mocked_bindings(nei_mgcv_version = function() version)
  packed <- as_nei(buffered)
  packed$sample <- 2L
  expect_error(as_nei(buffered, sample = 2), "requires mgcv 1.9-5",
    class = "naboer_error_compatibility"
  )
  expect_error(validate_nei(packed, 8), "explicit fold numbers",
    class = "naboer_error_compatibility"
  )
  expect_null(as_nei(buffered, sample = 3)$sample)
  version <- package_version("1.9-5")
  expect_identical(as_nei(buffered, sample = 2), packed)
  expect_invisible(validate_nei(packed, 8))
  expect_identical(as_nei(buffered, sample = c(1L, 3L))$sample, c(1L, 3L))
})

test_that("complete focal folds and explicit samples follow observation order", {
  data <- tibble::tibble(y = 1:5)
  omissions <- list(1:2, 1:3, 3:4, 2:5, 4:5)
  indices <- c(4L, 1L, 5L, 2L, 3L)
  canonical <- custom_folds(data, as.list(1:5), omissions)
  permuted <- custom_folds(data, as.list(indices), omissions[indices])
  plain <- as_nei(canonical)
  expect_identical(as_nei(permuted), plain)
  expect_identical(as_nei(permuted, sample = c(4L, 1L))$sample, c(2L, 4L))
  expect_identical(as_nei(permuted, sample = 5:1), plain)
  expect_identical(as_nei(permuted, sample = 5L), plain)
  expect_identical(assessment_indices(permuted), as.list(indices))

  partial <- custom_folds(data, as.list(indices[1:4]), omissions[indices[1:4]])
  packed <- as_nei(partial, sample = c(4L, 1L))
  expect_identical(packed$d, indices[1:4])
  expect_identical(packed$sample, c(4L, 1L))
})

test_that("direct nei lists require observation order only for complete focal folds", {
  plain <- list(a = 1:5, ma = 1:5, d = as.numeric(1:5), md = 1:5)
  reversed <- list(a = 5:1, ma = 1:5, d = 5:1, md = 1:5)
  partial <- list(a = c(4, 2), ma = 1:2, d = c(4, 2), md = 1:2)
  expect_invisible(validate_nei(plain, 5))
  expect_invisible(validate_nei(partial, 5))
  expect_error(validate_nei(reversed, 5), "observation order",
    class = "naboer_error_compatibility"
  )
})

test_that("selecting every fold is independent of the assessment layout", {
  data <- data.frame(y = 1:5)
  for (folds in list(loo_folds(data), custom_folds(data, list(4L, 2:3, 5L)))) {
    plain <- as_nei(folds)
    m <- length(plain$ma)
    expect_invisible(validate_nei(c(plain, list(sample = c(3, 2))), 5))
    for (sample in list(m, seq_len(m), rev(seq_len(m)))) {
      expect_identical(as_nei(folds, sample = sample), plain)
      expect_error(validate_nei(c(plain, list(sample = sample)), 5), "Omit .*sample",
        class = "naboer_error_compatibility"
      )
    }
  }
})

test_that("bam checks the number of folds scored after sampling", {
  data <- data.frame(y = 1:5)
  folds <- custom_folds(data, as.list(c(1:5, 2L, 3L)))
  packed <- as_nei(folds, target = "gam")
  expect_identical(packed$d, c(1:5, 2L, 3L))
  expect_invisible(validate_nei(packed, 5L, target = "gam"))

  for (target in list(NULL, "bam")) {
    for (sample in list(NULL, 6L, 2:7, 7L, 7:1)) {
      expect_error(as_nei(folds, sample = sample, target = target),
        "score [67] folds for 5 observations", class = "naboer_error_compatibility"
      )
      packed$sample <- sample
      expect_error(validate_nei(packed, 5L, target = target),
        "score [67] folds for 5 observations", class = "naboer_error_compatibility"
      )
    }
    for (sample in list(1L, 5L, 3:7, c(7L, 2L))) {
      packed$sample <- sample
      expect_identical(as_nei(folds, sample = sample, target = target), packed)
      expect_invisible(validate_nei(packed, 5L, target = target))
    }
    # Five folds can contain more than five assessments.
    pairs <- custom_folds(data, list(1:2, 2:3, 3:4, 4:5, c(1L, 5L)))
    nei <- as_nei(pairs, target = target)
    expect_length(nei$d, 10L)
    expect_invisible(validate_nei(nei, 5L, target = target))
  }
})

test_that("only an explicit gam target bypasses the bam limit", {
  data <- data.frame(y = 1:5)
  folds <- custom_folds(data, as.list(c(1:5, 1L)))
  packed <- as_nei(folds, target = "gam")
  expect_error(as_nei(folds, max_bytes = 0), "score 6 folds",
    class = "naboer_error_compatibility"
  )
  expect_error(as_nei(folds, target = "gam", jackknife = TRUE), "jackknife")
  for (target in list("g", "GAM", FALSE, NA_character_, c("gam", "bam"))) {
    expect_error(as_nei(folds, target = target), "target")
    expect_error(validate_nei(packed, 5L, target = target), "target")
  }
  packed$sample <- 2L
  expect_error(as_nei(folds, target = "gam", sample = 2L), "Omit .*sample")
  expect_error(validate_nei(packed, 5L, target = "gam"), "Omit .*sample")
})

test_that("explicit jackknife requires one assessment per row in its own fold", {
  data <- tibble::tibble(y = 1:5)
  block <- custom_folds(data, list(1:2, 3:5))
  partial <- custom_folds(data, list(1L, 4L))
  repeated <- custom_folds(data, as.list(c(1L, 2L, 3L, 4L, 4L)))

  for (folds in list(block, partial, repeated)) {
    expect_error(as_nei(folds, jackknife = TRUE), "one singleton assessment fold",
      class = "naboer_error_compatibility"
    )
    expect_false(as_nei(folds, jackknife = FALSE)$jackknife)
    packed <- as_nei(folds)
    expect_null(packed$jackknife)
    packed$jackknife <- TRUE
    expect_error(validate_nei(packed, 5L), "one singleton assessment fold",
      class = "naboer_error_compatibility"
    )
  }
  buffered <- custom_folds(data, as.list(1:5), list(1:2, 1:3, 2:4, 3:5, 4:5))
  expect_true(as_nei(buffered, jackknife = TRUE)$jackknife)
})

test_that("group balance breaks ties only and random allocation can vary", {
  x <- data.frame(site = rep(1:6, 1:6))
  split_groups <- function(seed, balance) {
    assessment_indices(group_folds(x, site, v = 3, balance = balance, seed = seed))
  }
  expect_length(unique(lapply(1:10, split_groups, balance = TRUE)), 1L)
  expect_gt(length(unique(lapply(1:10, split_groups, balance = FALSE))), 1L)
  expect_identical(split_groups(2, FALSE), split_groups(2, FALSE))
})

test_that("equal groups and ungrouped rows follow the seeded cyclic allocation", {
  for (size in c(1L, 3L)) {
    x <- data.frame(group = rep(1:17, each = size))
    set.seed(24)
    shuffle <- sample.int(17)
    assigned <- integer(17)
    assigned[shuffle] <- rep_len(1:4, 17)
    expected <- unname(split(seq_len(nrow(x)), assigned[x$group]))
    saved <- .Random.seed
    for (balance in c(TRUE, FALSE)) {
      f <- if (size == 1L) vfold_folds(x, 4, seed = 24, balance = balance) else
        group_folds(x, group, v = 4, seed = 24, balance = balance)
      expect_identical(assessment_indices(f), expected)
      expect_identical(.Random.seed, saved)
    }
  }
})

test_that("grouped data require a nonempty domain selection", {
  skip_if_not_installed("dplyr")
  x <- tibble::tibble(site = rep(1:2, each = 3))
  grouped <- dplyr::group_by(x, site)
  expect_error(loo_folds(grouped), "ungroup")
  expect_s3_class(loo_folds(grouped, .by = site), "naboer_folds")
  expect_error(loo_folds(grouped, .by = tidyselect::any_of("missing")), "[.]by.*no columns")
  expect_error(fold_data(loo_folds(x), grouped), "ungroup")
})
