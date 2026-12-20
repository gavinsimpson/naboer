test_that("Gaussian NCV equals independent fixed-penalty leave-out refits", {
  skip_if_not_installed("mgcv", minimum_version = "1.9.4")
  n <- 40L
  x <- data.frame(x = seq(0, 1, length.out = n))
  x$y <- sin(2 * pi * x$x) + 0.1 * cos(seq_len(n) * 2)
  omitted <- lapply(seq_len(n), function(i) seq.int(max(1L, i - 1L), min(n, i + 1L)))
  folds <- custom_folds(x, as.list(seq_len(n)), omitted)
  nei <- as_nei(folds)
  # Reusing the full basis keeps penalty normalisation and centring fixed.
  # Rebuilding a separate basis on each training sample changes the problem.
  setup <- mgcv::gam(y ~ s(x, k = 6, bs = "cr"), data = x, fit = FALSE)
  sp <- 0.7
  penalty <- matrix(0, ncol(setup$X), ncol(setup$X))
  j <- seq.int(setup$off[[1]], length.out = nrow(setup$S[[1]]))
  penalty[j, j] <- sp * setup$S[[1]]
  predictions <- vapply(seq_len(n), function(i) {
    training <- setdiff(seq_len(n), omitted[[i]])
    design <- setup$X[training, , drop = FALSE]
    beta <- solve(crossprod(design) + penalty, crossprod(design, setup$y[training]))
    drop(setup$X[i, , drop = FALSE] %*% beta)
  }, numeric(1))
  fit <- mgcv::gam(
    G = setup, sp = sp, method = "NCV", nei = nei,
    na.action = stats::na.fail
  )
  # mgcv's optimised criterion is a sum of squared prediction errors for a
  # Gaussian response; gcv.ubre holds it, including the fold prediction values.
  expect_equal(as.numeric(fit$gcv.ubre), sum((setup$y - predictions)^2), tolerance = 1e-6)
  expect_equal(as.numeric(attr(fit$gcv.ubre, "eta.cv")), predictions, tolerance = 1e-6)
  quadratic <- mgcv::gam(
    G = setup, sp = sp, method = "QNCV", nei = nei,
    na.action = stats::na.fail
  )
  expect_equal(as.numeric(quadratic$gcv.ubre), as.numeric(fit$gcv.ubre), tolerance = 1e-6)
  expect_equal(stats::coef(quadratic), stats::coef(fit), tolerance = 1e-6)

  # With gam() a fold can contribute again even after all rows were assessed.
  rows <- c(seq_len(n), 17L, 3L, 17L)
  repeated <- custom_folds(x, as.list(rows), omitted[rows])
  nei <- as_nei(repeated, target = "gam", jackknife = FALSE)
  for (method in c("NCV", "QNCV")) {
    fit <- mgcv::gam(G = setup, sp = sp, method = method, nei = nei)
    expect_equal(as.numeric(fit$gcv.ubre),
      sum((setup$y[rows] - predictions[rows])^2), tolerance = 1e-6
    )
    expect_equal(as.numeric(attr(fit$gcv.ubre, "eta.cv")), predictions[rows],
      tolerance = 1e-6
    )
  }
})

test_that("gam optimises NCV and QNCV for Gaussian and Poisson data", {
  skip_if_not_installed("mgcv", minimum_version = "1.9.4")
  n <- 80L
  x <- data.frame(x = seq(0, 1, length.out = n))
  x$y <- sin(2 * pi * x$x) + 0.2 * cos(seq_len(n) * 1.7)
  folds <- custom_folds(x, as.list(seq_len(n)), lapply(seq_len(n), function(i) {
    seq.int(max(1L, i - 1L), min(n, i + 1L))
  }))
  nei <- as_nei(folds)
  normal <- mgcv::gam(y ~ s(x, k = 6), data = x, method = "NCV", nei = nei)
  quadratic <- mgcv::gam(y ~ s(x, k = 6), data = x, method = "QNCV", nei = nei)
  expect_equal(normal$sp, quadratic$sp, tolerance = 1e-6)
  expect_equal(as.numeric(normal$gcv.ubre), as.numeric(quadratic$gcv.ubre), tolerance = 1e-6)
  x$y <- as.integer(round(exp(1 + sin(2 * pi * x$x))))
  for (method in c("NCV", "QNCV")) {
    fit <- mgcv::gam(y ~ s(x, k = 6),
      data = x, family = stats::poisson(),
      method = method, nei = nei, na.action = stats::na.fail
    )
    expect_true(is.finite(fit$gcv.ubre))
    expect_true(all(is.finite(stats::coef(fit))))
    expect_true(fit$converged)
  }
})

test_that("weighted block criteria score assessment rows and retain repetition", {
  skip_if_not_installed("mgcv", minimum_version = "1.9.4")
  n <- 48L
  data <- tibble::tibble(x = seq(0, 1, length.out = n))
  data$y <- sin(2 * pi * data$x) + 0.1 * cos(seq_len(n) * 1.9)
  data$weight <- rep(c(0.5, 1, 2), length.out = n)
  assessed <- list(c(2L, 3L), c(30L, 36L), c(3L, 18L))
  omitted <- list(1:18, 20:40, 1:24)
  folds <- custom_folds(data, assessed, omitted)
  setup <- mgcv::gam(y ~ s(x, k = 6, bs = "cr"),
    data = data,
    weights = weight, fit = FALSE, na.action = stats::na.fail
  )
  smoothing <- 0.7
  penalty <- matrix(0, ncol(setup$X), ncol(setup$X))
  j <- seq.int(setup$off[[1L]], length.out = nrow(setup$S[[1L]]))
  penalty[j, j] <- smoothing * setup$S[[1L]]
  exact <- 0
  predictions <- numeric()
  for (i in seq_along(assessed)) {
    training <- setdiff(seq_len(n), omitted[[i]])
    design <- setup$X[training, , drop = FALSE]
    weights <- data$weight[training]
    beta <- solve(
      crossprod(design, weights * design) + penalty,
      crossprod(design, weights * data$y[training])
    )
    prediction <- drop(setup$X[assessed[[i]], , drop = FALSE] %*% beta)
    predictions <- c(predictions, prediction)
    exact <- exact + sum(data$weight[assessed[[i]]] *
      (data$y[assessed[[i]]] - prediction)^2)
  }
  for (method in c("NCV", "QNCV")) {
    fit <- mgcv::gam(
      G = setup, sp = smoothing, method = method,
      nei = as_nei(folds), na.action = stats::na.fail
    )
    expect_equal(as.numeric(fit$gcv.ubre), exact, tolerance = 1e-6)
    expect_equal(as.numeric(attr(fit$gcv.ubre, "eta.cv")), predictions,
      tolerance = 1e-6
    )
  }
})

test_that("reordering complete folds preserves a Gaussian location-scale QNCV fit", {
  set.seed(2)
  rows <- 1:180
  data <- data.frame(x = seq(0, 1, length.out = length(rows)))
  data$y <- sin(2 * pi * data$x) +
    stats::rnorm(length(rows), sd = exp(-1.5 + cos(2 * pi * data$x)))
  shuffled <- sample(rows)
  omissions <- lapply(rows, function(i) seq.int(max(1L, i - 1L), min(length(rows), i + 1L)))
  fit <- function(i) {
    folds <- custom_folds(data, as.list(i), omissions[i])
    # The affected gradient term vanishes at the default gamma of 1.
    mgcv::gam(list(y ~ s(x, k = 6), ~ s(x, k = 5)),
      family = mgcv::gaulss(), data = data, method = "QNCV", gamma = 1.2,
      nei = as_nei(folds), na.action = stats::na.fail
    )
  }
  original <- fit(rows)
  permuted <- fit(shuffled)
  expect_identical(original$outer.info$conv, "full convergence")
  expect_identical(permuted$outer.info$conv, "full convergence")
  expect_equal(as.numeric(original$gcv.ubre), as.numeric(permuted$gcv.ubre), tolerance = 1e-6)
  expect_equal(original$sp, permuted$sp, tolerance = 1e-6)
  expect_equal(stats::fitted(original), stats::fitted(permuted), tolerance = 1e-6)
})

test_that("sampled bam NCV receives complete neighbourhoods for covariance", {
  skip_if_not_installed("mgcv", minimum_version = "1.9.4")
  n <- 80L
  x <- data.frame(x = seq(0, 1, length.out = n))
  x$y <- sin(2 * pi * x$x) + 0.2 * cos(seq_len(n) * 1.7)
  folds <- custom_folds(x, as.list(seq_len(n)), lapply(seq_len(n), function(i) {
    seq.int(max(1L, i - 1L), min(n, i + 1L))
  }))
  sample <- seq.int(1L, n, by = 3L)
  full <- as_nei(folds)
  nei <- as_nei(folds, sample = sample)
  expect_identical(nei[c("a", "ma", "d", "md")], full)
  expect_length(nei$ma, n)
  fit <- mgcv::bam(y ~ s(x, k = 8),
    data = x, method = "NCV", nei = nei,
    discrete = TRUE, nthreads = 1L, na.action = stats::na.fail
  )
  expect_identical(fit$method, "NCV")
  expect_true(is.finite(fit$gcv.ubre))
  expect_true(all(is.finite(fit$Vp)))
  expect_gte(min(eigen(fit$Vp, symmetric = TRUE, only.values = TRUE)$values), -1e-10)
  expect_true(all(is.finite(stats::predict(fit, se.fit = TRUE)$se.fit)))
  expect_length(stats::fitted(fit), n)
})

test_that("permuted focal folds and samples preserve mgcv covariance", {
  skip_if_not_installed("mgcv", minimum_version = "1.9.4")
  n <- 80L
  rows <- seq_len(n)
  data <- data.frame(x = seq(0, 1, length.out = n))
  data$y <- sin(2 * pi * data$x) + 0.2 * cos(rows * 1.7)
  omissions <- lapply(rows, function(i) seq.int(max(1L, i - 1L), min(n, i + 1L)))
  canonical <- custom_folds(data, as.list(rows), omissions)
  permuted <- custom_folds(data, as.list(rev(rows)), rev(omissions))

  a <- as_nei(canonical)
  b <- as_nei(permuted)
  for (method in c("NCV", "QNCV")) {
    first <- mgcv::gam(y ~ s(x, k = 8), data = data, method = method, nei = a)
    second <- mgcv::gam(y ~ s(x, k = 8), data = data, method = method, nei = b)
    expect_equal(as.numeric(first$gcv.ubre), as.numeric(second$gcv.ubre))
    # Predictions and derivatives follow the assessment order of each export.
    for (field in c("eta.cv", "deta.cv")) {
      left <- as.matrix(attr(first$gcv.ubre, field))
      right <- as.matrix(attr(second$gcv.ubre, field))
      expect_equal(left[order(a$d), , drop = FALSE], right[order(b$d), , drop = FALSE])
    }
    expect_equal(first$sp, second$sp)
    expect_equal(stats::fitted(first), stats::fitted(second))
    expect_equal(first$Vp, second$Vp)
    expect_equal(stats::predict(first, se.fit = TRUE), stats::predict(second, se.fit = TRUE))
  }
  samples <- seq.int(1L, n, by = 3L)
  sampled <- mgcv::bam(y ~ s(x, k = 8), data = data, method = "NCV",
    nei = as_nei(canonical, sample = samples), discrete = TRUE, nthreads = 1L
  )
  remapped <- mgcv::bam(y ~ s(x, k = 8), data = data, method = "NCV",
    nei = as_nei(permuted, sample = match(samples, rev(rows))), discrete = TRUE, nthreads = 1L
  )
  expect_equal(as.numeric(sampled$gcv.ubre), as.numeric(remapped$gcv.ubre))
  expect_equal(stats::fitted(sampled), stats::fitted(remapped))
  expect_equal(sampled$Vp, remapped$Vp)
  expect_equal(
    stats::predict(sampled, se.fit = TRUE)$se.fit,
    stats::predict(remapped, se.fit = TRUE)$se.fit
  )
  all_folds <- mgcv::bam(y ~ s(x, k = 8), data = data, method = "NCV",
    nei = as_nei(canonical), discrete = TRUE, nthreads = 1L
  )
  all_sampled <- mgcv::bam(y ~ s(x, k = 8), data = data, method = "NCV",
    nei = as_nei(permuted, sample = rev(rows)), discrete = TRUE, nthreads = 1L
  )
  expect_equal(as.numeric(all_folds$gcv.ubre), as.numeric(all_sampled$gcv.ubre))
  expect_equal(stats::fitted(all_folds), stats::fitted(all_sampled))
  expect_equal(all_folds$Vp, all_sampled$Vp)
  expect_equal(
    stats::predict(all_folds, se.fit = TRUE)$se.fit,
    stats::predict(all_sampled, se.fit = TRUE)$se.fit
  )
})
