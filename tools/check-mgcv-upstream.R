# Run Rscript --vanilla tools/check-mgcv-upstream.R with the target mgcv on
# the library path. Add --strict to require every upstream check to pass.
# These examples bypass naboer so that its workarounds cannot hide a change.
# Avoid requesting a jackknife for grouped assessments or scoring more folds
# than rows in bam(). Either case can be unsafe in affected builds.
library("mgcv")
options(warn = 1)
cat("Testing", find.package("mgcv"), "version", packageDescription("mgcv")$Version, "\n")

check <- function(label, expr) {
  tryCatch({
    force(expr)
    cat("PASS", label, "\n")
    TRUE
  }, error = function(e) {
    cat("FAIL", label, "-", conditionMessage(e), "\n")
    FALSE
  })
}

score <- function(model, method) {
  value <- as.numeric(model$gcv.ubre)
  stopifnot(identical(model$method, method), length(value) == 1L, is.finite(value))
  value
}

# One observation per neighbourhood, omitting its immediate neighbours too.
adjacent <- function(i) {
  a <- lapply(i, function(j) max(j - 1L, 1L):min(j + 1L, length(i)))
  list(a = unlist(a), ma = cumsum(lengths(a)), d = i, md = seq_along(i))
}

# Omit pairs, assessing either both observations or just the second.
paired <- function(n, both = TRUE) {
  k <- seq_len(n / 2L)
  list(a = seq_len(n), ma = 2L * k, d = if (both) seq_len(n) else 2L * k,
       md = if (both) 2L * k else k, jackknife = FALSE)
}

check_order <- function() {
  set.seed(2)
  i <- 1:180
  d <- data.frame(x = seq(0, 1, length.out = length(i)))
  d$y <- sin(2 * pi * d$x) + rnorm(length(i), sd = exp(-1.5 + cos(2 * pi * d$x)))
  permutation <- sample(i)
  compare <- function(rows) {
    nei <- adjacent(rows)
    nei$jackknife <- FALSE
    fit <- function(sp = NULL) {
      gam(list(y ~ s(x, k = 6), ~ s(x, k = 5)), family = gaulss(),
          data = d, method = "QNCV", gamma = 1.2, nei = nei, sp = sp)
    }
    m <- fit()
    # Differentiate the criterion with respect to each log smoothing parameter.
    fd <- vapply(seq_along(m$sp), function(j) {
      step <- numeric(length(m$sp))
      step[j] <- 1e-4
      plus <- score(fit(m$sp * exp(step)), "QNCV")
      minus <- score(fit(m$sp * exp(-step)), "QNCV")
      (plus - minus) / 2e-4
    }, numeric(1))
    grad <- m$outer.info$grad
    stopifnot(length(grad) == 2L, length(fd) == 2L)
    if (max(abs(fd - grad)) >= 1e-5) {
      stop(sprintf("largest gradient error %.6g", max(abs(fd - grad))))
    }
    stopifnot(identical(m$outer.info$conv, "full convergence"))
    c(score(m, "QNCV"), log(m$sp))
  }
  original <- compare(i)
  shuffled <- compare(permutation)
  stopifnot(max(abs(original - shuffled)) < 1e-5)
}

set.seed(1)
dat <- data.frame(x = seq(0, 1, length.out = 80))
dat$y <- sin(2 * pi * dat$x) + rnorm(80, sd = 0.3)
dat$z <- 0.4 * cos(4 * pi * dat$x)
dat$w <- dat$y + dat$z
single <- list(y ~ s(x, k = 6), ~ 1)
location_scale <- function(model, nei = paired(80), method = "QNCV", gamma = 1, sp = NULL) {
  m <- gam(model, family = gaulss(), data = dat, method = method, nei = nei,
           gamma = gamma, sp = sp)
  if (is.null(sp)) stopifnot(identical(m$outer.info$conv, "full convergence"))
  score(m, method)
}

# Check covariance separately from smoothness selection. All these fits use
# the same observations and neighbourhoods, in different orders.
compare_gaussian <- function(a, b) {
  stopifnot(abs(score(a, a$method) - score(b, a$method)) < 1e-7,
            max(abs(fitted(a) - fitted(b))) < 1e-7)
  delta <- max(abs(a$Vp - b$Vp))
  if (delta >= 1e-7) stop(sprintf("covariance changed by %.6g", delta))
  se <- function(m) predict(m, se.fit = TRUE)$se.fit
  stopifnot(max(abs(se(a) - se(b))) < 1e-7)
}

i <- 1:80
gaussian_data <- data.frame(x = i, y = sin(i / 8) + 0.2 * cos(1.7 * i))
fit_gam <- function(rows, method, shift = 0) {
  gam(y ~ s(x, k = 8), data = gaussian_data, method = method,
      offset = rep(shift, 80), nei = adjacent(rows))
}

results <- c(
  check("Gaussian gam fold order and covariance", {
    for (method in c("NCV", "QNCV")) {
      compare_gaussian(fit_gam(i, method), fit_gam(rev(i), method))
    }
  }),
  check("Gaussian gam covariance with a constant offset", {
    for (method in c("NCV", "QNCV")) {
      compare_gaussian(fit_gam(i, method), fit_gam(i, method, 2))
    }
  }),
  check("discrete bam fold order and sampling", {
    fit_bam <- function(rows, sample = NULL) {
      nei <- adjacent(rows)
      nei$sample <- sample
      bam(y ~ s(x, k = 8), data = gaussian_data, method = "NCV",
          nei = nei, discrete = TRUE, nthreads = 1)
    }
    all_folds <- fit_bam(i)
    compare_gaussian(all_folds, fit_bam(rev(i)))
    compare_gaussian(all_folds, fit_bam(i, rev(i)))
    selected <- seq(1L, 80L, by = 3L)
    compare_gaussian(fit_bam(i, selected), fit_bam(rev(i), match(selected, rev(i))))
  }),
  check("gaulss QNCV fold order and gradient", check_order()),
  check("gaulss QNCV with a location offset", {
    shifted <- list(w ~ s(x, k = 6) + offset(z), ~ 1)
    delta <- location_scale(shifted, sp = 0.1) - location_scale(single, sp = 0.1)
    if (abs(delta) >= 1e-6) stop(sprintf("score changed by %.6g", delta))
  }),
  check("gaulss QNCV with one smoothing parameter", location_scale(single)),
  check("gaulss NCV with one smoothing parameter and partial assessments", {
    location_scale(single, paired(80, both = FALSE), method = "NCV", gamma = 1.2)
  }),
  check("gaulss QNCV with repeated assessments", {
    model <- list(y ~ s(x, k = 6), ~ s(x, k = 4))
    twice <- paired(160)
    twice$a <- twice$d <- rep(1:80, 2)
    stopifnot(abs(location_scale(model, twice) - 2 * location_scale(model)) < 1e-6)
  }),
  check("Tweedie NCV with gamma = 1.2", {
    set.seed(22)
    d <- data.frame(x = seq(0, 1, length.out = 180))
    d$y <- rTweedie(exp(1 + sin(2 * pi * d$x)), p = 1.5, phi = 0.4)
    m <- gam(y ~ s(x, k = 6), family = tw(), data = d, method = "NCV",
             gamma = 1.2, nei = paired(180, both = FALSE))
    stopifnot(identical(m$outer.info$conv, "full convergence"))
    score(m, "NCV")
  }),
  check("discrete bam NCV covariance and prediction standard errors", {
    set.seed(1)
    i <- 1:80
    d <- data.frame(x = i / 80, y = sin(i / 8) + 0.25 * diff(rnorm(81)))
    m <- bam(y ~ s(x, k = 8, bs = "cr"), data = d, method = "NCV",
             nei = adjacent(i), discrete = TRUE, nthreads = 1)
    score(m, "NCV")
    values <- eigen(m$Vp, symmetric = TRUE, only.values = TRUE)$values
    se <- predict(m, se.fit = TRUE)$se.fit
    stopifnot(length(se) == length(i))
    if (min(values) < -1e-10 || any(!is.finite(se))) {
      stop(sprintf("smallest eigenvalue %.6g, %d non-finite SEs",
                   min(values), sum(!is.finite(se))))
    }
  }),
  check("negative binomial NCV and QNCV within-pair order", {
    d <- data.frame(x = 1:20, y = rep(c(0, 5), 10))
    # Solving the reduced Hessians directly gives these reference scores.
    # Some builds give the same incorrect answer in both orders.
    reference <- c(NCV = 43.87244242, QNCV = 43.87224636)
    for (method in names(reference)) {
      fit <- function(nei) {
        gam(y ~ x, data = d, family = nb(2, link = "identity"), method = method, nei = nei)
      }
      nei <- paired(20)
      original <- score(fit(nei), method)
      nei$a <- as.vector(rbind(nei$ma, nei$ma - 1L))
      reversed <- score(fit(nei), method)
      if (abs(reversed - original) >= 1e-8 || abs(original - reference[method]) >= 1e-6) {
        stop(sprintf("%s %.8f and %.8f, expected %.8f", method, original, reversed, reference[method]))
      }
    }
  })
)

cat(sum(results), "of", length(results), "upstream checks passed\n")
if ("--strict" %in% commandArgs(trailingOnly = TRUE) && !all(results)) {
  stop("Some mgcv upstream checks failed.", call. = FALSE)
}
