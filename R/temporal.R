#' Describe a temporal span
#'
#' Elapsed spans use seconds (a day is 86400 seconds); calendar spans use local
#' calendar arithmetic. Calendar month and year arithmetic clamps invalid dates
#' to the final day of the month and preserves the local time of day, including
#' fractional seconds. Count spans count ordered observations.
#' Numeric time indices are interpreted in seconds. Tsibble year-week,
#' year-month and year-quarter indices use the first date of each period for
#' elapsed and calendar arithmetic; source index columns are preserved.
#'
#' @param n Nonnegative span length. Calendar and count spans require integers.
#' @param unit A time unit, or `"observations"` for a count span.
#' @param type One of `"elapsed"`, `"calendar"`, or `"count"` (also accepted as
#'   `"observations"`). The default for `unit = "observations"` is `"count"`.
#' @param ambiguous,nonexistent Resolution passed to [clock::add_days()] for
#'   ambiguous or nonexistent local times; both default to `"error"`.
#' @return A temporal span specification.
#' @export
#' @examples
#' time_span(2, "days")
#' time_span(1, "months", "calendar")
#' time_span(3, "observations")
time_span <- function(n, unit = "seconds", type = "elapsed",
                      ambiguous = "error", nonexistent = "error") {
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || !is.finite(n) || n < 0) {
    abort_naboer("`n` must be one finite nonnegative number.")
  }
  if (!is.character(unit) || length(unit) != 1L || is.na(unit)) {
    abort_naboer("`unit` must be one time-unit string.")
  }
  aliases <- c(
    second = "seconds", minute = "minutes", hour = "hours",
    day = "days", week = "weeks", month = "months", year = "years",
    observation = "observations"
  )
  if (unit %in% names(aliases)) unit <- unname(aliases[[unit]])
  if (missing(type) && unit == "observations") type <- "count"
  if (identical(type, "observations")) type <- "count"
  type <- match.arg(type, c("elapsed", "calendar", "count"))
  allowed <- switch(type,
    elapsed = c("seconds", "minutes", "hours", "days", "weeks"),
    calendar = c("days", "weeks", "months", "years"),
    count = "observations"
  )
  if (!unit %in% allowed) {
    abort_naboer(paste0("Unit `", unit, "` is not supported for `", type, "` spans."))
  }
  if (type != "elapsed" && n != floor(n)) {
    abort_naboer("Calendar and count spans require a whole-number `n`.")
  }
  if (!is.character(ambiguous) || length(ambiguous) != 1L ||
    !ambiguous %in% c("error", "earliest", "latest")) {
    abort_naboer("`ambiguous` must be 'error', 'earliest', or 'latest'.")
  }
  if (!is.character(nonexistent) || length(nonexistent) != 1L ||
    !nonexistent %in% c("error", "roll-forward", "roll-backward", "shift-forward", "shift-backward")) {
    abort_naboer("Unsupported `nonexistent` time resolution.")
  }
  structure(list(
    n = n, unit = unit, type = type, ambiguous = ambiguous,
    nonexistent = nonexistent
  ), class = "naboer_time_span")
}

#' Describe an asymmetric temporal neighbourhood
#'
#' Choose how far to look before and after each observation. The same span
#' applies in both directions unless you supply `after`. Both boundaries are
#' included. Elapsed windows, blocks and forecasts allow for rounding at
#' calculated boundaries. The allowance depends on the precision of the
#' timestamps and never exceeds 0.1% of the span. For very short intervals,
#' use elapsed seconds from a nearby origin to retain more precision.
#' Explicit forecast origins are exact.
#'
#' @param before,after Temporal spans made with [time_span()].
#' @return A temporal window specification.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' w <- temporal_window(before = time_span(2), after = time_span(0))
#' omission_indices(neighbourhoods(x, index = time, temporal = w), 3)
temporal_window <- function(before, after = before) {
  temporal_check_span(before, "before")
  temporal_check_span(after, "after")
  if (xor(before$type == "count", after$type == "count")) {
    abort_naboer("`before` and `after` must both count observations, or both measure time.")
  }
  structure(list(before = before, after = after), class = "naboer_temporal_window")
}

temporal_check_span <- function(x, arg, positive = FALSE) {
  if (!inherits(x, "naboer_time_span")) {
    abort_naboer(paste0("`", arg, "` must be constructed with `time_span()`."))
  }
  if (positive && x$n <= 0) abort_naboer(paste0("`", arg, "` must be positive."))
  invisible(x)
}

temporal_check_index <- function(ctx) {
  if (length(ctx$index) != 1L) abort_naboer("Supply exactly one temporal `index` column.")
  x <- temporal_normalize_index(ctx$data[[ctx$index]])
  if (!(inherits(x, "Date") || inherits(x, "POSIXt") || is.numeric(x)) ||
    !is.null(dim(x)) || length(x) != ctx$n ||
    anyNA(x) || any(!is.finite(as.numeric(x)))) {
    abort_naboer("The temporal index must contain finite numeric, Date, or POSIXct values without missing values.")
  }
  x
}

temporal_normalize_index <- function(x) {
  if (inherits(x, c("yearweek", "yearmonth", "yearquarter"))) {
    return(as.Date(x))
  }
  if (inherits(x, "POSIXlt")) {
    return(as.POSIXct(x))
  }
  x
}

temporal_domain_ids <- function(ctx, within = NULL, count = FALSE) {
  nkeys <- if (length(ctx$key)) length(unique(group_ids(ctx$data, c(ctx$by, ctx$key)))) else 1L
  if (is.null(within)) {
    if (nkeys > length(unique(ctx$domains))) {
      abort_naboer("Multiple series require explicit `within = 'key'` or `within = 'domain'`.")
    }
    within <- "domain"
  }
  within <- match.arg(within, c("key", "domain"))
  if (count && within != "key") {
    abort_naboer("Observation-count windows require `within = 'key'`.")
  }
  domain_ids(ctx, within)
}

temporal_seconds <- function(span) {
  seconds <- span$n * switch(span$unit,
    seconds = 1,
    minutes = 60,
    hours = 3600,
    days = 86400,
    weeks = 604800
  )
  if (!is.finite(seconds)) {
    abort_naboer("The elapsed span is too large to represent in seconds.")
  }
  seconds
}

temporal_numeric <- function(x) {
  if (inherits(x, "Date")) as.numeric(x) * 86400 else as.numeric(x)
}

temporal_add_seconds <- function(x, seconds) {
  if (inherits(x, "Date")) x + seconds / 86400 else x + seconds
}

temporal_shift <- function(x, span, multiplier = 1) {
  if (span$type == "elapsed") {
    return(temporal_add_seconds(x, temporal_seconds(span) * multiplier))
  }
  if (span$type == "count") abort_naboer("Count spans require an ordered observation index.")
  if (!inherits(x, c("Date", "POSIXt"))) {
    abort_naboer("Calendar spans require a Date or POSIXct index.")
  }
  n <- span$n * multiplier
  recycled <- vctrs::vec_recycle_common(x = x, n = n)
  x <- recycled$x
  n <- recycled$n
  changed <- n != 0
  # The input already identifies a real instant, including which occurrence
  # of a repeated clock time it represents. A zero shift must preserve it.
  if (!any(changed)) {
    return(x)
  }
  args <- list(x = x[changed], n = n[changed])
  if (span$unit %in% c("months", "years")) args$invalid <- "previous-day"
  # clock shifts whole days for Date and whole seconds for POSIXct. An
  # elapsed initial span or gap can leave a Date partway through a day.
  value <- as.numeric(args$x)
  fraction <- value - floor(value)
  args$x <- args$x - fraction
  if (inherits(x, "POSIXt")) {
    args$ambiguous <- span$ambiguous
    args$nonexistent <- span$nonexistent
  }
  fun <- switch(span$unit,
    days = clock::add_days,
    weeks = clock::add_weeks,
    months = clock::add_months,
    years = clock::add_years
  )
  result <- tryCatch({
    shifted <- do.call(fun, args)
    if (any(fraction != 0)) {
      if (inherits(x, "POSIXt") && span$nonexistent %in% c("roll-forward", "roll-backward")) {
        # For a missing time the requested roll sets the cutoff itself.
        fractional <- which(fraction != 0)
        check <- args
        check$x <- args$x[fractional]
        check$n <- args$n[fractional]
        check$nonexistent <- "NA"
        fraction[fractional[is.na(do.call(fun, check))]] <- 0
      }
      shifted <- shifted + fraction
    }
    shifted
  }, error = function(e) {
    abort_naboer(paste0("Calendar arithmetic failed: ", conditionMessage(e)), "time")
  })
  x[changed] <- result
  x
}

temporal_window_bounds <- function(x, window) {
  time <- temporal_numeric(x)
  before <- if (window$before$type == "elapsed") temporal_seconds(window$before)
  after <- if (window$after$type == "elapsed") temporal_seconds(window$after)
  lower <- if (is.null(before)) {
    temporal_numeric(temporal_shift(x, window$before, -1))
  } else {
    time - before
  }
  upper <- if (is.null(after)) {
    temporal_numeric(temporal_shift(x, window$after, 1))
  } else {
    time + after
  }
  list(time = time, lower = lower, upper = upper, before = before, after = after)
}

temporal_window_positions <- function(bounds, rows, values, anchor = values[1L]) {
  time <- bounds$time[rows]
  start <- temporal_find_interval(bounds$lower[rows], values, time, bounds$before, anchor, left_open = TRUE) + 1L
  end <- temporal_find_interval(bounds$upper[rows], values, time, bounds$after, anchor, left_open = FALSE)
  list(start = start, end = end)
}

# Retain the precision of the starting value as a sequence crosses zero.
# For subsecond spans at modern POSIXct dates, even a single rounding error
# can exceed sqrt(eps) times the span. Allow for the timestamp precision,
# but never round by more than a thousandth of the requested span.
elapsed_tolerance <- function(x, y, width, anchor) {
  eps <- .Machine$double.eps
  precision <- eps * pmax(abs(x), abs(y), width, abs(anchor))
  pmin(4 * precision, pmax(sqrt(eps) * width, precision), width / 1000)
}

temporal_find_interval <- function(bound, values, time, radius, anchor, left_open) {
  position <- findInterval(bound, values, left.open = left_open)
  if (is.null(radius) || radius == 0 || !length(values)) {
    return(position)
  }
  precedes_bound <- function(value, at) {
    limit <- pmin(radius + elapsed_tolerance(value, at, radius, anchor), .Machine$double.xmax)
    if (left_open) at - value > limit else value - at <= limit
  }
  n <- length(values)
  too_many <- position > 0L & !precedes_bound(values[pmax(position, 1L)], time)
  too_few <- position < n & precedes_bound(values[pmin(position + 1, n)], time)
  changed <- which(too_many | too_few)
  if (!length(changed)) {
    return(position)
  }
  # Rounding can shift the candidate across tied values. Re-search only the
  # affected intervals to find the boundary of the entire tied set.
  low <- ifelse(too_many[changed], 0L, position[changed])
  high <- ifelse(too_few[changed], n, position[changed])
  repeat {
    pending <- which(low < high)
    if (!length(pending)) break
    middle <- low[pending] + ceiling((high[pending] - low[pending]) / 2)
    accepted <- precedes_bound(values[middle], time[changed[pending]])
    low[pending[accepted]] <- middle[accepted]
    high[pending[!accepted]] <- middle[!accepted] - 1L
  }
  position[changed] <- as.integer(low)
  position
}

temporal_compatible_origin <- function(x, origin) {
  (inherits(origin, "Date") || inherits(origin, "POSIXt") || is.numeric(origin)) &&
    is.null(dim(origin)) &&
    inherits(x, "Date") == inherits(origin, "Date") &&
    inherits(x, "POSIXt") == inherits(origin, "POSIXt")
}

temporal_origin_zone <- function(x, origin) {
  if (inherits(x, "POSIXt") && inherits(origin, "POSIXt")) {
    # Origins identify instants, while calendar arithmetic follows the data's
    # civil-time zone even if an origin was supplied in another display zone.
    attr(origin, "tzone") <- attr(x, "tzone")
  }
  origin
}

# Compact focal membership in the permutation sorted by domain and time.
temporal_membership <- function(ctx, window, within = NULL) {
  if (!inherits(window, "naboer_temporal_window")) {
    abort_naboer("`temporal` must be constructed with `temporal_window()`.")
  }
  x <- temporal_check_index(ctx)
  count <- window$before$type == "count"
  domains <- temporal_domain_ids(ctx, within, count)
  if (count) temporal_unique_times(ctx, domains)
  bounds <- if (!count) temporal_window_bounds(x, window)
  ord <- order(domains, x, seq_len(ctx$n))
  runs <- split(seq_along(ord), domains[ord])
  start <- end <- integer(ctx$n)
  for (positions in runs) {
    rows <- ord[positions]
    n <- length(rows)
    if (count) {
      lo <- pmax(1L, seq_len(n) - window$before$n)
      hi <- pmin(n, seq_len(n) + window$after$n)
    } else {
      interval <- temporal_window_positions(bounds, rows, bounds$time[rows])
      lo <- interval$start
      hi <- interval$end
    }
    start[rows] <- positions[1L] + lo - 1L
    end[rows] <- positions[1L] + hi - 1L
  }
  range_index(start, end, order = ord)
}

#' Construct contiguous temporal blocks
#' @param data A data frame, tsibble, or cubble.
#' @param size A positive [time_span()] specifying block width.
#' @param index,key,.by,id Columns identifying time, series, independent domains,
#'   and unique observations. Use unquoted column names or tidy selections.
#' @param origin A scalar index value defining block boundaries. By default use
#'   the earliest observation within each independent domain or series.
#' @param within Choose `"key"` or `"domain"` for multiple series. Count spans
#'   require `"key"` and count rows in stable time order.
#' @param v Optional number of folds to which whole blocks are allocated.
#' @param balance Balance observation counts when assigning blocks to folds.
#' @param seed Optional local random seed.
#' @return A `naboer_folds` object.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' assessment_indices(temporal_folds(x, time_span(2), index = time))
temporal_folds <- function(data, size, index = NULL, key = NULL, .by = NULL,
                           id = NULL, origin = NULL, within = NULL, v = NULL,
                           balance = TRUE, seed = NULL) {
  ctx <- prepare_data(data,
    key = rlang::enquo(key), index = rlang::enquo(index),
    by = rlang::enquo(.by), id = rlang::enquo(id)
  )
  blocks <- temporal_blocks(ctx, size, origin, within)
  group_folds_from_blocks(ctx, blocks,
    v = v, balance = balance, seed = seed,
    spec = list(
      strategy = "temporal", size = size,
      origin = origin, within = within
    )
  )
}

temporal_blocks <- function(ctx, size, origin = NULL, within = NULL) {
  temporal_check_span(size, "size", positive = TRUE)
  x <- temporal_check_index(ctx)
  domains <- temporal_domain_ids(ctx, within, size$type == "count")
  if (size$type == "count") temporal_unique_times(ctx, domains)
  origin <- temporal_normalize_index(origin)
  if (!is.null(origin) && (length(origin) != 1L || anyNA(origin))) {
    abort_naboer("`origin` must be one nonmissing temporal index value.")
  }
  if (!is.null(origin) &&
    (!temporal_compatible_origin(x, origin) ||
      !is.finite(as.numeric(origin)))) {
    abort_naboer("`origin` must be finite and have the same temporal index class as the data.")
  }
  if (size$type == "count" && !is.null(origin)) {
    abort_naboer("Count blocks start at the first observation; do not supply `origin`.")
  }
  origin <- temporal_origin_zone(x, origin)
  block <- numeric(ctx$n)
  for (rows in split(seq_len(ctx$n), domains)) {
    if (size$type == "count") {
      ordered <- rows[order(x[rows], rows)]
      block[ordered] <- (seq_along(ordered) - 1L) %/% size$n
      next
    }
    anchor <- if (is.null(origin)) min(x[rows]) else origin
    if (size$type == "elapsed") {
      width <- temporal_seconds(size)
      times <- temporal_numeric(x[rows])
      base <- temporal_numeric(anchor)
      position <- (times - base) / width
      nearest <- round(position)
      on_edge <- abs(position - nearest) <= elapsed_tolerance(times, base, width, min(times)) / width
      block[rows] <- ifelse(on_edge, nearest, floor(position))
    } else {
      if (!inherits(anchor, class(x)[1L])) {
        abort_naboer("Calendar `origin` must have the same index class as the data.")
      }
      if (size$unit %in% c("months", "years")) {
        xx <- as.POSIXlt(x[rows])
        aa <- as.POSIXlt(anchor)
        delta <- (xx$year - aa$year) * 12 + xx$mon - aa$mon
        divisor <- size$n * if (size$unit == "years") 12 else 1
        k <- floor(delta / divisor)
      } else {
        delta <- as.numeric(temporal_local_date(x[rows]) - temporal_local_date(anchor))
        divisor <- size$n * if (size$unit == "weeks") 7 else 1
        k <- floor(delta / divisor)
      }
      values <- temporal_numeric(x[rows])
      # Correct estimated positions against direct shifts from the anchor,
      # avoiding cumulative month-end drift and retaining half-open bins.
      repeat {
        lower <- temporal_numeric(temporal_shift(rep(anchor, length(k)), size, k))
        bad <- values < lower
        if (!any(bad)) break
        k[bad] <- k[bad] - 1
      }
      # The next period starts on a later calendar date. Only a backward
      # DST resolution can move its start into the preceding date.
      while (size$nonexistent %in% c("roll-backward", "shift-backward")) {
        upper <- temporal_numeric(temporal_shift(rep(anchor, length(k)), size, k + 1))
        bad <- values >= upper
        if (!any(bad)) break
        k[bad] <- k[bad] + 1
      }
      block[rows] <- k
    }
  }
  group_ids(data.frame(domain = domains, block = block), c("domain", "block"))
}

temporal_local_date <- function(x) {
  if (inherits(x, "Date")) return(.Date(floor(as.numeric(x))))
  zone <- attr(x, "tzone")
  as.Date(x, tz = if (is.null(zone)) "" else zone)
}

# Avoid resolving a nonexistent local clock time beyond the last date.
forecast_shift <- function(x, span, last, multiplier = 1) {
  if (span$type == "elapsed") return(temporal_shift(x, span, multiplier))
  args <- vctrs::vec_recycle_common(x = x, multiplier = multiplier)
  x <- args$x
  k <- args$multiplier
  if (inherits(x, "POSIXt") && !span$nonexistent %in% c("roll-backward", "shift-backward")) {
    day <- temporal_shift(temporal_local_date(x), span, k)
    x[day > temporal_local_date(last)] <- NA
  }
  keep <- !is.na(x)
  if (any(keep)) x[keep] <- temporal_shift(x[keep], span, k[keep])
  x
}

# Shift months and years from the original anchor to avoid month-end drift.
calendar_forecast_origins <- function(x, values, initial, step, gap, horizon) {
  last <- tail(x, 1)
  first <- forecast_shift(x[1L], initial, last)
  if (is.na(first) || first >= last) return(x[FALSE])
  scale <- function(unit) switch(unit, years = 12, weeks = 7, 1)
  period <- function(unit) if (unit %in% c("months", "years")) "months" else "days"
  anchor <- first
  offset <- 0
  stride <- 1
  if (step$type == "calendar") {
    stride <- step$n * scale(step$unit)
    step$unit <- period(step$unit)
    step$n <- 1
    if (initial$type == "calendar" && period(initial$unit) == step$unit) {
      anchor <- x[1L]
      offset <- initial$n * scale(initial$unit)
    }
    # Count whole calendar periods, leaving one step for backward DST rolls.
    dates <- temporal_local_date(c(anchor, last))
    delta <- if (step$unit == "months") {
      parts <- as.POSIXlt(dates)
      diff(12 * parts$year + parts$mon)
    } else as.numeric(diff(dates))
    max_step <- floor((delta - offset) / stride) + 1
  } else {
    max_step <- ceiling((tail(values, 1) - temporal_numeric(first)) / temporal_seconds(step))
  }
  if (max_step > .Machine$integer.max) abort_naboer("Too many forecast origins.")
  batches <- list()
  previous <- -Inf
  for (start in seq.int(0, max(0, max_step), by = 1024)) {
    k <- seq.int(start, min(start + 1023, max_step))
    candidate <- rep(first, length(k))
    later <- k > 0
    if (any(later)) {
      candidate[later] <- forecast_shift(anchor, step, last, offset + k[later] * stride)
    }
    candidate <- candidate[!is.na(candidate) & candidate < last]
    if (!length(candidate)) break
    if (step$type == "elapsed") {
      adjusted <- forecast_boundary(temporal_numeric(candidate), values, step)
      if (start == 0 && initial$type == "calendar") adjusted[1] <- temporal_numeric(first)
      matched <- match(adjusted, values)
      hit <- !is.na(matched)
      candidate[hit] <- x[matched[hit]]
    }
    times <- temporal_numeric(candidate)
    if (any(diff(c(previous, times)) <= 0)) {
      abort_naboer("The forecast `step` does not advance to a distinct instant.", "time")
    }
    previous <- tail(times, 1L)
    # A later month-end can fit even when an earlier horizon overruns.
    gap_end <- forecast_shift(candidate, gap, last)
    end <- temporal_numeric(forecast_shift(gap_end, horizon, last))
    keep <- !is.na(end)
    keep[keep] <- forecast_boundary(end[keep], values, horizon) <= tail(values, 1L)
    if (any(keep)) batches[[length(batches) + 1L]] <- candidate[keep]
  }
  if (length(batches)) do.call(c, batches) else x[FALSE]
}

# Match a calculated boundary to a nearby observation only within roundoff.
# Explicit origins and zero-width gaps must keep their exact cutoffs.
forecast_boundary <- function(bound, values, span) {
  if (span$type != "elapsed" || span$n == 0 || !length(bound)) return(bound)
  width <- temporal_seconds(span)
  position <- findInterval(bound, values)
  left <- values[pmax(position, 1L)]
  right <- values[pmin(position + 1L, length(values))]
  nearest <- ifelse(bound - left <= right - bound, left, right)
  close <- abs(bound - nearest) <= elapsed_tolerance(bound, nearest, width, values[1L])
  bound[close] <- nearest[close]
  bound
}

# Only steps whose horizon can contain an observation are worth testing.
# Round the step limits outwards, then use the usual boundary checks.
elapsed_forecast_origins <- function(x, values, initial, step, gap, horizon) {
  start <- temporal_seconds(initial)
  stride <- temporal_seconds(step)
  delay <- temporal_seconds(gap)
  width <- temporal_seconds(horizon)
  distance <- values - values[1L] - start - delay
  last <- tail(distance, 1L) - width
  if (last < -elapsed_tolerance(values[1L], tail(values, 1L), width, start)) {
    return(x[FALSE])
  }
  if (values[1L] + (start + stride) <= values[1L] + start) {
    abort_naboer("The forecast `step` does not advance to a distinct instant.", "time")
  }
  lo <- pmax(0, floor((distance - width) / stride) - 1)
  hi <- pmin(ceiling(last / stride) + 1, ceiling(distance / stride) + 1)
  keep <- lo <= hi
  lo <- lo[keep]
  hi <- hi[keep]
  if (!length(lo)) return(x[FALSE])
  # Merge overlapping step ranges so repeated times never duplicate a fold.
  separate <- lo[-1L] > head(hi, -1L) + 1
  lo <- lo[c(TRUE, separate)]
  hi <- hi[c(separate, TRUE)]
  if (any(!is.finite(hi)) || sum(hi - lo + 1) > .Machine$integer.max) {
    abort_naboer("Too many forecast origins.")
  }
  k <- unlist(Map(seq.int, lo, hi), use.names = FALSE)
  origin <- temporal_add_seconds(x[1L], start + k * stride)
  adjusted <- forecast_boundary(temporal_numeric(origin), values, step)
  match_row <- match(adjusted, values)
  hit <- !is.na(match_row)
  origin[hit] <- x[match_row[hit]]
  if (any(diff(adjusted) <= 0)) {
    abort_naboer("The forecast `step` does not advance to a distinct instant.", "time")
  }
  end <- temporal_numeric(temporal_shift(temporal_shift(origin, gap), horizon))
  origin[forecast_boundary(end, values, horizon) <= tail(values, 1L)]
}

#' Construct rolling-origin forecasting folds
#'
#' The origin is the last time the model can use for training in this group.
#' Skip the gap, then score observations up to and including the end of the
#' horizon. Other groups can still supply later observations. Use a shared
#' origin for series you need to forecast at the same time.
#'
#' @inheritParams temporal_folds
#' @param within Use `"domain"` for a shared cut-off across related series.
#'   Counting observations or using `"key"` requires one series per domain.
#' @param initial Initial training span, measured from the first observation.
#'   Required unless `origins` is supplied.
#' @param horizon Positive span assessed after each gap.
#' @param step Positive distance between generated origins; defaults to horizon.
#' @param gap Nonnegative span between training and assessment; defaults to zero
#'   in the same units and type as `horizon`.
#' @param window `"expanding"` or `"sliding"` training window.
#' @param lookback Positive training span for sliding windows. Training includes
#'   observations strictly after `origin - lookback` and through the origin.
#' @param origins Optional explicit index values. Generated origins require a
#'   complete horizon within the observed range; explicit origins require at
#'   least one assessment and one training observation in each domain.
#' @return A `naboer_folds` object. Generated empty assessment windows are skipped.
#' @export
#' @examples
#' x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
#' f <- forecast_folds(x, index = time, initial = time_span(2),
#'   gap = time_span(1), horizon = time_span(1))
#' tibble::as_tibble(f)
#' analysis_indices(f, 1)
#' assessment_indices(f, 1)
forecast_folds <- function(data, initial = NULL, horizon, step = horizon,
                           gap = NULL, window = c("expanding", "sliding"),
                           lookback = NULL, origins = NULL, index = NULL,
                           key = NULL, .by = NULL, id = NULL, within = NULL) {
  window <- match.arg(window)
  temporal_check_span(horizon, "horizon", positive = TRUE)
  temporal_check_span(step, "step", positive = TRUE)
  if (is.null(gap)) {
    gap <- horizon
    gap$n <- 0
  }
  temporal_check_span(gap, "gap")
  if (is.null(origins)) {
    temporal_check_span(initial, "initial", positive = TRUE)
  } else if (!is.null(initial)) abort_naboer("Supply either `initial` or `origins`, not both.")
  if (window == "sliding") {
    temporal_check_span(lookback, "lookback", positive = TRUE)
  } else if (!is.null(lookback)) abort_naboer("`lookback` is only used for sliding windows.")
  spans <- Filter(Negate(is.null), list(initial, horizon, step, gap, lookback))
  count <- horizon$type == "count"
  if (any(vapply(spans, function(s) (s$type == "count") != count, logical(1)))) {
    abort_naboer("Forecast spans must all count observations or all measure time.")
  }
  ctx <- prepare_data(data,
    key = rlang::enquo(key), index = rlang::enquo(index),
    by = rlang::enquo(.by), id = rlang::enquo(id)
  )
  x <- temporal_check_index(ctx)
  # Forecasting defaults to shared origins across the independent domain.
  if (is.null(within)) within <- if (count) "key" else "domain"
  within <- match.arg(within, c("key", "domain"))
  if (identical(within, "key") && length(ctx$key) &&
    length(unique(group_ids(ctx$data, c(ctx$by, ctx$key)))) >
      length(unique(ctx$domains))) {
    abort_naboer(paste0(
      "`within = 'key'` forecasting requires one series per independent domain. ",
      "Use elapsed/calendar spans with `within = 'domain'` for shared cutoffs; ",
      "use `.by` to separate series only when they are independent."
    ))
  }
  domains <- temporal_domain_ids(ctx, within, count)
  if (count) temporal_unique_times(ctx, domains)
  if (!is.null(origins)) {
    origins <- temporal_normalize_index(origins)
    if (!temporal_compatible_origin(x, origins)) {
      abort_naboer("`origins` must have the same temporal index class as the data.")
    }
    if (!length(origins) || anyNA(origins) || any(!is.finite(as.numeric(origins)))) {
      abort_naboer("`origins` must contain finite nonmissing index values.")
    }
    if (anyDuplicated(origins)) abort_naboer("`origins` must be unique.")
    origins <- temporal_origin_zone(x, origins)
    origins <- sort(origins)
  }
  ord <- order(domains, x, seq_len(ctx$n))
  schedules <- list()
  for (positions in split(seq_along(ord), domains[ord])) {
    rows <- ord[positions]
    xx <- x[rows]
    values <- temporal_numeric(xx)
    n <- length(rows)
    explicit <- !is.null(origins)
    if (count) {
      if (explicit) {
        offsets <- match(origins, xx)
        if (anyNA(offsets)) abort_naboer("Count-based `origins` must occur in every selected series.")
      } else {
        last <- n - gap$n - horizon$n
        offsets <- if (initial$n <= last) seq(initial$n, last, by = step$n) else numeric()
      }
      origin <- xx[offsets]
      lower <- pmin(n, offsets + gap$n)
      upper <- pmin(n, offsets + gap$n + horizon$n)
      train_lo <- if (window == "expanding") rep.int(1, length(offsets)) else pmax(1, offsets - lookback$n + 1)
      train_hi <- offsets
    } else {
      if (explicit) {
        origin <- origins
      } else if (all(vapply(list(initial, step, gap, horizon), function(s) s$type == "elapsed", logical(1)))) {
        origin <- elapsed_forecast_origins(xx, values, initial, step, gap, horizon)
      } else {
        origin <- calendar_forecast_origins(xx, values, initial, step, gap, horizon)
      }
      if (!length(origin)) next
      gap_end <- temporal_shift(origin, gap)
      lower <- findInterval(forecast_boundary(temporal_numeric(gap_end), values, gap), values)
      end <- temporal_numeric(temporal_shift(gap_end, horizon))
      upper <- findInterval(forecast_boundary(end, values, horizon), values)
      train_hi <- findInterval(temporal_numeric(origin), values)
      train_lo <- if (window == "expanding") {
        rep.int(1, length(origin))
      } else {
        start <- temporal_numeric(temporal_shift(origin, lookback, -1))
        findInterval(forecast_boundary(start, values, lookback), values) + 1L
      }
    }
    valid <- upper > lower & train_hi >= train_lo
    if (explicit && any(!valid)) {
      abort_naboer("Each explicit origin must have nonempty training and assessment sets in every domain.")
    }
    if (!any(valid)) next
    offset <- positions[1L] - 1L
    schedules[[length(schedules) + 1L]] <- list(
      astart = offset + lower[valid] + 1L, aend = offset + upper[valid],
      tstart = offset + train_lo[valid], tend = offset + train_hi[valid],
      dstart = rep.int(positions[1L], sum(valid)),
      dend = rep.int(tail(positions, 1L), sum(valid)),
      domain = rep.int(domains[rows[1L]], sum(valid)), origin = origin[valid]
    )
  }
  if (!length(schedules)) abort_naboer("No forecast folds have nonempty training and assessment sets; reduce `initial`, `gap`, or `horizon`.")
  collect <- function(field) do.call(c, lapply(schedules, `[[`, field))
  new_folds(ctx, range_index(collect("astart"), collect("aend"), order = ord),
    temporal_complement_index(collect("tstart"), collect("tend"), collect("dstart"), collect("dend"), ord),
    spec = list(
      strategy = "forecast", window = window, initial = initial,
      horizon = horizon, gap = gap, step = step, lookback = lookback,
      origins = collect("origin"), domains = collect("domain"),
      within = within
    )
  )
}

temporal_complement_index <- function(start, end, domain_start, domain_end, order) {
  structure(
    list(
      start = as.integer(start), end = as.integer(end),
      domain_start = as.integer(domain_start), domain_end = as.integer(domain_end),
      order = as.integer(order)
    ),
    class = c("naboer_temporal_complement", "naboer_index")
  )
}

temporal_unique_times <- function(ctx, domains) {
  key_time <- data.frame(domain = domains, time = ctx$data[[ctx$index]])
  if (anyDuplicated(key_time)) {
    abort_naboer("Observation-count spans require unique index values within each series; resolve tied times first.")
  }
}
