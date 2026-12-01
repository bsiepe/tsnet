# which transitions the likelihood uses: has_prev[t] is 0 if the transition
# into row t is not modeled. that is always the case for t = 1 and, with
# rmv_overnight, for the first row of each day
.time_structure <- function(beep, day, n_t, rmv_overnight) {
  .check_beep_day(beep, day, n_t, rmv_overnight)
  day_start <- .day_starts(beep, day, n_t)
  .warn_time_gaps(beep, day, day_start)

  has_prev <- rep(1L, n_t)
  has_prev[1] <- 0L
  if (isTRUE(rmv_overnight)) {
    has_prev[day_start] <- 0L
  }
  has_prev
}

.check_beep_day <- function(beep, day, n_t, rmv_overnight) {
  if (!is.null(beep)) {
    .check_time_index(beep, n_t, "beep")
  }
  if (is.null(day)) {
    return(invisible())
  }
  .check_time_index(day, n_t, "day")
  if (any(diff(day) < 0)) {
    stop("'day' must be non-decreasing. Sort the data by time.")
  }
  same_day <- diff(day) == 0
  if (!is.null(beep)) {
    if (any(diff(beep)[same_day] <= 0)) {
      stop("'beep' must increase within each day.")
    }
    return(invisible())
  }
  # day without beep: one observation per day
  if (any(same_day)) {
    stop(
      "Each value of 'day' may occur only once if 'beep' is not given. ",
      "For several observations per day, also pass 'beep'."
    )
  }
  if (isTRUE(rmv_overnight)) {
    stop(
      "With one observation per day, every transition is overnight, so ",
      "'rmv_overnight = TRUE' would remove all of them. Use ",
      "'rmv_overnight = FALSE'."
    )
  }
}

.check_time_index <- function(x, n_t, name) {
  if (!is.numeric(x) || length(x) != n_t || anyNA(x) ||
    any(!is.finite(x)) || any(x != round(x))) {
    stop(
      "'", name, "' must be a vector of integers without missing values ",
      "and with one element per row of 'data'."
    )
  }
}

# TRUE for the first row of each day. a new day starts where day increases
# or, without day, where the beep number does not increase
.day_starts <- function(beep, day, n_t) {
  if (!is.null(day)) {
    return(c(TRUE, diff(day) > 0))
  }
  if (!is.null(beep)) {
    return(c(TRUE, diff(beep) <= 0))
  }
  c(TRUE, rep(FALSE, n_t - 1))
}

# rows around a gap are treated as consecutive, so dropped rows bias the
# estimates. only warns, because beep numbers may skip on purpose
.warn_time_gaps <- function(beep, day, day_start) {
  if (!is.null(beep)) {
    prev_beep <- c(NA, beep[-length(beep)])

    # rows after a skipped beep within a day
    skipped <- which(!day_start & beep - prev_beep > 1)
    if (length(skipped) > 0) {
      warning(
        "Within a day, 'beep' increases by more than 1 at row(s) ",
        .format_rows(skipped), ". This suggests that rows of missed ",
        "beeps were dropped. The rows around such a gap are treated as ",
        "consecutive. Ignore this warning if the beep numbers skip on ",
        "purpose."
      )
    }

    # days after the first whose first beep is above the smallest beep
    # number. only checked if beep numbers restart each day: with day, they
    # may also run on across the study
    restarts_daily <- any(day_start & beep <= prev_beep, na.rm = TRUE)
    late_start <- which(day_start & beep > min(beep))
    late_start <- setdiff(late_start, 1)
    if (restarts_daily && length(late_start) > 0) {
      warning(
        "The day(s) starting at row(s) ", .format_rows(late_start),
        " start above the smallest beep number (", min(beep), "). This ",
        "suggests that rows of the first beeps of these days were dropped. ",
        "Ignore this warning if the beep numbers skip on purpose."
      )
    }
  } else if (!is.null(day)) {
    # rows after a skipped day, for one observation per day
    skipped <- which(c(FALSE, diff(day) > 1))
    if (length(skipped) > 0) {
      warning(
        "'day' increases by more than 1 at row(s) ", .format_rows(skipped),
        ". This suggests that rows of missed days were dropped. The rows ",
        "around such a gap are treated as consecutive."
      )
    }
  }
}

.format_rows <- function(rows, n_max = 5) {
  out <- paste(utils::head(rows, n_max), collapse = ", ")
  if (length(rows) > n_max) {
    out <- paste0(out, ", ... (", length(rows), " in total)")
  }
  out
}

# fits from tsnet 0.2.0 or earlier do not store has_prev; their _beep models
# skipped transitions into the smallest beep number
.fit_has_prev <- function(fit) {
  if (!is.null(fit$arguments$has_prev)) {
    return(fit$arguments$has_prev)
  }
  beep <- eval(fit$arguments$fn_args$beep)
  if (is.null(beep)) {
    beep <- seq_len(fit$arguments$n_t)
  }
  has_prev <- as.integer(beep > min(beep))
  has_prev[1] <- 0L
  has_prev
}
