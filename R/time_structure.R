# checks beep and day and derives which transitions the likelihood uses.
# has_prev[t] is 0 if the transition into row t is not modeled: always for
# t = 1 and, with rmv_overnight, for the first row of each day
.time_structure <- function(beep, day, n_t, rmv_overnight) {
  if (!is.null(beep)) {
    .check_time_index(beep, n_t, "beep")
  }
  if (!is.null(day)) {
    .check_time_index(day, n_t, "day")
    if (any(diff(day) < 0)) {
      stop("'day' must be non-decreasing. Sort the data by time.")
    }
  }

  if (!is.null(day) && !is.null(beep)) {
    same_day <- diff(day) == 0
    if (any(diff(beep)[same_day] <= 0)) {
      stop("'beep' must increase within each day.")
    }
    new_day <- c(TRUE, diff(day) > 0)
  } else if (!is.null(day)) {
    if (any(diff(day) == 0)) {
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
    new_day <- rep(TRUE, n_t)
  } else if (!is.null(beep)) {
    new_day <- c(TRUE, diff(beep) <= 0)
  } else {
    new_day <- c(TRUE, rep(FALSE, n_t - 1))
  }

  .warn_time_gaps(beep, day, new_day)

  has_prev <- c(0L, rep(1L, n_t - 1))
  if (isTRUE(rmv_overnight)) {
    has_prev[new_day] <- 0L
  }
  has_prev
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

# rows around a gap are treated as consecutive, so dropped rows bias the
# estimates. only warns, because beep numbers may skip on purpose
.warn_time_gaps <- function(beep, day, new_day) {
  rows <- seq_along(new_day)
  if (!is.null(beep)) {
    jump <- c(FALSE, diff(beep) > 1) & !new_day
    late_start <- new_day & beep > min(beep)
    # the first day may start at any beep
    late_start[1] <- FALSE
    # with day, beep numbers may run on across days instead of restarting
    if (!is.null(day) && !any(new_day[-1] & diff(beep) <= 0)) {
      late_start[] <- FALSE
    }
    if (any(jump)) {
      warning(
        "Within a day, 'beep' increases by more than 1 at row(s) ",
        .format_rows(rows[jump]), ". This suggests that rows of missed ",
        "beeps were dropped. The rows around such a gap are treated as ",
        "consecutive. Ignore this warning if the beep numbers skip on ",
        "purpose."
      )
    }
    if (any(late_start)) {
      warning(
        "The day(s) starting at row(s) ", .format_rows(rows[late_start]),
        " start above the smallest beep number (", min(beep), "). This ",
        "suggests that rows of the first beeps of these days were dropped. ",
        "Ignore this warning if the beep numbers skip on purpose."
      )
    }
  }
  if (!is.null(day) && is.null(beep)) {
    jump <- c(FALSE, diff(day) > 1)
    if (any(jump)) {
      warning(
        "'day' increases by more than 1 at row(s) ", .format_rows(rows[jump]),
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
