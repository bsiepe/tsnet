# checks for fits that use the data. missing values (NA or NaN) are allowed,
# but each variable needs enough observed values to vary
.check_data <- function(data) {
  data <- as.matrix(data)
  # other data fail later with their own error
  if (!is.numeric(data) && !is.logical(data)) {
    return(invisible())
  }
  # is.infinite() is FALSE for NA and NaN
  infinite <- which(colSums(is.infinite(data)) > 0)
  if (length(infinite) > 0) {
    stop(
      "'data' must not contain infinite values. Affected column(s): ",
      paste(infinite, collapse = ", "), "."
    )
  }
  too_few <- which(colSums(!is.na(data)) < 2)
  if (length(too_few) > 0) {
    stop(
      "Each variable needs at least 2 observed values. Affected column(s): ",
      paste(too_few, collapse = ", "), "."
    )
  }
  constant <- which(.observed_sd(data) == 0)
  if (length(constant) > 0) {
    stop(
      "Each variable must vary over time. Constant column(s): ",
      paste(constant, collapse = ", "), "."
    )
  }
  invisible()
}

# the data in the units of the model: shifted by the observed means and,
# unless center_only, divided by the observed SDs. missing values stay NA.
# sd_in_model_units converts the priors, which are given for standardized
# variables, to the units of Y. these differ only with center_only
.model_data <- function(data, center_only, prior_only) {
  if (prior_only) {
    # the likelihood is skipped, so only the dimensions of the data matter.
    # this also allows constant or missing placeholder data
    return(list(
      Y = matrix(0, nrow(data), ncol(data), dimnames = dimnames(data)),
      center = NULL,
      scale = NULL,
      sd_in_model_units = rep(1, ncol(data))
    ))
  }
  center_only <- isTRUE(center_only)
  # scale() ignores missing values
  Y <- apply(data, MARGIN = 2, scale, center = TRUE, scale = !center_only)
  observed_sd <- .observed_sd(data)
  ones <- rep(1, ncol(data))
  list(
    Y = Y,
    center = colMeans(data, na.rm = TRUE),
    scale = if (center_only) ones else observed_sd,
    sd_in_model_units = if (center_only) observed_sd else ones
  )
}

# sd(na.rm = TRUE) can differ from sd() in the last digit for complete data,
# which would change the draws of a fit with a given seed
.observed_sd <- function(data) {
  apply(data, MARGIN = 2, function(x) stats::sd(x[!is.na(x)]))
}

# which rows the likelihood uses if values are missing. a stretch of rows
# starts at t = 1 and, with rmv_overnight, on each day (has_prev = 0). its
# first row is only a predictor, so missing values in it would need a prior.
# as in mlts, each stretch therefore starts at its first complete row. all
# later missing values are imputed, also those of completely missing rows
.modeled_rows <- function(Y, has_prev) {
  is_complete <- rowSums(is.na(Y)) == 0
  used <- rep(FALSE, nrow(Y))
  for (rows in split(seq_len(nrow(Y)), cumsum(has_prev == 0))) {
    complete <- rows[is_complete[rows]]
    if (length(complete) > 0) {
      used[complete[1]:max(rows)] <- TRUE
      has_prev[complete[1]] <- 0L
    }
  }
  has_prev[!used] <- 0L
  list(used = used, has_prev = has_prev)
}

.check_modeled_rows <- function(rows) {
  n_unused <- sum(!rows$used)
  if (n_unused == 0) {
    return(invisible())
  }
  if (!any(rows$has_prev == 1)) {
    stop(
      "'data' has too many missing values: no row without missing values is ",
      "followed by another row (of the same day with 'rmv_overnight = TRUE')."
    )
  }
  message(
    n_unused, " row(s) before the first complete row of the series (or of a ",
    "day with 'rmv_overnight = TRUE') are not used, and their missing values ",
    "are not imputed."
  )
}

# the model explains the values in rows with a modeled transition. a variable
# without variation in these rows has no information on its innovation
# variance, even if it varies in rows that are only predictors or not used
.check_outcomes <- function(data, has_prev) {
  outcomes <- as.matrix(data)[has_prev == 1, , drop = FALSE]
  n_values <- apply(outcomes, MARGIN = 2, function(x) {
    length(unique(x[!is.na(x)]))
  })
  too_few <- which(n_values < 2)
  if (length(too_few) > 0) {
    stop(
      "Each variable needs at least 2 different observed values in the rows ",
      "that the model predicts. Affected column(s): ",
      paste(too_few, collapse = ", "), ". The first complete row of the ",
      "series (or of each day with 'rmv_overnight = TRUE') is only used to ",
      "predict the next row, and rows before it are not used."
    )
  }
  invisible()
}

# one row per missing cell of Y, sorted by time and then by variable. index is
# the position in the parameter Y_mis of the stan models, or NA for cells in
# rows that are not used
.missing_cells <- function(Y, used) {
  cells <- which(is.na(Y), arr.ind = TRUE)
  cells <- cells[order(cells[, 1], cells[, 2]), , drop = FALSE]
  cnames <- colnames(Y)
  if (is.null(cnames)) {
    cnames <- paste0("V", seq_len(ncol(Y)))
  }
  time <- as.integer(cells[, 1])
  index <- cumsum(used[time])
  index[!used[time]] <- NA
  data.frame(
    time = time,
    variable = cnames[cells[, 2]],
    variable_id = as.integer(cells[, 2]),
    index = as.integer(index)
  )
}

# the fields of the stan data that describe the missing cells
.missing_stan_data <- function(missing) {
  modeled <- missing[!is.na(missing$index), ]
  # as.array() keeps the dimension of vectors with length 1, which rstan
  # would otherwise reject as scalars
  list(
    N_mis = nrow(modeled),
    mis_t = as.array(modeled$time),
    mis_k = as.array(modeled$variable_id)
  )
}

# fits from tsnet versions without support for missing values store nothing
.has_missing <- function(fit) {
  NROW(fit$arguments$missing) > 0
}
