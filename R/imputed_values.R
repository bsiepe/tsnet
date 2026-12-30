#' Imputed Values of a GVAR Model
#'
#' @description Summarizes the posterior distribution of each missing value in
#'   the data of a model fitted with \code{\link{stan_gvar}}.
#'
#' @param fit A \code{tsnet_fit} object obtained from \code{\link{stan_gvar}}.
#' @param scale A string indicating the scale of the results. With
#'   \code{"original"}, they are in the units of the data passed to
#'   \code{\link{stan_gvar}}. With \code{"transformed"}, they are in the units
#'   of the model, in which each variable is centered and, unless
#'   \code{center_only = TRUE}, divided by its standard deviation.
#'   Default: \code{"original"}.
#'
#' @details The imputed values are part of the model, so their distribution
#'   accounts for the uncertainty of all other parameters. Filling the gaps in
#'   the data with the posterior means and analyzing the result as complete data
#'   ignores this uncertainty.
#'
#'   Missing values before the first complete row of the series are not imputed.
#'   With \code{rmv_overnight = TRUE}, this applies to each day, and days without
#'   a complete row are not imputed at all (see "Missing Data" in
#'   \code{\link{stan_gvar}}). These values are listed with \code{NA} in all
#'   summaries.
#'
#'   The draws of the imputed values have one column for each imputed value, in
#'   the same order as the rows of the result (skipping rows with \code{NA}), and
#'   are in the units of the model. To convert them to the original scale, each
#'   column needs the scale and center of its variable:
#'   \preformatted{
#' draws <- rstan::extract(fit$stan_fit, "Y_mis")$Y_mis
#' imputed <- subset(fit$arguments$missing, !is.na(index))
#' id <- imputed$variable_id
#' draws <- sweep(draws, 2, fit$arguments$scale[id], "*")
#' draws <- sweep(draws, 2, fit$arguments$center[id], "+")
#'   }
#'
#' @return A data frame with one row per missing value, sorted by time, and the
#'   columns \code{time} (row in the data), \code{variable} and
#'   \code{variable_id} (name and number of the column in the data),
#'   \code{mean} and \code{sd} (posterior mean and standard deviation), and
#'   \code{lower} and \code{upper} (2.5\% and 97.5\% posterior quantiles). It
#'   has no rows if the data were complete.
#'
#' @seealso \code{\link{stan_gvar}}
#'
#' @examples
#' \donttest{
#' data(ts_data)
#' example_data <- ts_data[1:100, 1:3]
#' # a single missing value and a missed beep
#' example_data[10, 2] <- NA
#' example_data[20, ] <- NA
#'
#' fit <- stan_gvar(example_data, n_chains = 2)
#' imputed_values(fit)
#' }
#'
#' @export
imputed_values <- function(fit, scale = c("original", "transformed")) {
  if (!inherits(fit, "tsnet_fit") || isTRUE(fit$arguments$prior_only)) {
    stop("'fit' must be a 'tsnet_fit' object that is not a prior-only fit.")
  }
  scale <- match.arg(scale)
  missing <- fit$arguments$missing
  if (is.null(missing)) {
    stop(
      "'fit' was created with a version of tsnet that does not support ",
      "missing values. Refit the model to use this function."
    )
  }

  not_available <- rep(NA_real_, nrow(missing))
  out <- data.frame(
    time = missing$time,
    variable = missing$variable,
    variable_id = missing$variable_id,
    mean = not_available,
    sd = not_available,
    lower = not_available,
    upper = not_available
  )
  imputed <- which(!is.na(missing$index))
  # without imputed values, the fit has no draws of Y_mis
  if (length(imputed) == 0) {
    return(out)
  }

  if (!"Y_mis" %in% .saved_pars(fit)) {
    stop(
      "The fit contains no draws of 'Y_mis'. Refit the model without excluding ",
      "'Y_mis' from the saved parameters."
    )
  }

  # one column per imputed value
  draws <- .extract_draws(fit, "Y_mis")[, missing$index[imputed], drop = FALSE]
  center <- 0
  scale_by <- 1
  if (scale == "original") {
    variable_id <- missing$variable_id[imputed]
    center <- fit$arguments$center[variable_id]
    scale_by <- fit$arguments$scale[variable_id]
  }
  quantiles <- apply(draws, 2, stats::quantile, probs = c(0.025, 0.975))
  out$mean[imputed] <- center + scale_by * colMeans(draws)
  out$sd[imputed] <- scale_by * apply(draws, 2, stats::sd)
  out$lower[imputed] <- center + scale_by * quantiles[1, ]
  out$upper[imputed] <- center + scale_by * quantiles[2, ]
  out
}
