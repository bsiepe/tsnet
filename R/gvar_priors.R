#' Specify Priors for a Bayesian GVAR Model
#'
#' @description Returns the default priors of \code{\link{stan_gvar}} for a
#'   model with \code{K} variables, optionally with some of them replaced.
#'   In contrast to passing an incomplete list to the \code{priors} argument of
#'   \code{\link{stan_gvar}}, misspelled names and priors with wrong
#'   dimensions result in an error.
#'
#' @param K Number of variables in the model.
#' @param ... Named priors that replace the defaults. Possible names are
#'   \code{prior_Beta_loc}, \code{prior_Beta_scale}, \code{prior_Mu_loc},
#'   \code{prior_Mu_scale}, \code{prior_Rho_loc}, \code{prior_Rho_scale},
#'   \code{prior_Rho_marginal}, \code{prior_S}, and \code{prior_Eta}. See
#'   the section on priors in \code{\link{stan_gvar}} for their meaning. For
#'   matrices of temporal coefficients, rows are outcomes and columns are
#'   lagged predictors. \code{prior_Mu_loc} and \code{prior_Mu_scale} are
#'   vectors with one element per variable.
#'
#' @return A named list of priors that can be passed to the \code{priors}
#'   argument of \code{\link{stan_gvar}}.
#'
#' @seealso \code{\link{stan_gvar}}, \code{\link{priors_from_fit}}
#'
#' @examples
#' # default priors for three variables
#' str(gvar_priors(K = 3))
#'
#' # informative prior on the autoregressive effects
#' gvar_priors(K = 3, prior_Beta_loc = diag(0.3, 3))$prior_Beta_loc
#'
#' @export
gvar_priors <- function(K, ...) {
  if (!.is_count(K) || K < 1) {
    stop("'K' must be a single positive integer.")
  }
  defaults <- .default_priors(K)
  overrides <- list(...)
  if (length(overrides) > 0 &&
    (is.null(names(overrides)) || any(names(overrides) == ""))) {
    stop("All priors have to be named.")
  }
  unknown <- .unknown_priors(overrides, K)
  if (length(unknown) > 0) {
    stop(
      "Unknown prior(s): ", paste(unknown, collapse = ", "),
      ". Possible names are: ", paste(names(defaults), collapse = ", "), "."
    )
  }
  priors <- utils::modifyList(defaults, overrides)
  .check_priors(priors, K)
  priors
}

.default_priors <- function(K) {
  list(
    prior_Beta_loc = matrix(rep(0, K * K), nrow = K, ncol = K),
    prior_Beta_scale = matrix(rep(0.5, K * K), nrow = K, ncol = K),
    prior_Mu_loc = rep(0, K),
    prior_Mu_scale = rep(1, K),
    prior_Rho_loc = matrix(rep(0.5, K * K), nrow = K, ncol = K),
    prior_Rho_scale = matrix(rep(2, K * K), nrow = K, ncol = K),
    prior_Rho_marginal = 0.25,
    prior_S = diag(K),
    prior_Eta = 1
  )
}

.unknown_priors <- function(priors, K) {
  setdiff(names(priors), c(names(.default_priors(K)), ""))
}

# Priors are given for standardized variables. With center_only, the
# model data keep their units, and sd holds the observed SDs in these units
# (1 otherwise): 
# Beta[i, j] scales with sd_i / sd_j, mu with sd_i, and the
# precision Theta with 1 / (sd_i sd_j). 
# If Theta is IW(nu, S) for standardized variables, it is 
# IW(nu, D^-1 S D^-1) with D = diag(sd) in
# model units, so the prior on the partial correlations does not change
.priors_in_model_units <- function(priors, sd) {
  beta_ratio <- outer(sd, sd, "/")
  utils::modifyList(priors, list(
    prior_Beta_loc = priors$prior_Beta_loc * beta_ratio,
    prior_Beta_scale = priors$prior_Beta_scale * beta_ratio,
    prior_Mu_loc = priors$prior_Mu_loc * sd,
    prior_Mu_scale = priors$prior_Mu_scale * sd,
    prior_S = priors$prior_S / outer(sd, sd),
    # not set by users: the prior on the log innovation SDs of the LKJ
    # models has location 0 for standardized variables
    prior_log_sd_loc = log(sd)
  ))
}

# Fits from tsnet 0.2.0 or earlier do not store sd_in_model_units. Their
# stored data are centered, and standardized unless center_only was used,
# so the SDs can be computed from them
.fit_sd_in_model_units <- function(fit) {
  args <- fit$arguments
  if (!is.null(args$sd_in_model_units)) {
    return(args$sd_in_model_units)
  }
  if (isTRUE(args$prior_only)) {
    return(rep(1, args$p))
  }
  if (!is.null(args$data)) {
    return(apply(args$data, MARGIN = 2, stats::sd))
  }
  stop(
    "This fit was created with an older version of tsnet and does not ",
    "contain its data, so the standard deviations needed to convert the ",
    "priors are unknown. Refit the model."
  )
}

# The priors in the units of the model data, as the fit passed them to Stan.
# Fits that store sd_in_model_units converted them all. Older fits used their
# priors on Beta as given; for them, only the priors on Beta and
# prior_log_sd_loc are guaranteed to match, which is all that rstan::gqs()
# and the summaries need: Stan reconstructs Beta from Beta_raw and its prior
# With autoscale = FALSE and center_only = TRUE, the priors are given in the
# units of the data. Only mu has to be shifted, because the model data are
# centered at the observed means: mu - center ~ N(loc - center, scale)
.priors_as_given <- function(priors, center) {
  utils::modifyList(priors, list(
    prior_Mu_loc = priors$prior_Mu_loc - center,
    prior_log_sd_loc = rep(0, length(center))
  ))
}

.fit_model_priors <- function(fit) {
  args <- fit$arguments
  if (isFALSE(args$autoscale)) {
    # prior-only fits store no center, their model data are 0
    center <- if (is.null(args$center)) rep(0, args$p) else args$center
    return(.priors_as_given(args$priors, center))
  }
  if (!is.null(args$sd_in_model_units)) {
    return(.priors_in_model_units(args$priors, args$sd_in_model_units))
  }
  # older fits had no prior_log_sd_loc, which is 0 for unconverted priors
  utils::modifyList(args$priors, list(prior_log_sd_loc = rep(0, args$p)))
}

# default priors whose scale is meant for standardized variables
.warn_unscaled_defaults <- function(priors, K, cov_prior) {
  scale_dependent <- c("prior_Beta_scale", "prior_Mu_loc", "prior_Mu_scale")
  if (cov_prior == "IW") {
    scale_dependent <- c(scale_dependent, "prior_S")
  }
  # compared by value: gvar_priors() returns all priors, set or not
  defaults <- .default_priors(K)
  is_default <- vapply(scale_dependent, function(nm) {
    isTRUE(all.equal(unname(priors[[nm]]), unname(defaults[[nm]])))
  }, logical(1))
  if (any(is_default)) {
    warning(
      "With 'autoscale = FALSE', the priors are used in the units of the ",
      "data, but these are equal to the defaults, which are meant for ",
      "standardized variables: ",
      paste(scale_dependent[is_default], collapse = ", "),
      ". Consider setting them."
    )
  }
}

# a beta shape parameter below 1 puts a pole at a partial correlation of -1 or 1
.unbounded_rho_prior <- function(priors) {
  loc <- priors$prior_Rho_loc
  shape <- pmin(loc, 1 - loc) * priors$prior_Rho_scale
  any(shape[upper.tri(shape)] < 1)
}

# mirrors the constraints of the stan data blocks and prior densities
.check_priors <- function(priors, K) {
  mat_names <- c(
    "prior_Beta_loc", "prior_Beta_scale", "prior_Rho_loc", "prior_Rho_scale",
    "prior_S"
  )
  for (nm in mat_names) {
    x <- priors[[nm]]
    if (!is.matrix(x) || !is.numeric(x) || !all(dim(x) == K) ||
      !all(is.finite(x))) {
      stop("'", nm, "' must be a finite numeric ", K, " x ", K, " matrix.")
    }
  }
  for (nm in c("prior_Mu_loc", "prior_Mu_scale")) {
    x <- priors[[nm]]
    # a matrix would keep its dimensions in the stan data
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != K ||
      !all(is.finite(x))) {
      stop("'", nm, "' must be a finite numeric vector of length ", K, ".")
    }
  }
  for (nm in c("prior_Rho_marginal", "prior_Eta")) {
    x <- priors[[nm]]
    if (!is.numeric(x) || length(x) != 1 || is.na(x)) {
      stop("'", nm, "' must be a single number.")
    }
  }
  # a scale of zero fixes a temporal coefficient at its location
  if (any(priors$prior_Beta_scale < 0)) {
    stop("'prior_Beta_scale' must not be negative.")
  }
  if (any(priors$prior_Mu_scale <= 0)) {
    stop("'prior_Mu_scale' must be positive.")
  }
  # the models only use the upper triangle of the matrices for Rho
  upper <- upper.tri(diag(K))
  if (any(priors$prior_Rho_scale[upper] <= 0)) {
    stop("'prior_Rho_scale' must be positive.")
  }
  rho_loc <- priors$prior_Rho_loc[upper]
  if (any(rho_loc <= 0 | rho_loc >= 1)) {
    stop("'prior_Rho_loc' must be between 0 and 1.")
  }
  if (priors$prior_Rho_marginal <= 0 || priors$prior_Rho_marginal > 0.5) {
    stop("'prior_Rho_marginal' must be larger than 0 and at most 0.5.")
  }
  if (priors$prior_Eta < 1 || priors$prior_Eta != round(priors$prior_Eta)) {
    stop("'prior_Eta' must be a positive integer.")
  }
  s_ok <- isSymmetric(unname(priors$prior_S)) &&
    !is.null(tryCatch(chol(priors$prior_S), error = \(e) NULL))
  if (!s_ok) {
    stop("'prior_S' must be a symmetric positive definite matrix.")
  }
  invisible(priors)
}


#' Use the Posterior of a Fitted Model as Prior for the Temporal Effects
#'
#' @description Summarizes the posterior distribution of the temporal
#'   coefficients of a model fitted with \code{\link{stan_gvar}} by its means
#'   and standard deviations, in the format required for the \code{priors}
#'   argument of \code{\link{stan_gvar}}. This can be used to update a model
#'   with new data from the same person, or to inform the analysis of one
#'   data set with the results of another. Only priors for the temporal
#'   coefficients are returned; priors for the contemporaneous network are
#'   not supported.
#'
#' @param fit A \code{tsnet_fit} object obtained from
#'   \code{\link{stan_gvar}}.
#' @param inflate A positive number by which the posterior standard
#'   deviations are multiplied. Values larger than 1 make the resulting prior
#'   less informative. Default: \code{1}.
#' @param min_scale Lower bound for the resulting prior standard deviations.
#'   Default: \code{0.05}.
#'
#' @details The independent normal priors used by \code{\link{stan_gvar}}
#'   ignore posterior correlations between coefficients and deviations of the
#'   posterior from normality. Like all priors of \code{\link{stan_gvar}},
#'   the returned priors refer to standardized variables. For fits with
#'   \code{center_only = TRUE}, the posterior is converted accordingly. For
#'   fits with \code{autoscale = FALSE}, the returned priors are in the units
#'   of the data, for use with \code{autoscale = FALSE} again.
#'
#' @return A list with the matrices \code{prior_Beta_loc} and
#'   \code{prior_Beta_scale}. Rows are outcomes and columns are lagged
#'   predictors, as expected by \code{\link{stan_gvar}}. Note that this is the
#'   transpose of the \code{beta_mu} matrix returned by
#'   \code{\link{stan_fit_convert}}.
#'
#' @seealso \code{\link{gvar_priors}}, \code{\link{stan_gvar}}
#'
#' @examples
#' \donttest{
#' data(ts_data)
#' fit_1 <- stan_gvar(ts_data[1:100, 1:3],
#'   cov_prior = "IW",
#'   n_chains = 2
#' )
#' new_priors <- priors_from_fit(fit_1, inflate = 2)
#' fit_2 <- stan_gvar(ts_data[101:200, 1:3],
#'   priors = new_priors,
#'   cov_prior = "IW",
#'   n_chains = 2
#' )
#' }
#'
#' @export
priors_from_fit <- function(fit, inflate = 1, min_scale = 0.05) {
  if (!inherits(fit, "tsnet_fit")) {
    stop("'fit' must be a 'tsnet_fit' object obtained from stan_gvar().")
  }
  if (!is.numeric(inflate) || length(inflate) != 1 || !isTRUE(inflate > 0)) {
    stop("'inflate' must be a single positive number.")
  }
  if (!is.numeric(min_scale) || length(min_scale) != 1 ||
    !isTRUE(min_scale > 0)) {
    stop("'min_scale' must be a single positive number.")
  }
  # back to the units in which the priors of the fit were given:
  # standardized variables, or the units of the data with autoscale = FALSE
  sd <- if (isFALSE(fit$arguments$autoscale)) {
    rep(1, fit$arguments$p)
  } else {
    .fit_sd_in_model_units(fit)
  }
  beta_ratio <- outer(sd, sd, "/")
  beta_draws <- .extract_draws(fit, "Beta")
  loc <- apply(beta_draws, c(2, 3), mean) / beta_ratio
  scale <- apply(beta_draws, c(2, 3), stats::sd) / beta_ratio
  scale <- pmax(scale * inflate, min_scale)
  cnames <- fit$arguments$cnames
  dimnames(loc) <- dimnames(scale) <- list(cnames, cnames)
  list(prior_Beta_loc = loc, prior_Beta_scale = scale)
}
