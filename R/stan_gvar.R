#' Fit Bayesian Graphical Vector Autoregressive (GVAR) Models with Stan
#'
#' @description This function fits a Bayesian GVAR model to the provided data
#'   using Stan. The estimation procedure is described further in Siepe, Kloft &
#'   Heck (2023) <doi:10.31234/osf.io/uwfjc>. The current implementation allows
#'   for a normal prior on the temporal effects and either an Inverse Wishart or
#'   an LKJ prior on the contemporaneous effects. \code{rstan} is used as a backend
#'   for fitting the model in Stan. Data should be provided in long format, where
#'   the columns represent the variables and the rows represent the time points.
#'   Data are automatically z-scaled for estimation. Missing values are imputed
#'   during estimation.
#'
#' @param data A data frame or matrix containing the time series data of a
#'   single subject. The data should be in long format,  where the columns
#'   represent the variables and the rows represent the time points. See the
#'   example data \code{\link{ts_data}} for the correct format. Missing values
#'   are coded as \code{NA}, and missed beeps are included as rows of
#'   \code{NA} (see "Missing Data" in Details).
#' @param beep A vector of beeps with length of \code{nrow(data)}. The beep indicator
#'   can be used to remove overnight effects from the last beep of a day to the
#'   first beep of the next day. This should be a vector of integers that
#'   increases within each day. Without \code{day}, a new day starts
#'   wherever the beep number does not increase. If left empty, the function
#'   will assume that there are no overnight effects to remove. See Details
#'   for gaps in the beep numbers.
#' @param priors A list of prior distributions for the model parameters. This
#'   should be a named list, with names corresponding to the parameter names and
#'   values corresponding to the prior distributions. The following priors can
#'   be specified:
#'   \itemize{
#'   \item \code{prior_Beta_loc} A matrix of the same dimensions as the beta matrix
#'   `B` containing the mean of the prior distribution for the beta coefficients.
#'   \item \code{prior_Beta_scale} A matrix of the same dimensions as the beta matrix
#'   `B` containing the standard deviation of the prior distribution for the beta
#'   coefficients.}
#'
#' @param method A string indicating the method to use for fitting the model.
#'   Options are "sampling" (for MCMC estimation) or "variational" (for
#'   variational inference). We currently recommend only using MCMC estimation.
#'   Variational inference can underestimate posterior standard deviations.
#'   Default: \code{"sampling"}.
#' @param cov_prior A string indicating the prior distribution to use for the
#'   covariance matrix. Options are "LKJ" or "IW" (Inverse-Wishart). Default: \code{"IW"}.
#' @param rmv_overnight A logical indicating whether to remove overnight
#'   effects. Default is \code{FALSE}. If `TRUE`, the function will remove overnight
#'   effects from the last beep of a day to the first beep of the next day.
#'   This requires the \code{beep} argument to be specified. Days are
#'   defined by \code{day} if given, and otherwise by \code{beep}.
#' @param iter_sampling An integer specifying the number of iterations for the
#'   sampling method. Default is \code{500}.
#' @param iter_warmup An integer specifying the number of warmup iterations for
#'   the sampling method. Default is \code{500}.
#' @param n_chains An integer specifying the number of chains for the sampling
#'   method. Default is 4. If variational inference is used, the number of
#'   iterations is calculated as \code{iter_sampling}*\code{n_chains}.
#' @param n_cores An integer specifying the number of cores to use for parallel
#'   computation. Default is \code{1}. \code{rstan} is used for parallel computation.
#' @param center_only A logical indicating whether to only center (and not
#'   scale) the data. Default is \code{FALSE}, which z-standardizes each
#'   variable with its sample mean and standard deviation, so that the
#'   temporal coefficients are standardized coefficients. With
#'   \code{center_only = TRUE}, the coefficients are in the original units of
#'   the data. In both cases, the priors refer to standardized variables (see
#'   "Units of the priors" in Details).
#' @param return_all A logical indicating whether to return all model inputs, including
#' the data and prior objects. Default is \code{TRUE}.
#' @param ahead An integer specifying the forecast horizon. Default is \code{0}. If `ahead` is
#'  greater than 0, the function will return posterior predictive forecasts for the specified number of time points.
#'  This functionality is experimental and may not work as expected. It is not
#'  available for data with missing values.
#' @param ... Additional arguments passed to the \code{\link[rstan:sampling]{rstan::sampling}} or
#'   \code{\link[rstan:vb]{rstan::vb}}  function.
#' @param prior_only A logical indicating whether to sample from the prior
#'   distribution only, ignoring the likelihood of the data. Default is
#'   \code{FALSE}. The data are still required to determine the number and
#'   names of the variables and the number of time points, but their values
#'   are not used, so that placeholder data such as
#'   \code{matrix(0, 100, 3)} can be passed. The resulting draws can be used
#'   to inspect the
#'   priors (e.g., with \code{\link{posterior_plot}}) and, together with
#'   \code{\link{simulate.tsnet_fit}}, for prior predictive simulation. Only
#'   available for \code{method = "sampling"} and \code{ahead = 0}.
#' @param day An optional vector of integer day numbers with length of
#'   \code{nrow(data)}, sorted in time. Together with \code{beep}, it defines
#'   where a new day starts, which is unambiguous even if beeps at the end or
#'   start of a day are missing. Without \code{beep}, each row is one day
#'   (e.g., a daily diary), and \code{rmv_overnight} has to be \code{FALSE}.
#'   Default: \code{NULL}.
#' @param autoscale A logical indicating whether the priors are given for
#'   standardized variables and converted to the units of the data with
#'   their observed standard deviations (\code{TRUE}, the default), or given
#'   in the units of the data and used as given (\code{FALSE}). \code{FALSE}
#'   requires \code{center_only = TRUE}. See "Units of the priors" in
#'   Details.
#'
#' @details \bold{General Information}
#'
#'   In a Graphical Vector Autoregressive (GVAR) model of lag 1, each variable
#'   is regressed on itself and all other variables at the previous timepoint to
#'   obtain estimates of the temporal association between variables
#'   (encapsulated in the beta matrix). This is the "Vector Autoregressive" part
#'   of the model. Additionally, the innovation structure at each time point
#'   (which resembles the residuals) is modeled to obtain estimates of the
#'   contemporaneous associations between all variables (controlling for the
#'   lagged effects). This is typically represented in the partial correlation
#'   (pcor) matrix. If the model is represented and interpreted as a network,
#'   variables are called
#' \emph{nodes}, \emph{edges} represent the statistical association between the nodes, and
#' \emph{edge weights} quantify the strength of these associations.
#'
#'   \bold{Model}
#'
#'   Let \eqn{Y} be a matrix with \eqn{n} rows and \eqn{p} columns, where \eqn{n_t} is the
#'   number of time points and \eqn{p} is the number of variables. The GVAR model is
#'   given by the following equations: \deqn{Y_t = \mu + B (Y_{t-1} - \mu) + \zeta_t}
#'   \deqn{\zeta_t \sim  N(0, \Sigma)} where \eqn{\mu} is a vector of
#'   process means, around which the variables fluctuate, \eqn{B} is a
#'   \eqn{p \times p} matrix of VAR
#'   coefficients between variables \eqn{i} and \eqn{j} (\eqn{\beta_{ij}}), \eqn{\zeta_t} contains the
#'   innovations at time point \eqn{t}, and \eqn{\Sigma} is a \eqn{p \times p} covariance matrix.
#'   The inverse of \eqn{\Sigma} is the precision matrix, which is used to obtain the
#'   partial correlations between variables (\eqn{\rho_{ij}}). The model setup is
#'   explained in more detail in Siepe, Kloft & Heck (2023)
#'   <doi:10.31234/osf.io/uwfjc>.
#'
#'   The data are shifted by the observed mean of each variable (and scaled
#'   by its observed standard deviation unless \code{center_only = TRUE})
#'   before fitting. The process means \eqn{\mu} are estimated on this scale,
#'   so their uncertainty is taken into account in the other parameters.
#'   Strictly, \eqn{\mu} is the value the process returns to; it is the
#'   long-run mean only if \eqn{B} is stationary (see
#'   \code{\link{check_eigen}}). Versions up to 0.2.0 did not estimate
#'   \eqn{\mu} and treated the observed means as the process means instead.
#'
#'   \bold{Time Structure}
#'
#'   Consecutive rows of \code{data} are treated as consecutive time points.
#'   If rows of missed beeps or days were dropped, the rows around the gap
#'   are nevertheless treated as one time step apart. To avoid this, include
#'   missed beeps or days as rows of \code{NA}. If \code{beep} or
#'   \code{day} suggest gaps, a warning is given: if the beep number
#'   increases by more than 1 within a day, if a day other than the first
#'   starts above the smallest beep number, or, without \code{beep}, if
#'   \code{day} increases by more than 1. The warnings can be ignored if the
#'   beep numbers skip on purpose. With \code{rmv_overnight = TRUE}, the
#'   transitions into the first row of each day are not modeled.
#'
#'   \bold{Missing Data}
#'
#'   Missing values are parameters of the model (\code{Y_mis}) and are
#'   estimated together with the other parameters, both for single missing
#'   values and for completely missed beeps. Their uncertainty carries over to
#'   all other parameters. This assumes that values are missing at random:
#'   missingness may depend on observed values, but not on the missing values
#'   themselves. Rows with missing values still need a value for \code{beep}
#'   and \code{day}, if these are used. Models with missing values take longer
#'   to sample.
#'
#'   The first row of the series is only used to predict the second one. If it
#'   is incomplete, the model starts at the first complete row. Earlier rows
#'   are not modeled or imputed; their observed values only enter the means and
#'   standard deviations used to standardize the data. With
#'   \code{rmv_overnight = TRUE}, this applies to each day: a missed first beep
#'   of a day is not imputed, days without a complete row are not used, and
#'   variables that are measured only once per day result in an error.
#'
#'   With \code{rmv_overnight = FALSE}, nights can be modeled as several
#'   unobserved time points by adding rows of \code{NA} between days, as many
#'   as beeps would fit into the night. If \code{beep} and \code{day} are used,
#'   these rows continue the beep numbers of the previous day (e.g., 7, 8, and 9
#'   after beep 6). This assumes that the process continues overnight as during
#'   the day.
#'
#'   The draws of the missing values can be obtained with
#'   \code{rstan::extract(fit$stan_fit, "Y_mis")}. Each row of
#'   \code{fit$arguments$missing} describes one missing value, and
#'   \code{index} is its column in these draws. To return to the original scale,
#'   multiply the draws by \code{fit$arguments$scale[variable_id]} and add
#'   \code{fit$arguments$center[variable_id]}.
#'
#'   \bold{Prior Setup}
#'
#'   For the \eqn{p \times p} temporal matrix B (containing the \eqn{\beta} coefficients), we use
#'   a normal prior distribution on each individual parameter: \deqn{\beta_{ij}
#'   \sim N(PriorBetaLoc_{ij}, PriorBetaScale_{ij})} where \code{PriorBetaLoc} is the
#'   mean of the prior distribution and \code{PriorBetaScale} is the standard
#'   deviation of the prior distribution. The default prior is a weakly
#'   informative normal distribution with mean 0 and standard deviation 0.5. The
#'   user can specify a different prior distribution by a matrix
#'   \code{prior_Beta_loc} and a matrix \code{prior_Beta_scale} with the same dimensions
#'   as \eqn{B}.
#'
#'   For the process means, we use a normal prior on each element:
#'   \deqn{\mu_i \sim N(PriorMuLoc_i, PriorMuScale_i)} given by the vectors
#'   \code{prior_Mu_loc} (default 0, the observed mean) and
#'   \code{prior_Mu_scale} (default 1, one observed standard deviation; with
#'   \code{autoscale = FALSE}, both in the units of the data, see below).
#'
#'   \emph{Units of the priors.} All priors refer to standardized variables.
#'   With \code{center_only = TRUE}, the data keep their original units, and
#'   the priors are converted with the observed standard deviations, similar
#'   to the autoscaling of priors in rstanarm: location and scale of
#'   \eqn{\beta_{ij}} are multiplied by \eqn{sd_i / sd_j}, those of
#'   \eqn{\mu_i} by \eqn{sd_i}, \code{prior_S} is rescaled such that the
#'   prior on the partial correlations does not change, and with
#'   \code{cov_prior = "LKJ"}, the Student-t prior on the log innovation
#'   standard deviations is shifted by \eqn{\log(sd_i)}. The scale of the
#'   priors thus depends on the observed standard deviations, as with the
#'   default standardization. Prior-only fits use the values as given.
#'
#'   With \code{autoscale = FALSE} (only together with
#'   \code{center_only = TRUE}), the priors do not depend on the data. All
#'   priors are given in the units of the data and used as given, with
#'   \code{prior_Mu_loc} as a value of the variable (e.g., 50 on a scale from
#'   0 to 100), and the Student-t prior on the log innovation standard
#'   deviations of the LKJ models centered at 0 (its scale of 2 cannot be
#'   changed, so for variables with standard deviations far from 1, the LKJ
#'   prior is less suited than the IW prior). The default priors are meant
#'   for standardized variables, so priors should then be set for the units
#'   of the data. A warning lists the defaults that were not replaced.
#'
#'
#'   Both a Lewandowski-Kurowicka-Joe (LKJ) and an Inverse-Wishart (IW)
#'   distribution can be used as a prior for the contemporaneous network.
#'   However, the LKJ prior does not allow for direct specifications of priors
#'   on the partial correlations. We implemented a workaround to enable priors
#'   on specific partial correlations (described below). We consider this
#'   feature experimental would advise users wishing to implement edge-specific
#'   priors in the contemporaneous network to preferentially use IW priors.
#'
#'   The LKJ prior is a distribution on the correlation matrix, which is
#'   parameterized by the shape parameter \eqn{\eta}. To enable edge-specific priors
#'   on the partial correlations, we use the workaround of a "joint" prior
#'   that, in addition to the LKJ on the correlation matrix itself, allows for
#'   an additional beta prior on each of the partial correlations. We first
#'   assigned an uninformed LKJ prior to the Cholesky factor decomposition of
#'   the correlation matrix of innovations: \deqn{\Omega_L \sim
#'   LKJ-Cholesky(\eta)}
#'   For \eqn{\eta = 1}, this implies a symmetric marginal
#'   scaled beta distribution on the zero-order correlations \eqn{\omega_{ij}}.
#'   \deqn{(\omega_{ij}+1)/2 \sim Beta(p/2, p/2)}
#'   We can then obtain the covariance matrix and,
#'   subsequently, the precision matrix (see Siepe, Kloft & Heck, 2023,
#'   for details).
#'   The second part of the prior is a beta prior on each partial correlation
#'   \eqn{\rho_{ij}} (obtained from the off-diagonal elements of the precision matrix).
#'   This prior was assigned by transforming the partial correlations to the
#'   interval of \eqn{[0,1]} and then assigning a beta prior in the
#'   mean-precision parameterization (\code{beta_proportion} in Stan):
#'   \deqn{(\rho_{ij}+1)/2 \sim Beta(\mu_{ij} \kappa_{ij},
#'   (1 - \mu_{ij}) \kappa_{ij})}
#'   where \eqn{\mu_{ij}} is given by \code{prior_Rho_loc} and
#'   \eqn{\kappa_{ij}} by \code{prior_Rho_scale}. A location of 0.5 centers
#'   the beta prior at a partial correlation of 0. Note that
#'   \code{prior_Rho_scale} is a precision and not a variance or standard
#'   deviation: larger values lead to a more concentrated prior. A value of
#'   2 (with a location of 0.5), which is the default, corresponds to a
#'   uniform beta prior. In this case the partial correlations marginally
#'   follow \eqn{(\rho_{ij}+1)/2 \sim Beta(\eta, \eta)}, which is uniform
#'   for the default of \eqn{\eta = 1}. Beta priors with a shape parameter
#'   below 1 (i.e., \eqn{\mu_{ij} \kappa_{ij} < 1} or
#'   \eqn{(1 - \mu_{ij}) \kappa_{ij} < 1}) are U-shaped and unbounded at
#'   partial correlations of -1 or 1. They favor very strong partial
#'   correlations, and sampling from such a prior without data
#'   (\code{prior_only = TRUE}) is unreliable. Note that versions up to
#'   0.2.0 used a default of \eqn{\sqrt{0.5}}, which is such a prior
#'   (\eqn{Beta(0.354, 0.354)}); set \code{prior_Rho_scale} to this value
#'   to reproduce earlier results.
#'   The user can specify a different prior distribution by a matrix
#'   \code{prior_Rho_loc} and a matrix \code{prior_Rho_scale} with the same dimensions as
#'   the partial correlation matrix, of which only the upper triangle is
#'   used. Additionally, the user can change \eqn{\eta}
#'   via the \code{prior_Eta} parameter, which has to be a positive integer.
#'
#'   With \code{cov_prior = "IW"}, an Inverse-Wishart prior is placed on the
#'   precision matrix of the innovations, \eqn{\Theta = \Sigma^{-1}}:
#'   \deqn{\Theta \sim IW(\nu, S)}
#'   where \eqn{\nu} is the degrees of freedom and \eqn{S} is the scale matrix.
#'   This is equivalent to a Wishart prior on the innovation covariance
#'   matrix, \eqn{\Sigma \sim W(\nu, S^{-1})}. The degrees of freedom are
#'   \deqn{\nu = \delta + p - 1}
#'   where \eqn{\delta} is defined as \eqn{v_{\rho}^{-1}-1} and \eqn{v_{\rho}}
#'   is the value of \code{prior_Rho_marginal}. For the scale matrix \eqn{S},
#'   we use the identity matrix \eqn{I_p} of order \eqn{p} by default. In this
#'   case, the partial correlations marginally follow
#'   \eqn{(\rho_{ij}+1)/2 \sim Beta(\delta/2, \delta/2)}, which has a variance
#'   of \eqn{1/(\delta+1) = v_{\rho}} on the scale of the partial
#'   correlations. \code{prior_Rho_marginal} is therefore the prior variance
#'   of the partial correlations, and its square root is their prior standard
#'   deviation. The default value of 0.25 (\eqn{\delta = 3}) corresponds to a
#'   prior standard deviation of 0.5. Values have to be larger than 0 and at
#'   most 0.5.
#'   Additionally, the user can specify a \code{prior_S} parameter to set a different
#'   scale matrix, which also refers to standardized variables (see "Units
#'   of the priors" above).
#'
#'   \bold{Sampling}
#'   The model can be fitted using either MCMC sampling or variational
#'   inference via \code{rstan}. Per default, the model is fitted using the Stan
#'   Hamiltonian Monte Carlo (HMC) No U-Turn (NUTS) sampler with 4 chains,
#'   500 warmup iterations and 500 sampling iterations. We use a default
#'   target average acceptance probability \code{adapt_delta} of 0.8. As the output
#'   is returned as a standard \code{stanfit} object, the user can use the
#'   \code{rstan} package to extract and analyze the results and obtain convergence
#'   diagnostics.
#'
#'
#'
#' @return A \code{tsnet_fit} object in list format. The object contains the
#'  following elements:
#'  \item{stan_fit}{A stanfit object containing the fitted model.}
#'  \item{arguments}{The number of variables "p", the number of time points "n_t", the column names "cnames", and the arguments used in the function call. "center" and "scale" contain the means and standard deviations of the observed values used to standardize the data (standard deviations of 1 if \code{center_only = TRUE}, both \code{NULL} for prior-only fits). "sd_in_model_units" contains the observed standard deviations in the units of the model data (1 unless \code{center_only = TRUE}), which are used to convert the priors, and "autoscale" whether they were. "beep" and "day" contain the corresponding arguments, and "has_prev" indicates for each row whether the transition into it is modeled (0 for the first row and, with \code{rmv_overnight = TRUE}, for the first row of each day, as well as for rows that are not used because of missing values). "missing" contains one row for each missing value with its row in the data ("time"), its variable ("variable" and "variable_id"), and its position in \code{Y_mis} ("index", \code{NA} if it is not imputed).}
#'
#' @importFrom rstan sampling vb
#' @importFrom utils modifyList
#' @examples
#' \donttest{
#' # Load example data
#' data(ts_data)
#' example_data <- ts_data[1:100,1:3]
#'
#' # Fit the model
#' fit <- stan_gvar(example_data,
#'                  method = "sampling",
#'                  cov_prior = "IW",
#'                  n_chains = 2)
#' print(fit)
#'}
#' @export

stan_gvar <- function(data,
                      beep = NULL,
                      priors = NULL,
                      method = "sampling",
                      cov_prior = "IW",
                      rmv_overnight = FALSE,
                      iter_sampling = 500,
                      iter_warmup = 500,
                      n_chains = 4,
                      n_cores = 1,
                      center_only = FALSE,
                      return_all = TRUE,
                      ahead = 0,
                      ...,
                      prior_only = FALSE,
                      day = NULL,
                      autoscale = TRUE) {
  if (!is.logical(prior_only) || length(prior_only) != 1 ||
    is.na(prior_only)) {
    stop("'prior_only' must be either TRUE or FALSE.")
  }
  if (!isTRUE(autoscale) && !isFALSE(autoscale)) {
    stop("'autoscale' must be either TRUE or FALSE.")
  }
  if (!isTRUE(center_only) && !isFALSE(center_only)) {
    stop("'center_only' must be either TRUE or FALSE.")
  }
  # standardizing the data already depends on their standard deviations
  if (!autoscale && !center_only) {
    stop("'autoscale = FALSE' requires 'center_only = TRUE'.")
  }
  if (prior_only && ahead > 0) {
    stop("'prior_only = TRUE' cannot be combined with 'ahead > 0'.")
  }
  if (prior_only && method == "variational") {
    stop("'prior_only = TRUE' is only available for method = \"sampling\".")
  }
  if (!prior_only) {
    .check_data(data)
  }
  model_data <- .model_data(data, center_only, prior_only)
  Y <- model_data$Y
  data_center <- model_data$center
  data_scale <- model_data$scale
  sd_in_model_units <- model_data$sd_in_model_units

  K <- ncol(data)
  n_t <- nrow(data)
  cnames <- colnames(data)
  has_prev <- .time_structure(beep, day, n_t, rmv_overnight)

  # missing values are parameters of the model
  if (ahead > 0 && anyNA(Y)) {
    stop("'ahead > 0' is not available for data with missing values.")
  }
  rows <- .modeled_rows(Y, has_prev)
  .check_modeled_rows(rows)
  if (!prior_only) {
    .check_variation_in_predicted_rows(data, rows$has_prev)
  }
  has_prev <- rows$has_prev
  missing_cells <- .missing_cells(Y, rows$used)
  # stan does not accept NA. these cells are replaced by the parameters Y_mis
  # or, in rows that are not used, ignored
  Y_stan <- as.matrix(Y)
  Y_stan[is.na(Y_stan)] <- 0

  # Store arguments
  mc <- match.call()
  fl <- formals()
  missing_args <- setdiff(names(fl), names(mc))
  missing_args <- Map(function(arg, default)
    if (!is.null(default)) mc[[arg]] <- default, missing_args, fl[missing_args])
  all_args <- c(as.list(mc), missing_args)

  stan_beep <- if (is.null(beep)) seq(1, n_t) else beep

  # Initialize priors with default values
  default_priors <- .default_priors(K)

  # Update default priors with any custom priors provided by the user
  if (!is.null(priors)) {
    if (is.null(names(priors)) || any(names(priors) == "")) {
      warning("'priors' must be a named list. Unnamed entries are ignored.")
    }
    unknown_priors <- .unknown_priors(priors, K)
    if (length(unknown_priors) > 0) {
      warning(
        "Unknown prior(s) will be ignored: ",
        paste(unknown_priors, collapse = ", "),
        ". Possible names are: ",
        paste(names(default_priors), collapse = ", "), "."
      )
    }
    priors <- modifyList(default_priors, priors)
    .check_priors(priors, K)
  } else {
    priors <- default_priors
  }

  if (autoscale) {
    model_priors <- .priors_in_model_units(priors, sd_in_model_units)
  } else {
    # the model data are centered, also for prior-only fits
    center <- if (is.null(data_center)) rep(0, K) else data_center
    model_priors <- .priors_as_given(priors, center)
    .warn_unscaled_defaults(priors, K, cov_prior)
  }

  # prior_Rho_marginal acts as the prior variance of the partial correlations
  # (for prior_S = I): var = 1 / (delta + 1), delta = (1 / var) - 1
  prior_delta <- (1 / priors$prior_Rho_marginal) - 1

  # Forecasting
  if (ahead > 0){
    compute_log_lik <- 1
  } else {
    compute_log_lik <- 0
  }

  # Choose model to fit
  if (cov_prior == "LKJ") {
    if (prior_only && .unbounded_rho_prior(priors)) {
      warning(
        "Prior-only sampling with 'cov_prior = \"LKJ\"' is unreliable if the ",
        "beta prior on a partial correlation is unbounded at -1 or 1. ",
        "Consider values of at least 2 for ",
        "'prior_Rho_scale' (with 'prior_Rho_loc' of 0.5)."
      )
    }
    # Stan Data
    stan_data <- list(
      K = K,
      "T" = n_t,
      Y = Y_stan,
      beep = stan_beep,
      has_prev = has_prev,
      prior_Rho_loc = priors$prior_Rho_loc,
      prior_Rho_scale = priors$prior_Rho_scale,
      prior_Beta_loc = model_priors$prior_Beta_loc,
      prior_Beta_scale = model_priors$prior_Beta_scale,
      prior_Mu_loc = as.array(model_priors$prior_Mu_loc),
      prior_Mu_scale = as.array(model_priors$prior_Mu_scale),
      prior_log_sd_loc = as.array(model_priors$prior_log_sd_loc),
      prior_Eta = priors$prior_Eta,
      ahead = ahead,
      Y_future = matrix(0, nrow = ahead, ncol = K),
      compute_log_lik = compute_log_lik,
      prior_only = as.integer(prior_only)
    )

    if (isTRUE(rmv_overnight)) {
      # remove overnight effects
      model_name <- "VAR_LKJ_beep"
    } else {
      # standard model
      model_name <- "VAR_LKJ"
    }
  }
  if (cov_prior == "IW") {
    # Stan Data
    stan_data <- list(
      K = K,
      "T" = n_t,
      Y = Y_stan,
      beep = stan_beep,
      has_prev = has_prev,
      prior_Beta_loc = model_priors$prior_Beta_loc,
      prior_Beta_scale = model_priors$prior_Beta_scale,
      prior_Mu_loc = as.array(model_priors$prior_Mu_loc),
      prior_Mu_scale = as.array(model_priors$prior_Mu_scale),
      prior_S = model_priors$prior_S,
      prior_delta = prior_delta,
      ahead = ahead,
      Y_future = matrix(0, nrow = ahead, ncol = K),
      compute_log_lik = compute_log_lik,
      prior_only = as.integer(prior_only)
    )

    if (isTRUE(rmv_overnight)) {
      # remove overnight effects
      model_name <- "VAR_wishart_beep"
    } else {
      # standard model
      model_name <- "VAR_wishart"
    }
  }
  stan_data <- c(stan_data, .missing_stan_data(missing_cells))

  if (method == "sampling") {
    default_args <- list(
      object = stanmodels[[model_name]],
      data = stan_data,
      chains = n_chains,
      cores = n_cores,
      iter = iter_sampling + iter_warmup,
      warmup = iter_warmup,
      refresh = 500,
      thin = 1,
      init = .1,
      control = list(adapt_delta = .8)
    )

    stan_fit <- do.call(rstan::sampling,
                        utils::modifyList(default_args, list(...)))

  }
  if (method == "variational") {
    default_args <- list(
      object = stanmodels[[model_name]],
      data = stan_data,
      init = .1,
      tol_rel_obj = .001,
      output_samples = iter_sampling * n_chains
    )

    stan_fit <- do.call(rstan::vb,
                        utils::modifyList(default_args, list(...)))
  }


    args <- list(p = K,
                 n_t = n_t,
                 cnames = cnames,
                 fn_args = all_args,
                 prior_only = prior_only,
                 center = data_center,
                 scale = data_scale,
                 sd_in_model_units = sd_in_model_units,
                 autoscale = autoscale,
                 beep = beep,
                 day = day,
                 has_prev = has_prev,
                 missing = missing_cells
                 )
    if(isTRUE(return_all)){
      # NA in missing cells
      args$data <- as.matrix(Y)
      args$priors <- priors
    }


    ret_fit <- list(
      stan_fit = stan_fit,
      arguments = args
    )

    class(ret_fit) <- c("tsnet_fit", class(ret_fit))
    return(ret_fit)

}
