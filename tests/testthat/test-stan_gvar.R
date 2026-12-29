test_that("stan_gvar works with expected input", {
  # Use time series data
  data(ts_data)
  example_data <- ts_data[1:100,1:3]
  expect_no_error(result <- suppressWarnings(stan_gvar(example_data,
                      n_chains = 1)))

  expect_s4_class(result$stan_fit, "stanfit")

})

test_that("stan_gvar does not work with unexpected input", {
  # Create a mock data frame with non-numeric values
  data <- data.frame(matrix(c("a", "b", "c", "d", "e", "f", "g", "h", "i", "j"), nrow = 5))

  expect_error(stan_gvar(data))
})

test_that("stan_gvar works with variational inference", {
  # Use time series data
  data(ts_data)
  example_data <- ts_data[1:100,1:3]
  # Call the function
  expect_no_error(
    result <- suppressWarnings(stan_gvar(example_data,
                      n_chains = 2,
                      method = "variational",
                      iter_sampling = 5000))
    )

  expect_equal(result$stan_fit@stan_args[[1]]$algorithm, "meanfield")
})

test_that("stan_gvar works with both covariance priors", {

  data(ts_data)
  example_data <- ts_data[1:100,1:3]
  expect_no_error(
    result <- suppressWarnings(stan_gvar(example_data,
                      n_chains = 1,
                      cov_prior = "LKJ"))
  )

  expect_equal(result$stan_fit@stanmodel@model_name, "VAR_LKJ")

  expect_no_error(
    result <- suppressWarnings(stan_gvar(example_data,
                      n_chains = 1,
                      cov_prior = "IW"))
    )
  expect_equal(result$stan_fit@stanmodel@model_name, "VAR_wishart")

})

test_that("stan_gvar center_only works",{
  data(ts_data)
  example_data <- ts_data[1:100,1:3]
  expect_no_error(
    result <- suppressWarnings(stan_gvar(example_data,
                      n_chains = 1,
                      center_only = TRUE))
  )

  expect_s4_class(result$stan_fit, "stanfit")
})

test_that("rmv_overnight and beep work for both priors",{
  data(ts_data)
  example_data <- ts_data[1:100,1:3]
  v_beep <- rep(seq(1,4), 25)
  expect_no_error(
    result <- suppressWarnings(stan_gvar(example_data,
                      n_chains = 1,
                      cov_prior = "LKJ",
                      rmv_overnight = TRUE,
                      beep = v_beep))
  )

  expect_s4_class(result$stan_fit, "stanfit")
  # rstan returns an empty fit if sampling cannot start
  expect_equal(result$stan_fit@mode, 0L)

  expect_no_error(
    result <- suppressWarnings(stan_gvar(example_data,
                      n_chains = 1,
                      cov_prior = "IW",
                      rmv_overnight = TRUE,
                      beep = v_beep))
    )

  expect_s4_class(result$stan_fit, "stanfit")
  expect_equal(result$stan_fit@mode, 0L)
})

test_that("the _beep models skip the transitions marked in R", {
  data(ts_data)
  example_data <- ts_data[1:40, 1:3]
  # day 2 starts at beep 2, so the rule of version 0.2.0 kept its overnight
  # transition
  beep <- c(1:10, 2:10, 1:10, 1:11)
  day <- rep(1:4, c(10, 9, 10, 11))
  skipped <- c(1, 11, 20, 30)

  for (cov_prior in c("LKJ", "IW")) {
    fit <- suppressWarnings(stan_gvar(example_data,
      beep = beep, day = day, cov_prior = cov_prior, rmv_overnight = TRUE,
      n_chains = 1, iter_warmup = 50, iter_sampling = 50, refresh = 0
    ))
    expect_equal(which(fit$arguments$has_prev == 0), skipped)
    expect_equal(fit$arguments$day, day)

    expect_equal(fit$stan_fit@mode, 0L)
    log_lik <- rstan::extract(fit$stan_fit, "log_lik")$log_lik
    # VAR_LKJ_beep stores the transition into t at t, VAR_wishart_beep at t - 1
    if (cov_prior == "IW") log_lik <- cbind(0, log_lik)
    expect_equal(dim(log_lik), c(50, 40))
    expect_true(all(log_lik[, skipped] == 0))
    expect_true(all(log_lik[, -skipped] != 0))
  }
})


test_that("the prior on mu is in observed SDs, also with center_only", {
  data(ts_data)
  example_data <- ts_data[1:100, 1:3]
  # in raw units, a prior SD of 1 would fix mu of this variable near 0
  example_data[, 1] <- 100 * example_data[, 1]
  sd_1 <- sd(example_data[, 1])

  for (center_only in c(FALSE, TRUE)) {
    fit <- suppressWarnings(stan_gvar(example_data,
      center_only = center_only, cov_prior = "LKJ",
      n_chains = 1, iter_warmup = 200, iter_sampling = 200, refresh = 0,
      seed = 1
    ))
    expect_equal(fit$stan_fit@mode, 0L)
    mu_draws <- rstan::extract(fit$stan_fit, "mu")$mu
    expect_equal(dim(mu_draws), c(200, 3))
    # the data are shifted by the observed means, so mu is close to 0
    unit <- if (center_only) sd_1 else 1
    expect_lt(abs(mean(mu_draws[, 1])), 0.5 * unit)
    # an OLS VAR(1) of these data gives a standard error of mu of 0.13
    # observed SDs. without the conversion, the prior SD of 1 raw unit would
    # cap the posterior SD at about 0.01 observed SDs with center_only
    expect_gt(sd(mu_draws[, 1]), 0.07 * unit)
    expect_lt(sd(mu_draws[, 1]), 0.3 * unit)
  }
})

test_that("the IW prior does not shrink large raw variances", {
  data(ts_data)
  example_data <- ts_data[1:100, 1:3]
  example_data[, 1] <- 100 * example_data[, 1]
  sd_1 <- sd(example_data[, 1])

  fit <- suppressWarnings(stan_gvar(example_data,
    center_only = TRUE, cov_prior = "IW",
    n_chains = 1, iter_warmup = 200, iter_sampling = 200, refresh = 0,
    seed = 1
  ))
  sigma_draws <- rstan::extract(fit$stan_fit, "Sigma")$Sigma
  innov_sd_1 <- sqrt(mean(sigma_draws[, 1, 1])) / sd_1
  # an OLS VAR(1) of these data gives an innovation SD of 0.87 observed
  # SDs. with prior_S in raw units, it was shrunk to about 0.28
  expect_gt(innov_sd_1, 0.7)
  expect_lt(innov_sd_1, 1.1)
})

test_that("center_only and standardized fits agree after conversion", {
  data(ts_data)
  example_data <- ts_data[1:100, 1:3]
  # in raw units, the default prior on the effects of variable 2 and 3 on
  # variable 1 would shrink them towards 0
  example_data[, 1] <- 100 * example_data[, 1]
  sds <- apply(example_data, 2, sd)

  beta_means <- function(center_only, cov_prior) {
    fit <- suppressWarnings(stan_gvar(example_data,
      center_only = center_only, cov_prior = cov_prior,
      n_chains = 1, iter_warmup = 300, iter_sampling = 300, refresh = 0,
      seed = 1
    ))
    expected_sd <- if (center_only) sds else rep(1, 3)
    expect_equal(fit$arguments$sd_in_model_units, expected_sd,
      ignore_attr = TRUE
    )
    apply(rstan::extract(fit$stan_fit, "Beta")$Beta, c(2, 3), mean)
  }
  for (cov_prior in c("IW", "LKJ")) {
    standardized <- beta_means(FALSE, cov_prior)
    # Beta[i, j] in original units is the standardized value times sd_i / sd_j
    raw <- beta_means(TRUE, cov_prior) / outer(sds, sds, "/")
    # same posterior up to Monte Carlo error (posterior SDs are about 0.1)
    expect_lt(max(abs(raw - standardized)), 0.05)
  }
})

test_that("rstan::gqs() reconstructs center_only fits with their priors", {
  data(ts_data)
  example_data <- ts_data[1:60, 1:3]
  example_data[, 1] <- 100 * example_data[, 1]

  for (cov_prior in c("IW", "LKJ")) {
    fit <- suppressWarnings(stan_gvar(example_data,
      center_only = TRUE, cov_prior = cov_prior,
      n_chains = 1, iter_warmup = 100, iter_sampling = 100, refresh = 0,
      seed = 1
    ))
    data <- .gqs_data(fit,
      ahead = 0, Y_future = matrix(0, 0, 3), compute_log_lik = 0
    )
    gq <- rstan::gqs(stanmodels[[fit$stan_fit@model_name]],
      draws = as.matrix(fit$stan_fit), data = data
    )
    # log_lik depends on Beta, which gqs() rebuilds from Beta_raw and the
    # priors, so it only matches if the priors are the ones of the fit.
    # as.matrix() keeps the order of the draws, rstan::extract() permutes them
    expect_equal(
      as.matrix(gq, pars = "log_lik"),
      as.matrix(fit$stan_fit, pars = "log_lik"),
      ignore_attr = TRUE
    )
  }
})

test_that("autoscale is validated", {
  data(ts_data)
  example_data <- ts_data[1:50, 1:3]
  expect_error(stan_gvar(example_data, autoscale = NA), "TRUE or FALSE")
  expect_error(
    stan_gvar(example_data, autoscale = FALSE),
    "requires 'center_only = TRUE'"
  )
})

test_that("with autoscale = FALSE, priors are used in the units of the data", {
  data(ts_data)
  example_data <- ts_data[1:60, 1:3]
  example_data[, 1] <- 100 * example_data[, 1] + 500
  K <- 3
  # tight priors in raw units: the effect of variable 2 on variable 1 is 2
  # units per unit, and the process mean of variable 1 is 510
  beta_loc <- matrix(0, K, K)
  beta_loc[1, 2] <- 2
  beta_scale <- matrix(0.5, K, K)
  beta_scale[1, 2] <- 0.001
  priors <- list(
    prior_Beta_loc = beta_loc, prior_Beta_scale = beta_scale,
    prior_Mu_loc = c(510, 0, 0), prior_Mu_scale = c(0.001, 1, 1)
  )

  for (cov_prior in c("IW", "LKJ")) {
    fit <- suppressWarnings(stan_gvar(example_data,
      priors = priors, center_only = TRUE, autoscale = FALSE,
      cov_prior = cov_prior,
      n_chains = 1, iter_warmup = 200, iter_sampling = 200, refresh = 0,
      seed = 1
    ))
    expect_false(fit$arguments$autoscale)
    beta <- rstan::extract(fit$stan_fit, "Beta")$Beta
    expect_equal(mean(beta[, 1, 2]), 2, tolerance = 0.01)
    # the model data are centered: mu in raw units is center + mu
    mu <- rstan::extract(fit$stan_fit, "mu")$mu
    expect_equal(mean(mu[, 1]) + fit$arguments$center[[1]], 510,
      tolerance = 1e-4
    )

    # gqs() rebuilds Beta with the priors as the fit used them
    data <- .gqs_data(fit,
      ahead = 0, Y_future = matrix(0, 0, K), compute_log_lik = 0
    )
    gq <- rstan::gqs(stanmodels[[fit$stan_fit@model_name]],
      draws = as.matrix(fit$stan_fit), data = data
    )
    expect_equal(
      as.matrix(gq, pars = "log_lik"),
      as.matrix(fit$stan_fit, pars = "log_lik"),
      ignore_attr = TRUE
    )
  }

})

test_that("autoscale = FALSE leaves prior-only fits unshifted", {
  data(ts_data)
  example_data <- ts_data[1:50, 1:3]
  priors <- list(prior_Mu_loc = c(50, 0, 0), prior_Mu_scale = c(0.1, 1, 1))
  expect_warning(
    fit <- stan_gvar(example_data,
      priors = priors, center_only = TRUE, autoscale = FALSE,
      prior_only = TRUE,
      n_chains = 1, iter_warmup = 200, iter_sampling = 200, refresh = 0,
      seed = 1
    ),
    "prior_Beta_scale, prior_S"
  )
  # prior-only fits have no observed mean to shift by
  mu <- rstan::extract(fit$stan_fit, "mu")$mu
  expect_equal(mean(mu[, 1]), 50, tolerance = 0.01)

  # no warning about the defaults with autoscale = TRUE
  expect_no_warning(
    stan_gvar(example_data,
      center_only = TRUE, prior_only = TRUE,
      n_chains = 1, iter_warmup = 50, iter_sampling = 50, refresh = 0
    ),
    message = "autoscale"
  )
})

test_that("stan_gvar rejects invalid priors and constant variables", {
  data(ts_data)
  example_data <- ts_data[1:50, 1:3]
  expect_error(
    stan_gvar(example_data, priors = list(prior_Mu_loc = c(1, 2))),
    "vector of length 3"
  )
  expect_error(
    stan_gvar(example_data, priors = list(prior_Rho_marginal = 0.7)),
    "at most 0.5"
  )
  example_data[, 2] <- 1
  expect_error(stan_gvar(example_data, center_only = TRUE), "column(s): 2", fixed = TRUE)
})

test_that("stan_gvar accepts custom priors",{
  data(ts_data)
  example_data <- ts_data[1:100,1:3]
  K <- ncol(example_data)

  custom_priors <- list(
  prior_Beta_loc = matrix(rep(0.01, K*K), nrow = K, ncol = K),
  prior_Beta_scale = matrix(rep(0.6, K*K), nrow = K, ncol = K),
  prior_Rho_loc = matrix(rep(0.6, K*K), nrow = K, ncol = K),
  prior_Rho_scale = matrix(rep(sqrt(0.6), K*K), nrow = K, ncol = K),
  prior_Rho_marginal = 0.3,
  prior_Eta = 2,
  prior_s = diag(rep(1.01, K))
  )


  expect_no_error(
    result <- suppressWarnings(stan_gvar(example_data,
                      n_chains = 1,
                      priors = custom_priors,
                      cov_prior = "IW"))
  )
  expect_s4_class(result$stan_fit, "stanfit")

  expect_no_error(
    result <- suppressWarnings(stan_gvar(example_data,
                      n_chains = 1,
                      priors = custom_priors,
                      cov_prior = "LKJ"))
  )
  expect_s4_class(result$stan_fit, "stanfit")

})


test_that("stan_gvar accepts additional arguments to rstan", {
  data(ts_data)
  example_data <- ts_data[1:100,1:6]
  result <- suppressWarnings(stan_gvar(example_data,
                      n_chains = 1,
                      control = list(adapt_delta = 0.9,
                                     max_treedepth = 15)
                      ))
  expect_equal(result$stan_fit@stan_args[[1]]$control$adapt_delta, 0.9)
  expect_equal(result$stan_fit@stan_args[[1]]$control$max_treedepth, 15)


})







