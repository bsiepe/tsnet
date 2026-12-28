test_that("gvar_priors returns the defaults of stan_gvar", {
  K <- 4
  # defaults as hard-coded in stan_gvar() up to version 0.2.0, except for
  # prior_Rho_scale, which was sqrt(0.5), and the priors on mu, which were
  # added in version 0.3.0
  expected <- list(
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

  expect_identical(gvar_priors(K), expected)
})

test_that("gvar_priors applies overrides", {
  loc <- matrix(c(0.3, 0.2, 0, 0.1), nrow = 2, byrow = TRUE)
  priors <- gvar_priors(2, prior_Beta_loc = loc, prior_Eta = 2)

  expect_identical(priors$prior_Beta_loc, loc)
  expect_identical(priors$prior_Eta, 2)
  expect_identical(priors$prior_Beta_scale, gvar_priors(2)$prior_Beta_scale)
})

test_that("gvar_priors rejects invalid input", {
  expect_error(gvar_priors(3, prior_s = diag(3)), "Unknown prior")
  expect_error(gvar_priors(3, diag(3)), "named")
  expect_error(gvar_priors(3, prior_Beta_loc = diag(2)), "3 x 3")
  expect_error(gvar_priors(3, prior_Beta_scale = -diag(3)), "negative")
  expect_error(gvar_priors(3, prior_Beta_loc = diag(Inf, 3)), "finite")
  expect_error(gvar_priors(3, prior_Mu_loc = 0), "vector of length 3")
  expect_error(
    gvar_priors(3, prior_Mu_loc = matrix(0, 3, 1)), "vector of length 3"
  )
  expect_error(gvar_priors(3, prior_Mu_scale = c(1, 0, 1)), "positive")
  expect_error(gvar_priors(3, prior_Rho_loc = diag(3)), "between 0 and 1")
  expect_error(gvar_priors(3, prior_Rho_scale = matrix(0, 3, 3)), "positive")
  expect_error(gvar_priors(3, prior_Rho_marginal = 0.6), "at most 0.5")
  expect_error(gvar_priors(3, prior_Eta = 1.5), "integer")
  expect_error(gvar_priors(3, prior_S = matrix(1, 3, 3)), "positive definite")
  expect_error(gvar_priors(0), "K")
})

test_that("gvar_priors only checks what the models use", {
  # a scale of zero fixes a coefficient
  expect_no_error(gvar_priors(3, prior_Beta_scale = diag(3)))
  # diagonal and lower triangle of the Rho matrices are not used
  loc <- matrix(0, 3, 3)
  loc[upper.tri(loc)] <- 0.6
  expect_no_error(gvar_priors(3, prior_Rho_loc = loc, prior_Rho_scale = loc))
  expect_no_error(gvar_priors(1))
})

test_that("stan_gvar warns about unknown priors", {
  skip_on_cran()
  data(ts_data)
  example_data <- ts_data[1:50, 1:3]

  expect_warning(
    stan_gvar(example_data,
      priors = list(prior_s = diag(3)),
      cov_prior = "IW",
      n_chains = 1,
      iter_sampling = 50,
      iter_warmup = 50,
      refresh = 0
    ),
    "Unknown prior"
  )
  expect_warning(
    stan_gvar(example_data,
      priors = list(diag(3)),
      cov_prior = "IW",
      n_chains = 1,
      iter_sampling = 50,
      iter_warmup = 50,
      refresh = 0
    ),
    "named list"
  )
})

test_that(".priors_in_model_units converts priors for center_only", {
  priors <- gvar_priors(2,
    prior_Beta_loc = matrix(c(0.3, 0.1, 0.2, 0.4), 2),
    prior_Mu_loc = c(1, -1)
  )
  # standardized data and prior-only fits
  unchanged <- .priors_in_model_units(priors, c(1, 1))
  expect_identical(unchanged[names(priors)], priors)
  expect_equal(unchanged$prior_log_sd_loc, c(0, 0))

  sd <- c(10, 0.5)
  converted <- .priors_in_model_units(priors, sd)
  # Beta[i, j] is the change in variable i per unit of lagged variable j
  expect_equal(converted$prior_Beta_loc[1, 2], 0.2 * 10 / 0.5)
  expect_equal(converted$prior_Beta_scale[2, 1], 0.5 * 0.5 / 10)
  expect_equal(diag(converted$prior_Beta_loc), diag(priors$prior_Beta_loc))
  expect_equal(converted$prior_Mu_loc, c(10, -0.5))
  expect_equal(converted$prior_Mu_scale, c(10, 0.5))
  expect_equal(converted$prior_S, diag(1 / sd^2))
  # the log innovation SDs of the LKJ models shift by log(sd)
  expect_equal(converted$prior_log_sd_loc, log(sd))
  # partial correlations do not depend on the units
  expect_identical(converted$prior_Rho_loc, priors$prior_Rho_loc)
  expect_identical(converted$prior_Rho_marginal, priors$prior_Rho_marginal)
})

test_that(".fit_sd_in_model_units also works for old fits", {
  expect_equal(
    .fit_sd_in_model_units(list(arguments = list(sd_in_model_units = c(2, 3)))),
    c(2, 3)
  )
  # stored data of older fits are centered, and only centered with center_only
  data <- cbind(c(-10, 0, 10), c(-1, 0, 1))
  old_fit <- list(arguments = list(p = 2, data = data))
  expect_equal(.fit_sd_in_model_units(old_fit), c(10, 1))
  old_fit$arguments$prior_only <- TRUE
  expect_equal(.fit_sd_in_model_units(old_fit), c(1, 1))

  # without stored data, the SDs are unknown
  no_data <- list(arguments = list(p = 2))
  expect_error(.fit_sd_in_model_units(no_data), "standard deviations")
})

test_that(".fit_model_priors returns the priors as the fit used them", {
  priors <- gvar_priors(2)
  new_fit <- list(arguments = list(
    p = 2, priors = priors, sd_in_model_units = c(10, 1)
  ))
  expect_equal(
    .fit_model_priors(new_fit), .priors_in_model_units(priors, c(10, 1))
  )

  # older center_only fits used their priors on Beta as given, although their
  # stored data have SDs other than 1
  old_fit <- list(arguments = list(
    p = 2, priors = priors, data = cbind(c(-10, 0, 10), c(-1, 0, 1))
  ))
  old_priors <- .fit_model_priors(old_fit)
  expect_equal(old_priors$prior_Beta_loc, priors$prior_Beta_loc)
  expect_equal(old_priors$prior_Beta_scale, priors$prior_Beta_scale)
  expect_equal(old_priors$prior_log_sd_loc, c(0, 0))
})

test_that("with autoscale = FALSE, priors are used as given", {
  priors <- gvar_priors(2, prior_Mu_loc = c(50, 3))
  # only mu is shifted, as the model data are centered at the observed means
  given <- .priors_as_given(priors, center = c(48, 1))
  expect_equal(given$prior_Mu_loc, c(2, 2))
  expect_equal(given$prior_Mu_scale, priors$prior_Mu_scale)
  expect_identical(given$prior_Beta_scale, priors$prior_Beta_scale)
  expect_identical(given$prior_S, priors$prior_S)
  expect_equal(given$prior_log_sd_loc, c(0, 0))

  fit <- list(arguments = list(
    p = 2, priors = priors, autoscale = FALSE, center = c(48, 1),
    sd_in_model_units = c(10, 1)
  ))
  expect_equal(.fit_model_priors(fit), given)
  # prior-only fits store no center
  fit$arguments$center <- NULL
  expect_equal(.fit_model_priors(fit)$prior_Mu_loc, c(50, 3))
})

test_that(".warn_unscaled_defaults names the defaults left in place", {
  # gvar_priors() returns all priors, so the values are compared
  priors <- gvar_priors(2, prior_Mu_loc = c(50, 3))
  expect_warning(
    .warn_unscaled_defaults(priors, 2, "IW"),
    "prior_Beta_scale, prior_Mu_scale, prior_S"
  )
  expect_warning(
    .warn_unscaled_defaults(gvar_priors(2), 2, "LKJ"), "prior_Mu_loc"
  )
  set <- gvar_priors(2,
    prior_Beta_scale = matrix(5, 2, 2), prior_Mu_loc = c(50, 3),
    prior_Mu_scale = c(10, 1)
  )
  expect_no_warning(.warn_unscaled_defaults(set, 2, "LKJ"))
  # prior_S only matters for the IW prior
  expect_warning(.warn_unscaled_defaults(set, 2, "IW"), "prior_S")
})

fake_fit <- function(cnames = c("a", "b", "c"), sd = rep(1, 3)) {
  structure(
    list(
      stan_fit = NULL,
      arguments = list(n_t = 40, p = 3, cnames = cnames, sd_in_model_units = sd)
    ),
    class = c("tsnet_fit", "list")
  )
}

test_that("priors_from_fit returns moments in Stan orientation", {
  set.seed(1)
  n_draws <- 2000
  draws <- array(rnorm(n_draws * 9, mean = 0, sd = 0.01), c(n_draws, 3, 3))
  # effect of variable 2 (lagged) on variable 1
  draws[, 1, 2] <- rnorm(n_draws, mean = 0.5, sd = 0.1)
  local_mocked_bindings(.extract_draws = function(fit, par) draws)

  priors <- priors_from_fit(fake_fit())

  expect_named(priors, c("prior_Beta_loc", "prior_Beta_scale"))
  expect_equal(priors$prior_Beta_loc[1, 2], 0.5, tolerance = 0.02)
  expect_equal(priors$prior_Beta_loc[2, 1], 0, tolerance = 0.01)
  expect_equal(priors$prior_Beta_scale[1, 2], 0.1, tolerance = 0.1)
  # sds of 0.01 are floored
  expect_equal(priors$prior_Beta_scale[2, 1], 0.05)
  expect_equal(rownames(priors$prior_Beta_loc), c("a", "b", "c"))

  inflated <- priors_from_fit(fake_fit(), inflate = 3, min_scale = 0.001)
  expect_equal(
    inflated$prior_Beta_scale[1, 2],
    3 * priors$prior_Beta_scale[1, 2]
  )
  expect_lt(inflated$prior_Beta_scale[2, 1], 0.05)

  # usable as input for gvar_priors
  expect_no_error(do.call(gvar_priors, c(list(K = 3), priors)))
})

test_that("priors_from_fit returns priors for standardized variables", {
  # a center_only fit in which variable 1 has an SD of 10 and the others 1
  draws <- array(0.2, c(100, 3, 3))
  draws[, 1, 2] <- rnorm(100, mean = 5, sd = 1)
  local_mocked_bindings(.extract_draws = function(fit, par) draws)

  priors <- priors_from_fit(fake_fit(sd = c(10, 1, 1)), min_scale = 0.001)

  # Beta[1, 2] in model units is the standardized value times 10 / 1
  expect_equal(priors$prior_Beta_loc[1, 2], mean(draws[, 1, 2]) / 10)
  expect_equal(priors$prior_Beta_scale[1, 2], sd(draws[, 1, 2]) / 10)
  expect_equal(priors$prior_Beta_loc[2, 1], 0.2 * 10)
  expect_equal(priors$prior_Beta_loc[2, 3], 0.2)
})

test_that("priors_from_fit keeps the units of autoscale = FALSE fits", {
  draws <- array(0.2, c(100, 3, 3))
  draws[, 1, 2] <- 5
  local_mocked_bindings(.extract_draws = function(fit, par) draws)
  fit <- fake_fit(sd = c(10, 1, 1))
  fit$arguments$autoscale <- FALSE

  priors <- priors_from_fit(fit, min_scale = 0.001)
  # the posterior is in the units of the data, like the priors of the fit
  expect_equal(priors$prior_Beta_loc[1, 2], 5)
  expect_equal(priors$prior_Beta_loc[2, 1], 0.2)
})

test_that("priors_from_fit validates its input", {
  expect_error(priors_from_fit(list()), "tsnet_fit")
  expect_error(priors_from_fit(fake_fit(), inflate = 0), "inflate")
  expect_error(priors_from_fit(fake_fit(), min_scale = -1), "min_scale")
})
