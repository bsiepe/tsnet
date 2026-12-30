test_that(".check_data accepts missing values", {
  Y <- cbind(a = c(1, 2, NA, 4), b = c(NA, 3, NaN, 1))
  expect_silent(.check_data(Y))
  expect_silent(.check_data(as.data.frame(Y)))
})

test_that(".check_data rejects columns that cannot be modeled", {
  Y <- cbind(1:4, c(2, 1, 4, 3), c(1, 3, 2, 5))

  infinite <- Y
  infinite[2, 3] <- -Inf
  expect_error(.check_data(infinite), "infinite values.*column\\(s\\): 3\\.")

  too_few <- Y
  too_few[2:4, 1] <- NA
  too_few[, 2] <- NA
  expect_error(.check_data(too_few), "2 observed values.*column\\(s\\): 1, 2\\.")

  # constant apart from missing values
  constant <- Y
  constant[, 2] <- c(1, NA, 1, 1)
  expect_error(.check_data(constant), "vary over time.*column\\(s\\): 2\\.")
})

test_that("stan_gvar checks the data before sampling", {
  Y <- as.matrix(ts_data[1:20, 1:3])
  Y[4, 2] <- Inf
  expect_error(stan_gvar(Y), "infinite values")
  Y[, 2] <- NA
  expect_error(stan_gvar(Y), "2 observed values")
  # logical columns are allowed, but have to vary as well
  Y <- data.frame(a = rep(c(TRUE, FALSE), 10), b = TRUE)
  expect_error(stan_gvar(Y), "Constant column\\(s\\): 2")
})

test_that("stan_gvar requires center_only to be TRUE or FALSE", {
  Y <- ts_data[1:20, 1:3]
  for (center_only in list(NA, NULL, 1, c(TRUE, FALSE))) {
    expect_error(stan_gvar(Y, center_only = center_only), "TRUE or FALSE")
  }
})

test_that("stan_gvar reports unused rows and variables without variation", {
  Y <- as.matrix(ts_data[1:24, 1:3])
  beep <- rep(1:6, 4)

  # an item that is only asked at the first beep of each day
  first_beep <- Y
  first_beep[beep != 1, 3] <- NA
  expect_error(
    stan_gvar(first_beep, beep = beep, rmv_overnight = TRUE),
    "rows that the model predicts. Affected column\\(s\\): 3\\."
  )

  # varies only in rows that are not used, or in the first row
  constant <- Y
  constant[4:24, 2] <- 1
  constant[1:3, 1] <- NA
  expect_message(
    expect_error(stan_gvar(constant), "Affected column\\(s\\): 2\\."),
    "3 row\\(s\\) before the first complete row"
  )
  constant <- Y
  constant[2:24, 2] <- 1
  expect_error(stan_gvar(constant), "Affected column\\(s\\): 2\\.")

  no_transition <- Y
  no_transition[cbind(1:23, 1:3)] <- NA
  expect_error(stan_gvar(no_transition), "too many missing values")
})

test_that(".model_data uses the observed values for shift and scale", {
  data <- cbind(a = c(1, 2, NA, 6), b = c(10, NA, 30, 50))
  sds <- c(a = sd(c(1, 2, 6)), b = sd(c(10, 30, 50)))

  standardized <- .model_data(data, center_only = FALSE, prior_only = FALSE)
  expect_equal(standardized$center, c(a = 3, b = 30))
  expect_equal(standardized$scale, sds)
  expect_equal(standardized$sd_in_model_units, c(1, 1))
  expect_equal(standardized$Y[, "a"], c(-2, -1, NA, 3) / sds[["a"]])
  expect_equal(is.na(standardized$Y), is.na(data))

  centered <- .model_data(data, center_only = TRUE, prior_only = FALSE)
  expect_equal(centered$center, c(a = 3, b = 30))
  expect_equal(centered$scale, c(1, 1))
  expect_equal(centered$sd_in_model_units, sds)
  expect_equal(centered$Y[, "b"], c(-20, NA, 0, 20))
})

test_that(".model_data ignores the values for prior-only fits", {
  data <- cbind(a = c(NA, NA, NA), b = c(1, 1, NA))
  prior <- .model_data(data, center_only = TRUE, prior_only = TRUE)
  expect_equal(prior$Y, matrix(0, 3, 2), ignore_attr = TRUE)
  expect_null(prior$center)
  expect_null(prior$scale)
  expect_equal(prior$sd_in_model_units, c(1, 1))
  expect_false(anyNA(prior$Y))
})

test_that(".modeled_rows changes nothing for complete data", {
  for (has_prev in list(c(0L, 1L, 1L, 1L), c(0L, 1L, 0L, 1L))) {
    rows <- .modeled_rows(matrix(0, 4, 2), has_prev)
    expect_identical(rows$has_prev, has_prev)
    expect_true(all(rows$used))
  }
})

test_that(".modeled_rows starts the series at the first complete row", {
  Y <- matrix(0, 8, 2)
  Y[1, ] <- NA
  Y[2, 1] <- NA
  # all missing values after the first complete row are imputed
  Y[4, ] <- NA
  Y[6, 2] <- NA
  Y[8, ] <- NA
  rows <- .modeled_rows(Y, c(0L, rep(1L, 7)))
  expect_equal(which(rows$used), 3:8)
  expect_equal(rows$has_prev, c(0, 0, 0, 1, 1, 1, 1, 1))
})

test_that(".modeled_rows treats each day separately with rmv_overnight", {
  Y <- matrix(0, 12, 2)
  # day 1 complete, day 2 starts incomplete, day 3 ends with a missed beep,
  # day 4 has no complete row
  Y[4, 2] <- NA
  Y[9, ] <- NA
  Y[10:12, 1] <- NA
  has_prev <- .time_structure(rep(1:3, 4), NULL, 12, rmv_overnight = TRUE)
  rows <- .modeled_rows(Y, has_prev)
  expect_equal(which(rows$used), c(1:3, 5:9))
  expect_equal(which(rows$has_prev == 1), c(2, 3, 6, 8, 9))
  # a modeled transition never starts from a row that is not used
  expect_true(all(rows$used[which(rows$has_prev == 1) - 1]))
})

test_that(".missing_cells lists missing cells by time and variable", {
  Y <- matrix(0, 5, 3, dimnames = list(NULL, c("a", "b", "c")))
  Y[1, 2] <- NA
  Y[3, 2] <- NaN
  Y[4, ] <- NA
  used <- c(FALSE, TRUE, TRUE, TRUE, TRUE)
  expect_equal(.missing_cells(Y, used), data.frame(
    time = c(1L, 3L, 4L, 4L, 4L),
    variable = c("b", "b", "a", "b", "c"),
    variable_id = c(2L, 2L, 1L, 2L, 3L),
    index = c(NA, 1L, 2L, 3L, 4L)
  ))

  expect_equal(.missing_cells(unname(Y), used)$variable[1], "V2")

  complete <- .missing_cells(matrix(0, 5, 3), rep(TRUE, 5))
  expect_equal(nrow(complete), 0)
  expect_named(complete, c("time", "variable", "variable_id", "index"))
})

test_that(".missing_stan_data keeps the dimensions that rstan requires", {
  for (n_mis in 0:2) {
    Y <- matrix(0, 6, 1)
    Y[1] <- NA
    Y[2 + seq_len(n_mis)] <- NA
    used <- c(FALSE, rep(TRUE, 5))
    out <- .missing_stan_data(.missing_cells(Y, used))
    expect_equal(out$N_mis, n_mis)
    expect_equal(as.vector(out$mis_t), 2 + seq_len(n_mis))
    expect_equal(as.vector(out$mis_k), rep(1, n_mis))
    expect_equal(dim(out$mis_t), n_mis)
    expect_equal(dim(out$mis_k), n_mis)
  }
})

test_that(".check_modeled_rows reports rows that are not used", {
  expect_silent(.check_modeled_rows(list(used = c(TRUE, TRUE), has_prev = 0:1)))
  expect_message(
    .check_modeled_rows(list(used = c(FALSE, TRUE, TRUE), has_prev = c(0, 0, 1))),
    "^1 row\\(s\\) before the first complete row"
  )
  expect_error(
    .check_modeled_rows(list(used = c(FALSE, TRUE), has_prev = c(0, 0))),
    "too many missing values"
  )
})

# four days with six beeps: an incomplete first row, a missed first and last
# beep of a day, a missed beep within a day, and single missing cells
missing_example <- function() {
  Y <- as.matrix(ts_data[1:24, 1:3])
  # different units, so that errors in the units would show
  Y <- sweep(Y, 2, c(1, 10, 0.1), "*")
  Y[1, 2] <- NA
  Y[c(3, 7, 18), ] <- NA
  Y[10, 2] <- NA
  Y[21, c(1, 3)] <- NA
  Y
}

fit_missing <- function(Y, ...) {
  suppressMessages(suppressWarnings(stan_gvar(Y,
    beep = rep(1:6, 4), n_chains = 1, iter_sampling = 25, iter_warmup = 25,
    refresh = 0, seed = 1, ...
  )))
}

# log density of a VAR(1) and of the priors that depend on Beta and mu
var_log_density <- function(Y, Beta, mu, Sigma, has_prev, priors) {
  Theta <- solve(Sigma)
  out <- sum(stats::dnorm(Beta, priors$prior_Beta_loc,
    priors$prior_Beta_scale, log = TRUE)) +
    sum(stats::dnorm(mu, priors$prior_Mu_loc, priors$prior_Mu_scale,
      log = TRUE))
  for (t in which(has_prev == 1)) {
    resid <- Y[t, ] - mu - Beta %*% (Y[t - 1, ] - mu)
    out <- out - 0.5 * sum(resid * (Theta %*% resid))
  }
  out
}

test_that("the posterior density of all models is that of the completed data", {
  skip_on_cran()
  # rstan::extract() permutes the draws
  set.seed(1)
  Y <- missing_example()
  settings <- expand.grid(
    cov_prior = c("IW", "LKJ"), rmv_overnight = c(FALSE, TRUE),
    center_only = c(FALSE, TRUE), stringsAsFactors = FALSE
  )
  for (i in seq_len(nrow(settings))) {
    fit <- do.call(fit_missing, c(list(Y), settings[i, ]))
    missing <- fit$arguments$missing
    modeled <- missing[!is.na(missing$index), ]
    # the incomplete first row is not used, so row 2 is only a predictor
    expect_equal(fit$arguments$has_prev[1:3], c(0, 0, 1))
    # the missed first beep of day 2 is not imputed with rmv_overnight
    expect_equal(any(modeled$time == 7), !settings$rmv_overnight[i])
    draws <- rstan::extract(fit$stan_fit)
    expect_equal(ncol(draws$Y_mis), nrow(modeled))
    priors <- .fit_model_priors(fit)

    log_densities <- vapply(1:3, function(s) {
      # only Beta, mu and Y_mis differ between the draws, so that terms with
      # Sigma alone cancel
      contemporaneous <- if (settings$cov_prior[i] == "IW") {
        list(Theta = draws$Theta[1, , ])
      } else {
        list(L_Theta = draws$L_Theta[1, , ],
          sigma_theta = draws$sigma_theta[1, ])
      }
      pars <- c(list(
        Beta_raw = draws$Beta_raw[s, , ], mu = draws$mu[s, ],
        Y_mis = draws$Y_mis[s, ]
      ), contemporaneous)
      stan <- rstan::log_prob(fit$stan_fit,
        rstan::unconstrain_pars(fit$stan_fit, pars),
        adjust_transform = FALSE
      )
      Y_full <- fit$arguments$data
      Y_full[cbind(modeled$time, modeled$variable_id)] <- draws$Y_mis[s, ]
      r <- var_log_density(
        Y_full, draws$Beta[s, , ], draws$mu[s, ], draws$Sigma[1, , ],
        fit$arguments$has_prev, priors
      )
      c(stan = stan, r = r)
    }, numeric(2))
    expect_gt(max(abs(diff(log_densities["stan", ]))), 0.1)
    expect_equal(
      diff(log_densities["stan", ]), diff(log_densities["r", ]),
      tolerance = 1e-6
    )
  }
})

test_that("fits store which cells were missing", {
  skip_on_cran()
  Y <- missing_example()
  fit <- fit_missing(Y, return_all = FALSE)
  expect_equal(nrow(fit$arguments$missing), sum(is.na(Y)))
  expect_null(fit$arguments$data)
  expect_true(.has_missing(fit))

  fit <- fit_missing(Y)
  expect_equal(is.na(fit$arguments$data), is.na(Y), ignore_attr = TRUE)
  expect_error(lfo.stan_gvar(fit), "missing values")
  expect_error(.gqs_data(fit, 0, NULL, 0), "missing values")

  # complete data and prior-only fits
  fit <- fit_missing(as.matrix(ts_data[1:24, 1:3]))
  expect_false(.has_missing(fit))
  expect_equal(fit$stan_fit@par_dims$Y_mis, 0)
  fit <- fit_missing(Y, prior_only = TRUE)
  expect_false(.has_missing(fit))
})

test_that("a single variable and a single missing cell work", {
  skip_on_cran()
  Y <- as.matrix(ts_data[1:24, 1, drop = FALSE])
  Y[5, 1] <- NA
  for (cov_prior in c("IW", "LKJ")) {
    fit <- fit_missing(Y, cov_prior = cov_prior)
    expect_equal(dim(rstan::extract(fit$stan_fit, "Y_mis")$Y_mis), c(25, 1))
  }
})

test_that("missing values are imputed close to their true values", {
  skip_on_cran()
  Beta <- matrix(c(0.7, 0.2, 0, 0.6), 2)
  Sigma <- matrix(c(1, 0.8, 0.8, 1), 2)
  set.seed(1)
  complete <- as.matrix(simulate_gvar(Beta, Sigma, n_t = 200, mu = c(50, -5)))
  Y <- complete
  Y[sample(2:200, 30), 1] <- NA
  Y[sample(2:200, 15), ] <- NA
  fit <- suppressWarnings(stan_gvar(Y, n_chains = 2, refresh = 0, seed = 1))
  cells <- fit$arguments$missing
  draws <- rstan::extract(fit$stan_fit, "Y_mis")$Y_mis
  k <- cells$variable_id
  draws <- sweep(sweep(draws, 2, fit$arguments$scale[k], "*"), 2,
    fit$arguments$center[k], "+")
  truth <- complete[cbind(cells$time, k)]
  interval <- apply(draws, 2, stats::quantile, c(0.025, 0.975))
  covered <- mean(truth > interval[1, ] & truth < interval[2, ])
  expect_gt(covered, 0.85)
  # better than imputing the observed mean
  center <- fit$arguments$center[k]
  expect_lt(mean((colMeans(draws) - truth)^2), 0.7 * mean((center - truth)^2))
})

test_that("forecasts with missing values are rejected", {
  Y <- missing_example()
  expect_error(
    stan_gvar(Y, ahead = 1, rmv_overnight = TRUE, beep = rep(1:6, 4),
      cov_prior = "LKJ"),
    "not available for data with missing values"
  )
})
