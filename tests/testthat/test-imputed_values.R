# fit without draws: a missing value in the unused first row and two imputed
# values, in variables with different units
imputed_fit <- function(...) {
  Y <- matrix(0, 6, 2, dimnames = list(NULL, c("a", "b")))
  Y[1, 1] <- NA
  Y[3, 2] <- NA
  Y[5, 1] <- NA
  arguments <- list(
    p = 2, n_t = 6, prior_only = FALSE,
    center = c(a = 100, b = -1), scale = c(a = 10, b = 0.1),
    missing = .missing_cells(Y, used = c(FALSE, rep(TRUE, 5)))
  )
  changes <- list(...)
  arguments[names(changes)] <- changes
  structure(
    list(stan_fit = NULL, arguments = arguments),
    class = c("tsnet_fit", "list")
  )
}

# first column: b at time 3, second column: a at time 5
imputed_draws <- function(fit, par) {
  stopifnot(par == "Y_mis")
  cbind(seq(-1, 1, length.out = 101), seq(0, 2, length.out = 101))
}

test_that("imputed_values summarizes the draws on both scales", {
  local_mocked_bindings(
    .extract_draws = imputed_draws,
    .saved_pars = function(fit) "Y_mis"
  )
  draws <- imputed_draws(NULL, "Y_mis")

  res <- imputed_values(imputed_fit(), scale = "transformed")
  expect_equal(res$time, c(1, 3, 5))
  expect_equal(res$variable, c("a", "b", "a"))
  expect_equal(res$variable_id, c(1, 2, 1))
  expect_equal(res$mean, c(NA, 0, 1))
  expect_equal(res$sd, c(NA, sd(draws[, 1]), sd(draws[, 2])))
  expect_equal(res$lower, c(NA, -0.95, 0.05))
  expect_equal(res$upper, c(NA, 0.95, 1.95))

  # b: -1 + 0.1 * draws, a: 100 + 10 * draws
  original <- imputed_values(imputed_fit())
  expect_equal(original[, 1:3], res[, 1:3])
  expect_equal(original$mean, c(NA, -1, 110))
  expect_equal(original$sd, res$sd * c(NA, 0.1, 10))
  expect_equal(original$lower, c(NA, -1.095, 100.5))
  expect_equal(original$upper, c(NA, -0.905, 119.5))

  # a large center does not reduce the precision of the SD
  large <- imputed_values(imputed_fit(center = c(a = 1e15, b = -1e15)))
  expect_equal(large$sd, original$sd)
})

test_that("imputed_values works without imputed values", {
  columns <- c("time", "variable", "variable_id", "mean", "sd", "lower", "upper")

  # complete data
  complete <- .missing_cells(matrix(0, 6, 2), used = rep(TRUE, 6))
  res <- imputed_values(imputed_fit(missing = complete))
  expect_equal(nrow(res), 0)
  expect_named(res, columns)

  # missing values only in rows that are not used
  unused <- imputed_fit()$arguments$missing[1, ]
  res <- imputed_values(imputed_fit(missing = unused))
  expect_equal(nrow(res), 1)
  expect_named(res, columns)
  expect_true(is.na(res$mean))
})

test_that("imputed_values rejects unsuitable input", {
  expect_error(imputed_values(list()), "'tsnet_fit' object")
  expect_error(imputed_values(imputed_fit(prior_only = TRUE)), "prior-only")
  expect_error(imputed_values(imputed_fit(), scale = "raw"), "should be one of")
  # fits from versions without support for missing values
  old <- imputed_fit()
  old$arguments$missing <- NULL
  expect_error(imputed_values(old), "Refit the model")
  # draws of the missing values not saved
  local_mocked_bindings(.saved_pars = function(fit) c("Beta", "lp__"))
  expect_error(imputed_values(imputed_fit()), "no draws of 'Y_mis'")
})

test_that("print reports missing values", {
  expect_output(
    .print_missing(imputed_fit()),
    "Missing values: 3 of 12 values, of which 2 were imputed.*Rows not used: 1 "
  )
  # no unused rows
  imputed <- imputed_fit()$arguments$missing[2:3, ]
  out <- capture.output(.print_missing(imputed_fit(missing = imputed)))
  expect_match(out[2], "2 of 12 values, of which 2 were imputed")
  expect_length(out, 2)

  complete <- .missing_cells(matrix(0, 6, 2), used = rep(TRUE, 6))
  expect_silent(.print_missing(imputed_fit(missing = complete)))
  old <- imputed_fit()
  old$arguments$missing <- NULL
  expect_silent(.print_missing(old))
})
