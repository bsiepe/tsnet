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
