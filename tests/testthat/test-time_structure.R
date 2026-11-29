test_that(".time_structure keeps all transitions by default", {
  expect_equal(.time_structure(NULL, NULL, 5, FALSE), c(0, 1, 1, 1, 1))
  expect_equal(.time_structure(NULL, NULL, 5, TRUE), c(0, 1, 1, 1, 1))
  expect_equal(.time_structure(NULL, NULL, 1, TRUE), 0)
  # without rmv_overnight, day boundaries do not matter
  expect_equal(.time_structure(rep(1:3, 2), NULL, 6, FALSE), c(0, rep(1, 5)))
})

test_that(".time_structure finds day boundaries from beep resets", {
  beep <- rep(1:4, 3)
  expect_equal(
    .time_structure(beep, NULL, 12, TRUE),
    rep(c(0, 1, 1, 1), 3)
  )
  # the first day may start at any beep
  expect_silent(res <- .time_structure(c(3, 4, 1, 2, 3), NULL, 5, TRUE))
  expect_equal(res, c(0, 1, 0, 1, 1))
  # beep numbers may start at 0
  expect_equal(.time_structure(rep(0:2, 2), NULL, 6, TRUE), c(0, 1, 1, 0, 1, 1))
})

test_that(".time_structure matches the old rule for regular beeps", {
  beep <- c(2:5, rep(1:5, 3), 1:3)
  old <- as.integer(beep > min(beep))
  old[1] <- 0L
  expect_equal(.time_structure(beep, NULL, length(beep), TRUE), old)
})

test_that(".time_structure uses day for day boundaries", {
  beep <- c(1, 2, 3, 2, 3, 1, 2)
  day <- c(1, 1, 1, 2, 2, 3, 3)
  expect_warning(
    res <- .time_structure(beep, day, 7, TRUE),
    "row\\(s\\) 4 start above"
  )
  expect_equal(res, c(0, 1, 1, 0, 1, 0, 1))

  # a day that ends early followed by one that starts late is unambiguous
  # (day 3 shows that beep numbers restart per day)
  beep <- c(1, 2, 3, 5, 6, 1, 2)
  day <- c(1, 1, 2, 2, 2, 3, 3)
  expect_warning(
    expect_warning(
      res <- .time_structure(beep, day, 7, TRUE),
      "increases by more than 1 at row\\(s\\) 4"
    ),
    "row\\(s\\) 3 start above"
  )
  expect_equal(res, c(0, 1, 0, 1, 1, 0, 1))
  beep <- beep[1:5]
  # without day, this looks like one day with a gap
  expect_warning(
    res <- .time_structure(beep, NULL, 5, TRUE),
    "at row\\(s\\) 4"
  )
  expect_equal(res, c(0, 1, 1, 1, 1))

  # beep numbers running on across days are not late day starts
  expect_silent(
    res <- .time_structure(1:9, rep(1:3, each = 3), 9, TRUE)
  )
  expect_equal(res, rep(c(0, 1, 1), 3))
})

test_that(".time_structure supports one observation per day", {
  expect_equal(.time_structure(NULL, 1:4, 4, FALSE), c(0, 1, 1, 1))
  expect_warning(
    res <- .time_structure(NULL, c(1, 2, 4, 5), 4, FALSE),
    "missed days"
  )
  expect_equal(res, c(0, 1, 1, 1))
  expect_error(.time_structure(NULL, 1:4, 4, TRUE), "every transition")
  expect_error(.time_structure(NULL, c(1, 1, 2), 3, FALSE), "only once")
})

test_that(".time_structure warns about dropped beeps", {
  expect_warning(
    .time_structure(c(1, 2, 4, 1, 2), NULL, 5, TRUE),
    "at row\\(s\\) 3\\."
  )
  expect_warning(
    .time_structure(c(1, 2, 3, 2, 3), NULL, 5, TRUE),
    "row\\(s\\) 4 start above the smallest beep number \\(1\\)"
  )
  # also without rmv_overnight
  expect_warning(
    .time_structure(c(1, 2, 4, 1, 2), NULL, 5, FALSE),
    "increases by more than 1"
  )
  expect_match(.format_rows(1:7), "1, 2, 3, 4, 5, ... \\(7 in total\\)")
})

test_that(".time_structure validates its input", {
  expect_error(.time_structure(1:3, NULL, 4, TRUE), "one element per row")
  expect_error(.time_structure(c(1, NA, 3), NULL, 3, TRUE), "without missing")
  expect_error(.time_structure(c(1, 2.5, 3), NULL, 3, TRUE), "integers")
  expect_error(.time_structure(c("1", "2"), NULL, 2, TRUE), "integers")
  expect_error(.time_structure(NULL, c(2, 1, 3), 3, FALSE), "non-decreasing")
  expect_error(
    .time_structure(c(1, 1, 2), c(1, 1, 1), 3, TRUE),
    "increase within each day"
  )
})

test_that(".fit_has_prev falls back to the old rule for old fits", {
  new_fit <- list(arguments = list(has_prev = c(0L, 1L, 0L)))
  expect_equal(.fit_has_prev(new_fit), c(0L, 1L, 0L))

  old_fit <- list(arguments = list(
    n_t = 5, fn_args = list(beep = c(2, 3, 1, 2, 3))
  ))
  expect_equal(.fit_has_prev(old_fit), c(0L, 1L, 0L, 1L, 1L))
  old_fit$arguments$fn_args$beep <- NULL
  expect_equal(.fit_has_prev(old_fit), c(0L, 1L, 1L, 1L, 1L))
})
