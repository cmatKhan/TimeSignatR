# Basic tests for time conversion functions

test_that("time_to_decimal handles numeric input", {
  expect_equal(time_to_decimal(14.5), 14.5)
  expect_equal(time_to_decimal(0), 0)
  expect_equal(time_to_decimal(23.99), 23.99)
})

test_that("time_to_decimal handles character input", {
  expect_equal(time_to_decimal("14:30"), 14.5)
  expect_equal(time_to_decimal("00:00"), 0)
  expect_equal(time_to_decimal("23:45"), 23.75)
})

test_that("time_to_xy creates unit circle coordinates", {
  xy <- time_to_xy(0)
  expect_equal(dim(xy), c(1, 2))
  expect_equal(colnames(xy), c("timeX", "timeY"))

  # Midnight should be at (0, 1)
  expect_equal(as.numeric(xy[1, "timeX"]), 0, tolerance = 1e-10)
  expect_equal(as.numeric(xy[1, "timeY"]), 1, tolerance = 1e-10)

  # 6 AM should be at (1, 0)
  xy6 <- time_to_xy(6)
  expect_equal(as.numeric(xy6[1, "timeX"]), 1, tolerance = 1e-10)
  expect_equal(as.numeric(xy6[1, "timeY"]), 0, tolerance = 1e-10)
})

test_that("xy_to_decimal is inverse of time_to_xy", {
  times <- c(0, 6, 12, 18, 3.5, 14.75)
  xy <- time_to_xy(times)
  recovered <- xy_to_decimal(xy)

  expect_equal(recovered, times, tolerance = 1e-6)
})

test_that("circular time functions handle vectors", {
  times <- c(0, 6, 12, 18)
  xy <- time_to_xy(times)

  expect_equal(nrow(xy), 4)
  expect_equal(ncol(xy), 2)

  recovered <- xy_to_decimal(xy)
  expect_equal(recovered, times, tolerance = 1e-10)
})
