test_that("equidistant neighbors determine the prediction in either row order", {
  x <- matrix(c(rep(99, 5), rep(-1, 25), rep(1, 25)))
  y <- rep(1:2, c(5, 50))
  for (rows in list(1:55, 55:1)) {
    expect_equal(as.vector(dann(x[rows, , drop = FALSE], matrix(0), y[rows])), 2)
  }
})

test_that("both distance routines use uniform weights at a common radius", {
  x <- matrix(c(-2, -2, 2, 2, 10))
  y <- c(1, 2, 1, 2, 1)
  # Each class has mean zero and variance four among the nearest four.
  for (full in c(FALSE, TRUE)) {
    fixed <- nndist(x, y, 0, k = 4, fullw = full)
    shrinking <- nndist2(x, y, 0, kmetric = 4, fullw = full)
    expect_equal(fixed$weight, c(1, 1, 1, 1, 25))
    expect_equal(shrinking$weight, c(1, 1, 1, 1, 25)[shrinking$which])
  }
})

test_that("a single neighbor can define the metric away from the query", {
  x <- matrix(c(100, 1, 2, 3))
  y <- c(1, 2, 2, 1)
  expect_equal(as.vector(dann(x, matrix(1.1), y, k = 1, kmetric = 1)), 2)
  expect_true(all(is.finite(nndist2(x, y, 1.1, kmetric = 1)$weight)))
})
