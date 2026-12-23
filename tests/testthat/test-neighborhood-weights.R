test_that("equidistant neighbors determine the prediction in either row order", {
  x <- matrix(c(rep(99, 5), rep(-1, 25), rep(1, 25)))
  y <- rep(1:2, c(5, 50))
  for (rows in list(1:55, 55:1)) {
    expect_equal(
      as.vector(predict(dann(x[rows, , drop = FALSE], y[rows]), matrix(0))),
      2
    )
  }
})

test_that("both distance routines use uniform weights at a common radius", {
  x <- matrix(c(-2, -2, 2, 2, 10))
  y <- c(1, 2, 1, 2, 1)
  # Each class has mean zero and variance four among the nearest four.
  for (full in c(FALSE, TRUE)) {
    fixed <- dann_distances(
      x,
      y,
      0,
      metric_neighbors = 4,
      covariance = if (full) "full" else "diagonal"
    )
    shrinking <- shrinking_dann_distances(
      x,
      y,
      0,
      metric_neighbors = 4,
      covariance = if (full) "full" else "diagonal"
    )
    expect_equal(fixed$weight, c(1, 1, 1, 1, 25))
    expect_equal(shrinking$weight, c(1, 1, 1, 1, 25)[shrinking$which])
  }
})

test_that("a single neighbor can define the metric away from the query", {
  x <- matrix(c(100, 1, 2, 3))
  y <- c(1, 2, 2, 1)
  expect_equal(
    as.vector(predict(dann(x, y, k = 1, metric_neighbors = 1), matrix(1.1))),
    2
  )
  expect_true(all(is.finite(
    shrinking_dann_distances(x, y, 1.1, metric_neighbors = 1)$weight
  )))
})
