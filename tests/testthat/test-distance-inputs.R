test_that("both distance routines keep the full metric in row order", {
  set.seed(11)
  x <- matrix(rnorm(240), 80)
  y <- rep(1:2, 40)
  fixed <- nndist(x, y, k = 30, fullw = TRUE)
  shrinking <- nndist2(x, y, kmetric = 30, fullw = TRUE)
  expect_equal(shrinking$dist, fixed$dist[shrinking$which])
  expect_equal(shrinking$weight, fixed$weight[shrinking$which])
})

test_that("class projections can have more rows than the predictor count", {
  set.seed(38)
  x <- matrix(rnorm(180), 90, 2)
  y <- rep(c(-5L, 0L, 8L, 20L, 43L), 18)
  query <- c(0.1, -0.2)
  fixed <- nndist(x, y, query, k = 50, epsilon = 0.4, fullw = TRUE)
  shrinking <- nndist2(x, y, query, kmetric = 50, epsilon = 0.4, fullw = TRUE)
  delta <- sweep(x, 2, query)
  inverse <- solve(fixed$covw)
  distance <- rowSums((delta %*% inverse) * delta)
  separation <- rowSums((delta %*% inverse %*% t(fixed$means))^2)
  expected <- separation + 0.4 * distance
  expect_equal(fixed$weight, expected)
  expect_equal(shrinking$weight, expected[shrinking$which])
  expect_equal(
    dann(
      x,
      matrix(query, 1),
      y,
      k = 1,
      kmetric = 50,
      epsilon = 0.4,
      fullw = TRUE
    )[[1, 1]],
    y[which.min(expected)]
  )
})

test_that("a held-out training row stays excluded on later passes", {
  set.seed(21)
  x <- matrix(rnorm(240), 80)
  y <- rep(1:2, 40)
  i <- 17
  for (full in c(TRUE, FALSE)) {
    for (rate in c(0.5, 1)) {
      fit <- function(x, y, ...) {
        nndist2(x, y, ..., kmetric = 40, fullw = full, iter = 3, rate = rate)
      }
      held <- fit(x, y, cv = i)
      omitted <- fit(x[-i, ], y[-i], x0 = x[i, ])
      expect_equal(held$kback[1], 3)
      expect_equal(held$means, omitted$means)
      expect_equal(held$covw, omitted$covw)
    }
  }
})

test_that("distance inputs cannot index outside training data", {
  x <- iris[, 1:4]
  y <- as.integer(iris$Species)
  for (distance in list(nndist, nndist2)) {
    expect_error(distance(x, y, cv = -1), "cv")
    expect_error(distance(x, y, cv = 151), "cv")
    expect_error(distance(x, y, cv = 1.5), "cv")
    expect_error(distance(x, y[-1]), "y")
    expect_error(distance(x, y, x0 = x[1:2, ]), "one query")
    expect_error(distance(x, y, x0 = x[1, 4:1]), "order")
    expect_error(distance(x, y, x0 = x[1, ], cv = 1), "either")
    expect_error(distance(x, y, epsilon = c(1, 2)), "epsilon")
  }
  expect_error(nndist(x, y, cv = 1, k = 150), "available")
  expect_error(nndist2(x, y, cv = 1, kmetric = 150), "available")
  expect_error(nndist2(x, y, kmetric = 5, ktarget = 5), "ktarget")
  expect_error(nndist2(x, y, rate = 0), "rate")
})

test_that("the shrinking default runs on small samples", {
  x <- as.matrix(iris[c(1:4, 51:54), 1:4])
  expect_equal(nndist2(x, rep(1:2, each = 4))$kback[1], 1)
})
