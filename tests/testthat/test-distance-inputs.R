test_that("both distance routines keep the full metric in row order", {
  set.seed(11)
  x <- matrix(rnorm(240), 80)
  y <- rep(1:2, 40)
  fixed <- dann_distances(x, y, metric_neighbors = 30, covariance = "full")
  shrinking <- shrinking_dann_distances(
    x,
    y,
    metric_neighbors = 30,
    covariance = "full"
  )
  expect_equal(shrinking$dist, fixed$dist[shrinking$which])
  expect_equal(shrinking$weight, fixed$weight[shrinking$which])
})

test_that("class projections can have more rows than the predictor count", {
  set.seed(38)
  x <- matrix(rnorm(180), 90, 2)
  y <- rep(c(-5L, 0L, 8L, 20L, 43L), 18)
  query <- c(0.1, -0.2)
  fixed <- dann_distances(
    x,
    y,
    query,
    metric_neighbors = 50,
    epsilon = 0.4,
    covariance = "full"
  )
  shrinking <- shrinking_dann_distances(
    x,
    y,
    query,
    metric_neighbors = 50,
    epsilon = 0.4,
    covariance = "full"
  )
  delta <- sweep(x, 2, query)
  inverse <- solve(fixed$covw)
  distance <- rowSums((delta %*% inverse) * delta)
  separation <- rowSums((delta %*% inverse %*% t(fixed$means))^2)
  expected <- separation + 0.4 * distance
  expect_equal(fixed$weight, expected)
  expect_equal(shrinking$weight, expected[shrinking$which])
  expect_equal(
    predict(
      dann(
        x,
        y,
        k = 1,
        metric_neighbors = 50,
        epsilon = 0.4,
        covariance = "full"
      ),
      matrix(query, 1)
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
        shrinking_dann_distances(
          x,
          y,
          ...,
          metric_neighbors = 40,
          covariance = if (full) "full" else "diagonal",
          iterations = 3,
          rate = rate
        )
      }
      held <- fit(x, y, exclude_row = i)
      omitted <- fit(x[-i, ], y[-i], newdata = x[i, ])
      expect_equal(held$kback[1], 3)
      expect_equal(held$means, omitted$means)
      expect_equal(held$covw, omitted$covw)
    }
  }
})

test_that("distance inputs cannot index outside training data", {
  x <- iris[, 1:4]
  y <- as.integer(iris$Species)
  for (distance in list(dann_distances, shrinking_dann_distances)) {
    expect_error(distance(x, y, exclude_row = -1), "exclude_row")
    expect_error(distance(x, y, exclude_row = 151), "exclude_row")
    expect_error(distance(x, y, exclude_row = 1.5), "exclude_row")
    expect_error(distance(x, y[-1]), "y")
    expect_error(distance(x, y, newdata = x[1:2, ]), "one query")
    expect_error(distance(x, y, newdata = x[1, 4:1]), "order")
    expect_error(distance(x, y, newdata = x[1, ], exclude_row = 1), "either")
    expect_error(distance(x, y, epsilon = c(1, 2)), "epsilon")
  }
  expect_error(
    dann_distances(x, y, exclude_row = 1, metric_neighbors = 150),
    "available"
  )
  expect_error(
    shrinking_dann_distances(x, y, exclude_row = 1, metric_neighbors = 150),
    "available"
  )
  expect_error(
    shrinking_dann_distances(x, y, metric_neighbors = 5, stop_neighbors = 5),
    "stop_neighbors"
  )
  expect_error(shrinking_dann_distances(x, y, rate = 0), "rate")
})

test_that("the shrinking default runs on small samples", {
  x <- as.matrix(iris[c(1:4, 51:54), 1:4])
  expect_equal(shrinking_dann_distances(x, rep(1:2, each = 4))$kback[1], 1)
})

test_that("local subspaces use each training row once, including wide inputs", {
  set.seed(17)
  x <- matrix(rnorm(48), 6, 8)
  y <- rep(c(2L, 7L), 3)
  expect_length(shrinking_dann_distances(x, y)$dist, 6)
  for (leave_one_out in c(FALSE, TRUE)) {
    matrices <- lapply(seq_len(nrow(x)), function(i) {
      rows <- if (leave_one_out) -i else seq_len(nrow(x))
      fit <- dann_distances(
        x[rows, ],
        y[rows],
        x[i, ],
        metric_neighbors = 4,
        covariance = "scalar"
      )
      crossprod(fit$means)
    })
    expect_silent(
      between <- average_dann_scatter(
        x,
        y,
        metric_neighbors = 4,
        leave_one_out = leave_one_out
      )
    )
    expect_equal(between, Reduce("+", matrices) / nrow(x))
    expect_silent(
      points <- dann_direction_endpoints(
        x,
        y,
        metric_neighbors = 4,
        leave_one_out = leave_one_out
      )
    )
    expect_equal(dim(points), c(6, 16))
    expect_equal((points[, 1:8] + points[, 9:16]) / 2, x)
    expected <- vapply(
      matrices,
      function(m) eigen(m, symmetric = TRUE)$values[1],
      numeric(1)
    )
    expect_equal(rowSums((points[, 1:8] - points[, 9:16])^2), expected)
  }
})

test_that("full covariance reaches local subspace estimation", {
  set.seed(55)
  x <- matrix(rnorm(120), 40, 3)
  y <- rep(1:2, 20)
  actual <- average_dann_scatter(
    x,
    y,
    metric_neighbors = 20,
    covariance = "full",
    iterations = 2
  )
  reference <- lapply(seq_len(nrow(x)), function(i) {
    crossprod(
      dann_distances(
        x,
        y,
        x[i, ],
        metric_neighbors = 20,
        covariance = "full",
        iterations = 2
      )$means
    )
  })
  expect_equal(actual, Reduce("+", reference) / nrow(x))
  expect_false(isTRUE(all.equal(
    actual,
    average_dann_scatter(x, y, metric_neighbors = 20, iterations = 2)
  )))
})

test_that("covariance conflicts and ambiguous leave-out requests are explicit", {
  x <- iris[, 1:4]
  y <- as.integer(iris$Species)
  for (distance in list(dann, dann_distances, shrinking_dann_distances)) {
    expect_error(distance(x, y = y, covariance = "both"), "covariance")
  }
  for (estimate in list(dann_direction_endpoints, average_dann_scatter)) {
    expect_error(estimate(x, y, leave_one_out = 1), "leave_one_out")
    expect_error(estimate(x, iris$Species), "y")
  }
  expect_equal(colnames(average_dann_scatter(x, y)), names(x))
  expect_equal(
    colnames(dann_direction_endpoints(x, y))[1:4],
    paste0("plus_", names(x))
  )
})
