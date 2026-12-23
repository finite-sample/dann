test_that("held-out errors use the original labels for both classifiers", {
  set.seed(19)
  x <- matrix(rnorm(240), 80, 3)
  y <- as.integer(x[, 1] + 0.5 * x[, 2] > 0) + 1L
  train <- 1:60
  score <- function(labels, method, truth = labels[-train]) {
    set.seed(8)
    score_dann_subspace(
      x[train, ],
      labels[train],
      metric_neighbors = 20,
      k = 3,
      method = method,
      newdata = x[-train, ],
      new_labels = truth
    )
  }
  for (method in c("knn", "dann")) {
    ref <- score(y, method)
    expect_lt(min(ref$errors), 20)
    for (labels in list(y - 1L, 10L * y, y - 4L)) {
      expect_equal(score(labels, method)$errors, ref$errors)
    }
    expect_equal(as.vector(score(y, method, rep(99L, 20))$errors), rep(20, 3))
  }

  # Count votes directly from distances in the three-dimensional projection.
  fit <- score(10L * y, "knn")
  z <- scale(x, fit$centers, fit$scale) %*% fit$vectors
  distances <- as.matrix(dist(z))[-train, train]
  votes <- apply(distances, 1, function(d) median(y[train][order(d)[1:3]]))
  expect_equal(unname(fit$errors[3, 1]), sum(votes != y[-train]))
})

test_that("a misspelled classifier and mismatched held-out labels are rejected", {
  x <- as.matrix(iris[, 1:4])
  y <- as.integer(iris$Species)
  expect_error(score_dann_subspace(x, y, method = "knnn"), "method")
  expect_error(
    score_dann_subspace(x, y, newdata = x[1:3, ], new_labels = 1L),
    "new_labels"
  )
  expect_error(score_dann_subspace(x, y, new_labels = y), "newdata")
})

test_that("all DANN paths resolve the same integer neighborhood", {
  set.seed(19)
  x <- matrix(rnorm(251 * 3), 251, 3)
  y <- as.integer(x[, 1] > 0) + 1L
  expect_equal(fit_dann_subspace(x, y)$metric_neighbors, 50)
  expect_equal(
    score_dann_subspace(x, y, method = "dann")$errors,
    score_dann_subspace(x, y, method = "dann", metric_neighbors = 50)$errors
  )
  expect_error(
    score_dann_subspace(x, y, metric_neighbors = 50.2),
    "metric_neighbors"
  )
})

test_that("selection and prediction honor separate iteration settings", {
  set.seed(2)
  all_x <- matrix(rnorm(600), 120, 5)
  x <- all_x[1:80, ]
  y <- as.integer(x[, 1] * x[, 2] + x[, 3] > 0.2) + 1L
  query <- all_x[81:120, ]
  set.seed(51)
  fit <- fit_dann_subspace(
    x,
    y,
    iterations = 3,
    projection_iterations = 2,
    metric_neighbors = 20
  )
  expect_equal(summary(fit)$iterations, 3)
  expect_equal(summary(fit)$projection_iterations, 2)
  selection <- function(iterations, projection_iterations) {
    set.seed(51)
    score_dann_subspace(
      scale(x, FALSE, fit$scale),
      y,
      metric_neighbors = 20,
      method = "dann",
      iterations = iterations,
      projection_iterations = projection_iterations
    )$errors
  }
  expect_equal(fit$errors[[1]], selection(3, 2))
  expect_false(identical(fit$errors[[1]], selection(1, 2)))
  expect_false(identical(fit$errors[[1]], selection(3, 1)))
  projected <- scale(query, FALSE, fit$scale) %*% fit$projection
  direct <- function(iterations) {
    set.seed(41)
    predict(
      dann(fit$training, y, metric_neighbors = 20, iterations = iterations),
      projected
    )
  }
  expected <- direct(3)
  expect_false(identical(expected, direct(1)))
  set.seed(41)
  expect_equal(predict(fit, query), expected)
  set.seed(51)
  expect_equal(
    predict(
      fit_dann_subspace(
        x,
        y,
        metric_neighbors = 20,
        iterations = 3,
        projection_iterations = 2
      ),
      query
    ),
    expected
  )
  expect_error(predict(fit_dann_subspace(x, y, itre = 2), query), "unused")
  expect_error(predict(fit, query, itre = 2), "unused")
})

test_that("small samples and projection options are checked before fitting", {
  x <- as.matrix(iris[c(1:10, 51:60), 1:4])
  y <- rep(0:1, each = 10)
  expect_equal(fit_dann_subspace(x, y)$metric_neighbors, nrow(x) - 1L)
  expect_error(score_dann_subspace(x, y, metric_neighbors = 21), "exceed")
  expect_error(
    score_dann_subspace(x, y, projection_iterations = 0),
    "projection_iterations"
  )
  expect_error(score_dann_subspace(x, y, fullw = TRUE), "unused")
  expect_error(score_dann_subspace(x, y, scalar = FALSE), "unused")
  expect_error(score_dann_subspace(x, y, iterations = 2), "iterations")
  expect_error(score_dann_subspace(x, y, dimensions = 0), "dimensions")
  expect_error(
    score_dann_subspace(x, y, newdata = x[, 4:1], new_labels = y),
    "order"
  )
})

test_that("projection and classification allocate scratch for wide inputs", {
  set.seed(9)
  x <- matrix(rnorm(48), 6, 8)
  y <- rep(1:2, 3)
  expect_true(all(is.finite(score_dann_subspace(x, y, k = 1)$values)))
  expect_length(predict(dann(x, y, k = 1), x[1, , drop = FALSE]), 1)
})

test_that("direct fitting protects the native call from invalid counts", {
  x <- as.matrix(iris[, 1:4])
  y <- as.integer(iris$Species)
  expect_error(dann(x, y = y, epsilon = numeric()), "epsilon")
  expect_error(loo_predict(dann(x, y = y, k = nrow(x))), "neighbors")
})

test_that("leave-one-out matches removing each row at every iteration", {
  for (seed in c(1, 22)) {
    set.seed(seed)
    x <- matrix(rnorm(80), 20)
    y <- sample(1:2, 20, replace = TRUE)
    for (iterations in 1:3) {
      for (size in list(NULL, 10)) {
        expected <- vapply(
          seq_len(nrow(x)),
          function(i) {
            predict(
              dann(
                x[-i, ],
                y[-i],
                metric_neighbors = size,
                iterations = iterations
              ),
              x[i, , drop = FALSE]
            )
          },
          numeric(1)
        )
        actual <- loo_predict(dann(
          x,
          y = y,
          metric_neighbors = size,
          iterations = iterations
        ))
        expect_equal(as.vector(actual), expected)
      }
    }
  }
  expect_error(loo_predict(dann(x, y = y, metric_neighbors = 20)), "exceed")
  expect_error(
    score_dann_subspace(x, y, method = "dann", metric_neighbors = 20),
    "exceed"
  )
  expect_equal(nrow(predict(dann(x, y, metric_neighbors = 20), x)), 20)
})
