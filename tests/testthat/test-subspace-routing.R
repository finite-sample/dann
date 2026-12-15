test_that("held-out errors use the original labels for both classifiers", {
  set.seed(19)
  x <- matrix(rnorm(240), 80, 3)
  y <- as.integer(x[, 1] + 0.5 * x[, 2] > 0) + 1L
  train <- 1:60
  score <- function(labels, method, truth = labels[-train]) {
    set.seed(8)
    dannsub(
      x[train, ],
      labels[train],
      km = 20,
      k = 3,
      method = method,
      xnew = x[-train, ],
      ynew = truth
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
  expect_error(dannsub(x, y, method = "knnn"), "method")
  expect_error(dannsub(x, y, xnew = x[1:3, ], ynew = 1L), "ynew")
  expect_error(dannsub(x, y, ynew = y), "xnew")
})

test_that("all DANN paths resolve the same integer neighborhood", {
  set.seed(19)
  x <- matrix(rnorm(251 * 3), 251, 3)
  y <- as.integer(x[, 1] > 0) + 1L
  expect_equal(fit_dann_subspace(x, y)$kmetric, 50)
  expect_equal(
    dannsub(x, y, method = "dann")$errors,
    dannsub(x, y, method = "dann", km = 50)$errors
  )
  expect_error(dannsub(x, y, km = 50.2), "km")
})

test_that("selection and prediction honor separate iteration settings", {
  set.seed(2)
  all_x <- matrix(rnorm(600), 120, 5)
  x <- all_x[1:80, ]
  y <- as.integer(x[, 1] * x[, 2] + x[, 3] > 0.2) + 1L
  query <- all_x[81:120, ]
  set.seed(51)
  fit <- fit_dann_subspace(x, y, iter = 3, iter.sub = 2, kmetric = 20)
  expect_equal(summary(fit)$iter, 3)
  expect_equal(summary(fit)$iter.sub, 2)
  selection <- function(iter, iter.sub) {
    set.seed(51)
    dannsub(
      scale(x, FALSE, fit$scale),
      y,
      km = 20,
      method = "dann",
      iter = iter,
      iter.sub = iter.sub
    )$errors
  }
  expect_equal(fit$errors[[1]], selection(3, 2))
  expect_false(identical(fit$errors[[1]], selection(1, 2)))
  expect_false(identical(fit$errors[[1]], selection(3, 1)))
  projected <- scale(query, FALSE, fit$scale) %*% fit$projection
  direct <- function(iter) {
    set.seed(41)
    dann(fit$training, projected, y, kmetric = 20, iter = iter)
  }
  expected <- direct(3)
  expect_false(identical(expected, direct(1)))
  set.seed(41)
  expect_equal(predict(fit, query), expected)
  set.seed(51)
  expect_equal(
    dannsubauto(x, query, y, kmetric = 20, iter = 3, iter.sub = 2),
    expected
  )
  expect_error(dannsubauto(x, query, y, itre = 2), "unused")
  expect_error(predict(fit, query, itre = 2), "unused")
})

test_that("small samples and projection options are checked before fitting", {
  x <- as.matrix(iris[c(1:10, 51:60), 1:4])
  y <- rep(0:1, each = 10)
  expect_equal(fit_dann_subspace(x, y)$kmetric, nrow(x) - 1L)
  expect_error(dannsub(x, y, km = 21), "exceed")
  expect_error(dannsub(x, y, iter.sub = 0), "iter.sub")
  expect_error(dannsub(x, y, fullw = TRUE), "fullw")
  expect_error(dannsub(x, y, scalar = FALSE), "scalar")
  expect_error(dannsub(x, y, iter = 2), "iter")
  expect_error(dannsub(x, y, dims = 0), "dims")
  expect_error(dannsub(x, y, xnew = x[, 4:1], ynew = y), "order")
})

test_that("projection and classification allocate scratch for wide inputs", {
  set.seed(9)
  x <- matrix(rnorm(48), 6, 8)
  y <- rep(1:2, 3)
  expect_true(all(is.finite(dannsub(x, y, k = 1)$values)))
  expect_length(dann(x, x[1, , drop = FALSE], y, k = 1), 1)
})

test_that("direct fitting protects the native call from invalid counts", {
  x <- as.matrix(iris[, 1:4])
  y <- as.integer(iris$Species)
  expect_error(dann(x, y = y, epsilon = numeric()), "epsilon")
  expect_error(dann(x, y = y, cv = TRUE, k = nrow(x)), "neighbors")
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
            dann(
              x[-i, ],
              x[i, , drop = FALSE],
              y[-i],
              kmetric = size,
              iter = iterations
            )
          },
          numeric(1)
        )
        actual <- dann(x, y = y, cv = TRUE, kmetric = size, iter = iterations)
        expect_equal(as.vector(actual), expected)
      }
    }
  }
  expect_error(dann(x, y = y, cv = TRUE, kmetric = 20), "exceed")
  expect_error(dannsub(x, y, method = "dann", km = 20), "exceed")
  expect_equal(nrow(dann(x, x, y, kmetric = 20)), 20)
})
