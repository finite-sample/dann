test_that("knn rejects NA in train", {
  x <- matrix(c(1, NA, 3, 4), 2, 2)
  expect_error(predict(knn(x, c(1L, 2L), k = 1), matrix(1:2, 1)), "missing")
})

test_that("knn rejects NA in test", {
  train <- matrix(1:4, 2, 2)
  test <- matrix(c(1, NA), 1, 2)
  expect_error(predict(knn(train, c(1L, 2L), k = 1), test), "missing")
})

test_that("knn rejects wrong dimension test", {
  train <- matrix(1:4, 2, 2)
  test <- matrix(1:3, 1, 3)
  expect_error(predict(knn(train, c(1L, 2L), k = 1), test), "cols")
})

test_that("knn rejects k = 0", {
  train <- matrix(1:4, 2, 2)
  expect_error(predict(knn(train, c(1L, 2L), k = 0), train), ">= 1")
})

test_that("knn rejects k > n", {
  train <- matrix(1:4, 2, 2)
  expect_error(predict(knn(train, c(1L, 2L), k = 10), train), "exceed")
})

test_that("knn rejects mismatched cl length", {
  train <- matrix(1:4, 2, 2)
  expect_error(predict(knn(train, c(1L, 2L, 3L), k = 1), train), "len")
})

test_that("dann rejects NA in x", {
  x <- matrix(c(1, NA, 3, 4, 5, 6), 3, 2)
  expect_error(dann(x, y = 1:3), "missing")
})

test_that("dann rejects single class", {
  x <- matrix(1:6, 3, 2)
  expect_error(dann(x, y = c(1L, 1L, 1L)), "at least 2 classes")
})

test_that("dann rejects k = 0", {
  x <- matrix(1:6, 3, 2)
  expect_error(dann(x, y = c(1L, 1L, 2L), k = 0), ">= 1")
})

test_that("dann rejects negative epsilon", {
  x <- matrix(1:6, 3, 2)
  expect_error(dann(x, y = c(1L, 1L, 2L), epsilon = -1), ">= 0")
})

test_that("dann rejects negative variance_floor", {
  x <- matrix(1:6, 3, 2)
  expect_error(dann(x, y = c(1L, 1L, 2L), variance_floor = -1), ">= 0")
})

test_that("standardize_predictors rejects mismatched columns", {
  x <- matrix(1:6, 2, 3)
  xx <- matrix(1:4, 2, 2)
  expect_error(standardize_predictors(x, xx), "cols")
})

test_that("KNN leave-one-out rejects NA", {
  x <- matrix(c(1, NA, 3, 4), 2, 2)
  expect_error(loo_predict(knn(x, c(1L, 2L), k = 1)), "missing")
})

test_that("KNN leave-one-out rejects k > n", {
  x <- matrix(1:4, 2, 2)
  expect_error(loo_predict(knn(x, c(1L, 2L), k = 10)), "exceed")
})

test_that("constant predictors need a positive variance floor", {
  x <- cbind(c(100, 1, 2, 3), 0)
  query <- matrix(c(1.1, 0), 1)
  y <- c(1, 2, 2, 1)
  for (full in c(FALSE, TRUE)) {
    predict_at_floor <- function(floor) {
      predict(
        dann(
          x,
          y,
          k = 1,
          variance_floor = floor,
          covariance = if (full) "full" else "diagonal"
        ),
        query
      )
    }
    expect_error(predict_at_floor(0), "variance_floor must be positive")
    expect_equal(as.vector(predict_at_floor(1e-4)), 2)
  }
})

test_that("fitting and prediction are separate operations", {
  x <- as.matrix(iris[, 1:4])
  y <- as.integer(iris$Species)
  for (fit in list(dann(x, y), knn(x, y))) {
    expect_s3_class(fit, "neighbor_fit")
    expect_error(predict(fit), "newdata")
    expect_error(predict(fit, NULL), "newdata")
    expect_error(predict(fit, x, typo = 1), "unused")
    expect_equal(length(loo_predict(fit)), nrow(x))
    expect_equal(length(predict(fit, x[1:2, ])), 2L)
  }
  expect_error(dann(x, y, covariance = "diag"), "covariance")
  expect_error(loo_predict(list()), "cv_dann_subspace")
})
