test_that("selection is inspectable and prediction reuses the fitted projection", {
  x <- as.matrix(iris[, 1:4])
  y <- as.integer(iris$Species)
  query <- x[c(1, 51, 101), ]
  set.seed(1)
  fit <- fit_dannsubauto(x, y, kmetric = 30)
  s <- summary(fit)
  expect_s3_class(s, "summary.dannsubauto_fit")
  expect_equal(s$n, 150)
  expect_null(s$training)
  expect_equal(s$dimension, which.min(s$errors[[length(s$errors)]]))
  expect_output(print(s), "projection uses all rows")
  expect_equal(unname(scale(x, FALSE, fit$scale) %*% fit$projection),
               unname(fit$training), tolerance = 1e-10)
  saved <- unserialize(serialize(fit, NULL))
  predictions <- predict(saved, query)
  expect_equal(as.vector(predictions), 1:3)
  set.seed(1)
  expect_equal(dannsubauto(x, query, y, kmetric = 30), predictions)
  set.seed(1)
  recoded <- fit_dannsubauto(x, 10 * y + 3, kmetric = 30)
  expect_equal(predict(recoded, query), 10 * predictions + 3)
  expect_error(predict(fit, query[, 4:1]), "names and order")
  expect_error(fit_dannsubauto(x, y, kmetric = 151), "kmetric")
  expect_error(fit_dannsubauto(cbind(x, 1), y), "nonconstant")
  sub <- dannsub(x, y, km = 30, method = "dann")
  expect_s3_class(summary(sub), "summary.dannsub")
  expect_equal(summary(sub)$errors, sub$errors)
})

test_that("nearby regularization settings remain distinguishable", {
  x <- as.matrix(iris[, 1:4])
  eps <- c(0.111, 0.112)
  fit <- fit_dannsubauto(x, as.integer(iris$Species), kmetric = 30, epsilon = eps)
  for (pass in summary(fit)$errors) {
    expect_equal(as.numeric(colnames(pass)), eps)
  }
})
