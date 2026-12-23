test_that("selection is inspectable and prediction reuses the fitted projection", {
  x <- as.matrix(iris[, 1:4])
  y <- as.integer(iris$Species)
  query <- x[c(1, 51, 101), ]
  set.seed(1)
  fit <- fit_dann_subspace(x, y, metric_neighbors = 30)
  s <- summary(fit)
  expect_s3_class(s, "summary.dann_subspace_fit")
  expect_equal(s$n, 150)
  expect_null(s$training)
  expect_equal(s$dimension, which.min(s$errors[[length(s$errors)]]))
  expect_output(print(s), "projection uses all rows")
  expect_equal(
    unname(scale(x, FALSE, fit$scale) %*% fit$projection),
    unname(fit$training),
    tolerance = 1e-10
  )
  saved <- unserialize(serialize(fit, NULL))
  predictions <- predict(saved, query)
  expect_equal(as.vector(predictions), 1:3)
  set.seed(1)
  expect_equal(
    predict(fit_dann_subspace(x, y, metric_neighbors = 30), query),
    predictions
  )
  set.seed(1)
  recoded <- fit_dann_subspace(x, 10 * y + 3, metric_neighbors = 30)
  expect_equal(predict(recoded, query), 10 * predictions + 3)
  expect_error(predict(fit, query[, 4:1]), "names and order")
  expect_error(
    fit_dann_subspace(x, y, metric_neighbors = 151),
    "metric_neighbors"
  )
  expect_error(fit_dann_subspace(cbind(x, 1), y), "nonconstant")
  sub <- score_dann_subspace(x, y, metric_neighbors = 30, method = "dann")
  expect_s3_class(summary(sub), "summary.dann_subspace_scores")
  expect_equal(summary(sub)$errors, sub$errors)
})

test_that("nearby regularization settings remain distinguishable", {
  x <- as.matrix(iris[, 1:4])
  eps <- c(0.111, 0.112)
  fit <- fit_dann_subspace(
    x,
    as.integer(iris$Species),
    metric_neighbors = 30,
    epsilon = eps
  )
  for (pass in summary(fit)$errors) {
    expect_equal(as.numeric(colnames(pass)), eps)
  }
})

test_that("prediction preserves tuning labels and rejects reordered columns", {
  x <- as.matrix(iris[, 1:4])
  y <- as.integer(iris$Species)
  query <- x[1:3, ]
  epsilon <- c(0.111111, 0.111112, 1, 1 + .Machine$double.eps)
  fit <- fit_dann_subspace(x, y, epsilon = epsilon, metric_neighbors = 30)
  labels <- colnames(predict(fit, query))
  expect_identical(as.numeric(labels), epsilon)
  expect_identical(labels, colnames(fit$errors[[1]]))
  expect_error(predict(dann(x, y), query[, 4:1]), "names and order")
  expect_error(predict(dann(x, y), query[0, ]), "row")
})

test_that("numeric data frames work throughout selection and prediction", {
  x <- iris[, 1:4]
  y <- as.integer(iris$Species)
  fit <- fit_dann_subspace(x, y, metric_neighbors = 30)
  query <- x[c(1, 51, 101), ]
  expect_equal(as.vector(predict(fit, query)), 1:3)
  result <- score_dann_subspace(x, y, newdata = query, new_labels = 1:3)
  expect_equal(nrow(result$errors), 4)
  expect_error(predict(fit, query[, 4:1]), "names and order")
  expect_error(fit_dann_subspace(iris, y), "numeric")
})
