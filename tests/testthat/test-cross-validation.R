test_that("assessment matches refits on the complement of each unequal fold", {
  set.seed(20)
  x <- matrix(rnorm(240), 60)
  y <- rep(c(-5L, 20L), 30)
  groups <- rep(c(10, 2, 9), c(10, 20, 30))
  result <- cv_dann_subspace(
    x,
    y,
    folds = groups,
    k = 3,
    metric_neighbors = 15,
    epsilon = 0.3,
    iterations = 2,
    projection_iterations = 2,
    extra_dimensions = 0
  )
  for (id in unique(groups)) {
    test <- groups == id
    fit <- fit_dann_subspace(
      x[!test, ],
      y[!test],
      k = 3,
      metric_neighbors = 15,
      epsilon = 0.3,
      iterations = 2,
      projection_iterations = 2,
      extra_dimensions = 0
    )
    expect_equal(result$predictions[test], as.vector(predict(fit, x[test, ])))
    expect_equal(result$folds$dimension[result$folds$fold == id], fit$dimension)
  }
  expect_equal(result$error_rate, mean(y != result$predictions))
  expect_equal(sum(result$folds$mistakes), sum(y != result$predictions))
  expect_identical(result$fold_id, groups)
  expect_output(print(summary(result)), "held-out")
  expect_null(summary(result)$predictions)
  changed <- y
  changed[groups == 10] <- 99L
  perturbed <- cv_dann_subspace(
    x,
    changed,
    groups,
    k = 3,
    metric_neighbors = 15,
    epsilon = 0.3,
    iterations = 2,
    projection_iterations = 2,
    extra_dimensions = 0
  )
  expect_identical(
    result$predictions[groups == 10],
    perturbed$predictions[groups == 10]
  )
})

test_that("automatic folds balance labels and report absent training classes", {
  x <- iris[, 1:4]
  y <- as.integer(iris$Species)
  set.seed(20)
  result <- cv_dann_subspace(x, y)
  expect_true(all(table(result$fold_id, y) == 10))
  set.seed(20)
  expect_identical(result, cv_dann_subspace(x, y))
  y[1] <- 4L
  rare <- cv_dann_subspace(x, y)
  expect_equal(sum(rare$folds$unseen), 1)
  expect_output(print(rare), "unseen")
  expect_true(rare$predictions[1] != 4)
})

test_that("invalid assessment designs fail explicitly", {
  x <- iris[, 1:4]
  y <- as.integer(iris$Species)
  expect_error(cv_dann_subspace(x, y, 1), "fold")
  expect_error(cv_dann_subspace(x, y, 151), "fold")
  expect_error(cv_dann_subspace(x, y, rep(1, 150)), "fold")
  expect_error(cv_dann_subspace(x, y, y == 1), "fold")
  expect_error(
    cv_dann_subspace(x, y, rep(1:2, each = 75), metric_neighbors = 75),
    "metric_neighbors"
  )
  expect_error(cv_dann_subspace(x, y, epsilon = c(1, 2)), "epsilon")
  expect_error(cv_dann_subspace(x, y, as.integer(y == 1)), "class")
})
