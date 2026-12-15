test_that("epsilon columns reproduce separate calls in any order", {
  set.seed(8)
  x <- matrix(rnorm(400), 100)
  y <- sample(0:1, 80, TRUE)
  for (iterations in 1:3) {
    for (full in c(FALSE, TRUE)) {
      classify <- function(epsilon) {
        set.seed(55)
        dann(
          x[1:80, ],
          x[81:100, ],
          y,
          kmetric = 20,
          epsilon = epsilon,
          iter = iterations,
          fullw = full
        )
      }
      for (grid in list(c(.01, 10), c(1e20, .01))) {
        expect_equal(classify(grid), do.call(cbind, lapply(grid, classify)))
      }
    }
  }
})

test_that("near distances retain precision and leave-one-out excludes the query", {
  train <- matrix(c(1 + 1e-9, 1 + 1e-10), 2)
  expect_equal(knn(train, matrix(0), 1:2, 1), 2L)
  x <- matrix(c(0, 1, 10, 11), 4)
  expect_error(knncv(x, c(1, 1, 2, 2), 4), "available")
  expect_equal(as.vector(knncv(x * 1e18, c(1, 2, 1, 2), 1)), c(2, 1, 2, 1))
})

test_that("lower vote totals do not bias ties for the lead", {
  train <- matrix(1:6)
  set.seed(11)
  predicted <- knn(train, matrix(rep(0, 4000)), c(1, 2, 3, 3, 4, 4), 6)
  expect_true(all(predicted %in% 3:4))
  expect_lt(abs(mean(predicted == 4) - 0.5), 0.04)
})

test_that("full covariance predictions agree with direct weighted least squares", {
  for (seed in 1:5) {
    set.seed(seed)
    x <- matrix(rnorm(320), 80)
    y <- sample(rep(c(-5L, 10L), 40))
    queries <- matrix(rnorm(40), 10)
    for (iterations in 1:3) {
      for (epsilon in c(0.1, 1, 10)) {
        expected <- apply(queries, 1, function(query) {
          reference_vote(x, y, query, 40, epsilon, 5, TRUE, iterations)
        })
        actual <- dann(
          x,
          queries,
          y,
          kmetric = 40,
          fullw = TRUE,
          epsilon = epsilon,
          iter = iterations
        )
        expect_equal(as.vector(actual), expected)
      }
    }
  }
})

test_that("classification is invariant to row order and full metric rotation without ties", {
  set.seed(184)
  x <- matrix(rnorm(360), 90, 4)
  y <- rep(c(0L, 7L, 40L), 30)
  queries <- matrix(rnorm(120), 30)
  rotation <- qr.Q(qr(matrix(rnorm(16), 4)))
  rows <- sample(seq_len(nrow(x)))
  classify <- function(train, test, labels) {
    dann(
      train,
      test,
      labels,
      k = 1,
      kmetric = 45,
      fullw = TRUE,
      iter = 2,
      epsilon = c(0.1, 1)
    )
  }
  expected <- classify(x, queries, y)
  expect_equal(classify(x[rows, ], queries, y[rows]), expected)
  expect_equal(classify(x %*% rotation, queries %*% rotation, y), expected)
})

test_that("named inputs must be aligned and scaling requires positive variation", {
  x <- as.matrix(iris[, 1:4])
  expect_error(stand(x, x[, 4:1]), "order")
  expect_error(knn(x, x[, 4:1], iris$Species), "order")
  expect_error(stand(cbind(x, 1), cbind(x, 1)), "nonconstant")
})
