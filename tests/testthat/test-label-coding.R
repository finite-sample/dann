## Class labels are passed straight to Fortran, where they index means(class,p)
## and sumw(class) in withmean.f and votes[] in knn.c. Nothing mapped them to
## 1..K first, and nclass was only length(unique(y)), so any gap or offset ran
## out of bounds -- silently.
##
## With labels {1,3} the between-class matrix B came back identically zero, so
## DANN degenerated to Mahalanobis k-NN with no discriminant adaptation and no
## error; with {5,9} it did not terminate. Relabelling is a pure renaming, so
## every quantity below must be invariant to it.

make_two_class <- function(seed = 11, n = 80, p = 3) {
  set.seed(seed)
  x <- matrix(rnorm(n * p), n, p)
  y <- rep(1:2, length.out = n)
  x[y == 2, 1] <- x[y == 2, 1] + 2
  list(x = x, y = y)
}

test_that("the local metric does not depend on how the classes are numbered", {
  d <- make_two_class()
  newdata <- matrix(colMeans(d$x), 1)

  base <- dann_distances(
    d$x,
    d$y,
    newdata,
    metric_neighbors = 30,
    covariance = "full"
  )
  expect_true(any(base$means != 0))

  # Order-preserving renamings leave every row of means where it was.
  for (relabel in list(c(1L, 3L), c(5L, 9L), c(10L, 20L))) {
    got <- dann_distances(
      d$x,
      relabel[d$y],
      newdata,
      metric_neighbors = 30,
      covariance = "full"
    )
    expect_equal(got$means, base$means, info = paste(relabel, collapse = ","))
    expect_equal(got$covw, base$covw, info = paste(relabel, collapse = ","))
  }

  # Swapping the two names permutes the rows of means, since they are ordered
  # by class, and leaves the pooled within-class covariance alone.
  swapped <- dann_distances(
    d$x,
    c(2L, 1L)[d$y],
    newdata,
    metric_neighbors = 30,
    covariance = "full"
  )
  expect_equal(swapped$means, base$means[2:1, ])
  expect_equal(swapped$covw, base$covw)
})

test_that("dann predictions are invariant to relabelling, and keep the labels", {
  set.seed(7)
  n <- 120
  x <- rbind(
    matrix(rnorm(n * 2, 0, 1), n, 2),
    matrix(rnorm(n * 2, 2.5, 1), n, 2)
  )
  y <- c(rep(1L, n), rep(2L, n))
  i <- sample(2 * n)
  x <- x[i, ]
  y <- y[i]
  xtr <- x[1:200, ]
  ytr <- y[1:200]
  xte <- x[201:240, ]

  base <- predict(dann(xtr, ytr, k = 5, metric_neighbors = 40), xte)

  for (relabel in list(c(1L, 3L), c(5L, 9L))) {
    got <- predict(dann(xtr, relabel[ytr], k = 5, metric_neighbors = 40), xte)
    # Same decisions, expressed in the caller's own labels.
    expect_equal(as.vector(relabel[base]), as.vector(got))
    expect_true(all(got %in% relabel))
  }
})

test_that("knn agrees with class::knn regardless of label coding", {
  skip_if_not_installed("class")
  set.seed(7)
  n <- 150
  x <- rbind(matrix(rnorm(n * 2, 0, 1), n, 2), matrix(rnorm(n * 2, 4, 1), n, 2))
  y <- c(rep(1L, n), rep(2L, n))
  i <- sample(2 * n)
  x <- x[i, ]
  y <- y[i]
  xtr <- x[1:250, ]
  ytr <- y[1:250]
  xte <- x[251:300, ]

  # 60 indexed past the end of the fixed votes[51] buffer.
  for (relabel in list(c(1L, 2L), c(1L, 60L), c(7L, 9L))) {
    got <- predict(knn(xtr, relabel[ytr], k = 5), xte)
    expect_true(all(got %in% relabel))
    ref <- class::knn(xtr, xte, factor(relabel[ytr]), k = 5)
    expect_equal(as.character(got), as.character(ref))
  }
})

## Found by an independent review of this branch, not by the suite: the first
## pass at the label fix remapped labels for loo_knn() but never mapped the
## predictions back, so loo_knn() answered in internal codes; and it missed
## dann_direction_endpoints() and average_dann_scatter(), leaving the out-of-bounds path live
## in two exported functions.

test_that("loo_knn answers in the caller's labels", {
  x <- matrix(c(0, 1, 10, 11), 4, 1)
  got <- loo_predict(knn(x, c(5L, 5L, 9L, 9L), k = 1))
  expect_true(all(as.vector(got) %in% c(5L, 9L)))
})

test_that("average_dann_scatter and dann_direction_endpoints do not depend on the label coding", {
  set.seed(1)
  x <- matrix(rnorm(100), 50, 2)
  y <- rep(c(1L, 3L), 25)
  dense <- as.integer(factor(y))

  for (fn in c("average_dann_scatter", "dann_direction_endpoints")) {
    f <- get(fn, envir = asNamespace("dann"))
    invisible(capture.output(gapped <- f(x, y, metric_neighbors = 10)))
    invisible(capture.output(packed <- f(x, dense, metric_neighbors = 10)))
    expect_equal(gapped, packed, info = fn)
  }
})
