test_that("diagonal covariance needs only linear metric storage", {
  expect_equal(metric_workspace_size(512, FALSE), 512)
  expect_equal(metric_workspace_size(512, TRUE), 512^2)
  expect_length(allocate_metric_scratch(80, 512, FALSE), 80 + 5 * 512)
})

test_that("compact work arrays preserve the public distance results", {
  set.seed(318)
  for (p in c(1, 16)) {
    x <- matrix(rnorm(12 * p), 12, p)
    y <- rep(c(-1, 2, 7), 4)
    centered <- sweep(x, 2, colMeans(x))
    distance <- sqrt(rowSums(centered^2))
    radius <- sort(distance)[9]
    weights <- pmax(0, 1 - (distance / radius)^3)^3
    design <- model.matrix(~ 0 + factor(y))
    residuals <- lm.wfit(design, x, weights)$residuals
    variances <- colSums(as.matrix(residuals)^2 * weights) / sum(weights)
    for (scalar in c(TRUE, FALSE)) {
      fit <- nndist(x, y, k = 9, scalar = scalar)
      expect_equal(dim(fit$covw), c(p, p))
      expect_equal(fit$covw, diag(diag(fit$covw), nrow = p))
      expect_equal(fit$vectors, numeric(p^2))
      expected_variance <- if (scalar) rep(mean(variances), p) else variances
      expected_variance <- pmax(1e-4, expected_variance)
      expect_equal(diag(fit$covw), expected_variance)
      expected <- rowSums(sweep(centered^2, 2, expected_variance, "/"))
      expect_equal(fit$dist, expected)
    }
  }
})

test_that("native scatter matches separate held-out neighborhood estimates", {
  set.seed(213)
  x <- matrix(rnorm(60), 20, 3, dimnames = list(NULL, letters[1:3]))
  y <- rep(c(2, 4, 7, 9), 5)
  for (full in c(FALSE, TRUE)) {
    expected <- lapply(seq_len(nrow(x)), function(i) {
      fit <- nndist(x[-i, ], y[-i], x[i, ], k = 12, fullw = full,
                    scalar = !full, iter = 2, epsilon = .4)
      crossprod(fit$means)
    })
    average <- Reduce("+", expected) / nrow(x)
    dimnames(average) <- list(colnames(x), colnames(x))
    expect_equal(nnsubspace(x, y, k = 12, fullw = full, iter = 2,
                            epsilon = .4, cv = TRUE), average)
  }
})
