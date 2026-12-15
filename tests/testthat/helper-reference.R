# Equation 2 of Hastie and Tibshirani (1996), evaluated directly in R.
reference_vote <- function(
  x,
  y,
  query,
  size,
  epsilon,
  k,
  weighted,
  iterations = 1
) {
  delta <- sweep(x, 2, query)
  distance <- rowSums(delta^2)
  for (step in seq_len(iterations)) {
    rows <- order(distance)[seq_len(size)]
    weights <- rep(1, size)
    if (weighted) {
      radius <- max(distance[rows])
      if (radius > 0) weights <- (1 - (distance[rows] / radius)^1.5)^3
    }
    local <- x[rows, , drop = FALSE]
    groups <- factor(y[rows])
    design <- 1 * outer(as.integer(groups), seq_len(nlevels(groups)), "==")
    centers <- stats::lm.wfit(design, local, weights)$coefficients
    residuals <- local - design %*% centers
    within <- stats::cov.wt(residuals, wt = weights, method = "ML")$cov
    between <- stats::cov.wt(
      design %*% centers,
      wt = weights,
      method = "ML"
    )$cov
    inverse <- solve(within)
    metric <- inverse %*% between %*% inverse + epsilon * inverse
    distance <- rowSums((delta %*% metric) * delta)
  }
  votes <- table(y[order(distance)[seq_len(k)]])
  as.integer(names(which.max(votes)))
}
