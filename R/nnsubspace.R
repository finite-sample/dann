#' Summarize local class separation at every training point
#'
#' @param x Numeric training matrix or data frame.
#' @param y Integer class labels, one per training row.
#' @param k Neighborhood size. Defaults to half the rows for nnsubspace()
#'   and at most 20 available observations for nnsubmeans().
#' @param epsilon Nonnegative regularization value.
#' @param fullw Estimate a full covariance matrix instead of a common variance.
#' @param iter Number of metric iterations.
#' @param cv If TRUE, leave each row out of its own neighborhood.
#' @return nnsubspace() returns the average of the local between-class
#'   matrices, with one row and column per predictor. nnsubmeans() returns
#'   two endpoints per training row. The first p columns and last p columns
#'   give the endpoints along the leading local direction, centered on that
#'   row and separated by the square root of the largest eigenvalue.
#'   The direction's sign is arbitrary, so the endpoints can swap.
#' @export
#' @examples
#' x <- as.matrix(iris[, 1:4])
#' y <- as.integer(iris$Species)
#' nnsubspace(x, y, k = 30)
#' head(nnsubmeans(x, y, k = 30))
nnsubspace <- function(
  x,
  y,
  k = NULL,
  epsilon = 1,
  fullw = FALSE,
  iter = 1,
  cv = FALSE
) {
  x <- training_matrix(x)
  local_between <- between_estimator(x, y, k, epsilon, fullw, iter, cv)
  between <- matrix(0, ncol(x), ncol(x))
  for (i in seq_len(nrow(x))) {
    between <- between + local_between(i)
  }
  if (!is.null(colnames(x))) {
    dimnames(between) <- list(colnames(x), colnames(x))
  }
  between / nrow(x)
}

between_estimator <- function(x, y, k, epsilon, fullw, iter, cv) {
  assertFlag(cv)
  inputs <- distance_inputs(x, y, NULL, 0L, epsilon, fullw, !fullw, iter)
  # All queries share the same training matrix and class coding.
  function(i) {
    query <- inputs
    query$query <- inputs$x[i, , drop = FALSE]
    index <- if (cv) i else 0L
    distances <- fixed_distances(query, k, epsilon, fullw, !fullw, iter, index)
    crossprod(distances$means)
  }
}
