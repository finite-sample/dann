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
  assertFlag(cv)
  inputs <- distance_inputs(x, y, NULL, 0L, epsilon, fullw, !fullw, iter)
  k <- validate_distance_neighbors(k, nrow(x), cv)
  between <- average_between_scatter(
    inputs$x, inputs$codes, inputs$n_classes, k, epsilon, fullw, iter, cv
  )
  if (!is.null(colnames(x))) {
    dimnames(between) <- list(colnames(x), colnames(x))
  }
  between
}

average_between_scatter <- function(x, codes, n_classes, k, epsilon,
                                    fullw, iter, cv) {
  n <- nrow(x)
  p <- ncol(x)
  .Fortran(
    "dannsub",
    n, p, x, codes, as.integer(n_classes), double(p),
    as.integer(k), as.integer(iter), fullw, !fullw, as.double(epsilon),
    integer(n), double(max(n, p)), double(metric_workspace_size(p, fullw)),
    1e-04, double(n_classes * p), double(n),
    between = matrix(0, p, p),
    allocate_metric_scratch(n, p, fullw), cv,
    PACKAGE = "dann"
  )$between
}
