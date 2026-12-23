#' Summarize local class separation at every training point
#'
#' @param x Numeric training matrix or data frame.
#' @param y Integer class labels, one per training row.
#' @param metric_neighbors Neighborhood size. Defaults to half the rows for average_dann_scatter()
#'   and at most 20 available observations for dann_direction_endpoints().
#' @param epsilon Nonnegative regularization value.
#' @param covariance Use "scalar" for a common variance or "full" for
#'   a full covariance matrix.
#' @param iterations Number of metric iterations.
#' @param leave_one_out If TRUE, leave each row out of its own neighborhood.
#' @return average_dann_scatter() returns the average of the local between-class
#'   matrices, with one row and column per predictor. dann_direction_endpoints() returns
#'   two endpoints per training row. The first p columns and last p columns
#'   give the endpoints along the leading local direction, centered on that
#'   row and separated by the square root of the largest eigenvalue.
#'   The direction's sign is arbitrary, so the endpoints can swap.
#' @export
#' @examples
#' x <- as.matrix(iris[, 1:4])
#' y <- as.integer(iris$Species)
#' average_dann_scatter(x, y, metric_neighbors = 30)
#' head(dann_direction_endpoints(x, y, metric_neighbors = 30))
average_dann_scatter <- function(
  x,
  y,
  metric_neighbors = NULL,
  epsilon = 1,
  covariance = "scalar",
  iterations = 1,
  leave_one_out = FALSE
) {
  checkmate::assertChoice(covariance, c("scalar", "full"))
  fullw <- covariance == "full"
  x <- training_matrix(x)
  assertFlag(leave_one_out)
  inputs <- distance_inputs(x, y, NULL, 0L, epsilon, covariance, iterations)
  metric_neighbors <- validate_distance_neighbors(
    metric_neighbors,
    nrow(x),
    leave_one_out
  )
  between <- average_between_scatter(
    inputs$x,
    inputs$codes,
    inputs$n_classes,
    metric_neighbors,
    epsilon,
    fullw,
    iterations,
    leave_one_out
  )
  if (!is.null(colnames(x))) {
    dimnames(between) <- list(colnames(x), colnames(x))
  }
  between
}

average_between_scatter <- function(
  x,
  codes,
  n_classes,
  metric_neighbors,
  epsilon,
  fullw,
  iterations,
  leave_one_out
) {
  n <- nrow(x)
  p <- ncol(x)
  .Fortran(
    "dannsub",
    n,
    p,
    x,
    codes,
    as.integer(n_classes),
    double(p),
    as.integer(metric_neighbors),
    as.integer(iterations),
    fullw,
    !fullw,
    as.double(epsilon),
    integer(n),
    double(max(n, p)),
    double(metric_workspace_size(p, fullw)),
    1e-04,
    double(n_classes * p),
    double(n),
    between = matrix(0, p, p),
    allocate_metric_scratch(n, p, fullw),
    leave_one_out,
    PACKAGE = "dann"
  )$between
}
