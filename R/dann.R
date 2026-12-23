#' Classify observations using discriminant adaptive nearest neighbors
#'
#' This R interface calls Trevor Hastie's original Fortran implementation.
#' When all selected neighbors have zero tricube weight, they receive
#' equal weight for estimating the local metric.
#'
#' @param x Numeric training matrix or data frame.
#' @param y Integer class labels, one per training row.
#' @param k Number of neighbors for classification.
#' @param metric_neighbors Neighborhood for metric estimation. Defaults to the larger of
#'   50 and 20 percent of the rows (rounded), capped at the available rows
#'   (one fewer than the training size for leave-one-out classification).
#' @param epsilon Nonnegative regularization values.
#' @param covariance Within-class covariance. Use "diagonal" for a variance
#'   per predictor, "scalar" for a common variance or "full" for correlations.
#' @param iterations Number of metric iterations per classification.
#' @param variance_floor Strictly positive lower bound for local variances and eigenvalues.
#' @return A classifier holding the training data and settings. For each
#'   new row, [predict()] learns a distance from nearby labeled rows and
#'   chooses the voters from the entire training set. Use [loo_predict()]
#'   to classify each training row with that row excluded.
#' @export
#' @examples
#' x <- as.matrix(iris[, 1:4])
#' y <- as.integer(iris$Species)
#' fit <- dann(x[-1, ], y[-1], metric_neighbors = 30)
#' predict(fit, x[1, , drop = FALSE])
dann <- function(
  x,
  y,
  k = 5,
  metric_neighbors = NULL,
  epsilon = 1,
  covariance = "diagonal",
  iterations = 1,
  variance_floor = 1e-04
) {
  x <- training_matrix(x)
  assert_integerish(y, tol = 0, len = nrow(x), any.missing = FALSE)
  assert_numeric(
    epsilon,
    lower = 0,
    finite = TRUE,
    min.len = 1,
    any.missing = FALSE
  )
  validate_covariance(covariance)
  assert_count(iterations, positive = TRUE, tol = 0)
  assert_number(variance_floor, lower = 0, finite = TRUE)
  if (variance_floor == 0) {
    stop("variance_floor must be positive")
  }
  metric_size(metric_neighbors, nrow(x))
  if (length(unique(y)) < 2L) {
    stop("y must have at least 2 classes")
  }
  new_neighbor_fit(
    "dann_fit",
    x,
    y,
    k,
    metric_neighbors = metric_neighbors,
    epsilon = epsilon,
    covariance = covariance,
    iterations = iterations,
    variance_floor = variance_floor
  )
}

predict_dann <- function(object, newdata, leave_one_out) {
  x <- object$x
  n <- nrow(x)
  p <- ncol(x)
  metric_neighbors <- metric_size(object$metric_neighbors, n, leave_one_out)
  class_labels <- object$labels
  n_classes <- length(class_labels)
  fullw <- object$covariance == "full"
  epsilon <- as.double(object$epsilon)
  if (leave_one_out) {
    # The native routine fills this buffer with each held-out row.
    newdata <- matrix(0, nrow = 1, ncol = p)
  }
  n_epsilon <- as.integer(length(epsilon))

  if (leave_one_out) {
    n_queries <- as.integer(n)
  } else {
    n_queries <- as.integer(nrow(newdata))
  }

  predictions <- matrix(
    integer(n_queries * n_epsilon),
    nrow = n_queries,
    ncol = n_epsilon,
    dimnames = list(NULL, epsilon_labels(epsilon))
  )

  out <- .Fortran(
    "dann",
    n,
    p,
    x,
    object$codes,
    n_classes,
    t(newdata),
    as.logical(leave_one_out),
    n_queries,
    predictions = predictions,
    as.integer(metric_neighbors),
    object$k,
    as.integer(object$iterations),
    as.logical(fullw),
    object$covariance == "scalar",
    epsilon,
    n_epsilon,
    integer(n),
    double(max(n, p)),
    double(metric_workspace_size(p, fullw)),
    as.double(object$variance_floor),
    matrix(double(n_classes * p), nrow = n_classes, ncol = p),
    double(n),
    as.single(runif(n_queries)),
    allocate_metric_scratch(n, p, fullw),
    PACKAGE = "dann"
  )

  codes <- out$predictions
  codes[codes < 1L | codes > length(class_labels)] <- NA_integer_
  predictions <- class_labels[codes]
  dim(predictions) <- dim(out$predictions)
  dimnames(predictions) <- dimnames(out$predictions)
  predictions
}
