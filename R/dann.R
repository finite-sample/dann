check_covariance <- function(fullw, scalar) {
  assertFlag(fullw)
  assertFlag(scalar)
  if (fullw && scalar) stop("fullw and scalar cannot both be TRUE")
}

epsilon_labels <- function(epsilon) {
  labels <- as.character(epsilon)
  if (length(unique(labels)) < length(unique(epsilon))) {
    labels <- sprintf("%.17g", epsilon)
  }
  labels
}

training_matrix <- function(x) {
  x <- as.matrix(x)
  assertMatrix(
    x,
    mode = "numeric",
    any.missing = FALSE,
    min.rows = 2,
    min.cols = 1
  )
  x
}

query_matrix <- function(x, p, predictor_names) {
  x <- as.matrix(x)
  assertMatrix(
    x,
    mode = "numeric",
    any.missing = FALSE,
    min.rows = 1,
    ncols = p
  )
  if (
    !is.null(predictor_names) &&
      !is.null(colnames(x)) &&
      !identical(predictor_names, colnames(x))
  ) {
    stop("Predictor names and order must match training data")
  }
  x
}

metric_size <- function(kmetric, n, leave_one_out = FALSE) {
  available <- n - as.integer(leave_one_out)
  if (is.null(kmetric)) {
    return(min(available, max(50L, round(0.2 * n))))
  }
  assertCount(kmetric, positive = TRUE)
  if (kmetric > available) {
    stop("kmetric cannot exceed number of available observations")
  }
  as.integer(kmetric)
}

#' Classify observations using discriminant adaptive nearest neighbors
#'
#' This R interface calls Trevor Hastie's original Fortran implementation.
#' When all selected neighbors have zero tricube weight, they receive
#' equal weight for estimating the local metric.
#'
#' @param x Numeric training matrix or data frame.
#' @param testx Numeric matrix or data frame in training column order.
#'   Named columns must match. Defaults to one zero row.
#' @param y Integer class labels, one per training row.
#' @param k Number of neighbors for classification.
#' @param kmetric Neighborhood for metric estimation. Defaults to the larger of
#'   50 and 20 percent of the rows (rounded), capped at the available rows
#'   (one fewer than the training size for leave-one-out classification).
#' @param epsilon Nonnegative regularization values.
#' @param fullw Use a full within-class covariance matrix.
#' @param scalar Use a scalar within-class covariance. Requires fullw = FALSE.
#' @param iter Number of metric iterations per classification.
#' @param covmin Strictly positive lower bound for local variances and eigenvalues.
#' @param cv If TRUE, classify each training row with that row left out.
#' @return A matrix of predicted labels in the original coding, with one
#'   column per epsilon and one row per query.
#' @export
#' @examples
#' x <- as.matrix(iris[, 1:4])
#' y <- as.integer(iris$Species)
#' dann(x[-1, ], x[1, , drop = FALSE], y[-1], kmetric = 30)
dann <- function(
  x,
  testx = NULL,
  y,
  k = 5,
  kmetric = NULL,
  epsilon = 1,
  fullw = FALSE,
  scalar = FALSE,
  iter = 1,
  covmin = 1e-04,
  cv = FALSE
) {
  x <- training_matrix(x)
  assertIntegerish(y, len = nrow(x), any.missing = FALSE)
  assertCount(k, positive = TRUE)
  assertNumeric(
    epsilon,
    lower = 0,
    finite = TRUE,
    min.len = 1,
    any.missing = FALSE
  )
  check_covariance(fullw, scalar)
  assertCount(iter, positive = TRUE)
  assertNumber(covmin, lower = 0, finite = TRUE)
  if (covmin == 0) stop("covmin must be positive")
  assertFlag(cv)

  n <- nrow(x)
  p <- ncol(x)

  kmetric <- metric_size(kmetric, n, cv)

  testx <- if (cv || is.null(testx)) {
    matrix(0, nrow = 1, ncol = p)
  } else {
    query_matrix(testx, p, colnames(x))
  }

  class_labels <- sort(unique(y))
  n_classes <- length(class_labels)
  if (n_classes < 2L) {
    stop("y must have at least 2 classes")
  }
  if (k > n - as.integer(cv)) {
    stop("k cannot exceed number of available neighbors")
  }

  # withmean.f indexes class arrays with these labels. Only consecutive
  # indices are safe there. Restore the original values on return.
  class_codes <- match(y, class_labels)

  storage.mode(x) <- "double"
  storage.mode(testx) <- "double"
  storage.mode(epsilon) <- "double"
  n_epsilon <- as.integer(length(epsilon))

  if (cv) {
    n_queries <- as.integer(n)
  } else {
    n_queries <- as.integer(nrow(testx))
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
    class_codes,
    n_classes,
    t(testx),
    as.logical(cv),
    n_queries,
    predictions = predictions,
    as.integer(kmetric),
    as.integer(k),
    as.integer(iter),
    as.logical(fullw),
    as.logical(scalar),
    epsilon,
    n_epsilon,
    integer(n),
    double(max(n, p)),
    double(metric_workspace_size(p, fullw)),
    as.double(covmin),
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
