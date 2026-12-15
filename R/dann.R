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
#' @param scalar Use a scalar within-class covariance.
#' @param iter Number of metric iterations per classification.
#' @param covmin Lower bound for local variances.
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
  assertFlag(fullw)
  assertFlag(scalar)
  assertCount(iter, positive = TRUE)
  assertNumber(covmin, lower = 0, finite = TRUE)
  assertFlag(cv)

  np <- dim(x)
  p <- np[2]
  n <- np[1]

  kmetric <- metric_size(kmetric, n, cv)

  testx <- if (cv || is.null(testx)) {
    matrix(0, nrow = 1, ncol = p)
  } else {
    query_matrix(testx, p, colnames(x))
  }

  nclass <- as.integer(length(unique(y)))
  if (nclass < 2L) {
    stop("y must have at least 2 classes")
  }
  if (k > n - as.integer(cv)) {
    stop("k cannot exceed number of available neighbors")
  }

  # withmean.f indexes class arrays with these labels. Only consecutive
  # indices are safe there. Restore the original values on return.
  ylev <- sort(unique(y))
  y <- as.integer(factor(y, levels = ylev))

  storage.mode(x) <- "double"
  storage.mode(testx) <- "double"
  storage.mode(y) <- "integer"
  storage.mode(epsilon) <- "double"
  neps <- as.integer(length(epsilon))

  if (cv) {
    ntest <- as.integer(n)
  } else {
    ntest <- as.integer(nrow(testx))
  }

  pred <- matrix(
    integer(ntest * neps),
    nrow = ntest,
    ncol = neps,
    dimnames = list(NULL, epsilon_labels(epsilon))
  )

  out <- .Fortran(
    "dann",
    as.integer(np[1]),
    as.integer(np[2]),
    x,
    y,
    nclass,
    t(testx),
    as.logical(cv),
    ntest,
    pred = pred,
    as.integer(kmetric),
    as.integer(k),
    as.integer(iter),
    as.logical(fullw),
    as.logical(scalar),
    epsilon,
    neps,
    integer(n),
    double(max(n, p)),
    matrix(double(p^2), nrow = p, ncol = p),
    as.double(covmin),
    matrix(double(nclass * p), nrow = nclass, ncol = p),
    double(n),
    as.single(runif(ntest)),
    double(n + 2 * p^2 + 3 * p),
    PACKAGE = "dann"
  )

  code <- out$pred
  code[code < 1L | code > length(ylev)] <- NA_integer_
  pred <- ylev[code]
  dim(pred) <- dim(out$pred)
  dimnames(pred) <- dimnames(out$pred)
  pred
}
