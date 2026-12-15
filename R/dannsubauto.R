#' Select a discriminant subspace and classify new observations
#'
#' Selection counts leave-one-out classification mistakes after estimating
#' each projection on the full training sample. These are tuning scores,
#' not independent estimates of prediction error. The first epsilon sets the
#' projection. The minimum over dimensions and epsilon selects the dimension
#' (first minimum in column order). Prediction uses every supplied epsilon.
#'
#' @param x Numeric training matrix or data frame with nonconstant columns.
#' @param testx,newdata Numeric matrix or data frame in training column order. When both
#'   matrices have column names, names and order must agree.
#' @param y Integer class labels, one per training row.
#' @param k Number of neighbors for classification.
#' @param kmetric Neighborhood size for estimating the metric, as in [dann()].
#'   Selection requires at most n - 1 neighbors. Prediction reuses this size.
#' @param epsilon Nonnegative regularization values.
#' @param plus Extra dimensions retained between selection passes.
#' @param trace Print the selection path.
#' @param object A fitted model from fit_dann_subspace().
#' @param iter Metric iterations per classification during selection and prediction.
#' @param iter.sub Iterations for estimating each projection during selection.
#' @param ... Must be empty. Prediction reuses the fitted settings.
#' @return fit_dann_subspace() returns a dann_subspace_fit containing input
#'   standard deviations (no centering at prediction), the projection,
#'   projected training data, labels, settings, selected dimension and
#'   mistake counts by dimension (rows) and epsilon (columns) for each pass.
#'   summary() omits training records. predict() and dannsubauto() return
#'   a matrix of predicted labels with a column per epsilon.
#' @examples
#' x <- as.matrix(iris[, 1:4])
#' fit <- fit_dann_subspace(x, as.integer(iris$Species), kmetric = 30)
#' summary(fit)
#' predict(fit, x[c(1, 51, 101), ])
#' @export
dannsubauto <- function(
  x,
  testx = matrix(double(ncol(x)), nrow = 1),
  y,
  k = 5,
  kmetric = NULL,
  epsilon = 1,
  plus = 1,
  trace = FALSE,
  iter = 1,
  iter.sub = 1
) {
  fit <- fit_dann_subspace(
    x,
    y,
    k = k,
    kmetric = kmetric,
    epsilon = epsilon,
    plus = plus,
    trace = trace,
    iter = iter,
    iter.sub = iter.sub
  )
  stats::predict(fit, testx)
}

#' @rdname dannsubauto
#' @export
fit_dann_subspace <- function(
  x,
  y,
  k = 5,
  kmetric = NULL,
  epsilon = 1,
  plus = 1,
  trace = FALSE,
  iter = 1,
  iter.sub = 1
) {
  x <- training_matrix(x)
  n <- nrow(x)
  p <- ncol(x)
  assertIntegerish(y, len = n, any.missing = FALSE)
  if (length(unique(y)) < 2) {
    stop("y must have at least 2 classes")
  }
  kmetric <- metric_size(kmetric, n, leave_one_out = TRUE)
  assertCount(k, positive = TRUE)
  if (k >= n) {
    stop("Selection requires k < n")
  }
  assertCount(plus)
  assertFlag(trace)
  assertNumeric(
    epsilon,
    lower = 0,
    finite = TRUE,
    min.len = 1,
    any.missing = FALSE
  )
  scales <- sqrt(apply(x, 2, var))
  if (any(!is.finite(scales) | scales == 0)) {
    stop("Need finite, nonconstant predictors")
  }
  x <- scale(x, FALSE, scales)
  projection <- diag(p)
  tuning_errors <- list()
  repeat {
    if (trace) {
      cat("new dimension", ncol(x), "\n")
    }
    candidate <- dannsub(
      x,
      y,
      km = kmetric,
      k = k,
      epsilon = epsilon,
      dims = seq_len(ncol(x)),
      method = "dann",
      iter = iter,
      iter.sub = iter.sub
    )
    tuning_errors[[length(tuning_errors) + 1L]] <- candidate$errors
    selected_dimension <- minimum_cell(candidate$errors)[1]
    retained_dimension <- min(selected_dimension + plus, ncol(x))
    step_projection <- candidate$vectors[,
      seq_len(retained_dimension),
      drop = FALSE
    ] /
      candidate$scale
    x <- x %*% step_projection
    projection <- projection %*% step_projection
    if (trace) {
      print(candidate$errors)
    }
    if (retained_dimension == nrow(step_projection)) break
  }
  if (trace) {
    cat("chosen dimension", selected_dimension, "\n")
  }
  structure(
    list(
      dimension = selected_dimension,
      errors = tuning_errors,
      scale = scales,
      projection = projection[, seq_len(selected_dimension), drop = FALSE],
      training = x[, seq_len(selected_dimension), drop = FALSE],
      y = y,
      k = k,
      kmetric = kmetric,
      epsilon = epsilon,
      plus = plus,
      iter = iter,
      iter.sub = iter.sub
    ),
    class = "dann_subspace_fit"
  )
}

#' @rdname dannsubauto
#' @importFrom stats predict
#' @export
predict.dann_subspace_fit <- function(object, newdata, ...) {
  if (length(substitute(list(...))) > 1L) {
    stop("unused arguments in predict()")
  }
  newdata <- query_matrix(newdata, length(object$scale), names(object$scale))
  projected <- scale(newdata, FALSE, object$scale) %*% object$projection
  dann(
    object$training,
    projected,
    object$y,
    kmetric = object$kmetric,
    k = object$k,
    epsilon = object$epsilon,
    iter = object$iter
  )
}

#' @export
summary.dann_subspace_fit <- function(object, ...) {
  fields <- object[c(
    "dimension",
    "errors",
    "k",
    "kmetric",
    "epsilon",
    "plus",
    "iter",
    "iter.sub"
  )]
  structure(
    c(list(n = length(object$y), p = length(object$scale)), fields),
    class = "summary.dann_subspace_fit"
  )
}

#' @export
print.dann_subspace_fit <- function(x, ...) {
  print_selection(summary(x))
  invisible(x)
}

print_selection <- function(x) {
  cat(
    "DANN selected",
    x$dimension,
    "of",
    x$p,
    "dimensions using",
    x$n,
    "rows\n"
  )
}

#' @export
print.summary.dann_subspace_fit <- function(x, ...) {
  print_selection(x)
  cat(
    "k =",
    x$k,
    " kmetric =",
    x$kmetric,
    " plus =",
    x$plus,
    " epsilon =",
    x$epsilon,
    "\n"
  )
  cat(
    "Projection iterations:",
    x$iter.sub,
    " Classification iterations:",
    x$iter,
    "\n"
  )
  cat(
    "Selection mistakes by dimension and epsilon (projection uses all rows)\n"
  )
  for (i in seq_along(x$errors)) {
    cat("Pass", i, "\n")
    print(x$errors[[i]])
  }
  invisible(x)
}


minimum_cell <- function(errors) {
  as.vector(arrayInd(which.min(errors), dim(errors)))
}
