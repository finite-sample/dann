#' Select a discriminant subspace and classify new observations
#'
#' Selection counts leave-one-out classification mistakes after estimating
#' each projection on the full training sample. These are tuning scores,
#' not independent estimates of prediction error. The first epsilon sets the
#' projection. The minimum over dimensions and epsilon selects the dimension
#' (first minimum in column order). Prediction uses every supplied epsilon.
#'
#' @param x Numeric training matrix or data frame with nonconstant columns.
#' @param newdata Numeric matrix or data frame in training column order. When both
#'   matrices have column names, names and order must agree.
#' @param y Integer class labels, one per training row.
#' @param k Number of neighbors for classification.
#' @param metric_neighbors Neighborhood size for estimating the metric, as in [dann()].
#'   Selection requires at most n - 1 neighbors. Prediction reuses this size.
#' @param epsilon Nonnegative regularization values.
#' @param extra_dimensions Extra dimensions retained between selection passes.
#' @param trace Print the selection path.
#' @param object A fitted model from fit_dann_subspace().
#' @param iterations Metric iterations per classification during selection and prediction.
#' @param projection_iterations Iterations for estimating each projection during selection.
#' @param ... Must be empty. Prediction reuses the fitted settings.
#' @return fit_dann_subspace() returns a dann_subspace_fit containing input
#'   standard deviations (no centering at prediction), the projection,
#'   projected training data, labels, settings, selected dimension and
#'   mistake counts by dimension (rows) and epsilon (columns) for each pass.
#'   summary() omits training records. predict() returns
#'   a matrix of predicted labels with a column per epsilon.
#' @examples
#' x <- as.matrix(iris[, 1:4])
#' fit <- fit_dann_subspace(x, as.integer(iris$Species), metric_neighbors = 30)
#' summary(fit)
#' predict(fit, x[c(1, 51, 101), ])
#' @export
fit_dann_subspace <- function(
  x,
  y,
  k = 5,
  metric_neighbors = NULL,
  epsilon = 1,
  extra_dimensions = 1,
  trace = FALSE,
  iterations = 1,
  projection_iterations = 1
) {
  x <- training_matrix(x)
  n <- nrow(x)
  p <- ncol(x)
  assert_integerish(y, tol = 0, len = n, any.missing = FALSE)
  if (length(unique(y)) < 2) {
    stop("y must have at least 2 classes")
  }
  metric_neighbors <- metric_size(metric_neighbors, n, leave_one_out = TRUE)
  assert_count(k, positive = TRUE, tol = 0)
  if (k >= n) {
    stop("Selection requires k < n")
  }
  assert_count(extra_dimensions, tol = 0)
  assert_flag(trace)
  assert_numeric(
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
    candidate <- score_dann_subspace(
      x,
      y,
      metric_neighbors = metric_neighbors,
      k = k,
      epsilon = epsilon,
      dimensions = seq_len(ncol(x)),
      method = "dann",
      iterations = iterations,
      projection_iterations = projection_iterations
    )
    tuning_errors[[length(tuning_errors) + 1L]] <- candidate$errors
    selected_dimension <- minimum_cell(candidate$errors)[1]
    retained_dimension <- min(selected_dimension + extra_dimensions, ncol(x))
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
      metric_neighbors = metric_neighbors,
      epsilon = epsilon,
      extra_dimensions = extra_dimensions,
      iterations = iterations,
      projection_iterations = projection_iterations
    ),
    class = "dann_subspace_fit"
  )
}

#' @rdname fit_dann_subspace
#' @importFrom stats predict
#' @export
predict.dann_subspace_fit <- function(object, newdata, ...) {
  if (length(substitute(list(...))) > 1L) {
    stop("unused arguments in predict()")
  }
  newdata <- query_matrix(newdata, length(object$scale), names(object$scale))
  projected <- scale(newdata, FALSE, object$scale) %*% object$projection
  classifier <- dann(
    object$training,
    object$y,
    metric_neighbors = object$metric_neighbors,
    k = object$k,
    epsilon = object$epsilon,
    iterations = object$iterations
  )
  predict(classifier, projected)
}

#' @export
summary.dann_subspace_fit <- function(object, ...) {
  fields <- object[c(
    "dimension",
    "errors",
    "k",
    "metric_neighbors",
    "epsilon",
    "extra_dimensions",
    "iterations",
    "projection_iterations"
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
    " metric_neighbors =",
    x$metric_neighbors,
    " extra_dimensions =",
    x$extra_dimensions,
    " epsilon =",
    x$epsilon,
    "\n"
  )
  cat(
    "Projection iterations:",
    x$projection_iterations,
    " Classification iterations:",
    x$iterations,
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
