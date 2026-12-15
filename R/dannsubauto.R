#' Select a discriminant subspace and classify new observations
#'
#' Selection counts leave-one-out classification mistakes after estimating
#' each projection on the full training sample. These are tuning scores,
#' not independent estimates of prediction error. The first epsilon sets the
#' projection. The minimum over dimensions and epsilon selects the dimension
#' (first minimum in column order). Prediction uses every supplied epsilon.
#'
#' @param x Numeric training matrix with nonconstant columns.
#' @param testx,newdata Numeric matrix in training column order. When both
#'   matrices have column names, names and order must agree.
#' @param y Integer class labels, one per training row.
#' @param k Number of neighbors for classification.
#' @param kmetric Neighborhood size for estimating the metric, as in [dann()].
#'   Selection requires at most n - 1 neighbors. Prediction reuses this size.
#' @param epsilon Nonnegative regularization values.
#' @param plus Extra dimensions retained between selection passes.
#' @param trace Print the selection path.
#' @param object A fitted model from fit_dannsubauto().
#' @param iter Metric iterations per classification during selection and prediction.
#' @param iter.sub Iterations for estimating each projection during selection.
#' @param ... Must be empty. Prediction reuses the fitted settings.
#' @return fit_dannsubauto() returns a dannsubauto_fit containing input
#'   standard deviations (no centering at prediction), the projection,
#'   projected training data, labels, settings, selected dimension and
#'   mistake counts by dimension (rows) and epsilon (columns) for each pass.
#'   summary() omits training records. predict() and dannsubauto() return
#'   a matrix of predicted labels with a column per epsilon.
#' @examples
#' x <- as.matrix(iris[, 1:4])
#' fit <- fit_dannsubauto(x, as.integer(iris$Species), kmetric = 30)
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
  ...,
  iter = 1,
  iter.sub = 1
) {
  if (length(substitute(list(...))) > 1L) {
    stop("unused arguments in dannsubauto()")
  }
  fit <- fit_dannsubauto(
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
fit_dannsubauto <- function(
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
  assertMatrix(
    x,
    mode = "numeric",
    any.missing = FALSE,
    min.rows = 2,
    min.cols = 1
  )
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
  trans <- diag(p)
  path <- list()
  repeat {
    if (trace) {
      cat("new dimension", ncol(x), "\n")
    }
    sub <- dannsub(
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
    path[[length(path) + 1L]] <- sub$errors
    chosen <- min2d(sub$errors)[1]
    retained <- min(chosen + plus, ncol(x))
    step <- sub$vectors[, seq_len(retained), drop = FALSE] / sub$scale
    x <- x %*% step
    trans <- trans %*% step
    if (trace) {
      print(sub$errors)
    }
    if (retained == nrow(step)) break
  }
  if (trace) {
    cat("chosen dimension", chosen, "\n")
  }
  structure(
    list(
      dimension = chosen,
      errors = path,
      scale = scales,
      projection = trans[, seq_len(chosen), drop = FALSE],
      training = x[, seq_len(chosen), drop = FALSE],
      y = y,
      k = k,
      kmetric = kmetric,
      epsilon = epsilon,
      plus = plus,
      iter = iter,
      iter.sub = iter.sub
    ),
    class = "dannsubauto_fit"
  )
}

#' @rdname dannsubauto
#' @importFrom stats predict
#' @export
predict.dannsubauto_fit <- function(object, newdata, ...) {
  if (length(substitute(list(...))) > 1L) {
    stop("unused arguments in predict()")
  }
  assertMatrix(
    newdata,
    mode = "numeric",
    ncols = length(object$scale),
    min.rows = 1,
    any.missing = FALSE
  )
  if (
    !is.null(names(object$scale)) &&
      !is.null(colnames(newdata)) &&
      !identical(names(object$scale), colnames(newdata))
  ) {
    stop("Predictor names and order must match training data")
  }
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
summary.dannsubauto_fit <- function(object, ...) {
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
    class = "summary.dannsubauto_fit"
  )
}

#' @export
print.dannsubauto_fit <- function(x, ...) {
  s <- summary(x)
  cat(
    "DANN selected",
    s$dimension,
    "of",
    s$p,
    "dimensions using",
    s$n,
    "rows\n"
  )
  invisible(x)
}

#' @export
print.summary.dannsubauto_fit <- function(x, ...) {
  cat(
    "DANN selected",
    x$dimension,
    "of",
    x$p,
    "dimensions using",
    x$n,
    "rows\n"
  )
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
