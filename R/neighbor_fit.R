new_neighbor_fit <- function(type, x, y, k, ...) {
  k <- assert_count(k, positive = TRUE, tol = 0, coerce = TRUE)
  if (k > nrow(x)) {
    stop("k cannot exceed number of training observations")
  }
  storage.mode(x) <- "double"
  # Native vote counts require consecutive indices even for gapped labels.
  labels <- sort(unique(y))
  structure(
    list(
      x = x,
      labels = labels,
      codes = match(y, labels),
      k = k,
      ...
    ),
    class = c(type, "neighbor_fit")
  )
}

#' Predict classes for new rows or leave one training row out at a time
#'
#' @param object A classifier from [dann()] or [knn()].
#' @param newdata Numeric matrix or data frame in training column order.
#' @param ... Must be empty. Settings come from the fitted classifier.
#' @return DANN returns a matrix with one column per epsilon. KNN returns
#'   a vector with an error count attribute for leave-one-out predictions.
#' @examples
#' fit <- knn(matrix(c(1, 2, 8, 9)), c(1, 1, 2, 2), k = 1)
#' predict(fit, matrix(3))
#' loo_predict(fit)
#' @export
loo_predict <- function(object) {
  if (!inherits(object, "neighbor_fit")) {
    stop("Use dann() or knn(). For subspace selection use cv_dann_subspace().")
  }
  if (object$k >= nrow(object$x)) {
    stop("k cannot exceed number of available neighbors")
  }
  classify_neighbors(object, NULL, leave_one_out = TRUE)
}

#' @rdname loo_predict
#' @export
predict.neighbor_fit <- function(object, newdata, ...) {
  if (length(substitute(list(...))) > 1L) {
    stop("unused arguments in predict()")
  }
  if (missing(newdata) || is.null(newdata)) {
    stop("Supply newdata to predict()")
  }
  newdata <- query_matrix(newdata, ncol(object$x), colnames(object$x))
  storage.mode(newdata) <- "double"
  classify_neighbors(object, newdata, leave_one_out = FALSE)
}

classify_neighbors <- function(object, newdata, leave_one_out) {
  if (inherits(object, "dann_fit")) {
    predict_dann(object, newdata, leave_one_out)
  } else {
    predict_knn(object, newdata, leave_one_out)
  }
}

#' @export
print.neighbor_fit <- function(x, ...) {
  method <- if (inherits(x, "dann_fit")) "DANN" else "KNN"
  cat(
    method,
    "using",
    nrow(x$x),
    "rows and",
    ncol(x$x),
    "predictors, k =",
    x$k,
    "\n"
  )
  invisible(x)
}
