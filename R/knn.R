#' Classify new rows by nearest-neighbor vote
#'
#' @param x Numeric training matrix or data frame.
#' @param y Training labels, one per row.
#' @param k Number of neighbors voting on each prediction.
#' @return A classifier for use with [predict()] or [loo_predict()].
#'   Class vote ties are broken at random. Equal distances at the
#'   neighborhood boundary favor earlier rows.
#' @export
#' @examples
#' fit <- knn(matrix(1:4), c("a", "a", "b", "b"), k = 1)
#' predict(fit, matrix(1.2))
knn <- function(x, y, k = 5) {
  x <- as.matrix(x)

  assert_matrix(
    x,
    mode = "numeric",
    any.missing = FALSE,
    min.rows = 1,
    min.cols = 1
  )
  if (is.factor(y) || is.character(y)) {
    assert_vector(y, len = nrow(x), any.missing = FALSE)
  } else {
    assert_integerish(y, tol = 0, len = nrow(x), any.missing = FALSE)
  }
  new_neighbor_fit("knn_fit", x, y, k)
}

predict_knn <- function(object, newdata, leave_one_out) {
  n <- nrow(object$x)
  p <- ncol(object$x)
  if (leave_one_out) {
    out <- .Fortran(
      "knncv",
      n,
      p,
      object$x,
      object$codes,
      predictions = integer(n),
      error = integer(1),
      object$k,
      as.single(runif(n)),
      double(n),
      PACKAGE = "dann"
    )
  } else {
    queries <- nrow(newdata)
    out <- .Fortran(
      "knn",
      object$k,
      n,
      queries,
      p,
      object$x,
      object$codes,
      newdata,
      predictions = integer(queries),
      as.single(runif(queries)),
      double(queries),
      PACKAGE = "dann"
    )
  }
  predictions <- object$labels[out$predictions]
  if (leave_one_out) {
    attr(predictions, "error") <- out$error
  }
  predictions
}
