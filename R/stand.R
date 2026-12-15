#' Standardize training and test predictors using training statistics
#'
#' @param x Numeric training matrix or data frame with nonconstant predictors.
#' @param xx Numeric test data in training column order.
#' @return A list with standardized x and xx, training column means (mean)
#'   and sample standard deviations (sd).
#' @export
#' @examples
#' stand(matrix(1:6, ncol = 3), matrix(1:6, ncol = 3))
stand <- function(x, xx) {
  x <- training_matrix(x)
  xx <- query_matrix(xx, ncol(x), colnames(x))
  centers <- colMeans(x)
  scales <- sqrt(apply(x, 2, var))
  if (any(!is.finite(scales) | scales == 0)) {
    stop("Need finite, nonconstant predictors")
  }
  list(
    x = scale(x, centers, scales),
    xx = scale(xx, centers, scales),
    mean = centers,
    sd = scales
  )
}
