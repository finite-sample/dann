#' Standardize training and test predictors using training statistics
#'
#' @param x Numeric training matrix or data frame with nonconstant predictors.
#' @param newdata Numeric test data in training column order.
#' @return A list with standardized x and newdata, training column means (mean)
#'   and sample standard deviations (sd).
#' @export
#' @examples
#' standardize_predictors(matrix(1:6, ncol = 3), matrix(1:6, ncol = 3))
standardize_predictors <- function(x, newdata) {
  x <- training_matrix(x)
  newdata <- query_matrix(newdata, ncol(x), colnames(x))
  centers <- colMeans(x)
  scales <- sqrt(apply(x, 2, var))
  if (any(!is.finite(scales) | scales == 0)) {
    stop("Need finite, nonconstant predictors")
  }
  list(
    x = scale(x, centers, scales),
    newdata = scale(newdata, centers, scales),
    mean = centers,
    sd = scales
  )
}
