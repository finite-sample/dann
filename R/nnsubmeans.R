#' @rdname nnsubspace
#' @export
nnsubmeans <- function(
  x,
  y,
  k = NULL,
  epsilon = 1,
  fullw = FALSE,
  iter = 1,
  cv = FALSE
) {
  x <- training_matrix(x)
  assertFlag(cv)
  if (is.null(k)) {
    k <- min(20L, nrow(x) - cv)
  }
  local_between <- between_estimator(x, y, k, epsilon, fullw, iter, cv)
  endpoints <- matrix(0, nrow(x), 2L * ncol(x))
  for (i in seq_len(nrow(x))) {
    directions <- eigen(local_between(i), symmetric = TRUE)
    offset <- directions$vectors[, 1] * sqrt(max(0, directions$values[1])) / 2
    endpoints[i, ] <- c(x[i, ] + offset, x[i, ] - offset)
  }
  rownames(endpoints) <- rownames(x)
  if (!is.null(colnames(x))) {
    colnames(endpoints) <- c(
      paste0("plus_", colnames(x)),
      paste0("minus_", colnames(x))
    )
  }
  endpoints
}
