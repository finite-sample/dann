#' @rdname average_dann_scatter
#' @export
dann_direction_endpoints <- function(
  x,
  y,
  metric_neighbors = NULL,
  epsilon = 1,
  covariance = "scalar",
  iterations = 1,
  leave_one_out = FALSE
) {
  checkmate::assertChoice(covariance, c("scalar", "full"))
  x <- training_matrix(x)
  assertFlag(leave_one_out)
  if (is.null(metric_neighbors)) {
    metric_neighbors <- min(20L, nrow(x) - leave_one_out)
  }
  local_between <- make_local_scatter_estimator(
    x,
    y,
    metric_neighbors,
    epsilon,
    covariance,
    iterations,
    leave_one_out
  )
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

make_local_scatter_estimator <- function(
  x,
  y,
  metric_neighbors,
  epsilon,
  covariance,
  iterations,
  leave_one_out
) {
  assertFlag(leave_one_out)
  fullw <- covariance == "full"
  inputs <- distance_inputs(x, y, NULL, 0L, epsilon, covariance, iterations)
  # All queries share the same training matrix and class coding.
  function(i) {
    query <- inputs
    query$query <- inputs$x[i, , drop = FALSE]
    index <- if (leave_one_out) i else 0L
    distances <- fixed_distances(
      query,
      metric_neighbors,
      epsilon,
      fullw,
      !fullw,
      iterations,
      index
    )
    crossprod(distances$means)
  }
}
