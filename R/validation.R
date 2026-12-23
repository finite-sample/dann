validate_covariance <- function(covariance) {
  assert_choice(covariance, c("diagonal", "scalar", "full"))
}

epsilon_labels <- function(epsilon) {
  labels <- as.character(epsilon)
  if (length(unique(labels)) < length(unique(epsilon))) {
    labels <- sprintf("%.17g", epsilon)
  }
  labels
}

training_matrix <- function(x) {
  x <- as.matrix(x)
  assert_matrix(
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
  assert_matrix(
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

metric_size <- function(metric_neighbors, n, leave_one_out = FALSE) {
  available <- n - as.integer(leave_one_out)
  if (is.null(metric_neighbors)) {
    return(min(available, max(50L, round(0.2 * n))))
  }
  assert_count(metric_neighbors, positive = TRUE, tol = 0)
  if (metric_neighbors > available) {
    stop("metric_neighbors cannot exceed number of available observations")
  }
  as.integer(metric_neighbors)
}
