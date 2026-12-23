# The diagonal and scalar paths use one column per work array. Only the
# full covariance path needs eigenvectors and an inverse covariance matrix.
metric_workspace_size <- function(p, fullw) {
  if (fullw) p^2 else p
}

allocate_metric_scratch <- function(n, p, fullw) {
  double(n + 3 * p + 2 * metric_workspace_size(p, fullw))
}

distance_inputs <- function(
  x,
  y,
  newdata,
  exclude_row,
  epsilon,
  covariance,
  iterations
) {
  x <- training_matrix(x)
  n <- nrow(x)
  p <- ncol(x)
  assert_integerish(y, tol = 0, len = n, any.missing = FALSE)
  labels <- sort(unique(y))
  if (length(labels) < 2L) {
    stop("y must have at least 2 classes")
  }
  assert_count(exclude_row, tol = 0)
  if (exclude_row > n) {
    stop("exclude_row must be zero or a training row index")
  }
  assert_number(epsilon, lower = 0, finite = TRUE)
  validate_covariance(covariance)
  assert_count(iterations, positive = TRUE, tol = 0)
  if (exclude_row > 0 && !is.null(newdata)) {
    stop("Specify either newdata or a positive exclude_row")
  }
  if (is.null(newdata)) {
    newdata <- if (exclude_row > 0) {
      x[exclude_row, , drop = FALSE]
    } else {
      colMeans(x)
    }
  }
  if (is.null(dim(newdata))) {
    newdata <- matrix(newdata, nrow = 1, dimnames = list(NULL, names(newdata)))
  }
  newdata <- query_matrix(newdata, p, colnames(x))
  if (nrow(newdata) != 1L) {
    stop("newdata must contain one query row")
  }
  storage.mode(x) <- "double"
  storage.mode(newdata) <- "double"
  list(
    x = x,
    query = newdata,
    codes = match(y, labels),
    n_classes = length(labels)
  )
}

#' Compute local discriminant distances for one query
#'
#' `dann_distances()` estimates a metric from a fixed neighborhood. `shrinking_dann_distances()`
#' can shrink the neighborhood between iterations.
#' When all selected neighbors have zero tricube weight, they receive
#' equal weight for estimating the local metric.
#' @param x Numeric training matrix or data frame.
#' @param y Integer class labels, one per training row.
#' @param newdata Numeric vector or one-row matrix in predictor order. Defaults to
#'   the column means when exclude_row is zero.
#' @param metric_neighbors Initial neighborhood size. Defaults to half the training
#'   rows, rounded down. Excludes the query row when exclude_row is positive.
#' @param stop_neighbors Stop before a pass with this many or fewer neighbors.
#'   Must be smaller than metric_neighbors. Defaults to the smaller of 5 and metric_neighbors - 1.
#' @param rate Fraction of neighbors retained per pass, in (0, 1].
#' @param epsilon Nonnegative regularization value.
#' @inheritParams dann
#' @param iterations Maximum number of metric iterations.
#' @param exclude_row Zero for an external query or a one-based training row index.
#'   Omit newdata when using a training row.
#' @return A list of native results. `dist` contains squared within-class
#'   distances and `weight` adds class separation to epsilon times `dist`.
#'   For `dann_distances()` both follow training order. For `shrinking_dann_distances()` they
#'   follow `which`, the training row indices in neighborhood order. Later
#'   passes only update the active neighborhood. `kback[1]` counts passes.
#' @export
#' @examples
#' x <- as.matrix(iris[, 1:4])
#' y <- as.integer(iris$Species)
#' distances <- dann_distances(x, y, exclude_row = 1, metric_neighbors = 30)
#' head(distances$weight)
#' shrinking_dann_distances(x, y, metric_neighbors = 30, iterations = 2)$kback
dann_distances <- function(
  x,
  y,
  newdata = NULL,
  metric_neighbors = NULL,
  epsilon = 1,
  covariance = "diagonal",
  iterations = 1,
  exclude_row = 0
) {
  inputs <- distance_inputs(
    x,
    y,
    newdata,
    exclude_row,
    epsilon,
    covariance,
    iterations
  )
  fullw <- covariance == "full"
  scalar <- covariance == "scalar"
  result <- fixed_distances(
    inputs,
    metric_neighbors,
    epsilon,
    fullw,
    scalar,
    iterations,
    exclude_row
  )
  p <- ncol(inputs$x)
  if (fullw) {
    dim(result$covw) <- c(p, p)
  } else {
    # Preserve the public matrix and the two zero-filled native work arrays.
    result$covw <- diag(result$covw, nrow = p)
    result$vectors <- result[[21L]] <- double(p^2)
  }
  result
}

fixed_distances <- function(
  inputs,
  metric_neighbors,
  epsilon,
  fullw,
  scalar,
  iterations,
  exclude_row
) {
  n <- nrow(inputs$x)
  p <- ncol(inputs$x)
  metric_neighbors <- validate_distance_neighbors(
    metric_neighbors,
    n,
    exclude_row
  )
  workspace_size <- metric_workspace_size(p, fullw)
  # withmean uses the distance buffer for p column means before writing n distances.
  result <- .Fortran(
    "nndist",
    n,
    p,
    inputs$n_classes,
    as.integer(metric_neighbors),
    inputs$x,
    inputs$query,
    as.integer(exclude_row),
    inputs$codes,
    as.integer(iterations),
    fullw,
    scalar,
    epsilon = as.double(epsilon),
    which = integer(n),
    dist = double(max(n, p)),
    covw = double(workspace_size),
    variance_floor = as.double(1e-04),
    means = matrix(double(inputs$n_classes * p), inputs$n_classes, p),
    weight = double(n),
    values = double(p),
    vectors = double(workspace_size),
    double(workspace_size),
    double(n + 2 * p),
    PACKAGE = "dann"
  )
  result$dist <- result$dist[seq_len(n)]
  result
}

validate_distance_neighbors <- function(metric_neighbors, n, exclude_row) {
  if (is.null(metric_neighbors)) {
    metric_neighbors <- n %/% 2L
  }
  assert_count(metric_neighbors, positive = TRUE, tol = 0)
  if (metric_neighbors > n - (exclude_row > 0)) {
    stop("metric_neighbors exceeds the available rows")
  }
  as.integer(metric_neighbors)
}
