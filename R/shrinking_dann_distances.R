#' @rdname dann_distances
#' @export
shrinking_dann_distances <- function(
  x,
  y,
  newdata = NULL,
  metric_neighbors = NULL,
  stop_neighbors = NULL,
  rate = 0.5,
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
  n <- nrow(inputs$x)
  p <- ncol(inputs$x)
  if (is.null(metric_neighbors)) {
    metric_neighbors <- n %/% 2L
  }
  metric_neighbors <- metric_size(metric_neighbors, n, exclude_row > 0)
  if (is.null(stop_neighbors)) {
    stop_neighbors <- min(5L, metric_neighbors - 1L)
  }
  assert_count(stop_neighbors, tol = 0)
  if (stop_neighbors >= metric_neighbors) {
    stop("stop_neighbors must be smaller than metric_neighbors")
  }
  assert_number(rate, lower = 0, upper = 1)
  if (rate == 0) {
    stop("rate must be positive")
  }
  result <- .Fortran(
    "nndist2",
    n,
    p,
    inputs$n_classes,
    neighborhood = as.integer(c(metric_neighbors, stop_neighbors, iterations)),
    rem = as.double(c(rate, epsilon, 1e-04)),
    inputs$x,
    inputs$query,
    as.integer(exclude_row),
    inputs$codes,
    c(fullw, scalar),
    which = integer(n),
    dist = double(max(n, p)),
    metric = double(p^2),
    covw = double(p^2),
    means = double(inputs$n_classes * p),
    weight = double(n),
    values = double(p),
    vectors = double(p * p),
    double(p * p),
    double(n + 2 * p),
    matrix(0, n, p),
    new_labels = integer(n),
    kback = integer(2),
    PACKAGE = "dann"
  )
  result$dist <- result$dist[seq_len(n)]
  result
}
