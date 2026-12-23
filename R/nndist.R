# The diagonal and scalar paths use one column per work array. Only the
# full covariance path needs eigenvectors and an inverse covariance matrix.
metric_workspace_size <- function(p, fullw) {
  if (fullw) p^2 else p
}

allocate_metric_scratch <- function(n, p, fullw) {
  double(n + 3 * p + 2 * metric_workspace_size(p, fullw))
}

distance_inputs <- function(x, y, x0, cv, epsilon, fullw, scalar, iter) {
  x <- training_matrix(x)
  n <- nrow(x)
  p <- ncol(x)
  assertIntegerish(y, len = n, any.missing = FALSE)
  labels <- sort(unique(y))
  if (length(labels) < 2L) {
    stop("y must have at least 2 classes")
  }
  assertCount(cv)
  if (cv > n) {
    stop("cv must be zero or a training row index")
  }
  assertNumber(epsilon, lower = 0, finite = TRUE)
  check_covariance(fullw, scalar)
  assertCount(iter, positive = TRUE)
  if (cv > 0 && !is.null(x0)) {
    stop("Specify either x0 or a positive cv")
  }
  if (is.null(x0)) {
    x0 <- if (cv > 0) x[cv, , drop = FALSE] else colMeans(x)
  }
  if (is.null(dim(x0))) {
    x0 <- matrix(x0, nrow = 1, dimnames = list(NULL, names(x0)))
  }
  x0 <- query_matrix(x0, p, colnames(x))
  if (nrow(x0) != 1L) {
    stop("x0 must contain one query row")
  }
  storage.mode(x) <- "double"
  storage.mode(x0) <- "double"
  list(x = x, query = x0, codes = match(y, labels), n_classes = length(labels))
}

#' Compute local discriminant distances for one query
#'
#' `nndist()` estimates a metric from a fixed neighborhood. `nndist2()`
#' can shrink the neighborhood between iterations.
#' When all selected neighbors have zero tricube weight, they receive
#' equal weight for estimating the local metric.
#' @param x Numeric training matrix or data frame.
#' @param y Integer class labels, one per training row.
#' @param x0 Numeric vector or one-row matrix in predictor order. Defaults to
#'   the column means when cv is zero.
#' @param k,kmetric Initial neighborhood size. Defaults to half the training
#'   rows, rounded down. Excludes the query row when cv is positive.
#' @param ktarget Stop before a pass with this many or fewer neighbors.
#'   Must be smaller than kmetric. Defaults to the smaller of 5 and kmetric - 1.
#' @param rate Fraction of neighbors retained per pass, in (0, 1].
#' @param epsilon Nonnegative regularization value.
#' @param fullw Use a full within-class covariance matrix.
#' @param scalar Use a common variance for all predictors. Requires fullw = FALSE.
#' @param iter Maximum number of metric iterations.
#' @param cv Zero for an external query or a one-based training row index.
#'   Omit x0 when using a training row.
#' @return A list of native results. `dist` contains squared within-class
#'   distances and `weight` adds class separation to epsilon times `dist`.
#'   For `nndist()` both vectors follow training order. For `nndist2()` they
#'   follow `which`, the training row indices in neighborhood order. Later
#'   passes only update the active neighborhood. `kback[1]` counts passes.
#' @export
#' @examples
#' x <- as.matrix(iris[, 1:4])
#' y <- as.integer(iris$Species)
#' distances <- nndist(x, y, cv = 1, k = 30)
#' head(distances$weight)
#' nndist2(x, y, kmetric = 30, iter = 2)$kback
nndist <- function(
  x,
  y,
  x0 = NULL,
  k = NULL,
  epsilon = 1,
  fullw = FALSE,
  scalar = FALSE,
  iter = 1,
  cv = 0
) {
  inputs <- distance_inputs(x, y, x0, cv, epsilon, fullw, scalar, iter)
  result <- fixed_distances(inputs, k, epsilon, fullw, scalar, iter, cv)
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

fixed_distances <- function(inputs, k, epsilon, fullw, scalar, iter, cv) {
  n <- nrow(inputs$x)
  p <- ncol(inputs$x)
  k <- validate_distance_neighbors(k, n, cv)
  workspace_size <- metric_workspace_size(p, fullw)
  # withmean uses the distance buffer for p column means before writing n distances.
  result <- .Fortran(
    "nndist",
    n,
    p,
    inputs$n_classes,
    as.integer(k),
    inputs$x,
    inputs$query,
    as.integer(cv),
    inputs$codes,
    as.integer(iter),
    fullw,
    scalar,
    epsilon = as.double(epsilon),
    which = integer(n),
    dist = double(max(n, p)),
    covw = double(workspace_size),
    covmin = as.double(1e-04),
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

validate_distance_neighbors <- function(k, n, cv) {
  if (is.null(k)) {
    k <- n %/% 2L
  }
  assertCount(k, positive = TRUE)
  if (k > n - (cv > 0)) {
    stop("k exceeds the available rows")
  }
  as.integer(k)
}
