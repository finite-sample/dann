#' @rdname nndist
#' @export
nndist2 <- function(
  x,
  y,
  x0 = NULL,
  kmetric = NULL,
  ktarget = NULL,
  rate = 0.5,
  epsilon = 1,
  fullw = FALSE,
  scalar = FALSE,
  iter = 1,
  cv = 0
) {
  inputs <- distance_inputs(x, y, x0, cv, epsilon, fullw, scalar, iter)
  n <- nrow(inputs$x)
  p <- ncol(inputs$x)
  if (is.null(kmetric)) {
    kmetric <- n %/% 2L
  }
  kmetric <- metric_size(kmetric, n, cv > 0)
  if (is.null(ktarget)) {
    ktarget <- min(5L, kmetric - 1L)
  }
  assertCount(ktarget)
  if (ktarget >= kmetric) {
    stop("ktarget must be smaller than kmetric")
  }
  assertNumber(rate, lower = 0, upper = 1)
  if (rate == 0) {
    stop("rate must be positive")
  }
  result <- .Fortran(
    "nndist2",
    n,
    p,
    inputs$n_classes,
    k = as.integer(c(kmetric, ktarget, iter)),
    rem = as.double(c(rate, epsilon, 1e-04)),
    inputs$x,
    inputs$query,
    as.integer(cv),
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
    ynew = integer(n),
    kback = integer(2),
    PACKAGE = "dann"
  )
  result$dist <- result$dist[seq_len(n)]
  result
}
