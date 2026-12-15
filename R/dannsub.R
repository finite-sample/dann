#' Compare classification errors across subspace dimensions
#'
#' The first epsilon determines the projection learned from the training rows.
#' Without held-out data, each observation is excluded from its own neighbor
#' vote but contributes to the projection. These counts are tuning scores.
#'
#' @param x Numeric training matrix.
#' @param y Integer class labels, one per training row.
#' @param km Neighborhood for metric estimation. Uses the default of [dann()].
#' @param k Number of neighbors for classification.
#' @param epsilon Nonnegative regularization values for DANN. Ordinary nearest
#'   neighbors use the same projection and votes for every column.
#' @param fullw,scalar The original projection routine requires fullw = FALSE
#'   and scalar = TRUE. These settings apply to the projection only.
#' @param scalex Standardize predictors using training means and deviations.
#' @param iter Number of metric iterations per DANN classification.
#' @param iter.sub Number of iterations for estimating the projection.
#' @param method Either "knn" or "dann".
#' @param dims Numbers of leading directions to retain.
#' @param xnew,ynew Optional test matrix in training column order and its integer
#'   labels. Supply both together. A class unseen in training counts as a mistake.
#' @return A dannsub object with eigenvalues, directions and a matrix of
#'   mistake counts by dimension (rows) and epsilon (columns).
#' @examples
#' x <- as.matrix(iris[, 1:4])
#' summary(dannsub(x, as.integer(iris$Species), km = 30))
#' @export
dannsub <- function(
  x,
  y,
  km = NULL,
  k = 5,
  epsilon = 1,
  fullw = FALSE,
  scalex = TRUE,
  scalar = TRUE,
  dims = seq_len(ncol(x)),
  iter.sub = 1,
  iter = 1,
  method = "knn",
  xnew,
  ynew
) {
  checkmate::assertChoice(method, c("knn", "dann"))
  assertMatrix(
    x,
    mode = "numeric",
    any.missing = FALSE,
    min.rows = 2,
    min.cols = 1
  )
  n <- nrow(x)
  p <- ncol(x)
  assertIntegerish(y, len = n, any.missing = FALSE)
  nclass <- length(unique(y))
  if (nclass < 2L) {
    stop("y must have at least 2 classes")
  }
  assertCount(k, positive = TRUE)
  assertCount(iter.sub, positive = TRUE)
  assertCount(iter, positive = TRUE)
  assertIntegerish(dims, lower = 1, upper = p, min.len = 1, any.missing = FALSE)
  assertNumeric(
    epsilon,
    lower = 0,
    finite = TRUE,
    min.len = 1,
    any.missing = FALSE
  )
  assertFlag(scalex)
  if (!identical(fullw, FALSE) || !identical(scalar, TRUE)) {
    stop("The projection requires fullw = FALSE and scalar = TRUE")
  }
  if (method == "knn" && iter != 1) {
    stop("iter requires method = 'dann'")
  }
  cv <- missing(xnew)
  km <- metric_size(km, n, cv && method == "dann")
  if (cv != missing(ynew)) {
    stop("Supply xnew and ynew together")
  }
  if (k > n - as.integer(cv)) {
    stop("k exceeds the available neighbors")
  }
  if (!cv) {
    assertMatrix(
      xnew,
      mode = "numeric",
      ncols = p,
      min.rows = 1,
      any.missing = FALSE
    )
    assertIntegerish(ynew, len = nrow(xnew), any.missing = FALSE)
    if (
      !is.null(colnames(x)) &&
        !is.null(colnames(xnew)) &&
        !identical(colnames(x), colnames(xnew))
    ) {
      stop("Predictor names and order must match training data")
    }
  }
  if (scalex) {
    mm <- apply(x, 2, mean)
    dd <- sqrt(apply(x, 2, var))
    if (any(!is.finite(dd) | dd == 0)) {
      stop("Need finite, nonconstant predictors")
    }
    x <- scale(x, center = mm, scale = dd)
    if (!cv) xnew <- scale(xnew, center = mm, scale = dd)
  }
  storage.mode(x) <- "double"

  # Only the native projection needs consecutive class indices. Its distance
  # buffer also holds p temporary column means in withmean.f.
  between <- .Fortran(
    "dannsub",
    as.integer(n),
    as.integer(p),
    x,
    as.integer(factor(y)),
    as.integer(nclass),
    double(p),
    as.integer(km),
    as.integer(iter.sub),
    fullw,
    scalar,
    epsilon = as.double(epsilon[1]),
    which = integer(n),
    dist = double(max(n, p)),
    covw = matrix(double(p^2), p, p),
    covmin = as.double(1e-04),
    means = matrix(double(nclass * p), nclass, p),
    weight = double(n),
    between = matrix(double(p^2), p, p),
    double(n + 2 * p^2 + 3 * p),
    PACKAGE = "dann"
  )$between

  eb <- eigen(between)
  x <- x %*% eb$vectors
  if (!cv) {
    xnew <- xnew %*% eb$vectors
  }
  truth <- if (cv) y else ynew
  errors <- matrix(
    0,
    length(dims),
    length(epsilon),
    dimnames = list(as.character(dims), as.character(epsilon))
  )
  for (i in seq_along(dims)) {
    cols <- seq_len(dims[i])
    train <- x[, cols, drop = FALSE]
    test <- if (cv) NULL else xnew[, cols, drop = FALSE]
    if (method == "knn") {
      predicted <- if (cv) knncv(train, y, k) else knn(train, test, y, k)
      errors[i, ] <- sum(predicted != truth)
    } else {
      predicted <- dann(
        train,
        test,
        y,
        k = k,
        kmetric = km,
        epsilon = epsilon,
        cv = cv,
        iter = iter
      )
      errors[i, ] <- colSums(predicted != truth)
    }
  }
  eb$errors <- errors
  if (scalex) {
    eb$scale <- dd
    eb$centers <- mm
  }
  class(eb) <- "dannsub"
  eb
}

#' @export
summary.dannsub <- function(object, ...) {
  structure(
    list(values = object$values, errors = object$errors),
    class = "summary.dannsub"
  )
}

#' @export
print.dannsub <- function(x, ...) {
  cat(
    "DANN subspace with",
    length(x$values),
    "eigenvalues and",
    nrow(x$errors),
    "candidate dimensions\n"
  )
  invisible(x)
}

#' @export
print.summary.dannsub <- function(x, ...) {
  cat("Eigenvalues\n")
  print(x$values)
  cat("Mistakes by dimension and epsilon\n")
  print(x$errors)
  invisible(x)
}
