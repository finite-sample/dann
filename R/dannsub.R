#' Compare classification errors across subspace dimensions
#'
#' The first epsilon determines the projection learned from the training rows.
#' Without held-out data, each observation is excluded from its own neighbor
#' vote but contributes to the projection. These counts are tuning scores.
#'
#' @param x Numeric training matrix or data frame.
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
#' @param xnew,ynew Optional test matrix or data frame in training column order and its integer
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
  x <- training_matrix(x)
  n <- nrow(x)
  p <- ncol(x)
  assertIntegerish(y, len = n, any.missing = FALSE)
  n_classes <- length(unique(y))
  if (n_classes < 2L) {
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
    xnew <- query_matrix(xnew, p, colnames(x))
    assertIntegerish(ynew, len = nrow(xnew), any.missing = FALSE)
  }
  if (scalex) {
    centers <- apply(x, 2, mean)
    scales <- sqrt(apply(x, 2, var))
    if (any(!is.finite(scales) | scales == 0)) {
      stop("Need finite, nonconstant predictors")
    }
    x <- scale(x, center = centers, scale = scales)
    if (!cv) xnew <- scale(xnew, center = centers, scale = scales)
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
    as.integer(n_classes),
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
    means = matrix(double(n_classes * p), n_classes, p),
    weight = double(n),
    between = matrix(double(p^2), p, p),
    double(n + 2 * p^2 + 3 * p),
    PACKAGE = "dann"
  )$between

  projection <- eigen(between)
  x <- x %*% projection$vectors
  if (!cv) {
    xnew <- xnew %*% projection$vectors
  }
  truth <- if (cv) y else ynew
  errors <- matrix(
    0,
    length(dims),
    length(epsilon),
    dimnames = list(as.character(dims), epsilon_labels(epsilon))
  )
  for (i in seq_along(dims)) {
    columns <- seq_len(dims[i])
    train <- x[, columns, drop = FALSE]
    test <- if (cv) NULL else xnew[, columns, drop = FALSE]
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
  projection$errors <- errors
  if (scalex) {
    projection$scale <- scales
    projection$centers <- centers
  }
  class(projection) <- "dannsub"
  projection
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
