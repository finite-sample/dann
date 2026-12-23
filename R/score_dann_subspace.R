#' Compare classification errors across subspace dimensions
#'
#' The first epsilon determines the projection learned from the training rows.
#' Without held-out data, each observation is excluded from its own neighbor
#' vote but contributes to the projection. These counts are tuning scores.
#'
#' @param x Numeric training matrix or data frame.
#' @param y Integer class labels, one per training row.
#' @param metric_neighbors Neighborhood for metric estimation. Uses the default of [dann()].
#' @param k Number of neighbors for classification.
#' @param epsilon Nonnegative regularization values for DANN. Ordinary nearest
#'   neighbors use the same projection and votes for every column.
#' @param standardize Standardize predictors using training means and deviations.
#' @param iterations Number of metric iterations per DANN classification.
#' @param projection_iterations Number of iterations for estimating the projection.
#' @param method Either "knn" or "dann".
#' @param dimensions Numbers of leading directions to retain.
#' @param newdata,new_labels Optional test predictors in training column order and its integer
#'   labels. Supply both together. A class unseen in training counts as a mistake.
#' @return A dann_subspace_scores object with eigenvalues, directions and a matrix of
#'   mistake counts by dimension (rows) and epsilon (columns).
#' @examples
#' x <- as.matrix(iris[, 1:4])
#' summary(score_dann_subspace(x, as.integer(iris$Species), metric_neighbors = 30))
#' @export
score_dann_subspace <- function(
  x,
  y,
  metric_neighbors = NULL,
  k = 5,
  epsilon = 1,
  standardize = TRUE,
  dimensions = seq_len(ncol(x)),
  projection_iterations = 1,
  iterations = 1,
  method = "knn",
  newdata,
  new_labels
) {
  assert_choice(method, c("knn", "dann"))
  x <- training_matrix(x)
  n <- nrow(x)
  p <- ncol(x)
  assert_integerish(y, tol = 0, len = n, any.missing = FALSE)
  n_classes <- length(unique(y))
  if (n_classes < 2L) {
    stop("y must have at least 2 classes")
  }
  assert_count(k, positive = TRUE, tol = 0)
  assert_count(projection_iterations, positive = TRUE, tol = 0)
  assert_count(iterations, positive = TRUE, tol = 0)
  assert_integerish(
    dimensions,
    tol = 0,
    lower = 1,
    upper = p,
    min.len = 1,
    any.missing = FALSE
  )
  assert_numeric(
    epsilon,
    lower = 0,
    finite = TRUE,
    min.len = 1,
    any.missing = FALSE
  )
  assert_flag(standardize)
  if (method == "knn" && iterations != 1) {
    stop("iterations requires method = 'dann'")
  }
  leave_one_out <- missing(newdata)
  metric_neighbors <- metric_size(
    metric_neighbors,
    n,
    leave_one_out && method == "dann"
  )
  if (leave_one_out != missing(new_labels)) {
    stop("Supply newdata and new_labels together")
  }
  if (k > n - as.integer(leave_one_out)) {
    stop("k exceeds the available neighbors")
  }
  if (!leave_one_out) {
    newdata <- query_matrix(newdata, p, colnames(x))
    assert_integerish(new_labels, tol = 0, len = nrow(newdata), any.missing = FALSE)
  }
  if (standardize) {
    centers <- apply(x, 2, mean)
    scales <- sqrt(apply(x, 2, var))
    if (any(!is.finite(scales) | scales == 0)) {
      stop("Need finite, nonconstant predictors")
    }
    x <- scale(x, center = centers, scale = scales)
    if (!leave_one_out) {
      newdata <- scale(newdata, center = centers, scale = scales)
    }
  }
  storage.mode(x) <- "double"

  between <- average_between_scatter(
    x,
    as.integer(factor(y)),
    n_classes,
    metric_neighbors,
    epsilon[1],
    FALSE,
    projection_iterations,
    FALSE
  )
  projection <- eigen(between)
  x <- x %*% projection$vectors
  if (!leave_one_out) {
    newdata <- newdata %*% projection$vectors
  }
  truth <- if (leave_one_out) y else new_labels
  errors <- matrix(
    0,
    length(dimensions),
    length(epsilon),
    dimnames = list(as.character(dimensions), epsilon_labels(epsilon))
  )
  for (i in seq_along(dimensions)) {
    columns <- seq_len(dimensions[i])
    train <- x[, columns, drop = FALSE]
    model <- if (method == "knn") {
      knn(train, y, k = k)
    } else {
      dann(
        train,
        y,
        k = k,
        metric_neighbors = metric_neighbors,
        epsilon = epsilon,
        iterations = iterations
      )
    }
    predicted <- if (leave_one_out) {
      loo_predict(model)
    } else {
      predict(model, newdata[, columns, drop = FALSE])
    }
    errors[i, ] <- colSums(as.matrix(predicted) != truth)
  }
  projection$errors <- errors
  if (standardize) {
    projection$scale <- scales
    projection$centers <- centers
  }
  class(projection) <- "dann_subspace_scores"
  projection
}

#' @export
summary.dann_subspace_scores <- function(object, ...) {
  structure(
    list(values = object$values, errors = object$errors),
    class = "summary.dann_subspace_scores"
  )
}

#' @export
print.dann_subspace_scores <- function(x, ...) {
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
print.summary.dann_subspace_scores <- function(x, ...) {
  cat("Eigenvalues\n")
  print(x$values)
  cat("Mistakes by dimension and epsilon\n")
  print(x$errors)
  invisible(x)
}
