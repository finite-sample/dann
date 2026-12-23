#' Estimate prediction error after selecting a discriminant subspace
#'
#' Each fold is held out before scaling, estimating directions or selecting
#' a dimension. The remaining rows determine the fitted model, including
#' the metric neighborhood when metric_neighbors is NULL. Each row is predicted once.
#'
#' @inheritParams fit_dann_subspace
#' @param folds Number of folds (default 5) or an integer vector of fold
#'   identifiers, one per row. With a count, rows are shuffled within class
#'   and distributed across folds. Use set.seed() for reproducibility.
#'   Supply identifiers to keep related observations together.
#' @param epsilon One nonnegative regularization value chosen before assessment.
#' @details Each training split needs two classes, nonconstant predictors,
#'   and more rows than k and any explicit kmetric. A test class absent
#'   from training always counts as a mistake. Use a separate test set if
#'   you choose settings by comparing these error rates.
#' @return A dann_subspace_cv object with predictions and fold_id in input
#'   order, the fraction of all rows misclassified (error_rate), settings,
#'   and a folds table. The table reports test size, mistakes, test rows with
#'   unseen labels, selected dimension and metric neighborhood per fold.
#'   summary() omits individual predictions and fold assignments.
#' @examples
#' set.seed(42)
#' assessment <- cv_dann_subspace(iris[, 1:4], as.integer(iris$Species))
#' summary(assessment)
#' @export
cv_dann_subspace <- function(
  x,
  y,
  folds = 5,
  k = 5,
  metric_neighbors = NULL,
  epsilon = 1,
  extra_dimensions = 1,
  iterations = 1,
  projection_iterations = 1
) {
  x <- training_matrix(x)
  n <- nrow(x)
  assert_integerish(y, tol = 0, len = n, any.missing = FALSE)
  assert_number(epsilon, lower = 0, finite = TRUE)
  fold_id <- assessment_folds(y, folds)
  settings <- list(
    k = k,
    metric_neighbors = metric_neighbors,
    epsilon = epsilon,
    extra_dimensions = extra_dimensions,
    iterations = iterations,
    projection_iterations = projection_iterations
  )
  predictions <- numeric(n)
  ids <- sort(unique(fold_id))
  results <- vector("list", length(ids))
  for (i in seq_along(ids)) {
    test <- fold_id == ids[i]
    training <- list(x = x[!test, , drop = FALSE], y = y[!test])
    fit <- tryCatch(
      do.call(fit_dann_subspace, c(training, settings)),
      error = function(e) {
        stop(
          "While holding out fold ",
          ids[i],
          ". ",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )
    predictions[test] <- stats::predict(fit, x[test, , drop = FALSE])[, 1]
    results[[i]] <- data.frame(
      fold = ids[i],
      n = sum(test),
      mistakes = sum(predictions[test] != y[test]),
      unseen = sum(!y[test] %in% training$y),
      dimension = fit$dimension,
      metric_neighbors = fit$metric_neighbors
    )
  }
  structure(
    list(
      predictions = predictions,
      fold_id = fold_id,
      error_rate = mean(predictions != y),
      settings = settings,
      folds = do.call(rbind, results)
    ),
    class = "dann_subspace_cv"
  )
}

assessment_folds <- function(y, folds) {
  n <- length(y)
  if (length(folds) == 1L) {
    assert_integerish(folds, tol = 0, lower = 2, upper = n, any.missing = FALSE)
    # One continuous cycle keeps folds balanced even with singleton classes.
    ids <- integer(n)
    ids[order(y, runif(n))] <- rep_len(seq_len(folds), n)
    return(ids)
  }
  assert_integerish(folds, tol = 0, len = n, any.missing = FALSE)
  if (length(unique(folds)) < 2L) {
    stop("Supply at least two distinct folds")
  }
  folds
}

#' @export
summary.dann_subspace_cv <- function(object, ...) {
  structure(
    object[c("error_rate", "settings", "folds")],
    class = "summary.dann_subspace_cv"
  )
}

#' @export
print.dann_subspace_cv <- function(x, ...) {
  cat(sprintf(
    "DANN held-out error %.2f%% (%d of %d rows across %d folds)\n",
    100 * x$error_rate,
    sum(x$folds$mistakes),
    sum(x$folds$n),
    nrow(x$folds)
  ))
  if (sum(x$folds$unseen)) {
    cat(sum(x$folds$unseen), "held-out rows had labels unseen in training\n")
  }
  invisible(x)
}

#' @export
print.summary.dann_subspace_cv <- function(x, ...) {
  print.dann_subspace_cv(x)
  print(x$folds, row.names = FALSE)
  invisible(x)
}
