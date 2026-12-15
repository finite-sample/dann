#' Classify each training row with its own row excluded
#'
#' @param x Numeric training matrix or data frame.
#' @param y Integer class labels, one per row.
#' @param k Number of neighbors, at most the number of rows minus one.
#' @return Predicted labels with an error attribute counting mistakes.
#' @export
#' @examples
#' knncv(matrix(c(1, 2, 8, 9)), c(1, 1, 2, 2), k = 1)
knncv <- function(x, y, k = 5) {
  x <- training_matrix(x)
  assertIntegerish(y, len = nrow(x), any.missing = FALSE)
  assertCount(k, positive = TRUE)

  np <- dim(x)
  p <- np[2]
  n <- np[1]

  if (k >= n) {
    stop("k cannot exceed number of available neighbors")
  }

  storage.mode(x) <- "double"
  # Labels index Fortran arrays directly (means(class,p), sumw(class)), so
  # they must be 1..nclass with no gaps; gapped labels ran out of bounds.
  class_labels <- sort(unique(y))
  y <- as.integer(factor(y, levels = class_labels))
  storage.mode(y) <- "integer"

  result <- .Fortran(
    "knncv",
    as.integer(np[1]),
    as.integer(np[2]),
    x,
    y,
    predict = integer(n),
    error = integer(1),
    as.integer(k),
    as.single(runif(n)),
    double(n),
    PACKAGE = "dann"
  )

  # Back to the caller's own labels: knncv.f predicts in the coded space.
  code <- result$predict
  code[code < 1L | code > length(class_labels)] <- NA_integer_
  res <- class_labels[code]
  attr(res, "error") <- result$error

  res
}
