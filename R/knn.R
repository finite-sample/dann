#' Classify new rows by nearest-neighbor vote
#'
#' @param train Numeric training matrix or data frame.
#' @param test Numeric test data in training column order.
#' @param cl Training labels, one per row.
#' @param k Number of neighbors voting on each prediction.
#' @return A vector of predicted class labels. Class vote ties are broken
#'   at random. Equal distances at the neighborhood boundary favor earlier rows.
#' @export
#' @examples
#' knn(matrix(1:4), matrix(1.2), c("a", "a", "b", "b"))
knn <- function(train, test, cl, k = 1) {
  train <- as.matrix(train)

  assertMatrix(
    train,
    mode = "numeric",
    any.missing = FALSE,
    min.rows = 1,
    min.cols = 1
  )
  test <- query_matrix(test, ncol(train), colnames(train))
  if (is.factor(cl) || is.character(cl)) {
    assertVector(cl, len = nrow(train), any.missing = FALSE)
  } else {
    assertIntegerish(cl, len = nrow(train), any.missing = FALSE)
  }
  assertCount(k, positive = TRUE)

  ntr <- as.integer(dim(train)[1])
  nte <- as.integer(dim(test)[1])
  p <- as.integer(dim(train)[2])

  if (k > ntr) {
    stop("k cannot exceed number of training observations")
  }

  k <- as.integer(k)

  # The native vote counts use consecutive class indices.
  class_labels <- sort(unique(cl))
  class_codes <- as.integer(factor(cl, levels = class_labels))

  storage.mode(train) <- "double"
  storage.mode(test) <- "double"

  res <- integer(nte)
  u <- as.single(runif(nte))
  d <- double(nte)

  out <- .Fortran(
    "knn",
    k,
    ntr,
    nte,
    p,
    train,
    class_codes,
    test,
    res = res,
    u,
    d,
    PACKAGE = "dann"
  )
  code <- out$res
  code[code < 1L | code > length(class_labels)] <- NA_integer_
  res <- class_labels[code]

  res
}
