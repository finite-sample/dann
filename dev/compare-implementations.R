# Run in separate sessions with each package first on its library path.
# Rscript dev/compare-implementations.R /path/to/library weighted
# Rscript dev/compare-implementations.R /path/to/cran/library uniform
args <- commandArgs(TRUE)
.libPaths(c(args[1], .libPaths()))
library(dann)
source("tests/testthat/helper-reference.R")
weighted <- match.arg(args[2], c("weighted", "uniform")) == "weighted"
stopifnot(weighted == ("fit_dann_subspace" %in% getNamespaceExports("dann")))
results <- lapply(1:25, function(seed) {
  set.seed(seed)
  x <- matrix(rnorm(320), 80, dimnames = list(NULL, letters[1:4]))
  y <- sample(rep(1:2, 40))
  queries <- matrix(rnorm(80), 20, dimnames = list(NULL, colnames(x)))
  do.call(
    rbind,
    lapply(c(0.1, 1, 10), function(epsilon) {
      predicted <- if (weighted) {
        as.vector(dann(
          x,
          queries,
          y,
          kmetric = 40,
          fullw = TRUE,
          epsilon = epsilon
        ))
      } else {
        model <- dann(x, factor(y), neighborhood_size = 40, epsilon = epsilon)
        as.integer(predict(model, queries)$.pred_class)
      }
      reference <- function(use_weights) {
        apply(queries, 1, function(query) {
          reference_vote(x, y, query, 40, epsilon, 5, use_weights)
        })
      }
      data.frame(
        seed,
        epsilon,
        predicted,
        matched = reference(weighted),
        alternate = reference(!weighted)
      )
    })
  )
})
results <- do.call(rbind, results)
print(packageVersion("dann"))
print(with(
  results,
  c(
    total = nrow(results),
    mismatches = sum(predicted != matched),
    other_weighting = sum(predicted != alternate)
  )
))
stopifnot(all(results$predicted == results$matched))
