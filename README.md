# dann: nearest neighbors with a locally adapted distance metric

[![R-CMD-check](https://github.com/finite-sample/dann/actions/workflows/R-CMD-check.yml/badge.svg)](https://github.com/finite-sample/dann/actions/workflows/R-CMD-check.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

This R package extends Trevor Hastie’s original Fortran implementation of
discriminant adaptive nearest neighbors (DANN). For each query, DANN uses the
nearby training labels to learn which directions help distinguish classes.
It then selects neighbors under that local distance and lets them vote.

## Installation

Install the GitHub release with an R-compatible Fortran compiler available.

```r
# install.packages("remotes")
remotes::install_github("finite-sample/dann", ref = remotes::github_release())
```

The [CRAN package named dann](https://cran.r-project.org/package=dann)
is a separate implementation. Use separate R libraries to compare the two.
This package downweights observations farther from the query within the
metric neighborhood. The CRAN implementation uses uniform weights.

## Quick Example

```r
library(dann)

# Load included glass dataset
data(dannt)

# Standardize training and test data
std <- stand(glass.train$x, glass.test$x)

# Standard k-NN
knn_pred <- knn(std$x, std$xx, glass.train$y, k = 5)
knn_acc <- mean(knn_pred == glass.test$y)

# DANN
dann_pred <- dann(std$x, std$xx, glass.train$y, k = 5, kmetric = 50)
dann_acc <- mean(dann_pred == glass.test$y)

cat("5-NN accuracy:", round(knn_acc, 3), "\n")
cat("DANN accuracy:", round(dann_acc, 3), "\n")
```

## Inspect the selected subspace

The R interface records the tuning decisions made around Trevor Hastie’s
original Fortran routines. Fit once and use the same projection for new rows.

```r
set.seed(1)
x <- as.matrix(iris[, 1:4])
train <- setdiff(seq_len(nrow(x)), c(1, 51, 101))
fit <- fit_dann_subspace(x[train, ], as.integer(iris$Species[train]), kmetric = 30)
summary(fit)
predict(fit, x[-train, ])
```

Each row of a tuning table counts mistakes for one candidate dimension.
The projection uses all training rows, so use separate test rows to measure
prediction error. For a fixed set of dimensions, pass both `xnew` and `ynew`
to `dannsub()`. Keep the same integer labels in both sets, including 0 and 1.

`iter.sub` controls projection estimation. `iter` controls the local metric
during DANN classification, both when selecting a dimension and when predicting.
Both default to one iteration.

## Estimate prediction error

```r
set.seed(42)
assessment <- cv_dann_subspace(iris[, 1:4], as.integer(iris$Species))
summary(assessment)
assessment$error_rate
```

Each row is predicted once by a model that never saw that row during fitting
or dimension selection. The error rate counts mistakes across all rows.
Five folds cost five fits. Supply a vector of fold IDs to keep related
observations together. Choose one epsilon in advance. If you tune settings
using these results, reserve separate data for final evaluation.

## Migrating to 2.0

* Use integer class labels for DANN and the local distance functions.
  Encode labels once before splitting the data.
* For `nnsubspace()` and `nnsubmeans()`, use `cv = TRUE` to hold out each
  row in turn. For `nndist()` and `nndist2()`, use `cv = 3` to hold out
  row three, or pass an external `x0` with the default `cv = 0`.
* Choose `fullw = TRUE` for a full covariance matrix or `scalar = TRUE` for
  one common variance. Setting both raises an error.
* Use `set.seed()` to reproduce class vote ties. Equal distances at a
  neighborhood boundary can make predictions depend on row order.

## Key parameters for `dann()`

| Parameter | Description | Default |
|-----------|-------------|---------|
| `k` | Number of neighbors for final classification | 5 |
| `kmetric` | Number of neighbors for computing the local metric | Larger of 50 and rounded 20% of training rows, capped at the available rows (n - 1 for leave-one-out DANN and automatic selection) |
| `epsilon` | Softening parameter (larger = more regularization) | 1 |
| `fullw` | Use full (non-diagonal) covariance matrix | FALSE |
| `scalar` | Use scalar (isotropic) covariance | FALSE |

## Authors

- **Trevor Hastie** - Original algorithm and Fortran implementation
- **Gaurav Sood** - R interface, packaging, and maintenance

## License

MIT

## References

Hastie, T., & Tibshirani, R. (1996). Discriminant Adaptive Nearest Neighbor Classification. *IEEE Transactions on Pattern Analysis and Machine Intelligence*, 18(6), 607-616. [PDF](https://web.stanford.edu/~hastie/Papers/dann_IEEE.pdf)
