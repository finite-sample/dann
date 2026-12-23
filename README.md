# dann: nearest neighbors with a locally adapted distance metric

[![R-CMD-check](https://github.com/finite-sample/dann/actions/workflows/R-CMD-check.yml/badge.svg)](https://github.com/finite-sample/dann/actions/workflows/R-CMD-check.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

This R package extends Trevor Hastie’s original Fortran implementation of
discriminant adaptive nearest neighbors (DANN). For each query, DANN uses the
nearby training labels to learn which directions help distinguish classes.
It then selects neighbors under that local distance and lets them vote.

## Installation

The examples below use the development API. Install the branch with an
R-compatible Fortran compiler available.

```r
remotes::install_github("finite-sample/dann", ref = "refactor/consistent-r-api")
```

The [CRAN package named dann](https://cran.r-project.org/package=dann)
is a separate implementation. Use separate R libraries to compare the two.
This package downweights observations farther from the query within the
metric neighborhood. The CRAN implementation uses uniform weights.

## Predict new observations

A fit stores the training rows, their labels and the settings. Each new
point is the center of its own neighborhood. DANN first finds nearby rows
using Euclidean distance. It gives closer rows more weight when learning
which directions separate the classes. It then ranks **all** training
rows by the adjusted distance to the same point. Even a row outside the
initial neighborhood can vote.

```r
library(dann)
set.seed(42)
x <- as.matrix(iris[, 1:4])
y <- as.integer(iris$Species)
test <- c(1, 51, 101)
scaled <- standardize_predictors(x[-test, ], x[test, ])
fit <- dann(scaled$x, y[-test], k = 5, metric_neighbors = 30)
predict(fit, scaled$newdata)
```

Here 30 observations help estimate the local distance and five neighbors
vote. The result has one row per query and one column per epsilon.
Standardization uses only training statistics. It matters because the
first neighborhood uses Euclidean distance in the supplied units.

| Goal | Function |
|---|---|
| Fit a classifier | `dann(x, y)` or `knn(x, y)` |
| Predict new rows | `predict(fit, newdata)` |
| Predict each training row with that row excluded | `loo_predict(fit)` |
| Inspect distances for one query | `dann_distances(x, y, newdata)` |
| Reduce the neighborhood over successive updates | `shrinking_dann_distances(x, y, newdata, iterations = 3)` |
| Inspect local directions | `average_dann_scatter()` and `dann_direction_endpoints()` |
| Compare candidate dimensions | `score_dann_subspace()` |
| Keep the projection for later predictions | `fit_dann_subspace()` and `predict()` |
| Estimate error after dimension selection | `cv_dann_subspace()` |

## Inspect the selected subspace

The R interface records the tuning decisions made around Trevor Hastie’s
original Fortran routines. Fit once and use the same projection for new rows.

```r
set.seed(1)
x <- as.matrix(iris[, 1:4])
train <- setdiff(seq_len(nrow(x)), c(1, 51, 101))
fit <- fit_dann_subspace(x[train, ], as.integer(iris$Species[train]), metric_neighbors = 30)
summary(fit)
predict(fit, x[-train, ])
```

Each row of a tuning table counts mistakes for one candidate dimension.
The projection uses all training rows, so use separate test rows to measure
prediction error. For a fixed set of dimensions, pass both `newdata` and `new_labels`
to `score_dann_subspace()`. Keep the same integer labels in both sets, including 0 and 1.

`projection_iterations` controls projection estimation. `iterations` controls the local metric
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

## Choose the neighborhood and covariance

| Argument to `dann()` | Default | Meaning |
|---|---|---|
| `k` | 5 | Number of votes |
| `metric_neighbors` | Automatic | Larger of 50 and rounded 20% of training rows, capped at the available rows |
| `epsilon` | 1 | Weight on within-class distance. Larger values reduce the influence of class separation. |
| `covariance` | `"diagonal"` | One variance per predictor. Use `"scalar"` for a shared variance or `"full"` to include correlations. |
| `iterations` | 1 | Number of times to learn the metric at each query |
| `variance_floor` | 0.0001 | Smallest allowed variance or eigenvalue. Must be positive. |

Use `dann_distances(x, y, exclude_row = 3)` to inspect one held-out row.
Class vote ties use
the random number generator. At equal distances the order of training rows
can affect which observations vote.

## Updating calls from 2.0

Pass training labels second and supply new rows to `predict()`. Use
`metric_neighbors` wherever the old API used `kmetric`, `km`, or a
distance routine's `k`. See `NEWS.md` for the full mapping.

## Authors

- **Trevor Hastie** - Original algorithm and Fortran implementation
- **Gaurav Sood** - R interface, packaging, and maintenance

## License

MIT

## References

Hastie, T., & Tibshirani, R. (1996). Discriminant Adaptive Nearest Neighbor Classification. *IEEE Transactions on Pattern Analysis and Machine Intelligence*, 18(6), 607-616. [PDF](https://web.stanford.edu/~hastie/Papers/dann_IEEE.pdf)
