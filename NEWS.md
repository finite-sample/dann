# dann (development version)

* Neighbor counts, dimensions, folds and iteration counts must be exact integers.

## Breaking API changes

Fit with `dann(x, y)` or `knn(x, y)`, then call `predict(fit, newdata)`.
Both classifiers default to five votes. Use `loo_predict(fit)` to exclude
each training row in turn. Omitting new data no longer predicts at the origin.

| Previous name | Current name |
|---|---|
| `knncv()` | `loo_predict(knn(x, y))` |
| `stand()` | `standardize_predictors()` |
| `nndist()` | `dann_distances()` |
| `nndist2()` | `shrinking_dann_distances()` |
| `nnsubspace()` | `average_dann_scatter()` |
| `nnsubmeans()` | `dann_direction_endpoints()` |
| `dannsub()` | `score_dann_subspace()` |
| `dannsubauto()` | `fit_dann_subspace()` followed by `predict()` |
| `testx`, `xnew`, `x0`, `xx` | `newdata` |
| `ynew` | `new_labels` |
| `kmetric`, `km`, metric-estimation `k` | `metric_neighbors` |
| `ktarget` | `stop_neighbors` |
| `fullw`, `scalar` | `covariance` with values `"diagonal"`, `"full"`, or `"scalar"` where supported |
| `iter`, `iter.sub` | `iterations`, `projection_iterations` |
| `plus`, `dims`, `scalex` | `extra_dimensions`, `dimensions`, `standardize` |
| `covmin` | `variance_floor` |
| logical `cv`, numeric `cv` | `loo_predict()` for classifiers, `leave_one_out` for scatter and directions, `exclude_row` for distances |

Subspace scoring always uses the scalar projection. Its two fixed
covariance flags have been removed. Refit saved subspace models before
predicting because the stored settings use the new names.

## Numerical changes

* Use equal weights when every selected neighbor is at the cutoff. This
  prevents undefined distances from changing the predicted class.
* `dann()` rejects `covmin = 0` to prevent division by zero when a
  predictor has no local variation.

* Diagonal and scalar classifiers use one variance per predictor. The
  classifier now reserves square work arrays only for full covariance.
* `nnsubspace()` and `dannsub()` share one native loop that accumulates
  between-class scatter across neighborhoods.

# dann 2.0.0

* Estimate held-out prediction error with `cv_dann_subspace()`. Each training
  split repeats scaling, projection and dimension selection. The tables in
  `summary(fit)` remain training diagnostics.
* Each epsilon column now agrees with fitting that classifier separately,
  including after multiple metric updates. A large first epsilon can no
  longer cancel a smaller value in later columns.
* Neighbor voting retains double precision and breaks ties uniformly among
  leading classes. Exact distance ties can still depend on training order.
  `knncv()` now requires k smaller than the training size.
* Named predictors must match training order in `stand()`, `knn()` and DANN.
  Standardization rejects constant predictors. See the README for migration.


* Fit a subspace with `fit_dann_subspace()`, inspect each selection pass
  with `summary()`, and reuse the projection with `predict()`.
* Held-out scores now use the original class labels. Leave-one-out DANN
  excludes the query from every metric iteration and limits the metric
  neighborhood to the available rows.
* Requesting both full and scalar covariance now raises an error.
* Distance routines require integer class labels. Supply either an external
  query or a positive training row index to `nndist()` and `nndist2()`.
  Invalid indices and neighborhood sizes now raise errors.
* Full covariance scores now use the correct observation order and support
  more classes than predictors. The shrinking neighborhood always runs at
  least one pass with valid settings.
* In `nnsubspace()` and `nnsubmeans()`, `cv` is now logical. Use `TRUE` to
  exclude each query from its own neighborhood. These functions now honor
  `fullw = TRUE`. The endpoint matrix has two columns per predictor.
