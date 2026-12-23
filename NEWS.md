# dann (development version)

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
