# dann 1.0.3.9000 (development version)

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
