# TFRegAct 0.0.0.9017

- The default `"project"` policy now preserves every edge between strongly
  connected components. Within each component, TFRegAct applies the same
  node ordering as before and keeps only forward edges. This can change
  adjustment sets for cyclic graphs. Acyclic graphs and the `"error"` policy
  are unchanged.

# TFRegAct 0.0.0.9016

- Both workflows now select the adjustment set on the full prior and then
  omit confounders absent from the expression layer. Regulatory inference
  warns once per affected pair and names the missing genes. Activity inference
  records the omissions silently. The focal TF remains required.
- The graph result keeps its original adjustment set. The fitted subset may
  leave back-door paths open. Inspect `missing_confounders` in the regulatory
  analysis object or the per-target activity screening input.

# TFRegAct 0.0.0.9015

- `TF_regulatory_direction_computation()` now centers each predictor TF across
  all retained observations by default when estimating a condition slope
  difference. Both stages use the same pooled means. The condition main effect,
  focal interaction and hierarchical within-sample centering are preserved.
- Inspect `tf_centers` in the result. Set `center_tf = FALSE` to reproduce the
  previous input scale. The change can affect TF selection and posterior slopes
  because the fitted intercepts have priors. No-interaction models and activity
  inference keep their previous defaults.

# TFRegAct 0.0.0.9014

- `TF_activity_computation()` and `TF_activity_batch()` now require a minimum
  direct TF–target confidence score of 3 by default. Set
  `target_confidence_threshold = 1` to restore the previous behavior.
  The default adjustment-network threshold remains 5.

# TFRegAct 0.0.0.9013

- Regulatory inference now uses the direct focal edge's confidence in both
  stages. Previously, the zero-length path from the focal TF to itself
  diluted this score. Refit regulatory models to use the corrected prior.
- Adjustment TF weighting and activity scores are unchanged. Cached
  adjustment metrics are refreshed on the next query.

# TFRegAct 0.0.0.9012

- `smooth_TF_activity()` now uses 7 neighbours by default. Set `k = 15` to
  reproduce the previous default.

# TFRegAct 0.0.0.9011

- Conditioned single-cell regulatory inference now defaults to a cell-level
  focal-TF interaction when `sample_column = NULL`. Supplying a biological-sample
  column selects the existing hierarchical intercept-and-slope model.
- Record `condition_comparison_level` in returned and saved regulatory results.
  Both interaction routes estimate disease-minus-control `beta_target_delta`.
- Keep no-condition inference without interaction and retain the existing bulk
  `stage2_model` choice. Confidence priors and filtering defaults are unchanged.

# TFRegAct 0.0.0.9010

- Export `TF_activity_batch()` for sequential scoring of a TF vector in one
  Seurat dataset. TFs are intersected with both counts and predictor features;
  missing, constant and failed TFs are recorded without stopping the batch.
- Return a compact named score list, aligned by cell identifiers, with status
  attributes. `output = NULL` saves no results; a directory or RDS path saves
  only this list and refreshes it after each TF.
- Expose optional condition and technical-batch columns and forward other
  single-TF settings unchanged. Retain a sourceable script under `inst/scripts`.
  The inference models and their defaults are unchanged.

# TFRegAct 0.0.0.9009

- Stabilize Stage 3 negative-binomial log densities and scores for large bulk
  read counts. Equivalent formulas avoid cancellation that could incorrectly
  trigger the ARS upper-envelope check; the check and posterior model are retained.
- Preserve the previous log-joint trace constant and invalidate older Stage 3
  sampling caches. Stage 1/2 fits and coefficient-prior definitions are unchanged.

# TFRegAct 0.0.0.9008

- Default activity target-edge confidence is now 1. Default confounder confidence
  is 5 across activity, regulatory-direction and adjustment-search entry points.
- Adjustment searches traverse the complete supplied prior independently of the
  scoring panel, retaining only the queried focal edge below the background cutoff.
- Cyclic ancestor graphs default to `project`, with removed edges and projection
  scope retained for inspection. Acyclic ancestor graphs retain all induced edges;
  explicit `error` remains available for cyclic graphs.
- Search caches include graph content and both filtering settings. Required
  adjustment predictors cannot be silently removed when expression is unavailable.
- Network construction caches the complete graded prior and supports native
  Windows extraction and annotation loading.
- Stage 3 retains its 1,000 warmup and 1,000 retained-sweep defaults and the
  Normal approximation to the Stage 2 coefficient posterior without inflation.
