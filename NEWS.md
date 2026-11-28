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
