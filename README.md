# TFRegAct

TFRegAct is an R package for Bayesian inference of transcription-factor (TF)
regulation and expression-anchored TF activity from bulk or single-cell RNA-seq data.
Bulk observations are samples; single-cell analyses use a selected cell population.

The package provides four main steps:

1. Build a confidence-weighted human TF--gene regulatory network from multiple
   evidence sources.
2. Construct a shared `TFComputationInput` object from a Seurat object and the
   target TF (and, for edge-level inference, target gene).
3. Estimate the direction and strength of one TF-to-gene regulatory edge using
   adjustment-set selection and two-stage negative-binomial Stan models.
4. Infer relative cell-level TF activity through target-gene selection,
   screening, MCMC refinement, and latent-activity estimation.

The regulatory FullMap is stored in the TFRegAct user cache rather than the
installed package directory. Build it once with:

```r
library(TFRegAct)
build_tf_network()
```

By default this uses `tools::R_user_dir("TFRegAct", "cache")`; the network
location can be overridden with `options(TFRegAct.network_path = "<path>")`.

## Basic usage: TF-to-gene regulatory direction

Subset the Seurat object to the cell population of interest before creating the
input object. The example below estimates the direction and effect size of one
TF-to-gene edge. Supply `batch_column` only when batch information is present;
otherwise leave it as `NULL`. Condition is also optional for regulatory-edge
inference: set `condition_column = NULL` when it is unavailable or should not
be adjusted for. Internally, available condition and batch variables are
encoded in a nuisance design matrix. Declare `data_type` explicitly as
`"single_cell"` (the default) or `"bulk"`. For single-cell data with condition,
`sample_column = NULL` (the default) estimates a cell-level TF-by-condition
effect without a sample hierarchy. Supply `sample_column` to select the
sample-level hierarchy instead; this column identifies independent biological
samples, not condition labels or sequencing batches.

Regulatory Stage 2 is selected automatically:

| Data type | Condition | `sample_column` | Stage 2 |
|---|---|---|---|
| Single-cell | Present | `NULL` (default) | Cell-level focal-TF-by-condition interaction (`target_interaction`), without sample random effects |
| Single-cell | Present | Biological-sample column | Hierarchical sample intercepts and focal-TF slopes, including a condition slope difference (`hierarchical`) |
| Bulk | Present | Either | Original model selected by `stage2_model` |
| Either | Absent (`condition_column = NULL`) | Either | Original model without a condition interaction (`no_interaction`) |

`stage2_model` controls the bulk branch when condition is present.
Conditioned single-cell routing follows `sample_column`.
For models that estimate a condition slope difference, the default
`center_tf = NULL` subtracts each TF's mean across all retained observations
before Stage 1. Stage 2 reuses the same centered values for the selected TFs.
The original expression units, outcome counts, library offsets, condition main
effect and focal interaction are preserved. Selecting `center_tf = FALSE`
reproduces the previous preprocessing. Centering can change the set of selected
TFs and the posterior estimates under the model's intercept priors.
See [the regulatory models](docs/regulatory_hierarchical.md) for both single-cell
models, input checks and interpretation. Recreate previously serialized input
objects with the new constructor so that their type and biological-sample
column are explicit.

```r
library(TFRegAct)

edge_input <- create_TF_computation_input(
  seurat_obj = macrophages,
  target_tf = "ATF4",
  target_gene = "ATF3",
  data_type = "single_cell",
  sample_column = NULL, # default: cell-level condition slope difference
  condition_column = "sample",
  control_level = "Normal",
  disease_level = "AAA"
)

edge_fit <- TF_regulatory_direction_computation(
  input = edge_input,
  batch_column = "batch", # use NULL when no batch column exists
  output = TRUE
)

edge_fit$direction_summary
edge_fit$tf_centers # named means for all Stage 1 TFs
```

The default conditioned single-cell model uses cell-level expression predictors
and a focal-TF-by-condition interaction, without within-sample centering or sample
random effects. To estimate the condition difference across biological samples,
construct the input with a biological-sample column:

```r
sample_edge_input <- create_TF_computation_input(
  seurat_obj = macrophages,
  target_tf = "ATF4", target_gene = "ATF3",
  data_type = "single_cell", sample_column = "orig.ident",
  condition_column = "sample", control_level = "Normal", disease_level = "AAA"
)
sample_edge_fit <- TF_regulatory_direction_computation(
  input = sample_edge_input, batch_column = "batch"
)
sample_edge_fit$stage2_fit$sample_map
```

The sample-level model centers retained TF predictors within each biological
sample and estimates sample-specific intercepts and focal-TF slopes.
Stage 1 retains its confidence-weighted directional Laplace prior; Stage 2 uses
network-informed Normal coefficient priors. Stage 1 posterior summaries are used
for screening and initialization, not to construct the Stage 2 prior. The
sample-level model requires at least two biological samples with within-sample
focal-TF variation in each condition. Missing sample IDs or samples spanning
conditions are rejected when a sample column is supplied. Both models require
a full-rank condition/batch design.

Inspect the selected route and condition-specific estimates with:

```r
edge_fit$stage2_model
edge_fit$stage2_fit$fit$summary(c(
  "beta_target_control", "beta_target_disease", "beta_target_delta"
))
edge_fit$stage2_fit$fit$diagnostic_summary()
```

`beta_target_delta` is the disease-minus-control slope difference. The main
direction summary uses the midpoint coefficient across the two conditions;
it does not by itself establish a difference between conditions.

### Bulk input

Arrange raw counts, normalized TF predictors and sample metadata in a Seurat
container with one column per bulk sample. The response uses raw counts; the
normalized layer supplies TF predictors. Set `data_type = "bulk"` explicitly:

```r
bulk_input <- create_TF_computation_input(
  seurat_obj = bulk_samples,
  target_tf = "ATF4", target_gene = "ATF3",
  data_type = "bulk",
  condition_column = "condition",
  control_level = "control", disease_level = "disease"
)
bulk_fit <- TF_regulatory_direction_computation(
  input = bulk_input,
  stage2_model = "target_interaction", # or "no_interaction" (default)
  batch_column = NULL
)
```

### Input without condition

For either data type, `condition_column = NULL` selects the original Stage 2
without a condition interaction. Biological-sample IDs are not required for
this route. For example:

```r
unconditioned_input <- create_TF_computation_input(
  seurat_obj = macrophages,
  target_tf = "ATF4", target_gene = "ATF3",
  data_type = "single_cell", condition_column = NULL
)
unconditioned_fit <- TF_regulatory_direction_computation(
  input = unconditioned_input, batch_column = "batch"
)
```

When supplying an input object, its `data_type` and `sample_column` determine
routing. If repeated in the workflow call, their values must agree with the
object. Restart R after updating the package and recreate older input objects
with the new constructor. This routing change applies to regulatory-direction
inference; the activity/EM workflow retains its existing models.

### Validation

An earlier version with posterior-informed Normal Stage 2 priors was tested on
4,000 macrophages from 10 biological samples and two batches for EP300 to MTOR,
with batch adjustment.
Both stages used four MCMC chains, each with 400 warmup and 600 sampling
iterations. Neither stage had divergent transitions or maximum-tree-depth
hits; the largest R-hat among the checked parameters was 1.0059.
Stage 1 removed all five adjustment TFs in that run, so a separate synthetic
two-predictor fit checked the hierarchical model with retained covariates.
These are historical execution and sampler checks, not evidence of biological
accuracy or validation of the current network-informed Normal Stage 2 model. The
current model requires its own sampler diagnostics.

For the knowledge-prior implementation,
`dev/validate_stage2_knowledge_prior.R` runs a reproducible synthetic check with
96 observations from eight biological samples and two retained TF predictors.
It checks Stage 1 and the non-interaction, interaction and hierarchical Stage 2
routes. Historical runs with the preceding directional-Laplace Stage 2 model
used two chains with 300 warmup and 500 sampling iterations per model. Those
runs had no divergent transitions or maximum-tree-depth hits, and the largest
checked R-hat was 1.0134. These historical checks do not validate the current
Normal prior or establish biological accuracy; rerun the script to assess the
current implementation.

`tests/regulatory-routing.R` checks combinations of data type, condition
availability, sample-column selection and legacy Stage 2 choice, together with metadata
alignment, biological-replicate guards and construction of the network-informed
prior. It uses model substitutes for the dispatch checks and does not require
MCMC or private data.

`tests/stage2-knowledge-prior.R`, `tests/activity-knowledge-prior.R` and
`tests/stage3-knowledge-prior.R` check predictor alignment, network-derived
Stage 2 priors, posterior-calibrated Stage 3 priors, the Stage 2/3 handoff,
deprecated options, cache invalidation, and smooth Gaussian-prior EM
optimization, including beta = 0.

## Basic usage: cell-level TF activity

For activity inference, omit `target_gene`. The function identifies direct
targets, finds target-specific adjustment sets, performs screening and MCMC
refinement, then returns a Seurat object containing `<TF>_activity_A`.
By default, the minimum confidence is 3 for direct target edges and 5 for edges
in the activity adjustment network. Both workflows use an exact
minimum-vertex-cut solver on the moralized ancestor subgraph of the back-door
graph. The selected set has the
fewest nodes under the current DAG and the package's Pearl back-door constraint
(no adjustment for descendants of the target TF). This does not establish that
the supplied DAG is biologically correct. One representative minimum set is
returned; path confidence is reported but is not optimized among equal-size
solutions. All selected adjustment variables are retained in regression metrics,
including necessary variables without a directed path to the target gene;
their target-gene direction is unknown and confidence falls back to a directed
path towards the target TF. The scoring panel restricts the queried axes, not
the source TFs or intermediate nodes available to adjustment search. The complete
supplied prior is filtered once by `confounder_confidence_threshold`. Each query
adds only its own accepted focal edge, selected by the independent target threshold.

Acyclic ancestor graphs retain all induced edges. For cyclic graphs, the default
`adjustment_cycle_policy = "project"` identifies strongly connected components,
groups of nodes that can reach one another along directed paths. TFRegAct
keeps every edge between components. Within each component, it keeps only
edges that point forward in the node order for that TF–target pair.
For example, suppose the only cycle is `A → T → A`, with `T` the focal TF.
As a shared ancestor of `T` and its target, `A` precedes `T`. The projection
removes `T → A` and preserves an incoming `B → A` from outside the cycle.
The result records every removed edge. This heuristic may remove more edges
than needed to break all cycles. The minimum adjustment set is verified
only on the resulting working DAG.

Explicit `adjustment_cycle_policy = "error"` reports cyclic axes as unsupported.
Graph helpers use the corresponding `cycle_policy` argument with the same default.
Legacy restart/search-limit arguments do not affect the exact solver;
activity queries still parallelize across target genes using `cores`.
Search caches include the complete graph content, thresholds, focal edges and
search version. Old caches without this signature are not reused.

After graph search, both workflows intersect the selected confounders with
the predictor layer. They keep the original graph result and proceed with
the measured subset, even if only the focal TF remains. The reduced set
may leave back-door paths open. The focal TF and outcome are still required.
Existing checks for measured predictors with zero variance are unchanged.

- `TF_regulatory_direction_computation()` warns once per affected pair and
  lists omitted genes in `result$analysis_object$missing_confounders`.
- `TF_activity_computation()` omits absent confounders without warning.
  Inspect `result$screening_input[[gene]]$missing_confounders` or the
  `missing_confounders` column in the Stage 1 input summary. The
  `selected_adjustment_set_size` column describes the graph selection and
  `confounders` counts the variables entering Stage 1.

To reuse one complete search graph across several activity calculations:

```r
prior <- build_tf_network()
full_prior <- prior$files$dagitty_rdata
search <- prepare_TF_adjustment_search_context(
  edge_file = full_prior,
  confounder_confidence_threshold = 5
)
fit <- TF_activity_computation(
  seurat_obj = cells, target_tf = "FOXM1", condition_column = NULL,
  network_edge_file = full_prior,
  target_confidence_threshold = 3, confounder_confidence_threshold = 5,
  adjustment_search_context = search
)
```

`target_genes` can restrict which target axes are scored. A separate
`target_network_edge_file` can hold matched scoring regulons for a benchmark;
`network_edge_file` must still contain the complete adjustment prior. Preserve
the source confidence scale: ungraded unit-weight networks do not support a
meaningful threshold-4 versus threshold-5 comparison.

The activity prescreen and regulatory Stage 1 share the same directional
Laplace Stan model and the same fitting function. Condition and batch terms are
optional and are encoded in one nuisance design matrix. Activity uses mean-field
variational inference by default. Set `prescreen_inference = "mcmc"` for Stage 1
screening with the same number of chains as Stage 2 and 200 warmup and 200
sampling iterations per chain by default. Regulatory-edge Stage 1 uses MCMC by
default and also supports mean-field or full-rank variational inference.
The subsequent activity MCMC and
non-hierarchical regulatory Stage 2 call the same negative-binomial Stan model
and MCMC fitting function. Conditioned single-cell regulatory Stage 2 uses the
sample hierarchy when `sample_column` is supplied. In both workflows, Stage 2 assigns a
network-informed Normal prior to each retained regulatory coefficient:

```text
q = (min(10, max(confidence, 1)) - 1) / 9
prior_mean = direction * (0.2 + 0.4 * q)
prior_variance = 0.5 + 1.5 * q
beta ~ Normal(prior_mean, sqrt(prior_variance))
```

Direction is +1 for activation, -1 for repression, and 0 for unknown or mixed
direction. The scale argument passed to Stan is the standard deviation.
Variance increases from 0.5 at confidence 1 to 2 at confidence 10;
known-direction mean magnitudes increase from 0.2 to 0.6. The prior probability
of the annotated sign rises from approximately 61.1% to 66.4%, while both signs
retain support. These mappings remain anchored at confidence 1 when screening
thresholds change. Stage 1 posterior summaries support screening and initialize
the refit; network evidence directly determines Stage 2 prior parameters.
Stage 3 instead uses a Gaussian approximation to the full Stage 2 coefficient
posterior. For each target gene, it computes the sample mean vector and sample
covariance of `(beta, delta)` from all post-warmup Stage 2 draws, before
nuisance-draw subsampling. The joint Normal prior retains their posterior
covariance and both posterior means, including a nonzero delta mean when
supported by the Stage 2 fit. Without an interaction, it reduces to the
univariate Normal approximation for beta. The covariance is used directly,
without standard-deviation inflation or an added variance floor. Confidence
and direction already inform this distribution through Stage 2.

Its default Rcpp Gibbs sampler uses adaptive rejection sampling (ARS) for
coefficients and positive activity. Stage 3 revisits the same expression data
under this fitted coefficient prior, so its inference is a posterior-calibrated
conditional approximation rather than an update with independent data.
The former prior-transfer arguments
`direction_effect`, `beta_sd_floor`, and `stage1_sd_multiplier` are deprecated,
default to `NULL`, and non-`NULL` values are ignored with a warning.
Stage 2 fits from the preceding directional-Laplace or earlier Normal model
must be refitted under the current network-informed prior. Current Stage 2
fits can be reused when they retain the complete coefficient posterior
summaries needed for calibration. Stage 3 uses input interface
`tf_em_stage2_input_v6`, with
`beta_prior_source = "stage2_posterior_normal_approximation"`; older Stage 3
fits and checkpoints are invalidated. Set `condition_column = NULL` to
run the entire activity pipeline without condition effects or TF-by-condition
interactions; Stage 3 then reports overall cell activity and omits the
control-versus-disease contrast tables.

Stage 3 uses a soft spike-and-slab activity gate. When the normalized target-TF
expression is zero, the prior probability that the TF is active is controlled
by `active_prior_zero` (default `0.2`); when expression is detected, this prior
probability is fixed at `0.9`. Downstream target-gene evidence then updates the
cell-specific activity probability. Thus, zero expression strongly downweights
activity but does not force activity to zero. The inference workflow returns
unsmoothed activity; optional score smoothing is described below.

With `em_algorithm = "gibbs_ars"` (the default), Stage 3 jointly samples beta,
the activity gate, and positive activity. The auxiliary positive activity is
drawn from its RNA-anchored truncated Normal prior when the gate is inactive;
actual activity is zero in that state. Each sweep also proposes a reciprocal
scale move that increases coefficients while decreasing centered activity,
or the reverse. Its Metropolis-Hastings test includes the full posterior and
transformation Jacobian. The warmup and retained sweep counts are controlled
by `em_iter_warmup` and `em_iter_sampling`, both defaulting to 1000 per fit. These are
posterior sampling sweeps rather than optimizer iterations. Completion alone
does not establish convergence; sampler diagnostics include effective sample
sizes and the scale-move acceptance rate.

Stage 3 defaults to a single fit with the baseline log mean (`eta0`) and
dispersion (`phi`) fixed at their Stage 2 posterior means. A positive
`nuisance_draw_count` selects joint nuisance-parameter draws without
replacement from the retained Stage 2 posterior. Workers divide those fits,
and the cell-level score averages their conditional posterior activity means.

Set `em_algorithm = "quadrature_em"` to explicitly use the previous integration
and conditional-MAP EM algorithm. Its M-step optimizes signed coefficients
under a smooth joint Gaussian log prior, using the full inverse covariance in
its gradients and curvature. Convergence scales each coefficient change by
its marginal Stage 2 posterior SD. Local curvature summaries include
the Gaussian prior curvature and remain defined at beta = 0 when the fitted
curvature is nonsingular. They are not full joint posterior intervals.
The `max_iter` control applies to this
algorithm, and the two `em_iter_*` sampling counts apply to `gibbs_ars`.

Stage 2 distributes genes across `cores` worker processes. Each worker handles
one gene at a time and runs three chains concurrently by default. Thus
`cores = 4` permits up to 12 concurrent chains. The number of concurrent chains
per gene can be reduced with `mcmc_parallel_chains`; the total chain count is
`mcmc_chains`. All requested chains and draws must complete before a gene fit
is accepted. No target-gene count cap is applied by the main activity function.

If Stage 1 retains no target-gene models, the main function retries the target
screen once at an 80% posterior interval. The usual requested interval is 90%,
so this is a reduction of ten percentage points. Exact intervals are computed
from the full target-coefficient posterior draws. The confounder threshold
stays unchanged. Existing support prevents fallback; failed or malformed fits
are never rescued. A second empty result stops the pipeline with an audit
table. The fallback is disabled by default when the initial interval is 80%
or lower, and can be disabled explicitly with
`prescreen_fallback_target_interval = NULL`.

Stage 2 also retries the target screen once at 80% by default, using the
same MCMC draws. If the retry retains any target genes, Stage 3 uses them.
If it retains none, the pipeline stops before Stage 3. Set
`mcmc_fallback_target_interval = NULL` to disable this retry. Filtered RDS
objects, gene summary CSV files and the pipeline's `screening_audit` record requested and effective intervals,
whether fallback was attempted, and the initial/final target counts. New fit
summaries retain full target marginals even when only one nuisance draw is
kept. A legacy VI cache without those marginals requires `force_refit = TRUE`
if fallback is needed; complete legacy MCMC draws can be reused for rescreening.

```r
activity_input <- create_TF_computation_input(
  seurat_obj = macrophages,
  target_tf = "IRF7",
  condition_column = "sample",
  control_level = "Normal",
  disease_level = "AAA"
)

activity_fit <- TF_activity_computation(
  input = activity_input,
  batch_column = "batch", # use NULL when no batch column exists
  active_prior_zero = 0.2, # soft activity prior when TF expression is zero
  cores = 4,
  output = TRUE
)

activity_seurat <- activity_fit$seurat_object
head(activity_fit$pipeline_result$em_fit$activity_summary)
```

### Batch activity scoring

The exported `TF_activity_batch()` function runs the single-TF model for a TF
vector. Use a Seurat object containing raw
`RNA/counts`, normalized `RNA/data` and sample metadata. Feature row names must
use the same gene symbols as the requested TF vector; map Ensembl IDs before
inference, resolving duplicated/ambiguous symbols explicitly. Subset the object
to the intended cell population before calling the batch wrapper.

```r
library(TFRegAct)

scores <- TF_activity_batch(
  seurat_obj = endothelial_cells,
  tfs = c("KLF2", "ERG", "SMAD3"),
  output = NULL,
  condition_column = NULL,
  batch_column = NULL,       # or "batch" for a known technical-batch column
  target_confidence_threshold = 3,
  confounder_confidence_threshold = 5,
  cores = 4
)
scores[["KLF2"]]            # named numeric vector, cell/sample IDs as names
attr(scores, "status")      # all requested TFs, including missing/failed ones
attr(scores, "missing_tfs")
```

`output = NULL` returns scores without saving results. Set `output` to a
directory to write `TF_activity_scores.rds`, or give an explicit `.rds` path.
Only the compact score list and its status attributes are saved; full fits,
Seurat copies and per-TF sampling checkpoints are not persisted. The score file
is refreshed after every TF and replaced on a new invocation; the wrapper does
not automatically reuse old scores or resume interrupted single-TF sampling.

The TF vector is deduplicated and intersected with the specified counts and
predictor-layer feature names before any TF fit. Missing TFs are reported;
failed TFs do not stop the remaining batch. Only successful, finite scores enter
the named list, aligned by the cells actually returned by the main function.
All successful TFs must cover the same cell set. In contrast to the single-TF
example's condition defaults, the wrapper defaults to `condition_column=NULL`;
pass a column and its control/disease levels explicitly for condition adjustment.
`batch_column` also defaults to `NULL`. Supply an actual technical-batch column
to include the existing model's batch terms; this does not guarantee batch-free
activity scores. A biological-sample ID is not automatically a technical batch.
Other main-function parameters, including subsetting and a shared full-prior
`adjustment_search_context`, can be passed in `...`. The wrapper never truncates
the adjustment-search graph to the scoring panel.

For workflows that source a script, `inst/scripts/TF_activity_batch.R` remains
available; it loads the same exported function from the installed package.

Arguments omitted from the examples use the defaults below. In most analyses,
users only need to set the input data, TF/gene, condition and batch columns,
confidence thresholds, and output behaviour. Prior, sampling, and numerical
defaults should normally be changed only for a planned sensitivity analysis or
when diagnostics indicate a problem.

## Complete arguments: regulatory-direction inference

`TF_regulatory_direction_computation()` accepts the following arguments.

### Input, subsetting, and output

| Argument | Default | Description |
|---|---:|---|
| `target_tf` | `NULL` | Target TF symbol. It may instead be supplied through `input`. |
| `target_gene` | `NULL` | Target gene symbol. It may instead be supplied through `input`. |
| `input` | `NULL` | A `TFComputationInput` object. Do not also supply `seurat_obj` or `data_file`. |
| `data_type` | `"single_cell"` | `"single_cell"` or `"bulk"`; normally stored in the input object. |
| `sample_column` | `NULL` | Conditioned single-cell regulation: `NULL` selects cell-level inference; a biological-sample ID column selects the sample hierarchy. Normally stored in the input object. |
| `seurat_obj` | `NULL` | In-memory Seurat object when `input` is not used. |
| `data_file` | `NULL` | `.RData` file containing an object named `pbmc`; alternative to `seurat_obj`. |
| `output` | `FALSE` | `FALSE` returns results in memory, `TRUE` creates `<TF>_<gene>_output`, and a character value specifies a directory. |
| `cell_column` | `NULL` | Metadata column used for cell-population subsetting. |
| `cell_levels` | `NULL` | Values retained from `cell_column`; `NULL` keeps all cells. |
| `batch_subset` | `NULL` | Optional batch values to retain before fitting. |
| `batch_column` | `NULL` | Batch metadata column; `NULL` fits without batch terms. |
| `condition_column` | `"sample"` | Two-level condition column; set to `NULL` for condition-free inference. |
| `control_level` | `"Normal"` | Reference condition label. |
| `disease_level` | `"AAA"` | Comparison condition label. |
| `assay` | `"RNA"` | Seurat assay used for expression extraction. |
| `layer` | `"data"` | Seurat normalized-expression layer. |
| `Y_exp` | `NULL` | Optional pre-extracted target-gene response; normally inferred from the Seurat object. |
| `libsize` | `NULL` | Optional precomputed library-size vector; normally extracted from counts. |

### Network, priors, and adjustment-set search

| Argument | Default | Description |
|---|---:|---|
| `network_edge_file` | package cache | FullMap regulatory-network file; normally left unchanged. |
| `confounder_confidence_threshold` | `5` | Minimum network confidence for candidate confounder edges. |
| `adjustment_search_starts` | `1` | Compatibility argument; ignored. Exact minimum-cut search runs once per query, without random restarts. |
| `adjustment_search_cores` | `4` | Compatibility argument for single-query search; the minimum-cut solver uses one core. |
| `max_adjustment_sets` | `NULL` | Deprecated compatibility argument; ignored by minimum-cut search. |
| `dagitty_beta` | `2` | Weight of the path to the target gene relative to the path to the focal TF for adjustment TFs. The focal TF retains its direct edge confidence in both stages. |
| `gamma` | `1` | Stage 1 directional-Laplace beta-prior scale, corresponding to activity `beta_prior_scale`. Stage 2 uses the fixed network-informed Normal mapping above. |
| `eta` | `0.5` | Exponent controlling how confidence changes the Stage 1 beta-prior scale. |
| `r_dir` | `3` | Stage 1 shrinkage ratio on effects opposing the network direction. |
| `nuisance_prior_scale` | `1` | Normal-prior scale for available condition and batch columns in the nuisance design matrix. A scalar or one value per column is accepted. |
| `confidence_min` | `1` | Lower bound applied to network confidence. |
| `confidence_max` | `10` | Upper bound applied to network confidence. |

### Stage 1, filtering, and Stage 2

| Argument | Default | Description |
|---|---:|---|
| `stage1_inference` | `"mcmc"` | Stage 1 inference method: `"mcmc"` (default) or approximate `"variational"`. |
| `stage1_chains` | `3` | Stage 1 MCMC chains. |
| `stage1_iter_warmup` | `600` | Warmup iterations per Stage 1 chain. |
| `stage1_iter_sampling` | `1200` | Retained iterations per Stage 1 chain. |
| `stage1_adapt_delta` | `0.95` | Stage 1 HMC target acceptance probability. |
| `stage1_max_treedepth` | `12` | Stage 1 maximum HMC tree depth. |
| `stage1_variational_algorithm` | `"meanfield"` | Variational family used when `stage1_inference = "variational"`; use `"meanfield"` or `"fullrank"`. |
| `stage1_variational_iter` | `10000` | Maximum Stage 1 variational optimization iterations. |
| `stage1_variational_output_samples` | `2000` | Draws sampled from the fitted Stage 1 variational approximation. |
| `stage1_filter_interval` | `c(5, 95)` | Posterior percentile interval used to retain TF coefficients; the default is a central 90% interval. |
| `correlation_filter` | `TRUE` | Remove redundant, direction-consistent highly correlated TF predictors. |
| `correlation_threshold` | `0.7` | Absolute correlation threshold used by the redundancy filter. |
| `stage2_model` | `"no_interaction"` | Bulk with condition: `"no_interaction"` or `"target_interaction"`. Conditioned single-cell routing follows `sample_column`: `NULL` selects the cell-level interaction, otherwise the sample hierarchy. Absent condition forces the original no-interaction model. |
| `center_tf` | `NULL` | Automatically center TFs for `target_interaction` and `hierarchical` models. Use `TRUE` to center on any route or `FALSE` to skip pooled centering. The hierarchical model always computes within-sample slopes. |
| `sample_intercept_sd_scale` | `1` | Half-Normal scale for sample-intercept heterogeneity in hierarchical Stage 2. |
| `sample_slope_sd_scale` | `1` | Half-Normal scale for sample focal-TF slope heterogeneity in hierarchical Stage 2. |
| `direction_effect` | `NULL` | Deprecated compatibility argument; non-`NULL` values are ignored with a warning. |
| `beta_sd_floor` | `NULL` | Deprecated compatibility argument; non-`NULL` values are ignored with a warning. |
| `stage1_sd_multiplier` | `NULL` | Deprecated compatibility argument; non-`NULL` values are ignored with a warning. |
| `target_interaction_sd` | `0.5` | Stage 2 prior SD for the target-TF-by-condition interaction when the selected regulatory model includes it. |
| `stage2_chains` | `3` | Stage 2 MCMC chains. |
| `stage2_iter_warmup` | `500` | Warmup iterations per Stage 2 chain. |
| `stage2_iter_sampling` | `900` | Retained iterations per Stage 2 chain. |
| `stage2_adapt_delta` | `0.95` | Stage 2 HMC target acceptance probability. |
| `stage2_max_treedepth` | `12` | Stage 2 maximum HMC tree depth. |
| `compute_loo` | `FALSE` | Compute LOO from the generated pointwise log likelihood. |
| `seed` | `123` | Random seed. |
| `refresh` | `50` | CmdStan progress-printing interval. |
| `force_recompile` | `FALSE` | Recompile the Stan model even when a compiled executable is available. |

## Complete arguments: cell-level activity inference

`TF_activity_computation()` accepts the following arguments.

### Input, subsetting, and output

| Argument | Default | Description |
|---|---:|---|
| `target_tf` | `NULL` | Target TF symbol; it may instead be supplied through `input`. |
| `input` | `NULL` | A `TFComputationInput` without a target gene. Do not also supply `seurat_obj` or `data_file`. |
| `seurat_obj` | `NULL` | In-memory Seurat object when `input` is not used. |
| `data_file` | `NULL` | `.RData` file containing an object named `pbmc`; alternative to `seurat_obj`. |
| `output` | `FALSE` | `FALSE` returns results in memory, `TRUE` creates `<TF>_output`, and a character value specifies a directory. |
| `cell_column` | `NULL` | Metadata column used for cell-population subsetting. |
| `cell_levels` | `NULL` | Values retained from `cell_column`; `NULL` keeps all cells. |
| `batch_subset` | `NULL` | Optional batch values to retain before fitting. |
| `batch_column` | `NULL` | Batch metadata column; `NULL` fits without batch terms. |
| `condition_column` | `"sample"` | Two-level condition column; set to `NULL` for condition-free inference. |
| `control_level` | `"Normal"` | Reference condition label. |
| `disease_level` | `"AAA"` | Comparison condition label. |
| `assay` | `"RNA"` | Seurat assay used for expression extraction. |
| `layer` | `"data"` | Seurat normalized-expression layer. |
| `cell_limit` | `NULL` | Optional maximum cell count for pilot analyses; `NULL` uses every selected cell. |
| `cell_limit_seed` | `123` | Seed used only when cells are subsampled by `cell_limit`. |

### Network, priors, and Stage 1 prescreen

| Argument | Default | Description |
|---|---:|---|
| `cores` | `4` | Gene workers, each processing one gene at a time; Stage 2 runs up to `mcmc_parallel_chains` chains per worker. Also used for Stage 3 nuisance-component parallelism. |
| `seed` | `123` | Main pipeline random seed. |
| `network_edge_file` | package cache | FullMap regulatory-network file; normally left unchanged. |
| `target_confidence_threshold` | `3` | Minimum confidence for direct target-TF-to-gene edges entering activity inference. |
| `target_confidence_override` | `NULL` | Optional named values or data frame replacing selected target-edge confidence values. |
| `confounder_confidence_threshold` | `5` | Minimum network confidence for candidate confounder edges. |
| `adjustment_search_starts` | `1` | Compatibility argument; ignored. Exact minimum-cut search runs once per target gene. Activity `cores` still parallelizes different target genes. |
| `max_adjustment_sets` | `NULL` | Deprecated compatibility argument; ignored by minimum-cut search. |
| `dagitty_beta` | `2` | Weight of the path to the target gene relative to the path to the focal TF for adjustment TFs. The focal TF retains its direct edge confidence. |
| `beta_prior_scale` | `1` | Base directional-Laplace beta-prior scale in Stage 1. Stage 2 uses the fixed network-informed Normal mapping; Stage 3 uses the Stage 2 posterior Gaussian approximation. |
| `eta` | `0.5` | Exponent controlling how confidence changes the Stage 1 beta-prior scale. |
| `r_dir` | `3` | Stage 1 shrinkage ratio on effects opposing the network direction. |
| `batch_prior_scale` | `1` | Normal-prior scale for batch contrasts. |
| `target_interaction_sd` | `0.5` | Stage 1/2 prior SD for the target-TF-by-condition interaction. Stage 3 uses its joint Stage 2 posterior covariance with beta. |
| `predictor_sd_min` | `1e-8` | Predictors with an SD at or below this value are treated as non-informative. |
| `standardize_predictors` | `TRUE` | Standardize TF predictors before regression. |
| `prescreen_target_interval` | `0.90` | Stage 1 interval used to retain target-gene models supported in at least one condition. |
| `prescreen_fallback_target_interval` | `0.80` | One-time target-only fallback if Stage 1 is empty; disabled when the initial interval is 80% or lower. Set `NULL` to disable. |
| `prescreen_confounder_interval` | `0.90` | Stage 1 interval used to remove unsupported confounder TFs. |
| `prescreen_inference` | `"variational"` | Use mean-field ADVI or set `"mcmc"` for Stage 1 sampling. |
| `prescreen_mcmc_iter_warmup` | `200` | Warmup iterations per Stage 1 MCMC chain. |
| `prescreen_mcmc_iter_sampling` | `200` | Retained iterations per Stage 1 MCMC chain. |
| `prescreen_variational_iter` | `10000` | Maximum mean-field variational iterations per target gene. |
| `prescreen_output_samples` | `2000` | Variational posterior draws used for interval screening. |

### Stage 2 MCMC and Stage 3 activity

| Argument | Default | Description |
|---|---:|---|
| `direction_effect` | `NULL` | Deprecated compatibility argument; non-`NULL` values are ignored with a warning. |
| `beta_sd_floor` | `NULL` | Deprecated compatibility argument; non-`NULL` values are ignored with a warning. |
| `stage1_sd_multiplier` | `NULL` | Deprecated compatibility argument; non-`NULL` values are ignored with a warning. |
| `stage2_alpha_prior_sd` | `1` | Stage 2 intercept-prior SD. |
| `mcmc_target_interval` | `0.90` | Stage 2 interval used to retain target-gene models. |
| `mcmc_fallback_target_interval` | `0.80` | One-time target-only fallback if Stage 2 is empty; disabled when the initial interval is 80% or lower. Set `NULL` to disable. |
| `mcmc_confounder_interval` | `0.90` | Interval level recorded for confounder summaries. Stage 2 does not remove confounders. |
| `mcmc_chains` | `3` | Chains per gene in Stage 2 and in Stage 1 when using MCMC. |
| `mcmc_parallel_chains` | `mcmc_chains` | Concurrent chains per gene worker; three by default. |
| `mcmc_iter_warmup` | `500` | Warmup iterations per Stage 2 chain. |
| `mcmc_iter_sampling` | `500` | Retained iterations per Stage 2 chain. |
| `mcmc_adapt_delta` | `0.95` | Stage 2 HMC target acceptance probability. |
| `mcmc_max_treedepth` | `12` | Stage 2 maximum HMC tree depth. |
| `em_algorithm` | `"gibbs_ars"` | Joint coefficient/activity posterior sampling; `"quadrature_em"` selects legacy conditional-MAP EM. |
| `em_iter_warmup` | `1000` | Discarded Stage 3 sweeps per nuisance component under `gibbs_ars`. |
| `em_iter_sampling` | `1000` | Retained Stage 3 sweeps per nuisance component under `gibbs_ars`. |
| `nuisance_draw_count` | `0` | Use Stage 2 nuisance posterior means in one fit. A positive count selects joint Stage 2 draws without replacement, with one fit per draw. |
| `active_prior_zero` | `0.2` | Prior active probability for a cell whose normalized target-TF expression is zero. The corresponding prior zero-activity probability is `0.8`. |
| `em_control` | `list()` | Optional named list of advanced Stage 3 numerical controls described below. |
| `resume` | `TRUE` | Resume compatible pipeline checkpoints. |
| `force_refit` | `FALSE` | Refit completed stages rather than reusing compatible results. |
| `force_recompile` | `FALSE` | Recompile Stan models even when compatible executables exist. |

The active prior for cells with detected target-TF expression is fixed at
`0.9`; it is intentionally not a second user parameter. Consequently, only
one gate probability needs to be specified. The following advanced Stage 3
settings can be supplied through `em_control`. Integration, optimization and
EM convergence controls in the table apply only to `quadrature_em`.
The main arguments `em_algorithm`, `em_iter_warmup`, and `em_iter_sampling`
cannot be overridden through `em_control`.

| `em_control` entry | Default | Description |
|---|---:|---|
| `kappa` | `1` | Multiplier relating the positive-activity slab SD to the target-TF expression scale. |
| `expression_zero_tolerance` | `0` | Expression values at or below this threshold are treated as zero. |
| `scale_move_sd` | `0.1` | SD of the symmetric log-scale proposal for the reciprocal coefficient/activity move under `gibbs_ars`. |
| `quadrature_nodes` | `21` | Gauss-Legendre nodes used for each cell-specific positive-activity integral. |
| `max_iter` | `30` | Maximum EM iterations. |
| `min_iter` | `2` | Minimum EM iterations before convergence is allowed. |
| `beta_tolerance` | `1e-3` | Convergence tolerance for target beta updates. |
| `activity_tolerance` | `1e-3` | Convergence tolerance for cell-activity updates. |
| `objective_tolerance` | `1e-8` | Convergence tolerance for objective changes. |
| `monotonicity_tolerance` | `1e-4` | Permitted numerical deviation from monotone EM improvement. |
| `tail_log_drop` | `30` | Required log-density drop when truncating the positive-activity integration tail. |
| `max_upper_expansions` | `12` | Maximum expansions used to locate the integration upper bound. |
| `mstep_maxit` | `100` | Maximum optimizer iterations for each sign-constrained M-step optimization. |
| `mstep_reltol` | `1e-8` | Relative optimizer tolerance for sign-constrained M-step optimization. |
| `checkpoint_every` | `NULL` | Optional checkpoint frequency across nuisance draws. |
| `save_traces` | `TRUE` in the pipeline | Retain sampling or EM iteration traces for diagnostics. |

For example, the biologically important activity-gate and slab-width settings
can be changed without specifying all other defaults:

```r
activity_fit <- TF_activity_computation(
  input = activity_input,
  active_prior_zero = 0.2,
  em_control = list(kappa = 1),
  output = TRUE
)
```

## Optional smoothing and visualization

After activity inference, `smooth_TF_activity()` uses the 7 nearest neighbours
by default, excluding the cell itself. The example below sets `k = 15`
explicitly to reproduce the archived scores and figures.
The figures below were generated with the earlier posterior-informed Normal
Stage 2 model and are retained as plotting examples. Regenerate activity under
the current network-informed Normal model before using them as current results.

<!-- smoothing-example:start -->
```r
library(TFRegAct)
library(Seurat)
library(ggplot2)

obj <- activity_fit$seurat_object
coordinate <- Embeddings(obj, "integrated.cca")
obj$EP300_activity_smooth <- smooth_TF_activity(
  score = setNames(obj$EP300_activity_A, colnames(obj)),
  coordinate = coordinate, umi = obj$nCount_RNA, batch = obj$batch, k = 15
)
```

Without batch labels, use `Embeddings(obj, "umap")` and `batch = NULL`.
Coordinates must have cell row names and matching reduction dimension names.

### UMAP feature plot

```r
md <- obj[[]]
umap <- Embeddings(obj, "umap")[rownames(md), 1:2, drop = FALSE]
panel_order <- c("Before smoothing", "After smoothing")
feature_data <- data.frame(
  UMAP_1 = rep(umap[, 1], 2), UMAP_2 = rep(umap[, 2], 2),
  Activity = c(md$EP300_activity_A, md$EP300_activity_smooth),
  smoothing = factor(rep(panel_order, each = nrow(md)), levels = panel_order)
)
feature_data <- feature_data[order(feature_data$Activity), ]
p_feature <- ggplot(feature_data, aes(UMAP_1, UMAP_2, colour = Activity)) +
  geom_point(size = 0.4) +
  facet_wrap(~ smoothing, nrow = 1) +
  coord_equal() +
  scale_colour_gradient(low = "lightgrey", high = "firebrick",
                        limits = c(0, max(feature_data$Activity))) +
  labs(x = "UMAP 1", y = "UMAP 2", colour = "EP300\nactivity") +
  theme_classic() +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
p_feature
```

![EP300 activity on the same UMAP before and after smoothing, with a shared colour scale](docs/figures/smoothing-featureplot.png)

### Boxplots before and after smoothing

```r
md <- obj[[]]
panel_order <- c("Before smoothing", "After smoothing")
box_data <- data.frame(
  sample = factor(rep(md$sample, 2), levels = c("Normal", "AAA")),
  Activity = c(md$EP300_activity_A, md$EP300_activity_smooth),
  smoothing = factor(rep(panel_order, each = nrow(md)), levels = panel_order)
)
tests <- lapply(split(box_data, box_data$smoothing),
                function(d) t.test(Activity ~ sample, data = d))
test_labels <- data.frame(
  smoothing = factor(names(tests), levels = panel_order),
  label = sprintf("p = %.2g", vapply(tests, function(test) test$p.value, numeric(1)))
)
p_box <- ggplot(box_data, aes(sample, Activity, fill = sample)) +
  geom_boxplot(width = 0.6, linewidth = 0.25, outlier.size = 0.3, outlier.alpha = 0.55) +
  facet_wrap(~ smoothing, nrow = 1) +
  geom_text(data = test_labels, aes(x = 1.5, y = Inf, label = label),
            inherit.aes = FALSE, vjust = 1.35) +
  scale_fill_manual(values = c(Normal = "#4D8299", AAA = "#C47F62")) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.12))) +
  labs(x = NULL, y = "EP300 activity") + theme_classic() +
  theme(legend.position = "none", strip.background = element_blank(),
        strip.text = element_text(face = "bold"))
p_box
```
<!-- smoothing-example:end -->

The left boxplot uses the original EP300 activity scores. The right boxplot uses the KNN-smoothed scores for the same cells. Both panels share the same y-axis.

![EP300 boxplots with original scores on the left and KNN-smoothed scores on the right](docs/figures/ep300-boxplot-before-after.png)

Example: **14,627 macrophages** (6,085 Normal; 8,542 AAA), 22 retained target genes,
`nuisance_draw_count = 0`. Cell-level Welch p-values are exploratory because cells
within a sample and smoothed scores are correlated. [Sample-level results](docs/figures/smoothing-ttests.csv).

[Figure scripts](dev/generate_smoothing_example.R) · [Cached boxplot script](dev/generate_ep300_cell_comparison.R) · [Source data](docs/figures/smoothing-source-data.csv)
