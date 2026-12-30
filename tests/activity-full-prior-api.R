# Exercise the real graph and expression-input path without Bayesian fitting.
library(TFRegAct)
ns <- asNamespace("TFRegAct")
expect_error <- function(expr, pattern) {
  error <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error)))
}
folder <- tempfile("activity-full-prior-api-")
dir.create(folder)
edge <- function(from, to, confidence) data.frame(tf = from, target = to,
  effect = "activation", confidence_score = confidence,
  supporting_databases = "external_prior", stringsAsFactors = FALSE)
write_prior <- function(edges, name) {
  dagitty_network_bundle <- list(edges = edges)
  path <- file.path(folder, name)
  save(dagitty_network_bundle, file = path)
  path
}
full_file <- write_prior(edge(c("Z", "Z", "Z", "W"),
                             c("X", "Y1", "Y2", "Q"), 5), "full.RData")
target_file <- write_prior(edge(c("X", "X"), c("Y1", "Y2"), c(1, 5)), "targets.RData")
set.seed(72)
counts <- matrix(rpois(5L * 40L, 7) + 1L, 5L,
  dimnames = list(c("X", "Z", "Y1", "Y2", "Q"), paste0("cell", seq_len(40L))))
object <- SeuratObject::CreateSeuratObject(counts)
SeuratObject::LayerData(object, assay = "RNA", layer = "data") <- log1p(counts)
scope <- new.env(parent = ns)
scope$pipeline_calls <- 0L
scope$run_TF_three_stage_pipeline <- function(screening_input, ...) {
  scope$pipeline_calls <- scope$pipeline_calls + 1L
  stopifnot(length(screening_input) == 1L, screening_input[[1L]]$status == "ready")
  list(em_fit = list(activity_summary = data.frame(
    cell = colnames(object), activity_mean = rep(1, ncol(object)))),
    timing = data.frame(stage = "sampler_substitute", elapsed_seconds = 0, elapsed_minutes = 0))
}
api <- TF_activity_computation
environment(api) <- scope
context <- prepare_TF_adjustment_search_context(edge_file = full_file,
  confounder_confidence_threshold = 4)
run <- function(obj = object, genes = "Y1", threshold = 1, context_arg = context, ...) api(
  seurat_obj = obj, target_tf = "X", output = FALSE, condition_column = NULL,
  network_edge_file = full_file, target_network_edge_file = target_file,
  target_genes = genes, target_confidence_threshold = threshold,
  confounder_confidence_threshold = 4, adjustment_search_context = context_arg,
  cores = 1L, seed = 42L, ...)
fit <- run()
stopifnot(scope$pipeline_calls == 1L, identical(names(fit$screening_input), "Y1"),
  identical(fit$adjustment_results$Y1$recommended_adjustment_set$variable, "Z"),
  setequal(fit$screening_input$Y1$feature_names, c("X", "Z")),
  identical(fit$direct_target_edges$final_confidence, 1),
  identical(fit$search_network_file, full_file),
  identical(fit$target_network_file, target_file),
  identical(fit$adjustment_cycle_policy, "project"),
  fit$adjustment_results$Y1$search_audit$full_graph_tfs == 2L)

# The target confidence selects axes; it never narrows the background TF set.
fit2 <- run(genes = "Y2", threshold = 4)
stopifnot(scope$pipeline_calls == 2L, identical(names(fit2$screening_input), "Y2"),
  identical(fit2$adjustment_results$Y2$recommended_adjustment_set$variable, "Z"))
expect_error(run(genes = "Y1", threshold = 4), "No direct target genes")
expect_error(run(genes = "not_a_target"), "No direct target genes")
expect_error(run(genes = 1), "target_genes")

# Graph selection is independent of expression. Missing confounders are
# recorded without a warning, even when only the focal TF can be fitted.
missing <- object[setdiff(rownames(object), "Z"), ]
before <- scope$pipeline_calls
reduced <- withCallingHandlers(run(obj = missing), warning = function(w) stop(w))
entry <- reduced$screening_input$Y1
stopifnot(scope$pipeline_calls == before + 1L,
  identical(reduced$adjustment_results$Y1$recommended_adjustment_set$variable, "Z"),
  identical(entry$missing_confounders, "Z"),
  identical(entry$feature_names, "X"), identical(entry$predictor_edges$tf, "X"),
  entry$stan_data$P == 1L, entry$target_tf_index == 1L,
  entry$selected_adjustment_set_size == 1L, entry$adjustment_tf_count == 0L,
  attr(reduced$screening_input, "input_summary")$missing_confounders == "Z")
before <- scope$pipeline_calls
expect_error(run(obj = object[setdiff(rownames(object), "X"), ]), "Focal TF .*X.*missing")
expect_error(run(obj = object[setdiff(rownames(object), "Y1"), ]), "Y1.*counts matrix")
stopifnot(scope$pipeline_calls == before)
# A measured but constant adjustment TF retains its distinct variance check.
constant <- object
expression <- SeuratObject::LayerData(constant, assay = "RNA", layer = "data")
expression["Z", ] <- 1
SeuratObject::LayerData(constant, assay = "RNA", layer = "data") <- expression
expect_error(run(obj = constant), "full-prior adjustment input validation.*variation|full-prior adjustment input validation.*variance|full-prior adjustment input validation.*estim")
stopifnot(scope$pipeline_calls == before)

wrong_threshold <- prepare_TF_adjustment_search_context(edge_file = full_file,
  confounder_confidence_threshold = 5)
expect_error(run(context_arg = wrong_threshold), "threshold")

# Exercise public default projection on the real graph/input path, then require
# an explicit error policy to reject this same cyclic prior before fitting.
full_file <- write_prior(edge(c("Z", "Z", "Z", "W", "X"),
  c("X", "Y1", "Y2", "Q", "Z"), 5), "cyclic.RData")
projected <- run(context_arg = NULL)
audit <- projected$adjustment_results$Y1$search_audit
stopifnot(identical(projected$adjustment_cycle_policy, "project"),
  isTRUE(audit$projection_applied), identical(audit$cycle_policy, "project"),
  identical(audit$optimality_scope, "explicit_projected_dag"),
  audit$removed_edges > 0L,
  audit$removed_edges == nrow(projected$adjustment_results$Y1$removed_cycle_edges))
before <- scope$pipeline_calls
expect_error(run(context_arg = NULL, adjustment_cycle_policy = "error"), "directed cycles")
stopifnot(scope$pipeline_calls == before)

# Defaults retain the confidence-3 target, exclude the confidence-2 target
# and ignore the confidence-4 background fork with its unmeasured LOW predictor.
default_file <- write_prior(edge(c("X", "X", "Z", "Z", "LOW", "LOW"),
  c("Y1", "Y2", "X", "Y1", "X", "Y1"), c(3, 2, 5, 5, 4, 4)), "default-thresholds.RData")
default_targets <- ns$query_TF_direct_target_genes("X", edge_file = default_file)
stopifnot(identical(default_targets$target_gene, "Y1"))
default_context <- prepare_TF_adjustment_search_context(edge_file = default_file)
default_fit <- api(seurat_obj = object, target_tf = "X", output = FALSE,
  condition_column = NULL, network_edge_file = default_file,
  adjustment_search_context = default_context, cores = 1L, seed = 42L)
stopifnot(identical(default_fit$direct_target_edges$target_gene, "Y1"),
  identical(default_fit$direct_target_edges$final_confidence, 3),
  identical(default_fit$adjustment_results$Y1$recommended_adjustment_set$variable, "Z"),
  default_fit$adjustment_results$Y1$search_audit$filtered_background_edges == 2L,
  setequal(default_fit$screening_input$Y1$feature_names, c("X", "Z")))
unlink(folder, recursive = TRUE)
cat("PASS: public full-prior API, independent target axes, outside-panel adjustment, unavailable-predictor guards and default cycle projection audit.\n")
