# Search contracts against the installed package, without any model fitting.
library(TFRegAct)
ns <- asNamespace("TFRegAct")
prepare <- ns$prepare_TF_adjustment_search_context
query <- ns$query_TF_target_adjustment_sets
edge <- function(from, to, confidence) data.frame(tf = from, target = to,
  effect = "activation", confidence_score = confidence,
  supporting_databases = "independent_prior", stringsAsFactors = FALSE)
expect_error <- function(expr, pattern) {
  error <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error), ignore.case = TRUE))
}
folder <- tempfile("full-prior-search-")
dir.create(folder)
on.exit_cleanup <- function() unlink(folder, recursive = TRUE)

# X alone is scored. Its focal edge is from a separate target prior, while Z
# exists only in the complete background prior and must still be discovered.
prior <- edge(c("Z", "Z", "Z"), c("X", "Y1", "Y2"), c(5, 5, 5))
focal <- edge(c("X", "X"), c("Y1", "Y2"), c(1, 1))
context <- prepare(network = prior, confounder_confidence_threshold = 4)
stopifnot(identical(context$signature, context$fingerprint), context$full_graph_tfs == 1L,
  identical(context$cycle_policy, "project"),
  context$full_graph_edges == 3L, context$filtered_background_edges == 3L)
run <- function(..., output_file = NULL, cores = 1L) query(
  target_tf = "X", target_genes = c("Y1", "Y2"), outdir = folder,
  confounder_confidence_threshold = 4, checkpoint_count = 0L,
  search_seed = 42L, cores = cores, output_file = output_file,
  focal_edges = focal, ...)
serial <- run(search_context = context)
stopifnot(all(vapply(serial, function(x) identical(x$status, "ok") &&
  identical(x$recommended_adjustment_set$variable, "Z"), logical(1))))
for (gene in c("Y1", "Y2")) {
  x <- ns$tf_adjustment_search_axis_edges(context, "X", gene, focal)
  stopifnot(any(x$tf == "X" & x$target == gene),
    !any(x$tf == "X" & x$target == setdiff(c("Y1", "Y2"), gene)))
  audit <- serial[[gene]]$search_audit
  stopifnot(audit$full_graph_tfs == 1L, audit$filtered_background_edges == 3L,
    audit$focal_confidence == 1, isTRUE(audit$focal_edge_added_below_background_threshold),
    audit$selected_confounders == 1L, !audit$projection_applied,
    identical(audit$optimality_scope, "complete_prior_ancestor_dag"))
}

# Reusing an explicitly supplied context in PSOCK workers must give the same
# graph and chosen variables as the serial route, without reading panel edges.
parallel_result <- run(search_context = context, cores = 2L)
payload <- function(x) lapply(x, function(y) y[c("status", "recommended_adjustment_set",
  "selected_adjustment_set_size", "adjustment_algorithm", "minimum_cardinality", "search_audit")])
stopifnot(identical(payload(serial), payload(parallel_result)))

# Mutating the graph inside a context must not let an old signature survive.
mutated <- context
mutated$background_edges <- mutated$background_edges[1L, , drop = FALSE]
expect_error(run(search_context = mutated), "context graph changed")

# A source-file change at the same pathname invalidates a cached result.
source_file <- file.path(folder, "complete_prior.RData")
cache_file <- file.path(folder, "adjustment.rds")
write_prior <- function(x) {
  dagitty_network_bundle <- list(edges = x)
  save(dagitty_network_bundle, file = source_file)
}
write_prior(prior)
first <- run(edge_file = source_file, output_file = cache_file)
first[["Y1"]]$cache_marker <- "old_source"
saveRDS(first, cache_file)
write_prior(prior[prior$target != "Y1", , drop = FALSE])
changed <- run(edge_file = source_file, output_file = cache_file)
metrics <- changed[["Y1"]]$filtered_recommended_adjustment_metrics
stopifnot(is.null(changed[["Y1"]]$cache_marker),
  changed[["Y1"]]$selected_adjustment_set_size == 0L,
  identical(metrics$overall_avg_confidence[metrics$tf == "X"], 1),
  !identical(attr(first, "search_fingerprint"), attr(changed, "search_fingerprint")))

# A legacy cache without the complete-prior signature is never accepted.
write_prior(prior)
legacy <- first
attr(legacy, "search_version") <- attr(legacy, "search_fingerprint") <- NULL
legacy[["Y1"]]$cache_marker <- "legacy"
saveRDS(legacy, cache_file)
refreshed <- run(edge_file = source_file, output_file = cache_file)
stopifnot(is.null(refreshed[["Y1"]]$cache_marker),
  identical(refreshed[["Y1"]]$recommended_adjustment_set$variable, "Z"))

# Explicit numeric confidence also survives CSV loading when provenance is a
# non-weighted external resource; no fallback should replace it with zero.
csv_file <- file.path(folder, "complete_prior.csv")
write.csv(prior, csv_file, row.names = FALSE)
csv_context <- prepare(edge_file = csv_file, confounder_confidence_threshold = 4)
stopifnot(nrow(csv_context$background_edges) == 3L,
  all(csv_context$source_edges$confidence_score == 5))

# Explicit source paths also override a legacy bundle in the working directory.
old_dir <- getwd()
setwd(folder)
dir.create("tf_union_output")
dagitty_network_bundle <- list(edges = edge(c("WRONG", "WRONG"), c("X", "Y1"), c(5, 5)))
save(dagitty_network_bundle, file = "tf_union_output/TF_Full_Map.RData")
explicit_csv <- prepare(edge_file = csv_file, confounder_confidence_threshold = 4)
setwd(old_dir)
stopifnot(identical(explicit_csv$source_edges, csv_context$source_edges),
  !"WRONG" %in% explicit_csv$source_edges$tf)

# A cyclic complete prior is projected by default throughout the real query,
# direct-find and worker fallback paths; explicit error rejects the same graph.
cyclic_prior <- rbind(prior, edge("X", "Z", 5))
cyclic_context <- prepare(network = cyclic_prior, confounder_confidence_threshold = 4)
cyclic <- run(search_context = cyclic_context)
for (gene in names(cyclic)) {
  value <- cyclic[[gene]]
  metrics <- value$filtered_recommended_adjustment_metrics
  stopifnot(identical(value$status, "ok"),
    identical(metrics$overall_avg_confidence[metrics$tf == "X"], 1),
    identical(value$search_audit$cycle_policy, "project"),
    isTRUE(value$search_audit$projection_applied),
    identical(value$search_audit$optimality_scope, "explicit_projected_dag"),
    value$search_audit$removed_edges == nrow(value$removed_cycle_edges),
    value$search_audit$removed_edges > 0L,
    identical(value$recommended_adjustment_set$variable, "Z"))
}
rejected <- run(network = cyclic_prior, cycle_policy = "error")
stopifnot(all(vapply(rejected, function(x) identical(x$status, "error") &&
  grepl("directed cycles", x$error), logical(1))))
for (find in list(ns$find_adjustment_dagitty, ns$find_adjustment_dagitty_run)) {
  found <- find("X", "Y1", network = cyclic_prior, focal_edges = focal[1L, ],
    overall_confidence_threshold = 4, outdir = folder, search_cores = 1L,
    write_files = FALSE)
  stopifnot(isTRUE(found$search_audit$projection_applied),
    identical(found$search_audit$cycle_policy, "project"),
    nrow(found$removed_cycle_edges) > 0L)
  expect_error(find("X", "Y1", network = cyclic_prior, focal_edges = focal[1L, ],
    overall_confidence_threshold = 4, outdir = folder, search_cores = 1L,
    cycle_policy = "error", write_files = FALSE), "directed cycles")
}
write_prior(cyclic_prior)
worker <- ns$tf_stage1_input_query_one_adjustment("Y1", "X", config = list(
  edge_file = source_file, outdir = folder, beta = 2,
  confounder_confidence_threshold = 4, search_starts = 1L,
  search_seed = 42L, focal_edges = focal))
stopifnot(identical(worker$status, "ok"),
  identical(worker$search_audit$cycle_policy, "project"),
  isTRUE(worker$search_audit$projection_applied), nrow(worker$removed_cycle_edges) > 0L)

on.exit_cleanup()
cat("PASS: complete-prior outside-panel search, per-axis focal edges, parallel context, content-keyed cache, confidence preservation and default projection across query/find/worker paths.\n")
