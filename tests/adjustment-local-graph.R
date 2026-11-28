# Run against the package selected by .libPaths(), including during R CMD check.
library(TFRegAct)
scope <- asNamespace("TFRegAct")
edges <- function(tf, target, confidence = 5) {
  data.frame(tf = tf, target = target, confidence_score = confidence,
    effect = "activation", supporting_databases = "TRRUST", stringsAsFactors = FALSE)
}
key <- function(x) sort(unique(paste(x$tf, x$target, sep = " -> ")))
expect_error <- function(expr, pattern) {
  error <- tryCatch({force(expr); NULL}, error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error), ignore.case = TRUE))
}
solve <- function(x, eligible_nodes = NULL) {
  scope$tf_minimum_adjustment_search(x, "X", "Y", eligible_nodes)
}

# The scoring panel has only X. Z must still be found from full-prior edges.
fork <- edges(c("Z", "Z", "X"), c("X", "Y", "Y"))
local <- scope$find_adjustment_dagitty_build_local_dag(fork, "X", "Y")
stopifnot(identical(key(local$dag_edges), key(fork)),
  identical(local$graph_audit$cycle_policy, "project"),
  !local$graph_audit$projection_applied, local$graph_audit$removed_edges == 0L,
  identical(solve(local$dag_edges)$winner$final_set, "Z"))

# A DAG must remain unchanged apart from the safe ancestor restriction.
# Old distance-based ordering deleted Z -> A, yielding an invalid empty set.
chain <- edges(c("Z", "A", "Z", "X", "Q"), c("A", "X", "Y", "Y", "R"))
relevant <- chain[chain$tf != "Q", , drop = FALSE]
for (index in list(seq_len(nrow(chain)), rev(seq_len(nrow(chain))))) {
  local <- scope$find_adjustment_dagitty_build_local_dag(chain[index, ], "X", "Y")
  fit <- solve(local$dag_edges)
  checker <- scope$tf_adjustment_build_checker(relevant, "X", "Y")
  stopifnot(identical(key(local$dag_edges), key(relevant)),
    fit$minimum_cardinality == 1L,
    length(fit$winner$final_set) == 1L,
    fit$winner$final_set %in% c("A", "Z"),
    checker$is_valid(fit$winner$final_set), !checker$is_valid(character()))
}

# Unmeasured nodes are protected vertices, never deleted to invent separation.
expect_error(solve(fork, eligible_nodes = c("X", "Y")), "No valid")
measured_bottleneck <- edges(c("Z", "A", "Z", "B", "X"),
  c("A", "X", "B", "Y", "Y"))
fit <- solve(measured_bottleneck, eligible_nodes = c("A", "B", "X", "Y"))
stopifnot(fit$minimum_cardinality == 1L,
  fit$winner$final_set %in% c("A", "B"), !"Z" %in% fit$allowed_nodes)

# The queried low-confidence edge is retained for this axis only. Another
# low-confidence target edge must not leak into this axis's background graph.
prior <- edges(c("X", "X", "Y2"), c("Y1", "Y2", "Y1"), c(2, 2, 5))
for (focal in c("Y1", "Y2")) {
  filtered <- scope$find_adjustment_dagitty_filter_prior_edges(prior, 4, "X", focal)
  other <- setdiff(c("Y1", "Y2"), focal)
  stopifnot(any(filtered$tf == "X" & filtered$target == focal),
    !any(filtered$tf == "X" & filtered$target == other),
    any(filtered$tf == "Y2" & filtered$target == "Y1"))
}

# An explicit edge confidence must survive loading a plain CSV even when the
# optional source-provenance column is absent.
csv_file <- tempfile(fileext = ".csv")
utils::write.csv(data.frame(tf = c("Z", "Z", "X"),
  target = c("X", "Y", "Y"), confidence_score = c(5L, 6L, 7L)),
  csv_file, row.names = FALSE)
loaded <- scope$find_adjustment_dagitty_read_edges(csv_file)
unlink(csv_file)
stopifnot(identical(as.integer(loaded$confidence_score), c(5L, 6L, 7L)))

# The default projects cyclic ancestor graphs and preserves the full audit;
# explicit error remains available to reject a cyclic regulatory axis.
cycle <- edges(c("Z", "A", "A", "Z", "X"), c("A", "Z", "X", "Y", "Y"))
expect_error(scope$find_adjustment_dagitty_build_local_dag(cycle, "X", "Y", cycle_policy = "error"), "cycl|acycl")
projected <- scope$find_adjustment_dagitty_build_local_dag(cycle, "X", "Y")
explicit_projected <- scope$find_adjustment_dagitty_build_local_dag(cycle, "X", "Y", cycle_policy = "project")
stopifnot(identical(projected, explicit_projected),
  identical(projected$graph_audit$cycle_policy, "project"),
  !projected$graph_audit$ancestral_graph_is_dag,
  isTRUE(projected$graph_audit$projection_applied),
  identical(projected$graph_audit$optimality_scope, "explicit_projected_dag"),
  projected$graph_audit$removed_edges > 0L,
  projected$graph_audit$removed_edges == nrow(projected$removed_cycle_edges),
  projected$graph_audit$ancestor_edges == nrow(cycle),
  setequal(c(key(projected$dag_edges), key(projected$removed_cycle_edges)), key(cycle)),
  igraph::is_dag(igraph::graph_from_data_frame(projected$dag_edges[, c("tf", "target")], directed = TRUE)))
cat("PASS: full-prior DAG preservation, outside-panel confounder, protected unmeasured nodes, per-axis confidence, default projection audit and explicit cycle guard.\n")
