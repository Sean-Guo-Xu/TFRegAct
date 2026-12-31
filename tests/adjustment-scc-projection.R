# Exercise the package selected by .libPaths() without fitting any models.
library(TFRegAct)
scope <- asNamespace("TFRegAct")
project <- scope$find_adjustment_dagitty_build_local_dag
edges <- function(tf, target) data.frame(tf = tf, target = target,
  confidence_score = 5L, effect = "activation", supporting_databases = "TRRUST",
  stringsAsFactors = FALSE)
key <- function(x) paste(x$tf, x$target, sep = "->")

# Compare edge identities, not just counts. The expected losses are specified
# independently of igraph's component labels and the input's row order.
check_projection <- function(x, removed) {
  for (index in list(seq_len(nrow(x)), rev(seq_len(nrow(x))))) {
    out <- project(x[index, ], "T", "Y")
    audit <- out$graph_audit
    dag <- out$dag_edges
    stopifnot(
      identical(audit$cycle_policy, "project"),
      isTRUE(audit$projection_applied), !audit$ancestral_graph_is_dag,
      audit$ancestor_edges == nrow(x), audit$removed_edges == length(removed),
      audit$search_dag_edges == nrow(x) - length(removed),
      setequal(key(out$removed_cycle_edges), removed),
      setequal(key(dag), setdiff(key(x), removed)),
      "T->Y" %in% key(dag),
      igraph::is_dag(igraph::graph_from_data_frame(dag[, c("tf", "target")]))
    )
  }
  dag
}

# Only A and T form a feedback loop. B -> A runs against the distance
# ranking, but is a bridge between components and must survive projection.
example <- edges(c("B", "A", "T", "A", "T"), c("A", "T", "Y", "Y", "A"))
dag <- check_projection(example, "T->A")
fit <- scope$tf_minimum_adjustment_search(dag, "T", "Y")
stopifnot(identical(fit$winner$final_set, "A"), fit$winner$final_valid)
rejected <- tryCatch(project(example, "T", "Y", cycle_policy = "error"), error = identity)
stopifnot(inherits(rejected, "error"), grepl("directed cycles", conditionMessage(rejected)))

# Two cyclic components joined by C -> B -> A. The focal pair itself is
# in one component, so the T -> Y edge must also survive the internal order.
two <- rbind(example, edges(c("C", "D", "C", "Y"), c("D", "C", "B", "T")))
invisible(check_projection(two, c("T->A", "Y->T", "D->C")))

# A self-loop must not lead to a spurious empty adjustment set by breaking
# T <- A <- B -> Y. Either A or B alone blocks this path.
fork <- edges(c("B", "A", "B", "T"), c("A", "T", "Y", "Y"))
dag <- check_projection(rbind(fork, edges("B", "B")), "B->B")
fit <- scope$tf_minimum_adjustment_search(dag, "T", "Y")
checker <- scope$tf_adjustment_build_checker(fork, "T", "Y")
stopifnot(fit$minimum_cardinality == 1L, fit$winner$final_set %in% c("A", "B"),
  checker$is_valid(fit$winner$final_set), !checker$is_valid(character()))

# An unrelated cycle is outside the ancestor graph, even in strict mode.
outside <- rbind(fork, edges(c("U", "V"), c("V", "U")))
local <- project(outside, "T", "Y", cycle_policy = "error")
stopifnot(local$graph_audit$ancestral_graph_is_dag,
  !local$graph_audit$projection_applied, local$graph_audit$removed_edges == 0L,
  setequal(key(local$dag_edges), key(fork)))
cat("PASS: SCC projection preserves bridges, focal edges and back-door paths.\n")
