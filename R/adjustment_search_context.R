# Complete-prior graph preparation shared by all queried regulatory axes.
# Target-panel selection never enters this object. Low-confidence focal edges
# are added to their own axis only, after the background graph is filtered.

# The context version enters all per-axis checkpoint fingerprints.
tf_adjustment_search_context_version <- function() "full_prior_axes_v3_scc"

tf_adjustment_search_fingerprint <- function(value) {
  path <- tempfile("tfregact-graph-signature-", fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(value, path, version = 2L, compress = FALSE)
  unname(tools::md5sum(path))
}

tf_adjustment_search_normalize_edges <- function(edges) {
  if (!is.data.frame(edges) || !all(c("tf", "target", "confidence_score") %in% names(edges))) {
    stop("Search edges must contain tf, target and confidence_score.", call. = FALSE)
  }
  if (!"effect" %in% names(edges)) edges$effect <- "unknown"
  if (!"supporting_databases" %in% names(edges)) edges$supporting_databases <- ""
  edges <- edges[, c("tf", "target", "effect", "confidence_score", "supporting_databases"), drop = FALSE]
  for (column in c("tf", "target", "effect", "supporting_databases")) {
    edges[[column]] <- trimws(as.character(edges[[column]]))
  }
  edges$confidence_score <- suppressWarnings(as.numeric(edges$confidence_score))
  invalid <- is.na(edges$tf) | is.na(edges$target) | !nzchar(edges$tf) | !nzchar(edges$target)
  if (any(invalid)) stop("Search graph endpoints must be nonmissing and nonempty.", call. = FALSE)
  edges <- edges[edges$tf != edges$target, , drop = FALSE]
  edges$effect[is.na(edges$effect) | !nzchar(edges$effect)] <- "unknown"
  edges$supporting_databases[is.na(edges$supporting_databases)] <- ""
  edges <- unique(edges)
  edges <- edges[order(edges$tf, edges$target, -edges$confidence_score,
                       edges$effect, edges$supporting_databases, na.last = TRUE,
                       method = "radix"), , drop = FALSE]
  rownames(edges) <- NULL
  edges
}

#' Prepare a complete-prior graph for per-axis adjustment searches.
#'
#' All source TFs in the supplied prior remain eligible for graph traversal.
#' The confounder threshold filters background edges once. A queried focal edge
#' is supplied separately by query_TF_target_adjustment_sets and is retained
#' only for that regulatory axis. No expression or scoring-panel filter is used.
#' The default projection preserves all edges between strongly connected
#' components. Within each component it retains only forward edges in the
#' distance order and records all removed edges. Set `cycle_policy = "error"`
#' to reject cyclic axes.
#' Acyclic ancestor graphs retain all induced edges. Adjustment certificates for
#' a projected graph apply only to that working DAG.
prepare_TF_adjustment_search_context <- function(
  network = NULL,
  edge_file = .tfregact_default_network_file(),
  confounder_confidence_threshold = 5,
  cycle_policy = c("project", "error")
) {
  cycle_policy <- match.arg(cycle_policy)
  threshold <- suppressWarnings(as.numeric(confounder_confidence_threshold))
  if (length(threshold) != 1L || !is.finite(threshold) || threshold < 0) {
    stop("`confounder_confidence_threshold` must be one finite nonnegative number.", call. = FALSE)
  }
  source <- edge_file
  if (is.data.frame(network)) {
    edges <- network
    source <- "in_memory_complete_prior"
  } else if (is.list(network) && is.data.frame(network$edges)) {
    edges <- network$edges
    source <- "in_memory_complete_prior"
  } else {
    bundle <- find_adjustment_dagitty_extract_bundle(network = network, edge_file = edge_file)
    if (!is.null(bundle)) {
      edges <- bundle$edges
      if (!is.data.frame(edges)) stop("The network bundle has no edge data.frame.", call. = FALSE)
      if (!is.null(bundle$metadata$source_csv) && length(bundle$metadata$source_csv) &&
          nzchar(bundle$metadata$source_csv[[1L]])) source <- bundle$metadata$source_csv[[1L]]
    } else {
      source <- find_adjustment_dagitty_extract_edge_file(network = network, edge_file = edge_file)
      edges <- find_adjustment_dagitty_read_edges(source)
    }
  }
  edges <- tf_adjustment_search_normalize_edges(edges)
  if (!nrow(edges)) stop("The supplied complete prior has no non-self regulatory edges.", call. = FALSE)
  background <- edges[is.finite(edges$confidence_score) & edges$confidence_score >= threshold, , drop = FALSE]
  rownames(background) <- NULL
  source_fingerprint <- tf_adjustment_search_fingerprint(edges)
  signature <- tf_adjustment_search_fingerprint(list(
    version = tf_adjustment_search_context_version(),
    source_fingerprint = source_fingerprint,
    confounder_confidence_threshold = threshold,
    cycle_policy = cycle_policy))
  context <- list(
    version = tf_adjustment_search_context_version(),
    source_edges = edges, background_edges = background,
    source_fingerprint = source_fingerprint, fingerprint = signature,
    signature = signature,
    network_source = as.character(source),
    confounder_confidence_threshold = threshold, cycle_policy = cycle_policy,
    full_graph_edges = nrow(edges), full_graph_tfs = length(unique(edges$tf)),
    full_graph_nodes = length(unique(c(edges$tf, edges$target))),
    filtered_background_edges = nrow(background),
    filtered_background_tfs = length(unique(background$tf)),
    scope = "all_sources_in_supplied_complete_prior")
  class(context) <- c("TFAdjustmentSearchContext", "list")
  if (!nrow(background)) {
    warning("No background edges survive the confounder confidence threshold; only each focal axis will remain. Check the original confidence scale.", call. = FALSE)
  }
  context
}

tf_adjustment_search_validate_context <- function(context, confidence_threshold = NULL,
                                                   check_contents = TRUE) {
  if (!inherits(context, "TFAdjustmentSearchContext") ||
      !identical(context$version, tf_adjustment_search_context_version())) {
    stop("Supply a current complete-prior TFAdjustmentSearchContext.", call. = FALSE)
  }
  if (!is.null(confidence_threshold) &&
      !isTRUE(all.equal(as.numeric(confidence_threshold), context$confounder_confidence_threshold))) {
    stop("The search context has a different confounder confidence threshold.", call. = FALSE)
  }
  # Batch workers receive an immutable context already checked by the parent
  # query. Do not serialize and hash the full prior again for every target.
  if (!isTRUE(check_contents)) return(invisible(context))
  signature <- tf_adjustment_search_fingerprint(list(
    version = context$version, source_fingerprint = context$source_fingerprint,
    confounder_confidence_threshold = context$confounder_confidence_threshold,
    cycle_policy = context$cycle_policy))
  if (!identical(signature, context$fingerprint) || !identical(signature, context$signature)) {
    stop("The search context settings changed; prepare a new context.", call. = FALSE)
  }
  if (isTRUE(check_contents)) {
    background <- context$source_edges[is.finite(context$source_edges$confidence_score) &
      context$source_edges$confidence_score >= context$confounder_confidence_threshold, , drop = FALSE]
    rownames(background) <- NULL
    if (!identical(tf_adjustment_search_fingerprint(context$source_edges), context$source_fingerprint) ||
        !identical(background, context$background_edges)) {
      stop("The search context graph changed; prepare a new context.", call. = FALSE)
    }
  }
  invisible(context)
}

tf_adjustment_search_focal_edges <- function(focal_edges, context, target_tf, target_genes) {
  if (is.null(focal_edges)) {
    focal_edges <- context$source_edges[context$source_edges$tf == target_tf &
      context$source_edges$target %in% target_genes, , drop = FALSE]
  } else if (all(c("target_tf", "target_gene", "final_confidence") %in% names(focal_edges))) {
    focal_edges <- data.frame(tf = focal_edges$target_tf, target = focal_edges$target_gene,
      effect = focal_edges$effect, confidence_score = focal_edges$final_confidence,
      supporting_databases = if ("supporting_databases" %in% names(focal_edges))
        focal_edges$supporting_databases else "target_prior", stringsAsFactors = FALSE)
  }
  focal_edges <- tf_adjustment_search_normalize_edges(focal_edges)
  focal_edges <- focal_edges[focal_edges$tf == target_tf & focal_edges$target %in% target_genes, , drop = FALSE]
  # Each requested target must have one defining focal edge. Aggregating
  # contradictory target priors belongs to the direct-target query, not here.
  if (anyDuplicated(focal_edges[c("tf", "target")]) ||
      !setequal(focal_edges$target, target_genes)) {
    stop("Supply exactly one focal edge for every requested TF-target axis.", call. = FALSE)
  }
  focal_edges <- focal_edges[match(target_genes, focal_edges$target), , drop = FALSE]
  rownames(focal_edges) <- NULL
  focal_edges
}

tf_adjustment_search_axis_edges <- function(context, exposure, outcome, focal_edges = NULL) {
  if (is.null(focal_edges)) {
    focal_edges <- tf_adjustment_search_focal_edges(NULL, context, exposure, outcome)
  }
  focal <- focal_edges[focal_edges$tf == exposure & focal_edges$target == outcome, , drop = FALSE]
  if (nrow(focal) != 1L) stop("Exactly one focal edge must define the queried axis.", call. = FALSE)
  background <- context$background_edges
  background <- background[!(background$tf == exposure & background$target == outcome), , drop = FALSE]
  edges <- rbind(background, focal)
  rownames(edges) <- NULL
  attr(edges, "confidence_threshold") <- context$confounder_confidence_threshold
  attr(edges, "edges_before_threshold") <- context$full_graph_edges
  attr(edges, "edges_after_threshold") <- nrow(edges)
  attr(edges, "focal_edge_added_below_background_threshold") <-
    !is.finite(focal$confidence_score) || focal$confidence_score < context$confounder_confidence_threshold
  edges
}
