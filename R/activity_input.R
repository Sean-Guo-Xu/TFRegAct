#!/usr/bin/env Rscript

tf_stage1_input_stop <- function(...) {
  stop(sprintf(...), call. = FALSE)
}

.tf_stage1_input_script_dir <- local({
  source_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  source_dir <- if (is.null(source_file) || !nzchar(as.character(source_file[[1]]))) {
    getwd()
  } else {
    dirname(normalizePath(source_file[[1]], winslash = "/", mustWork = FALSE))
  }
  function() source_dir
})

#' Create one condition-interaction Stan data bundle from one TF-target model.
prepare_TF_stage1_screening_stan_data <- function(
  analysis_object,
  target_confidence,
  target_direction,
  beta_prior_scale = 1,
  eta = 0.5,
  r_dir = 3,
  batch_prior_scale = 1,
  target_interaction_sd = 0.5,
  control_level = NULL,
  disease_level = NULL,
  predictor_sd_min = 1e-8,
  standardize_predictors = TRUE
) {
  expr <- as.matrix(analysis_object$expr)
  storage.mode(expr) <- "double"
  feature_names <- rownames(expr)
  target_tf <- trimws(as.character(analysis_object$target[[1]]))
  target_gene <- trimws(as.character(analysis_object$target[[2]]))
  target_match <- which(toupper(trimws(feature_names)) == toupper(target_tf))
  if (length(target_match) != 1L) {
    tf_stage1_input_stop(
      "Target TF `%s` must occur exactly once for target gene `%s`; found %d.",
      target_tf, target_gene, length(target_match)
    )
  }

  confidence <- as.numeric(analysis_object$confidence)
  confidence[target_match] <- as.numeric(target_confidence)
  if (any(!is.finite(confidence)) || any(confidence <= 0)) {
    tf_stage1_input_stop("All predictor confidence values must be finite and positive.")
  }
  direction <- tf_direction_to_int(analysis_object$direction)
  target_direction <- suppressWarnings(as.integer(target_direction[[1]]))
  if (length(direction) != nrow(expr) ||
      is.na(target_direction) || !(target_direction %in% c(-1L, 0L, 1L))) {
    tf_stage1_input_stop("Every edge direction must be -1, 0, or 1.")
  }
  direction[target_match] <- target_direction

  predictor_center <- rowMeans(expr)
  predictor_scale <- apply(expr, 1L, stats::sd)
  estimable <- is.finite(predictor_scale) & predictor_scale > predictor_sd_min
  if (!estimable[target_match]) {
    tf_stage1_input_stop(
      "Target TF `%s` has zero or near-zero variation for target gene `%s`.",
      target_tf, target_gene
    )
  }
  fitted_index <- which(estimable)
  fitted_expr <- expr[fitted_index, , drop = FALSE]
  if (isTRUE(standardize_predictors)) {
    fitted_expr <- sweep(fitted_expr, 1L, predictor_center[fitted_index], "-")
    fitted_expr <- sweep(fitted_expr, 1L, predictor_scale[fitted_index], "/")
  }

  if (!is.numeric(batch_prior_scale) || length(batch_prior_scale) != 1L ||
      !is.finite(batch_prior_scale) || batch_prior_scale <= 0) {
    tf_stage1_input_stop("`batch_prior_scale` must be one finite positive number.")
  }
  if (!is.numeric(target_interaction_sd) ||
      length(target_interaction_sd) != 1L ||
      !is.finite(target_interaction_sd) || target_interaction_sd <= 0) {
    tf_stage1_input_stop("`target_interaction_sd` must be one finite positive number.")
  }

  nuisance <- tf_prepare_nuisance_design(
    analysis_object = analysis_object,
    control_level = control_level,
    disease_level = disease_level,
    nuisance_prior_scale = 1
  )
  batch_columns <- grep("^batch_contrast_", nuisance$W_names)
  if (length(batch_columns)) {
    nuisance$W_prior_scale[batch_columns] <- as.numeric(batch_prior_scale)
  }
  use_target_interaction <- isTRUE(nuisance$has_condition)

  libsize <- as.numeric(analysis_object$libsize)
  if (length(libsize) != ncol(expr) || any(!is.finite(libsize)) || any(libsize <= 0)) {
    tf_stage1_input_stop("Library sizes must be finite, positive, and cell-aligned.")
  }

  stan_data <- list(
    N = ncol(expr),
    P = length(fitted_index),
    Y = as.array(as.integer(analysis_object$Y_exp)),
    X = t(fitted_expr),
    Q = as.integer(nuisance$Q),
    W = nuisance$W,
    W_prior_scale = as.vector(nuisance$W_prior_scale),
    has_condition = as.integer(nuisance$has_condition),
    condition_w_index = nuisance$condition_w_index,
    condition = as.array(nuisance$condition),
    K_batch = nuisance$K_batch,
    batch = as.array(nuisance$batch),
    batch_level_design = nuisance$batch_level_design,
    log_offset = as.vector(log(libsize / mean(libsize))),
    confidence = as.vector(confidence[fitted_index]),
    direction = as.array(direction[fitted_index]),
    gamma = as.numeric(beta_prior_scale),
    beta_prior_scale = as.numeric(beta_prior_scale),
    eta = as.numeric(eta),
    r_dir = as.numeric(r_dir),
    alpha_prior_sd = 2,
    target_tf_index = as.integer(match(target_match, fitted_index)),
    use_target_interaction = as.integer(use_target_interaction),
    target_condition_centered = if (use_target_interaction) {
      as.numeric(nuisance$condition) - 0.5
    } else {
      rep(0, ncol(expr))
    },
    target_interaction_sd = as.numeric(target_interaction_sd)
  )
  list(
    status = "ready",
    target_tf = target_tf,
    target_gene = target_gene,
    target_tf_index = match(target_match, fitted_index),
    feature_names = feature_names[fitted_index],
    cell_names = colnames(expr),
    use_batch = nuisance$use_batch,
    batch_levels = nuisance$batch_levels,
    W_names = nuisance$W_names,
    condition_model = nuisance$has_condition,
    control_level = nuisance$control_level,
    disease_level = nuisance$disease_level,
    predictor_center = stats::setNames(predictor_center[fitted_index], feature_names[fitted_index]),
    predictor_scale = stats::setNames(predictor_scale[fitted_index], feature_names[fitted_index]),
    target_tf_expression = as.numeric(expr[target_match, ]),
    removed_zero_variance_tfs = feature_names[!estimable],
    stan_data = stan_data
  )
}

tf_stage1_input_query_one_adjustment <- function(target_gene, target_tf, config,
                                                network_bundle = NULL,
                                                search_context = NULL) {
  tryCatch({
    if (is.null(search_context)) {
      search_context <- get0(".tf_stage1_input_worker_search_context",
                            envir = .GlobalEnv, inherits = FALSE)
    }
    if (is.null(search_context)) {
      search_context <- prepare_TF_adjustment_search_context(
        network = if (is.null(network_bundle)) NULL else list(dagitty_bundle = network_bundle),
        edge_file = config$edge_file,
        confounder_confidence_threshold = config$confounder_confidence_threshold,
        cycle_policy = if (is.null(config$cycle_policy)) "project" else config$cycle_policy)
    }
    result <- find_adjustment_dagitty_run(
      tf = target_tf,
      gene = target_gene,
      edge_file = config$edge_file,
      search_context = search_context,
      focal_edges = if (is.null(config$focal_edges)) NULL else
        config$focal_edges[config$focal_edges$tf == target_tf &
          config$focal_edges$target == target_gene, , drop = FALSE],
      cycle_policy = search_context$cycle_policy,
      .context_is_validated = TRUE,
      outdir = config$outdir,
      beta = config$beta,
      overall_confidence_threshold = config$confounder_confidence_threshold,
      search_starts = config$search_starts,
      search_cores = 1L,
      search_seed = config$search_seed,
      include_candidate_confounders = FALSE,
      write_full_outputs = FALSE,
      write_files = FALSE
    )
    list(
      status = "ok",
      target_gene = target_gene,
      filtered_recommended_adjustment_metrics = result$filtered_recommended_adjustment_metrics,
      recommended_adjustment_set = result$recommended_adjustment_set,
      adjustment_sets_evaluated = nrow(result$adjustment_set_scores),
      selected_adjustment_set_size = nrow(result$recommended_adjustment_set),
      adjustment_algorithm = result$adjustment_search$algorithm,
      minimum_cardinality = result$adjustment_search$minimum_cardinality,
      search_audit = result$search_audit,
      removed_cycle_edges = result$removed_cycle_edges,
      error = NA_character_
    )
  }, error = function(e) {
    list(
      status = "error",
      target_gene = target_gene,
      filtered_recommended_adjustment_metrics = NULL,
      recommended_adjustment_set = NULL,
      adjustment_sets_evaluated = NA_integer_,
      selected_adjustment_set_size = NA_integer_,
      search_audit = NULL,
      removed_cycle_edges = NULL,
      error = conditionMessage(e)
    )
  })
}

#' Find an exact minimum-cardinality back-door adjustment set per target gene.
#'
#' The default projection preserves all edges between strongly connected
#' components and applies the distance order only within each component.
#' Removed edges are recorded. Explicit `cycle_policy = "error"` rejects cyclic axes.
#' Acyclic ancestor graphs retain all induced edges; the adjustment guarantee
#' for a projected graph applies only to that working DAG.
query_TF_target_adjustment_sets <- function(
  target_tf,
  target_genes,
  edge_file = .tfregact_default_network_file(),
  outdir = "adjustment_output",
  beta = 2,
  confounder_confidence_threshold = 5,
  search_starts = 1L,
  search_seed = 123L,
  cores = 4L,
  checkpoint_count = 2L,
  output_file = NULL,
  resume = TRUE,
  network = NULL,
  search_context = NULL,
  focal_edges = NULL,
  cycle_policy = c("project", "error")
) {
  cycle_policy_missing <- missing(cycle_policy)
  cycle_policy <- match.arg(cycle_policy)
  target_genes <- unique(trimws(as.character(target_genes)))
  target_genes <- target_genes[nzchar(target_genes)]
  if (!length(target_genes)) {
    tf_stage1_input_stop("`target_genes` must contain at least one gene.")
  }
  cores <- as.integer(cores[[1]])
  search_starts <- as.integer(search_starts[[1]])
  search_seed <- as.integer(search_seed[[1]])
  checkpoint_count <- as.integer(checkpoint_count[[1]])
  if (is.na(cores) || cores < 1L || is.na(search_starts) || search_starts < 1L ||
      is.na(checkpoint_count) || checkpoint_count < 0L) {
    tf_stage1_input_stop("`cores` and `search_starts` must be positive; `checkpoint_count` must be nonnegative.")
  }
  if (is.null(search_context)) {
    search_context <- prepare_TF_adjustment_search_context(network = network,
      edge_file = edge_file, confounder_confidence_threshold = confounder_confidence_threshold,
      cycle_policy = cycle_policy)
  } else {
    tf_adjustment_search_validate_context(search_context, confounder_confidence_threshold)
    if (!cycle_policy_missing && cycle_policy != search_context$cycle_policy) {
      stop("The explicit cycle policy disagrees with the search context.", call. = FALSE)
    }
    cycle_policy <- search_context$cycle_policy
  }
  focal_edges <- tf_adjustment_search_focal_edges(focal_edges, search_context, target_tf, target_genes)
  request_fingerprint <- tf_adjustment_search_fingerprint(list(
    search_context = search_context$fingerprint,
    metrics_version = "direct_focal_confidence_v1",
    target_tf = target_tf, focal_edges = focal_edges,
    beta = as.numeric(beta), search_seed = search_seed))
  config <- list(
    edge_file = edge_file,
    outdir = outdir,
    beta = as.numeric(beta),
    confounder_confidence_threshold = as.numeric(confounder_confidence_threshold),
    search_starts = 1L,
    search_seed = search_seed,
    cycle_policy = cycle_policy,
    focal_edges = focal_edges,
    search_version = search_context$version,
    search_fingerprint = request_fingerprint
  )
  results <- stats::setNames(vector("list", length(target_genes)), target_genes)
  attr(results, "target_tf") <- target_tf
  attr(results, "confounder_confidence_threshold") <- config$confounder_confidence_threshold
  attr(results, "search_starts") <- config$search_starts
  attr(results, "search_seed") <- config$search_seed
  attr(results, "max_adjustment_sets") <- config$search_starts
  attr(results, "direct_confounders_only") <- FALSE
  attr(results, "recursive_adjustment_search") <- FALSE
  attr(results, "adjustment_algorithm") <- "minimum_vertex_cut_v1"
  attr(results, "adjustment_beta") <- config$beta
  attr(results, "network_source") <- config$edge_file
  attr(results, "search_version") <- config$search_version
  attr(results, "search_fingerprint") <- request_fingerprint
  attr(results, "network_fingerprint") <- search_context$source_fingerprint
  attr(results, "search_context_summary") <- search_context[setdiff(names(search_context),
    c("source_edges", "background_edges"))]
  if (!is.null(output_file)) {
    output_file <- normalizePath(output_file, winslash = "/", mustWork = FALSE)
    dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
    if (isTRUE(resume) && file.exists(output_file)) {
      cached <- readRDS(output_file)
      cache_compatible <- identical(attr(cached, "target_tf"), target_tf) &&
        identical(attr(cached, "adjustment_algorithm"), "minimum_vertex_cut_v1") &&
        identical(attr(cached, "adjustment_beta"), config$beta) &&
        identical(attr(cached, "search_version"), config$search_version) &&
        identical(attr(cached, "search_fingerprint"), request_fingerprint) &&
        isTRUE(all.equal(
          as.numeric(attr(cached, "confounder_confidence_threshold")),
          config$confounder_confidence_threshold
        ))
      if (isTRUE(cache_compatible)) {
        cached_names <- intersect(names(cached), target_genes)
        cached_names <- cached_names[vapply(cached[cached_names], function(x) {
          is.list(x) && identical(x$status, "ok")
        }, logical(1))]
        results[cached_names] <- cached[cached_names]
      }
    }
  }
  pending <- names(results)[vapply(results, is.null, logical(1))]
  if (length(pending)) {
    worker_count <- min(cores, length(pending))
    if (worker_count > 1L) {
      cluster <- parallel::makeCluster(worker_count)
      on.exit(parallel::stopCluster(cluster), add = TRUE)
      workspace_dir <- getwd()
      tfregact_library <- dirname(find.package("TFRegAct"))
      parallel::clusterExport(
        cluster, c("workspace_dir", "config", "tfregact_library", "search_context"), envir = environment()
      )
      parallel::clusterEvalQ(cluster, {
        setwd(workspace_dir)
        .libPaths(c(tfregact_library, .libPaths()))
        library(TFRegAct)
        .tf_stage1_input_worker_search_context <- search_context
        NULL
      })
      batches <- split(pending, ceiling(seq_along(pending) / worker_count))
      checkpoint_batches <- if (checkpoint_count == 0L) {
        integer(0)
      } else {
        unique(pmax(1L, pmin(length(batches), as.integer(round(seq(
          length(batches) / checkpoint_count,
          length(batches),
          length.out = checkpoint_count
        ))))))
      }
      for (batch_index in seq_along(batches)) {
        genes <- batches[[batch_index]]
        fitted <- parallel::parLapplyLB(
          cluster, genes, tf_stage1_input_query_one_adjustment,
          target_tf = target_tf, config = config
        )
        names(fitted) <- genes
        results[genes] <- fitted
        if (!is.null(output_file) && batch_index %in% checkpoint_batches) {
          saveRDS(results, output_file)
        }
      }
    } else {
      checkpoint_genes <- if (checkpoint_count == 0L) {
        integer(0)
      } else {
        unique(pmax(1L, pmin(length(pending), as.integer(round(seq(
          length(pending) / checkpoint_count,
          length(pending),
          length.out = checkpoint_count
        ))))))
      }
      for (gene_index in seq_along(pending)) {
        gene <- pending[[gene_index]]
        results[[gene]] <- tf_stage1_input_query_one_adjustment(
          gene, target_tf, config, search_context = search_context
        )
        if (!is.null(output_file) && gene_index %in% checkpoint_genes) {
          saveRDS(results, output_file)
        }
      }
    }
  }
  attr(results, "target_tf") <- target_tf
  attr(results, "confounder_confidence_threshold") <- config$confounder_confidence_threshold
  attr(results, "search_starts") <- config$search_starts
  attr(results, "search_seed") <- config$search_seed
  attr(results, "max_adjustment_sets") <- config$search_starts
  attr(results, "direct_confounders_only") <- FALSE
  attr(results, "recursive_adjustment_search") <- FALSE
  attr(results, "adjustment_algorithm") <- "minimum_vertex_cut_v1"
  attr(results, "adjustment_beta") <- config$beta
  attr(results, "network_source") <- config$edge_file
  attr(results, "search_version") <- config$search_version
  attr(results, "search_fingerprint") <- request_fingerprint
  attr(results, "network_fingerprint") <- search_context$source_fingerprint
  attr(results, "search_context_summary") <- search_context[setdiff(names(search_context),
    c("source_edges", "background_edges"))]
  if (!is.null(output_file)) saveRDS(results, output_file)
  results
}

#' Build the complete nested Stage 1 input from direct TF-gene edges and Seurat.
build_TF_stage1_screening_input <- function(
  seurat_obj,
  direct_target_edges,
  adjustment_results,
  batch_column = NULL,
  condition_column,
  control_level,
  disease_level,
  assay = "RNA",
  layer = "data",
  Y_exp = NULL,
  libsize = NULL,
  confidence_col = "overall_avg_confidence",
  direction_col = "effect_on_gene_A",
  beta_prior_scale = 1,
  eta = 0.5,
  r_dir = 3,
  batch_prior_scale = 1,
  target_interaction_sd = 0.5,
  predictor_sd_min = 1e-8,
  standardize_predictors = TRUE,
  output_file = NULL,
  summary_file = NULL
) {
  required_edge_columns <- c("target_tf", "target_gene", "effect", "direction", "final_confidence")
  if (!is.data.frame(direct_target_edges) ||
      !all(required_edge_columns %in% names(direct_target_edges))) {
    tf_stage1_input_stop(
      "`direct_target_edges` must contain: %s.",
      paste(required_edge_columns, collapse = ", ")
    )
  }
  target_tf <- unique(as.character(direct_target_edges$target_tf))
  if (length(target_tf) != 1L || !nzchar(target_tf)) {
    tf_stage1_input_stop("Direct target edges must contain exactly one target TF.")
  }
  target_genes <- as.character(direct_target_edges$target_gene)
  if (anyDuplicated(target_genes) || !all(target_genes %in% names(adjustment_results))) {
    tf_stage1_input_stop("Every direct target gene must have one adjustment-set result.")
  }

  result <- stats::setNames(vector("list", length(target_genes)), target_genes)
  for (i in seq_along(target_genes)) {
    target_gene <- target_genes[[i]]
    target_edge <- direct_target_edges[i, , drop = FALSE]
    adjustment <- adjustment_results[[target_gene]]
    result[[target_gene]] <- tryCatch({
      if (!identical(adjustment$status, "ok")) stop(adjustment$error)
      analysis_object <- build_TF_analysis_object_from_seurat(
        seurat_obj = seurat_obj,
        adjustment_input = adjustment,
        target = c(target_tf, target_gene),
        batch = batch_column,
        sample = condition_column,
        Y_exp = Y_exp,
        assay = assay,
        layer = layer,
        libsize = libsize,
        confidence_col = confidence_col,
        direction_col = direction_col
      )
      prepared <- prepare_TF_stage1_screening_stan_data(
        analysis_object = analysis_object,
        target_confidence = target_edge$final_confidence[[1]],
        target_direction = target_edge$direction[[1]],
        beta_prior_scale = beta_prior_scale,
        eta = eta,
        r_dir = r_dir,
        batch_prior_scale = batch_prior_scale,
        target_interaction_sd = target_interaction_sd,
        control_level = control_level,
        disease_level = disease_level,
        predictor_sd_min = predictor_sd_min,
        standardize_predictors = standardize_predictors
      )
      required_adjustment <- adjustment$recommended_adjustment_set$variable
      lost_adjustment <- required_adjustment[toupper(required_adjustment) %in%
        toupper(prepared$removed_zero_variance_tfs)]
      if (length(lost_adjustment)) {
        stop(sprintf("Required adjustment variable(s) have zero variance and cannot be estimated: %s. This axis is not treated as unconfounded.",
                     paste(lost_adjustment, collapse = ", ")))
      }
      prepared$search_audit <- adjustment$search_audit
      prepared$missing_confounders <- analysis_object$missing_confounders
      metrics <- adjustment$filtered_recommended_adjustment_metrics
      metric_index <- match(toupper(prepared$feature_names), toupper(metrics$tf))
      if (anyNA(metric_index)) stop("Failed to map fitted predictors to adjustment-edge metrics.")
      edge_effect <- metrics$effect_on_gene_A[metric_index]
      edge_effect[prepared$target_tf_index] <- target_edge$effect[[1]]
      prepared$target_edge <- target_edge
      prepared$predictor_edges <- data.frame(
        tf = prepared$feature_names,
        target_gene = target_gene,
        effect = edge_effect,
        direction = as.integer(prepared$stan_data$direction),
        confidence = as.numeric(prepared$stan_data$confidence),
        distance_to_gene = metrics$distance_to_gene_A[metric_index],
        is_target_tf = seq_along(prepared$feature_names) == prepared$target_tf_index,
        stringsAsFactors = FALSE
      )
      prepared$adjustment_tf_count <- prepared$stan_data$P - 1L
      prepared$adjustment_sets_evaluated <- adjustment$adjustment_sets_evaluated
      prepared$selected_adjustment_set_size <- adjustment$selected_adjustment_set_size
      prepared
    }, error = function(e) {
      list(
        status = "error", target_tf = target_tf, target_gene = target_gene,
        target_tf_index = NA_integer_, feature_names = character(0),
        cell_names = character(0), batch_levels = character(0),
        use_batch = !is.null(batch_column),
        control_level = control_level, disease_level = disease_level,
        predictor_center = numeric(0), predictor_scale = numeric(0),
        target_tf_expression = numeric(0), removed_zero_variance_tfs = character(0),
        missing_confounders = character(0),
        stan_data = NULL, target_edge = target_edge, predictor_edges = data.frame(),
        adjustment_tf_count = NA_integer_, adjustment_sets_evaluated = NA_integer_,
        selected_adjustment_set_size = NA_integer_, error = conditionMessage(e)
      )
    })
  }
  class(result) <- c("TFStage1ScreeningInputList", "list")
  attr(result, "target_tf") <- target_tf
  ready_entries <- result[vapply(
    result,
    function(entry) is.list(entry) && identical(entry$status, "ready"),
    logical(1)
  )]
  input_use_batch <- length(ready_entries) > 0L &&
    isTRUE(ready_entries[[1]]$use_batch)
  input_has_condition <- length(ready_entries) > 0L &&
    isTRUE(ready_entries[[1]]$condition_model)

  attr(result, "model_version") <- tf_shared_stage2_model_version()
  attr(result, "prior_family") <- "laplace"
  attr(result, "has_condition") <- input_has_condition
  attr(result, "condition_interaction") <- input_has_condition
  attr(result, "stage2_interface_ready") <- TRUE
  attr(result, "directional_prior") <- TRUE
  attr(result, "edge_direction_included") <- TRUE
  attr(result, "direct_confounders_only") <- FALSE
  attr(result, "recursive_adjustment_search") <- FALSE
  attr(result, "adjustment_algorithm") <- attr(adjustment_results, "adjustment_algorithm")
  attr(result, "cell_count") <- ncol(seurat_obj)
  attr(result, "batch_column") <- batch_column
  attr(result, "use_batch") <- input_use_batch
  attr(result, "condition_column") <- condition_column
  attr(result, "confidence_threshold") <- attr(direct_target_edges, "query_summary")$confidence_threshold
  attr(result, "confounder_confidence_threshold") <- attr(adjustment_results, "confounder_confidence_threshold")
  attr(result, "adjustment_search_version") <- attr(adjustment_results, "search_version")
  attr(result, "adjustment_search_fingerprint") <- attr(adjustment_results, "search_fingerprint")
  attr(result, "adjustment_network_fingerprint") <- attr(adjustment_results, "network_fingerprint")
  attr(result, "adjustment_search_context_summary") <- attr(adjustment_results, "search_context_summary")
  attr(result, "max_adjustment_sets") <- attr(adjustment_results, "max_adjustment_sets")
  attr(result, "search_starts") <- attr(adjustment_results, "search_starts")
  attr(result, "search_seed") <- attr(adjustment_results, "search_seed")
  attr(result, "r_dir") <- as.numeric(r_dir)
  attr(result, "target_interaction_sd") <- as.numeric(target_interaction_sd)
  attr(result, "stan_file") <- "TF_stage2_directional_nb_model.stan"

  summary <- do.call(rbind, lapply(result, function(entry) {
    data.frame(
      target_tf = entry$target_tf,
      target_gene = entry$target_gene,
      status = entry$status,
      cells = if (is.null(entry$stan_data)) NA_integer_ else entry$stan_data$N,
      predictors = if (is.null(entry$stan_data)) NA_integer_ else entry$stan_data$P,
      confounders = if (is.null(entry$stan_data)) NA_integer_ else entry$stan_data$P - 1L,
      target_confidence = entry$target_edge$final_confidence[[1]],
      target_direction = entry$target_edge$direction[[1]],
      adjustment_sets_evaluated = entry$adjustment_sets_evaluated,
      selected_adjustment_set_size = entry$selected_adjustment_set_size,
      missing_confounders = paste(entry$missing_confounders, collapse = ","),
      error = if (is.null(entry$error)) NA_character_ else entry$error,
      stringsAsFactors = FALSE
    )
  }))
  rownames(summary) <- NULL
  attr(result, "input_summary") <- summary
  if (!is.null(output_file)) {
    output_file <- normalizePath(output_file, winslash = "/", mustWork = FALSE)
    dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
    saveRDS(result, output_file)
  }
  if (!is.null(summary_file)) {
    summary_file <- normalizePath(summary_file, winslash = "/", mustWork = FALSE)
    dir.create(dirname(summary_file), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(summary, summary_file, row.names = FALSE)
  }
  result
}
