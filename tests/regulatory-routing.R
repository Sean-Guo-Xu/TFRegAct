library(TFRegAct)
ns <- asNamespace('TFRegAct')
expect_error <- function(expr, pattern) {
  e <- tryCatch({force(expr); NULL}, error = identity)
  stopifnot(inherits(e, 'error'), grepl(pattern, conditionMessage(e)))
}
for (type in c('single_cell', 'bulk')) for (condition in c(FALSE, TRUE)) {
  for (sample_column in list(NULL, 'donor')) for (requested in c('no_interaction', 'target_interaction')) {
    observed <- ns$tf_regulatory_stage2_route(type, if (condition) 'group' else NULL,
      requested, sample_column = sample_column)
    expected <- if (!condition) 'no_interaction' else if (type == 'single_cell') {
      if (is.null(sample_column)) 'target_interaction' else 'hierarchical'
    } else requested
    stopifnot(identical(observed, expected))
  }
}
set.seed(11)
counts <- matrix(rpois(3 * 40, 5), 3, dimnames = list(c('T','V','Y'), paste0('c', 1:40)))
obj <- SeuratObject::CreateSeuratObject(counts)
obj$donor <- rep(paste0('s', 1:4), each = 10)
obj$group <- rep(c('Normal','AAA'), each = 20)
input <- create_TF_computation_input(obj, 'T', 'Y', data_type = 'single_cell',
  sample_column = 'donor', condition_column = 'group')
values <- ns$tf_computation_input_values(input)
stopifnot(values$data_type == 'single_cell', values$sample_column == 'donor')
cell_input <- create_TF_computation_input(obj, 'T', 'Y', data_type = 'single_cell',
  condition_column = 'group')
stopifnot(is.null(ns$tf_computation_input_values(cell_input)$sample_column))
bulk <- create_TF_computation_input(obj, 'T', 'Y', data_type = 'bulk', condition_column = NULL)
stopifnot(is.null(ns$tf_computation_input_values(bulk)$condition_column))
expect_error(create_TF_computation_input(obj, 'T', data_type = 'invalid'), 'arg')
expect_error(create_TF_computation_input(obj, 'T', sample_column = 'missing'), 'not found')
x <- matrix(rnorm(80), 2, dimnames = list(c('T','V'), colnames(obj)))
a <- ns$create_TF_analysis_object(x, batch = NULL, sample = obj$group,
  target = c('T','Y'), libsize = colSums(counts), confidence = c(4,5),
  direction = c('activation','unknown'), Y_exp = counts['Y',])
draws <- matrix(rnorm(200), 100, dimnames = list(NULL,c('beta[1]','beta[2]')))
stage1_data <- ns$tf_prepare_stan_data(a, 1.8, 0.7, 4, 1, 10, 'Normal', 'AAA')
fake <- list(fit = list(draws = function(...) draws), feature_names = c('T','V'),
  stan_data = stage1_data)
d <- ns$tf_prepare_stage2_stan_data(a, fake, NULL, NULL, NULL, 'Normal','AAA',1,10,
  target_interaction = TRUE)
design <- ns$tf_hierarchical_sample_design(d, obj[[]], 'donor')
shuffled <- ns$tf_hierarchical_sample_design(d, obj[[]][40:1,], 'donor')
stopifnot(identical(design, shuffled), design$S == 4L,
  identical(d$X, t(x)), identical(d$confidence, stage1_data$confidence),
  identical(d$direction, as.integer(stage1_data$direction)), d$gamma == 1.8,
  d$eta == 0.7, d$r_dir == 4,
  isTRUE(all.equal(d$beta_init, unname(colMeans(draws)))),
  identical(d$beta_prior_mean, attr(d, "stage2_prior")$beta_prior_mean),
  identical(d$beta_prior_sd, attr(d, "stage2_prior")$beta_prior_sd))
expect_error(ns$tf_hierarchical_sample_design(d, obj[[]], NULL), 'requires')
bad <- obj[[]]; bad$donor[21] <- 's1'
expect_error(ns$tf_hierarchical_sample_design(d, bad, 'donor'), 'multiple conditions')
bad <- obj[[]]; bad$donor[bad$group == 'Normal'] <- 's1'
expect_error(ns$tf_hierarchical_sample_design(d, bad, 'donor'), 'two biological samples')
bad_d <- d; bad_d$X[1:10, 1] <- 0
expect_error(ns$tf_hierarchical_sample_design(bad_d, obj[[]], 'donor'), 'variation')
expect_error(ns$tf_hierarchical_sample_design(d, obj[[]][-1,], 'donor'), 'align')
# Exercise public dispatch without resampling: real object construction and
# preflight, with expensive graph/model operations replaced in a private scope.
scope <- new.env(parent = ns)
scope$graph_calls <- 0L
scope$find_adjustment_dagitty <- function(...) {
  scope$graph_calls <- scope$graph_calls + 1L
  scope$last_cycle_policy <- list(...)$cycle_policy
  list()
}
scope$build_TF_analysis_object_from_seurat <- function(..., sample = NULL) {
  value <- a
  if (is.null(sample)) value$sample <- NULL
  value
}
scope$run_TF_directional_model <- function(analysis_object, ...) {
  scope$stage1_expr <- analysis_object$expr
  fake
}
scope$filter_TF_analysis_object_by_beta_ci <- function(..., analysis_object) analysis_object
for (route in c('hierarchical', 'no_interaction', 'target_interaction')) {
  name <- switch(route, hierarchical = 'run_TF_stage2_hierarchical_model',
    no_interaction = 'run_TF_stage2_directional_model',
    target_interaction = 'run_TF_stage2_target_interaction_model')
  scope[[name]] <- local({ selected <- route; function(analysis_object, ...) {
    scope$last_route <- selected
    scope$stage2_expr <- analysis_object$expr
    fake
  }})
}
pipeline <- TF_regulatory_direction_computation
environment(pipeline) <- scope
for (type in c('single_cell','bulk')) for (condition in c(FALSE,TRUE)) {
  for (sample_column in list(NULL, 'donor')) for (requested in c('no_interaction','target_interaction')) {
    input_case <- create_TF_computation_input(obj, 'T','Y', data_type = type,
      sample_column = sample_column,
      condition_column = if (condition) 'group' else NULL)
    cycle_policy <- if (condition) "project" else "error"
    result <- pipeline(input = input_case, stage2_model = requested,
                       adjustment_cycle_policy = cycle_policy)
    expected <- if (!condition) 'no_interaction' else if (type == 'single_cell') {
      if (is.null(sample_column)) 'target_interaction' else 'hierarchical'
    } else requested
    stopifnot(scope$last_route == expected, result$stage2_model == expected,
      result$direction_summary$data_type == type,
      nrow(result$direction_summary) == 1L,
      identical(scope$last_cycle_policy, cycle_policy))
    auto <- expected != 'no_interaction'
    expected_x <- if (auto) x - rowMeans(x) else x
    stopifnot(identical(result$center_tf, auto),
      identical(result$direction_summary$center_tf, auto),
      identical(result$tf_centers, if (auto) rowMeans(x) else NULL),
      identical(scope$stage1_expr, expected_x), identical(scope$stage2_expr, expected_x))
    expected_level <- if (!condition) NULL else if (type == 'bulk') 'bulk' else {
      if (is.null(sample_column)) 'cell' else 'sample'
    }
    stopifnot(identical(result$condition_comparison_level, expected_level),
      identical(result$direction_summary$condition_comparison_level,
        if (is.null(expected_level)) NA_character_ else expected_level))
  }
}
default_result <- pipeline(input = input)
stopifnot(identical(scope$last_cycle_policy, "project"),
  identical(default_result$stage2_model, 'hierarchical'))
# Omitting the biological-sample option must support an object without any
# donor metadata, and automatically estimate delta with the cell-level model.
no_donor <- obj
no_donor$donor <- NULL
direct_cell <- pipeline(target_tf = 'T', target_gene = 'Y', seurat_obj = no_donor,
  condition_column = 'group')
stopifnot(identical(scope$last_route, 'target_interaction'),
  identical(direct_cell$stage2_model, 'target_interaction'),
  identical(direct_cell$condition_comparison_level, 'cell'),
  is.null(direct_cell$sample_column))
input_cell <- pipeline(input = cell_input)
stopifnot(identical(input_cell$stage2_model, direct_cell$stage2_model),
  identical(input_cell$condition_comparison_level, 'cell'))
# Pooled TF means across the two groups, no scaling or changes to the nuisance design.
centered <- input_cell$analysis_object
legacy <- pipeline(input = cell_input, center_tf = FALSE)
forced <- pipeline(input = bulk, center_tf = TRUE)
stopifnot(identical(legacy$analysis_object$expr, x), is.null(legacy$tf_centers),
  identical(legacy$stage2_model, 'target_interaction'),
  identical(forced$analysis_object$expr, x - rowMeans(x)),
  identical(forced$stage2_model, 'no_interaction'),
  identical(input_cell$direction_summary$target_tf_center, unname(rowMeans(x)['T'])),
  isTRUE(all.equal(rowMeans(centered$expr), setNames(c(0,0),rownames(x)))),
  isTRUE(all.equal(apply(centered$expr,1,sd),apply(x,1,sd))))
for (invalid in list(NA, 'yes', 1L, logical(0), c(TRUE, FALSE))) {
  before <- scope$graph_calls
  expect_error(pipeline(input = cell_input, center_tf = invalid), 'center_tf')
  stopifnot(identical(before, scope$graph_calls))
}
centered_data <- ns$tf_prepare_stage2_stan_data(centered, fake,
  control_level='Normal', disease_level='AAA', target_interaction=TRUE)
stopifnot(identical(centered_data$X, t(x - rowMeans(x))),
  centered_data$has_condition == 1L, centered_data$use_target_interaction == 1L,
  all(centered_data$W[,centered_data$condition_w_index] == rep(c(-.5,.5),each=20)),
  all(centered_data$target_condition_centered == rep(c(-.5,.5),each=20)))
for (field in c('Y','W','condition','log_offset','confidence','direction','beta_prior_mean','beta_prior_sd'))
  stopifnot(identical(centered_data[[field]],d[[field]]))
# Filtering removes V. The retained focal TF must keep its Stage 1 mean.
filtered <- ns$filter_TF_analysis_object_by_beta_ci(fake, centered,
  interval=c(0,100), correlation_filter=FALSE, plot_correlation_heatmap=FALSE)
stopifnot(identical(filtered$tf_centers, rowMeans(x)['T']),
  identical(filtered$expr, centered$expr['T',,drop=FALSE]))
# Persisted results must retain which inference unit and route were selected;
# use the same mocked graph/fits, so no MCMC or durable test output is needed.
(function() {
  output_root <- tempfile('tfregact-routing-output-')
  dir.create(output_root)
  output_root <- normalizePath(output_root, winslash='/', mustWork=TRUE)
  stopifnot(startsWith(output_root,
    paste0(normalizePath(tempdir(), winslash='/', mustWork=TRUE), '/')))
  on.exit(unlink(output_root, recursive=TRUE), add=TRUE)
  for (mode in c('cell', 'sample')) {
    args <- list(target_tf='T', target_gene='Y',
      seurat_obj=if (mode=='cell') no_donor else obj,
      condition_column='group', output=file.path(output_root, mode))
    if (mode=='sample') args$sample_column <- 'donor'
    returned <- do.call(pipeline, args)
    saved <- readRDS(file.path(returned$output_dir, 'T_Y_regulatory_result.rds'))
    expected_route <- if (mode=='cell') 'target_interaction' else 'hierarchical'
    expected_sample <- if (mode=='cell') NULL else 'donor'
    stopifnot(identical(saved$data_type, 'single_cell'),
      isTRUE(saved$center_tf), identical(saved$tf_centers, rowMeans(x)),
      identical(saved$tf_centers, returned$tf_centers),
      identical(saved$sample_column, expected_sample),
      identical(saved$stage2_model, expected_route),
      identical(saved$condition_comparison_level, mode),
      identical(saved$direction_summary$condition_comparison_level, mode),
      identical(saved$condition_comparison_level, returned$condition_comparison_level))
  }
})()
# A supplied sample option selects sample-level inference. Invalid options
# must fail before invoking the costly complete-prior adjustment search.
for (bad_sample in list('missing', 'group', '', NA_character_, c('donor', 'group'))) {
  before <- scope$graph_calls
  expect_error(pipeline(target_tf = 'T', target_gene = 'Y', seurat_obj = obj,
    condition_column = 'group', sample_column = bad_sample), 'sample_column')
  stopifnot(identical(scope$graph_calls, before))
}
expect_error(pipeline(input = input, data_type = 'bulk'), 'disagrees')
expect_error(pipeline(input = cell_input, sample_column = 'donor'), 'disagrees')
cat('PASS: default cell delta, explicit sample hierarchy, bulk routes, preflight guards, and Stage 2 priors.\n')
