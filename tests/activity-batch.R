# Exercise the exported batch API with real Seurat layers and a substituted
# single-TF worker. No graph search, Stan model or activity sampler is run.
library(TFRegAct)

run_activity_batch_checks <- function() {
  ns <- asNamespace("TFRegAct")
  exported <- getExportedValue("TFRegAct", "TF_activity_batch")
  stopifnot(is.function(exported), "batch_column" %in% names(formals(exported)),
            is.null(formals(exported)$batch_column))
  scope <- new.env(parent = ns)
  worker_batch <- exported
  environment(worker_batch) <- scope
  scope$TF_activity_batch <- worker_batch

  # The former source-only entry remains a compatible alias of the public API.
  candidates <- c(file.path("inst", "scripts", "TF_activity_batch.R"),
                  file.path("..", "inst", "scripts", "TF_activity_batch.R"),
                  system.file("scripts", "TF_activity_batch.R", package = "TFRegAct"))
  candidates <- candidates[nzchar(candidates) & file.exists(candidates)]
  stopifnot(length(candidates) > 0L)
  compatibility <- new.env(parent = ns)
  sys.source(candidates[[1L]], envir = compatibility)
  stopifnot(identical(compatibility$TF_activity_batch, exported),
            identical(environment(getExportedValue("TFRegAct", "TF_activity_batch")), ns))

  expect_error <- function(expr, pattern) {
    failure <- tryCatch({ force(expr); NULL }, error = identity)
    stopifnot(inherits(failure, "error"), grepl(pattern, conditionMessage(failure)))
    invisible(failure)
  }
  capture_warnings <- function(expr) {
    warnings <- character()
    value <- withCallingHandlers(force(expr), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    list(value = value, warnings = warnings)
  }

  cells <- paste0("cell", 1:4)
  counts <- rbind(A = c(1, 2, 3, 4), B = c(2, 4, 1, 3),
                  CONST = rep(3, 4), ERR = c(1, 3, 5, 2),
                  BROKEN = c(3, 2, 4, 1), COUNTSONLY = c(3, 4, 5, 1),
                  TARGET = c(10, 7, 8, 12), HOUSE = c(11, 13, 17, 19))
  colnames(counts) <- cells
  predictors <- rbind(log1p(counts[setdiff(rownames(counts), "COUNTSONLY"), ]),
                       DATAONLY = log1p(c(1, 4, 3, 2)))
  object <- SeuratObject::CreateSeuratObject(
    counts = SeuratObject::CreateAssay5Object(counts = counts, data = predictors))
  object$bucket <- c("keep", "drop", "keep", "drop")
  object$condition <- c("Normal", "Normal", "Disease", "Disease")
  object$batch <- c("batch1", "batch2", "batch1", "batch2")
  stopifnot("COUNTSONLY" %in% rownames(object), "DATAONLY" %in% rownames(object),
            !"DATAONLY" %in% rownames(SeuratObject::LayerData(object, assay = "RNA", layer = "counts")),
            !"COUNTSONLY" %in% rownames(SeuratObject::LayerData(object, assay = "RNA", layer = "data")))

  scope$calls <- list()
  scope$invalid_mode <- "duplicate"
  scope$diverge_cells <- FALSE
  scope$.tf_activity_batch_call <- function(arguments) {
    scope$calls[[length(scope$calls) + 1L]] <- arguments
    stopifnot(length(arguments$target_tf) == 1L, "output" %in% names(arguments),
              is.null(arguments$output), identical(arguments$assay, "RNA"),
              identical(arguments$layer, "data"), "batch_column" %in% names(arguments))
    # A batch TF panel must never become a feature-restricted input dataset.
    stopifnot(all(c("TARGET", "HOUSE") %in% rownames(arguments$seurat_obj)))
    tf <- arguments$target_tf
    if (identical(tf, "ERR")) stop("deliberate graph-adjustment failure", call. = FALSE)
    selected <- colnames(arguments$seurat_obj)
    if (!is.null(arguments$cell_levels)) {
      metadata <- arguments$seurat_obj[[]]
      selected <- selected[metadata[selected, arguments$cell_column] %in% arguments$cell_levels]
    }
    if (identical(tf, "B")) selected <- rev(selected)
    if (isTRUE(scope$diverge_cells) && identical(tf, "B")) selected <- selected[-1L]
    returned <- arguments$seurat_obj[, selected]
    # Independently permute the summary to test matching by cell ID.
    summary_cells <- rev(colnames(returned))
    expected <- stats::setNames(seq_along(cells) / 10 + if (tf == "B") 1 else 0, cells)
    activity <- data.frame(cell = summary_cells,
                            activity_mean = unname(expected[summary_cells]), stringsAsFactors = FALSE)
    if (identical(tf, "BROKEN")) {
      if (scope$invalid_mode == "duplicate") activity$cell[2L] <- activity$cell[1L]
      if (scope$invalid_mode == "nonfinite") activity$activity_mean[1L] <- Inf
      if (scope$invalid_mode == "missing") activity <- activity[-1L, , drop = FALSE]
    }
    list(seurat_object = returned, pipeline_result = list(em_fit = list(activity_summary = activity)))
  }

  initial_directory <- getwd()
  temporary_parent <- normalizePath(tempdir(), winslash = "/", mustWork = TRUE)
  temporary_directory <- tempfile("tf-activity-batch-", tmpdir = temporary_parent)
  dir.create(temporary_directory)
  temporary_directory <- normalizePath(temporary_directory, winslash = "/", mustWork = TRUE)
  stopifnot(identical(dirname(temporary_directory), temporary_parent))
  on.exit({
    setwd(initial_directory)
    stopifnot(identical(dirname(temporary_directory), temporary_parent))
    unlink(temporary_directory, recursive = TRUE)
  }, add = TRUE)
  setwd(temporary_directory)
  files_before <- list.files(all.files = TRUE, recursive = TRUE, no.. = TRUE)
  result <- capture_warnings(scope$TF_activity_batch(object,
    c(" A ", "A", "COUNTSONLY", "DATAONLY", "ABSENT", "CONST", "ERR", "BROKEN", "B"),
    output = NULL, cores = 1L, seed = 71L, target_confidence_threshold = 3))
  scores <- result$value
  status <- attr(scores, "status")
  stopifnot(identical(names(scores), c("A", "B")),
            identical(scores$A, stats::setNames((1:4) / 10, cells)),
            identical(scores$B, stats::setNames((1:4) / 10 + 1, cells)),
            identical(attr(scores, "requested_tfs"),
                      c("A", "COUNTSONLY", "DATAONLY", "ABSENT", "CONST", "ERR", "BROKEN", "B")),
            identical(attr(scores, "missing_tfs"), c("COUNTSONLY", "DATAONLY", "ABSENT")),
            identical(status$status,
                      c("scored", "missing_feature", "missing_feature", "missing_feature",
                        "no_expression_variance", "error", "error", "scored")),
            identical(status$n_scores, c(4L, 0L, 0L, 0L, 0L, 0L, 0L, 4L)),
            identical(status$reason[status$tf == "ERR"], "deliberate graph-adjustment failure"),
            grepl("incomplete/inconsistent", status$reason[status$tf == "BROKEN"]),
            identical(vapply(scope$calls, `[[`, character(1), "target_tf"), c("A", "ERR", "BROKEN", "B")),
            all(vapply(scope$calls, function(a) {
              is.null(a$condition_column) && is.null(a$batch_column) &&
                identical(a$cores, 1L) && identical(a$seed, 71L) &&
                identical(a$target_confidence_threshold, 3)
            }, logical(1))),
            any(grepl("Skipping TFs", result$warnings)),
            identical(list.files(all.files = TRUE, recursive = TRUE, no.. = TRUE), files_before))

  # Let the worker apply a two-cell selector, then align its per-TF permutations.
  subset_scores <- scope$TF_activity_batch(object, c("A", "B"),
    cell_column = "bucket", cell_levels = "keep", condition_column = "condition", batch_column = "batch")
  stopifnot(identical(names(subset_scores$A), cells[c(1L, 3L)]),
            identical(names(subset_scores$B), cells[c(1L, 3L)]),
            identical(unname(subset_scores$A), c(.1, .3)),
            identical(unname(subset_scores$B), c(1.1, 1.3)),
            all(tail(vapply(scope$calls, function(a) {
              identical(a$condition_column, "condition") && identical(a$batch_column, "batch")
            }, logical(1)), 2L)))

  # Batch adjustment is independent of condition adjustment, including when the
  # default condition-free interface is used.
  batch_only <- scope$TF_activity_batch(object, "A", batch_column = "batch")
  last_call <- tail(scope$calls, 1L)[[1L]]
  stopifnot(identical(batch_only$A, scores$A), identical(last_call$batch_column, "batch"),
            is.null(last_call$condition_column))
  scope$diverge_cells <- TRUE
  different_cells <- scope$TF_activity_batch(object, c("A", "B"))
  scope$diverge_cells <- FALSE
  stopifnot(identical(names(different_cells), "A"),
            grepl("different cell set", attr(different_cells, "status")$reason[2L]))
  for (mode in c("nonfinite", "missing")) {
    scope$invalid_mode <- mode
    invalid <- scope$TF_activity_batch(object, c("BROKEN", "A"))
    stopifnot(identical(names(invalid), "A"), attr(invalid, "status")$status[1L] == "error",
              grepl(if (mode == "nonfinite") "nonfinite" else "incomplete/inconsistent",
                    attr(invalid, "status")$reason[1L]))
  }

  # Only the score list is persisted; replacing the same destination must work.
  output_directory <- file.path(temporary_directory, "directory-output")
  directory_scores <- scope$TF_activity_batch(object, c("A", "B"), output = output_directory)
  stopifnot(identical(list.files(output_directory, all.files = TRUE, no.. = TRUE), "TF_activity_scores.rds"),
            identical(readRDS(file.path(output_directory, "TF_activity_scores.rds")), directory_scores))
  overwritten <- scope$TF_activity_batch(object, "B", output = output_directory)
  stopifnot(identical(readRDS(file.path(output_directory, "TF_activity_scores.rds")), overwritten),
            identical(names(overwritten), "B"),
            identical(list.files(output_directory, all.files = TRUE, no.. = TRUE), "TF_activity_scores.rds"))
  output_file <- file.path(temporary_directory, "nested", "only-scores.rds")
  file_scores <- scope$TF_activity_batch(object, c("B", "A"), output = output_file)
  stopifnot(identical(readRDS(output_file), file_scores),
            identical(list.files(dirname(output_file), all.files = TRUE, no.. = TRUE), "only-scores.rds"))
  file_scores <- scope$TF_activity_batch(object, "A", output = output_file)
  stopifnot(identical(readRDS(output_file), file_scores),
            identical(list.files(dirname(output_file), all.files = TRUE, no.. = TRUE), "only-scores.rds"))

  # Feature naming problems and malformed layers are diagnosed before inference.
  ensembl_counts <- counts
  rownames(ensembl_counts) <- sprintf("ENSG%011d", seq_len(nrow(counts)))
  ensembl <- SeuratObject::CreateSeuratObject(counts = SeuratObject::CreateAssay5Object(
    counts = ensembl_counts, data = log1p(ensembl_counts)))
  calls_before <- length(scope$calls)
  missing <- capture_warnings(scope$TF_activity_batch(ensembl, c("A", "B")))
  stopifnot(length(missing$value) == 0L, length(scope$calls) == calls_before,
            all(attr(missing$value, "status")$status == "missing_feature"),
            any(grepl("Ensembl-indexed.*map", missing$warnings)),
            any(grepl("No TF produced", missing$warnings)))
  counts_only <- SeuratObject::CreateSeuratObject(counts = SeuratObject::CreateAssay5Object(counts = counts))
  expect_error(scope$TF_activity_batch(counts_only, "A"), "Normalize RNA|join split layers")
  split_object <- object
  split_object[["RNA"]] <- split(split_object[["RNA"]], f = split_object$bucket)
  expect_error(scope$TF_activity_batch(split_object, "A"), "Normalize RNA|join split layers")
  expect_error(scope$TF_activity_batch(object, "A", target_tf = "B"), "do not supply.*target_tf")
  expect_error(scope$TF_activity_batch(object, "A", unsupported_option = 1), "Unknown main-function")
  expect_error(scope$TF_activity_batch(object, c("A", NA_character_)), "without NA/blank")
  expect_error(scope$TF_activity_batch(object, " "), "without NA/blank")
  expect_error(scope$TF_activity_batch(object, "A", output = TRUE), "directory.*rds")
  metadata_calls_before <- length(scope$calls)
  expect_error(scope$TF_activity_batch(object, "A", batch_column = "not_in_metadata"), "Batch|batch_column")
  expect_error(scope$TF_activity_batch(object, "A", batch_column = c("batch", "bucket")), "batch_column")
  expect_error(scope$TF_activity_batch(object, "A", batch_column = NA_character_), "batch_column")
  expect_error(scope$TF_activity_batch(object, "A", batch_column = ""), "batch_column")
  expect_error(scope$TF_activity_batch(object, "A", condition_column = "not_in_metadata"), "Condition|condition_column")
  expect_error(scope$TF_activity_batch(object, "A", condition_column = c("condition", "bucket")), "condition_column")
  expect_error(scope$TF_activity_batch(object, "A", condition_column = NA_character_), "condition_column")
  expect_error(scope$TF_activity_batch(object, "A", condition_column = ""), "condition_column")
  stopifnot(identical(length(scope$calls), metadata_calls_before))
  invisible(TRUE)
}

stopifnot(isTRUE(run_activity_batch_checks()))
cat("Activity batch checks passed without graph search or model fitting.\n")
