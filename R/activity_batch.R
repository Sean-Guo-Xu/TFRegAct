# Source this script, then call TF_activity_batch(). Nothing runs on source().
# Input: a Seurat object with raw counts and normalized predictors, with gene
# symbols as feature names. Subset to the intended cell population beforehand.
# Output: list(TF = named_numeric_scores, ...); only successful TFs are included.
# attr(scores, "status") records missing, constant, failed and successful TFs.
# output=NULL saves no results; a directory writes TF_activity_scores.rds;
# an explicit .rds path writes that file. Only this compact list is saved.
# Each completed TF refreshes the file; this is not automatic sampling resume.
# The default condition_column=NULL scores without condition adjustment.
# Other main-function parameters are forwarded through ... unchanged.

.tf_activity_batch_call <- function(arguments) {
  do.call(TF_activity_computation, arguments)
}

#' Score a vector of TFs in one Seurat dataset
#'
#' Calls [TF_activity_computation()] sequentially for TFs present in both the
#' counts and predictor layers. Missing or failed TFs are recorded in the
#' returned list's `status` attribute and do not stop subsequent TFs.
#' @param seurat_obj Seurat object containing raw counts, normalized predictors
#'   and metadata. Feature names must match the prior's gene symbols.
#' @param tfs Nonempty character vector of TF symbols; deduplicated in order.
#' @param output NULL to save no results, a directory to write
#'   `TF_activity_scores.rds`, or an explicit `.rds` file path.
#' @param assay Assay containing counts and normalized predictors. Default RNA.
#' @param layer Normalized predictor layer. Default data.
#' @param condition_column Optional condition metadata column. Default NULL.
#' @param batch_column Optional known technical-batch metadata column. Default
#'   NULL. Passed to the single-TF model; does not guarantee batch-free scores.
#' @param ... Named arguments passed unchanged to [TF_activity_computation()],
#'   including condition levels, confidence thresholds and worker count.
#' @return Invisibly, a named list of finite numeric activity-score vectors.
#'   Each vector is named by cell/sample ID. Attributes include `status`,
#'   `missing_tfs`, `requested_tfs`, `assay` and `layer`.
#' @details Only scores and status attributes are saved, after every TF and at
#'   completion. Full model fits are not saved. A new invocation recomputes TFs
#'   and replaces the score file; it does not resume single-TF sampling.
#'   All successful TFs must return the same cell set. The adjustment-search
#'   network is not restricted to the scoring panel.
#' @export
TF_activity_batch <- function(
  seurat_obj,
  tfs,
  output = NULL,
  assay = "RNA",
  layer = "data",
  condition_column = NULL,
  batch_column = NULL,
  ...
) {
  if (!inherits(seurat_obj, "Seurat")) stop("`seurat_obj` must be a Seurat object.", call. = FALSE)
  if (!is.character(tfs) || !length(tfs) || anyNA(tfs) || any(!nzchar(trimws(tfs)))) {
    stop("`tfs` must be a non-empty character vector without NA/blank names.", call. = FALSE)
  }
  tfs <- unique(trimws(unname(tfs)))
  for (key in c("assay", "layer")) {
    value <- get(key)
    if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value)) {
      stop(sprintf("`%s` must be one non-empty string.", key), call. = FALSE)
    }
  }
  for (key in c("condition_column", "batch_column")) {
    value <- get(key)
    if (!is.null(value) && (!is.character(value) || length(value) != 1L ||
        is.na(value) || !nzchar(value))) {
      stop(sprintf("`%s` must be NULL or one non-empty metadata-column name.", key), call. = FALSE)
    }
    if (!is.null(value) && !value %in% colnames(seurat_obj[[]])) {
      stop(sprintf("%s column was not found in Seurat metadata: %s",
        if (key == "condition_column") "Condition" else "Batch", value), call. = FALSE)
    }
  }
  arguments <- list(...)
  if (length(arguments) && (is.null(names(arguments)) || anyNA(names(arguments)) || any(!nzchar(names(arguments))) ||
      anyDuplicated(names(arguments)))) {
    stop("All arguments in `...` must have unique names.", call. = FALSE)
  }
  conflicts <- intersect(names(arguments), c("target_tf", "input", "data_file"))
  if (length(conflicts)) stop("Use `seurat_obj` and `tfs`; do not supply ",
    paste(conflicts, collapse = ", "), " in `...`.", call. = FALSE)
  unknown <- setdiff(names(arguments), names(formals(TF_activity_computation)))
  if (length(unknown)) stop("Unknown main-function argument(s): ",
    paste(unknown, collapse = ", "), call. = FALSE)
  sd_min <- if (is.null(arguments$predictor_sd_min)) 1e-8 else arguments$predictor_sd_min
  if (!is.numeric(sd_min) || length(sd_min) != 1L || !is.finite(sd_min) || sd_min < 0) {
    stop("`predictor_sd_min` must be one finite nonnegative number.", call. = FALSE)
  }
  if (!assay %in% SeuratObject::Assays(seurat_obj)) {
    stop(sprintf("Assay '%s' was not found.", assay), call. = FALSE)
  }
  layers <- SeuratObject::Layers(seurat_obj[[assay]], search = NA)
  if (!all(c("counts", layer) %in% layers)) {
    stop(sprintf("Assay '%s' needs single 'counts' and '%s' layers. Normalize RNA or join split layers first.",
      assay, layer), call. = FALSE)
  }
  expression <- SeuratObject::GetAssayData(seurat_obj, assay = assay, layer = layer)
  counts <- SeuratObject::GetAssayData(seurat_obj, assay = assay, layer = "counts")
  if (!nrow(expression) || !ncol(expression) || !nrow(counts) || !ncol(counts)) {
    stop("The counts and predictor layers must not be empty; normalize RNA first.", call. = FALSE)
  }
  if (!setequal(colnames(expression), colnames(counts))) {
    stop("Counts and predictor layers must contain the same cell set; prepare one matched Seurat subset first.", call. = FALSE)
  }
  available <- intersect(tfs, intersect(rownames(expression), rownames(counts)))
  missing <- setdiff(tfs, available)
  status <- data.frame(tf = tfs,
    status = ifelse(tfs %in% available, "pending", "missing_feature"),
    reason = ifelse(tfs %in% available, "", "TF absent from counts or predictor-layer feature names."),
    n_scores = 0L, stringsAsFactors = FALSE)
  if (length(missing)) {
    hint <- if (mean(grepl("^ENS[A-Z]*G[0-9]", rownames(expression))) > .8) {
      " The assay appears Ensembl-indexed: map all required genes to symbols before inference."
    } else ""
    warning("Skipping TFs absent from the expression features: ",
      paste(missing, collapse = ", "), ".", hint, call. = FALSE)
  }

  output_file <- NULL
  if (!is.null(output)) {
    if (!is.character(output) || length(output) != 1L || is.na(output) || !nzchar(trimws(output))) {
      stop("`output` must be NULL, a directory, or a .rds file path.", call. = FALSE)
    }
    output <- path.expand(output)
    output_file <- if (!dir.exists(output) && grepl("\\.rds$", output, ignore.case = TRUE)) {
      output
    } else file.path(output, "TF_activity_scores.rds")
    dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(dirname(output_file))) stop("Cannot create the output directory.", call. = FALSE)
    output_file <- normalizePath(output_file, winslash = "/", mustWork = FALSE)
  }
  scores <- stats::setNames(vector("list", 0L), character())
  reference_cells <- NULL
  persist <- function() {
    answer <- scores
    attr(answer, "status") <- status
    attr(answer, "missing_tfs") <- missing
    attr(answer, "requested_tfs") <- tfs
    attr(answer, "assay") <- assay
    attr(answer, "layer") <- layer
    if (!is.null(output_file)) {
      staged <- tempfile(".TF_activity_scores-", tmpdir = dirname(output_file), fileext = ".rds")
      saveRDS(answer, staged)
      if (!file.rename(staged, output_file)) stop(
        "Could not update ", output_file, "; latest scores are in ", staged, call. = FALSE)
    }
    answer
  }
  for (i in seq_along(available)) {
    tf <- available[[i]]
    row <- match(tf, status$tf)
    message(sprintf("[%d/%d] TF: %s", i, length(available), tf))
    tf_expression <- as.numeric(expression[tf, ])
    if (length(tf_expression) < 2L || !all(is.finite(tf_expression)) ||
        !is.finite(stats::sd(tf_expression)) || stats::sd(tf_expression) <= sd_min) {
      status$status[row] <- "no_expression_variance"
      status$reason[row] <- "TF predictors are nonfinite or have no estimable expression variation."
    } else {
      value <- tryCatch({
        fit <- .tf_activity_batch_call(c(list(target_tf = tf, seurat_obj = seurat_obj,
          output = NULL, assay = assay, layer = layer, condition_column = condition_column,
          batch_column = batch_column), arguments))
        activity <- fit$pipeline_result$em_fit$activity_summary
        cells <- colnames(fit$seurat_object)
        if (!is.data.frame(activity) || !all(c("cell", "activity_mean") %in% names(activity)) ||
            !is.numeric(activity$activity_mean) || !length(cells) || anyDuplicated(cells) ||
            anyNA(activity$cell) || anyDuplicated(activity$cell) ||
            !setequal(as.character(activity$cell), cells) ||
            !all(cells %in% colnames(seurat_obj))) {
          stop("Main-function scores or cell identifiers are incomplete/inconsistent.", call. = FALSE)
        }
        value <- stats::setNames(activity$activity_mean[match(cells, activity$cell)], cells)
        if (any(!is.finite(value))) stop("Main-function activity scores contain nonfinite values.", call. = FALSE)
        if (!is.null(reference_cells)) {
          if (!setequal(names(value), reference_cells)) {
            stop("This TF returned a different cell set; use one fixed Seurat subset for the batch.", call. = FALSE)
          }
          value <- value[reference_cells]
        }
        value
      }, error = identity)
      if (exists("fit", inherits = FALSE)) rm(fit)
      if (inherits(value, "error")) {
        status$status[row] <- "error"
        status$reason[row] <- conditionMessage(value)
        message("  Failed; continuing: ", conditionMessage(value))
      } else {
        if (is.null(reference_cells)) reference_cells <- names(value)
        scores[tf] <- list(value)
        status$status[row] <- "scored"
        status$reason[row] <- ""
        status$n_scores[row] <- length(value)
      }
    }
    scores <- persist()
  }
  scores <- persist()
  if (!length(scores)) warning("No TF produced activity scores; inspect attr(scores, 'status').", call. = FALSE)
  invisible(scores)
}
