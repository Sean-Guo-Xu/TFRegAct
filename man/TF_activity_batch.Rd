\name{TF_activity_batch}
\alias{TF_activity_batch}
\title{Score a Vector of TFs in One Seurat Dataset}
\usage{
TF_activity_batch(
  seurat_obj, tfs, output = NULL, assay = "RNA", layer = "data",
  condition_column = NULL, batch_column = NULL, ...
)
}
\arguments{
\item{seurat_obj}{Seurat object with raw counts, normalized predictors and
metadata. Feature names must match the gene symbols used by the prior.}
\item{tfs}{Nonempty character vector of TF symbols. Names are trimmed and
deduplicated, preserving order.}
\item{output}{\code{NULL} to save no results, a directory to write
\file{TF_activity_scores.rds}, or an explicit \file{.rds} file path.}
\item{assay}{Assay containing raw counts and predictors. Default \code{"RNA"}.}
\item{layer}{Normalized predictor layer. Default \code{"data"}.}
\item{condition_column}{Optional condition metadata column. Default \code{NULL}.
Supply control and disease levels through \code{...} when using a condition.}
\item{batch_column}{Optional known technical-batch metadata column. Default
\code{NULL}. Passed to the single-TF model's batch terms; this does not
guarantee batch-free activity scores.}
\item{...}{Named arguments passed unchanged to \code{TF_activity_computation},
including confidence thresholds, cell subsetting, worker count and a shared
full-prior adjustment-search context. Do not supply \code{target_tf},
\code{input} or \code{data_file}.}
}
\value{Invisibly, a named list of successful numeric activity-score vectors,
each named by cell/sample ID. All values are finite and all successful TFs
share the same cell set. Attributes \code{status}, \code{missing_tfs},
\code{requested_tfs}, \code{assay} and \code{layer} describe the run.
The status data frame has columns \code{tf}, \code{status}, \code{reason} and
\code{n_scores}; status values are \code{pending}, \code{missing_feature},
\code{no_expression_variance}, \code{error} and \code{scored}.}
\description{Runs the single-TF activity model sequentially for a TF vector.
Missing or failed TFs are reported without stopping subsequent TFs.}
\details{
Requested TFs are intersected with features in both counts and predictor layers
before fitting. Both layers must be nonempty and contain the same cell set.
Normalize RNA and join split layers before calling this function. Resolve gene
identifier mappings explicitly; the wrapper does not map Ensembl identifiers.
The input dataset and full adjustment-search graph are not truncated to the
scoring TF panel.

Only successful scores enter the list. Missing, constant or failed TFs remain
in the status attribute and are not represented by zero scores. Scores are
aligned by the cells actually returned by the single-TF model after subsetting.

When \code{output} is supplied, only the compact list and its attributes are
saved, after every TF and at completion. Full fits and per-TF sampling
checkpoints are not saved. A new invocation recomputes scores and replaces the
file; automatic sampling resume is not provided. \code{output = NULL} saves no
result files; the underlying model may use temporary working files.

Both condition and batch adjustment are disabled by default in this wrapper.
Provide the relevant metadata columns explicitly when needed.
}
\examples{
\dontrun{
scores <- TF_activity_batch(
  seurat_obj = endothelial_cells,
  tfs = c("KLF2", "ERG", "SMAD3"),
  output = NULL,
  batch_column = NULL,
  cores = 4
)
scores[["KLF2"]]
attr(scores, "status")
}
}
