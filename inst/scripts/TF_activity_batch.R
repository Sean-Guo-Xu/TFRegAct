# Source this file, then call TF_activity_batch(). No analysis runs on source().
# Requires TFRegAct >= 0.0.0.9010. The implementation is maintained in the package.
# Input: Seurat object and a TF character vector. Output: named score list.
# output=NULL saves no results; a directory or .rds path saves only this list.

if (!requireNamespace("TFRegAct", quietly = TRUE) ||
    !"TF_activity_batch" %in% getNamespaceExports("TFRegAct")) {
  stop("Install TFRegAct >= 0.0.0.9010 before sourcing this script.", call. = FALSE)
}
TF_activity_batch <- getExportedValue("TFRegAct", "TF_activity_batch")
