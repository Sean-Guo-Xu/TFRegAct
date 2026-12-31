\name{prepare_TF_adjustment_search_context}
\alias{prepare_TF_adjustment_search_context}
\title{Prepare the Complete Prior for Target-Specific Adjustment Searches}
\usage{
prepare_TF_adjustment_search_context(
  network = NULL,
  edge_file = .tfregact_default_network_file(),
  confounder_confidence_threshold = 5,
  cycle_policy = c("project", "error")
)
}
\arguments{
\item{network}{An optional network bundle or network-builder result containing the complete prior.}
\item{edge_file}{The complete prior network file. It must not be limited to the TFs selected for scoring.}
\item{confounder_confidence_threshold}{Minimum confidence for all background edges, independently of the threshold selecting focal target edges. Defaults to 5.}
\item{cycle_policy}{By default, \code{"project"} projects a cyclic ancestor graph to a working DAG and records every removed edge. Explicit \code{"error"} reports a cyclic axis as unsupported.}
}
\description{
Reads the complete supplied regulatory prior, filters its background edges once,
and records a content signature for repeated per-axis searches. Source TFs are
not restricted to an activity-scoring panel or to an expression-feature list.
}
\details{
Each subsequent TF-to-target query adds only its own accepted focal edge to the
filtered background. Other focal edges below the background threshold are not
added to that query. Acyclic ancestor graphs retain every induced edge.

For cyclic ancestor graphs, \code{"project"} keeps all edges between strongly
connected components. Within each component, it keeps only edges pointing
forward in the node order for that TF-to-target pair. This heuristic may
remove more edges than needed to break all cycles. Each query result records the
removed edges and projection scope. Adjustment certificates apply only to
the resulting working DAG.
}
\value{A reusable search context with the complete prior, filtered background,
provenance, confidence threshold, cycle policy and a content signature.}
\seealso{\code{TF_activity_computation}, \code{build_tf_network}}
