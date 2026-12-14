# Exercise the regulatory graph-to-prior path without running Stan.
library(TFRegAct)
ns <- asNamespace("TFRegAct")
edges <- data.frame(tf = c("X", "Z", "Z"), target = c("Y", "X", "Y"),
  confidence_score = c(9, 6, 9), effect = "activation",
  supporting_databases = "test")
counts <- matrix(c(1:6, 6:1, 2:7), nrow = 3L, byrow = TRUE,
  dimnames = list(c("X", "Z", "Y"), paste0("cell", 1:6)))
obj <- SeuratObject::CreateSeuratObject(counts)
SeuratObject::LayerData(obj, assay = "RNA", layer = "data") <- log1p(counts)

# Only Z has two informative paths. Even a zero target-path weight must
# leave the direct X -> Y confidence unchanged.
for (weight in c(2, 0, 1)) {
  adj <- ns$find_adjustment_dagitty("X", "Y", network = edges, beta = weight,
    outdir = tempdir(), write_files = FALSE)
  input <- ns$build_TF_analysis_object_from_seurat(obj, adj, c("X", "Y"), assay = "RNA")
  s1 <- ns$tf_prepare_stan_data(input, gamma = 1, eta = 0.5, r_dir = 3,
    confidence_min = 1, confidence_max = 10)
  expected <- c(X = 9, Z = (weight * 9 + 6) / (weight + 1))
  stopifnot(setequal(rownames(input$expr), names(expected)),
    identical(s1$confidence, unname(expected[rownames(input$expr)])))

  draws <- matrix(seq_len(8) / 10, ncol = 2L,
    dimnames = list(NULL, c("beta[1]", "beta[2]")))
  fit <- list(stan_data = s1, feature_names = rownames(input$expr),
    fit = list(draws = function(...) draws))
  s2 <- ns$tf_prepare_stage2_stan_data(input, fit)
  j <- s2$target_tf_index
  stopifnot(identical(s2$confidence, s1$confidence),
    isTRUE(all.equal(s2$beta_prior_mean[j], 0.2 + 0.4 * 8 / 9)),
    isTRUE(all.equal(s2$beta_prior_variance[j], 0.5 + 1.5 * 8 / 9)))
}
