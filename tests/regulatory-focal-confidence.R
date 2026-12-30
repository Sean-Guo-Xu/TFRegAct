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

# Use the public workflow and real graph search, matching and CI filtering.
# Substitute only the draws so the test can run without CmdStan.
scope <- new.env(parent = ns)
scope$run_TF_directional_model <- scope$run_TF_stage2_directional_model <-
  function(analysis_object, ...) {
    tf <- rownames(analysis_object$expr)
    stan_data <- ns$tf_prepare_stan_data(analysis_object, 1, 0.5, 3, 1, 10)
    draws <- matrix(seq_len(20 * length(tf)) / 100, ncol = length(tf),
                    dimnames = list(NULL, sprintf("beta[%d]", seq_along(tf))))
    list(fit = list(draws = function(...) draws), feature_names = tf, stan_data = stan_data)
  }
reg <- TF_regulatory_direction_computation
environment(reg) <- scope
check_reg <- function(object, prior, expected_missing) {
  path <- tempfile(fileext = ".RData")
  on.exit(unlink(path))
  dagitty_network_bundle <- list(edges = prior)
  save(dagitty_network_bundle, file = path)
  messages <- character()
  result <- withCallingHandlers(reg(
    target_tf = "X", target_gene = "Y", seurat_obj = object,
    condition_column = NULL, network_edge_file = path,
    adjustment_search_cores = 1L, correlation_filter = FALSE
  ), warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  stopifnot(length(messages) == as.integer(length(expected_missing) > 0L),
            setequal(result$analysis_object$missing_confounders, expected_missing),
            setequal(result$filtered_analysis_object$missing_confounders, expected_missing))
  if (length(expected_missing)) {
    stopifnot(grepl("X -> Y", messages, fixed = TRUE),
              all(vapply(expected_missing, grepl, logical(1), x = messages, fixed = TRUE)))
  }
  result
}
intact <- check_reg(obj, edges, character())
more <- rbind(edges, data.frame(tf = c("GONE", "GONE"), target = c("X", "Y"),
  confidence_score = 8, effect = "activation", supporting_databases = "test"))
partial <- check_reg(obj, more, "GONE")
stopifnot(setequal(partial$adjustment$recommended_adjustment_set$variable, c("Z", "GONE")),
          identical(partial$stage1_fit$feature_names, intact$stage1_fit$feature_names),
          identical(partial$stage1_fit$stan_data$confidence, intact$stage1_fit$stan_data$confidence))
only_focal <- check_reg(obj[c("X", "Y"), ], more, c("Z", "GONE"))
stopifnot(identical(only_focal$stage1_fit$feature_names, "X"),
          identical(only_focal$stage2_fit$feature_names, "X"),
          only_focal$stage1_fit$stan_data$confidence == 9)
