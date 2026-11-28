library(TFRegAct)
ns <- asNamespace("TFRegAct")
cache <- tools::R_user_dir("TFRegAct", "cache")
stopifnot(identical(eval(formals(build_tf_network)$outdir, envir = ns),
                    ns$.tfregact_network_cache_dir()),
          identical(eval(formals(build_tf_network)$source_outdir, envir = ns),
                    file.path(ns$.tfregact_network_cache_dir(), "sources")),
          identical(ns$.tfregact_default_network_file(),
                    file.path(ns$.tfregact_network_cache_dir(), "TF_Full_Map.RData")))
parser <- ns$build_tf_network_parse_args
environment(parser) <- baseenv()
cli <- parser(character())
stopifnot(identical(cli$outdir, ns$.tfregact_network_cache_dir()),
          identical(cli$source_outdir, file.path(cli$outdir, "sources")))

# The annotation reader works from the local gzip cache without shell gzip.
folder <- tempfile("network-annotation-")
dir.create(folder)
path <- file.path(folder, "Homo_sapiens.gene_info.gz")
connection <- gzfile(path, "wt")
writeLines(c("GeneID\tSymbol\tSynonyms\ttype_of_gene",
             "101\tGENE_A\tALIAS_A|ALIAS_B\tprotein-coding",
             "102\tGENE_B\t-\tprotein-coding",
             "103\tRNA_ONLY\tALIAS_RNA\tncRNA"), connection)
close(connection)
maps <- ns$load_gene_symbol_maps("human", folder, use_cache = TRUE)
stopifnot(setequal(maps$id_map$gene_id, c("101", "102")),
          identical(ns$map_gene_values(c("101", "ALIAS_A", "ALIAS_B", "GENE_B"), maps),
                    c("GENE_A", "GENE_A", "GENE_A", "GENE_B")),
          is.na(ns$map_gene_values("RNA_ONLY", maps)))
unlink(folder, recursive = TRUE)
cat("PASS: consistent local network cache and native gzip annotation reader.\n")
