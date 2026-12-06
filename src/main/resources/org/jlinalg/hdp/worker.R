# OmicsMatic client for the installed hdp 0.1.5 package.
args <- commandArgs(trailingOnly = TRUE)
operation <- args[[1]]
products <- args[[2]]
stage <- args[[3]]
worker <- args[[4]]
kv <- args[-seq_len(4)]
opt <- setNames(as.list(kv[seq(2, length(kv), 2)]), kv[seq(1, length(kv), 2)])
options(digits = 17, warn = 1)
settings <- function(key, default) if (is.null(opt[[key]])) default else opt[[key]]
unavailable <- function(msg) {
  writeLines(msg, file.path(stage, "runtime-error.txt"))
  quit(status = 3L)
}
if (!is.null(opt[["r-library"]])) .libPaths(c(opt[["r-library"]], .libPaths()))
if (!requireNamespace("hdp", quietly = TRUE)) unavailable(
  "Install the original hdp 0.1.5 R package and its dependencies for this Rscript, then supply --r-library")
if (as.character(packageVersion("hdp")) != "0.1.5") unavailable("Select an hdp 0.1.5 R library")
suppressPackageStartupMessages(library(hdp))
source(file.path(worker, "model.R"), local = TRUE)
source(file.path(worker, "output.R"), local = TRUE)

run <- function() {
  if (operation == "extract-original") {
    obj <- readRDS(opt$posterior)
    chain_list <- if (is(obj, "hdpSampleMulti")) chains(obj) else if (is(obj, "hdpSampleChain")) list(obj) else obj
    category <- labels_from(opt$categories, "category")
    node <- labels_from(opt$nodes, "node")
  } else {
    data <- fit_chains()
    chain_list <- data$chains
    category <- data$category
    node <- data$node
  }
  check_chains(chain_list, category, node)
  write_tsv(data.frame(category = category), "categories.tsv")
  write_tsv(data.frame(node = node), "node-labels.tsv")
  if (operation != "extract-original") saveRDS(chain_list, file.path(products, "posterior.rds"))
  export_diagnostics(chain_list)
  pkgs <- c("hdp", "Matrix", "clue", "coda", "flexclust", "lsa")
  write_tsv(data.frame(package = c("R", pkgs), version = c(as.character(getRversion()),
      vapply(pkgs, function(p) as.character(packageVersion(p)), character(1)))), "runtime.tsv")
  # Fingerprint the installed R database and native library; different builds can share a version.
  runtime <- list.files(find.package("hdp"), recursive = TRUE, full.names = TRUE)
  runtime <- runtime[grepl("/(libs|R)/", runtime)]
  write_tsv(data.frame(file = substring(runtime, nchar(find.package("hdp")) + 2),
      md5 = unname(tools::md5sum(runtime))), "installed-hdp-files.tsv")
  if (operation == "sample-original") return(invisible(NULL))
  model <- if (length(chain_list) == 1) chain_list[[1]] else hdp_multi_chain(chain_list)
  extracted <- hdp_extract_components(model, cos.merge = scalar("cos-merge", 0.9, 0, 1, TRUE),
                                      min.sample = integer_opt("min-sample", 1))
  export_components(extracted, category, node)
}
notices <- character()
tryCatch(withCallingHandlers(run(), warning = function(w) {
  msg <- gsub("[\r\n]+", " ", conditionMessage(w))
  if (!msg %in% notices) {
    cat(msg, "\n", file = file.path(stage, "runtime-warnings.txt"), append = TRUE, sep = "")
    notices <<- c(notices, msg)
  }
  invokeRestart("muffleWarning")
}), error = function(e) {
  msg <- conditionMessage(e)
  writeLines(msg, file.path(stage, "runtime-error.txt"))
  message(msg)
  quit(status = 2L)
})
