# Compare complete native and original packaged results by cell-pair and column key.
# Rscript spyrrow_study_engines.R native_root original_root new_summary.json
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L, !file.exists(args[3]))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(jsonlite))
n <- fread(file.path(args[1], "run-index.tsv"))
o <- fread(file.path(args[2], "run-index.tsv"))
stopifnot(!anyDuplicated(n$case), !anyDuplicated(o$case), all(o$case %in% n$case))
results <- list()
for (case in o$case) {
  nstatus <- n$status[match(case, n$case)]
  ostatus <- o$status[match(case, o$case)]
  if (nstatus != 0 || ostatus != 0) {
    results[[case]] <- list(native_status = nstatus, original_status = ostatus)
    next
  }
  native <- fread(file.path(args[1], case, "scores.tsv.gz"), check.names = FALSE)
  original <- fread(file.path(args[2], case, "scores.tsv.gz"), check.names = FALSE)
  stopifnot(!anyDuplicated(native$cell_pair), !anyDuplicated(original$cell_pair),
            !anyDuplicated(names(native)), !anyDuplicated(names(original)),
            setequal(native$cell_pair, original$cell_pair), setequal(names(native), names(original)))
  order <- match(native$cell_pair, original$cell_pair)
  columns <- setdiff(names(native), "cell_pair")
  different <- 0
  max_error <- 0
  for (column in columns) {
    a <- native[[column]]
    b <- original[[column]][order]
    stopifnot(all(is.finite(a)), all(is.finite(b)))
    err <- abs(a - b)
    different <- different + sum(err > 1e-12)
    max_error <- max(max_error, err)
  }
  results[[case]] <- list(native_status = 0L, original_status = 0L, pairs = nrow(native),
                          columns = length(columns), fields = length(columns) * nrow(native),
                          mismatches = different, max_abs_difference = max_error)
}
write_json(results, args[3], pretty = TRUE, auto_unbox = TRUE, digits = NA)
