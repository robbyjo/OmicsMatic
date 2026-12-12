# Compare all six emitted score blocks to the authors' keyed RDS in both orientations.
# Rscript spyrrow_study_compare.R demo_data prepared_inputs run_root output.json
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L, !file.exists(args[4]))
published <- readRDS(file.path(args[1], "cell_cell_communication_res.rds"))
cases <- fread(file.path(args[2], "cases.tsv"))
meta <- fread(file.path(args[2], "metadata.tsv.gz"))
edge_units <- meta$unit[match(published$cell1, meta$cell)]
ref_cols <- setdiff(names(published), c("cell1", "cell2"))
switch_block <- c(a2b = "b2a", b2a = "a2b", al = "bl", ar = "br", bl = "al", br = "ar")
out <- list()
scenario <- fread(file.path(args[3], "run-index.tsv"))
stopifnot(!anyDuplicated(scenario$case), all(scenario$case %in% cases$case))
for (i in seq_len(nrow(scenario))) {
  name <- scenario$case[i]
  unit <- cases$unit[cases$case == name]
  idx <- which(edge_units == unit)
  paper_keys <- rownames(published)[idx]
  paper_nonself <- sum(published$cell1[idx] != published$cell2[idx])
  if (scenario$status[i] != 0) {
    out[[name]] <- list(exit_code = scenario$status[i], paper_nonself = paper_nonself,
                        paper_self = length(idx) - paper_nonself)
    next
  }
  scores <- fread(file.path(args[3], name, "scores.tsv.gz"), check.names = FALSE)
  stopifnot(names(scores)[1] == "cell_pair")
  keys <- tstrsplit(scores$cell_pair, "|", fixed = TRUE)
  stopifnot(length(keys) == 2, !anyDuplicated(scores$cell_pair))
  direct <- match(paste(keys[[1]], keys[[2]], sep = ":"), paper_keys)
  reverse <- match(paste(keys[[2]], keys[[1]], sep = ":"), paper_keys)
  self <- keys[[1]] == keys[[2]]
  stopifnot(!any(!self & !is.na(direct) & !is.na(reverse)))
  flip <- is.na(direct) & !is.na(reverse)
  obs <- idx[ifelse(flip, reverse, direct)]
  shared <- which(!is.na(obs))
  header <- make.names(names(scores)[-1])
  stopifnot(!anyDuplicated(header))
  common <- intersect(header, ref_cols)
  numeric_fields <- length(shared) * length(common)
  error_count <- 0
  peak <- 0
  observed_nonzero <- 0
  computed_nonzero <- 0
  for (tag in common) {
    suffix <- sub(".*_", "", tag)
    flipped <- sub(paste0("_", suffix, "$"), paste0("_", switch_block[[suffix]]), tag)
    actual <- scores[[1L + match(tag, header)]][shared]
    expected <- published[[tag]][obs[shared]]
    inverted <- flip[shared]
    expected[inverted] <- published[[flipped]][obs[shared[inverted]]]
    stopifnot(all(is.finite(actual)), all(is.finite(expected)))
    difference <- abs(actual - expected)
    error_count <- error_count + sum(difference > 1e-12)
    peak <- max(c(peak, difference))
    observed_nonzero <- observed_nonzero + sum(expected != 0)
    computed_nonzero <- computed_nonzero + sum(actual != 0)
  }
  out[[name]] <- list(exit_code = 0L, paper_self = length(idx) - paper_nonself,
                      paper_nonself = paper_nonself, emitted = nrow(scores), shared = length(shared),
                      direction_swaps = sum(flip), emitted_self = sum(self), emitted_only = sum(is.na(obs)), paper_nonself_only = paper_nonself - sum(!self[shared]),
                      paper_self_only = length(idx) - paper_nonself - sum(self[shared]),
                      source_columns_only = setdiff(header, ref_cols), paper_columns_only = setdiff(ref_cols, header),
                      shared_columns = length(common), numeric_fields = numeric_fields,
                      observed_nonzero = observed_nonzero, computed_nonzero = computed_nonzero,
                      mismatch_over_1e_12 = error_count, max_abs_difference = peak)
}
write_json(out, args[4], pretty = TRUE, digits = NA, auto_unbox = TRUE)
