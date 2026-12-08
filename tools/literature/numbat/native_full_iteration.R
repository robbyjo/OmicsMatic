# Fit-independent re-evaluation of all posterior summaries from one real original
# Numbat 1.4.2 iteration. Never export the cell-level files from the approved host.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, as.character(packageVersion("numbat")) == "1.4.2")
source_dir <- normalizePath(args[[1]])
dest <- normalizePath(args[[2]])
read <- function(name) data.table::fread(file.path(source_dir, name), sep = "\t",
                                         na.strings = "NA", data.table = FALSE)
write_full <- function(data, name) {
  tbl <- as.data.frame(data)
  for (k in names(tbl)) {
    if (is.numeric(tbl[[k]])) {
      v <- tbl[[k]]
      tbl[[k]] <- ifelse(is.na(v), "NA", sprintf("%.17g", v))
    }
  }
  write.table(tbl, file.path(dest, name), sep = "\t", quote = FALSE, na = "NA", row.names = FALSE)
}
suppressPackageStartupMessages(library(numbat))
tree <- readRDS(file.path(source_dir, "tree_final_1.rds"))
exp <- read("exp_post_1.tsv")
allele <- read("allele_post_1.tsv")
segs <- read("segs_consensus_1.tsv")
nodes <- igraph::as_data_frame(tree, what = "vertices")
write_full(unique(nodes[, c("clone", "GT", "compartment")]), "tree-genotypes.tsv")
joint <- numbat:::get_joint_post(exp, allele, segs)
clones <- numbat:::get_clone_post(tree, exp, allele)
write_full(joint, "original-joint-recomputed.tsv")
write_full(clones, "original-clones-recomputed.tsv")
genotype <- c("l11","l20","l10","l21","l31","l22","l00")
priors <- paste0("prior_", c("loh","amp","del","bamp","bdel"))
for (kind in c("paired","combined")) {
  fields <- if (kind == "paired") c(paste0(genotype,"_x"),paste0(genotype,"_y")) else genotype
  write_full(joint[, c("cell","seg",fields,priors)], paste0(kind, "-input.tsv"))
}
evidence <- c("cell", "seg", "cnv_state", "Z_cnv", "Z_n")
write_full(exp[, evidence], "expression-input.tsv")
write_full(allele[, evidence], "allele-input.tsv")
write_full(data.frame(nodes=nrow(nodes), expression_rows=nrow(exp), allele_rows=nrow(allele),
                      segments=length(unique(joint$seg)), cells=nrow(clones)), "dimensions.tsv")

# Isolate the saved subnormal prior. The published TSV is kept untouched. On
# this input and runtime, fwrite serializes a subnormal x as (DBL_MIN + x)/2.
saved <- read("joint_post_1.tsv")
a <- saved[saved$seg == "10a",]
printed <- unique(a$prior_amp)
stopifnot(length(printed) == 1L, printed > 0, printed < .Machine$double.xmin)
candidate <- 2 * printed - .Machine$double.xmin
lik <- pmax(a$l21, a$l31) + log1p(exp(-abs(a$l21-a$l31)))
independent <- 4 * exp(a$Z_amp-lik)
written <- file.path(dest, "writer-control.tsv")
data.table::fwrite(data.frame(candidate=candidate), written)
reloaded <- data.table::fread(written)$candidate
stopifnot(reloaded == printed, max(abs(independent-candidate)) < 1e-320)
write_full(data.frame(rows=nrow(a), saved_prior=printed, candidate_subnormal=candidate,
                      minimum_inferred_from_saved_evidence=min(independent),
                      maximum_inferred_from_saved_evidence=max(independent),
                      largest_difference_from_independent_estimates=max(abs(independent-candidate)),
                      fwrite_reloaded=reloaded, data_table_version=as.character(packageVersion("data.table"))),
           "serialization-control.tsv")
