# Compare the independent demo figure summaries with the authors' original R functions.
# Rscript spyrrow_study_figures.R code_root prepared_inputs archive_check new_summary.json
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L, !file.exists(args[4]))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(jsonlite))
# The released scripts contain plotting and private-workspace setup. Evaluate only
# the requested named function assignment, leaving its computations unchanged.
original <- function(script, name) {
  expressions <- parse(file.path(args[1], "R", script))
  chosen <- Filter(function(x) is.call(x) && identical(x[[1]], as.name("<-")) &&
                     identical(x[[2]], as.name(name)) && is.call(x[[3]]) &&
                     identical(x[[3]][[1]], as.name("function")), as.list(expressions))
  stopifnot(length(chosen) == 1)
  eval(chosen[[1]], envir = .GlobalEnv)
}
read_demo <- function(n) readRDS(file.path(args[1], "demo_data", paste0(n, ".rds")))
m <- fread(file.path(args[2], "metadata.tsv.gz"))
r <- read_demo("cell_cell_communication_res")
pairs <- c("CD274.PDCD1", "CXCL12.CXCR4", "LGALS9.HAVCR2")
keys <- unlist(lapply(pairs, function(p) paste(p, c("a2b", "b2a"), sep = "_")))
cell_cell_communication_res <- r[, c("cell1", "cell2", keys)]
rm(r)
gc()
a <- match(cell_cell_communication_res$cell1, m$cell)
b <- match(cell_cell_communication_res$cell2, m$cell)
cell_cell_communication_res$cell_state1 <- m$state[a]
cell_cell_communication_res$cell_state2 <- m$state[b]
cell_cell_communication_res$sample_ID <- m$sample[a]
cell_cell_communication_res$CN_cluster1 <- m$niche[a]
cell_cell_communication_res$CN_cluster2 <- m$niche[b]
cell_cell_communication_res$cell_pair <- paste(m$cell[a], m$cell[b], sep = ":")
sites <- read_demo("tumor_sample_comparison")
cell_cell_communication_res$tumor_site <- sites$Comparison2_tumor_anatomical_site[match(m$sample[a], sites$sample_ID)]
original("Figure 3.r", "aggretrate_sum_sample_CN")
original("Figure 4.r", "aggretrate")
original("Figure 6-7.r", "aggretrate_tumor_site")
comparison <- list()
check <- function(observed, expected) {
  stopifnot(length(observed) == length(expected), all(is.finite(observed)), all(is.finite(expected)))
  max(abs(observed - expected), 0)
}
private3 <- fread(file.path(args[3], "figure3g-private.tsv.gz"))
max3 <- 0
groups3 <- 0
for (sender_name in unique(private3$sender)) {
  tab <- aggretrate_sum_sample_CN(sender_name, "C5_T", "CD274", "PDCD1")
  tab <- as.data.table(unique(tab[, c("sample_ID", "CN_cluster1", "group_sum", "group_count", "group_count_sum")]))
  expected <- private3[private3$sender == sender_name]
  ord <- match(expected$group, paste(tab$sample_ID, tab$CN_cluster1, sep = ":"))
  stopifnot(nrow(tab) == nrow(expected), !anyNA(ord))
  max3 <- max(max3, check(tab$group_sum[ord], expected$intensity), check(tab$group_count[ord], expected$active),
              check(tab$group_count_sum[ord], expected$edges))
  groups3 <- groups3 + nrow(expected)
}
comparison$figure3g <- list(groups = groups3, max_error = max3)
compare4 <- function(file, receiver, select_niches = NULL) {
  data <- fread(file.path(args[3], file))
  if (!is.null(select_niches)) data <- data[data$niche %in% select_niches]
  largest <- 0
  groups <- 0
  for (sender_name in unique(data$sender)) {
    t <- aggretrate(sender_name, receiver, "CXCL12", "CXCR4")
    t <- unique(t[, c("CN_cluster1", "group_mean", "group_prop")])
    expected <- data[data$sender == sender_name]
    ord <- match(expected$niche, t$CN_cluster1)
    stopifnot(!anyNA(ord))
    largest <- max(largest, check(t$group_mean[ord], expected$mean_intensity),
                   check(t$group_prop[ord] / 100, expected$fraction))
    groups <- groups + nrow(expected)
  }
  list(groups = groups, max_error = largest)
}
comparison$figure4d <- compare4("figure4-private.tsv.gz", "C0_Tumor-B", c("CN5", "CN6"))
comparison$figure4e <- compare4("figure4e-private.tsv.gz", "C5_T")
senders <- c("C0_Tumor-B", "C1_PC_IgG", "C2_PC_IgA", "C3_Resting-B", "C4_PC_IgM",
             "C6_TAM_APOE_C1Q", "C7_TAM_SPP1", "C8_Mac_DUSP1", "C9_Mac_CXCL8", "C10_Mac_MT2A",
             "C11_FRC", "C12_HEV", "C13_Endothelial_VWF", "C14_VSMC", "C15_Stromal_CLU",
             "C16_Stressed", "C17_Epithelial", "C18_RBC")
sitecalc <- fread(file.path(args[3], "anatomical-site-summary.tsv"))
mx <- 0
for (pair_key in unique(sitecalc$interaction)) {
  mol <- strsplit(pair_key, ".", fixed = TRUE)[[1]]
  d <- aggretrate_tumor_site(senders, "C5_T", mol[1], mol[2])
  d <- unique(d[, c("tumor_site", "group_mean", "group_prop", "group_count_sum")])
  e <- sitecalc[sitecalc$interaction == pair_key]
  ord <- match(e$site, d$tumor_site)
  stopifnot(!anyNA(ord), nrow(d) == nrow(e))
  mx <- max(mx, check(d$group_mean[ord], e$mean_intensity), check(d$group_prop[ord] / 100, e$fraction),
            check(d$group_count_sum[ord], e$edges))
}
comparison$figure7jk <- list(groups = nrow(sitecalc), max_error = mx)
write_json(comparison, args[4], auto_unbox = TRUE, pretty = TRUE, digits = NA)
