# Verify every numeric entry of the paper's archived six-block result using raw counts.
# Rscript spyrrow_study_audit.R demo_data prepared_input_dir new_output_dir
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3, !dir.exists(args[3]))
dir.create(args[3], recursive = TRUE)
read_demo <- function(n) readRDS(file.path(args[1], paste0(n, ".rds")))
count <- read_demo("Lymphoma_count")
published <- read_demo("cell_cell_communication_res")
meta <- fread(file.path(args[2], "metadata.tsv.gz"))
lr <- fread(file.path(args[2], "published-interactions.tsv"))
a <- match(published$cell1, meta$cell)
b <- match(published$cell2, meta$cell)
stopifnot(identical(meta$cell, colnames(count)), !anyNA(a), !anyNA(b))
ramp2 <- fread(file.path(args[2], "ramp2.tsv.gz"))
stopifnot(identical(ramp2$cell, colnames(count)))
count <- rbind(count, Matrix(matrix(ramp2$RAMP2, nrow = 1, dimnames = list("RAMP2", ramp2$cell)), sparse = TRUE))
genes <- unique(c(lr$ligand, lr$receptor))
expression <- as.matrix(t(count[genes, , drop = FALSE]))
p <- make.names(paste(lr$ligand, lr$receptor, sep = ":"))
blocks <- c("a2b", "b2a", "al", "ar", "bl", "br")
metric <- new.env(parent = emptyenv())
for (tag in blocks) metric[[tag]] <- c(fields = 0, observed_nonzero = 0, computed_nonzero = 0,
                                       mismatch_over_1e_12 = 0, max_abs_difference = 0)
check <- function(tag, name, actual, rows) {
  expected <- published[[paste0(name, "_", tag)]][rows]
  stopifnot(length(expected) == length(actual), all(is.finite(expected)), all(is.finite(actual)))
  err <- abs(expected - actual)
  m <- metric[[tag]]
  metric[[tag]] <- c(fields = unname(m[1] + length(err)),
                     observed_nonzero = unname(m[2] + sum(expected != 0)),
                     computed_nonzero = unname(m[3] + sum(actual != 0)),
                     mismatch_over_1e_12 = unname(m[4] + sum(err > 1e-12)),
                     max_abs_difference = unname(max(m[5], err)))
}
# Keep intermediate vectors bounded while checking all rows, including self pairs.
for (start in seq.int(1L, nrow(published), 8192L)) {
  rows <- start:min(start + 8191L, nrow(published))
  aa <- a[rows]
  bb <- b[rows]
  forward <- matrix(0, length(rows), nrow(lr))
  reverse <- forward
  for (k in seq_len(nrow(lr))) {
    l <- lr$ligand[k]
    r <- lr$receptor[k]
    forward[, k] <- sqrt(expression[aa, l] * expression[bb, r])
    reverse[, k] <- sqrt(expression[bb, l] * expression[aa, r])
    check("a2b", p[k], forward[, k], rows)
    check("b2a", p[k], reverse[, k], rows)
  }
  for (l in unique(lr$ligand)) {
    columns <- which(lr$ligand == l)
    check("al", make.names(l), rowSums(forward[, columns, drop = FALSE]), rows)
    check("bl", make.names(l), rowSums(reverse[, columns, drop = FALSE]), rows)
  }
  for (r in unique(lr$receptor)) {
    columns <- which(lr$receptor == r)
    check("ar", make.names(r), rowSums(reverse[, columns, drop = FALSE]), rows)
    check("br", make.names(r), rowSums(forward[, columns, drop = FALSE]), rows)
  }
}
result <- setNames(lapply(blocks, function(k) as.list(metric[[k]])), blocks)
write_json(result, file.path(args[3], "score-audit.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
# Figure 3g counts pool the two stored edge orientations within a specimen and niche.
# Follow the released R script's C5_T denominator and exclusion of no-edge groups.
grp <- paste(meta$sample, meta$niche, sep = ":")
den <- table(grp[meta$state == "C5_T"])
fig3 <- lapply(c("C6_TAM_APOE_C1Q", "C0_Tumor-B"), function(sender) {
  f <- which(meta$state[a] == sender & meta$state[b] == "C5_T" & meta$niche[a] == meta$niche[b])
  r <- which(meta$state[b] == sender & meta$state[a] == "C5_T" & meta$niche[a] == meta$niche[b])
  value <- c(published$CD274.PDCD1_a2b[f], published$CD274.PDCD1_b2a[r])
  subset <- data.table(group = grp[c(a[f], b[r])], niche = meta$niche[c(a[f], b[r])], value = value)
  totals <- subset[, .(edges = .N, active = sum(value > 0), intensity = sum(value)), by = .(group, niche)]
  totals[, receivers := as.integer(den[group])]
  totals[, norm := active / receivers]
  totals[, normalized_intensity := intensity / receivers]
  totals[, sender := sender]
  totals
})
fig3 <- rbindlist(fig3)
fwrite(fig3, file.path(args[3], "figure3g-private.tsv.gz"), sep = "\t")
agg <- fig3[, .(groups = .N, positive_pairs = sum(active), all_pairs = sum(edges),
                kw_statistic = unname(kruskal.test(norm ~ niche)$statistic),
                kw_p = kruskal.test(norm ~ niche)$p.value), by = sender]
fwrite(agg, file.path(args[3], "figure3g-summary.tsv"), sep = "\t")
# Figure 4d's R code includes each edge orientation for a tumor-B receiver.
forward <- which(meta$state[b] == "C0_Tumor-B" & meta$niche[a] == meta$niche[b])
reverse <- which(meta$state[a] == "C0_Tumor-B" & meta$niche[a] == meta$niche[b])
rows <- c(a[forward], b[reverse])
fig4 <- data.table(sender = meta$state[rows], niche = meta$niche[rows],
                   value = c(published$CXCL12.CXCR4_a2b[forward], published$CXCL12.CXCR4_b2a[reverse]))
out4 <- fig4[, .(edges = .N, positive = sum(value > 0), fraction = mean(value > 0),
                 mean_intensity = mean(value)), by = .(sender, niche)]
fwrite(out4, file.path(args[3], "figure4-private.tsv.gz"), sep = "\t")

# Figure 4e extends the same CXCL12-CXCR4 cell-state comparison to T receivers.
senders <- c("C6_TAM_APOE_C1Q", "C11_FRC")
forward <- which(meta$state[b] == "C5_T" & meta$state[a] %in% senders & meta$niche[a] == meta$niche[b])
reverse <- which(meta$state[a] == "C5_T" & meta$state[b] %in% senders & meta$niche[a] == meta$niche[b])
rows <- c(a[forward], b[reverse])
fig4e <- data.table(sender = meta$state[rows], niche = meta$niche[rows],
                    value = c(published$CXCL12.CXCR4_a2b[forward], published$CXCL12.CXCR4_b2a[reverse]))
out4e <- fig4e[, .(edges = .N, positive = sum(value > 0), fraction = mean(value > 0),
                   mean_intensity = mean(value)), by = .(sender, niche)]
fwrite(out4e, file.path(args[3], "figure4e-private.tsv.gz"), sep = "\t")
# Site-level interaction intensities from the 6–7 source figure script.
sites <- read_demo("tumor_sample_comparison")
stopifnot(!anyDuplicated(sites$sample_ID))
site <- sites$Comparison2_tumor_anatomical_site[match(meta$sample, sites$sample_ID)]
senders <- c("C0_Tumor-B", "C1_PC_IgG", "C2_PC_IgA", "C3_Resting-B", "C4_PC_IgM",
             "C6_TAM_APOE_C1Q", "C7_TAM_SPP1", "C8_Mac_DUSP1", "C9_Mac_CXCL8", "C10_Mac_MT2A",
             "C11_FRC", "C12_HEV", "C13_Endothelial_VWF", "C14_VSMC", "C15_Stromal_CLU",
             "C16_Stressed", "C17_Epithelial", "C18_RBC")
forward <- which(meta$state[b] == "C5_T" & meta$state[a] %in% senders & !is.na(site[a]))
reverse <- which(meta$state[a] == "C5_T" & meta$state[b] %in% senders & !is.na(site[a]))
site_tables <- lapply(c("CD274.PDCD1", "LGALS9.HAVCR2"), function(pair) {
  values <- c(published[[paste0(pair, "_a2b")]][forward], published[[paste0(pair, "_b2a")]][reverse])
  table <- data.table(site = site[c(a[forward], a[reverse])], intensity = values)
  summaries <- table[, .(edges = .N, positive = sum(intensity > 0),
                         fraction = mean(intensity > 0), mean_intensity = mean(intensity)), by = site]
  summaries[, interaction := pair]
  summaries
})
fwrite(rbindlist(site_tables), file.path(args[3], "anatomical-site-summary.tsv"), sep = "\t")
