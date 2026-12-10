# Regenerate study tables and original ggplot2 layers from public human summary data.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
inputs <- args[1]
marks <- args[2]
out <- args[3]
if (file.exists(out) || !dir.create(out)) stop("Output directory must be new")
options(digits = 17)
write_tsv <- function(x, name) {
    write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
read_tsv <- function(dir, name) {
    read.delim(file.path(dir, name), check.names = FALSE, stringsAsFactors = FALSE)
}
workbook <- function(name, sheet, skip) {
    as.data.frame(readxl::read_excel(file.path(inputs, name), sheet = sheet, skip = skip,
                                    .name_repair = "minimal"))
}
# P073 Figure 3a. Retain the data release, supplementary counts and final plot separately.
dat <- workbook("41588_2024_2019_MOESM6_ESM.xlsx", "Source Data 1", 2)
supp <- workbook("41588_2024_2019_MOESM4_ESM.xlsx", "Supplementary Table 4", 2)
printed <- read_tsv(marks, "p073-figure-counts.tsv")
cells <- unique(printed$cell)
bins <- c("1", "2", "3", "4", ">=5")
stopifnot(nrow(dat) == 11577L, nrow(supp) == 19L, setequal(cells, dat[["Cell type"]]))
genes <- strsplit(dat[["Gene ID"]], ",", fixed = TRUE)
expanded <- data.frame(cell = rep(dat[["Cell type"]], lengths(genes)), gene = trimws(unlist(genes)))
stopifnot(!anyNA(expanded), all(nzchar(expanded$gene)))
counts_per_gene <- aggregate(list(n = rep(1L, nrow(expanded))), expanded, sum)
counts_per_gene$category <- bins[pmin(counts_per_gene$n, 5)]
wb_counts <- as.data.frame(table(factor(counts_per_gene$cell, cells),
                                 factor(counts_per_gene$category, bins)), stringsAsFactors = FALSE)
names(wb_counts) <- c("cell", "category", "workbook_count")
comparison <- merge(printed, wb_counts, by = c("cell", "category"), sort = FALSE)
comparison$supplement_total <- supp$Number[match(comparison$cell, supp[["Cell type"]])]
comparison$workbook_total <- as.integer(table(counts_per_gene$cell)[comparison$cell])
stopifnot(nrow(comparison) == 95L, !anyNA(comparison))
write_tsv(comparison, "p073-source-comparison.tsv")

# Figure 3a geometry uses position fill and a second axis normalized by max(sGenes) * 1.10.
# Repeat category counts solely to exercise the authors' count statistic.
fill_colors <- c("lightblue", "lightblue1", "lightblue2", "lightblue3", "lightblue4")
write_layers <- function(prefix, df) {
    df$cell <- factor(df$cell, levels = cells)
    df$category <- factor(df$category, levels = bins)
    observations <- df[rep(seq_len(nrow(df)), df$count), c("cell", "category")]
    pt <- aggregate(count ~ cell, data = df, sum)
    pt$normalized <- pt$count / (max(pt$count) * 1.10)
    write_tsv(observations, paste0(prefix, "-observations.tsv"))
    pt$marker <- "sGenes"
    write_tsv(pt, paste0(prefix, "-points.tsv"))
    spec <- data.frame(geom = c("bar", "point"), input = paste0(prefix, c("-observations.tsv", "-points.tsv")),
                       x = "cell", y = c("", "normalized"), colour = c("", "marker"), fill = c("category", ""),
                       group = "", position = c("fill", ""))
    write_tsv(spec, paste0(prefix, "-spec.tsv"))
    plot <- ggplot() + geom_bar(data = observations, aes(cell, fill = category), position = "fill") +
        geom_point(data = pt, aes(cell, normalized), colour = "red2") +
        scale_y_continuous(sec.axis = sec_axis(~ . * (max(pt$count) * 1.10),
            name = "Number of sGenes", breaks = seq(0, 1500, by = 300))) +
        scale_x_discrete(limits = cells) + scale_fill_manual(values = setNames(fill_colors, bins))
    layers <- ggplot_build(plot)$data
    as_hex <- function(colors) apply(grDevices::col2rgb(colors), 2, function(c) sprintf("#%02X%02X%02X", c[1], c[2], c[3]))
    layers[[1]]$fill_hex <- as_hex(layers[[1]]$fill)
    layers[[2]]$colour_hex <- as_hex(layers[[2]]$colour)
    write_tsv(layers[[1]][c("x", "group", "count", "y", "ymin", "ymax", "xmin", "xmax", "fill_hex")],
              paste0(prefix, "-bar-reference.tsv"))
    write_tsv(layers[[2]][c("x", "group", "y", "colour_hex")], paste0(prefix, "-point-reference.tsv"))
}
write_layers("p073-figure", printed)
write_layers("p073-workbook", transform(comparison, count = workbook_count))

# P114 Extended Data Figure 7. Ensembl gene ID with the reference version suffix removed.
meta <- read_tsv(inputs, "gene_assoc_META.txt")
risk <- workbook("41588_2026_2732_MOESM4_ESM.xlsx", "ST15", 1)
risk <- risk[!is.na(risk[["Gene ID"]]), c("Gene ID", "Rare CNV type")]
ref <- read.delim(gzfile(file.path(inputs, "gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz")),
                  stringsAsFactors = FALSE, na.strings = c("NA", "."))
key <- function(kind, id) paste(kind, id, sep = "/")
map <- c(Deletion = "del", Duplication = "dup")
risk_key <- key(unname(map[risk[["Rare CNV type"]]]), risk[["Gene ID"]])
meta_key <- key(meta$META_CNV_type, meta$META_GENE)
ref_id <- sub("\\..*$", "", ref$gene_id)
stopifnot(nrow(meta) == 3413L, nrow(risk) == 155L, !anyDuplicated(meta_key),
          !anyDuplicated(ref_id), all(risk_key %in% meta_key))
cnv <- data.frame(cnv = factor(meta$META_CNV_type, c("del","dup")),
                  group = factor(ifelse(meta_key %in% risk_key, "risk", "nonrisk"), c("nonrisk","risk")),
                  gene_id = meta$META_GENE, pLI = ref$pLI[match(meta$META_GENE, ref_id)])
write_tsv(cnv, "p114-constraint.tsv")
finite <- cnv[is.finite(cnv$pLI), ]
definition <- read_tsv(marks, "p114-figure-hinges.tsv")
rows <- vector("list", nrow(definition))
for (i in seq_len(nrow(definition))) {
    v <- definition[i, ]
    tested <- cnv[cnv$cnv == v$cnv & cnv$group == v$group, ]
    z <- tested$pLI[is.finite(tested$pLI)]
    stat <- quantile(z, c(0.25, 0.5, 0.75), names = FALSE, type = 7)
    qspread <- stat[3] - stat[1]
    far <- z < stat[1]-1.5*qspread | z > stat[3]+1.5*qspread
    rows[[i]] <- data.frame(v, tested = nrow(tested), finite = length(z), missing = nrow(tested)-length(z),
                            mean = mean(z), lower = stat[1], middle = stat[2], upper = stat[3],
                            ymin = min(z[!far]), ymax = max(z[!far]), outliers = sum(far),
                            upper_error_px = (stat[3]-v$upper_from_image)*(v$zero_px-v$one_px))
}
hinges <- do.call(rbind, rows)
write_tsv(hinges, "p114-hinge-comparison.tsv")
stopifnot(all(abs(hinges$upper_error_px) < 2))
plot <- ggplot(cnv, aes(group, pLI)) + geom_boxplot() + facet_wrap(~cnv)
box <- suppressWarnings(ggplot_build(plot)$data[[1]])
write_tsv(box[c("PANEL","group","x","xmin","xmax","ymin","lower","middle","upper","ymax","notchlower","notchupper")],
          "p114-ggplot-reference.tsv")
outliers <- do.call(rbind, lapply(seq_len(nrow(box)), function(i) {
    data.frame(layer_row = rep.int(i, length(box$outliers[[i]])), outlier_index = seq_along(box$outliers[[i]]),
               value = box$outliers[[i]])
}))
write_tsv(outliers, "p114-outlier-reference.tsv")

tests <- list()
for (kind in c("del", "dup")) {
    announced <- if (kind == "del") 0.0025 else 1.1e-5
    for (universe in c("type-specific", "all-tested-rows")) {
        same_kind <- cnv$cnv == kind
        d <- cnv
        d$at_risk <- d$group == "risk" & same_kind
        if (universe == "type-specific") d <- d[same_kind, ]
        z <- d[is.finite(d$pLI), ]
        tests[[length(tests)+1L]] <- data.frame(
            cnv = kind, universe = universe, total_nonrisk = sum(!d$at_risk),
            total_risk = sum(d$at_risk), observed_nonrisk = sum(!z$at_risk), observed_risk = sum(z$at_risk),
            paper_P = announced, student_pooled = t.test(pLI ~ at_risk, z, var.equal = TRUE)$p.value,
            welch = t.test(pLI ~ at_risk, z)$p.value,
            rank_sum_corrected = wilcox.test(pLI ~ at_risk, z, exact = FALSE, correct = TRUE)$p.value,
            rank_sum_uncorrected = wilcox.test(pLI ~ at_risk, z, exact = FALSE, correct = FALSE)$p.value)
    }
}
test_table <- do.call(rbind, tests)
write_tsv(test_table, "p114-test-comparison.tsv")
matched <- subset(test_table, universe == "type-specific")
stopifnot(all(signif(matched$rank_sum_corrected, 2) == matched$paper_P),
          all(signif(matched$student_pooled, 2) != matched$paper_P))
one <- comparison[comparison$category == "1", ]
receipt <- list(
    versions = list(R = R.version.string, ggplot2 = as.character(packageVersion("ggplot2")),
                    readxl = as.character(packageVersion("readxl"))),
    P073 = list(source_data_rows = nrow(dat), split_cell_gene_rows = nrow(expanded),
                distinct_workbook_cell_genes = nrow(counts_per_gene), supplement_total = sum(one$supplement_total),
                figure_total = sum(one$total), cell_types = nrow(one), decoded_bins = nrow(comparison),
                workbook_equals_figure_totals = sum(one$workbook_total == one$total),
                workbook_equals_supplement_totals = sum(one$workbook_total == one$supplement_total),
                supplement_equals_figure_totals = sum(one$supplement_total == one$total),
                workbook_equals_figure_bin_counts = sum(comparison$count == comparison$workbook_count),
                maximum_cell_count_difference = max(abs(one$workbook_total - one$total))),
    P114 = list(published_gene_CNV_rows = nrow(meta), unique_gene_ids = length(unique(meta$META_GENE)),
                finite_pLI = nrow(finite), unavailable_pLI = nrow(cnv)-nrow(finite),
                risk_rows = nrow(risk), gnomad_genes = nrow(ref),
                max_upper_hinge_deviation_pixels = max(abs(hinges$upper_error_px)),
                upper_hinges_within_two_pixels = sum(abs(hinges$upper_error_px) < 2),
                displayed_P_values_match_rank_sum_to_printed_precision = TRUE,
                student_p_values_match_printed = FALSE))
jsonlite::write_json(receipt, file.path(out, "source-comparison.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
