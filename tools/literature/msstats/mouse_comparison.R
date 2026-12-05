# Rscript mouse_comparison.R STUDY_WORKDIR AGGREGATE_JSON JAR
# Compare the final native independent control and the complete paired
# 4.8.7 fit to the historical statistics deposited by the original authors.
a <- commandArgs(TRUE)
stopifnot(length(a) == 3L)
jar <- normalizePath(a[3L], mustWork = TRUE)
setwd(a[1L])
library(MSstats)
paired_dir <- "direct/mouse-paired"
independent_dir <- "direct/mouse-independent-control"
old <- function(suffix) read.csv(file.path("originals/quant_stats",
    paste0("Meierhofer2016_MaxQuant_", suffix, "_byMSstats.csv")), row.names = 1L,
    check.names = FALSE, stringsAsFactors = FALSE)
source_table <- function(dir) readRDS(file.path(dir, "fitted.rds"))$ComparisonResult
direct <- source_table(independent_dir)
extended <- suppressWarnings(stats::qt(.975, direct$DF)) * direct$SE
direct$ci95_lower <- direct$log2FC - extended
direct$ci95_upper <- direct$log2FC + extended
packaged <- read.delim("packaged/mouse-independent-native/results/comparisons.tsv",
    colClasses = "character", check.names = FALSE, comment.char = "", quote = "", na.strings = "NA")
key <- function(x) paste(x$Protein, x$Label, sep = "\t")
align <- function(x, y) {
    a <- key(x); b <- key(y)
    stopifnot(!anyDuplicated(a), !anyDuplicated(b), setequal(a, b))
    y[match(a, b), , drop = FALSE]
}
packaged <- align(direct, packaged)
state <- function(x) ifelse(is.nan(x), "NaN", ifelse(is.na(x), "NA",
    ifelse(is.infinite(x), as.character(x), "finite")))
delta <- function(x, y) {
    ok <- is.finite(x) & is.finite(y)
    e <- abs(x[ok] - y[ok])
    list(finite_pairs = sum(ok), same_nonfinite = sum(!ok & state(x) == state(y)),
        differing_numeric_states = sum(state(x) != state(y)),
        max_abs_difference = if (length(e)) max(e) else 0,
        max_fractional_tolerance = if (length(e)) max(e / (1e-10 + 1e-10 * abs(x[ok]))) else 0)
}
fields <- setdiff(names(direct), c("Protein", "Label", "issue"))
native <- lapply(setNames(fields, fields), function(k) delta(direct[[k]], as.numeric(packaged[[k]])))
stopifnot(identical(direct$issue, packaged$issue),
          all(vapply(native, function(z) z$differing_numeric_states == 0 && z$max_fractional_tolerance <= 1, TRUE)))
paired <- source_table(paired_dir)
published <- align(paired, old("testResult"))
science <- function(x, y) {
    ok <- is.finite(x) & is.finite(y)
    e <- abs(x[ok] - y[ok])
    list(finite_pairs = sum(ok), equal_nonfinite = sum(!ok & state(x) == state(y)),
         nonfinite_disagreements = sum(state(x) != state(y)),
         median_abs_difference = if (length(e)) median(e) else NULL,
         maximum_abs_difference = if (length(e)) max(e) else NULL,
         within_absolute_1e_8 = sum(e <= 1e-8))
}
historical <- lapply(setNames(fields[fields %in% names(paired)], fields[fields %in% names(paired)]),
    function(k) science(paired[[k]], published[[k]]))
new_q <- MSstats::quantification(readRDS(file.path(paired_dir, "processed.rds")),
    type = "Sample", format = "matrix", use_log_file = FALSE, verbose = FALSE)
new_q <- as.data.frame(new_q)
old_q <- old("sampleQuant")
stopifnot(!anyDuplicated(new_q$Protein), !anyDuplicated(old_q$Protein),
          setequal(new_q$Protein, old_q$Protein), setequal(names(new_q), names(old_q)))
old_q <- old_q[match(new_q$Protein, old_q$Protein), names(new_q)]
v <- function(t) {
    cols <- t[, setdiff(names(t), "Protein"), drop = FALSE]
    stopifnot(all(vapply(cols, is.numeric, logical(1))), ncol(cols) == 12, nrow(cols) == 3131L)
    as.numeric(as.matrix(cols))
}
usable <- is.finite(paired$adj.pvalue) & is.finite(published$adj.pvalue) &
    is.na(paired$issue) & is.na(published$issue)
num <- is.finite(paired$log2FC) & is.finite(published$log2FC)
identical_issues <- (is.na(paired$issue) & is.na(published$issue)) |
    (!is.na(paired$issue) & !is.na(published$issue) & paired$issue == published$issue)
receipt <- list(study = "MSV000084933 / RMSV000000292.1", qualified_jar_sha256 =
    digest::digest(file = jar, algo = "sha256"), original_version = "4.8.7",
    independent = list(design = "One injection per animal; three cerebellum and three liver. Disjoint real animals; prespecified software control.",
        samples = 6, tissues = 2, protein_runs = nrow(readRDS(file.path(independent_dir, "processed.rds"))$ProteinLevelData),
        comparisons = nrow(direct), original_one_condition_missing = sum(direct$issue == "oneConditionMissing", na.rm = TRUE),
        all_unique_keys_match = TRUE, all_issue_strings_and_missing_states_match = TRUE,
        tolerance = "absolute 1e-10 + relative 1e-10 times absolute original value", fields = native),
    historical_paired = list(archived_version = "3.18.4", subjects = 6L, conditions = 2L, injections = 24L,
        proteins = nrow(paired), matching_comparison_keys = nrow(published),
        identical_issues = sum(identical_issues), shared_finite_effects = sum(num),
        same_effect_direction = sum(sign(paired$log2FC[num]) == sign(published$log2FC[num])),
        finite_issue_free_fdr_pairs = sum(usable),
        same_decision_at_fdr_0_05 = sum((paired$adj.pvalue[usable] < .05) == (published$adj.pvalue[usable] < .05)),
        fields = historical, sample_abundance_columns = ncol(new_q) - 1L,
        sample_abundance_comparisons = length(v(new_q)), sample_abundance = science(v(new_q), v(old_q))))
jsonlite::write_json(receipt, a[2L], auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
