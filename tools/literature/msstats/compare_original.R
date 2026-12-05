# Rscript compare_original.R DIRECT_DIRECTORY PACKAGED_RESULTS CASE OUTPUT_JSON
# Compare the original R objects and every exported value. Only aggregate
# diagnostics leave the host. R model environments are intentionally excluded.
a <- commandArgs(TRUE)
stopifnot(length(a) == 4L)
library(jsonlite)
stopifnot(as.character(packageVersion("MSstats")) == "4.8.7")
d <- function(file) readRDS(file.path(a[1L], file))
p <- function(file) readRDS(file.path(a[2L], file))
ref <- d("processed.rds")
got <- p("processed.rds")
f1 <- d("fitted.rds")
f2 <- p("fitted.rds")
run <- read_json(file.path(a[2L], "run.json"), simplifyVector = TRUE)
stopifnot(all(vapply(names(run$outputs_sha256), function(n)
    digest::digest(file = file.path(a[2L], n), algo = "sha256") == run$outputs_sha256[[n]], logical(1))))

compare <- function(x, y, as_text = FALSE) {
    stopifnot(identical(names(x), names(y)), nrow(x) == nrow(y))
    lapply(setNames(names(x), names(x)), function(k) {
        u <- x[[k]]; v <- y[[k]]
        if (is.numeric(u)) {
            if (is.character(v)) v[v == "NA"] <- NA_character_
            v <- as.numeric(v)
            state <- function(z) ifelse(is.nan(z), "NaN", ifelse(is.na(z), "NA",
                ifelse(is.infinite(z), as.character(z), "finite")))
            mismatch <- sum(state(u) != state(v))
            ok <- is.finite(u) & is.finite(v)
            error <- abs(u[ok] - v[ok])
            list(kind = "numeric", finite = sum(ok), nonfinite_mismatches = mismatch,
                 literal_differences = sum(error != 0), max_abs = if (length(error)) max(error) else 0,
                 outside_tolerance = sum(error > 1e-10 + 1e-10 * abs(u[ok])))
        } else {
            u <- as.character(u); v <- as.character(v)
            if (as_text) u[is.na(u)] <- "NA"
            list(kind = "categorical", differences = sum(is.na(u) != is.na(v)) +
                sum(u != v, na.rm = TRUE))
        }
    })
}
read_tsv <- function(name) read.delim(file.path(a[2L], name), colClasses = "character",
    check.names = FALSE, na.strings = character(), quote = "", comment.char = "")
compare_output <- function(x, y, file) {
    list(rows = nrow(x), columns = ncol(x), objects = compare(x, y),
         tsv = compare(x, read_tsv(file), TRUE))
}
feature <- compare_output(ref$FeatureLevelData, got$FeatureLevelData, "processed-features.tsv")
protein <- compare_output(ref$ProteinLevelData, got$ProteinLevelData, "protein-runs.tsv")
extend <- function(t) {
    v <- suppressWarnings(qt(.975, t$DF)) * t$SE
    transform(t, ci95_lower = log2FC - v, ci95_upper = log2FC + v)
}
contrasts <- compare_output(extend(f1$ComparisonResult), extend(f2$ComparisonResult), "comparisons.tsv")
models <- f1$FittedModel
other <- f2$FittedModel
stopifnot(length(models) == length(other))
classes <- function(f) vapply(f, function(x) class(x)[1L], "")
stopifnot(identical(classes(models), classes(other)))
id <- names(MSstats::MSstatsPrepareForGroupComparison(ref))
expected_models <- data.frame(Protein = id, model_class = classes(models),
    formula = vapply(models, function(f) if (inherits(f, c("lm", "merMod")))
        paste(deparse(formula(f)), collapse = " ") else NA_character_, ""),
    singular = vapply(models, function(f) if (inherits(f, "merMod")) lme4::isSingular(f) else NA, logical(1)))
model_rows <- compare(expected_models, read_tsv("models.tsv"), TRUE)
qc <- compare(f1$ModelQC, f2$ModelQC)
issues <- table(f1$ComparisonResult$issue, useNA = "no")
summary <- list(case = a[3L], status = run$status, rows = run$rows,
    condition_class = run$condition_class, warnings = as.list(run$warnings),
    original_issue_rows = sum(!is.na(f1$ComparisonResult$issue)),
    issue_counts = as.list(setNames(as.integer(issues), names(issues))),
    model_classes = as.list(table(classes(models))), original_singular_fits = sum(expected_models$singular, na.rm = TRUE),
    usable_comparisons = run$usable_comparisons, artifacts_verified = length(run$outputs_sha256),
    features = feature, protein_runs = protein, contrasts = contrasts, models = model_rows, model_qc = qc)
collect <- function(z) {
    if (!is.list(z)) return(0L)
    if (!is.null(z$kind)) return(if (z$kind == "numeric") z$outside_tolerance + z$nonfinite_mismatches else z$differences)
    sum(vapply(z, collect, numeric(1L)))
}
summary$differences <- collect(list(feature, protein, contrasts, model_rows, qc))
if (a[3L] == "spike-character") {
    labels <- levels(ref$ProteinLevelData$GROUP)
    enc <- labels[as.integer(as.character(ref$FeatureLevelData$GROUP))]
    stopifnot(identical(enc, as.character(got$FeatureLevelData$GROUP)))
    # Two observed comparisons (RDS and TSV) see the same original coding.
    stopifnot(summary$differences == 2 * nrow(ref$FeatureLevelData))
} else stopifnot(summary$differences == 0)
write_json(summary, a[4L], pretty = TRUE, auto_unbox = TRUE, digits = NA, na = "null")
