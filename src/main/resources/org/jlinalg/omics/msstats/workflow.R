# Run the pinned MSstats feature-processing and differential-analysis functions.
options(stringsAsFactors = FALSE, warn = 1)

read_tsv <- function(path) {
    # Plain UTF-8 TSV, optionally gzip-compressed. Quotes are literal data;
    # tabs and newlines delimit fields and records. Preserve leading-zero IDs.
    x <- read.delim(path, colClasses = "character", na.strings = character(),
                    check.names = FALSE, quote = "", comment.char = "",
                    strip.white = FALSE, fill = FALSE, fileEncoding = "UTF-8")
    if (!nrow(x) || any(!nzchar(names(x))) || anyDuplicated(names(x))) {
        stop("Expected a nonempty TSV with unique, nonempty column names: ", path)
    }
    x
}

write_tsv <- function(x, path) {
    x <- as.data.frame(x)
    numeric_cols <- vapply(x, is.numeric, logical(1))
    x[numeric_cols] <- lapply(x[numeric_cols], function(v) {
        text <- sprintf("%.17g", as.numeric(v))
        text[is.na(v) & !is.nan(v)] <- NA_character_
        text
    })
    write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE,
                na = "NA", eol = "\n", fileEncoding = "UTF-8")
}

main <- function() {
    args <- commandArgs(trailingOnly = TRUE)
    required <- c("--features", "--contrasts", "--normalization", "--out")
    if (!length(args) || length(args) %% 2L) stop("Each option requires a value.")
    keys <- args[seq(1L, length(args), 2L)]
    if (anyDuplicated(keys) || !all(required %in% keys) ||
        !all(keys %in% c(required, "--condition-class"))) {
        stop("Supply --features, --contrasts, --normalization and --out, with optional --condition-class.")
    }
    a <- setNames(args[seq(2L, length(args), 2L)], keys)
    condition_class <- if ("--condition-class" %in% keys) a[["--condition-class"]] else "character"
    if (!condition_class %in% c("character", "factor")) stop("Condition class must be character or factor.")
    pins <- c(MSstats = "4.8.7", MSstatsConvert = "1.10.5")
    for (pkg in names(pins)) {
        if (!requireNamespace(pkg, quietly = TRUE) ||
            as.character(packageVersion(pkg)) != pins[[pkg]]) {
            message("SKIPPED. Install ", pkg, " ", pins[[pkg]],
                    " and select its R library before retrying.")
            quit(status = 3L)
        }
    }
    for (pkg in c("jsonlite", "digest")) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            message("SKIPPED. Install ", pkg, " in the configured R library and retry.")
            quit(status = 3L)
        }
    }
    mode <- a[["--normalization"]]
    if (!mode %in% c("none", "equalizeMedians", "quantile")) stop("Unrecognized normalization.")
    raw <- read_tsv(a[["--features"]])
    schema <- c("ProteinName", "PeptideSequence", "PrecursorCharge", "FragmentIon",
                "ProductCharge", "IsotopeLabelType", "Condition", "BioReplicate", "Run", "Intensity")
    absent <- setdiff(schema, names(raw))
    if (length(absent)) stop("Missing feature columns: ", paste(absent, collapse = ", "))
    for (field in c("ProteinName", "PeptideSequence", "Condition", "BioReplicate", "Run", "IsotopeLabelType")) {
        if (any(!nzchar(raw[[field]]))) stop("Empty identifier in ", field)
    }
    for (field in c("PrecursorCharge", "FragmentIon", "ProductCharge")) {
        raw[[field]][raw[[field]] %in% c("", "NA")] <- NA_character_
    }
    design <- unique(raw[c("Run", "Condition", "BioReplicate")])
    if (anyDuplicated(design$Run)) stop("Each Run must identify exactly one Condition and BioReplicate.")
    value <- suppressWarnings(as.numeric(raw$Intensity))
    missing_value <- raw$Intensity %in% c("", "NA", "NaN")
    if (any(!missing_value & !is.finite(value)) || any(value < 0, na.rm = TRUE)) {
        stop("Intensity must be a finite nonnegative number or missing (NA, NaN or empty).")
    }
    raw$Intensity <- value
    # Preserve numeric ordering for canonical integer run labels. Other IDs,
    # including leading-zero labels, remain literal strings.
    runs <- suppressWarnings(as.integer(raw$Run))
    if (all(!is.na(runs)) && all(as.character(runs) == raw$Run)) raw$Run <- runs
    contrasts <- read_tsv(a[["--contrasts"]])
    if (names(contrasts)[1L] != "Label" ||
        !setequal(names(contrasts)[-1L], unique(raw$Condition))) {
        stop("Expected Label followed by one coefficient column for each distinct input Condition.")
    }
    if (condition_class == "factor") raw$Condition <- factor(raw$Condition, levels = names(contrasts)[-1L])
    if (any(!nzchar(contrasts$Label)) || anyDuplicated(contrasts$Label)) stop("Contrast labels must be nonempty and unique.")
    weights <- do.call(cbind, lapply(contrasts[-1L], function(col) suppressWarnings(as.numeric(col))))
    rownames(weights) <- contrasts$Label
    if (any(!is.finite(weights)) || any(apply(weights, 1, max) <= 0) ||
        any(apply(weights, 1, min) >= 0) ||
        any(abs(rowSums(weights)) > 1e-12 * rowSums(abs(weights)))) {
        stop("Every contrast needs finite positive and negative coefficients summing to zero.")
    }
    out <- a[["--out"]]
    if (file.exists(out) && (!dir.exists(out) || length(list.files(out, all.files = TRUE, no.. = TRUE)))) {
        stop("Output must be a new or empty directory.")
    }
    if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Could not create output directory.")
    warnings <- character()
    record <- function(w) {
        warnings <<- unique(c(warnings, conditionMessage(w)))
        invokeRestart("muffleWarning")
    }
    set.seed(1)
    processed <- withCallingHandlers(MSstats::dataProcess(raw,
        normalization = if (mode == "none") FALSE else mode, use_log_file = FALSE,
        verbose = FALSE), warning = record)
    groups <- levels(processed$ProteinLevelData$GROUP)
    if (!setequal(groups, colnames(weights))) stop("After MSstats processing the available conditions differ from the contrast design.")
    fitted <- withCallingHandlers(MSstats::groupComparison(weights[, groups, drop = FALSE],
        processed, save_fitted_models = TRUE, use_log_file = FALSE, verbose = FALSE), warning = record)
    tab <- fitted$ComparisonResult
    span <- suppressWarnings(stats::qt(.975, tab$DF)) * tab$SE
    tab$ci95_lower <- tab$log2FC - span
    tab$ci95_upper <- tab$log2FC + span
    # groupComparison loops over the split table and returns its fits unnamed.
    proteins <- names(MSstats::MSstatsPrepareForGroupComparison(processed))
    fits <- fitted$FittedModel
    if (length(proteins) != length(fits)) stop("Could not align the source models with their proteins.")
    models <- data.frame(Protein = proteins, model_class = vapply(fits, function(f) class(f)[1L], ""),
        formula = vapply(fits, function(f) if (inherits(f, c("lm", "merMod")))
            paste(deparse(formula(f)), collapse = " ") else NA_character_, ""),
        singular = vapply(fits, function(f) if (inherits(f, "merMod")) lme4::isSingular(f) else NA, logical(1)))
    n_issue <- sum(!is.na(tab$issue) & nzchar(tab$issue))
    usable <- is.finite(tab$log2FC) & is.finite(tab$SE) & tab$SE > 0 &
        is.finite(tab$Tvalue) & is.finite(tab$DF) & tab$DF > 0 & is.finite(tab$pvalue) &
        (is.na(tab$issue) | !nzchar(tab$issue))
    if (n_issue || any(!usable)) warnings <- c(warnings, sprintf(
        "Review comparisons.tsv before interpreting results: %d of %d contrast rows have a source issue, invalid uncertainty, or unavailable test statistics.",
        sum(!usable), nrow(tab)))
    if (any(models$singular, na.rm = TRUE)) warnings <- c(warnings, sprintf(
        "Inspect models.tsv and fitted.rds: %d random-effects fits are singular.", sum(models$singular, na.rm = TRUE)))
    if (!any(usable)) warnings <- c("UNREPORTABLE FIT. No issue-free contrast has finite effect, T and p-value, positive finite SE and residual degrees of freedom. Review the design and input intensities.", warnings)
    files <- c("processed-features.tsv", "protein-runs.tsv", "comparisons.tsv", "models.tsv", "processed.rds", "fitted.rds")
    write_tsv(processed$FeatureLevelData, file.path(out, files[1L]))
    write_tsv(processed$ProteinLevelData, file.path(out, files[2L]))
    write_tsv(tab, file.path(out, files[3L]))
    write_tsv(models, file.path(out, files[4L]))
    saveRDS(processed, file.path(out, files[5L]))
    saveRDS(fitted, file.path(out, files[6L]))
    hashes <- vapply(file.path(out, files), function(p) digest::digest(file = p, algo = "sha256"), "")
    for (w in warnings) message("WARNING: ", w)
    details <- list(version = unname(pins[1L]), msstatsconvert_version = unname(pins[2L]),
        r_version = R.version.string, normalization = mode, condition_class = condition_class,
        seed = 1L, conditions = as.list(groups),
        status = if (!any(usable)) "unreportable" else if (length(warnings)) "completed-with-warnings" else "completed",
        warnings = as.list(warnings), issue_rows = n_issue, usable_comparisons = sum(usable),
        rows = list(input_features = nrow(raw), processed_features = nrow(processed$FeatureLevelData),
                    protein_runs = nrow(processed$ProteinLevelData), comparisons = nrow(tab)),
        outputs_sha256 = as.list(setNames(hashes, files)))
    jsonlite::write_json(details, file.path(out, "run.json"), pretty = TRUE, auto_unbox = TRUE)
}
tryCatch(main(), error = function(e) { message("MSstats analysis failed: ", conditionMessage(e)); quit(status = 2L) })
