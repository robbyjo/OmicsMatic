# Rscript spikein.R NEW_DIRECTORY
# Original Bioconductor MSstats 4.8.7 DDA standard, no subject data.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1L]))
suppressPackageStartupMessages(library(MSstats))
stopifnot(as.character(packageVersion("MSstats")) == "4.8.7",
          as.character(packageVersion("MSstatsConvert")) == "1.10.5")
stopifnot(dir.create(args[1L], recursive = TRUE))
out <- normalizePath(args[1L])
data("DDARawData", package = "MSstats")
input <- DDARawData
groups <- paste0("C", 1:6)

# Clough et al., Table 3, doi:10.1021/pr900610q. Values are fmol per mixture.
amount <- rbind(myg_horse = c(800,25,50,100,200,400),
                bovine = c(400,800,25,50,100,200),
                cyc_horse = c(200,400,800,25,50,100),
                chicken = c(100,200,400,800,25,50),
                yeast = c(50,100,200,400,800,25),
                rabbit = c(25,50,100,200,400,800))
colnames(amount) <- groups
stopifnot(setequal(unique(as.character(input$ProteinName)), rownames(amount)),
          identical(sort(unique(as.character(input$Condition))), groups))
pairs <- combn(groups, 2)
contrast <- t(apply(pairs, 2, function(pair) as.integer(groups == pair[2]) -
                                               as.integer(groups == pair[1])))
colnames(contrast) <- groups
rownames(contrast) <- paste(pairs[2, ], pairs[1, ], sep = "-")

write_tsv <- function(x, name) {
    # Numeric text round-trips binary64; preserve missing values with NA.
    numeric_cols <- vapply(x, is.numeric, logical(1))
    x[numeric_cols] <- lapply(x[numeric_cols], function(v) {
        text <- sprintf("%.17g", as.numeric(v))
        text[is.na(v) & !is.nan(v)] <- NA_character_
        text
    })
    write.table(x, file.path(out, name), sep = "\t", row.names = FALSE,
                quote = FALSE, na = "NA", eol = "\n")
}

maxdiff <- function(x, y) {
    stopifnot(identical(is.finite(x), is.finite(y)))
    if (!any(is.finite(x))) return(NA_real_)
    max(abs(x[is.finite(x)] - y[is.finite(y)]))
}

compare_from_summaries <- function(run, tab) {
    # Evaluate only the one-subject design in the unchanged distributed fixture.
    # Source realignment uses the protein-level rows and observed group sizes.
    rebuilt <- lapply(seq_len(nrow(tab)), function(i) {
        feature <- as.character(tab$Protein[i])
        pair <- strsplit(as.character(tab$Label[i]), "-", fixed = TRUE)[[1L]]
        data <- run[as.character(run$Protein) == feature & is.finite(run$LogIntensities), ]
        means <- tapply(data$LogIntensities, data$GROUP, mean)
        count <- table(data$GROUP)
        df <- nrow(data) - sum(count > 0)
        resid <- data$LogIntensities - means[as.character(data$GROUP)]
        mse <- sum(resid^2) / df
        estimate <- unname(means[pair[1L]] - means[pair[2L]])
        se <- unname(sqrt(mse * sum(1 / count[pair])))
        stat <- estimate / se
        c(log2FC = estimate, SE = se, Tvalue = stat, DF = df,
          pvalue = 2 * pt(-abs(stat), df))
    })
    rebuilt <- as.data.frame(do.call(rbind, rebuilt))
    rebuilt$adj.pvalue <- ave(rebuilt$pvalue, tab$Label,
                              FUN = function(p) p.adjust(p, method = "BH"))
    vapply(names(rebuilt), function(n) maxdiff(tab[[n]], rebuilt[[n]]), numeric(1))
}

runs <- results <- modes <- list()
for (mode in c("none", "equalizeMedians")) {
    warnings <- character()
    capture <- function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
    }
    set.seed(1)
    normalized <- if (mode == "none") FALSE else mode
    processed <- withCallingHandlers(
        dataProcess(input, normalization = normalized, use_log_file = FALSE, verbose = FALSE),
        warning = capture)
    run <- processed$ProteinLevelData
    stopifnot(identical(levels(run$GROUP), groups))
    fitted <- withCallingHandlers(
        groupComparison(contrast, processed, save_fitted_models = TRUE,
                        use_log_file = FALSE, verbose = FALSE),
        warning = capture)
    tab <- fitted$ComparisonResult
    stopifnot(nrow(tab) == 90L, !anyDuplicated(tab[c("Protein","Label")]),
              all(vapply(fitted$FittedModel, inherits, logical(1), "lm")))
    idx <- match(as.character(tab$Label), rownames(contrast))
    protein <- as.character(tab$Protein)
    tab$expected_log2FC <- log2(amount[cbind(protein, pairs[2,idx])] /
                                amount[cbind(protein, pairs[1,idx])])
    # MSstats exports SE and residual df. The two-sided intervals below are derived.
    delta <- qt(0.975, tab$DF) * tab$SE
    tab$ci95_lower <- tab$log2FC - delta
    tab$ci95_upper <- tab$log2FC + delta
    finite <- is.finite(tab$log2FC) & is.finite(delta)
    residual <- tab$log2FC[finite] - tab$expected_log2FC[finite]
    error <- compare_from_summaries(run, tab)
    stopifnot(all(error < 1e-10))
    absent <- setdiff(as.vector(outer(rownames(amount), sort(unique(input$Run)),
                                      paste, sep = ":")), paste(run$Protein, run$originalRUN, sep = ":"))
    modes[[mode]] <- list(
        feature_rows = nrow(processed$FeatureLevelData),
        protein_run_rows = nrow(run), absent_protein_runs = as.list(absent),
        contrast_rows = nrow(tab), finite_estimates_and_intervals = sum(finite),
        original_issue_rows = sum(!is.na(tab$issue)),
        fitted_model_classes = as.list(unname(vapply(fitted$FittedModel,
                                                     function(x) class(x)[1L], ""))),
        df_range = range(tab$DF, finite = TRUE),
        truth_sign_agreement = sum(sign(tab$log2FC[finite]) == sign(tab$expected_log2FC[finite])),
        truth_median_abs_difference_log2 = median(abs(residual)),
        truth_within_nominal_95pct_technical_interval =
            sum(tab$ci95_lower[finite] <= tab$expected_log2FC[finite] &
                tab$ci95_upper[finite] >= tab$expected_log2FC[finite]),
        independent_lm_max_absolute_difference = as.list(error),
        R_warnings = as.list(unique(warnings)))
    runs[[mode]] <- data.frame(normalization = mode, run, check.names = FALSE)
    results[[mode]] <- data.frame(normalization = mode, tab, check.names = FALSE)
}
write_tsv(do.call(rbind, runs), "SPIKEIN-RUNS.tsv")
write_tsv(do.call(rbind, results), "SPIKEIN-CONTRASTS.tsv")
provenance <- list(
    source = "MSstats 4.8.7::DDARawData; six-protein technical dilution experiment",
    design_doi = "10.1021/pr900610q", design_table = 3L,
    raw_rows = nrow(input), raw_missing_intensities = sum(is.na(input$Intensity)),
    raw_runs = length(unique(input$Run)), biological_replicate_labels = length(unique(input$BioReplicate)),
    source_features = nrow(unique(input[c("ProteinName","PeptideSequence","PrecursorCharge",
                                          "FragmentIon","ProductCharge","IsotopeLabelType")])),
    source_packages = as.list(vapply(c("MSstats","MSstatsConvert","data.table","lme4",
                                       "limma","marray","preprocessCore","survival"),
                                     function(p) as.character(packageVersion(p)), "")),
    R = R.version.string, results = modes)
jsonlite::write_json(provenance, file.path(out, "SPIKEIN.json"), pretty = TRUE,
                     auto_unbox = TRUE, digits = NA, na = "null")
