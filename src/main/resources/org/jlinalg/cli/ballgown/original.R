# OmicsMatic bridge to the original Bioconductor Ballgown package.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 17L)
operation <- args[1]
if (nzchar(args[3])) .libPaths(c(args[3], .libPaths()))
if (!requireNamespace("ballgown", quietly = TRUE) ||
    as.character(utils::packageVersion("ballgown")) != args[2]) {
    message("SKIP3. Install Ballgown ", args[2],
            " and its dependencies for this Rscript, or select a matching --r-library.")
    quit(status = 3L)
}

read_fields <- function(path) {
    utils::read.delim(path, colClasses = "character", check.names = FALSE,
                      quote = "", comment.char = "", na.strings = character())
}
write_table <- function(x, file) {
    utils::write.table(x, file.path(args[16], file), sep = "\t", quote = FALSE,
                       row.names = FALSE, na = "NA")
}
read_structure <- function(directory, file, columns) {
    path <- file.path(directory, file)
    header <- names(utils::read.delim(path, nrows = 0L, check.names = FALSE))
    if (anyDuplicated(header) || !all(columns %in% header))
        stop(file, " lacks unique required structure columns: ", paste(columns, collapse = ", "))
    classes <- ifelse(header %in% columns, "character", "NULL")
    value <- utils::read.delim(path, colClasses = classes, check.names = FALSE,
                               quote = "", comment.char = "", na.strings = character())[columns]
    if (file %in% c("i2t.ctab", "e2t.ctab")) {
        value <- value[do.call(order, value), , drop = FALSE]
        rownames(value) <- NULL
    }
    value
}

run <- function() {
    options(digits = 17)
    sample_table <- read_fields(args[4])
    feature <- args[5]
    measure <- args[6]
    directories <- sample_table$directory
    labels <- sample_table$sample
    metadata <- list(t_data.ctab = c("t_id", "chr", "strand", "start", "end", "t_name", "num_exons", "gene_id"),
                     e_data.ctab = c("e_id", "chr", "strand", "start", "end"),
                     i_data.ctab = c("i_id", "chr", "strand", "start", "end"),
                     e2t.ctab = c("e_id", "t_id"), i2t.ctab = c("i_id", "t_id"))
    for (file in names(metadata)) {
        original <- read_structure(directories[1], file, metadata[[file]])
        for (i in seq_along(directories)[-1L]) {
            if (!identical(original, read_structure(directories[i], file, metadata[[file]])))
                stop("Conflicting reference geometry, feature IDs or links in ", file, " for sample ",
                     labels[i], ". Quantify the samples against one common assembly.")
        }
    }
    pd <- data.frame(id = basename(directories))
    settings <- c(operation = operation, R = as.character(getRversion()), ballgown = args[2],
                  feature = feature, measure = measure, samples = length(labels))
    adjustment <- NULL
    if (operation == "stattest-original") {
        phen <- read_fields(args[7])
        if (names(phen)[1] != "sample" || anyDuplicated(names(phen)) || anyDuplicated(phen$sample) ||
            !setequal(phen$sample, labels))
            stop("Phenotype table must begin with sample and match every manifest sample ID exactly once.")
        phen <- phen[match(labels, phen$sample), , drop = FALSE]
        requested <- c(args[8], if (nzchar(args[11])) strsplit(args[11], ",", fixed = TRUE)[[1]])
        if (anyDuplicated(requested) || "sample" %in% requested || !all(requested %in% names(phen)))
            stop("Supply distinct, present phenotype and adjustment columns.")
        for (key in requested) {
            if (any(phen[[key]] %in% c("", "NA", "NaN", "Inf", "-Inf")))
                stop("Missing or nonfinite phenotype in ", key, ". Supply complete phenotype and covariate data.")
        }
        continuous <- args[9] == "continuous"
        focal <- phen[[args[8]]]
        if (continuous) {
            pd$focal <- suppressWarnings(as.numeric(focal))
            if (any(!is.finite(pd$focal))) stop("Continuous focal covariate requires finite numeric values.")
        } else {
            pd$focal <- factor(focal)
            if (nzchar(args[10])) pd$focal <- stats::relevel(pd$focal, ref = args[10])
        }
        if (length(unique(pd$focal)) < 2) stop("The focal covariate needs at least two distinct observed values.")
        if (length(requested) > 1L) {
            adjustment <- paste0("adjustment", seq_along(requested[-1L]))
            for (i in seq_along(adjustment)) {
                x <- phen[[requested[i + 1L]]]
                numeric_x <- suppressWarnings(as.numeric(x))
                pd[[adjustment[i]]] <- if (all(is.finite(numeric_x))) numeric_x else factor(x)
            }
        }
        settings <- c(settings, covariate = args[8], type = args[9], reference = args[10],
                      levels = paste(levels(pd$focal), collapse = ","), adjustments = args[11],
                      spline_df = args[12], library_adjustment = args[13], log = args[14], fold_change = args[15])
    }
    bg <- ballgown::ballgown(samples = directories, pData = pd, verbose = FALSE, meas = "all")
    if (!identical(as.character(ballgown::sampleNames(bg)), basename(directories)))
        stop("Original package changed the sample ordering; inspect the CTAB inputs.")
    if (nzchar(args[17])) {
        threshold <- as.numeric(args[17])
        matrix_fpkm <- ballgown::texpr(bg, "FPKM")
        if (ncol(matrix_fpkm) < 2L) stop("Sample variance requires at least two samples.")
        variances <- apply(matrix_fpkm, 1L, stats::var)
        keep <- rownames(matrix_fpkm)[is.finite(variances) & variances > threshold]
        if (!length(keep)) stop("No transcript exceeds the FPKM variance threshold. Lower the cutoff or omit it.")
        old <- options(omicsmatic.ballgown.kept.transcripts = keep)
        on.exit(options(old), add = TRUE)
        bg <- ballgown::subset(bg, "t_id %in% getOption('omicsmatic.ballgown.kept.transcripts')", genomesubset = TRUE)
        settings <- c(settings, transcript_fpkm_variance_strictly_above = args[17],
                      transcripts_before_filter = length(variances), transcripts_after_filter = length(keep))
    }
    if (operation == "expression-original") {
        values <- switch(feature, transcript = ballgown::texpr(bg, measure), gene = ballgown::gexpr(bg),
                         exon = ballgown::eexpr(bg, measure), intron = ballgown::iexpr(bg, measure))
        if (!is.matrix(values)) values <- as.matrix(values)
        stopifnot(ncol(values) == length(labels), length(rownames(values)) == nrow(values))
        colnames(values) <- labels
        result <- data.frame(feature_id = rownames(values), values, check.names = FALSE)
        write_table(result, "expression.tsv")
    } else {
        result <- ballgown::stattest(gown = bg, feature = feature, meas = measure, covariate = "focal",
                                     adjustvars = adjustment, timecourse = continuous, df = as.integer(args[12]),
                                     getFC = args[15] == "true", libadjust = if (args[13] == "none") FALSE else NULL,
                                     log = args[14] == "true")
        invalid <- sum(!is.finite(result$pval))
        if (invalid) warning(invalid, " of ", nrow(result),
            " feature P values are nonfinite and have been retained. Inspect variability and model design.")
        write_table(result, "stattest.tsv")
    }
    settings <- c(settings, features = nrow(result))
    write_table(data.frame(key = names(settings), value = unname(settings)), "settings.tsv")
}
notes <- character()
tryCatch(withCallingHandlers(run(), warning = function(w) {
    notes <<- unique(c(notes, conditionMessage(w)))
}), error = function(e) {
    message("FAIL2. ", conditionMessage(e))
    quit(status = 2L)
})
if (length(notes)) writeLines(gsub("[\r\n]+", " ", notes), file.path(args[16], "source-warnings.txt"))
