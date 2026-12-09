# SPDX-License-Identifier: GPL-3.0-or-later
# This adapter uses the documented API in the user's separately installed R package.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 12L) stop("Unexpected number of driver arguments")
version <- args[4L]
if (!requireNamespace("viper", quietly = TRUE) || as.character(utils::packageVersion("viper")) != version) {
    message("Configure a loadable authorized viper ", version, " installation and its R dependencies")
    quit(status = 3L)
}
out <- args[12L]
notes <- character()

read_table <- function(path) {
    con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
    on.exit(close(con))
    result <- utils::read.delim(con, header = TRUE, quote = "", comment.char = "",
        colClasses = "character", row.names = NULL, check.names = FALSE, na.strings = NULL,
        fill = FALSE, stringsAsFactors = FALSE)
    if (!nrow(result) || anyDuplicated(names(result)) || any(!nzchar(names(result))))
        stop("Supply a nonempty TSV with unique named columns")
    result
}

write_table <- function(x, name) {
    for (key in seq_along(x)) {
        if (is.numeric(x[[key]])) x[[key]] <- sprintf("%.17g", x[[key]])
    }
    utils::write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

numeric_field <- function(x, name, allow_missing = FALSE) {
    result <- suppressWarnings(as.numeric(x))
    bad <- !is.finite(result)
    if (allow_missing) bad <- bad & !(x %in% c("NA", "NaN"))
    if (any(bad)) stop("Invalid numeric values in ", name)
    result
}

read_expression <- function(path) {
    raw <- read_table(path)
    if (names(raw)[1L] != "gene" || ncol(raw) < 2L || any(!nzchar(raw$gene)) || anyDuplicated(raw$gene))
        stop("Expression table needs a unique gene ID per row and one or more sample columns")
    result <- matrix(numeric_field(as.matrix(raw[-1L]), "expression", TRUE), nrow = nrow(raw), ncol = ncol(raw)-1L)
    dimnames(result) <- list(raw$gene, names(raw)[-1L])
    result
}

read_networks <- function(path) {
    x <- read_table(path)
    required <- c("network", "regulator", "target", "tfmode", "likelihood")
    if (!all(required %in% names(x))) stop("Regulon table needs network, regulator, target, tfmode and likelihood")
    if (any(!nzchar(x$network)) || any(!nzchar(x$regulator)) || any(!nzchar(x$target)) ||
        anyDuplicated(x[c("network", "regulator", "target")])) stop("Supply distinct named network/regulator/target edges")
    x$tfmode <- numeric_field(x$tfmode, "tfmode")
    x$likelihood <- numeric_field(x$likelihood, "likelihood")
    if (any(abs(x$tfmode) > 1) || any(x$likelihood < 0))
        stop("Use tfmode between -1 and 1 and nonnegative likelihoods")
    build <- function(group) {
        regs <- unique(group$regulator)
        edges <- split(seq_len(nrow(group)), factor(group$regulator, levels = regs))
        obj <- lapply(edges, function(i) list(
            tfmode = stats::setNames(group$tfmode[i], group$target[i]),
            likelihood = stats::setNames(group$likelihood[i], group$target[i])))
        class(obj) <- "regulon"
        obj
    }
    grouped <- split(x, factor(x$network, levels = unique(x$network)))
    lapply(grouped, build)
}

score_table <- function(x, samples, file) {
    if (is.null(dim(x)) || nrow(x) == 0L || is.null(rownames(x)) || anyDuplicated(rownames(x)) ||
        !identical(colnames(x), samples)) stop("Upstream omitted expected regulator or sample labels in ", file)
    result <- data.frame(regulator = rownames(x), x, check.names = FALSE)
    write_table(result, file)
    bad <- sum(!is.finite(x))
    if (bad) notes <<- c(notes, paste(file, "contains", bad,
        "nonfinite upstream values. Inspect constant signatures, coverage and weights."))
}

analyse <- function() {
    x <- read_expression(args[2L])
    operation <- args[1L]
    minsize <- as.integer(args[5L])
    if (operation == "ttest-original") {
        groups <- read_table(args[3L])
        if (!all(c("sample", "group") %in% names(groups)) || any(!nzchar(groups$group)) ||
            anyDuplicated(groups$sample) || !setequal(groups$sample, colnames(x)))
            stop("Assign each expression sample exactly one named group")
        labels <- groups$group[match(colnames(x), groups$sample)]
        test <- which(labels == args[10L])
        ref <- which(labels == args[11L])
        if (length(test) < 2L || length(ref) < 2L) stop("At least two expression samples are required in each group")
        fit <- viper::rowTtest(x[, test, drop = FALSE], x[, ref, drop = FALSE], alternative = "two.sided")
        if (length(fit$statistic) != nrow(x) || length(fit$p.value) != nrow(x)) stop("Upstream test returned incomplete rows")
        result <- data.frame(gene = rownames(x), statistic = as.numeric(fit$statistic), p_value = as.numeric(fit$p.value))
        write_table(result, "signature.tsv")
        if (any(!is.finite(result$statistic) | !is.finite(result$p_value))) notes <<- c(notes,
            "The upstream t test returned nonfinite values. Inspect the within-group variances before using these genes.")
    } else {
        networks <- read_networks(args[3L])
        is_meta <- operation == "meta-original"
        if (is_meta && length(networks) < 2L) stop("MetaVIPER requires at least two named networks")
        if (!is_meta && length(networks) != 1L) stop("Use one named network for this operation")
        if (operation == "area-original") {
            fit <- viper::aREA(x, networks[[1L]], minsize = minsize, cores = 1L, verbose = FALSE)
            score_table(fit$es, colnames(x), "enrichment.tsv")
            score_table(fit$nes, colnames(x), "activity.tsv")
        } else {
            call_args <- list(eset = x, regulon = if (is_meta) networks else networks[[1L]],
                method = args[6L], minsize = minsize, eset.filter = args[7L] == "true",
                adaptive.size = args[8L] == "true", pleiotropy = FALSE, bootstraps = 0L,
                nes = TRUE, cores = 1L, verbose = FALSE)
            if (is_meta) {
                if (!"mvws" %in% names(formals(viper::viper))) {
                    message("This installed viper release lacks metaVIPER. Supply a user-authorized release with multi-network support")
                    quit(status = 3L)
                }
                call_args$mvws <- as.numeric(strsplit(args[9L], ",", fixed = TRUE)[[1L]])
            }
            fit <- do.call(viper::viper, call_args)
            score_table(fit, colnames(x), "activity.tsv")
        }
    }
    write_table(data.frame(package = "viper", version = version, r = R.version.string,
                           operation = operation), "runtime.tsv")
}

withCallingHandlers(analyse(), warning = function(w) {
    notes <<- c(notes, conditionMessage(w))
    invokeRestart("muffleWarning")
})
writeLines(unique(notes), file.path(out, "upstream-warnings.txt"))
