# SPDX-License-Identifier: GPL-3.0-or-later
# Call the installed packages directly. Use the unmodified pamr training inputs.
options(warn = 1, digits = 17)
args <- commandArgs(TRUE)
stopifnot(length(args) == 9L)
cn.mode <- args[3]
exp.mode <- args[4]
ref <- args[5]
normalize <- args[6]
seed <- as.integer(args[7])
join <- args[8]
target <- args[9]

skip <- function(msg) {
    writeLines(msg, "problem.txt")
    quit(status = 3L)
}
warn <- function(msg) cat(gsub("[\r\n\t]+", " ", msg), "\n", file = "issues.txt", append = TRUE)
check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)
write.tsv <- function(x, file) {
    write.table(x, file, row.names = FALSE, sep = "\t", quote = FALSE, na = "NA", fileEncoding = "UTF-8")
}

load.packages <- function() {
    pkgs <- c("iC10", "iC10TrainingData", "pamr", "impute")
    for (pkg in pkgs) {
        if (!requireNamespace(pkg, quietly = TRUE))
            skip(paste("Install a working", pkg, "and its dependencies for this Rscript. See docs/literature/ic10.md"))
    }
    found <- vapply(pkgs, function(k) as.character(packageVersion(k)), character(1))
    if (!found[1] %in% c("2.0.2", "2.0.3") || (target != "auto" && found[1] != target))
        skip(paste("Found iC10", found[1], "but requested", target, ". Select 2.0.2 or 2.0.3 with R_LIBS_USER"))
    if (found[2] != "2.0.1" || found[3] != "1.57")
        skip("Use iC10TrainingData 2.0.1 and pamr 1.57 with this Rscript. See docs/literature/ic10.md")
    if (found[4] != "1.88.0") warn("The impute release differs from 1.88.0. Check missing-feature results.")
    library(iC10TrainingData)
    library(iC10)
    write.tsv(data.frame(package = c("R", pkgs), version = c(as.character(getRversion()), found)), "versions.tsv")
}

labels <- function(x) {
    check(!anyNA(x) && all(nzchar(x)) && all(trimws(x) == x) && !any(grepl("[[:cntrl:]]", x)),
          "Use nonempty IDs and labels without leading or trailing whitespace or controls")
}
numbers <- function(x, missing = TRUE) {
    value <- suppressWarnings(as.numeric(x))
    check(all(is.finite(value) | (missing & x == "NA")), "Use finite numeric measurements or literal NA")
    value
}
read.input <- function(path, mode) {
    if (path == "-") return(NULL)
    d <- read.delim(path, colClasses = "character", check.names = FALSE, quote = "", row.names = NULL,
                    na.strings = NULL, fill = FALSE, comment.char = "", fileEncoding = "UTF-8")
    check(nrow(d) > 0 && ncol(d) > 1, "Expected a header and nonempty tab-separated rows")
    labels(names(d))
    labels(d[[1]])
    if (mode == "segments") {
        check(identical(names(d), c("ID","chromosome_name","loc.start","loc.end","seg.mean")),
              "Use the five iC10 segment columns in order. See docs/literature/ic10.md")
        check(all(d$chromosome_name %in% c(as.character(1:22), "X", "Y")),
              "Supply chromosome_name without a chr prefix. Check the reference build")
        for (k in c("loc.start","loc.end","seg.mean")) d[[k]] <- numbers(d[[k]], FALSE)
        check(all(d$loc.start == floor(d$loc.start) & d$loc.end == floor(d$loc.end) &
                  d$loc.start >= 0 & d$loc.end >= d$loc.start & d$loc.end <= .Machine$integer.max),
              "Use ordered, nonnegative integer segment coordinates")
        return(d)
    }
    check(names(d)[1] == "feature" && !anyDuplicated(names(d)[-1]),
          "Use feature followed by unique sample IDs")
    m <- matrix(numbers(unlist(d[-1], use.names = FALSE)), nrow(d),
                dimnames = list(d[[1]], names(d)[-1]))
    if (anyDuplicated(if (mode == "gene") tolower(d[[1]]) else d[[1]]))
        warn("Duplicate features supplied. Inspect the original iC10 feature selection in fitted.tsv.")
    m
}

main <- function() {
    load.packages()
    cn <- read.input(args[1], cn.mode)
    expr <- read.input(args[2], exp.mode)
    cids <- if (!is.null(cn) && cn.mode == "segments") unique(cn$ID) else colnames(cn)
    eids <- colnames(expr)
    both <- !is.null(cn) && !is.null(expr)
    ids <- unique(c(cids, eids))
    expected <- if (both) intersect(eids, cids) else ids
    if (length(expected) < length(ids)) {
        check(join == "intersection", "Sample sets differ. Align IDs or explicitly request --samples intersection")
        warn("Unpaired samples excluded by --samples intersection. See samples.tsv.")
    }
    check(length(expected) > 0, "No shared samples. Check IDs in both inputs")
    features <- iC10::matchFeatures(CN = cn, Exp = expr, CN.by.feat = if (cn.mode == "segments") "probe" else "gene",
                                   Exp.by.feat = exp.mode, ref = ref)
    if (!is.null(cn)) check(NROW(features$CN) > 0, "No mapped CN features. Check --ref and --cn-format")
    if (!is.null(expr)) check(NROW(features$Exp) > 0, "No mapped expression features. Check --expression-format")
    if (normalize == "scale") features <- iC10::normalizeFeatures(features, method = "scale")
    for (a in list(features$CN, features$Exp)) {
        if (is.null(a)) next
        check(setequal(colnames(a), expected) && !anyDuplicated(colnames(a)),
              "Feature matching changed the requested samples or dimensions. Check coverage and sample count")
        check(all(colSums(is.finite(as.matrix(a))) > 0), "A sample has no finite mapped values. Check IDs and scaling")
    }
    if (anyNA(features$CN) || anyNA(features$Exp))
        warn(if (is.null(expr)) "iC10 drops CN features containing missing values. Inspect fitted.tsv."
             else "iC10 processes missing values with impute. Inspect fitted.tsv.")
    ans <- iC10::iC10(features, seed = seed)
    pred <- as.character(ans$class)
    who <- names(ans$class)
    p <- ans$posterior
    levels <- as.character(1:10)
    check(length(who) == length(expected) && setequal(who, expected) && !anyDuplicated(who) &&
          identical(who, rownames(p)) && identical(who, colnames(ans$fitted)) &&
          identical(colnames(p), levels) && all(pred %in% levels),
          "Original iC10 output did not preserve the required samples or ten class labels")
    check(all(is.finite(ans$fitted)) && all(is.finite(p)) && all(is.finite(ans$centroids)),
          "Nonfinite classifier result. Check mapped features and measurements")
    colnames(p) <- paste0("p", levels)
    write.tsv(data.frame(sample = who, intclust = pred, p, check.names = FALSE), "predictions.tsv")
    write.tsv(data.frame(sample = ids, cn = ids %in% cids, expression = ids %in% eids,
                         output_row = match(ids, who)), "samples.tsv")
    write.tsv(data.frame(feature = rownames(ans$fitted), ans$fitted, check.names = FALSE), "fitted.tsv")
    write.tsv(data.frame(feature = rownames(ans$centroids), ans$centroids, check.names = FALSE), "centroids.tsv")
    write.tsv(data.frame(mode = attr(ans, "classifier.type"), samples = length(who), seed = seed,
                         cn_matched = NROW(features$CN), expression_matched = NROW(features$Exp),
                         fitted = NROW(ans$fitted), normalization = normalize), "model.tsv")
}
tryCatch(withCallingHandlers(main(), warning = function(w) warn(conditionMessage(w))),
         error = function(e) {
             writeLines(conditionMessage(e), "problem.txt")
             quit(status = 2L)
         })
