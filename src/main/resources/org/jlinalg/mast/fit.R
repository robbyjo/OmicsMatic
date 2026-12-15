# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(TRUE)
skip <- function(s) { message(s); quit(status = 3L) }
if (!requireNamespace("jsonlite", quietly = TRUE)) skip("Install jsonlite in the selected R library.")
if (!requireNamespace("MAST", quietly = TRUE)) skip("Install Bioconductor MAST in the selected R library or set --rscript to its launcher.")
suppressPackageStartupMessages(library(MAST))
q <- jsonlite::fromJSON(args[1], simplifyVector = TRUE)
out <- args[2]
version <- as.character(utils::packageVersion("MAST"))
if (!is.null(q$expected_version) && package_version(q$expected_version) != package_version(version))
    skip(sprintf("Installed MAST %s. Set --rscript to an environment with the requested MAST %s.", version, q$expected_version))

read_table <- function(path) {
    tab <- withCallingHandlers(utils::read.delim(path, header = TRUE, sep = "\t", quote = '"',
        colClasses = "character", check.names = FALSE, na.strings = character(), row.names = NULL,
        fill = FALSE, comment.char = "", fileEncoding = "UTF-8"),
        warning = function(w) stop("Check the UTF-8 TSV and its quoting: ", conditionMessage(w), call. = FALSE))
    if (nrow(tab) == 0L || ncol(tab) < 2L || anyDuplicated(names(tab)) ||
            any(!nzchar(names(tab)[-1L])) || any(!nzchar(tab[[1L]])) || anyDuplicated(tab[[1L]]))
        stop("Supply distinct column headers, unique nonempty first-column identifiers, and data rows in ", basename(path))
    tab
}
number <- function(x, field) {
    n <- suppressWarnings(as.numeric(x))
    if (any(!is.finite(n))) stop("Missing or nonnumeric value in ", field, ". Supply a complete finite design and assay.")
    n
}
write_tsv <- function(tab, name) {
    for (key in names(tab)) if (is.double(tab[[key]])) {
        x <- tab[[key]]; s <- sprintf("%.17g", x); s[is.na(x)] <- NA_character_; tab[[key]] <- s
    }
    utils::write.table(tab, file.path(out, name), sep = "\t", row.names = FALSE, quote = TRUE,
        qmethod = "double", na = "NA", fileEncoding = "UTF-8")
}
warnings_seen <- character()
fit_original <- function() {
    tab <- read_table(q$assay)
    genes <- tab[[1]]; cells <- names(tab)[-1L]
    if (any(grepl("[[:cntrl:]]", c(genes, cells)))) stop("Remove control characters from feature and cell identifiers.")
    x <- matrix(number(as.matrix(tab[-1L]), "assay"), nrow = length(genes), dimnames = list(genes, cells))
    if (any(x < 0)) stop("Supply nonnegative log expression with zero for nondetection, or integer counts.")
    if (q$scale == "counts") {
        if (any(x != floor(x))) stop("--scale counts requires nonnegative integer counts.")
        x <- log2(1 + x)
    }
    meta <- read_table(q$cells)
    if (!setequal(meta[[1]], cells)) stop("Align metadata and assay by the same unique cell identifiers.")
    meta <- meta[match(cells, meta[[1]]), , drop = FALSE]
    terms <- as.character(q$covariates); factors <- as.character(q$factors)
    if (!all(terms %in% names(meta)[-1L])) stop("Supply every --covariates column in the metadata TSV, after its cell ID column.")
    refs <- setNames(rep("", length(terms)), terms)
    values <- setNames(vector("list", length(terms)), terms)
    for (key in terms) {
        v <- meta[[key]]
        if (key %in% factors) {
            if (any(!nzchar(v))) stop("Missing factor level in ", key)
            f <- factor(v, levels = sort(unique(v), method = "radix"))
            if (nlevels(f) < 2) stop("Factor ", key, " needs at least two observed levels.")
            ref <- q$references[[key]]
            if (!is.null(ref)) {
                if (!ref %in% levels(f)) stop("Reference level ", ref, " does not occur in ", key)
                f <- stats::relevel(f, ref)
            }
            refs[key] <- levels(f)[1L]
            values[[key]] <- f
        } else values[[key]] <- number(v, key)
    }
    if (q$detection_rate != "none") {
        key <- "detection_rate"
        if (key %in% terms) stop("Rename the supplied detection_rate covariate or use --detection-rate none.")
        counts <- colSums(x > 0)
        if (stats::sd(counts) == 0) stop("All cells have identical detection rates. Omit --detection-rate or use an informative assay.")
        values[[key]] <- if (q$detection_rate == "fraction") counts / nrow(x) else as.numeric(scale(counts))
        terms <- c(terms, key); refs[key] <- ""
    }
    # The formula is assembled only from generated R identifiers; caller text is data.
    aliases <- paste0("v", seq_along(terms))
    names(values) <- aliases
    design <- as.data.frame(values, stringsAsFactors = FALSE, row.names = cells)
    form <- stats::reformulate(aliases)
    mm <- stats::model.matrix(form, design)
    if (qr(mm)$rank != ncol(mm) || nrow(mm) <= ncol(mm))
        stop("Design is rank-deficient or has no residual degrees of freedom. Remove redundant columns or add independent cells.")
    assign <- attr(mm, "assign")
    coefficient <- colnames(mm)
    term <- c("(Intercept)", terms)[assign + 1L]
    use <- which(assign > 0L)
    suffix <- substring(coefficient[use], nchar(aliases[assign[use]]) + 1L)
    coefficient[use] <- paste0(terms[assign[use]], suffix)
    if (anyDuplicated(coefficient)) stop("Ambiguous coefficient names. Rename covariates or factor levels.")
    tested <- if (q$test_type == "term") term == q$test else coefficient == q$test
    if (!any(tested) || tested[1L]) stop("Choose a non-intercept ", q$test_type, " from: ",
        paste(if (q$test_type == "term") terms else coefficient[-1L], collapse = ", "))
    cdata <- data.frame(wellKey = cells, design, row.names = cells, check.names = FALSE)
    fdata <- data.frame(primerid = genes, row.names = genes)
    sca <- MAST::FromMatrix(x, cData = cdata, fData = fdata, check_sanity = FALSE)
    fit <- MAST::zlm(form, sca, method = q$method, ebayes = q$ebayes, parallel = FALSE)
    hypothesis <- if (q$test_type == "term") aliases[match(q$test, terms)] else CoefficientHypothesis(colnames(mm)[tested])
    lr <- MAST::lrTest(fit, hypothesis, parallel = FALSE)
    if (!identical(dimnames(lr)[[1]], genes)) stop("Original likelihood-ratio result changed the assay feature axis.")
    ref <- c("", unname(refs))[assign + 1L]
    write_tsv(data.frame(coefficient, term, reference = ref, tested), "design.tsv")
    lrt <- lapply(c(hurdle = "hurdle", D = "disc", C = "cont"), function(component) {
        v <- as.numeric(lr[, component, "Pr(>Chisq)"])
        data.frame(gene = genes, component = c(hurdle = "hurdle", disc = "D", cont = "C")[[component]],
            df = as.numeric(lr[, component, "df"]), chisq = as.numeric(lr[, component, "lambda"]),
            p_value = v, p_adjust_bh = stats::p.adjust(v, method = "BH"))
    })
    write_tsv(do.call(rbind, lrt), "hurdle.tsv")
    co <- lapply(c("D", "C"), function(component) {
        est <- coef(fit, component); se <- se.coef(fit, component)
        if (!identical(dim(est), c(length(genes), length(coefficient))) || !identical(dim(se), dim(est)) ||
            !identical(rownames(est), genes) || !identical(colnames(est), colnames(mm)))
            stop("Original coefficient dimensions or names do not match the model.")
        data.frame(gene = rep(genes, length(coefficient)), component = component,
            coefficient = rep(coefficient, each = length(genes)), estimate = as.numeric(est), std_error = as.numeric(se))
    })
    write_tsv(do.call(rbind, co), "coefficients.tsv")
    zero_df <- vapply(c("hurdle", "disc", "cont"), function(k) sum(lr[, k, "df"] == 0, na.rm = TRUE), integer(1))
    if (any(zero_df > 0)) warning("Original MAST reported zero test degrees of freedom for ",
        paste(names(zero_df), zero_df, sep = "=", collapse = ", "), " gene tests. Inspect the component results.")
    list(operation = "fit-original", mast_version = version, r_version = R.version.string, genes = length(genes),
        cells = length(cells), coefficients = length(coefficient), test = q$test, test_type = q$test_type,
        scale = q$scale, detection_rate = q$detection_rate, method = q$method, ebayes = q$ebayes,
        assay_sha256 = q$assay_sha256, cells_sha256 = q$cells_sha256)
}
tryCatch({
    ret <- withCallingHandlers(fit_original(), warning = function(w) {
        warnings_seen <<- unique(c(warnings_seen, conditionMessage(w)))
        invokeRestart("muffleWarning")
    })
    ret$warnings <- as.list(warnings_seen)
    jsonlite::write_json(ret, file.path(out, "runtime.json"), auto_unbox = TRUE, pretty = TRUE)
}, error = function(e) {message(conditionMessage(e)); quit(status = 2L)})
