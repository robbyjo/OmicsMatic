# SPDX-License-Identifier: GPL-3.0-or-later
# Typed bridge to the unmodified Bioconductor packages.
args <- commandArgs(trailingOnly=TRUE)
stop_run <- function(code, text) {
    writeLines(gsub("[\r\n]+", " ", as.character(text)), "error.txt")
    quit(status=code)
}
if (length(args) != 9L) stop_run(2, "Invalid packaged driver arguments")
release <- args[1]
expected <- c(dupRadar=release, Rsubread=switch(release, "1.44.0"="2.28.0", "1.36.0"="2.20.0"))
lib <- args[2]
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
for (pkg in names(expected)) {
    if (!requireNamespace(pkg, quietly=TRUE)) stop_run(3, paste("Missing or unloadable R package", pkg))
    p <- find.package(pkg)
    if (nzchar(lib) && normalizePath(dirname(p)) != normalizePath(lib))
        stop_run(3, paste("The requested private library lacks", pkg))
    actual <- as.character(utils::packageVersion(pkg))
    if (actual != expected[[pkg]]) stop_run(3, paste("Expected", pkg, expected[[pkg]], "but found", actual))
}
if (!requireNamespace("KernSmooth", quietly=TRUE)) stop_run(3, "Missing or unloadable R package KernSmooth")
write_tsv <- function(x, path) {
    # Keep original IEEE undefined values distinct from missing data.
    x[] <- lapply(x, function(v) if (is.numeric(v)) sprintf("%.17g", v) else as.character(v))
    utils::write.table(x, path, sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE, na="NA")
}
warnings_seen <- character()
warn <- function(text) warnings_seen <<- unique(c(warnings_seen, text))
action <- "Check that the complete BAM and exon/gene_id GTF use matching reference coordinates"
tryCatch(withCallingHandlers({
    dm <- dupRadar::analyzeDuprates(bam=args[3], gtf=args[4], stranded=as.integer(args[5]),
                                   paired=args[6]=="true", threads=as.integer(args[7]))
    schema <- c("ID","geneLength","allCountsMulti","filteredCountsMulti","dupRateMulti","dupsPerIdMulti",
                "RPKMulti","PKMMulti","allCounts","filteredCounts","dupRate","dupsPerId","RPK","RPKM")
    if (!identical(names(dm), schema) || !nrow(dm) || anyDuplicated(dm$ID) ||
        anyNA(dm$ID) || any(!nzchar(dm$ID)) || any(grepl("[\t\r\n]", dm$ID))) stop("Invalid original gene table")
    write_tsv(dm, "rates.tsv")
    if (all(dm$allCountsMulti == 0)) warn("No reads were assigned to any gene. Check genome build, chromosome names, annotation, strandedness and library layout.")
    if (all(dm$allCounts == 0)) warn("No unique-read counts. The original unique-read duplication-versus-expression fit is unavailable.")
    if (all(dm$dupsPerIdMulti == 0)) warn("No duplicate-marked alignments contributed to gene counts. Confirm the BAM retains the duplicate flags before interpreting the rates.")
    fit_requested <- args[8] == "true"
    plot_requested <- args[9] == "true"
    if (fit_requested || plot_requested) {
        action <- "Request counts alone by omitting --fit and --plot; check strand choice and that multiple genes have positive unique-read RPK at distinct expression levels"
        result <- dupRadar::duprateExpFit(dm)
        if (inherits(result, "try-error")) stop(as.character(result))
        model <- result$glm
        beta <- stats::coef(model)
        if (length(beta) != 2L || model$rank != 2L || !isTRUE(model$converged) || any(!is.finite(beta)))
            stop("The requested original dupRadar fit is nonconverged or not identifiable")
        exp_beta <- c(result$intercept, result$slope)
        if (any(!is.finite(exp_beta))) warn("The original exp(coefficient) overflowed. Inspect the finite logit coefficients in fit.tsv when --fit is requested.")
        if (fit_requested) write_tsv(data.frame(term=names(beta), coefficient=unname(beta),
            exponentiated=unname(exp_beta), observations=stats::nobs(model), residual_df=model$df.residual,
            deviance=model$deviance, iterations=model$iter, converged=model$converged), "fit.tsv")
        if (plot_requested) {
            action <- "Omit --plot to retain counts or fit alone, and check whether the unique-read expression and duplicate rates vary enough for the original density calculation"
            grDevices::png("density.png", width=1000, height=800, res=120)
            tryCatch(dupRadar::duprateExpDensPlot(dm), finally=grDevices::dev.off())
        }
    }
    write_tsv(data.frame(component=c("R","dupRadar","Rsubread","KernSmooth"),
              version=c(as.character(getRversion()), unname(expected), as.character(utils::packageVersion("KernSmooth")))), "runtime.tsv")
}, warning=function(w) {
    warn(paste("Original R warning:", conditionMessage(w)))
    invokeRestart("muffleWarning")
}), error=function(e) stop_run(2, paste(conditionMessage(e), action, sep=". ")))
if (length(warnings_seen)) writeLines(warnings_seen, "upstream-warnings.txt")
