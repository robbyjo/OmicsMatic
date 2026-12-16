# Independent export adapter for two public, externally installed deMULTIplex2 1.0.1 releases.
args <- commandArgs(trailingOnly = TRUE)
options(digits = 17, warn = 1)
skip <- function(msg) {
    cat(msg, "\n", sep = "", file = stderr())
    quit(status = 3L)
}
if (nzchar(args[3])) .libPaths(c(strsplit(args[3], .Platform$path.sep, fixed = TRUE)[[1]], .libPaths()))
if (!requireNamespace("deMULTIplex2", quietly = TRUE) ||
    as.character(utils::packageVersion("deMULTIplex2")) != "1.0.1") {
    skip("Install the original deMULTIplex2 1.0.1 and its dependencies and supply --r-library.")
}
fingerprint <- function(name) {
    fun <- getFromNamespace(name, "deMULTIplex2")
    src <- paste(c(deparse(formals(fun), width.cutoff = 500L),
                   deparse(body(fun), width.cutoff = 500L)), collapse = "\n")
    digest::digest(src, algo = "sha256", serialize = FALSE)
}
hashes <- vapply(c("demultiplexTags", "fit.em", "m.step", "e.step"), fingerprint, character(1))
shared <- c("81f93a7fa609e2d54d3844ab40f1968e49630334c44649465688608f96c6092f",
            "77082a8633d60258135c1871b673af8d87a9fec89b832b3f978936d149b181da")
editions <- list(
    "git-tag" = c("fad38d8a294bc68104619180c6383ea0369a1682dec5a5007b51b597e5d192ba", shared,
                  "958b58a55582f3b2acdcc480957dac7e8ae3e075c81d9edb6bae2772f9351c08"),
    "zenodo" = c("c15f33dc2ba496a5222c5d874cb7d156098dfe89cb8161da756d9cc008eb178e", shared,
                 "2f9dbbf1d7bae4887f398106221aeddec3f1deb46e9fef6cdf4f2a4d24b73ec5"))
edition <- names(Filter(function(expected) identical(unname(hashes), expected), editions))
if (length(edition) != 1L || (args[4] != "auto" && args[4] != edition)) {
    skip("Installed classifier does not match the requested 1.0.1 edition. Select the matching library or --edition auto.")
}
connection <- if (grepl("\\.gz$", args[1], ignore.case = TRUE)) gzfile(args[1], "rt") else file(args[1], "rt")
tab <- read.delim(connection, check.names = FALSE, colClasses = "character",
                  na.strings = character(), quote = "", comment.char = "", fill = FALSE, row.names = NULL)
close(connection)
if (ncol(tab) < 2L || names(tab)[1] != "cell" || any(!nzchar(names(tab))) ||
    anyDuplicated(names(tab)) || any(!nzchar(tab[[1]])) || anyDuplicated(tab[[1]])) {
    stop("Supply a TSV headed cell and unique tag names, with a unique nonempty cell ID per row.")
}
cells <- tab[[1]]
tags <- names(tab)[-1]
values <- suppressWarnings(matrix(as.numeric(as.matrix(tab[-1])), nrow = nrow(tab),
                                  ncol = length(tags), dimnames = list(cells, tags)))
if (any(!is.finite(values) | values < 0 | values != floor(values) | values > 2^53 - 1)) {
    stop("Tag counts must be nonnegative exact integers with no missing entries, at most 2^53 - 1.")
}
nonzero <- rowSums(values) > 0
if (sum(nonzero) < 2L || length(tags) < 2L) {
    skip("At least two nonzero cell rows and two tag columns are required by the original classifier.")
}
write_table <- function(x, name) {
    write.table(x, file.path(args[2], name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
axis_table <- function(x) data.frame(cell = rownames(x), x, check.names = FALSE)
write_table(data.frame(cell = cells[!nonzero]), "omitted-cells.tsv")
if (any(!nonzero)) cat("WARNING. Source omits ", sum(!nonzero), " cells with zero total UMI. See omitted-cells.tsv.\n", sep = "")
iteration_limits <- 0L
answer <- withCallingHandlers(deMULTIplex2::demultiplexTags(values,
    init.cos.cut = as.numeric(args[6]), prob.cut = as.numeric(args[7]),
    max.iter = as.integer(args[8]), converge.threshold = as.numeric(args[9]),
    min.cell.fit = as.integer(args[10]), max.cell.fit = as.integer(args[11]),
    min.quantile.fit = as.numeric(args[12]), max.quantile.fit = as.numeric(args[13]),
    seed = as.integer(args[14]), residual.type = args[5], plot.umap = "none", plot.diagnostics = FALSE),
    message = function(msg) {
        if (grepl("Max number of iteration reached", conditionMessage(msg), fixed = TRUE)) {
            iteration_limits <<- iteration_limits + 1L
        }
    })
if (iteration_limits) cat("WARNING. ", iteration_limits, " tag fit(s) reached --max-iter. Review per-tag convergence in upstream.log before accepting assignments.\n", sep = "")
ids <- cells[nonzero]
assign <- answer$assign_table
stopifnot(identical(rownames(assign), ids), identical(dimnames(answer$prob_mtx), list(ids, tags)),
          identical(names(answer$coefs), tags), identical(names(answer$df_list), tags))
saveRDS(answer, file.path(args[2], "original.rds"))
write_table(axis_table(assign), "assignments.tsv")
write_table(axis_table(answer$prob_mtx), "posterior.tsv")
pearson <- vapply(answer$df_list, function(x) x$pearson_residual, numeric(length(ids)))
rownames(pearson) <- ids
write_table(axis_table(pearson), "pearson-residuals.tsv")
if (args[5] == "rqr") write_table(axis_table(answer$res_mtx), "rqr-residuals.tsv")
estimate <- function(name) vapply(answer$coefs, function(x) unname(x[name]), numeric(1))
fits <- data.frame(tag = tags, intercept = estimate("(Intercept)"),
                   slope = estimate("log(tt.umi)"), theta = estimate("theta"))
write_table(fits, "coefficients.tsv")
failed <- !is.finite(fits$intercept) | !is.finite(fits$slope) | !is.finite(fits$theta)
if (any(failed)) cat("WARNING. Upstream returned unavailable coefficients for ", sum(failed),
    " tag(s): ", paste(tags[failed], collapse = ", "), ". Review upstream.log and coefficients.tsv before using negative calls.\n", sep = "")
info <- c(R = R.version.string, version = as.character(packageVersion("deMULTIplex2")), edition = edition,
          hashes, MASS = as.character(packageVersion("MASS")), Matrix = as.character(packageVersion("Matrix")))
write_table(data.frame(key = names(info), value = unname(info)), "runtime.tsv")
write_table(data.frame(input_cells = length(cells), retained_cells = length(ids), tags = length(tags),
    failed_tags = sum(failed), singlets = sum(assign$droplet_type == "singlet"),
    multiplets = sum(assign$droplet_type == "multiplet"), negatives = sum(assign$droplet_type == "negative"),
    seed = as.integer(args[14])), "summary.tsv")
