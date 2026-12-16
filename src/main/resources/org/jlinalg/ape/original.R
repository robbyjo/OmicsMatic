# External ape adapter. The installed package supplies every scientific operation.
args <- commandArgs(trailingOnly = TRUE)
op <- args[1]
version <- args[2]
library_path <- args[3]
out <- args[4]
fail <- function(text, status) { cat(text, "\n", file = stderr()); quit(status = status) }
if (nzchar(library_path)) .libPaths(c(strsplit(library_path, .Platform$path.sep, fixed = TRUE)[[1]], .libPaths()))
if (!requireNamespace("ape", quietly = TRUE) || packageDescription("ape")[["Version"]] != version)
    fail(paste("Install CRAN ape", version, "and its dependencies in --r-library or select the matching --runtime-version"), 3)
options(digits = 17)
flag <- function(x) identical(x, "true")
write_tab <- function(x, name) write.table(x, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
with_axis <- function(x, label, ids) {
    ans <- data.frame(ids, as.data.frame(x, check.names = FALSE), check.names = FALSE)
    names(ans)[1] <- label
    ans
}
read_tab <- function(file) {
    z <- read.delim(file, check.names = FALSE, colClasses = "character", quote = "", comment.char = "",
                    na.strings = character(), row.names = NULL, fill = FALSE, fileEncoding = "UTF-8")
    if (ncol(z) < 2L || names(z)[1] != "id" || !nrow(z) || any(!nzchar(z[[1]])) ||
        anyDuplicated(z[[1]]) || anyDuplicated(names(z)[-1])) stop("Supply a TSV with id in the first column and unique labels")
    z
}
numeric_values <- function(a, allow_na = FALSE) {
    v <- suppressWarnings(as.numeric(a))
    missing <- a %in% c("", "NA", "NaN")
    if (any(!is.finite(v) & !(allow_na & missing))) stop("Supply finite numeric fields; missing trait values may use NA")
    v
}
square <- function(file) {
    z <- read_tab(file)
    ids <- z[[1]]
    if (!identical(ids, names(z)[-1])) stop("Square table row IDs must exactly match its column IDs in order")
    x <- matrix(numeric_values(as.matrix(z[-1])), nrow = nrow(z), dimnames = list(ids, ids))
    x
}
one_tree <- function(file) {
    tree <- ape::read.tree(file)
    if (!inherits(tree, "phylo") || inherits(tree, "multiPhylo") || length(tree$tip.label) < 2L ||
        anyNA(tree$tip.label) || any(!nzchar(tree$tip.label)) || anyDuplicated(tree$tip.label))
        stop("Supply one Newick tree with at least two unique named tips")
    tree
}
fit <- function() {
    if (op == "pcoa-original") {
        d <- square(args[5])
        if (nrow(d) < 2L || !isTRUE(all.equal(d, t(d), tolerance = 0)) || any(d < 0) || any(diag(d) != 0))
            stop("Provide a symmetric nonnegative distance matrix with zero diagonal and at least two IDs")
        if (!any(d > 0)) fail("PCoA requires at least one positive pairwise distance", 3)
        x <- ape::pcoa(as.dist(d), correction = args[6])
        write_tab(with_axis(x$values, "axis", rownames(x$values)), "values.tsv")
        write_tab(with_axis(x$vectors, "id", rownames(x$vectors)), "vectors.tsv")
        if (!is.null(x$vectors.cor)) write_tab(with_axis(x$vectors.cor, "id", rownames(x$vectors.cor)), "vectors-cor.tsv")
        write_tab(data.frame(correction = as.character(x$correction[1]), trace = x$trace,
                             trace.cor = if (is.null(x$trace.cor)) NA_real_ else x$trace.cor), "pcoa.tsv")
    } else if (op == "moran-original") {
        z <- read_tab(args[5]); w <- square(args[6])
        if (!identical(names(z), c("id", "value")) || !identical(z$id, rownames(w)))
            stop("Use values columns id and value in the same ID order as the weights")
        x <- ape::Moran.I(numeric_values(z$value, TRUE), w, scaled = flag(args[7]), na.rm = flag(args[8]), alternative = args[9])
        write_tab(as.data.frame(x, check.names = FALSE), "moran.tsv")
        if (any(!is.finite(unlist(x)))) warning("The original Moran.I returned undefined fields; inspect the sample size, missing values, weight sums and trait variance")
    } else if (op == "root-original") {
        tree <- one_tree(args[5])
        ids <- readLines(args[6], warn = FALSE, encoding = "UTF-8")
        if (!length(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Supply one unique, nonempty outgroup tip label per line")
        x <- ape::root(tree, outgroup = ids, resolve.root = flag(args[7]))
        ape::write.tree(x, file = file.path(out, "rooted.nwk"), digits = 17)
    } else {
        tree <- one_tree(args[5])
        if (is.null(tree$edge.length) || length(tree$edge.length) != nrow(tree$edge) || any(!is.finite(tree$edge.length)))
            fail("Restore a finite branch length on every tree edge before calculating patristic distances", 3)
        x <- ape::cophenetic.phylo(tree)
        write_tab(with_axis(x, "id", rownames(x)), "distances.tsv")
    }
    saveRDS(x, file.path(out, "result.rds"))
}
tryCatch(withCallingHandlers(fit(), warning = function(w) {
    cat("WARNING. ", conditionMessage(w), "\n", sep = "", file = stderr())
    invokeRestart("muffleWarning")
}), error = function(e) fail(conditionMessage(e), 2))
