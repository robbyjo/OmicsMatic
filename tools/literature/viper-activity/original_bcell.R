# Independent direct comparison using the separately GPL bcellViper release.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) stop("Usage: Rscript original_bcell.R input.rda NEW_DIRECTORY GPL_LIBRARY")
.libPaths(c(normalizePath(args[3L]), .libPaths()))
stopifnot(as.character(utils::packageVersion("viper")) == "1.6.1")
suppressPackageStartupMessages(library(Biobase))
db <- new.env()
stopifnot(setequal(load(args[1L], envir=db), c("dset", "regulon")))
out <- args[2L]
if (!dir.create(out)) stop("Choose a new directory")
matrix <- exprs(db$dset)
phenotype <- as.character(pData(db$dset)[["description"]])
selected <- phenotype %in% c("CB", "CC", "N")
x <- matrix[, selected, drop=FALSE]
labels <- phenotype[selected]
stopifnot(nrow(x) == 6249L, ncol(x) == 15L, length(db$regulon) == 621L)
write_tsv <- function(x, name) {
    for (j in seq_along(x)) if (is.numeric(x[[j]])) x[[j]] <- sprintf("%.17g", x[[j]])
    utils::write.table(x, file.path(out, name), sep="\t", quote=FALSE, row.names=FALSE, na="NA")
}
write_matrix <- function(m, name, label="regulator") {
    x <- data.frame(rownames(m), m, check.names=FALSE)
    names(x)[1L] <- label
    write_tsv(x, name)
}
write_matrix(x, "expression.tsv", "gene")
write_tsv(data.frame(sample=colnames(x), group=labels), "groups.tsv")
reg <- db$regulon
edge_table <- function(reg) do.call(rbind, lapply(names(reg), function(n) {
    m <- reg[[n]]$tfmode
    w <- reg[[n]]$likelihood
    stopifnot(is.null(names(w)), length(w)==length(m))
    data.frame(network="Bcell", regulator=n, target=names(m), tfmode=as.numeric(m),
               likelihood=as.numeric(w))
}))
edges <- edge_table(reg)
stopifnot(nrow(edges) == 172240L, all(is.finite(edges$likelihood)))
write_tsv(edges, "regulon.tsv")
subset <- reg[seq_len(32L)]
class(subset) <- class(reg)
write_tsv(edge_table(subset), "small-regulon.tsv")
# Two views of the same reference for testing aggregation only.
a <- edge_table(subset)
b <- a[a$likelihood >= .2, ]
b$network <- "Bcell_weighted_subset"
write_tsv(rbind(a, b), "two-networks.tsv")
fit <- viper::rowTtest(x[, labels=="CB", drop=FALSE], x[, labels=="CC", drop=FALSE], alternative="two.sided")
write_tsv(data.frame(gene=rownames(x), statistic=as.numeric(fit$statistic),
                     p_value=as.numeric(fit$p.value)), "ttest-signature.tsv")
for (net in c("full", "small")) {
    regulon <- if (net=="full") reg else subset
    fit <- viper::aREA(x, regulon, minsize=20L, cores=1L, verbose=FALSE)
    write_matrix(fit$es, paste0(net, "-area-es.tsv"))
    write_matrix(fit$nes, paste0(net, "-area-nes.tsv"))
}
for (m in c("none", "scale", "rank", "mad", "ttest")) {
    fit <- viper::viper(x, subset, method=m, minsize=25L, pleiotropy=FALSE, bootstraps=0L,
                        nes=TRUE, adaptive.size=FALSE, eset.filter=TRUE, cores=1L, verbose=FALSE)
    write_matrix(fit, paste0(m, "-viper.tsv"))
}
fit <- viper::viper(x, subset, method="none", minsize=25L, pleiotropy=FALSE, bootstraps=0L,
                    nes=TRUE, adaptive.size=TRUE, eset.filter=FALSE, cores=1L, verbose=FALSE)
write_matrix(fit, "adaptive-viper.tsv")
