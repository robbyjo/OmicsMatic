# Export both public LDheatmap measures for independent likelihood comparison.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
group <- match.arg(args[[1L]], c("CEU", "CHBJPT"))
out <- args[[2L]]
stopifnot(!file.exists(out))
dir.create(out, mode = "0700")
data_env <- new.env()
snp <- paste0(group, "SNP")
dist <- paste0(group, "Dist")
data(list = c(snp, dist), package = "LDheatmap", envir = data_env)
g <- get(snp, envir = data_env)
positions <- get(dist, envir = data_env)
stopifnot(identical(nrow(g), if (group == "CEU") 60L else 90L))
eligible <- vapply(g, function(x) genetics::nallele(x) == 2L, logical(1))
ordered_names <- names(g)[eligible][order(positions[eligible])]
pdf(NULL)
for (measure in c("r2", "dprime")) {
    stat <- if (measure == "r2") "r" else "D'"
    fit <- LDheatmap::LDheatmap(g, genetic.distances = positions, LDmeasure = stat)
    mat <- fit$LDmatrix
    stopifnot(nrow(mat) == length(ordered_names), ncol(mat) == nrow(mat))
    con <- file(file.path(out, paste0(measure, ".tsv")), "wt")
    writeLines("marker_i\tmarker_j\tld\tn_complete", con)
    for (j in 2:ncol(mat)) {
        for (i in seq_len(j - 1L)) {
            a <- ordered_names[[i]]
            b <- ordered_names[[j]]
            complete <- sum(!is.na(g[[a]]) & !is.na(g[[b]]))
            writeLines(paste(a, b, sprintf("%.17g", mat[i, j]), complete, sep = "\t"), con)
        }
    }
    close(con)
}
invisible(dev.off())
