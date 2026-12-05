# Run from the tagged LAVA source root with the genuine relative paths in its input-info file.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 3L, args[1] %in% c("all", "screened"), !dir.exists(args[3]))
stopifnot(as.character(utils::packageVersion("LAVA")) == "0.1.0")
library(LAVA)
dir.create(args[3], recursive=TRUE)
set.seed(42)
info <- LAVA::process.input("vignettes/data/input.info.txt", "vignettes/data/sample.overlap.txt",
                            "vignettes/data/g1000_test", phenos=c("depression", "neuro", "bmi"))
loci <- LAVA::read.loci(args[2])
univariate <- list()
bivariate <- list()
metadata <- list()
for (i in seq_len(nrow(loci))) {
    loc <- LAVA::process.locus(loci[i, ], info)
    stopifnot(!is.null(loc))
    record <- data.frame(locus=loc$id, chr=loc$chr, start=loc$start, stop=loc$stop,
                         n.snps=loc$n.snps, n.pcs=loc$K)
    if (args[1] == "all") {
        univ <- LAVA::run.univ(loc)
        bivar <- LAVA::run.bivar(loc)
    } else {
        pair <- LAVA::run.univ.bivar(loc, univ.thresh=1e-8)
        univ <- pair$univ
        bivar <- pair$bivar
    }
    metadata[[i]] <- record
    if (NROW(univ) > 0L) univariate[[i]] <- cbind(record, univ)
    if (NROW(bivar) > 0L) bivariate[[i]] <- cbind(record, bivar)
}
for (name in c("metadata","univariate","bivariate")) {
    values <- do.call(rbind, get(name))
    stopifnot(is.data.frame(values))
    write.table(values, file.path(args[3],paste0(name,".tsv")), sep="\t", quote=FALSE,
                row.names=FALSE, na="NA")
}
