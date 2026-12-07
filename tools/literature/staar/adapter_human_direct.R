# Direct calls to the pinned STAAR R package, independent of the packaged command.
suppressPackageStartupMessages(library(STAAR))
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly=TRUE)
w <- normalizePath(args[1]); pop <- args[2]; profile <- file.path(w,pop)
take <- function(k) read.delim(file.path(profile,k),check.names=FALSE)
y <- take("samples.tsv");g <- take("genotypes.tsv");a <- take("annotations.tsv");m <- take("sets.tsv")
stopifnot(identical(y$sample_id,g$sample_id))
ann <- a[,-1,drop=FALSE];rownames(ann) <- a[[1]]
G <- as.matrix(g[,-1,drop=FALSE])
if (pop=="expression") {
    model <- fit_null_glm(phenotype~male+FIN+GBR+TSI+YRI,data=y,family="gaussian")
    cutoff <- .01
} else {
    model <- fit_null_glm(phenotype~population,data=y,family="binomial")
    cutoff <- .001
}
sets <- unique(m[,c("gene","mask")])
results <- list()
for (k in seq_len(nrow(sets))) {
    variants <- m$variant_id[m$gene==sets$gene[k] & m$mask==sets$mask[k]]
    x <- G[,variants,drop=FALSE]
    if (pop=="binary") stopifnot(sum(x)>=10,ncol(x)<=10000)
    results[[k]] <- STAAR(genotype=methods::as(x,"dgCMatrix"),obj_nullmodel=model,annotation_phred=ann[variants,,drop=FALSE],rare_maf_cutoff=cutoff)
}
saveRDS(model,"null.rds")
saveRDS(results,"sets.rds")
writeLines(as.character(packageVersion("STAAR")),"version")
