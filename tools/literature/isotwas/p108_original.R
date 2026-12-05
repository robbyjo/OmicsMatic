# Run the archived GPL-3 burdenTest function on all three released adult-cortex
# model and LD pairs. The matched study GWAS is supplied by the same release.
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: p108_original.R EXTRACTED_UPSTREAM_SOURCE NEW_PRIVATE_DIRECTORY")
src <- normalizePath(args[1])
out <- args[2]
if (file.exists(out) || !dir.create(out)) stop("Provide a new output directory")
library(Matrix)
stopifnot(requireNamespace("boot", quietly=TRUE))
source(file.path(src, "R/burdenTest.R"))
data <- file.path(src, "inst/extdata")
gwas <- read.delim(gzfile(file.path(data, "tutorial_SCZ_2022.hm3_filter.sumstats.gz")), stringsAsFactors=FALSE)
genes <- c("ENSG00000070831", "ENSG00000162552", "ENSG00000230068")
stopifnot(identical(names(gwas), c("SNP","A1","A2","Z","N")), !anyDuplicated(gwas$SNP))

write_tsv <- function(x, dest) {
    fields <- lapply(x, function(y) if (is.double(y)) sprintf("%.17g",y) else as.character(y))
    write.table(as.data.frame(fields, stringsAsFactors=FALSE, check.names=FALSE),
                dest, sep="\t", row.names=FALSE, quote=FALSE, na="NA")
}
run <- function(m, ld, trait, gene, first="ALT", second="REF", alpha=0.001, Z="Z", beta=NULL, se=NULL, pos=FALSE, cutoff=0.01) {
    rows <- lapply(unique(m$Feature), function(id) {
        burdenTest(mod=m[m$Feature==id,,drop=FALSE], ld=ld, gene=gene, sumStats=trait,
                   chr="Chromosome", pos="Position", a1="A1", a2="A2", a1_mod=first, a2_mod=second,
                   snpName="SNP", Z=Z, beta=beta, se=se, featureName="Feature", R2cutoff=cutoff,
                   alpha=alpha, nperms=1000L, usePos=pos)
    })
    if (!all(vapply(rows,is.data.frame,logical(1)))) stop("An authentic transcript did not return its seven-column result")
    do.call(rbind,rows)
}

write_tsv(gwas,file.path(out,"gwas.tsv"))
# The vignette sets this seed before displaying its first model. It keeps
# the RNG stream across genes; the CLI comparison also exercises independent
# invocations with an explicit seed at each gene.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(1789)
for (g in genes) {
    m <- readRDS(file.path(data, paste0(g,"_isoTWAS.RDS")))
    ld <- readRDS(file.path(data, paste0(g,"_LDMatrix.RDS")))
    answer <- run(m,ld,gwas,g)
    folder <- file.path(out,g)
    dir.create(folder)
    write_tsv(answer,file.path(folder,"vignette-continuous.tsv"))
    keep <- c("Feature","SNP","Weight","R2","ALT","REF","Chromosome","Position")
    export <- m[keep]
    export$R2 <- unlist(export$R2)
    stopifnot(!anyDuplicated(m[c("Feature","SNP")]), !anyDuplicated(rownames(ld)))
    write_tsv(export,file.path(folder,"model.tsv"))
    full_ld <- as.matrix(ld)
    write_tsv(data.frame(SNP=rownames(ld),as.data.frame(full_ld,check.names=FALSE),check.names=FALSE),
              file.path(folder,"ld.tsv"))
}
for (g in genes) {
    folder <- file.path(out,g)
    m <- readRDS(file.path(data,paste0(g,"_isoTWAS.RDS")))
    v <- readRDS(file.path(data,paste0(g,"_LDMatrix.RDS")))
    variants <- list(alt=list(first="ALT",second="REF",alpha=0.001),
                     ref=list(first="REF",second="ALT",alpha=0.001),
                     default=list(first="ALT",second="REF",alpha=2.5e-6))
    for (case in names(variants)) {
        settings <- variants[[case]]
        set.seed(1789)
        actual <- do.call(run,c(list(m=m,ld=v,trait=gwas,gene=g),settings))
        write_tsv(actual,file.path(folder,paste0("original-",case,".tsv")))
    }
}
writeLines(capture.output(sessionInfo()),file.path(out,"R-session.txt"))
