# SPDX-License-Identifier: GPL-3.0-or-later
# Export the Fu et al. GENESIS data objects. R is only needed to unpack RData.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop("Use Rscript --vanilla reference.R REFS NEW")
read.object <- function(file, expected) {
    env <- new.env(parent=emptyenv())
    n <- load(file.path(args[1],file),envir=env)
    if (!identical(n,expected)) stop(paste("Check object",expected))
    as.data.frame(env[[expected]])
}
ld <- read.object("LDwindow1MB_cutoff0.1.RData","dataLD")
hm <- read.object("w_hm3.noMHC.snplist.RData","w_hm3.noMHC.snplist")
stopifnot(nrow(ld)==1109008L, nrow(hm)==1253232L, !anyDuplicated(ld$SNPname),
          all(ld$CHR %in% c(1:23,25)), sum(ld$CHR==23)==37792, sum(ld$CHR==25)==439,
          all(is.finite(ld$LD.score.correct)), all(ld$Nstar>0),
          all(grepl("^rs[1-9][0-9]*$",ld$SNPname)), !anyNA(ld$TaggingSNPs))
panel <- data.frame(SNP=ld$SNPname, CHR=ld$CHR, BP=ld$BP,
                    Nstar=ld$Nstar, LD.score.correct=sprintf("%.17g",ld$LD.score.correct),
                    TaggingSNPs=ld$TaggingSNPs, HM3=as.integer(ld$SNPname %in% hm$SNP))
stopifnot(sum(panel$HM3)==1107129L)
if (file.exists(args[2]) || !dir.create(args[2])) stop("Use a new output directory")
for (region in c("X","autosome")) {
    take <- if (region=="X") panel$CHR %in% c(23,25) else panel$CHR %in% 1:22
    write.table(panel[take,],file.path(args[2],paste0(region,".tsv")),sep="\t",
                row.names=FALSE,quote=FALSE,eol="\n")
    cat(region,sum(take),"markers,",sum(panel$HM3[take]),"in the non-MHC list\n")
}
