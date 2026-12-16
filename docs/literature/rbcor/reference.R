# SPDX-License-Identifier: GPL-3.0-or-later
# Run with Rscript --vanilla reference.R LOCAL_LIBRARY in the verifier work directory.
.libPaths(c(commandArgs(trailingOnly=TRUE)[1], .libPaths()))
library(Matrix)
library(rbcor)
stopifnot(as.character(packageVersion("rbcor")) == "1.0.0")
writeLines(c(R.version.string, paste("rbcor", packageVersion("rbcor")),
             paste("Matrix", packageVersion("Matrix")), paste("Rcpp", packageVersion("Rcpp"))), "versions.txt")

tsv <- function(df, file, header=TRUE) {
  write.table(df, file=file, sep="\t", quote=FALSE, col.names=header, row.names=FALSE)
}
save_matrix <- function(name, x) {
  m <- as.matrix(x)
  y <- matrix(sprintf("%.17g", m), nrow=nrow(m))
  y[is.na(m)] <- "NA"
  tsv(y, paste0("ref-",name,".tsv"), FALSE)
}
b <- read_bcor("data.bcor", packed_threshold=1)
stopifnot(b$nSamples == 5363, b$nSNPs == 55, !b$is_extended)
z <- b$get_meta()
tsv(z,"ref-variants.tsv")
ld <- b$read_corr()
save_matrix("full",ld)
i <- scan("first.txt",quiet=TRUE)
j <- scan("second.txt",quiet=TRUE)
save_matrix("columns",b$read_corr(snps=i))
save_matrix("rect",b$read_corr(snps=i,snps2=j))
save_matrix("sparse",b$read_corr(sparse=TRUE,threshold=0.33))
save_matrix("pack",b$read_corr(snps=i,packed=TRUE))
save_matrix("fallback",read_bcor("data.bcor")$read_corr(snps=i,packed=TRUE))
for (type in 0:3) {
  vals <- read_bcor(paste0("test",type,".bcor"))
  save_matrix(paste0("width", type), vals$read_corr())
  if (type == 0) save_matrix("masked",vals$read_corr(sparse=TRUE,threshold=0.25))
}

# Independent base-R application of the study's allele join and LD subset.
# The phenotype rows here are synthetic. Use both MAF definitions in 04_finemap_locus.R.
z$chromosome <- as.integer(z$chromosome)
stopifnot(length(unique(z$chromosome)) == 1L)
local_z <- z
local_z$chromosome <- paste0("chr", z$chromosome)
write.table(local_z, "locus.z", sep=" ", quote=FALSE, row.names=FALSE)
key <- function(chr,pos,a1,a2) paste(chr,pos,a1,a2,sep="_")
g <- data.frame(CHROM=z$chromosome,GENPOS=z$position,ALLELE0=z$allele1,ALLELE1=z$allele2,
                BETA=seq_len(nrow(z))/8,A1FREQ=rep_len(c(0.125,0.25,0.5,0.75,0.875),nrow(z)),
                Effect=seq_len(nrow(z))/16,AC=rep_len(c(8,12,2,5,1),nrow(z)),N=8)
g$ALLELE0[21:23] <- g$ALLELE1[21:23]
g$BETA[27:29] <- NA
g$Effect[25:27] <- NA
g <- g[rev(seq_len(nrow(g))),]
tsv(g,"study.tsv")
for (mode in c("meta","cohort")) {
  af <- if (mode=="meta") g$AC/(2*g$N) else g$A1FREQ
  effects <- if (mode=="meta") g$Effect else g$BETA
  use <- pmin(af,1-af) > 0.125
  id <- key(g$CHROM,g$GENPOS,g$ALLELE0,g$ALLELE1)
  index <- match(key(z$chromosome,z$position,z$allele1,z$allele2), id[use])
  keep <- which(abs(z$position-28) <= 13 & !is.na(effects[use][index]))
  stopifnot(length(keep)>1)
  writeLines(as.character(keep),paste0(mode,".txt"))
  save_matrix(mode,ld[keep,keep,drop=FALSE])
}
