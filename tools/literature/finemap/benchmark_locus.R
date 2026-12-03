# Prepare a small locus from the project's susieR vignette benchmark. Coordinates
# and alleles below are benchmark identifiers, not a claim about a study locus.
args <- commandArgs(trailingOnly=TRUE)
con <- gzfile(args[1], "rb")
stopifnot(rawToChar(readBin(con, "raw", 8)) == "JLSUSIE1")
dims <- readBin(con, integer(), 2, endian="big")
n <- dims[1]; p <- dims[2]
X <- matrix(readBin(con, numeric(), n*p, endian="big"), nrow=n, byrow=TRUE)
y <- readBin(con, numeric(), n, endian="big")
close(con)
# N3 stores centered allele counts. Restrict to variants displaying both
# homozygotes so the original dosage origin is identifiable.
ok <- which(apply(X, 2, function(x) abs(diff(range(x))-2)<1e-8))
r <- cor(y, X[,ok])
# Retain high and low evidence SNPs, including correlated alternatives.
sel <- unique(c(ok[order(abs(r), decreasing=TRUE)[1:10]], head(ok, 24)))[1:24]
X <- X[,sel,drop=FALSE]
ids <- paste0("v",sel)
fits <- lapply(seq_along(ids), function(j) summary(lm(y~X[,j]))$coefficients[2,1:2])
effects <- do.call(rbind,fits)
dosage <- sweep(X, 2, apply(X,2,min), "-")
stopifnot(all(dosage>=0 & dosage<=2+1e-8))
maf <- colMeans(dosage)/2
stopifnot(all(maf>0 & maf<1))
stats <- data.frame(rsid=ids, chromosome="1", position=sel, allele1="G", allele2="A",
                    maf=pmin(maf,1-maf), beta=effects[,1], se=effects[,2])
write.table(stats, "bench.z", sep=" ", row.names=FALSE, quote=FALSE)
write.table(stats[,1:5], "axis", sep=" ", row.names=FALSE, quote=FALSE)
ld <- function(x,file) write.table(x, file, sep=" ", row.names=FALSE, col.names=FALSE, quote=FALSE)
ld(cor(X),"bench.ld")
ld(cor(X[-n,]),"panel.ld")
# Use the published QTL ordering: sample-SD standardization, projection, then crossproduct/N.
covariates <- model.matrix(~ seq_len(n))
adj <- qr.resid(qr(covariates), scale(X))
write.table(matrix(sprintf("%.6f",crossprod(adj)/n),nrow=ncol(X)), "qtl.ld",sep=" ",row.names=FALSE,col.names=FALSE,quote=FALSE)
writeLines(as.character(n),"bench.n")
