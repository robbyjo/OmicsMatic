# SPDX-License-Identifier: GPL-3.0-or-later
# Independent base R QR check of the 403-SNP case where the original R
# ldsc function drops a matrix dimension on one-SNP jackknife blocks.
# Run after verify.py with the same Java executable, JAR and completed directory.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 3L)
java <- normalizePath(args[1], mustWork=TRUE)
jar <- normalizePath(args[2], mustWork=TRUE)
setwd(args[3])
stopifnot(file.exists("comparison.json"), !file.exists("small"))
dir.create("small")
traits <- read.delim("many/traits.tsv")
panel <- read.delim(gzfile("example/ld/1.l2.ldscore.gz"))[1:403, ]
m <- sum(vapply(1:4, function(i) scan(sprintf("example/ld/%d.l2.M_5_50", i),
                                    quiet=TRUE), numeric(1)))
stopifnot(nrow(traits)==19L, m==400000, all(is.na(traits$sample_prevalence)))
write_tsv <- function(x, file) {
  write.table(x, file.path("small", file), sep="\t", quote=FALSE, row.names=FALSE)
}
options(digits=17)
write_tsv(traits, "traits.tsv")
data <- lapply(traits$file, function(f) {
  x <- read.delim(file.path("many", f))
  x <- x[match(panel$SNP, x$SNP), ]
  stopifnot(identical(x$SNP, panel$SNP), all(x$Z^2 <= 100))
  write_tsv(x, f)
  x
})
rc <- system2(java, c("-jar", shQuote(jar), "genomicsem-tools", "ldsc",
    "--ld", "example/ld", "--traits", "small/traits.tsv", "--chr", "4",
    "--blocks", "17", "--chisq-max", "100", "--out", "small/native"))
stopifnot(rc == 0L)
tab <- function(f) read.delim(file.path("small/native", paste0(f,".tsv")), check.names=FALSE)
pairs <- tab("pairs")
deletions <- tab("blocks")
V <- tab("V")
stopifnot(identical(V$id, pairs$id), identical(names(V)[-1], pairs$id))
B <- 211L
cuts <- floor(seq(1, nrow(panel), length.out=B+1))
lengths <- diff(c(cuts[1:B], nrow(panel)+1))
group <- rep(seq_len(B), lengths)
stopifnot(any(lengths == 1L), nrow(pairs)==190L, nrow(deletions)==B*nrow(pairs))
design <- cbind(panel$L2, 1)
weights <- lapply(data, function(d) {
  h <- min(1, max(0, m*(mean(d$Z^2)-1)/mean(panel$L2*d$N)))
  1 / (sqrt(2*pmax(panel$L2,1))*(1+h*d$N*pmax(panel$L2,1)/m))
})
values <- matrix(NA_real_, B, nrow(pairs))
index <- 0L
max_error <- 0
for (i in seq_along(data)) for (j in i:length(data)) {
  index <- index + 1L
  a <- data[[i]]
  b <- data[[j]]
  y <- ifelse(a$A1 == b$A1, 1, -1)*a$Z*b$Z
  w <- (weights[[i]] + weights[[j]])^2
  nbar <- sqrt(mean(a$N)*mean(b$N))
  fit <- function(keep) {
    beta <- lm.wfit(design[keep,,drop=FALSE], y[keep], w[keep])$coefficients
    c(beta[1]*m/nbar, beta[2])
  }
  full <- fit(seq_len(nrow(panel)))
  drop <- vapply(seq_len(B), function(k) fit(group != k), numeric(2))
  values[, index] <- drop[1, ]
  d <- deletions[((index-1L)*B+1L):(index*B), ]
  stopifnot(all(d$id==pairs$id[index]), all(d$snps==lengths),
            pairs$id[index]==paste(traits$trait[i],traits$trait[j],sep=":"))
  max_error <- max(max_error, abs(full[1] - pairs$estimate[index]),
      abs(full[2] - pairs$intercept[index]), abs(drop[1,] - d$delete_observed),
      abs(drop[2,] - d$delete_intercept))
}
expected <- cov(values)*(B-1)^2/B
v_error <- max(abs(as.matrix(V[,-1]) - expected))
stopifnot(max_error < 2e-10, v_error < 2e-10)
write_tsv(data.frame(markers=nrow(panel), blocks=B, singletons=sum(lengths==1L),
                     pairs=index, delete_fits=length(values), max_fit_error=max_error,
                     sampling_fields=length(expected), max_v_error=v_error), "qr-check.tsv")
