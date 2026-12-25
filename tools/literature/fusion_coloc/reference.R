# SPDX-License-Identifier: GPL-3.0-only
# Evaluate the bundled association script on synthetic data. Inspect its in-memory
# TWAS statistics before format(digits=3), then compare direct coloc 5.2.3 results.
stopifnot(as.character(packageVersion("coloc")) == "5.2.3")
source("FUSION.assoc_test.R", local = .GlobalEnv)
stopifnot(exists("out.tbl"), nrow(out.tbl) == 3L)
options(digits = 17, scipen = 20)
read_tsv <- function(f) read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
models <- read_tsv("prepared/models.tsv")
stopifnot(identical(models$ID, out.tbl$ID))
ans <- list()
variants <- list()
for (k in seq_len(nrow(models))) {
  row <- models[k, ]
  v <- read_tsv(file.path("prepared", row$variants))
  mat <- as.matrix(read_tsv(file.path("prepared", row$ld))[, -1])
  n <- if (is.na(row$N)) row$N.tot else row$N
  z <- v$Z
  miss <- is.na(z)
  tested <- !is.na(out.tbl$COLOC.PP4[k])
  post <- rep(NA_real_, 5)
  if (tested) {
    if (any(miss)) {
      block <- mat[!miss, !miss, drop = FALSE]
      A <- mat[miss, !miss, drop = FALSE] %*% solve(block + 0.1 * diag(nrow(block)))
      z[miss] <- as.numeric(A %*% z[!miss]) / sqrt(diag(A %*% block %*% t(A)))
    }
    q <- v$top1
    if (row$MODEL == "top1") q[-which.max(q^2)] <- 0
    d1 <- list(snp = v$SNP, position = v$BP, type = "quant", sdY = 1,
               beta = q / sqrt(n), varbeta = rep(1/n, length(q)), N = n)
    d2 <- list(snp = v$SNP, position = v$BP, type = "quant", sdY = 1)
    if (all(c("BETA", "SE") %in% names(v))) {
      d2$beta <- v$BETA
      d2$varbeta <- v$SE^2
    } else {
      d2$N <- opt$GWASN
      d2$beta <- z / sqrt(d2$N)
      d2$varbeta <- rep(1/d2$N, length(z))
    }
    direct <- coloc::coloc.abf(d1, d2)
    post <- as.numeric(direct$summary[2:6])
    stopifnot(all(round(post, 3) == unlist(out.tbl[k, paste0("COLOC.PP", 0:4)])))
    variants[[k]] <- data.frame(ID = row$ID, SNP = v$SNP, Z = z,
        q = q, shared = direct$results$SNP.PP.H4[match(v$SNP, direct$results$snp)])
  }
  ans[[k]] <- data.frame(ID = row$ID, TWAS.Z = out.tbl$TWAS.Z[k], TWAS.P = out.tbl$TWAS.P[k],
      setNames(as.list(post), paste0("RAW.PP", 0:4)), check.names = FALSE)
}
write.table(do.call(rbind, ans), "unrounded.tsv", quote = FALSE, row.names = FALSE, sep = "\t")
if (length(variants)) write.table(do.call(rbind, variants), "snps.tsv", quote = FALSE, row.names = FALSE, sep = "\t")
