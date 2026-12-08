# Direct comparison with the unmodified O'Connor and Price LCV R functions.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
src <- normalizePath(args[1])
data <- data.table::fread(cmd = paste("gzip -cd", shQuote(normalizePath(args[2]))), nThread = 2)
output <- normalizePath(dirname(args[3]))
path <- file.path(output, basename(args[3]))
stopifnot(!file.exists(path), all(is.finite(data$L2)), all(is.finite(data$Z1)), all(is.finite(data$Z2)))
stopifnot(identical(order(data$CHR, data$BP, data$SNP), seq_len(nrow(data))))
setwd(src)
source("RunLCV.R")
fit <- RunLCV(data$L2, data$Z1, data$Z2, no.blocks=100)
ans <- c(zscore=fit$zscore, p_gcp_zero=fit$pval.gcpzero.2tailed, gcp=fit$gcp.pm,
         gcp_se=fit$gcp.pse, rho=fit$rho.est, rho_se=fit$rho.err,
         p_gcp_plus1=fit$pval.fullycausal[1], p_gcp_minus1=fit$pval.fullycausal[2],
         h2_z1=fit$h2.zscore[1], h2_z2=fit$h2.zscore[2])
writeLines(c(paste(names(ans),collapse="\t"),paste(sprintf("%.17g",ans),collapse="\t")),path)
