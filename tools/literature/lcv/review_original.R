# Run the privately installed original on one sorted, allele-matched two-trait panel.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4)
panel <- normalizePath(args[1])
source_dir <- normalizePath(args[2])
threshold <- as.numeric(args[3])
out <- args[4]
stopifnot(!file.exists(out),is.finite(threshold),threshold>0)
x <- data.table::fread(cmd=paste("gzip -dc",shQuote(panel)),nThread=1,showProgress=FALSE)
stopifnot(identical(names(x),c("CHR","BP","SNP","L2","Z1","Z2")),!is.unsorted(x$CHR),!anyDuplicated(x$SNP))
stopifnot(all(vapply(split(x$BP,x$CHR),function(p)!is.unsorted(p),logical(1))))
setwd(source_dir)
source("RunLCV.R")
r <- RunLCV(x$L2,x$Z1,x$Z2,no.blocks=100,crosstrait.intercept=1,ldsc.intercept=1,
            sig.threshold=threshold,n.1=1,n.2=1,intercept.12=0)
values <- c(zscore=r$zscore,p_gcp_zero=r$pval.gcpzero.2tailed,gcp=r$gcp.pm,gcp_se=r$gcp.pse,
            rho=r$rho.est,rho_se=r$rho.err,p_gcp_plus1=r$pval.fullycausal[1],
            p_gcp_minus1=r$pval.fullycausal[2],h2_z1=r$h2.zscore[1],h2_z2=r$h2.zscore[2])
stopifnot(length(values)==10,all(is.finite(values)))
writeLines(c(paste(names(values),collapse="\t"),paste(sprintf("%.17g",values),collapse="\t")),out)
