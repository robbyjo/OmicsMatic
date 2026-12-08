# Rscript native_compare.R /path/to/RE2C /path/to/omicsmatic.jar /new/stage java
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 4L)
source_dir <- normalizePath(args[1]); jar <- normalizePath(args[2]); dest <- args[3]; java <- args[4]
stopifnot(!dir.exists(dest), dir.create(dest), file.exists(file.path(source_dir, "R", "LS.R")))
library(compiler)
source(file.path(source_dir, "R", "LS.R"))
options(digits=17)
set.seed(20261208)
cases <- list(independent=diag(3L), positive=matrix(.38,5,5) + diag(.62,5),
              signed=toeplitz((-.55)^(0:7)), near_collinear=matrix(.999,3,3) + diag(.001,3))
errors <- list()
for (name in names(cases)) {
    rho <- cases[[name]]; n <- nrow(rho); m <- 480L
    dir <- file.path(dest, name); stopifnot(dir.create(dir))
    b <- matrix(rnorm(m*n, 0, .24), m, n)
    se <- exp(matrix(runif(m*n, log(.02), log(.8)), m, n))
    masks <- matrix(runif(m*n) > .25, m, n)
    for (i in seq_len(m)) if (sum(masks[i,]) < 2) masks[i, sample(n, 2)] <- TRUE
    b[!masks] <- NA_real_; se[!masks] <- NA_real_
    input <- data.frame(variant=paste0("fixture_",seq_len(m)))
    for (k in seq_len(n)) {
        input[[paste0("beta",k)]] <- b[,k]; input[[paste0("se",k)]] <- se[,k]
    }
    input_file <- file.path(dir, "input.tsv"); matrix_file <- file.path(dir,"matrix.tsv"); out <- file.path(dir,"fit")
    write.table(input, input_file, sep="\t", quote=FALSE, row.names=FALSE, col.names=TRUE)
    write.table(rho, matrix_file, sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
    rc <- system2(java, c("-jar", shQuote(jar),"re2c","lin-sullivan","--input",shQuote(input_file),
                          "--correlation",shQuote(matrix_file),"--out",shQuote(out)), stdout=file.path(dir,"stdout"), stderr=file.path(dir,"stderr"))
    stopifnot(rc == 0)
    got <- read.delim(file.path(out, "results.tsv"))
    stopifnot(identical(got$variant, input$variant), identical(got$studies, as.integer(rowSums(masks))))
    oracle <- t(vapply(seq_len(m), function(i) {
        keep <- masks[i,]; x <- b[i,keep]; s <- se[i,keep]; R <- rho[keep,keep]; V <- (s %o% s)*R
        ref <- LS_R(x,s,R)
        inv <- solve(V); v <- 1/sum(inv); pooled <- sum(inv %*% x)*v
        residual <- x-pooled; q <- drop(crossprod(residual,inv %*% residual))
        c(pooled,v,sqrt(v),pooled/sqrt(v),ref[3],q,pchisq(q,length(x)-1,lower.tail=FALSE),ref[1:2])
    }, numeric(9)))
    logdiff <- function(x,y) {
        stopifnot(identical(x==0,y==0))
        nonzero <- x>0; max(abs(log10(x[nonzero])-log10(y[nonzero])))
    }
    round_ok <- sum(round(got$beta,2) == oracle[,8] & round(got$variance,2) == oracle[,9])
    b_err <- max(abs(got$beta-oracle[,1])); v_err <- max(abs(got$variance/oracle[,2]-1))
    se_err <- max(abs(got$se/oracle[,3]-1)); z_err <- max(abs(got$z-oracle[,4]))
    p_err <- logdiff(got$p,oracle[,5]); q_err <- max(abs(got$q-oracle[,6])/pmax(1,oracle[,6]))
    qp_err <- logdiff(got$q_p,oracle[,7])
    stopifnot(round_ok==m, b_err<1e-9, v_err<1e-9, se_err<1e-9, z_err<1e-7,
              p_err<1e-6, q_err<1e-8, qp_err<1e-6)
    errors[[name]] <- data.frame(scenario=name, rows=m, observed_masks=nrow(unique(masks)), rounded_source_pairs=round_ok,
        max_abs_beta=b_err,max_rel_variance=v_err,max_rel_se=se_err,max_abs_z=z_err,
        max_abs_log10_p=p_err,max_scaled_q=q_err,max_abs_log10_q_p=qp_err,source_p_underflows=sum(oracle[,5]==0))
}
report <- do.call(rbind, errors)
write.table(report,file.path(dest,"comparison.tsv"),quote=FALSE,row.names=FALSE,sep="\t")
print(report)
