# SPDX-License-Identifier: GPL-3.0-or-later
# Compare the Wald SE at two points on the same Firth iteration path.
# PLINK 2 checks convergence before forming the next adjusted information
# matrix. Its final coefficient and the matrix used for its reported SE
# can therefore describe successive iterates. See plink2_glm_logistic.cc,
# FirthRegressionConstrainedD and FirthComputeSecondWeightsD.
# Independent base R calculations on the synthetic sparse marker.
root <- commandArgs(trailingOnly=TRUE)[1]
for (profile in c("shared","partial")) {
    d <- file.path(root, profile)
    read <- function(f) read.delim(file.path(d,f),colClasses="character",na.strings="NA",check.names=FALSE)
    a <- read("cohort.tsv")
    fam <- read.table(file.path(d,"test.fam"),colClasses="character")
    bim <- read.table(file.path(d,"test.bim"),colClasses="character")
    key <- function(f,i) paste(f,i,sep="/")
    a <- a[match(key(fam$V1,fam$V2),key(a$fid,a$iid)),]
    stopifnot(nrow(a)==500, !anyNA(a$iid),bim[101,2]=="sparse",bim[101,5]=="A")
    b <- readBin(file.path(d,"test.bed"),"integer",n=3+125*102,size=1,signed=FALSE)
    idx <- seq_len(nrow(a))-1L
    g <- c(2,NA,1,0)[1L+(b[4L+100*125+idx%/%4] %/% (4^(idx%%4)))%%4L]
    pcs <- sapply(a[paste0("pc",1:10)],as.numeric)
    out <- read("output-firth/results.tsv")
    for (label in c("before11","after10","before9")) {
        trait <- a[[label]]
        trait[trait=="."] <- NA
        y <- as.numeric(trait)-as.integer(profile=="partial")
        kept <- complete.cases(pcs,y)
        x <- cbind(1,g[kept],scale(pcs[kept,]))
        y <- y[kept]
        keep <- complete.cases(x)
        x <- x[keep,]
        y <- y[keep]
        obs <- out[out$id=="sparse" & out$stratum==label,]
        upstream <- read(paste0("firth-",label,"-base.Y.glm.firth"))
        ref <- upstream[upstream$ID=="sparse",]
        stopifnot(nrow(obs)==1, nrow(ref)==1, sum(x[,2])==as.numeric(obs$a1_count),sum(y)==as.numeric(obs$cases))
        theta <- rep(0,ncol(x))
        previous <- -Inf
        previous.step <- Inf
        converged <- FALSE
        for (i in 0:100) {
            eta <- as.vector(x %*% theta)
            p <- plogis(eta)
            w <- p*(1-p)
            info <- crossprod(x,w*x)
            h <- w*rowSums((x%*%solve(info))*x)
            score <- crossprod(x,y-p+h*(0.5-p))
            obj <- sum(y*eta-log1p(exp(eta)))+sum(log(diag(chol(info))))
            if (!converged && previous.step<=1e-5 && max(abs(score))<1e-5 && obj-previous<1e-5) {
                refse <- se
                refbeta <- theta[2]
                iteration <- i
                converged <- TRUE
            }
            inv <- solve(crossprod(x,(w*(1+h))*x))
            se <- sqrt(inv[2,2])
            step <- as.vector(inv %*% score)
            if (max(abs(step))<1e-12) break
            step <- step/max(1,max(abs(step))/5)
            theta <- theta+step
            previous <- obj
            previous.step <- max(abs(step))
        }
        stopifnot(converged, i<100)
        # Test against the precision of the printed SE, then independently
        # check the tighter solution against Java's unrounded output.
        stopifnot(abs(refse-as.numeric(ref[["LOG(OR)_SE"]]))<=5e-6,
                  abs(refbeta-log(as.numeric(ref$OR)))<=6e-6,
                  abs(se-as.numeric(obs$se))<=1e-8, abs(theta[2]-as.numeric(obs$beta))<=1e-8)
        line <- c(profile,label,iteration,i,sprintf("%.15g",c(refse,as.numeric(ref[["LOG(OR)_SE"]]),se,as.numeric(obs$se),refbeta,log(as.numeric(ref$OR)),theta[2],as.numeric(obs$beta))))
        cat(paste(line,collapse="\t"),"\n",sep="")
    }
}
