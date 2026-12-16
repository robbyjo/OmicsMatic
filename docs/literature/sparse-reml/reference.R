# Supply an empty working directory, an unmodified upstream function file
# and the adjacent Example.R from the pinned repository. See docs/sparse-reml.md.
args <- commandArgs(trailingOnly=TRUE)
d <- normalizePath(args[[1]], mustWork=TRUE)
src <- file.path(d,"sparseREML_v0.6_toshare.R")
ex <- file.path(d,"Example.R")
options(digits=17)
stopifnot(file.copy(src,basename(src),overwrite=FALSE))
writeModel <- function(fit, label) {
    stopifnot(!is.null(fit))
    values <- c(fit$N, fit$nparam, fit$logLik, fit$BIC, fit$AIC, fit$Vp,
                fit$VC, fit$h2_g, fit$COV_VC, fit$FixedEffect)
    stopifnot(all(is.finite(values)))
    writeLines(sprintf("%.17g",values),paste0(label,".txt"))
    history <- cbind(fit$logLik_history,fit$Param_history[,-1])
    write.table(history,paste0(label,".history"),row.names=FALSE,col.names=FALSE)
    print(label)
    print(fit$h2_g)
}
if (length(args)==1) {
    source(ex)
    writeModel(model_ACE,"example")
} else {
    source(src)
}
set.seed(28121)
# Each family has three relatives plus an unrelated singleton.
# Distinct relationships and varying diagonals exercise non-commuting kernels.
m <- 2400
n <- 4*m
first <- seq(0,n-1,by=4)
diagValue <- runif(n,0.96,1.05)
r <- runif(m,0.051,0.54)
r[1:200] <- 0.05
u <- runif(m,0.1,0.47)
v <- pmin(0.53,0.22+0.3*r)
iid <- sprintf("IID%06d",seq_len(n))
fid <- rep(seq_len(m),each=4)
G <- rbind(cbind(0:(n-1),0:(n-1),diagValue),
           cbind(first,first+1,r),cbind(first+1,first+2,u),cbind(first,first+2,v),
           cbind(first+2,first+3,rep(0.049,m)))
x <- matrix(rnorm(n*3),n,3)
writeRows <- function(a,path,shuffle=FALSE) {
    if(shuffle) a <- a[sample(nrow(a)),,drop=FALSE]
    write.table(a,path,quote=FALSE,row.names=FALSE,col.names=FALSE,sep="\t",na="NA")
}
writeRows(data.frame(fid,iid),"panel.grm.id")
writeRows(G,"panel.grm.sp")
x[seq(4,n,by=88),1] <- NA
writeRows(data.frame(fid,iid,x),"panel.cov",TRUE)
noise <- matrix(rnorm(n),n,1)
for (model in c("AE","AAE","AME","ACE")) {
    y <- as.numeric(1.0 + 0.4*x[,2] - 0.2*x[,3])
    for (i in seq_len(m)) {
        k <- first[i]+1:4
        D <- diag(diagValue[k])
        D[1,2] <- D[2,1] <- r[i]
        D[2,3] <- D[3,2] <- u[i]
        D[1,3] <- D[3,1] <- v[i]
        global <- 0.4 * D + 0.5*diag(4)
        if(model=="AAE") global <- global+0.1*D^2
        if(model=="AME") {
            A <- D
            A[A>0] <- A[A>0]*log(A[A>0])/log(0.5)
            global <- global+0.07*A
        }
        if(model=="ACE") global <- global+0.08*(D>0)
        y[k] <- y[k] + t(chol(global)) %*% noise[k]
    }
    y[seq(1,n,by=344)] <- NA
    writeRows(data.frame(fid,iid,y),paste0(model,".phen"),TRUE)
    for (alg in c("ML","AI-REML")) {
        for (policy in c("paper","source")) {
            label <- paste(model,alg,policy,sep="-")
            fit <- sparseREML("panel",paste0(model,".phen"),"panel.cov",model=model,
                             algorithm=alg,GRM_range=c(if (policy=="paper") 0.05000000000000001 else 0.05,2),
                             verbose=FALSE)
            writeModel(fit,label)
        }
    }
}
writeLines(c(R.version.string,paste("MASS",packageVersion("MASS")),
             paste("Matrix",packageVersion("Matrix"))),"versions.txt")
