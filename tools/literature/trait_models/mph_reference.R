# Independent full-space reference. Java uses orthogonal residual contrasts.
args <- commandArgs(TRUE)
setwd(args[1])
options(digits=16)
tab <- read.delim("traits.tsv", check.names=FALSE)
strata <- read.delim("grms.tsv", stringsAsFactors=FALSE)
y <- tab$trait
x <- model.matrix(~age,data=tab)
n <- length(y)
grm <- function(prefix) {
    ids <- readLines(paste0(prefix, ".grm.iid"))
    idx <- match(tab$id, ids)
    f <- file(paste0(prefix,".grm.bin"), "rb")
    on.exit(close(f))
    m <- readBin(f,"integer",1,size=4,endian="little")
    wt <- readBin(f,"numeric",1,size=4,endian="little")
    a <- matrix(0,m,m)
    a[lower.tri(a,diag=TRUE)] <- readBin(f,"numeric",m*(m+1)/2,size=4,endian="little")/wt
    a[upper.tri(a)] <- t(a)[upper.tri(a)]
    a[idx,idx]
}
K <- c(lapply(strata$prefix,grm),list(diag(n)))
names(K) <- c(strata$name,"err")
size <- length(K)
combine <- function(v) Reduce("+", Map("*",K,as.list(v)))
projection <- function(w) {
    u <- w %*% x
    w - u %*% solve(crossprod(x,u),t(u))
}
trace.system <- function(p) {
    u <- lapply(K,function(k) p %*% k)
    sapply(u,function(a) sapply(u,function(b) sum(a*t(b))))
}
minque <- function(p) {
    z <- p %*% y
    rhs <- sapply(K,function(k) sum(z * (k %*% z)))
    solve(trace.system(p),rhs)
}
summarize <- function(v,vcov,file) {
    contrast <- rbind(diag(size),c(rep(1,size-1),0))
    frac <- as.vector(contrast %*% v)/sum(v)
    d <- (contrast - frac)/sum(v)
    table <- data.frame(component=c(names(K),"total_genetic"),
        variance=as.vector(contrast %*% v),se_variance=sqrt(diag(contrast %*% vcov %*% t(contrast))),
        fraction=frac,se_fraction=sqrt(diag(d %*% vcov %*% t(d))))
    write.table(table,file=file,quote=FALSE,sep="\t",row.names=FALSE)
}
p <- projection(diag(n))
v <- minque(p)
inv <- solve(trace.system(p))
vcov <- 2 * inv %*% trace.system(p %*% combine(v) %*% p) %*% inv
summarize(v,vcov,"he.tsv")
objective <- function(v) {
    u <- tryCatch(chol(combine(v)),error=function(e) NULL)
    if (is.null(u)) return(1e30)
    w <- chol2inv(u)
    logdet <- 2 * sum(log(diag(u))) + 2 * sum(log(diag(chol(crossprod(x,w %*% x)))))
    logdet + sum(y * (projection(w) %*% y))
}
gradient <- function(v) {
    p <- projection(solve(combine(v)))
    z <- p %*% y
    sapply(K,function(k) sum(p*k) - sum(z*(k %*% z)))
}
fit <- optim(rep(var(y)/size,size), objective, gradient, method="BFGS",
             control=list(reltol=1e-13,maxit=200))
stopifnot(fit$convergence==0, max(abs(gradient(fit$par))) < 0.001)
p <- projection(solve(combine(fit$par)))
summarize(fit$par,2*solve(trace.system(p)),"greml-ldms.tsv")
