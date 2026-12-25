# Independent control. Run via verify.py, which pins the authors' source first.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop("Supply the validated prediction script")
if (!requireNamespace("lme4", quietly=TRUE)) {
    message("SKIP3. Set R_LIBS to a library containing lme4 and rerun in a new folder.")
    quit(status=3L)
}
options(digits=17)
write_tsv <- function(x, file) write.table(x,file,sep="\t",quote=FALSE,row.names=FALSE)
# Only the equations are selected. The notebook placeholders and data paths are never evaluated.
source_lines <- readLines(args[1], warn=FALSE)
eq <- function(indices) eval(parse(text=source_lines[indices]),envir=parent.frame())
df <- read.delim("ancestry")
df_family <- df[!duplicated(df$Fam_ID),c("Fam_ID","n_sib")]
lmer <- lme4::lmer
VarCorr <- lme4::VarCorr
eq(c(24,29,33,34,35,38,39))
log <- trimws(readLines("upstream/result.log"))
i <- which(log=="Estimates of fixed effects:")
j <- which(log=="Variance-covariance matrix of the estimated fixed effects:")
stopifnot(length(i)==1L,length(j)==1L)
log <- log[nzchar(log)]
i <- which(log=="Estimates of fixed effects:")
j <- which(log=="Variance-covariance matrix of the estimated fixed effects:")
b <- read.table(text=log[(i+2):(j-1)])
S <- as.matrix(read.table(text=log[(j+1):(j+nrow(b))]))
stopifnot(identical(b$V1,c("mean",paste0("X_",2:5))), isSymmetric(unname(S)))
beta_within <- b[3,2]
beta_between <- b[4,2]
se_within <- b[3,3]
se_between <- b[4,3]
cov_bw <- S[3,4]
eq(c(50,59))
write_tsv(data.frame(mean_size=n,lambda=lambda,c=c_factor,estimate=expected_beta,
                     se=SE_expected_beta,version=as.character(packageVersion("lme4")),
                     R_version=as.character(getRversion())),"expected.tsv")

# Reassemble V from the original synthetic GRMs and the reported unconstrained scales.
d <- read.delim("design",check.names=FALSE)
N <- nrow(d)
grm <- function(name) {
    x <- matrix(0,N,N)
    x[upper.tri(x,diag=TRUE)] <- readBin(name,"numeric",n=N*(N+1)/2,size=4,endian="little")
    x[lower.tri(x)] <- t(x)[lower.tri(x)]
    x
}
vc <- read.table("upstream/result.hsq",header=TRUE,nrows=3)
stopifnot(identical(vc$Source,c("V(G1)","V(G2)","V(e)")))
V <- grm("ibd.grm.bin")*vc[1,2] + grm("family.grm.bin")*vc[2,2] + diag(vc[3,2],N)
colnames(V) <- d$id
write_tsv(data.frame(id=d$id,V[,N:1],check.names=FALSE),"V.tsv")
X <- as.matrix(d[,-(1:2)])
cov <- solve(crossprod(X,solve(V,X)))
beta <- drop(cov %*% crossprod(X,solve(V,d$y)))
write_tsv(data.frame(term=colnames(X),beta=beta,se=sqrt(diag(cov))),"fit.tsv")
write_tsv(data.frame(term=colnames(X),cov),"S.tsv")
w <- rbind(sum=c(0,0,1,1,0),difference=c(0,0,1,-1,0),adjusted=c(1,-0.5,0.2,0.6,-0.25))
write_tsv(data.frame(id=rep(rownames(w),each=5),term=colnames(X),weight=c(t(w))),"contrasts.tsv")
for (k in c("log","gls")) {
    m <- if (k=="log") S else cov
    a <- if (k=="log") b$V2 else beta
    est <- drop(w%*%a)
    se <- sqrt(diag(w%*%m%*%t(w)))
    z <- est/se
    write_tsv(data.frame(id=rownames(w),estimate=est,se=se,variance=se^2,z=z,p=2*pnorm(-abs(z)),
                         lower=est-qnorm(.975)*se,upper=est+qnorm(.975)*se),paste0(k,"-contrasts.tsv"))
}
