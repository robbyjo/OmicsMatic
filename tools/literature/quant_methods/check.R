args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
setwd(args[1])
stopifnot(packageVersion("nnet")=="7.3-20",packageVersion("mice")=="3.20.0")
set.seed(305)
n <- 480
group <- factor(sample(c("WT","Low","High"), n, replace=TRUE), levels=c("WT","High","Low"))
age <- rnorm(n,57,13)
tmb <- rgamma(n,1.2,.3)
fga <- runif(n)
male <- rbinom(n,1,.54)
y <- cbind(0, -1.3+.6*(group=="Low")+.01*(age-50)+.02*tmb+.5*fga-.4*male, -1+.3*(group=="High")-.7*(group=="Low")+.3*male)
site <- factor(apply(y,1,function(l) sample(c("Bone","Brain","Liver"),1,prob=exp(l))))
d <- data.frame(id=paste0("P",seq_len(n)),site,group,age,tmb,fga,male)
write <- function(x,name) write.table(x,name,sep="\t",quote=FALSE,row.names=FALSE)
write(d,"tropism.tsv")
fit <- nnet::multinom(site~group+age+tmb+fga+male,data=d,maxit=3000,abstol=0,reltol=1e-14,trace=FALSE,Hess=TRUE)
stopifnot(fit$convergence==0)
s <- summary(fit)
b <- s$coefficients
se <- s$standard.errors
z <- b/se
grid <- expand.grid(site=rownames(b),term=sub("^group","",colnames(b)))
write(cbind(grid,beta=c(b),se=c(se),p=2*pnorm(-abs(c(z)))),"nnet.tsv")
write(data.frame(id=d$id,predict(fit,type="probs")),"fitted-ref.tsv")
v <- vcov(fit)
contrast <- lapply(rownames(b),function(label) {
  o <- paste0(label,":group",c("Low","High"))
  data.frame(site=label,beta=b[label,3]-b[label,2],se=sqrt(sum(v[o,o]*matrix(c(1,-1,-1,1),2))))
})
write(do.call(rbind,contrast),"contrast-ref.tsv")
set.seed(123)
N <- 200
l <- rnorm(N)
h <- 1.25*l+rnorm(N)
mat <- data.frame(id=sprintf("%04d",seq_len(N)),lipid=l,glucose=h,other=2*l-h+rnorm(N),age=round(runif(N,42,70)))
mat$lipid[seq(3,N,9)] <- NA_real_
mat$glucose[seq(1,N,7)] <- NA_real_
write(mat,"nmr.tsv")
num <- read.delim("nmr.tsv")[,-1]
colnames(num) <- paste0("V",1:4)
imp <- mice::mice(num,method=c("pmm","pmm","",""),m=4,maxit=6,donors=4,seed=765,printFlag=FALSE)
stopifnot(is.null(imp$loggedEvents))
for (i in 1:4) write(mice::complete(imp,i),paste0("ref-",i,".tsv"))
