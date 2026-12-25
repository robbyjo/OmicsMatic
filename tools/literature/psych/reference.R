# SPDX-License-Identifier: GPL-3.0-or-later
# Compare with independently installed, version-specific R packages in separate processes.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
opt <- args[1]
root <- args[2]
source.dir <- args[3]
options(mc.cores=1L,warn=1L,digits=17L)
library(psych)
version <- c(legacy="2.1.9", ordinal="2.3.3", current="2.4.6.26")[[opt]]
stopifnot(packageDescription("psych")$Version == version)
write_tab <- function(t, name) {
 d <- as.data.frame(t,optional=TRUE)
 for(k in seq_along(d)) if(is.double(d[[k]])) d[[k]] <- sprintf("%.17g", d[[k]])
 write.table(d,file.path(root,paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE,eol="\n")
}
RNGkind("Mersenne-Twister","Inversion","Rejection")

read_matrix <- function(path) as.matrix(read.delim(path, row.names=1, check.names=FALSE))
write_tab(data.frame(R=R.version.string,psych=version,GPArotation=packageDescription("GPArotation")$Version,
                     mnormt=packageDescription("mnormt")$Version),paste0("version-",opt))
if (opt == "legacy") {
  S <- read_matrix(file.path(root,"p150.tsv"))
  k <- KMO(S)
  write_tab(k$Image,"image")
  colnames(k$ImCov) <- colnames(S)
  write_tab(k$ImCov,"image-covariance")
  write_tab(data.frame(trait=c("overall",colnames(S)), msa=c(k$MSA,k$MSAi)), "kmo")
}
if (opt == "ordinal") {
  set.seed(130)
  latent <- rnorm(240)
  X <- sapply(c(.5,.75,.8,1),function(k) as.integer(cut(k*latent+rnorm(240),c(-Inf,-.9,-.3,.6,1.2,Inf))))
  colnames(X) <- paste0("Q",1:4)
  partial <- X
  partial[1:10,1] <- NA
  partial[41:57,2] <- NA
  mixed <- partial
  mixed[,2] <- 1L + as.integer(mixed[,2] > 2)
  mixed[,4] <- pmin(mixed[,4],3L)
  sparse <- mixed[1:60,]
  for(key in c("complete","partial","mixed","sparse")) {
    d <- switch(key,complete=X,partial=partial,mixed=mixed,sparse=sparse)
    write_tab(d,paste0(key,"-input"))
    rho <- psych::polychoric(d)$rho
    stopifnot(all(is.finite(rho)))
    write_tab(rho,paste0(key,"-rho"))
    h <- hclust(dist(rho),method="complete")
    write_tab(data.frame(left=h$merge[,1],right=h$merge[,2],height=h$height),paste0(key,"-tree"))
    write_tab(data.frame(trait=colnames(rho)[h$order]),paste0(key,"-order"))
  }
}
if (opt == "current") {
  S <- read_matrix(file.path(source.dir,"p131.tsv"))
  for (i in 4:5) {
    # n=16 is a numerical check suggested by ST5, not a participant count.
    f <- psych::fa(S, nfactors=i, fm="ml", rotate="oblimin", n.obs=16)
    name <- paste0("p131-",i,"-")
    write_tab(unclass(f$loadings),paste0(name,"loadings"))
    write_tab(unclass(f$Structure),paste0(name,"structure"))
    write_tab(f$Phi,paste0(name,"phi"))
    write_tab(f$weights,paste0(name,"weights"))
    write_tab(data.frame(communality=f$communality,uniqueness=f$uniquenesses,ml_psi=1-f$communalities),
              paste0(name,"traits"))
    write_tab(data.frame(df=f$dof,objective=f$objective,RMSR=f$rms,fit.off=f$fit.off,df_RMSR=f$crms,
                         chisq=f$STATISTIC,PVAL=f$PVAL,BIC=f$BIC),paste0(name,"fit"))
  }
  n <- 240
 set.seed(250)
 z1 <- rnorm(n,mean=4); z2 <- .3*z1+rnorm(n)
 x <- .2*z1-.5*z2+rnorm(n,mean=1)
 m <- .7*x-.4*z1+.2*z2+rnorm(n)
 y <- -.5*x+.8*m+.33*z1-.82*z2+rnorm(n)
 d <- data.frame(X=x,M=m,Y=y,Z1=z1,Z2=z2)
 write_tab(d,"data")
 for(i in 0:2){
   z <- if(i==0)NULL else paste0("Z",seq_len(i))
   set.seed(125)
   f <- mediate(y="Y",x="X",m="M",z=z,data=d,plot=FALSE,n.iter=500)
   est <- c(f$a,f$b,f$c,f$cprime["X",1],f$ab)
   write_tab(data.frame(term=c("a","b","total","direct","indirect"),estimate=est),paste0("coefficients",i))
   write_tab(data.frame(iteration=1:500,indirect=f$boot.values[,1],product=f$boot.values[,2]),paste0("bootstrap",i))
   write_tab(data.frame(n=n,iterations=500,seed=125,mean=f$boot$mean[1],sd=f$boot$sd[1],
              lower=f$boot$ci[1,1],upper=f$boot$ci[2,1]),paste0("summary",i))
   slope <- function(data) {
     A <- cbind(1,as.matrix(data[,c("X",z),drop=FALSE]))
     a <- lm.fit(A,data$M)$coefficients[2]
     tot <- lm.fit(A,data$Y)$coefficients[2]
     b <- lm.fit(cbind(A,data$M),data$Y)$coefficients
     c(a,b[length(b)],tot,b[2],a*b[length(b)])
   }
   set.seed(125)
   checks <- replicate(500,slope(d[sample.int(n,replace=TRUE),]))
   cat("mediate",i,"est",est,"maxerr",max(abs(est - slope(d))),max(abs(f$boot.values[,1] - checks[5,])),"\n")
   stopifnot(max(abs(est - slope(d)))<1e-10,max(abs(f$boot.values[,1] - checks[5,])) < 1e-10)
 }
}
