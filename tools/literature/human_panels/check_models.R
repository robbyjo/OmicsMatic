# Rscript check_models.R mr_methods.R NEW_OUTPUT
# Verify source pins in methods.json before running. These are synthetic controls.
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==2, dir.create(a[2]), packageDescription("mixmeta")$Version=="1.2.0")
suppressPackageStartupMessages(library(mixmeta))
source(a[1])
set.seed(271828)
options(digits=17)
save_tsv <- function(x, name) write.table(x, file.path(a[2], paste0(name, ".tsv")),
                                          quote=FALSE, sep="\t", row.names=FALSE)
design <- do.call(rbind, lapply(1:12, function(j) {
  g <- sample(rep(0:2, c(51+j,24+j,8+j)))
  age <- rnorm(length(g),55,10)
  sex <- rbinom(length(g),1,.5)
  y <- age*.05+sex*.33+rnorm(length(g),.7*g,1+(j/15)*g)
  data.frame(marker=j, id=seq_along(g), g, age, sex, y)
}))
save_tsv(design,"vqtl")
for (adj in c(FALSE, TRUE)) {
  res <- lapply(split(design,design$marker), function(data) {
    y <- if (adj) resid(lm(y~age+sex, data=data)) else data$y
    g <- data$g
    z <- abs(y-ave(y,g,FUN=median))
    bf <- anova(lm(z~factor(g)))
    drm <- coef(summary(lm(z~g)))
    data.frame(bf_f=bf[1,4],bf_p=bf[1,5],drm_beta=drm[2,1],drm_se=drm[2,2],
               drm_t=drm[2,3],drm_p=drm[2,4])
  })
  save_tsv(do.call(rbind,res), if(adj) "adjusted" else "unadjusted")
}
cohorts <- do.call(rbind,lapply(1:12, function(j) {
  data.frame(contrast=j, study=c("A","B"), beta=c(j/10,j/10+if(j%%2==0) .05 else 1+j/10),
             se=c(.12+j/120,.23+j/180))
}))
save_tsv(cohorts,"cohorts")
models <- list()
for (d in split(cohorts,cohorts$contrast)) {
  for (method in c("fixed","reml")) {
    m <- mixmeta(beta ~ 1, S=se^2, data=d, method=method)
    b <- as.numeric(coef(m))
    s <- sqrt(vcov(m)[1,1])
    models[[length(models)+1]] <- data.frame(contrast=d$contrast[1],model=method,effect=b,se=s,
                                          p=2*pnorm(-abs(b/s)),tau2=if(method=="fixed") 0 else m$Psi[1,1])
  }
}
save_tsv(do.call(rbind,models),"pool")
results <- list()
for (i in 1:10) {
  n <- 2*i+1
  variant <- paste0("rs",1:n)
  R <- toeplitz((if (i%%2) .72 else -.46)^(0:(n-1)))
  colnames(R) <- variant
  exp_df <- data.frame(beta=rnorm(n),ses=runif(n,.05,.5))
  out_df <- data.frame(beta=rnorm(n),ses=runif(n,.05,.5))
  fit <- mr_pca(exp_df,out_df,R)
  d <- prcomp(outer(exp_df$beta/out_df$ses,exp_df$beta/out_df$ses)*R,scale=FALSE)$sdev^2
  k <- which(cumsum(d/sum(d))>.99)[1]
  results[[i]] <- data.frame(variants=n,components=k,beta=fit[1],se=fit[2],p=fit[3])
  save_tsv(data.frame(variant,beta_x=exp_df$beta,beta_y=out_df$beta,se_y=out_df$ses),paste0("mr",i))
  save_tsv(data.frame(id=variant,R),paste0("ld",i))
}
save_tsv(do.call(rbind,results),"pca")
