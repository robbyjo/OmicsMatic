# Independent paper-equation fit using the correlation-scale Schur complement.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
options(digits=17)
tab <- read.delim(args[1],stringsAsFactors=FALSE)
pops <- c("EAS","AFR","AMR","EUR")
sets <- lapply(pops,function(p) tab[tab$population==p,])
ids <- sets[[1]]$snp
stopifnot(all(vapply(sets,function(s) identical(s$snp,ids),logical(1))))
col <- function(name) do.call(cbind,lapply(sets,function(s) s[[name]]))
x <- col("beta_x"); sx <- col("se_x"); y <- col("beta_y"); sy <- col("se_y")
wald <- y/x
effect <- numeric(length(pops))
for(j in seq_along(pops)) {
    g <- summary(lm(y[,j]~x[,j],weights=1/sy[,j]^2))$coefficients
    effect[j] <- coef(lm(y[,j]~0+x[,j],weights=1/sy[,j]^2))[1]
    if(g[1,4]<0.05) {
        wald[,j] <- g[2,1]
        effect[j] <- g[2,1]
    }
}
sdw <- sqrt((sy^2+wald^2*sx^2)/x^2)
rho <- cor(wald/sdw)
delta <- sweep(wald,2,effect,"-")/sdw
result <- do.call(rbind,lapply(seq_len(length(pops)-1L),function(j) {
    a <- setdiff(seq_along(pops),j)
    projection <- solve(rho[a,a],rho[a,j])
    conditional_var_fraction <- as.numeric(1-crossprod(rho[a,j],projection))
    stopifnot(conditional_var_fraction>0)
    variance <- sdw[,j]^2*conditional_var_fraction
    centered <- wald[,j]-sdw[,j]*drop(delta[,a,drop=FALSE]%*%projection)
    beta <- weighted.mean(centered,1/variance)
    se <- sqrt(1/sum(1/variance))
    stat <- (beta/se)^2
    data.frame(population=pops[j],beta=beta,se=se,lr_chisq=stat,p_value=pchisq(stat,1,lower.tail=FALSE),
               log_p=pchisq(stat,1,lower.tail=FALSE,log.p=TRUE),
               auxiliary_min_eigen=min(eigen(rho[a,a],symmetric=TRUE,only.values=TRUE)$values),
               largest_auxiliary_sd_ratio=max(apply(sdw[,a,drop=FALSE],1,function(z) max(z)/min(z))))
}))
write.table(result,args[2],col.names=TRUE,row.names=FALSE,quote=FALSE,sep="\t")
