# SPDX-License-Identifier: GPL-3.0-or-later
# Base R. The verifier pins both the upstream source and the public fitted object.
argv <- commandArgs(TRUE)
stopifnot(length(argv) == 1L)
options(digits=17, scipen=999)
write_tsv <- function(x, file)
    write.table(x, file, sep="\t", quote=FALSE, row.names=FALSE)

# Independent synthetic oracle. Enumerate all joint assignments. Evaluate the original
# Poisson and binomial likelihoods at eta=1, then divide by the normalized conditional
# gamma density there. This integrates eta exactly without a copy-sum recurrence.
dp <- c(14, 21, 9)
nv <- c(3, 10, 0)
v <- paste0("v",seq_along(dp))
st <- data.frame(k=c(1,2,2), m=c(1,1,2))
pr <- matrix(c(3,7,4,1,2,5,8,3,1),nrow=3,byrow=TRUE)
write_tsv(data.frame(sample="example", mutation=v, DP=dp, NV=nv), "oracle.counts")
write_tsv(do.call(rbind, lapply(seq_along(dp),function(i)
    data.frame(mutation=v[i], st, n=pr[i,]))), "oracle.prior")
write_tsv(data.frame(purity=.6, error=.1, shape=4, rate=.5, maximum=2), "oracle.options")

assignments <- as.matrix(expand.grid(rep(list(1:3),length(dp))))
config_density <- function(index,p,what="weight",x=0) {
    shape <- 4+sum(dp)
    rate <- 0.5
    # purity Beta(13.8,9.2) has mean 0.6 and standard deviation 0.1
    lp <- dbeta(p,13.8,9.2,log=TRUE) + dgamma(1,4,rate=.5,log=TRUE)
    for(i in seq_along(index)) {
        h <- index[i]
        lambda <- 2*(1-p)+p*st$k[h]
        rate <- rate+lambda
        lp <- lp + log(pr[i,h]/sum(pr[i,])) +
              dpois(dp[i],lambda,log=TRUE) +
              dbinom(nv[i],dp[i],p*st$m[h]/lambda,log=TRUE)
    }
    weight <- exp(lp-dgamma(1,shape,rate=rate,log=TRUE))
    switch(what, weight=weight, eta=weight*shape/rate,
           p=weight*p, eta_cdf=weight*pgamma(x,shape,rate=rate))
}
integrals <- function(what="weight", upper=1, x=0) {
    apply(assignments,1,function(a)
        integrate(function(p) config_density(a,p,what,x),0,upper,
                  abs.tol=1e-25,rel.tol=1e-11)$value)
}
w <- integrals()
normalizer <- sum(w)
probs <- do.call(rbind,lapply(seq_along(dp),function(i)
    data.frame(mutation=v[i],st,probability=sapply(1:3,function(h)
        sum(w[assignments[,i]==h])/normalizer))))
write_tsv(probs, "oracle.states")
pm <- uniroot(function(x) sum(integrals(upper=x))/normalizer-0.5,c(0,1),tol=1e-12)$root
em <- uniroot(function(x) sum(integrals("eta_cdf",x=x))/normalizer-0.5,c(0,100),tol=1e-12)$root
write_tsv(data.frame(purity_mean=sum(integrals("p"))/normalizer,
                     purity_median=pm, eta_mean=sum(integrals("eta"))/normalizer,
                     eta_median=em),"oracle.summary")

# Use whole samples with tumor-specific or PANCA gene priors. No filtering by fit,
# posterior summaries or state calls. Only ordinal labels leave this R process.
stopifnot(identical(load(argv[1]), "MSK_PAAD_output"))
x <- MSK_PAAD_output
d <- as.data.frame(x$input)
states <- as.data.frame(x$priors_k_m)
eta <- as.data.frame(x$priors_eta)
K <- x$parameters$k_max
stopifnot(K==8, x$parameters$purity_error==0.05)
i <- 0L
for(id in unique(d$sample)) {
    z <- d[d$sample==id,,drop=FALSE]
    if(nrow(z)<2 || nrow(z)>5) next
    tt <- unique(z$tumor_type)
    stopifnot(length(tt)==1, length(unique(z$purity))==1)
    prior <- lapply(z$gene,function(g){
        a <- states[which(states$gene==g & states$tumor_type==tt),]
        if(!nrow(a)) a <- states[which(states$gene==g & states$tumor_type=="PANCA"),]
        a <- a[a$k<=K,c("k","m","n")]
        if(nrow(a)!=K*(K+1)/2) return(NULL)
        a[order(a$k,a$m),]
    })
    if(any(lengths(prior)==0)) next
    e <- eta[eta$tumor_type==tt,]
    stopifnot(nrow(e)==1)
    i <- i+1L
    name <- paste0("example",i)
    ids <- paste0("v",seq_len(nrow(z)))
    write_tsv(data.frame(sample=name,mutation=ids,DP=z$DP,NV=z$NV),paste0(name,".counts"))
    write_tsv(do.call(rbind,lapply(seq_along(prior),function(j)
        data.frame(mutation=ids[j],prior[[j]]))),paste0(name,".prior"))
    write_tsv(data.frame(purity=z$purity[1],error=x$parameters$purity_error,
                         shape=e$alpha_eta,rate=e$beta_eta,maximum=K),paste0(name,".options"))
    write_tsv(data.frame(mutation=ids,map_k=z$map_k,map_m=z$map_m),paste0(name,".calls"))
    write_tsv(data.frame(purity_median=z$purity_map[1],eta_median=z$eta_map[1]),
              paste0(name,".summary"))
    if(i==5L) break
}
stopifnot(i==5L)
