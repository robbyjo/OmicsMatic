# SPDX-License-Identifier: GPL-3.0-or-later
# Numerical controls for blocked limma fits. No participant data or P182 refit.
# Rscript --vanilla reference.R NEW_DIRECTORY
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L, !file.exists(args[1]), dir.create(args[1]))
out <- args[1]
library(limma)
stopifnot(packageVersion("limma")=="3.68.5", packageVersion("statmod")=="1.5.3")
options(digits=17, scipen=0)
put <- function(d,name,value)
    write.table(value,file.path(d,paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
matrixfile <- function(d,name,key,value) {
    tab <- data.frame(id=rownames(value),value,check.names=FALSE)
    names(tab)[1] <- key
    put(d,name,tab)
}

# Independently check the block covariance before any contrasts or moderation.
# Compare a few rows against GLS using directly solved normal equations.
check.gls <- function(f,y,x,block,rho,w) {
    V <- rho*outer(block,block,"==")
    diag(V) <- 1
    check <- function(a,b) stopifnot(isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=1e-8)))
    check(f$cov.coefficients,solve(crossprod(x,solve(V,x))))
    for(i in c(1L,nrow(y)%/%2L,nrow(y))) {
        cov <- if(is.null(w)) V else V/sqrt(outer(w[i,],w[i,]))
        precision.x <- solve(cov,x)
        unscaled <- solve(crossprod(x,precision.x))
        beta <- unscaled %*% crossprod(precision.x,y[i,])
        residual <- y[i,]-as.vector(x %*% beta)
        s2 <- crossprod(residual,solve(cov,residual))/(ncol(y)-ncol(x))
        check(f$coefficients[i,],beta)
        check(f$stdev.unscaled[i,],sqrt(diag(unscaled)))
        check(f$sigma[i]^2,s2)
    }
}

one <- function(key,y,x,block,w=NULL,cm=NULL,trend=FALSE,lfc=NULL,trim=.15,
                fixed=NULL,counts=NULL,source="synthetic") {
    d <- file.path(out,key)
    stopifnot(dir.create(d),identical(colnames(y),rownames(x)),length(block)==ncol(y),
              all(is.finite(y)),all(is.finite(x)),qr(x)$rank==ncol(x),
              ncol(y)>ncol(x)+2L,!anyNA(block),!anyDuplicated(colnames(y)),
              !anyDuplicated(rownames(y)),!anyDuplicated(colnames(x)))
    matrixfile(d,"expression","feature",y)
    matrixfile(d,"design","sample",x)
    put(d,"block",data.frame(sample=colnames(y),block=block))
    if(!is.null(counts)) matrixfile(d,"counts","feature",counts)
    if(!is.null(w)) {
        stopifnot(identical(dimnames(w),dimnames(y)),all(is.finite(w)),all(w>0))
        matrixfile(d,"weights","feature",w)
    }
    if(!is.null(cm)) {
        stopifnot(identical(rownames(cm),colnames(x)),qr(cm)$rank==ncol(cm))
        matrixfile(d,"contrasts","term",cm)
    }
    if(is.null(fixed)) {
        # limma 3.68.5 calls statmod mixedModel2Fit with only.varcomp=TRUE,
        # maxit=20. Use the returned, clipped Fisher transforms unchanged.
        dc <- duplicateCorrelation(y,design=x,block=block,weights=w,trim=trim)
        rho <- dc$consensus.correlation
        z <- dc$atanh.correlations
        stopifnot(length(z)==nrow(y),is.finite(rho),
                  abs(rho-tanh(mean(z,trim=trim,na.rm=TRUE)))<1e-12)
        if(key %in% c("singletons","subjects"))
            stopifnot(rho==0,all(z==0))
        put(d,"correlation",data.frame(feature=rownames(y),rho=tanh(z),atanh=z))
    } else {
        rho <- fixed
    }
    stopifnot(abs(rho)<1, 1+(max(table(block))-1)*rho>0)
    put(d,"settings",data.frame(trend=trend,lfc=if(is.null(lfc)) NA_real_ else lfc,
        mode=if(is.null(fixed)) "estimated" else "fixed",trim=trim,rho=rho,source=source))
    f <- lmFit(y,design=x,weights=w,block=block,correlation=rho)
    check.gls(f,y,x,block,rho,w)
    if(!is.null(cm)) f <- contrasts.fit(f,cm)
    b <- if(is.null(lfc)) eBayes(f,trend=trend) else treat(f,lfc=lfc,trend=trend)
    n <- nrow(y)
    m <- ncol(b)
    stopifnot(all(is.finite(b$coefficients)),all(is.finite(b$p.value)),
              all(b$df.residual==ncol(y)-ncol(x)))
    put(d,"variance",data.frame(feature=rownames(y),mean=b$Amean,
        df_residual=b$df.residual,variance=b$sigma^2,df_prior=b$df.prior,
        prior=b$s2.prior,posterior=b$s2.post,df_total=b$df.total))
    flat <- function(z) as.vector(t(z))
    q <- vapply(seq_len(m),function(j) p.adjust(b$p.value[,j],"BH"),numeric(n))
    put(d,"results",data.frame(feature=rep(rownames(y),each=m),test=rep(colnames(b),n),
        estimate=flat(b$coefficients),unscaled_se=flat(b$stdev.unscaled),
        moderated_se=flat(b$stdev.unscaled*sqrt(b$s2.post)),t=flat(b$t),
        p=flat(b$p.value),p_bh=flat(q),B=if(is.null(lfc)) flat(b$lods) else NA,
        effect_prior=if(is.null(lfc)) rep(b$var.prior,n) else NA))
    if(is.null(lfc)) {
        joint <- classifyTestsF(b,fstat.only=TRUE)
        put(d,"joint",data.frame(feature=rownames(y),df1=attr(joint,"df1"),
            df2=attr(joint,"df2"),F=b$F,p=b$F.p.value,p_bh=p.adjust(b$F.p.value,"BH")))
    }
    cat(key,n,ncol(y),length(unique(block)),m,rho,sum(q<=.05),source,"\n")
    invisible(rho)
}

# Unbalanced repeated blocks, including singleton subjects and interleaved visits.
set.seed(182)
sizes <- c(2,3,1,3,4,2,1,3,2,2)
n <- sum(sizes)
g <- 160L
ix <- sample.int(n)
id <- rep(seq_along(sizes),sizes)[ix]
block <- paste0("donor",id)
visit <- (sequence(sizes)-1L)[ix]
x <- cbind(Intercept=1,group=as.integer(id%%2L==0),visit=visit,score=rnorm(n))
rownames(x) <- paste0("s",ix)
effect <- rep(c(-1.6,0,.8,0,0),length.out=g)
sd <- exp(rnorm(g,-.35,.48))
latent <- matrix(rnorm(g*length(sizes)),g)[,id]
y <- rnorm(g,5,1.4)+sd*(.68*latent+matrix(rnorm(g*n),g))+
    outer(effect,x[,"group"])+outer(rev(effect)/3,visit)
dimnames(y) <- list(paste0("f",seq_len(g)),rownames(x))
w <- matrix(runif(g*n,.45,1.85),g,n,dimnames=dimnames(y))
cm <- cbind(group_minus_visit=c(0,1,-1,0),average=c(0,.5,.5,0))
rownames(cm) <- colnames(x)
one("unbalanced",y,x,block)
one("weighted",y,x,block,w,cm,trend=TRUE)
one("trim25",y,x,block,trim=.25)
one("fixed_negative",y,x,block,w,cm,fixed=-.22)
one("fixed_positive",y,x,block,cm=cm,fixed=.48)
# The following control triggers limma's explicit all-singleton zero fallback.
one("singletons",y,x,rownames(x),cm=cm)

# Fully paired observations with one column at each visit per subject. Weight
# estimates come from an initial ordinary voom fit, without a block parameter.
g <- 240L
pairs <- 12L
id <- rep(sample.int(pairs),2)
after <- rep(0:1,each=pairs)
block <- paste0("person",id)
x <- cbind(Intercept=1,after=after)
rownames(x) <- paste0(block,"_v",after)
mu <- rnorm(g,6,1.1)+matrix(rnorm(g*pairs,sd=.45),g)[,id]+
    outer(rep(c(0,0,1.4,-1.1,0),length.out=g),after)
counts <- matrix(rnbinom(length(mu),mu=as.vector(2^mu),size=rep(exp(rnorm(g,3,.6)),2*pairs)),
                 g,dimnames=list(paste0("gene",seq_len(g)),rownames(x)))
vv <- voom(counts,design=x,plot=FALSE)
dimnames(vv$weights) <- dimnames(counts)
cm <- matrix(c(0,1),2,1,dimnames=list(colnames(x),"after_minus_before"))
one("paired_voom",vv$E,x,block,vv$weights,cm,counts=counts,source="synthetic_voom")
one("paired_treat",vv$E,x,block,vv$weights,cm,lfc=log2(1.5),source="synthetic_voom")
# P182 used a 1.2-fold threshold on a log2 scale. Retain the 1.5 control above.
one("paired_grade",vv$E,x,block,vv$weights,cm,lfc=log2(1.2),source="synthetic_voom")
# With subject indicators in the design there is no remaining block effect.
indicators <- model.matrix(~0+factor(block))
colnames(indicators) <- paste0("id",seq_len(pairs))
xx <- cbind(indicators,after=after)
rownames(xx) <- rownames(x)
cc <- matrix(c(rep(0,pairs),1),pairs+1,1,dimnames=list(colnames(xx),"after_minus_before"))
one("subjects",vv$E,xx,block,cm=cc,source="synthetic_voom")

# Measured numerical control only. Reshape datasets::ChickWeight by matching
# the ordinal of complete records within each diet. Each row contains four
# independent trajectories. Within each block of a row, all three observations
# belong to one chick. Artificial feature rows do not represent an omics assay.
cw <- as.data.frame(datasets::ChickWeight)
days <- c(4,10,16)
diet <- levels(cw$Diet)
series <- lapply(diet,function(k) {
    d <- cw[cw$Diet==k & cw$Time %in% days,]
    index <- sort(unique(as.integer(as.character(d$Chick))))
    trajectories <- t(vapply(index,function(i) {
        z <- d[as.character(d$Chick)==as.character(i),]
        stopifnot(!anyDuplicated(z$Time))
        z$weight[match(days,z$Time)]
    },numeric(length(days))))
    trajectories[complete.cases(trajectories),,drop=FALSE]
})
stopifnot(length(diet)==4L,all(vapply(series,nrow,integer(1))>=8L))
y <- log2(do.call(cbind,lapply(series,function(z) z[1:8,,drop=FALSE])))
day <- rep(days,length(diet))
block <- rep(paste0("diet",diet),each=length(days))
x <- cbind(Intercept=1,mid=as.integer(day==10),late=as.integer(day==16))
rownames(x) <- paste0(block,"_d",day)
dimnames(y) <- list(paste0("trajectory",seq_len(nrow(y))),rownames(x))
cm <- matrix(c(0,0,1),3,1,dimnames=list(colnames(x),"late_minus_early"))
one("measured",y,x,block,cm=cm,source="ChickWeight_reshaped")
