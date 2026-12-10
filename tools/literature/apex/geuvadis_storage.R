# Fit the full joint regression equations with either donor-derived or stored sufficient statistics.
args <- commandArgs(TRUE)
if (length(args)!=5) stop("Supply standardized scores, decoded directory, individual AB1 table, original AB1 directory, new output")
if (!dir.create(args[5])) stop("Output directory must be new")
options(digits=17)
tab <- function(p,...) read.delim(p,check.names=FALSE,quote="",comment.char="",...)
sc <- tab(file.path(args[1],"scores.tsv"))
cv <- tab(file.path(args[1],"covariance.tsv"))
oracle <- tab(args[3])
load_pair <- function(g,s) {
    pref <- file.path(args[2],paste0("full-",g,"-",s,"-"))
    V <- as.matrix(tab(paste0(pref,"XtX.tsv"),row.names=1))
    rownames(V) <- chartr("_",":",rownames(V))
    colnames(V) <- chartr("_",":",colnames(V))
    u <- tab(paste0(pref,"Xty.tsv"))
    d <- tab(paste0(pref,"scalars.tsv"))
    keys <- rownames(V)
    U <- setNames(u$Xty,chartr("_",":",u$variant))[keys]
    b <- sc[sc$gene==g & sc$study==s,]
    e <- cv[cv$gene==g & cv$study==s,]
    stopifnot(setequal(b$variant,keys),all(keys==colnames(V)),!anyNA(U))
    A <- matrix(0,length(keys),length(keys),dimnames=list(keys,keys))
    diag(A) <- b$variance[match(keys,b$variant)]
    ij <- cbind(match(e$variant1,keys),match(e$variant2,keys))
    stopifnot(!anyNA(ij),length(unique(b$null_rss))==1)
    A[ij] <- e$covariance
    A[ij[,2:1,drop=FALSE]] <- e$covariance
    list(exact=list(V=A,U=setNames(b$score,b$variant)[keys],S=b$null_rss[1],df=b$null_df[1]),
         stored=list(V=V,U=U,S=d$yty,df=d$n_samples-d$n_covariates))
}
mix <- function(pair,mode) {
    if (mode=="individual") return(pair$exact)
    if (mode=="stored") return(pair$stored)
    x <- pair$exact
    x[[mode]] <- pair$stored[[mode]]
    x
}
regress <- function(V,U,S,df) {
    inv <- chol2inv(chol(V))
    b <- drop(inv %*% U)
    rss <- S-sum(U*b)
    stopifnot(rss>0,df>0)
    se <- sqrt(diag(inv)*rss/df)
    unname(c(tail(b,1),tail(se,1),2*pt(-abs(tail(b/se,1)),df),df,rss))
}
estimate <- function(q,vars) {
    k <- length(vars)
    V <- lapply(q,function(d) d$V[vars,vars,drop=FALSE])
    U <- lapply(q,function(d) unname(d$U[vars]))
    S <- vapply(q,"[[",numeric(1),"S")
    df0 <- vapply(q,"[[",numeric(1),"df")
    w <- df0/S
    pooled <- V[[1]]*w[1]+V[[2]]*w[2]
    z <- pooled[-k,k]
    rsq <- sum(z*solve(pooled[-k,-k,drop=FALSE],z))/pooled[k,k]
    if (rsq>0.8) return(c(0,0,1,0,0,0,1,0))
    h <- regress(pooled,U[[1]]*w[1]+U[[2]]*w[2],sum(S*w),sum(df0)-k)
    local <- lapply(seq_along(q),function(i) regress(V[[i]],U[[i]],S[i],df0[i]-k))
    weights <- vapply(local,function(x) x[4]/x[5],numeric(1))
    # Study-specific predictors for conditioning alleles; both studies share the target coefficient.
    size <- 2*(k-1)+1
    block <- matrix(0,size,size)
    rhs <- numeric(size)
    for (i in seq_along(q)) {
        ix <- c(seq_len(k-1)+(i-1)*(k-1),size)
        block[ix,ix] <- block[ix,ix,drop=FALSE]+weights[i]*V[[i]]
        rhs[ix] <- rhs[ix]+weights[i]*U[[i]]
    }
    t <- regress(block,rhs,sum(S*weights),sum(df0-k))
    c(h[1:4],t[1:4])
}
obs <- lapply(c("homogeneous","heterogeneous"),function(mode) {
    t <- tab(file.path(args[4],paste0("ab1-",mode,".tsv")))
    key <- paste(t$gene,chartr("_",":",t$held_out),chartr("_",":",t$variant))
    stopifnot(!anyDuplicated(key))
    x <- t[match(paste(oracle$gene,oracle$target,oracle$variant),key),]
    stopifnot(!anyNA(x$gene))
    x
})
results <- delta <- list()
for (gene in unique(oracle$gene)) {
    pair <- lapply(c("A","B"),function(st) load_pair(gene,st))
    for (i in seq_along(pair)) {
        m <- pair[[i]]
        delta[[length(delta)+1]] <- data.frame(gene=gene,study=c("A","B")[i],variants=nrow(m$stored$V),
            max_covariance_error=max(abs(m$stored$V-m$exact$V)),max_score_error=max(abs(m$stored$U-m$exact$U)),
            null_rss_difference=m$stored$S-m$exact$S)
    }
    ix <- which(oracle$gene==gene)
    leads <- unique(oracle$target[ix])
    for (mode in c("individual","V","U","S","stored")) {
        q <- lapply(pair,mix,mode=mode)
        pr <- t(vapply(ix,function(j) estimate(q,c(setdiff(leads,oracle$target[j]),oracle$variant[j])),numeric(8)))
        for (i in 1:2) {
            label <- c("hom","het")[i]
            o <- obs[[i]][ix,]
            sentinel <- o$status!="OK"
            x <- pr[,1:4+(i-1)*4,drop=FALSE]
            actual <- as.matrix(o[,c("beta","se","pvalue","df")])
            err <- abs(x-actual)
            err[,3] <- abs(log10(x[,3])-log10(actual[,3]))
            results[[length(results)+1]] <- data.frame(gene=gene,model=label,representation=mode,rows=length(ix),
                sentinel=sum(sentinel),correct_status=sum((x[,4]==0)==sentinel),max_abs_beta=max(err[,1]),
                max_abs_se=max(err[,2]),max_abs_log10p=max(err[,3]),max_abs_df=max(err[,4]),
                fields_within_1e_8=sum(apply(err,1,max)<1e-8))
            if (mode=="individual") {
                reference <- as.matrix(oracle[ix,paste0(label,c("_beta","_se","_p","_df"))])
                stopifnot(max(abs(x[!sentinel,]-reference[!sentinel,]))<1e-8)
            }
            if (mode=="stored") stopifnot(all(err<1e-8),all((x[,4]==0)==sentinel))
        }
    }
}
for (n in c("delta","results")) write.table(do.call(rbind,get(n)),file.path(args[5],paste0(n,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
