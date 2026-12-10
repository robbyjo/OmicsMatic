# Compare summary-statistic APEX models to explicit individual-level regression.
args <- commandArgs(TRUE)
if (!(length(args) %in% 2:4)) stop("Supply partitions, a new output directory, and optional raw or standardized trait units")
units <- if (length(args)>=3L) match.arg(args[3],c("raw","standardized")) else "raw"
lead_file <- if (length(args)==4L) args[4] else NULL
src <- args[1]
dst <- args[2]
if (!dir.create(dst, recursive=FALSE)) stop("Output directory must be new")
options(digits=17)
read_tsv <- function(path) read.delim(path,check.names=FALSE,stringsAsFactors=FALSE,comment.char="",quote="")
write_tsv <- function(x,name) write.table(x,file.path(dst,name),sep="\t",quote=FALSE,row.names=FALSE)
load_partition <- function(group) {
    path <- file.path(src,group)
    vcf <- file.path(path,"geno.vcf.gz")
    donors <- system2("bcftools",c("query","-l",shQuote(vcf)),stdout=TRUE)
    txt <- system2("bcftools",c("query","-f",shQuote("%CHROM:%POS:%REF:%ALT[\\t%GT]\\n"),shQuote(vcf)),stdout=TRUE)
    gen <- read.delim(text=txt,header=FALSE,colClasses="character",check.names=FALSE,quote="")
    map <- c("0|0"=0,"1|0"=1,"0|1"=1,"1|1"=2,"0/0"=0,"0/1"=1,"1/0"=1,"1/1"=2)
    G <- t(matrix(unname(map[as.matrix(gen[,-1])]),nrow=nrow(gen)))
    colnames(G) <- gen[[1]]
    rownames(G) <- donors
    exp <- read_tsv(gzfile(file.path(path,"expression.bed.gz")))
    cov <- read_tsv(file.path(path,"cov.tsv"))
    stopifnot(!anyNA(G),!anyDuplicated(donors),all(donors %in% names(exp)),all(donors %in% names(cov)))
    X <- cbind(intercept=1,t(as.matrix(cov[,donors,drop=FALSE])))
    colnames(X)[-1] <- cov[[1]]
    Y <- t(as.matrix(exp[,donors,drop=FALSE]))
    colnames(Y) <- exp[[4]]
    if (units=="standardized") Y <- scale(Y,center=TRUE,scale=TRUE)
    stopifnot(qr(X)$rank==ncol(X),all(is.finite(X)),all(is.finite(Y)))
    list(X=X,G=G,Y=Y,tss=setNames(exp[[3]],exp[[4]]),n=length(donors),df=length(donors)-ncol(X))
}
A <- load_partition("A")
B <- load_partition("B")
stopifnot(identical(dim(A$Y)[2],dim(B$Y)[2]),identical(colnames(A$G),colnames(B$G)),!length(intersect(rownames(A$G),rownames(B$G))))
Z <- rbind(cbind(A$X,matrix(0,A$n,ncol(B$X))),cbind(matrix(0,B$n,ncol(A$X)),B$X))
genome_pos <- as.integer(vapply(strsplit(colnames(A$G),":",fixed=TRUE),function(x) x[2],""))
scores <- covars <- marginal <- joint <- isolated <- list()
for (gene in sort(colnames(A$Y))) {
    subset <- which(abs(genome_pos-A$tss[[gene]])<=1000000)
    variants <- colnames(A$G)[subset]
    q <- list(A=A,B=B)
    fit_single <- list()
    mse <- c()
    for (group in names(q)) {
        D <- q[[group]]
        X <- D$X
        G <- D$G[,subset,drop=FALSE]
        y <- D$Y[,gene]
        qx <- qr(X)
        rg <- qr.resid(qx,G)
        ry <- qr.resid(qx,y)
        cross <- crossprod(rg)
        score <- as.vector(crossprod(rg,ry))
        rss <- sum(ry^2)
        mse[group] <- rss/D$df
        scores[[length(scores)+1L]] <- data.frame(gene=gene,study=group,build="GRCh38",variant=variants,
                    n=D$n,null_df=D$df,null_rss=rss,score=score,variance=diag(cross),row.names=NULL)
        ij <- which(upper.tri(cross),arr.ind=TRUE)
        covars[[length(covars)+1L]] <- data.frame(gene=gene,study=group,variant1=variants[ij[,1]],variant2=variants[ij[,2]],covariance=cross[ij])
        fit_single[[group]] <- t(vapply(seq_along(variants),function(j) {
            fit <- lm.fit(cbind(X,G[,j]),y)
            stopifnot(fit$rank==ncol(X)+1)
            b <- tail(fit$coef,1)
            v <- tail(diag(chol2inv(qr.R(fit$qr))),1)*sum(fit$residuals^2)/fit$df.residual
            c(b=unname(b),v=unname(v))
        },numeric(2)))
    }
    Y <- c(A$Y[,gene],B$Y[,gene])
    G <- rbind(A$G[,subset,drop=FALSE],B$G[,subset,drop=FALSE])
    w <- c(rep(1/mse["A"],A$n),rep(1/mse["B"],B$n))
    # Fit every tested common genotype effect directly to individual expression and study-specific covariates.
    fit_wls <- function(selected) {
        m <- cbind(Z,G[,selected,drop=FALSE])
        fit <- lm.wfit(m,Y,w)
        if (fit$rank!=ncol(m)) return(NULL)
        v <- chol2inv(qr.R(fit$qr))*sum(w*fit$residuals^2)/fit$df.residual
        idx <- ncol(Z)+seq_along(selected)
        b <- fit$coef[idx]
        se <- sqrt(diag(v))[match(idx,fit$qr$pivot)]
        data.frame(variant=variants[selected],beta=unname(b),se=unname(se),
                   p=2*pt(-abs(b/se),fit$df.residual),df=fit$df.residual,row.names=NULL)
    }
    univ <- do.call(rbind,lapply(seq_along(variants),fit_wls))
    var_inv <- 1/fit_single$A[,"v"]+1/fit_single$B[,"v"]
    ivw_beta <- (fit_single$A[,"b"]/fit_single$A[,"v"]+fit_single$B[,"b"]/fit_single$B[,"v"])/var_inv
    ivw_se <- sqrt(1/var_inv)
    marginal[[gene]] <- data.frame(gene=gene,variant=variants,ivw1_beta=ivw_beta,ivw1_se=ivw_se,
                ivw1_p=2*pt(-abs(ivw_beta/ivw_se),A$df+B$df-1),ivw0_beta=univ$beta,ivw0_se=univ$se,ivw0_p=univ$p)
    weighted_G <- G*sqrt(w)
    baseline <- colSums(qr.resid(qr(Z*sqrt(w)),weighted_G)^2)
    sel <- integer()
    entry <- numeric()
    for (step in seq_len(10)) {
        model <- cbind(Z,G[,sel,drop=FALSE])*sqrt(w)
        frac <- colSums(qr.resid(qr(model),weighted_G)^2)/baseline
        cand <- setdiff(which(frac>0.3),sel)
        if (!length(cand)) break
        pvals <- if (!length(sel)) univ$p[cand] else vapply(cand,function(j) tail(fit_wls(c(sel,j))$p,1),numeric(1))
        j <- which.min(pvals)
        if (length(sel) && pvals[j]>=1e-5) break
        sel <- c(sel,cand[j])
        entry <- c(entry,pvals[j])
    }
    if (length(sel)) {
        st <- fit_wls(sel)
        joint[[gene]] <- cbind(gene=gene,signal=seq_along(sel),steps=length(sel),st,
                              p_entry=entry,p_marginal=univ$p[sel],entry_passes=entry<1e-5)
    }
    # Independently fitted all-but-one comparisons for the actual upstream selection.
    if (!is.null(lead_file)) {
        leads <- read_tsv(lead_file)
        lead_names <- gsub("_",":",leads$variant[leads[["#gene"]]==gene],fixed=TRUE)
        active <- match(lead_names,variants)
        if (anyNA(active)) stop("An original lead is absent from the individual-level variants")
        if (length(active)>1L) for (held in active) {
            conditioned <- setdiff(active,held)
            candidates <- setdiff(seq_along(variants),conditioned)
            model <- cbind(Z,G[,conditioned,drop=FALSE])*sqrt(w)
            rsq <- 1-colSums(qr.resid(qr(model),weighted_G)^2)/baseline
            xn <- lapply(q,function(D) cbind(D$X,D$G[,subset[conditioned],drop=FALSE]))
            separate_Z <- rbind(cbind(xn$A,matrix(0,A$n,ncol(xn$B))),
                                cbind(matrix(0,B$n,ncol(xn$A)),xn$B))
            these <- lapply(candidates,function(k) {
                empty <- data.frame(gene=gene,target=variants[held],variant=variants[k],rsq=rsq[k],
                    hom_beta=NA_real_,hom_se=NA_real_,hom_p=NA_real_,hom_df=NA_real_,
                    het_beta=NA_real_,het_se=NA_real_,het_p=NA_real_,het_df=NA_real_,row.names=NULL)
                if (rsq[k]>0.8) return(empty)
                h <- tail(fit_wls(c(conditioned,k)),1)
                # Per-cohort conditional full-model residual variances determine the R helper's weights.
                m <- lapply(names(q),function(group) {
                    D <- q[[group]]
                    fit <- lm.fit(cbind(xn[[group]],D$G[,subset[k]]),D$Y[,gene])
                    if (fit$rank != ncol(xn[[group]])+1) stop("Singular conditional model in a partition")
                    c(w=fit$df.residual/sum(fit$residuals^2),df=fit$df.residual)
                })
                weights <- c(rep(m[[1]]["w"],A$n),rep(m[[2]]["w"],B$n))
                het <- lm.wfit(cbind(separate_Z,G[,k]),Y,weights)
                df <- unname(m[[1]]["df"]+m[[2]]["df"])
                beta <- unname(tail(het$coef,1))
                se <- sqrt(tail(diag(chol2inv(qr.R(het$qr))),1)*sum(weights*het$residuals^2)/df)
                empty[1,c("hom_beta","hom_se","hom_p","hom_df")] <- h[1,c("beta","se","p","df")]
                empty[1,c("het_beta","het_se","het_p","het_df")] <- list(beta,se,2*pt(-abs(beta/se),df),df)
                empty
            })
            isolated[[length(isolated)+1L]] <- do.call(rbind,these)
        }
    }
}
if (length(isolated)) write_tsv(do.call(rbind,isolated),"individual-isolated.tsv")
write_tsv(do.call(rbind,scores),"scores.tsv")
write_tsv(do.call(rbind,covars),"covariance.tsv")
write_tsv(do.call(rbind,marginal),"individual-marginal.tsv")
write_tsv(do.call(rbind,joint),"individual-joint.tsv")
