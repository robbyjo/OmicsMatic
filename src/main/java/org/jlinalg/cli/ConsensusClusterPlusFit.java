/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** The original package accepts a dist object on both legacy and modern R. */
final class ConsensusClusterPlusFit {
    private ConsensusClusterPlusFit() {}

    static final String SCRIPT = """
            options(digits=17, warn=1)
            pkg <- "ConsensusClusterPlus"
            if (!requireNamespace(pkg, quietly=TRUE) || packageVersion(pkg) != "1.50.0") {
              message("Install ConsensusClusterPlus 1.50.0 from Bioconductor 3.10 with its dependencies")
              quit(status=3L)
            }
            a <- commandArgs(TRUE)
            n <- as.integer(a[1])
            m <- as.integer(a[2])
            kmax <- as.integer(a[3])
            reps <- as.integer(a[4])
            fraction <- as.numeric(a[5])
            seed <- as.integer(a[6])
            adjust <- a[7]=="age-sex"
            neg <- as.integer(a[8])
            chosen <- as.integer(a[11])
            writeLines(c(R.version.string, paste(pkg,packageVersion(pkg)), paste(RNGkind(),collapse="/")), "versions.txt")
            x <- matrix(scan("matrix.txt", what=double(), quiet=TRUE), nrow=n, byrow=TRUE)
            if (ncol(x) != m+2*adjust) stop("Incorrect item matrix width")
            if (adjust) {
              age <- x[,1]
              sex <- x[,2]
              x <- x[,-(1:2),drop=FALSE]
            }
            if (neg>0) x[,neg] <- -x[,neg]
            y <- x
            if (adjust) {
              fit <- lm.fit(cbind(1,age,sex,age^2,age*sex,age^2*sex),x)
              if (fit$rank!=6L) stop("Age and sex design is rank deficient")
              y <- fit$residuals
              if (any(apply(y,2,sd)<=sqrt(.Machine$double.eps)*apply(x,2,sd))) stop("Residual variation is negligible")
            }
            colnames(y) <- paste0("item",seq_len(m))
            d <- as.dist(1-cor(y,method="pearson"))
            attr(d,"method") <- "pearson"
            if (!all(is.finite(d))) stop("Check item variation and correlations")
            fit <- ConsensusClusterPlus::ConsensusClusterPlus(d,maxK=kmax,reps=reps,pItem=fraction,pFeature=1,
                       clusterAlg="hc",distance="pearson",innerLinkage=a[9],finalLinkage=a[10],
                       title="figures",plot="pdf",seed=seed)
            # Replay the package's sorted, unweighted samples to distinguish zeros with no co-observations.
            set.seed(seed)
            seen <- matrix(0,m,m)
            for (rep in seq_len(reps)) {
              ii <- sort(sample(m,floor(m*fraction),replace=FALSE))
              seen[ii,ii] <- seen[ii,ii]+1
            }
            emit <- function(value,path) write.table(value,path,sep="\\t",row.names=FALSE,col.names=FALSE,quote=FALSE)
            emit(seen,"draws.txt")
            for (k in 2:kmax) {
              f <- fit[[k]]
              stopifnot(identical(names(f$consensusClass),colnames(y)),all(dim(f$consensusMatrix)==c(m,m)))
              emit(cbind(f$consensusClass,order(f$consensusTree$order),f$consensusMatrix),paste0("k",k,".txt"))
            }
            if (chosen>0) {
              cl <- fit[[chosen]]$consensusClass
              scores <- matrix(NA_real_,n,chosen)
              loading <- numeric(m)
              for (g in seq_len(chosen)) {
                cols <- which(cl==g)
                block <- if (a[12]=="input") x[,cols,drop=FALSE] else y[,cols,drop=FALSE]
                pc <- prcomp(block,center=TRUE,scale.=a[13]=="correlation",rank.=1L)
                anchor <- rowMeans(scale(x[,cols,drop=FALSE]))
                direction <- cor(pc$x[,1],anchor)
                if (!is.finite(direction) || abs(direction)<1e-10) stop("PC1 orientation is ambiguous")
                scores[,g] <- sign(direction)*as.vector(scale(pc$x[,1]))
                loading[cols] <- sign(direction)*pc$rotation[,1]
              }
              stopifnot(all(is.finite(scores)),all(is.finite(loading)))
              emit(scores,"pc.txt")
              emit(cbind(cl,loading),"rotation.txt")
            }
            """;
}
