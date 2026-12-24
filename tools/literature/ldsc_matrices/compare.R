# SPDX-License-Identifier: GPL-3.0-or-later
# Independent check using complex-step derivatives and base R maximum likelihood.
args <- commandArgs(TRUE)
options(digits=17, scipen=0)
read_matrix <- function(file) {
    as.matrix(read.delim(file, row.names=1, check.names=FALSE, quote="", comment.char=""))
}
write_table <- function(x, name) {
    write.table(x, name, sep="\t", quote=FALSE, row.names=FALSE)
}
write_matrix <- function(x, labels, name) {
    colnames(x) <- labels
    write_table(data.frame(id=labels, x, check.names=FALSE), name)
}
risk <- new.env(parent=emptyenv())
load(args[1], envir=risk)
data <- risk$LDSCoutput_risk_taking
stopifnot(identical(colnames(data$S), c("speeding","drinking","smoking","sexual_partners")))
for (key in c("risk", "ldsc", "nonperfect4", "hierarchical6")) {
    if (key == "risk") {
        S <- data$S
        V <- data$V
        dir.create(key)
    } else {
        root <- if (key == "ldsc") key else file.path(args[2],key)
        S <- read_matrix(file.path(root,"S.tsv"))
        V <- read_matrix(file.path(root,"V.tsv"))
        if (key != "ldsc") dir.create(key)
    }
    labels <- colnames(S)
    ij <- outer(labels,labels,paste,sep=":")
    allpairs <- t(ij)[lower.tri(S,diag=TRUE)]
    pairs <- t(ij)[lower.tri(S)]
    stopifnot(length(allpairs)==nrow(V), isSymmetric(unname(S)), isSymmetric(unname(V)))
    if (key != "risk") stopifnot(identical(colnames(V),allpairs), identical(rownames(V),allpairs))
    setwd(key)
    if (key != "ldsc") {
        write_matrix(S, labels, "S.tsv")
        write_matrix(V, allpairs, "V.tsv")
        S <- read_matrix("S.tsv")
        V <- read_matrix("V.tsv")
    }
    x <- S[lower.tri(S,diag=TRUE)]
    # Apply the transformation to complex inputs without using the Java gradient.
    transform_moments <- function(x) {
        y <- matrix(0i, nrow(S), ncol(S))
        y[lower.tri(y,diag=TRUE)] <- x
        r <- y / sqrt(outer(diag(y),diag(y)))
        r[lower.tri(y)]
    }
    h <- 1e-20
    J <- apply(diag(length(x)),2,function(e) Im(transform_moments(x+1i*h*e))/h)
    W <- J %*% V %*% t(J)
    r <- cov2cor(S)
    rg <- r[lower.tri(r)]
    fixed <- sqrt(diag(V)[match(pairs,allpairs)]) / sqrt(outer(diag(S),diag(S)))[lower.tri(S)]
    stats <- function(value, se) {
        z <- value/se
        data.frame(se, z, p=2*pnorm(-abs(z)), lower=value-qnorm(.975)*se,
                   upper=value+qnorm(.975)*se, neg_log10_p=-(log(2)+pnorm(-abs(z),log.p=TRUE))/log(10))
    }
    write_matrix(r,labels,"ref-R.tsv")
    write_matrix(W,pairs,"ref-V_rg.tsv")
    write_table(data.frame(pair=pairs,rg,stats(rg,sqrt(diag(W))),fixed_scale_se=fixed),
                "ref-correlations.tsv")
    ix <- combn(seq_along(pairs),2)
    a <- ix[1,]
    b <- ix[2,]
    L <- diag(length(pairs))[a,] - diag(length(pairs))[b,]
    d <- drop(L %*% rg)
    ids <- paste0("contrast",seq_along(d))
    write_table(data.frame(ID=ids,LEFT=pairs[a],RIGHT=pairs[b]),"contrasts.tsv")
    write_table(data.frame(id=ids,left=pairs[a],right=pairs[b],difference=d,
                           stats(d,sqrt(diag(L %*% W %*% t(L)))),covariance=W[cbind(a,b)]),
                "ref-differences.tsv")
    fit <- factanal(covmat=S, factors=1, rotation="none")
    write_table(data.frame(trait=labels,uniqueness=fit$uniquenesses,
                           communality=1-fit$uniquenesses,Factor1=abs(fit$loadings[,1])),
                "ref-loadings.tsv")
    setwd("..")
}
