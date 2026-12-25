# SPDX-License-Identifier: GPL-3.0-or-later
# Base R controls for the pinned, synthetic PLINK batch example. Run via verify_batch.py.
options(digits=17)
mode <- commandArgs(TRUE)
stopifnot(length(mode)==1L, mode %in% c("prepare", "compare"))
writeTsv <- function(x, name) {
    for (i in which(vapply(x, is.double, logical(1)))) {
        v <- x[[i]]
        x[[i]] <- ifelse(is.na(v), "NA", sprintf("%.17g", v))
    }
    write.table(x, name, quote=FALSE, row.names=FALSE, sep="\t")
}

x <- read.delim("batch.tsv", check.names=FALSE, na.strings="NA")
traits <- c("levelA", "levelB", "levelC")
covars <- c("age", "sex", paste0("pc", 1:10))
stopifnot(identical(names(x), c("fid", "iid", covars, traits)), nrow(x)==500L)
map <- read.delim("map.tsv", stringsAsFactors=FALSE)
stopifnot(identical(map$trait, traits))
chosen <- function(name) {
    spec <- map$covariates[match(name, map$trait)]
    if (spec=="none") character() else strsplit(spec, ",", fixed=TRUE)[[1]]
}
if (mode=="prepare") {
    for (method in c("midpoint", "blom", "trait-int")) {
        offset <- if (method=="blom") 0.375 else 0.5
        z <- x[c("fid", "iid")]
        for (trait in traits) {
            if (method=="trait-int") {
                # The analysis sample is trait-specific. Missing genotypes are removed later.
                ok <- complete.cases(x[c(chosen(trait), trait)])
                values <- x[ok, trait]
            } else {
                ok <- complete.cases(x[c(covars, trait)])
                fit <- lm.fit(cbind(1, as.matrix(x[ok, covars])), log(x[ok, trait]))
                stopifnot(fit$rank==length(covars)+1L)
                values <- fit$residuals
            }
            ranks <- rank(values, ties.method="average")
            score <- rep(NA_real_, nrow(x))
            score[ok] <- qnorm((ranks-offset)/(length(ranks)+1-2*offset))
            z[[trait]] <- score
        }
        writeTsv(z, paste0(method, ".tsv"))
    }
    quit(status=0)
}

# Decode the fixture directly in SNP-major order, counting the first BIM allele.
fam <- read.table("test.fam")
bim <- read.table("test.bim", stringsAsFactors=FALSE)
n <- nrow(fam)
m <- nrow(bim)
sampleKey <- function(fid, iid) paste(fid, iid, sep="/")
ix <- match(sampleKey(fam$V1, fam$V2), sampleKey(x$fid, x$iid))
stopifnot(n==500L, identical(sort(ix), seq_len(n)), !anyDuplicated(bim$V2))
bytes <- as.integer(readBin("test.bed", raw(), n=file.size("test.bed")))
stopifnot(identical(bytes[1:3], c(108L, 27L, 1L)), length(bytes)==3L + m*n/4L)
codes <- bitwAnd(bitwShiftR(rep(bytes[-(1:3)], each=4L), rep(c(0L,2L,4L,6L), n*m/4L)), 3L)
g <- matrix(c(2, NA_real_, 1, 0)[1L+codes], nrow=n, dimnames=list(NULL,bim$V2))
a <- x[ix, ]
prepared <- lapply(c(midpoint="midpoint", blom="blom", "trait-int"="trait-int"), function(method) {
    z <- read.delim(paste0(method, ".tsv"))
    stopifnot(identical(z[c("fid","iid")], x[c("fid","iid")]))
    z[ix, ]
})
jobs <- read.delim("panels.tsv", stringsAsFactors=FALSE)
fits <- list()
for (i in seq_len(nrow(jobs))) {
    job <- jobs[i, ]
    fixed <- if (job$fixed=="-") character() else strsplit(job$fixed, ",", fixed=TRUE)[[1]]
    design <- matrix(1, nrow=n, ncol=1)
    if (job$scale=="log") {
        y <- log(a[[job$trait]])
        design <- cbind(design, as.matrix(a[covars]))
    } else {
        y <- prepared[[job$scale]][[job$trait]]
        if (job$scale=="trait-int") {
            cols <- chosen(job$trait)
            if (length(cols)) design <- cbind(design, as.matrix(a[cols]))
        }
    }
    design <- cbind(design, g[,fixed,drop=FALSE])
    base <- complete.cases(design, y)
    for (id in setdiff(bim$V2, fixed)) {
        ok <- base & is.finite(g[,id])
        fit <- lm.fit(cbind(design[ok,,drop=FALSE], g[ok,id]), y[ok])
        # A monomorphic marker is expected to fail the rank check in every panel.
        if (fit$rank < ncol(design)+1L) next
        k <- fit$rank
        stopifnot(k==ncol(design)+1L, fit$df.residual>0L)
        beta <- unname(fit$coefficients[k])
        pos <- match(k, fit$qr$pivot)
        se <- sqrt(chol2inv(qr.R(fit$qr))[pos,pos] * sum(fit$residuals^2) / fit$df.residual)
        tval <- beta/se
        logp <- log(2) + pt(-abs(tval), fit$df.residual, log.p=TRUE)
        fits[[length(fits)+1L]] <- data.frame(label=job$label, scale=job$scale, trait=job$trait, round=job$round,
            id=id, eligible=sum(base), n=sum(ok), df=fit$df.residual, beta=beta, se=se,
            t=tval, p=exp(logp), neg_log10_p=-logp/log(10))
    }
}
results <- do.call(rbind, fits)
writeTsv(results, "lm.tsv")
# Correct the entire family of reportable tests, including all three traits.
global <- results[results$scale=="trait-int", c("trait","id","p","neg_log10_p")]
stopifnot(nrow(global)>0, setequal(global$trait, traits), !anyDuplicated(global[c("trait","id")]))
global$fdr <- p.adjust(global$p, method="BH")
global$neg_log10_fdr <- -log10(global$fdr)
writeTsv(global, "global.tsv")
