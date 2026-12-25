# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla controls.R NEW_DIR
# Input construction only. Run each batch with coloc-signals --method susie
# --effects 5 --iterations 100 --p12 5e-6 --purity .5 --coverage .95 --overlap .5
# and the default p1 and p2. Use an independent output for each engine.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L || !nzchar(args[1]) || file.exists(args[1]))
    stop("Usage: Rscript --vanilla controls.R NEW_DIR (must not exist)")
out <- args[1]
versions <- vapply(c("coloc", "susieR"), function(pkg) {
    if (!requireNamespace(pkg, quietly=TRUE))
        stop("Missing ", pkg, ". Restore the reference library or skip these checks.")
    as.character(packageVersion(pkg))
}, character(1))
if (!versions["coloc"] %in% c("5.2.3", "6.0.3") || versions["susieR"] != "0.14.2")
    stop("Use coloc 5.2.3 or 6.0.3 with susieR 0.14.2, or skip the comparison.")
if (getRversion() != "4.6.1")
    warning("The reference environment uses R 4.6.1. Record the actual R version.")
message("R ", getRversion(), ", coloc ", versions["coloc"], ", susieR ", versions["susieR"])
options(OutDec=".")

# Round-trip each double and preserve exact SNP labels, including the LD header.
write_tsv <- function(dir, name, tab) {
    tab[] <- lapply(tab, function(x) {
        if (!is.double(x)) return(x)
        ifelse(is.na(x), NA_character_, sprintf("%.17g", x))
    })
    write.table(tab, file.path(dir, name), sep="\t", quote=FALSE, row.names=FALSE,
                na="NA", eol="\n", fileEncoding="UTF-8")
}

batch <- function(name, datasets, pairs) {
    dir <- file.path(out, name)
    stopifnot(dir.create(dir), !anyDuplicated(names(datasets)),
              !anyDuplicated(pairs$comparison), all(pairs$trait1 %in% names(datasets)),
              all(pairs$trait2 %in% names(datasets)), all(pairs$trait1 != pairs$trait2))
    rows <- lapply(names(datasets), function(id) {
        d <- datasets[[id]]
        snp <- unname(as.character(d$snp))
        stopifnot(length(snp) >= 2L, !anyDuplicated(snp), !anyNA(snp),
                  length(d$beta) == length(snp), length(d$varbeta) == length(snp),
                  all(is.finite(d$beta)), all(is.finite(d$varbeta)), all(d$varbeta > 0),
                  length(d$N) == 1L, d$N > 2, d$N == as.integer(d$N),
                  identical(snp, rownames(d$LD)), identical(snp, colnames(d$LD)),
                  isSymmetric(d$LD, tol=1e-10), all(diag(d$LD) == 1),
                  all(is.finite(d$LD)), all(abs(d$LD) <= 1))
        sdY <- s <- NA_real_
        if (d$type == "quant") {
            sdY <- d$sdY
            stopifnot(length(sdY) == 1L, is.finite(sdY), sdY > 0)
        } else {
            s <- d$s
            stopifnot(d$type == "cc", length(s) == 1L, s > 0, s < 1)
        }
        stats <- paste0(id, ".tsv")
        ld <- paste0(id, ".ld.tsv")
        write_tsv(dir, stats, data.frame(SNP=snp, beta=as.numeric(d$beta),
                                         varbeta=as.numeric(d$varbeta)))
        write_tsv(dir, ld, data.frame(SNP=snp, d$LD, check.names=FALSE))
        data.frame(trait=id, type=d$type, n=as.integer(d$N), sdY=sdY, s=s, stats=stats, ld=ld)
    })
    write_tsv(dir, "traits.tsv", do.call(rbind, rows))
    write_tsv(dir, "pairs.tsv", pairs)
}

# Simulated data distributed with coloc. The package's SuSiE vignette compares
# D3 and D4. Preserve the supplied LD, trait scale and statistics in every pair.
data("coloc_test_data", package="coloc")
keys <- paste0("D", 1:4)
example <- coloc_test_data[keys]
stopifnot(all(vapply(example, function(d) identical(d$snp, example[[1]]$snp), logical(1))))
pairs <- combn(keys, 2L)
stopifnot(dir.create(out))
batch("example", example,
      data.frame(comparison=paste(pairs[1,], pairs[2,], sep="_"),
                 group=pairs[1,], trait1=pairs[1,], trait2=pairs[2,]))

# Signed, positive-definite LD from an irregular AR(1) process with alternating
# signs. Each panel has its own correlation profile, sample size and noise.
# Two nearby proxies per lead keep posterior mass clustered in a small region.
synthetic <- function(index, phase, leads=integer(), effects=numeric(), cc=FALSE) {
    stopifnot(length(leads) == length(effects), all(leads %in% index))
    snp <- sprintf("v%03d", index)
    adjacent <- rep(.11 + .015 * phase, length(index) - 1L)
    for (lead in intersect(c(16L,60L,87L,115L,132L), index))
        adjacent[match(lead, index) + 0:1] <- c(.989, .977) - .001 * phase
    pos <- c(0, cumsum(-log(adjacent)))
    signs <- (-1)^index
    ld <- exp(-abs(outer(pos, pos, "-"))) * outer(signs, signs)
    dimnames(ld) <- list(snp, snp)
    z <- .08 * sin(.79 * index + phase) + .04 * cos(.31 * index + phase)
    if (length(leads))
        z <- z + drop(ld[, match(leads, index), drop=FALSE] %*% effects)
    n <- 7000L + phase * 300L
    freq <- .14 + ((index * 7L) %% 31L) / 100
    varbeta <- 1 / (2 * n * freq * (1 - freq))
    if (cc) varbeta <- varbeta / (.3 * .7)
    list(snp=snp, beta=z * sqrt(varbeta), varbeta=varbeta, LD=ld, N=n,
         type=if (cc) "cc" else "quant", sdY=if (!cc) 1, s=if (cc) .3)
}

# A vs C retains both components on each side. For A vs B only the signal at
# v060 on each side lies inside the shared window v041-v100. C vs B exercises
# two retained pairs. Neither D signal is in A. E has only weak background.
partial <- list(
    A=synthetic(1:100, 1L, c(16,60), c(8.1,-7.4)),
    B=synthetic(41:140, 2L, c(60,115), c(7.7,-8.3), cc=TRUE),
    C=synthetic(1:100, 3L, c(60,87), c(-8.0,7.2)),
    D=synthetic(41:140, 4L, c(115,132), c(-7.6,8.2)),
    E=synthetic(41:140, 5L)
)
batch("partial", partial,
      data.frame(comparison=c("full","one_retained","two_retained","all_trimmed","no_sets"),
                 group=c("complete","partial","partial","trimmed","weak"),
                 trait1=c("A","A","C","A","B"), trait2=c("C","B","B","D","E")))
