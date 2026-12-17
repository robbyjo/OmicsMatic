# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla reference.R NEW_DIRECTORY
# Independent synthetic reference for the coloc-signals Java command.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !nzchar(args[1L]))
    stop("Usage: Rscript --vanilla reference.R NEW_DIRECTORY")
out <- args[1L]
for (pkg in c("coloc", "susieR")) {
    if (!requireNamespace(pkg, quietly = TRUE))
        stop("Install the required R package in this library: ", pkg)
}
versions <- vapply(c("coloc", "susieR"), function(p) as.character(packageVersion(p)), "")
if (!versions[["coloc"]] %in% c("5.2.3", "6.0.3") || versions[["susieR"]] != "0.14.2")
    stop("Use coloc 5.2.3 or 6.0.3 with susieR 0.14.2")
message("coloc ", versions[["coloc"]], ", susieR ", versions[["susieR"]])
if (file.exists(out) || !dir.create(out, recursive = FALSE))
    stop("Use a NEW output directory under an existing writable parent")
options(OutDec = ".")
set.seed(23271)

write_tsv <- function(x, name) {
    # Explicitly format doubles because write.table can otherwise round to 15 digits.
    x[] <- lapply(x, function(v) if (is.double(v)) sprintf("%.17g", v) else v)
    write.table(x, file.path(out, name), sep = "\t", quote = FALSE,
                row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}
read_tsv <- function(name) {
    read.delim(file.path(out, name), quote = "", comment.char = "", check.names = FALSE,
               stringsAsFactors = FALSE, fileEncoding = "UTF-8")
}

# An irregularly spaced AR(1) process gives a positive definite LD matrix.
# Most adjacent markers are weakly correlated. Each signal has two nearby proxies.
i <- seq_len(120L)
ids <- sprintf("S%03d", i)
signals <- list(A = c(12L, 57L), B = c(12L, 79L), C = c(34L, 101L))
effects <- list(A = c(8.4, -7.3), B = c(-8.2, 7.0), C = c(8.0, -7.1))
adjacent <- rep(0.16, length(ids) - 1L)
for (lead in unique(unlist(signals))) adjacent[lead + 0:1] <- c(0.985, 0.978)
axis <- c(0, cumsum(-log(adjacent)))
ld <- exp(-abs(outer(axis, axis, "-")))
dimnames(ld) <- list(ids, ids)
write_tsv(data.frame(SNP = ids, ld, check.names = FALSE), "ld.tsv")

# Effects and LD use the same allele direction. The P-value alternative
# describes the same marginal Z magnitudes, with no signed effects supplied.
n <- 8000L
maf <- 0.15 + ((i * 7L) %% 31L) / 100
variance <- 1 / (2 * n * maf * (1 - maf))
traits <- names(signals)
for (trait in traits) {
    phase <- match(trait, traits)
    noise <- 0.07 * sin(i * 0.81 + phase) + 0.03 * cos(i * 0.27 + phase)
    z <- drop(ld[, signals[[trait]]] %*% effects[[trait]]) + noise
    write_tsv(data.frame(SNP = ids, beta = z * sqrt(variance), varbeta = variance),
              paste0(trait, "-beta.tsv"))
    write_tsv(data.frame(SNP = ids, pvalues = 2 * pnorm(-abs(z)), MAF = maf),
              paste0(trait, "-pvalue.tsv"))
}
tags <- c("susie", "abf", "pvalue")
for (tag in tags) {
    suffix <- if (tag == "pvalue") "-pvalue.tsv" else "-beta.tsv"
    manifest <- data.frame(trait = traits, type = "quant", n = n, sdY = 1, s = NA,
                           stats = paste0(traits, suffix), ld = if (tag == "susie") "ld.tsv" else NA)
    write_tsv(manifest, paste0(tag, ".tsv"))
}
write_tsv(data.frame(comparison = c("AB", "AC", "BC"), group = c("Gene1", "Gene1", "Gene2"),
                     trait1 = c("A", "A", "B"), trait2 = c("B", "C", "C")), "pairs.tsv")

# Fit exclusively from the emitted files, with the same SNP identities and order as Java.
read_trait <- function(row, tag) {
    dat <- read_tsv(row$stats)
    stopifnot(identical(dat$SNP, ids))
    d <- list(snp = dat$SNP, type = row$type, N = row$n, sdY = row$sdY)
    if (tag == "pvalue") {
        d$pvalues <- dat$pvalues
        d$MAF <- dat$MAF
    } else {
        d$beta <- dat$beta
        d$varbeta <- dat$varbeta
    }
    if (tag != "susie") return(d)
    mat <- read_tsv(row$ld)
    d$LD <- as.matrix(mat[, -1L])
    rownames(d$LD) <- mat$SNP
    stopifnot(identical(rownames(d$LD), d$snp), identical(colnames(d$LD), d$snp))
    fit <- coloc::runsusie(d, L = 5, coverage = 0.95, min_abs_corr = 0.5,
                           maxit = 100, repeat_until_convergence = FALSE)
    stopifnot(isTRUE(fit$converged), length(fit$sets$cs_index) >= 2L)
    fit
}

check_mass <- function(p) {
    stopifnot(length(p) > 0L, all(is.finite(p)), all(p >= 0 & p <= 1), abs(sum(p) - 1) <= 1e-10)
}
compare <- function(pair, fits, tag) {
    a <- fits[[pair$trait1]]
    b <- fits[[pair$trait2]]
    if (tag == "susie") {
        res <- coloc::coloc.susie(a, b, overlap.min = 0.5, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
        summary <- as.data.frame(res$summary)
        # Upstream numbers the SNP posterior columns by summary row, whereas
        # idx1 and idx2 retain the corresponding original SuSiE effect indexes.
        columns <- paste0("SNP.PP.H4.row", seq_len(nrow(summary)))
        stopifnot(nrow(summary) == length(a$sets$cs_index) * length(b$sets$cs_index),
                  all(summary$idx1 %in% a$sets$cs_index), all(summary$idx2 %in% b$sets$cs_index),
                  !anyDuplicated(summary[c("idx1", "idx2")]))
    } else {
        res <- coloc::coloc.abf(a, b, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
        summary <- as.data.frame(as.list(res$summary))
        summary$idx1 <- summary$idx2 <- 0L
        columns <- "SNP.PP.H4"
    }
    variants <- as.data.frame(res$results)
    stopifnot(identical(as.character(variants$snp), ids), all(summary$nsnps == length(ids)),
              all(columns %in% names(variants)))
    h <- summary[paste0("PP.H", 0:4, ".abf")]
    names(h) <- paste0("h", 0:4)
    expected <- data.frame(comparison = pair$comparison, signal1 = summary$idx1,
                           signal2 = summary$idx2, nsnps = summary$nsnps, h)
    snps <- lapply(seq_along(columns), function(j) {
        check_mass(unlist(h[j, ], use.names = FALSE))
        pp <- variants[[columns[j]]]
        check_mass(pp)
        data.frame(comparison = pair$comparison, signal1 = summary$idx1[j],
                   signal2 = summary$idx2[j], SNP = variants$snp, posterior = pp)
    })
    list(expected = expected, snps = do.call(rbind, snps))
}

pairs <- read_tsv("pairs.tsv")
for (tag in tags) {
    manifest <- read_tsv(paste0(tag, ".tsv"))
    fits <- lapply(seq_len(nrow(manifest)), function(j) read_trait(manifest[j, ], tag))
    names(fits) <- manifest$trait
    results <- lapply(seq_len(nrow(pairs)), function(j) compare(pairs[j, ], fits, tag))
    for (table in c("expected", "snps")) {
        rows <- do.call(rbind, lapply(results, "[[", table))
        write_tsv(rows, paste0(tag, "-", table, ".tsv"))
    }
}
