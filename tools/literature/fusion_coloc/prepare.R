#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-only
# Preparation for the classical COLOC branch of gusevlab/fusion_twas 9346c122.
# Use only trusted R workspaces and the matching OmicsMatic source checkout.
# No R packages beyond the standard installation are required.
usage <- paste(
    "Rscript --vanilla prepare.R --sumstats FILE --weights FILE --weights_dir DIR",
    "--ref_ld_chr PREFIX --chr 1 --out NEW [--PANELN FILE] [--force_model NAME]"
)

fail <- function(...) stop(..., call. = FALSE)
skip <- function(...) {
    message("SKIP3: ", ..., ". Supply the missing input and retry with a new --out directory.")
    quit(save = "no", status = 3L)
}
require_file <- function(path) {
    if (!file.exists(path) || dir.exists(path)) skip("Missing file ", path)
    path
}
arguments <- function(args) {
    required <- c("sumstats", "weights", "weights_dir", "ref_ld_chr", "chr", "out")
    if (!length(args) || length(args) %% 2L) fail(usage)
    keys <- args[seq(1L, length(args), by = 2L)]
    values <- args[seq(2L, length(args), by = 2L)]
    names <- substring(keys, 3L)
    if (any(!startsWith(keys, "--")) || any(startsWith(values, "--")) ||
        any(!nzchar(values)) || anyDuplicated(names) || !all(required %in% names) ||
        !all(names %in% c(required, "PANELN", "force_model"))) fail(usage)
    opt <- setNames(as.list(values), names)
    if (!grepl("^[0-9]+$", opt$chr)) fail("Specify one numeric reference chromosome.")
    opt
}

# Parse only the two function definitions. Sourcing the association program
# directly would call its argument parser and run a complete upstream analysis.
upstream <- function(file, name) {
    script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    root <- file.path(dirname(normalizePath(script, mustWork = TRUE)),
                      "../../../src/main/resources/org/jlinalg/omics/fusion-9346c122/original")
    code <- parse(file = require_file(file.path(root, file)), encoding = "UTF-8")
    defs <- Filter(function(e) is.call(e) && as.character(e[[1L]])[1L] %in% c("=", "<-") &&
                       identical(e[[2L]], as.name(name)) && is.call(e[[3L]]) &&
                       identical(e[[3L]][[1L]], as.name("function")), as.list(code))
    if (length(defs) != 1L) fail("Restore the original FUSION definition of ", name)
    eval(defs[[1L]][[3L]], envir = asNamespace("utils"))
}

# Preserve identifiers, including numeric strings with leading zeros.
read_input <- function(path, columns, sep = "") {
    x <- read.table(require_file(path), header = TRUE, sep = sep, colClasses = "character",
                    comment.char = "", check.names = FALSE, row.names = NULL)
    if (!nrow(x) || anyDuplicated(names(x)) || !all(columns %in% names(x)))
        fail("Expected a nonempty table with distinct headers in ", path,
             " including ", paste(columns, collapse = ", "))
    x
}
labels <- function(x, what, unique = FALSE) {
    x <- as.character(x)
    if (anyNA(x) || any(!nzchar(trimws(x))) || any(grepl("[\r\n\t]", x)) ||
        (unique && anyDuplicated(x))) fail("Invalid or duplicate ", what)
    x
}
numeric_input <- function(x, what) {
    v <- suppressWarnings(as.numeric(as.character(x)))
    if (any(is.na(v) & !is.na(x)) || any(is.infinite(v)))
        fail("Expected finite numbers or NA in ", what)
    v
}
decimal <- function(x) {
    if (any(is.infinite(x))) fail("Infinite values cannot be exported.")
    ifelse(is.na(x), "NA", sprintf("%.17g", x))
}
write_tsv <- function(table, path) {
    write.table(table, file = path, quote = FALSE, row.names = FALSE, sep = "\t",
                na = "NA", fileEncoding = "UTF-8")
}
write_ld <- function(ld, ids, path) {
    con <- file(path, open = "wt", encoding = "UTF-8")
    on.exit(close(con))
    writeLines(paste(c("SNP", ids), collapse = "\t"), con)
    for (j in seq_along(ids))
        writeLines(paste(c(ids[j], decimal(ld[j, ])), collapse = "\t"), con)
}

align_reference <- function(opt, qc) {
    read_plink <- upstream("utils/plink_utils.R", "read_plink")
    prefix <- paste0(opt$ref_ld_chr, opt$chr)
    for (ext in c(".fam", ".bim", ".bed")) require_file(paste0(prefix, ext))
    ref <- read_plink(prefix, impute = "avg")
    if (nrow(ref$bed) < 2L || anyNA(ref$bim[, 1]) || any(ref$bim[, 1] != as.numeric(opt$chr)) ||
        file.size(paste0(prefix, ".bed")) != 3 + ceiling(nrow(ref$bed) / 4) * nrow(ref$bim))
        fail("Check reference chromosome, sample count and PLINK file sizes.")
    ids <- labels(ref$bim[, 2], "reference SNPs", TRUE)
    g <- read_input(opt$sumstats, c("SNP", "Z", "A1", "A2"))
    beta <- all(c("BETA", "SE") %in% names(g))
    if (!beta && any(c("BETA", "SE") %in% names(g)))
        message("WARNING: Incomplete BETA/SE header. Supply GWASN for the Z-only analysis.")
    m <- match(ids, labels(g$SNP, "GWAS SNPs", TRUE))
    g <- g[m, , drop = FALSE]
    for (field in c("Z", if (beta) c("BETA", "SE"))) g[[field]] <- numeric_input(g[[field]], field)
    absent <- is.na(m)
    g$A1[absent] <- ref$bim[absent, 5]
    g$A2[absent] <- ref$bim[absent, 6]
    flags <- qc(g$A1, g$A2, ref$bim[, 5], ref$bim[, 6])
    if (anyNA(flags$keep) || anyNA(flags$flip)) fail("Missing alleles in GWAS or reference.")
    g$Z[flags$flip] <- -g$Z[flags$flip]
    if (beta) g$BETA[flags$flip] <- -g$BETA[flags$flip]
    message("Reference SNPs removed by FUSION GWAS allele QC: ", sum(!flags$keep),
            ". Check allele compatibility separately. The original flags permit some mismatches.")
    list(bim = ref$bim, bed = ref$bed, kept = ifelse(flags$keep, ids, NA_character_),
         gwas = g, beta = beta)
}

prepare_model <- function(i, row, opt, ref, qc) {
    if (grepl("^[/\\\\]|^[A-Za-z]:|(^|[/\\\\])\\.\\.([/\\\\]|$)", row$WGT))
        fail("WGT must be relative to --weights_dir.")
    # Use an independent environment for every file to prevent inherited N.tot.
    data <- new.env(parent = emptyenv())
    fields <- load(require_file(file.path(opt$weights_dir, row$WGT)), envir = data)
    if (!all(c("snps", "wgt.matrix", "cv.performance") %in% fields))
        fail("Missing snps, wgt.matrix or cv.performance in ", row$WGT)
    w <- as.matrix(data$wgt.matrix)
    cv <- as.matrix(data$cv.performance)
    snps <- data$snps
    if (!is.numeric(w) || !is.numeric(cv) || any(is.infinite(w)) ||
        ncol(snps) < 6L || nrow(snps) != nrow(w) ||
        !identical(colnames(w), colnames(cv)) || !"top1" %in% colnames(w))
        fail("Check SNP rows, prediction columns, CV order and top1 in ", row$WGT)
    models <- labels(colnames(w), "model columns", TRUE)
    if (is.null(opt$force_model)) {
        p <- grep("pval", rownames(cv))
        if (!length(p)) fail("No pval rows in ", row$WGT, ". Supply --force_model.")
        best <- which.min(apply(cv[p, , drop = FALSE], 2L, min, na.rm = TRUE))
    } else {
        best <- match(opt$force_model, models)
        if (is.na(best)) fail("Requested prediction model absent in ", row$WGT)
    }
    m <- match(labels(snps[, 2], "weight SNPs", TRUE), ref$kept)
    keep <- !is.na(m)
    m <- m[keep]
    if (!length(m) || length(m) > 4096L)
        fail("Expected 1 to 4096 aligned variants in ", row$WGT, ". Inspect IDs or use original FUSION.")
    bim <- ref$bim[m, , drop = FALSE]
    ids <- as.character(bim[, 2])
    bp <- as.numeric(bim[, 4])
    if (any(!is.finite(bp) | bp != trunc(bp) | bp < 1 | bp > .Machine$integer.max))
        fail("Expected positive integer base positions in the reference.")
    g <- ref$gwas[m, , drop = FALSE]
    flip <- qc(as.character(snps[keep, 5]), as.character(snps[keep, 6]), bim[, 5], bim[, 6])$flip
    if (anyNA(flip)) fail("Missing weight alleles in ", row$WGT)
    w <- w[keep, , drop = FALSE]
    if (anyNA(w)) message("WARNING: Replacing missing FUSION weights with zero in ", row$WGT)
    w[is.na(w)] <- 0
    w[flip, ] <- -w[flip, , drop = FALSE]
    # Keep every coefficient. Java applies the selected top1 rule after alignment.
    variants <- data.frame(SNP = ids, BP = sprintf("%.0f", bp), Z = decimal(g$Z),
                           WEIGHT = decimal(w[, best]), top1 = decimal(w[, "top1"]))
    if (ref$beta) {
        variants$BETA <- decimal(g$BETA)
        variants$SE <- decimal(g$SE)
    }
    x <- scale(ref$bed[, m, drop = FALSE])
    if (any(!is.finite(x))) fail("Monomorphic or missing reference genotypes for ", row$WGT)
    ld <- crossprod(x) / (nrow(x) - 1L)
    n_tot <- if ("N.tot" %in% fields) data$N.tot else NA_real_
    if (length(n_tot) != 1L) fail("Expected a scalar N.tot in ", row$WGT)
    n_tot <- numeric_input(n_tot, "N.tot")
    if (is.na(row$N) && is.na(n_tot))
        message("WARNING: Missing eQTL sample size for ", row$ID, ". Supply N before COLOC.")
    vfile <- sprintf("%06d.variants.tsv", i)
    lfile <- sprintf("%06d.ld.tsv", i)
    write_tsv(variants, file.path(opt$out, vfile))
    write_ld(ld, ids, file.path(opt$out, lfile))
    data.frame(PANEL = row$PANEL, ID = row$ID, MODEL = models[best],
               N = decimal(row$N), N.tot = decimal(n_tot), variants = vfile, ld = lfile)
}

main <- function(args) {
    opt <- arguments(args)
    options(OutDec = ".", warn = 1)
    message("WARNING: Load only trusted RData files. Keep prepared SNP and LD data private.")
    qc <- upstream("FUSION.assoc_test.R", "allele.qc")
    rows <- read_input(opt$weights, c("WGT", "ID", "CHR"))
    rows <- rows[which(rows$CHR == opt$chr), , drop = FALSE]
    if (!nrow(rows)) fail("No weights found on chromosome ", opt$chr)
    labels(rows$WGT, "weight file names")
    labels(rows$ID, "feature identifiers")
    if (!"N" %in% names(rows)) {
        if (!is.null(opt$PANELN)) {
            if (!"PANEL" %in% names(rows)) fail("--PANELN requires PANEL in the weights list.")
            sizes <- read_input(opt$PANELN, c("PANEL", "N"), "\t")
            rows$N <- sizes$N[match(rows$PANEL, labels(sizes$PANEL, "PANELN panels", TRUE))]
        } else {
            fail("Supply N in the weights file or a PANEL column and --PANELN for classical COLOC.")
        }
    }
    rows$N <- numeric_input(rows$N, "weight sample sizes")
    if (!"PANEL" %in% names(rows)) rows$PANEL <- "NA"
    rows$PANEL[is.na(rows$PANEL)] <- "NA"
    labels(rows$PANEL, "panel identifiers")
    if (anyDuplicated(rows[c("PANEL", "ID")])) fail("Duplicate PANEL and ID in weights.")
    if (!dir.create(opt$out, showWarnings = FALSE, mode = "0700"))
        fail("Choose a new --out directory under an existing writable parent.")
    ref <- align_reference(opt, qc)
    models <- lapply(seq_len(nrow(rows)), function(i)
        prepare_model(i, rows[i, , drop = FALSE], opt, ref, qc))
    # Publish the manifest only after all data files have been closed.
    pending <- file.path(opt$out, "models.tsv.partial")
    write_tsv(do.call(rbind, models), pending)
    if (!file.rename(pending, file.path(opt$out, "models.tsv"))) fail("Could not finalize models.tsv.")
    message("Prepared ", length(models), " models in ", opt$out, ". Check warnings before analysis.")
}

if (identical(commandArgs(TRUE), "--help")) {
    cat(usage, "\n")
} else {
    tryCatch(main(commandArgs(TRUE)), error = function(e) {
        message("FAIL2: ", conditionMessage(e),
                "\nDo not use partial output. Correct the input and rerun with a new --out directory.")
        quit(save = "no", status = 2L)
    })
}
