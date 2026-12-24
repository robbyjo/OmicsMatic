# SPDX-License-Identifier: GPL-3.0-or-later
# Private original-software control. No installation, network access or participant IDs in reports.
read_fields <- function(path, header = FALSE) {
    utils::read.table(path, header = header, sep = if (header) "\t" else "",
        quote = "", comment.char = "", na.strings = character(), colClasses = "character",
        check.names = FALSE, row.names = NULL, stringsAsFactors = FALSE, encoding = "UTF-8")
}

read_kinship <- function(input, fam) {
    key <- read_fields(file.path(input, "matrix-samples.tsv"), TRUE)
    if (!identical(names(key), c("FID", "IID")) ||
        !identical(key$FID, fam[[1]]) || !identical(key$IID, fam[[2]]))
        stop("Matrix FID and IID pairs must match every FAM row in order")
    cells <- read_fields(file.path(input, "kinship.values.tsv"), TRUE)
    n <- nrow(fam)
    stopifnot(identical(names(cells), c("row", "column", "value_hex")), nrow(cells) == n^2)
    i <- match(cells$row, as.character(seq_len(n)))
    j <- match(cells$column, as.character(seq_len(n)))
    stopifnot(!anyNA(i), !anyNA(j), !anyDuplicated((j - 1.0) * n + i))
    mat <- matrix(NA_real_, n, n)
    mat[cbind(i, j)] <- as.numeric(cells$value_hex)
    mat
}

threshold <- function(x, maximum) {
    if (identical(x, "NaN")) return(NaN)
    value <- as.numeric(x)
    stopifnot(is.finite(value), value >= 0, value <= maximum)
    value
}

run <- function(args) {
    if (length(args) != 9L)
        stop("Expected private-library input-folder new-out-folder k matrix|king|kin-file maf missing kin div")
    lib <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
    input <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
    out <- args[3]
    if (file.exists(out)) stop("Choose a new output directory")
    k <- as.integer(args[4])
    mode <- args[5]
    maf <- threshold(args[6], 0.5)
    missing_rate <- threshold(args[7], 1)
    kin <- as.numeric(args[8])
    div <- as.numeric(args[9])
    stopifnot(grepl("^[1-9][0-9]*$", args[4]), !is.na(k), mode %in% c("matrix", "king", "kin-file"),
              is.finite(kin), is.finite(div))

    .libPaths(c(lib, file.path(R.home(), "library")), include.site = FALSE)
    versions <- c(GENESIS = "2.42.0", SNPRelate = "1.46.0", gdsfmt = "1.48.2")
    for (pkg in names(versions)) {
        stopifnot(requireNamespace(pkg, quietly = TRUE),
                  normalizePath(dirname(find.package(pkg)), winslash = "/") == lib,
                  as.character(utils::packageVersion(pkg)) == versions[[pkg]])
    }
    RhpcBLASctl::blas_set_num_threads(1L)
    fam <- read_fields(file.path(input, "cohort.fam"))
    bim <- read_fields(file.path(input, "cohort.bim"))
    bed <- file.path(input, "cohort.bed")
    n <- nrow(fam)
    m <- nrow(bim)
    stopifnot(ncol(fam) == 6L, ncol(bim) == 6L, n >= 2L, m > 0L, k <= n,
              !anyDuplicated(fam[1:2]), !anyDuplicated(bim[[2]]),
              file.size(bed) == 3 + m * ceiling(n / 4),
              identical(readBin(bed, "raw", n = 3L), as.raw(c(108, 27, 1))))
    ids <- paste0("S", seq_len(n))
    if (mode == "matrix") mat <- read_kinship(input, fam)
    if (mode == "kin-file") {
        stopifnot(Sys.setlocale("LC_COLLATE","C")=="C", !anyDuplicated(fam[[2]]))
        ids <- fam[[2]]
        mat <- GENESIS::kingToMatrix(file.path(input,"cohort.kin"), estimator="Kinship", verbose=FALSE)
        stopifnot(setequal(rownames(mat),ids), identical(rownames(mat),colnames(mat)))
    }

    # Keep positional IDs even for literal NA, non-ASCII names or repeated IIDs across families.
    # snpgdsBED2GDS converts BED 00,01,10,11 to BIM A1 counts 2,missing,1,0.
    ff <- tempfile(fileext = ".fam")
    bf <- tempfile(fileext = ".bim")
    gf <- tempfile(fileext = ".gds")
    on.exit(unlink(c(ff, bf, gf)), add = TRUE)
    writeLines(paste("0", ids, "0 0 0 -9"), ff)
    bim[[2]] <- paste0("V", seq_len(m))
    utils::write.table(bim, bf, quote = FALSE, row.names = FALSE, col.names = FALSE)
    SNPRelate::snpgdsBED2GDS(bed, ff, bf, gf, snpfirstdim = TRUE, cvt.snpid = "int",
                             cvt.chr = "int", family = FALSE, verbose = FALSE)
    gds <- SNPRelate::snpgdsOpen(gf, readonly = TRUE)
    on.exit(SNPRelate::snpgdsClose(gds), add = TRUE, after = FALSE)
    node <- function(name) gdsfmt::index.gdsn(gds, name)
    stopifnot(identical(gdsfmt::read.gdsn(node("sample.id")), ids),
              identical(gdsfmt::read.gdsn(node("snp.id")), seq_len(m)),
              "snp.order" %in% names(gdsfmt::get.attr.gdsn(node("genotype"))))

    if (mode == "king") {
        king <- SNPRelate::snpgdsIBDKING(gds, type = "KING-robust", family.id = NULL,
            autosome.only = TRUE, remove.monosnp = TRUE, maf = NaN, missing.rate = 0.01,
            num.thread = 1L, useMatrix = FALSE, verbose = FALSE)
        stopifnot(identical(king$sample.id, ids))
        mat <- king$kinship
    }
    if (mode != "kin-file") dimnames(mat) <- list(ids, ids)
    ordered <- as.matrix(mat)[ids, ids, drop=FALSE]
    stopifnot(identical(dim(ordered), c(n,n)), all(is.finite(ordered)), all(ordered == t(ordered)))
    fit <- GENESIS::pcair(gds, kinobj = mat, divobj = mat, kin.thresh = kin, div.thresh = div,
        num.cores = 1L, verbose = FALSE, autosome.only = TRUE, remove.monosnp = TRUE,
        maf = maf, missing.rate = missing_rate, algorithm = "exact", eigen.cnt = k,
        bayesian = FALSE, eigen.method = "DSPEVX")
    if (!is.matrix(fit$vectors) || !identical(dim(fit$vectors), c(n,k)))
        stop("GENESIS returned collapsed or incomplete scores. Check k and the unrelated sample count")
    sets <- c(fit$unrels, fit$rels)
    stopifnot(!anyDuplicated(sets), setequal(sets, ids), identical(fit$sample.id, ids),
              identical(rownames(fit$vectors), ids), all(is.finite(fit$vectors)),
              length(fit$values) == k, all(is.finite(fit$values)), all(fit$values > 0))
    # DSPEVX pads varprop through the full unrelated count with NaN after the requested axes.
    axes <- seq_len(k)
    stopifnot(length(fit$varprop) == length(fit$unrels), all(is.finite(fit$varprop[axes])),
              all(is.nan(fit$varprop[-axes])))
    selected <- SNPRelate::snpgdsSelectSNP(gds, sample.id = fit$unrels, autosome.only = TRUE,
        remove.monosnp = TRUE, maf = maf, missing.rate = missing_rate, verbose = FALSE)
    stopifnot(length(selected) == fit$nsnps, length(selected) > 0L, !is.unsorted(selected, strictly = TRUE),
              all(selected %in% seq_len(m)))

    if (!dir.create(out, recursive = TRUE, mode = "0700")) stop("Cannot create new output directory")
    write_tsv <- function(table, name, header = TRUE) {
        utils::write.table(table, file.path(out, name), sep = "\t", quote = FALSE,
                           row.names = FALSE, col.names = header)
    }
    fmt <- function(x) sprintf("%.17g", x)
    scores <- data.frame(index = seq_len(n), subset = ifelse(ids %in% fit$unrels, "unrelated", "related"))
    for (j in axes) scores[[paste0("PC", j)]] <- fmt(fit$vectors[,j])
    write_tsv(scores, "scores.tsv")
    write_tsv(data.frame(component = axes, eigenvalue = fmt(fit$values),
                         proportion = fmt(fit$varprop[axes])), "eigenvalues.tsv")
    write_tsv(data.frame(index = selected), "variants.tsv")
    write_tsv(matrix(fmt(ordered), n, n), "kinship.tsv", FALSE)
    write_tsv(data.frame(index=seq_len(n),matrix_row=match(ids,rownames(mat))),"order.tsv")
}

run(commandArgs(trailingOnly = TRUE))
