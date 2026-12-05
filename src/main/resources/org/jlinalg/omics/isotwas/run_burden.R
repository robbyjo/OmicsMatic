# Canonical TSV interface to the unchanged, packaged isoTWAS 1.0.0 burdenTest.R.
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 13L)
if (!requireNamespace("boot", quietly = TRUE)) {
    message("Install the R package boot for the original isoTWAS calculation.")
    quit(status = 3L)
}
read_tsv <- function(p) {
    x <- utils::read.delim(p, header = TRUE, sep = "\t", quote = "", colClasses = "character",
                           row.names = NULL, check.names = FALSE, fill = FALSE, comment.char = "", na.strings = "NA")
    if (anyDuplicated(names(x))) stop("Duplicate input header in ", p)
    x
}
run <- function() {
    Sys.setlocale("LC_COLLATE", "C")
    source("burdenTest.R", local = TRUE)
    model <- read_tsv(a[1L]); gwas <- read_tsv(a[2L]); tab <- read_tsv(a[3L])
    by_pos <- a[9L] == "true"
    required <- function(tab, fields) {
        missing <- setdiff(fields, names(tab))
        if (length(missing)) stop("Missing input columns: ", paste(missing, collapse = ", "))
    }
    keycols <- if (by_pos) c("Chromosome","Position") else "SNP"
    required(model,c("Feature","Weight","R2",a[10:11],keycols))
    required(gwas,c(a[12:13],keycols))
    for (key in keycols) {
        if (anyNA(model[[key]]) || any(model[[key]] == "") || anyNA(gwas[[key]]) || any(gwas[[key]] == ""))
            stop("Missing ", key, ". Supply literal, nonempty identifiers.")
    }
    numeric_values <- function(x) {
        y <- suppressWarnings(as.numeric(x))
        if (any(is.na(y) & !is.na(x) & !x %in% c("", "NaN"))) stop("Invalid numeric input.")
        y
    }
    zcol <- if ("Z" %in% names(gwas)) "Z" else NULL
    if (is.null(zcol)) required(gwas,c("Beta","SE"))
    for (n in c("Weight","R2")) model[[n]] <- numeric_values(model[[n]])
    for (n in if (is.null(zcol)) c("Beta","SE") else "Z") gwas[[n]] <- numeric_values(gwas[[n]])
    if (!nrow(model) || anyNA(model$Feature) || any(model$Feature == "")) stop("Supply nonempty transcript identifiers.")
    if (ncol(tab) != nrow(tab) + 1L || !names(tab)[1L] %in% c("", "SNP") ||
        anyDuplicated(tab[[1L]]) || !setequal(tab[[1L]], names(tab)[-1L])) stop("Provide a square LD matrix with unique matching row and column names.")
    ld <- matrix(numeric_values(as.matrix(tab[-1L])), nrow = nrow(tab),
                 dimnames = list(tab[[1L]], names(tab)[-1L]))
    RNGkind("Mersenne-Twister","Inversion","Rejection")
    set.seed(as.integer(a[8L]))
    variant_key <- function(x) if (by_pos) paste(x$Chromosome,x$Position,sep=":") else x$SNP
    model_keys <- variant_key(model)
    gwas_keys <- variant_key(gwas)
    relevant <- gwas_keys %in% model_keys
    observed <- data.frame(key=gwas_keys[relevant], g1=gwas[[a[12L]]][relevant], g2=gwas[[a[13L]]][relevant])
    ids <- unique(model$Feature)
    results <- list()
    states <- character(length(ids))
    for (i in seq_along(ids)) {
        m <- model[model$Feature == ids[i], , drop = FALSE]
        value <- burdenTest(mod=m, ld=ld, gene=a[4L], sumStats=gwas, chr="Chromosome", pos="Position",
            a1=a[12L], a2=a[13L], a1_mod=a[10L], a2_mod=a[11L], snpName="SNP", Z=zcol,
            beta=if (is.null(zcol)) "Beta" else NULL, se=if (is.null(zcol)) "SE" else NULL,
            featureName="Feature", R2cutoff=as.numeric(a[5L]), alpha=as.numeric(a[6L]),
            nperms=as.integer(a[7L]), usePos=by_pos)
        if (is.character(value)) {
            if (value == "SNPs not found.") states[i] <- "no_matching_SNPs"
            else if (startsWith(value,"The isoform is not predicted at R2 > ")) states[i] <- "below_R2_cutoff"
            else stop("Unrecognized original return message: ", value)
        } else {
            states[i] <- "tested"
            pairs <- merge(data.frame(key=variant_key(m),m1=m[[a[10L]]],m2=m[[a[11L]]]), observed, by="key")
            aligned <- with(pairs, (g1 == m1 & g2 == m2) | (g1 == m2 & g2 == m1))
            bad <- sum(!aligned %in% TRUE)
            if (bad) message(ids[i], ": ", bad, " joined allele pairs differ from both exact orientations. ",
                             "The original first-allele sign rule was applied. Verify strand, alleles and genome build.")
            for (n in c("Z","P","permute.P","topSNP.P")) value[[n]] <- sprintf("%.17g", value[[n]])
            results[[length(results)+1L]] <- value
        }
    }
    headers <- c("Gene","Feature","Z","P","permute.P","topSNP","topSNP.P")
    result <- if (length(results)) do.call(rbind,results) else setNames(as.data.frame(matrix(nrow=0,ncol=7)),headers)
    utils::write.table(result[,headers,drop=FALSE],"results.tsv",sep="\t",row.names=FALSE,quote=FALSE)
    utils::write.table(data.frame(Feature=ids,status=states),"status.tsv",sep="\t",row.names=FALSE,quote=FALSE)
    writeLines(paste("boot", as.character(packageVersion("boot"))), "original-version.txt")
}
tryCatch(run(), error=function(e) {message(conditionMessage(e));quit(status=2L)})
