# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly = TRUE)
profile <- args[1]
root <- getwd()
if (args[2] != "-" && nzchar(args[2])) .libPaths(c(args[2], .libPaths()))
if (!requireNamespace("EasyQC", quietly = TRUE) ||
    as.character(utils::packageVersion("EasyQC")) != "23.8") {
    writeLines("R could not load EasyQC 23.8 and its dependencies.", "runtime-unavailable.txt")
    quit(status = 3)
}
library(data.table)
options(datatable.fread.datatable = TRUE)
read_table <- function(path, required) {
    x <- withCallingHandlers(
        fread(path, sep = "\t", header = TRUE, colClasses = "character", quote = "",
              na.strings = c("", "NA"), check.names = FALSE),
        warning=function(w) stop("Could not read the complete table ", path, ": ", conditionMessage(w)))
    if (anyDuplicated(names(x)) || !all(required %in% names(x)))
        stop("Invalid columns in ", path, ". Required: ", paste(required, collapse = ", "))
    x
}
write_table <- function(x, path) fwrite(x, path, sep = "\t", quote = FALSE, na = "NA")
number <- function(x) suppressWarnings(as.numeric(x))
revcomp <- function(x) {
    vapply(strsplit(x, "", fixed = TRUE), function(z)
        paste(rev(chartr("ACGT", "TGCA", z)), collapse = ""), "")
}
pair <- function(x, y) paste(pmin(x, y), pmax(x, y), sep = "/")
duplicate <- function(x) duplicated(x) | duplicated(x, fromLast = TRUE)
studies <- read_table("inputs.tsv", c("study","input","reference","build","reference_build","n"))
controls <- if (file.exists("controls-input.tsv"))
    read_table("controls-input.tsv", c("id","effect_allele","expected_sign")) else NULL
if (!is.null(controls) && (anyNA(controls) ||
    any(!controls$expected_sign %in% c("+","-")) || anyDuplicated(controls$id)))
    stop("Positive controls require unique IDs, effect alleles and expected signs (+ or -).")
warnings <- character()
warn <- function(s) warnings <<- c(warnings, s)
qc_study <- function(s, index) {
    path <- file.path(root, sprintf("study-%03d", index))
    dir.create(path)
    setwd(path)
    on.exit(setwd(root))
    x <- read_table(s$input, c("id","chr","pos","ea","oa","beta","se","p","eaf"))
    r <- read_table(s$reference, c("chr","pos","a1","a2","af"))
    if (!nrow(x) || !nrow(r)) stop("Empty input or reference for ", s$study)
    x[, rowid := .I]
    x[, c("ea","oa") := .(toupper(ea), toupper(oa))]
    r[, c("a1","a2") := .(toupper(a1), toupper(a2))]
    for (nm in intersect(c("beta","se","p","eaf","info"), names(x))) set(x, j=nm, value=number(x[[nm]]))
    r[, af := number(af)]
    if (!"strand" %in% names(x)) x[, strand := "+"]
    valid_pos <- function(pos) !is.na(pos) & grepl("^[1-9][0-9]*$",pos)
    if (anyNA(r[, .(chr,pos,a1,a2)]) || any(!valid_pos(r$pos)) ||
        any(!is.finite(r$af) | r$af < 0 | r$af > 1) || any(r$a1 == r$a2))
        stop("Reference needs complete positive-strand biallelic records and allele-1 frequencies in [0,1].")
    x[, locus := paste(chr, pos, sep=":")]
    r[, locus := paste(chr, pos, sep=":")]
    x[, reason := NA_character_]
    reject <- function(mask, label) x[is.na(reason) & (is.na(mask) | mask), reason := label]
    reject(!complete.cases(x[, .(id,chr,pos,ea,oa,strand)]) | !valid_pos(x$pos) |
           !x$strand %in% c("+","-"), "invalid_identity_or_strand")
    reject(!is.finite(x$beta) | !is.finite(x$se) | x$se <= 0 | !is.finite(x$p) |
           x$p < 0 | x$p > 1 | !is.finite(x$eaf) | x$eaf < 0 | x$eaf > 1, "invalid_statistics")
    snp <- x$ea %in% c("A","C","G","T") & x$oa %in% c("A","C","G","T")
    coded <- pair(x$ea, x$oa) == "D/I"
    sequence <- grepl("^[ACGT]+$",x$ea) & grepl("^[ACGT]+$",x$oa)
    x[, c("forward_ea","forward_oa") := .(ea,oa)]
    flip <- which(sequence & x$strand == "-")
    if (length(flip)) x[flip, c("forward_ea","forward_oa") := .(revcomp(ea),revcomp(oa))]
    x[, variant := paste(locus, pair(forward_ea,forward_oa), sep=":")]
    r[, variant := paste(locus, pair(a1,a2), sep=":")]
    if (profile == "P150") {
        reject(!snp | x$ea == x$oa, "non_biallelic_snp")
        reject(duplicate(x$id) | duplicate(x$locus), "duplicate_or_multiallelic")
        reject(x$eaf %in% c(0,1), "monomorphic")
        reject(x$eaf < 0.005 | x$eaf > 0.995, "maf_below_0.005")
        if ("info" %in% names(x)) reject(!is.finite(x$info) | x$info < 0.9 | x$info > 1, "invalid_or_low_info")
        if (!"info" %in% names(x)) warn(paste(s$study, "has no INFO column. The INFO filter was skipped."))
        reject(x$locus %in% r$locus[duplicate(r$locus)], "multiallelic_reference")
    } else {
        reject((!sequence & !coded) | x$ea == x$oa, "invalid_alleles")
        reject(duplicate(x$variant) | duplicate(x$id), "duplicate_variant")
    }
    reject(!x$locus %in% r$locus, "absent_reference")
    reject(x$variant %in% r$variant[duplicate(r$variant)], "ambiguous_reference_pair")
    ref <- match(x$variant, r$variant)
    reject(is.na(ref), "allele_mismatch")
    x[, c("RA","RO","RF") := .(r$a1[ref], r$a2[ref], r$af[ref])]
    eligible <- x[is.na(reason)]
    typed <- eligible[, .(rowid,id,EA=forward_ea,OA=forward_oa,BETA=beta,SE=se,P=p,
                          EAF=eaf,RA,RO,RF,STRAND="+")]
    # EasyQC accepts I/D. Encode only after sequence-level matching to the supplied panel.
    indel <- nchar(typed$RA) != nchar(typed$RO)
    substitutions <- nchar(typed$RA) == nchar(typed$RO) & nchar(typed$RA) > 1
    if (any(substitutions)) {
        x[rowid %in% typed$rowid[substitutions], reason := "unsupported_equal_length_substitution"]
        typed <- typed[!substitutions]
        indel <- nchar(typed$RA) != nchar(typed$RO)
    }
    if (any(indel)) {
        typed[indel, c("EA","OA","RA","RO") :=
            .(ifelse(nchar(EA)>nchar(OA),"I","D"), ifelse(nchar(EA)>nchar(OA),"D","I"),
              ifelse(nchar(RA)>nchar(RO),"I","D"), ifelse(nchar(RA)>nchar(RO),"D","I"))]
    }
    write_table(typed, "typed.tsv")
    cleaned <- copy(typed[0])
    if (nrow(typed)) {
        ecf <- c("DEFINE --pathOut . --blnLogMemory 0 --acolIn rowid;id;EA;OA;BETA;SE;P;EAF;RA;RO;RF;STRAND --acolInClasses integer;character;character;character;numeric;numeric;numeric;numeric;character;character;numeric;character --strSeparator TAB --strMissing NA",
            "EASYIN --fileIn typed.tsv","START EASYQC",
            "ADJUSTALLELES --colInA1 EA --colInA2 OA --colInStrand STRAND --colInFreq EAF --colInBeta BETA --colRefA1 RA --colRefA2 RO --blnRemoveMismatch 1 --blnRemoveInvalid 1 --blnRemoveRefInvalid 1",
            "WRITE --strPrefix CLEANED. --strMissing NA","STOP EASYQC")
        writeLines(ecf,"qc.ecf")
        if (!isTRUE(EasyQC::EasyQC("qc.ecf")) || !file.exists("CLEANED.typed.tsv.txt")) stop("EasyQC failed for ",s$study)
        cleaned <- fread("CLEANED.typed.tsv.txt", sep="\t", colClasses=list(character=c("id","EA","OA","RA","RO")))
        if (anyDuplicated(cleaned$rowid) || !all(cleaned$rowid %in% typed$rowid) ||
            !all(cleaned$EA == cleaned$RA & cleaned$OA == cleaned$RO)) stop("Invalid EasyQC output")
        x[rowid %in% setdiff(typed$rowid, cleaned$rowid), reason := "upstream_allele_exclusion"]
    }
    if (!nrow(cleaned)) warn(paste(s$study, "has zero reportable variants. Inspect exclusions.tsv and reference build."))
    keep <- cleaned$rowid
    cleaned[, c("EA","OA","RA","RO") := .(x$RA[keep],x$RO[keep],x$RA[keep],x$RO[keep])]
    cleaned[, c("chr","pos","INFO") := .(x$chr[keep],x$pos[keep],
                 if ("info" %in% names(x)) x$info[keep] else rep(NA_real_,length(keep)))]
    write_table(cleaned, "harmonized.tsv")
    write_table(x[!is.na(reason), .(rowid,id,chr,pos,reason)], "exclusions.tsv")
    if (nrow(cleaned) + sum(!is.na(x$reason)) != nrow(x)) stop("Row accounting failed")
    if (profile == "P162" && nrow(cleaned)) {
        png("allele-frequencies.png", width=720, height=720)
        tryCatch({
            plot(cleaned$RF, cleaned$EAF, xlim=c(0,1), ylim=c(0,1), pch=16, cex=0.45,
                 xlab="Reference allele-1 frequency", ylab="Harmonized study frequency", main=s$study)
            abline(0,1); abline(c(-0.2,1),lty=2); abline(c(0.2,1),lty=2)
        }, finally=dev.off())
        reported <- -log10(cleaned$P)
        wald <- -(log(2) + pnorm(-abs(cleaned$BETA/cleaned$SE),log.p=TRUE)) / log(10)
        visible <- is.finite(reported) & is.finite(wald)
        if (any(!visible)) warn(paste(s$study, sum(!visible), "unbounded P-Z points appear only in diagnostics.tsv."))
        if (any(visible)) {
            png("p-z.png", width=720, height=720)
            tryCatch({
                plot(reported[visible], wald[visible], pch=16, cex=0.45, main=s$study,
                     xlab="Reported -log10(P)", ylab="Wald -log10(P)")
                abline(0,1)
            }, finally=dev.off())
        }
    }
    if (!is.null(controls)) {
        ctl <- copy(controls)
        hit <- match(ctl$id, cleaned$id)
        allele <- toupper(ctl$effect_allele)
        orient <- ifelse(allele == cleaned$EA[hit],1,ifelse(allele == cleaned$OA[hit],-1,NA))
        ctl[, beta_on_control_allele := cleaned$BETA[hit] * orient]
        ctl[, outcome := ifelse(is.na(hit),"absent",ifelse(is.na(orient),"allele_mismatch",
              ifelse(sign(beta_on_control_allele) == ifelse(expected_sign=="+",1,-1),"concordant","discordant")))]
        write_table(ctl, "positive-controls.tsv")
        if (any(ctl$outcome != "concordant")) warn(paste(s$study, "has absent, mismatched or discordant positive controls. Inspect positive-controls.tsv."))
    }
    data.table(study=s$study,n=s$n,input_rows=nrow(x),retained=nrow(cleaned),excluded=sum(!is.na(x$reason)), median_se=if(nrow(cleaned)) median(cleaned$SE) else NA_real_)
}
if (profile == "P162" && is.null(controls))
    warn("No prespecified positive controls supplied. The known-association check was skipped.")
qc <- rbindlist(lapply(seq_len(nrow(studies)), function(i) qc_study(studies[i],i)))
if (profile == "P162" && any(is.finite(qc$median_se))) {
    png("se-n.png", width=850, height=650)
    ok <- is.finite(qc$median_se)
    tryCatch({
        plot(sqrt(number(qc$n[ok])), 1/qc$median_se[ok], pch=16, main="GWAS standard-error check",
             xlab="Square root of sample size", ylab="Inverse median standard error")
    }, finally=dev.off())
}
write_table(qc[, .(study,n,input_rows,retained,excluded)], "cohorts.tsv")
if (length(warnings)) writeLines(c("# EasyQC warnings", "", paste0("- ", warnings)), "WARNINGS.md")
