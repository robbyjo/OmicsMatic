# Independently call the released isoTWAS function on deterministic software controls.
# Usage: Rscript --vanilla burden_controls.R RELEASE/R/burdenTest.R NEW_DIRECTORY
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Supply the original burdenTest.R and a new directory")
if (!dir.create(args[2], mode = "0700")) stop("Provide a new controls directory")
Sys.setlocale("LC_COLLATE", "C")
source(args[1])
stopifnot(requireNamespace("boot", quietly = TRUE))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
write_tsv <- function(x, path) {
    write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
}
weights <- data.frame(Feature = rep(c("first", "singleton", "last"), c(4, 1, 4)),
    SNP = c("v3","v1","v4","v2","v1","v4","v2","v1","v3"),
    Weight = c(-0.5,0.75,0.125,0.25,0.5,0.5,-0.25,0.125,0.75),
    R2 = 0.125, stringsAsFactors = FALSE)
trait <- data.frame(SNP = c("v4","v2","v1","v3"), A1 = c("G","A","A","C"),
    A2 = c("A","G","G","T"), Z = c(-1.5,3.5,-2.25,0.75), stringsAsFactors = FALSE)
keys <- paste0("v", 1:4)
alleles <- c("A","G","T","G")
other <- c("G","A","C","A")
weights$ALT <- alleles[match(weights$SNP, keys)]
weights$REF <- other[match(weights$SNP, keys)]
ld <- matrix(c(1,0.25,0,0.125,0.25,1,0.125,-0.25,0,0.125,1,0.25,0.125,-0.25,0.25,1),
             nrow = 4, dimnames = list(keys, keys))

for (case in c("unique","reversed","position","duplicate_model","duplicate_gwas","cartesian",
               "allele_disagreement","all_skipped","malformed","malformed_unmatched")) {
    path <- file.path(args[2], case)
    dir.create(path)
    m <- weights
    g <- trait
    l <- ld
    pos <- case == "position"
    if (pos) {
        m$Chromosome <- "2"
        g$Chromosome <- "2"
        m$Position <- match(m$SNP, keys) + 100
        g$Position <- match(g$SNP, keys) + 100
        m$SNP <- NULL
        g$SNP <- NULL
        dimnames(l) <- rep(list(paste0("2:", 101:104)), 2)
        g$SE <- c(0.5, 0.25, 2, 4)
        g$Beta <- g$Z * g$SE
        g$Z <- NULL
    }
    if (case %in% c("duplicate_model","cartesian")) {
        extra <- m[2,]
        extra$Weight <- -0.375
        m <- rbind(m, extra)
    }
    if (case %in% c("duplicate_gwas","cartesian")) {
        extra <- g[3,]
        extra$Z <- -0.875
        g <- rbind(g, extra)
    }
    if (case == "all_skipped") {
        m <- m[m$Feature != "last",]
        m$R2[m$Feature == "first"] <- 0.01
        m$SNP[m$Feature == "singleton"] <- "absent"
    }
    if (case == "allele_disagreement") g$A2[1] <- "T"
    if (case == "malformed") m$Weight[1] <- "oops"
    if (case == "malformed_unmatched") {
        extra <- g[1,]
        extra$SNP <- "unmatched"
        extra$Z <- "oops"
        g <- rbind(g, extra)
    }
    write_tsv(m, file.path(path,"model.tsv"))
    write_tsv(g, file.path(path,"gwas.tsv"))
    # Independent row/column orders test named indexing in all controls.
    l <- l[c(3,1,4,2), c(4,3,1,2),drop=FALSE]
    lfile <- data.frame(id = rownames(l), l, check.names = FALSE)
    names(lfile)[1] <- if (pos) "" else "SNP"
    write_tsv(lfile, file.path(path,"ld.tsv"))
    first <- if (case == "reversed") "REF" else "ALT"
    second <- if (case == "reversed") "ALT" else "REF"
    set.seed(1789)
    original <- lapply(unique(m$Feature), function(f) tryCatch(
        burdenTest(m[m$Feature == f,,drop=FALSE], l, "control", g, chr="Chromosome", pos="Position",
                   a1="A1", a2="A2", a1_mod=first, a2_mod=second, snpName="SNP",
                   Z=if (!pos) "Z", beta=if (pos) "Beta", se=if (pos) "SE",
                   featureName="Feature", R2cutoff=0.01, alpha=1, nperms=137L, usePos=pos),
        error = function(err) structure(conditionMessage(err), class="original_error")))
    if (case %in% c("malformed","malformed_unmatched")) {
        stopifnot(any(vapply(original, inherits, logical(1), "original_error")))
        writeLines("error", file.path(path,"direct-error.txt"))
        next
    }
    state <- vapply(original, function(x) {
        if (is.data.frame(x)) return("tested")
        if (identical(x, "SNPs not found.")) return("no_matching_SNPs")
        if (identical(x, "The isoform is not predicted at R2 > 0.01")) return("below_R2_cutoff")
        stop("Unexpected direct result: ", x)
    }, character(1))
    write_tsv(data.frame(Feature=unique(m$Feature), status=state), file.path(path,"direct-status.tsv"))
    rows <- Filter(is.data.frame, original)
    if (length(rows)) {
        expected <- do.call(rbind, rows)
        for (k in c("Z","P","permute.P","topSNP.P")) expected[[k]] <- sprintf("%.17g", expected[[k]])
    } else {
        expected <- as.data.frame(matrix(nrow=0,ncol=7))
        names(expected) <- c("Gene","Feature","Z","P","permute.P","topSNP","topSNP.P")
    }
    write_tsv(expected, file.path(path,"direct.tsv"))
}
writeLines(c(as.character(getRversion()), as.character(packageVersion("boot"))), file.path(args[2],"versions.txt"))
