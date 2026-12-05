# Recreate the reference-only inputs of the MosCoverY exon match and the four journal panels.
suppressPackageStartupMessages(library(Biostrings))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
src <- normalizePath(args[1])
out <- normalizePath(args[2])
file <- function(n) file.path(src, n)
save_tsv <- function(x, name) {
    write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NaN")
}

# read.table's inferred row names matter for the released three-column chrY file.
auto <- read.table(file("xgen_plus_spikein.GRCh38.mcas.count.bed"), sep = "\t", header = TRUE)
chosen <- with(auto, !(CHR %in% c("chrX", "chrY")) & n_gain <= 10 & n_loss <= 10)
auto <- auto[which(chosen), c("CHR", "start", "end")]
ys <- read.table(file("xgen_plus_spikein_chrY_singleCopyGenes.GRCh38.bed"), sep = "\t")
names(ys) <- c("CHR", "start", "end")
study <- rbind(auto, ys)
names(study)[1] <- "chrom"
panels <- list(eligibility = study)
for (i in 1:4) {
    sheet <- readxl::read_excel(file(sprintf("mmc%d.xlsx", i+1L)), skip = 4L, col_types = "text", .name_repair = "minimal")
    rows <- !is.na(sheet$Chrom) & startsWith(sheet$Chrom, "chr")
    panels[[paste0("S", i)]] <- data.frame(chrom = sheet$Chrom[rows], start = as.integer(sheet$start[rows]), end = as.integer(sheet$end[rows]))
}
regions <- do.call(rbind, unname(panels))
stopifnot(all(complete.cases(regions)), all(regions$end >= regions$start), all(regions$start >= 1L))
save_tsv(regions, "ranges.tsv")
save_tsv(data.frame(panel = names(panels), rows = vapply(panels, nrow, integer(1))), "panels.tsv")

fasta <- file("Homo_sapiens_assembly38.fasta")
idx <- fasta.index(fasta, seqtype = "DNA")
tokens <- sub("[[:space:]].*$", "", idx$desc)
fai <- read.delim(paste0(fasta, ".fai"), header = FALSE, colClasses = "character")
stopifnot(identical(tokens, fai[[1]]), identical(as.integer(idx$seqlength), as.integer(fai[[2]])))
columns <- c("A", "T", "G", "C", "GC", "ATGC")
counts <- matrix(NA_integer_, nrow(regions), length(columns), dimnames = list(NULL, columns))
checks <- lapply(unique(regions$chrom), function(chr) {
    group <- which(regions$chrom == chr)
    selected <- which(grepl(paste0(chr, "  AC"), idx$desc))
    stopifnot(length(selected) == 1L, identical(which(tokens == chr), selected))
    # Same sequence and release endpoints as scalar subseq, one chromosome in memory.
    seqset <- readDNAStringSet(idx[selected, , drop = FALSE])
    ranges <- IRanges(regions$start[group], regions$end[group])
    pieces <- extractAt(seqset[[1]], ranges)
    acgt <- letterFrequency(pieces, c("A", "T", "G", "C"))
    gc <- letterFrequency(pieces, letters = "GC")
    denom <- letterFrequency(pieces, letters = "ATGC")
    counts[group, ] <<- cbind(acgt, gc, denom)
    # Use the authors' scalar method at the first and last requested record per chromosome.
    probe <- unique(c(1L, length(group)))
    for (k in probe) {
        n <- group[k]
        piece <- subseq(seqset, start = regions$start[n], end = regions$end[n])
        stopifnot(identical(unname(as.character(piece)), unname(as.character(pieces[k]))),
                  identical(as.integer(letterFrequency(piece, "GC")), as.integer(gc[k])),
                  identical(as.integer(letterFrequency(piece, "ATGC")), as.integer(denom[k])))
    }
    length(probe)
})
widths <- regions$end - regions$start + 1L
ratio <- counts[, "GC"] / counts[, "ATGC"]
rounded <- round(ratio, 2)
writeBin(as.double(rbind(ratio, rounded)), file.path(out, "original-doubles.bin"), size = 8, endian = "little")
stopifnot(all(counts[, "ATGC"] == rowSums(counts[, 1:4])),
          all(counts[, "GC"] == counts[, "G"] + counts[, "C"]))
reference <- data.frame(regions, length = widths - 1L, width = widths, counts,
                        gc_fraction = sprintf("%.17g", ratio), gc_rounded = sprintf("%.17g", rounded))
save_tsv(reference, "original.tsv")

published <- new.env(parent = emptyenv())
load(file("published-reference-design.RData"), envir = published)
x <- published$exome
y <- published$chYexons
stopifnot(identical(names(x), c("CHR", "start", "end", "length", "GC", "chrY")),
          identical(names(y), c("CHR", "start", "end", "length", "GC")),
          identical(study$chrom, x$CHR), identical(study$start, x$start),
          identical(study$end, x$end), identical(ys$CHR, y$CHR),
          identical(ys$start, y$start), identical(ys$end, y$end))
equal_values <- function(a, b) (is.nan(a) & is.nan(b)) | (!is.na(a) & !is.na(b) & a == b)
ys_at <- nrow(auto) + seq_len(nrow(ys))
all_at <- seq_len(nrow(study))
checks_saved <- list(
    published_design_rows = nrow(x), published_chrY_rows = nrow(y),
    rounded_GC_disagreements = sum(!equal_values(rounded[all_at], x$GC)),
    unrounded_chrY_GC_disagreements = sum(!equal_values(ratio[ys_at], y$GC)),
    length_disagreements = sum(reference$length[all_at] != x$length) + sum(reference$length[ys_at] != y$length),
    chrY_flags_disagreements = sum((study$chrom == "chrY") != as.logical(x$chrY))
)
report <- list(Biostrings = as.character(packageVersion("Biostrings")), R = R.version.string,
               chromosomes_verified_by_both_selectors = length(checks), scalar_subseq_checks = sum(unlist(checks)),
               published_reference_design = checks_saved)
jsonlite::write_json(report, file.path(out, "direct-check.json"), pretty = TRUE, auto_unbox = TRUE)
