# SPDX-License-Identifier: GPL-3.0-or-later
# Independent small-panel control for SAIGE 1.5.2 sparse relatedness.
# Run with Rscript --vanilla. No installed SAIGE package is needed.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) {
    stop("Expected BED_PREFIX RANDOM_MARKERS CUTOFF MIN_MAF MAX_MISSING NEW_OUT_DIR")
}
prefix <- args[1L]
k <- as.numeric(args[2L])
cutoff <- as.numeric(args[3L])
min_maf <- as.numeric(args[4L])
max_missing <- as.numeric(args[5L])
out <- args[6L]
stopifnot(is.finite(k), k == floor(k), k >= 1, k <= 10000,
          is.finite(cutoff), cutoff >= 0, cutoff <= 2,
          is.finite(min_maf), min_maf >= 0, min_maf <= 0.5,
          is.finite(max_missing), max_missing >= 0, max_missing <= 1)
if (file.exists(out)) stop("Use a new output directory")

# Model float32 conversions only at the upstream filtering boundaries.
f32 <- function(x) {
    bytes <- writeBin(as.double(x), raw(), size = 4L, endian = "little")
    readBin(bytes, "double", n = length(x), size = 4L, endian = "little")
}

read_six <- function(suffix) {
    data <- read.table(paste0(prefix, suffix), header = FALSE, quote = "",
                       comment.char = "", colClasses = "character", na.strings = NULL,
                       row.names = NULL, nrows = 10001L, check.names = FALSE)
    if (ncol(data) != 6L || nrow(data) < 1L || nrow(data) > 10000L) {
        stop("Provide a six-column control with 1 to 10,000 rows in ", suffix)
    }
    if (anyDuplicated(data[[2L]])) stop("Nonunique IDs in ", suffix)
    data
}
fam <- read_six(".fam")
bim <- read_six(".bim")
n <- nrow(fam)
m <- nrow(bim)
stopifnot(n <= 1000L, n * m <= 2000000L)
stride <- ceiling(n / 4)
bed <- readBin(paste0(prefix, ".bed"), "raw", n = 4L + m * stride)
if (length(bed) != 3L + m * stride ||
    !identical(as.integer(bed[1:3]), c(108L, 27L, 1L))) {
    stop("Expected a variant-major BED matching the FAM and BIM")
}

# Decode PLINK's least-significant pair first and discard row padding.
bytes <- matrix(as.integer(bed[-(1:3)]), nrow = stride)
dosage <- matrix(0, nrow = n, ncol = m)
lookup <- c(2, NA_real_, 1, 0)
for (i in seq_len(n)) {
    j <- i - 1L
    codes <- bitwAnd(bitwShiftR(bytes[1L + j %/% 4L, ], 2L * (j %% 4L)), 3L)
    dosage[i, ] <- lookup[1L + codes]
}
missing <- colSums(is.na(dosage))
if (any(missing == n)) stop("All-missing marker has no imputable frequency")
observed <- f32(colSums(dosage, na.rm = TRUE) / (2 * (n - missing)))
fill <- floor(2 * observed + 0.5)
for (j in which(missing > 0)) dosage[is.na(dosage[, j]), j] <- fill[j]

# C++ selects markers using post-imputation allele counts. The denominator
# of both the final GRM and its diagonal includes every passing marker.
p <- colMeans(dosage) / 2
freq <- f32(p)
pass <- pmin(freq, f32(1 - freq)) >= f32(min_maf) & f32(missing / n) <= f32(max_missing)
kept <- which(pass)
compressed <- freq[kept]
pool <- if (min_maf > 0) {
    which(compressed >= min_maf & compressed <= 1 - min_maf)
} else {
    which(compressed > 0 & compressed < 1)
}
if (length(pool) < k) stop("Insufficient markers for the random screening panel")
set.seed(1L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
# The upstream call is sample() on compressed indices. In particular, R
# treats a length-one positive integer vector as an upper bound.
drawn <- sample(pool, size = k, replace = FALSE)
draw <- integer(m)
draw[kept[drawn]] <- seq_len(k)

# Work in double precision, including the post-imputation frequency, for
# an independent estimate of every coefficient. Constant markers contribute zero.
p <- p[kept]
sd <- sqrt(2 * p * (1 - p))
sd[sd == 0] <- 1
z <- sweep(sweep(dosage[, kept, drop = FALSE], 2L, 2 * p), 2L, sd, "/")
full <- tcrossprod(z) / length(kept)
screen <- tcrossprod(z[, drawn, drop = FALSE]) / k
stopifnot(all(is.finite(full)), all(is.finite(screen)))

if (!dir.create(out, recursive = TRUE)) stop("Cannot create output directory")
markers <- data.frame(variant_index = seq_len(m), marker = bim[[2L]],
                      frequency = sprintf("%.17g", freq), missing = missing,
                      passed = as.integer(pass), draw = draw)
write.table(markers, file.path(out, "markers.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write_pairs <- function() {
    f <- file(file.path(out, "full.tsv"), "wt")
    on.exit(close(f))
    writeLines("i\tj\tvalue\tscreen", f)
    for (i in seq_len(n)) {
        j <- seq_len(i)
        writeLines(sprintf("%d\t%d\t%.17g\t%.17g", i, j, full[i, j], screen[i, j]), f)
    }
}
write_pairs()

# Preserve all pairs so the caller can inspect screening misses near and far
# from the cutoff rather than losing them through early filtering.
above <- lower.tri(full) & full >= f32(cutoff)
cat(sprintf("QC markers %d, sampling pool %d, draws %d, pairs above cutoff %d, missed by screen %d\n",
            length(kept), length(pool), k, sum(above), sum(above & screen < f32(cutoff))))
