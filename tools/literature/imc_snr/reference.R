# P040, an independent streaming check for the exact two archived RDS inputs.
# Run with Rscript --vanilla reference.R images.rds masks.rds otsu.R out.tsv [first last]
# Verify both releases with prepare.py and the EBImage source hash with verify.py.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(4L, 6L), !file.exists(args[4]))
first <- if (length(args) == 6L) as.integer(args[5]) else 1L
last <- if (length(args) == 6L) as.integer(args[6]) else 352L
stopifnot(1 <= first, first <= last, last <= 352)
options(digits = 17, warn = 2)
masks <- attr(readRDS(args[2]), "listData")
stopifnot(length(masks) == 352L, !anyDuplicated(names(masks)))

# Evaluate only the original numerical function on one already validated numeric
# grayscale matrix. These bindings replace the EBImage object dispatch, not any
# histogram, threshold or scoring code. No S4 package installation is required.
upstream <- new.env(parent = globalenv())
upstream$validImage <- function(x) {
    stopifnot(is.matrix(x), is.double(x), all(is.finite(x)), min(x) >= 0)
}
upstream$Grayscale <- 0L
upstream$colorMode <- function(x) 0L
upstream$castImage <- identity
upstream$numberOfFrames <- function(x, type) 1L
sys.source(args[3], envir = upstream)

summarize <- function(x, cutoff) {
    if (is.nan(cutoff)) return(c(0, 0, NaN, NaN, NaN))
    s <- x[x > cutoff]
    n <- x[x <= cutoff]
    a <- mean(s)
    b <- mean(n)
    c(length(s), length(n), a, b, a / b)
}

input <- gzfile(args[1], "rb")
dest <- file(args[4], "wt")
cat("image_id\tpage\tthreshold\tpixels\tsignal_pixels\tnoise_pixels\tsignal_mean\tnoise_mean\tsnr\n",
    file = dest)
# Read the XDR doubles directly without keeping a 28 GB S4 object in memory.
# The metadata has four extra symbol definitions in field one. Width and
# height follow the label raster, including the short field at position 90.
stopifnot(length(readBin(input, "raw", 314L)) == 314L)
for (i in seq_len(last)) {
    dims <- attr(masks[[i]], "dim")
    size <- prod(dims)
    header <- readBin(input, integer(), 2L, endian = "big")
    stopifnot(identical(header, as.integer(c(66318, size * 40L))))
    for (j in seq_len(40L)) {
        values <- readBin(input, double(), size, endian = "big")
        stopifnot(length(values) == size)
        if (i < first) next
        dim(values) <- dims
        limits <- range(values)
        threshold <- if (limits[1] == limits[2]) NaN else
            unname(upstream$otsu(values, range = limits, levels = 65536L))
        v <- c(threshold, size, summarize(values, threshold))
        cat(names(masks)[i], j, paste(sprintf("%.17g", v), collapse = "\t"),
            sep = "\t", file = dest)
        cat("\n", file = dest)
    }
    n <- if (i == 1L) 715L else 656L
    metadata <- readBin(input, "raw", n)
    stopifnot(length(metadata) == n, identical(tail(metadata, 4), as.raw(c(0, 0, 0, 254))))
    if (i %% 10L == 0L) {
        flush(dest)
        message("Reached field ", i, " of ", last)
    }
}
close(input)
close(dest)
message(R.version.string)
