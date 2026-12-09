# Invoke upstream LDheatmap on labeled square matrices or diploid hard calls.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 7L)
mode <- args[[1]]
path <- args[[2]]
map.path <- args[[3]]
measure <- args[[4]]
palette <- args[[5]]
flip <- args[[6]] == "true"
out <- args[[7]]
options(digits = 17)
skip <- function(x) { message(x); quit(save = "no", status = 3L) }
for (p in c("LDheatmap", "genetics", "snpStats", "Rcpp"))
    if (!requireNamespace(p, quietly = TRUE)) skip(paste("Missing R package", p))
if (as.character(packageVersion("LDheatmap")) != "1.0.6") skip("Supply LDheatmap version 1.0-6")
if (mode == "genotypes" && as.character(packageVersion("genetics")) != "1.3.8.1.3")
    skip("Supply genetics version 1.3.8.1.3 for the verified genotype estimator")
read.table.input <- function(p) {
    header <- readLines(p, n = 1L, warn = FALSE)
    sep <- if (length(header) && grepl("\t", header, fixed = TRUE)) "\t" else ","
    read.table(p, sep = sep, header = TRUE, quote = '"', comment.char = "", check.names = FALSE,
               colClasses = "character", na.strings = NULL, fill = FALSE, row.names = NULL)
}
tab <- read.table.input(path)
markers <- names(tab)[-1]
if (length(markers) < 2L || any(!nzchar(markers)) || anyDuplicated(markers)) stop("Supply two or more unique marker columns")
ids <- tab[[1]]
if (!nrow(tab) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Row identifiers must be present and unique")
raw <- as.matrix(tab[, -1, drop = FALSE])
missing <- is.na(raw) | raw %in% c("", ".", "NA", "NaN")
raw[missing] <- NA_character_
if (mode == "genotypes") {
    if (names(tab)[[1]] != "sample" || any(!is.na(raw) & !(raw %in% c("0", "1", "2"))))
        stop("Hard-call input needs a sample column followed by 0, 1, 2 or missing genotypes")
    as.marker <- function(x) genetics::genotype(c("A/A", "A/B", "B/B")[as.integer(x) + 1L])
    gdat <- data.frame(lapply(seq_along(markers), function(i) as.marker(raw[, i])), check.names = FALSE)
    names(gdat) <- markers
    if (sum(vapply(gdat, genetics::nallele, integer(1)) == 2L) < 2L) stop("At least two observed biallelic markers are required")
} else {
    if (!identical(ids, markers)) stop("Square matrix row labels must match column markers in order")
    numeric.values <- suppressWarnings(as.numeric(raw))
    if (any(!is.na(raw) & !is.finite(numeric.values))) stop("LD matrix has nonnumeric or infinite values")
    gdat <- matrix(numeric.values, nrow = nrow(raw), dimnames = list(markers, markers))
}
have.map <- nzchar(map.path)
pos <- seq_along(markers) * 1000
if (have.map) {
    pos.table <- read.table.input(map.path)
    if (!identical(names(pos.table), c("marker", "position")) || !identical(pos.table$marker, markers))
        stop("Positions must have marker and position columns in input marker order")
    pos <- suppressWarnings(as.numeric(pos.table$position))
    if (any(!is.finite(pos)) || diff(range(pos)) <= 0) stop("Supply finite positions spanning a nonzero interval")
}
notices <- character()
if (!have.map) notices <- "No positions supplied. Original 1 kb index spacing was used and the physical distance bar was omitted."
if (mode == "matrix") {
    vals <- gdat[upper.tri(gdat)]
    if (any(vals < 0 | vals > 1, na.rm = TRUE))
        notices <- c(notices, "Upper-triangle values outside [0,1] are preserved and have no upstream palette color.")
}
colors <- if (palette == "gray") NULL else if (palette == "blueToRed") "blueToRed" else {
    entries <- trimws(readLines(palette, warn = FALSE))
    if (length(entries) < 1L || any(!grepl("^#[0-9a-fA-F]{6}$", entries)))
        stop("Supply one or more #RRGGBB lines in high-to-low LD order")
    entries
}
grDevices::pdf(file.path(out, "heatmap.pdf"), width = 8, height = 8, useDingbats = FALSE)
result <- tryCatch(
    withCallingHandlers(LDheatmap::LDheatmap(gdat, genetic.distances = pos,
        LDmeasure = if (measure == "r2") "r" else "D'", flip = flip,
        add.map = have.map, color = colors),
        warning = function(w) { notices <<- c(notices, conditionMessage(w)); invokeRestart("muffleWarning") }),
    finally = grDevices::dev.off())
mat <- result$LDmatrix
actual <- colnames(mat)
dropped <- setdiff(markers, actual)
if (length(dropped)) notices <- c(notices, paste("Upstream removed", length(dropped), "loci with other than two observed alleles. See omitted-markers.tsv."))
write.tsv <- function(x, filename) write.table(x, file.path(out, filename), sep = "\t", quote = FALSE,
                                                row.names = FALSE, na = "NA")
write.tsv(data.frame(marker = actual, mat, check.names = FALSE), "matrix.tsv")
fills <- result$LDheatmapGrob$children$heatMap$children$heatmap$gp$fill
stopifnot(length(fills) == length(mat))
f <- matrix(as.character(fills), nrow = nrow(mat), dimnames = dimnames(mat))
write.tsv(data.frame(marker = actual, f, check.names = FALSE), "cell-colors.tsv")
write.tsv(data.frame(marker = actual, position = result$genetic.distances), "positions.tsv")
write.tsv(data.frame(marker = dropped), "omitted-markers.tsv")
write.tsv(data.frame(index = seq_along(result$color), color = result$color), "palette.tsv")
pkgs <- c("LDheatmap", "genetics", "snpStats", "Rcpp")
write.tsv(data.frame(package = c("R", pkgs), version = c(as.character(getRversion()),
    vapply(pkgs, function(p) as.character(packageVersion(p)), character(1)))), "runtime.tsv")
writeLines(unique(notices), file.path(out, "upstream-warnings.txt"))
