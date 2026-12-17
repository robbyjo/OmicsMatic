# Numeric reference for wg-blimp v0.10.0, b63eaba2c7dd077a0c4f7cd7c130896f1efb5f9f.
# Run only after verifying the five source hashes. No tools are installed.
# Only synthetic summary values are used. Coordinates are artificial sort keys.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L)
  stop("Usage: Rscript --vanilla reference.R SOURCE_DIR EMPTY_TEMP_DIR")
sourceDir <- normalizePath(args[1L], mustWork = TRUE)
out <- normalizePath(args[2L], mustWork = TRUE)
stopifnot(dir.exists(out), !length(list.files(out, all.files = TRUE, no.. = TRUE)))
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
saveTable <- function(x, file) {
  write.table(x, file.path(out, paste0(file, ".tsv")), sep = "\t",
              row.names = FALSE, quote = FALSE, na = "NA")
}
upstream <- function(name) {
  path <- if (name == "server") "shiny_server.R" else
    paste0("snakemake_wrapper_scripts_", name, ".R")
  file.path(sourceDir, path)
}
# Line spans refer to the pinned files. Only the indicated expressions run.
fragment <- function(name, first, last = first) {
  lines <- readLines(upstream(name), warn = FALSE)
  stopifnot(last <= length(lines))
  parse(text = lines[first:last], keep.source = FALSE)
}

# Run the actual metrics functions, including their own data.table input and output.
# The source expects six columns with counts in columns 5 and 6. Columns 2 to 4
# are unused numeric placeholders. Totals include axes absent from the panel.
sys.source(upstream("methylationMetrics"), envir = environment())
axes <- c("Beta", "Delta", "Empty")
metrics <- data.frame(
  sample = c("C", "A", "A", "B", "C", "B", "A", "B", "C", "B", "A"),
  axis = c("Beta", "Delta", "Beta", "Beta", "Beta", "Beta", "Delta",
           "Delta", "Other", "Other", "Other"),
  methylated = c(0, 1, 0, 3, 1, 1, 8, 4, 4, 5, 1),
  other = c(0, 1, 3, 1, 0, 3, 2, 0, 0, 5, 0)
)
saveTable(metrics, "metrics")
saveTable(data.frame(axis = axes), "axes")
samples <- unique(metrics$sample)
files <- file.path(tempdir(), paste0(samples, "_CpG.bedGraph"))
for (i in seq_along(samples)) {
  z <- metrics[metrics$sample == samples[i], ]
  values <- data.frame(z$axis, 1, 2, 0, z$methylated, z$other)
  write.table(values, files[i], sep = "\t", quote = FALSE, row.names = FALSE)
}
wide <- wgbs.methylation.computeMethylationMetrics(files, tempfile(), axes)
stopifnot(identical(wide$sample, samples),
          is.nan(wide[[2L]][1L]), is.nan(wide[[3L]][1L]),
          all(is.nan(wide[[5L]])), wide[[3L]][3L] == 0.5,
          abs(wide[[4L]][2L] - 0.65) < 1e-14,
          abs(wide[[2L]][2L] - 0.575) < 1e-14)
long <- data.frame(sample = rep(samples, each = 1L + length(axes)),
                   axis = rep(c("ALL", axes), length(samples)),
                   mean = as.vector(t(as.matrix(wide[, -1L, with = FALSE]))))
# Preserve NaN separately from ordinary missingness on disk.
long$mean <- as.character(long$mean)
saveTable(long, "expect-metrics")

# The prepared rows already carry caller effects and counts. No original
# intervals, overlap operations, genomic annotations or browser are used.
item <- function(tool, axis, start, diff, q = NA_real_, count = 5L, span = 8L) {
  data.frame(contrast = "SYN", axis, start, end = start + span,
             num_cpgs = count, diff, qValue = q, tool, mean_cov = NA_real_)
}
regions <- rbind(
  item("metilene", "Delta", 10, .2, .05),
  item("bsseq", "Delta", 10, -.2),
  item("camel", "Delta", 10, .2),
  item("bsseq", "Delta", 14, .199999),
  item("bsseq", "Beta", 7, .5, count = 4),
  item("camel", "Beta", 20, -.5, count = 4),
  item("metilene", "Delta", 20, -.2, 0),
  item("metilene", "Beta", 5, .5, .050001),
  item("metilene", "Beta", 10, .3),
  item("metilene", "Beta", 15, .4, 1),
  item("metilene", "Delta", 40, -.5, .049999),
  item("metilene", "Delta", 50, .5, .01, 4),
  item("camel", "Delta", 60, -.199999),
  item("bsseq", "Beta", 30, -.25),
  item("camel", "Beta", 40, .25),
  item("metilene", "Delta", 70, .5, .03),
  item("bsseq", "Beta", 50, .55),
  item("metilene", "Xray", 30, .32, .05),
  item("camel", "Zebra", 10, .32),
  item("metilene", "Xray", 10, .28, .04),
  item("metilene", "Delta", 10, .3, .01, span = 7),
  item("camel", "Delta", 10, .4),
  item("bsseq", "Delta", 10, .9),
  item("camel", "Beta", 60, .8, count = 10, span = 20),
  item("metilene", "Beta", 70, -1, .05, 12, 16),
  item("metilene", "Beta", 70, 1, 0, 12, 16),
  item("metilene", "Delta", 80, -.9),
  item("bsseq", "Zebra", 10, -.2),
  item("camel", "Delta", 90, .5)
)
saveTable(regions, "regions")
regions$row <- seq_len(nrow(regions))
fastaIndex <- data.frame(V1 = c("Delta", "Beta", "Empty"))
saveTable(data.frame(axis = fastaIndex$V1), "order")

# Each distinct sample contributes once. Omit one key for B and a different
# key for all samples. Conflicting duplicates test both a numeric and an NA first match.
keys <- unique(regions[, c("axis", "start", "end")])
makeCoverage <- function(id, baseline) {
  k <- subset(keys, !(axis == "Delta" & start == 80) &
                !(id == "B" & axis == "Beta" & start == 30))
  value <- rep(baseline, nrow(k))
  value[k$axis == "Delta" & k$start == 70] <- baseline - .125
  value[k$axis == "Delta" & k$start == 90] <- baseline + .25
  if (id == "C") value[k$axis == "Beta" & k$start == 40] <- NA_real_
  data.frame(contrast = "SYN", sample = id, k, coverage = value)
}
covRows <- rbind(makeCoverage("A", 2), makeCoverage("C", 9), makeCoverage("B", 4),
                 data.frame(contrast = "SYN", sample = c("A", "C"), axis = c("Delta", "Beta"),
                            start = c(10, 40), end = c(18, 48), coverage = c(80, 90)))
saveTable(covRows, "coverage")

minCpG <- 5L
minDiff <- .20
rawData <- subset(regions, tool == "bsseq")
rawData$meanDiff <- rawData$diff
rawData$n <- rawData$num_cpgs
eval(fragment("dmrCombination", 31, 33))
stopifnot(identical(validData$row, c(2L, 14L, 17L, 23L, 28L)))
# Stand in for concatenation of three range containers using their supplied
# numeric rows, in the caller order at line 92. The sort itself is upstream R.
combinedDMRs <- rbind(validData[, names(regions)], subset(regions, tool == "camel"),
                      subset(regions, tool == "metilene"))
seqs <- combinedDMRs$axis
eval(fragment("dmrCombination", 110, 112))
regionTable <- sortedDMRs
eval(fragment("regionAnnotation", 89))
dmrs <- regionTable
dmrs$chr <- dmrs$axis
eval(fragment("dmrAnnotation", 17))
coverages <- sapply(unique(covRows$sample), function(id) {
  coverage <- covRows[covRows$sample == id, c("axis", "start", "end", "coverage")]
  names(coverage) <- paste0("V", 1:4)
  eval(fragment("dmrAnnotation", 22, 24))
})
eval(fragment("dmrAnnotation", 27))
stopifnot(identical(dmrs$row,
                    c(21L, 2L, 23L, 3L, 22L, 1L, 7L, 11L, 12L, 13L, 16L, 27L, 29L,
                      8L, 9L, 10L, 6L, 14L, 15L, 17L, 24L, 25L, 26L, 28L, 19L, 20L, 18L)),
          all(dmrs$mean_cov[dmrs$row %in% 1:3] == 5),
          setequal(dmrs$row[is.na(dmrs$mean_cov)], c(14, 15, 27)),
          dmrs$mean_cov[dmrs$row == 16] == 4.875, dmrs$mean_cov[dmrs$row == 29] == 5.25)
browserRows <- function(input) {
  selectedTable <- as.data.table(dmrs)
  eval(fragment("server", 116, 125))
  selectedTable$row
}
input <- list(cpgFilter = c(5, .Machine$integer.max), diffFilter = c(.20, 1),
              lengthFilter = c(0, .Machine$integer.max), covFilter = 5,
              qFilter = c(0, .05), toolFilter = NULL)
selected <- browserRows(input)
expected <- data.frame(row = dmrs$row, mean_cov = dmrs$mean_cov, selected = dmrs$row %in% selected)
stopifnot(setequal(expected$row[!expected$selected], c(6, 8, 10, 12, 13, 14, 15, 16, 27)))
saveTable(expected, "expect-regions")
# Additional exact-boundary checks performed independently of the default output.
input$toolFilter <- "metilene"
input$qFilter <- c(.01, .05)
stopifnot(setequal(browserRows(input), c(1, 9, 11, 18, 20, 21, 25)))
input$qFilter <- c(.05, .05)
stopifnot(setequal(browserRows(input), c(1, 9, 18, 25)))
input$lengthFilter <- c(8, 8)
input$cpgFilter <- c(5, 5)
input$diffFilter <- c(.2, .2)
stopifnot(identical(browserRows(input), 1L))
cat(nrow(long), "metric rows and", nrow(expected), "combined rows with", length(selected), "selected\n")
