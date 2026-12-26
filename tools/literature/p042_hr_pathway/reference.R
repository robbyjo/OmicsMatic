# SPDX-License-Identifier: GPL-3.0-or-later
# Invoke only via check.py, which checks the original script digest first.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L, !file.exists(args[3]), dir.create(args[3]))
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(tibble)
  library(readr)
  library(tidyr)
  library(stringr)
  library(dplyr)
})
options(readr.num_threads = 1L, readr.show_progress = FALSE, dplyr.summarise.inform = FALSE)
source.lines <- readLines(args[1], warn = FALSE)
setwd(args[2])
input <- read_tsv("scores.tsv", show_col_types = FALSE)
df_crf <- select(input, tumor_id)
df_hrd <- select(input, tumor_id, prop)
df_pam50 <- select(input, tumor_id, pam50)
# Only relocate the original directories. Evaluate all eight variant file readers
# and both copy-number overlaps from the original source.
src <- source.lines[1:218]
for (prefix in c("~/analysis/08_breast/", "/home/users/chrono0707/analysis/08_breast/"))
    src <- gsub(prefix, "./", src, fixed = TRUE)
eval(parse(text = src))
reported <- names(warnings())
stopifnot(all(grepl("Using one column matrices", reported, fixed = TRUE)))
writeLines(as.character(length(reported)), file.path(args[3], "deprecated.txt"))
stopifnot(setequal(names(df_s)[-1], input$tumor_id), setequal(names(df_g)[-1], input$tumor_id))
# Evaluate the original expressions immediately before their plotting stages.
panel <- function(lines) {
  statement <- paste(source.lines[lines], collapse = "\n")
  statement <- sub("[[:space:]]*%>%[[:space:]]*ggplot.*$", "", statement)
  statement <- sub("[[:space:]]*%>%[[:space:]]*$", "", statement)
  eval(parse(text = statement), envir = .GlobalEnv)
}
samples <- panel(226:234)
subtypes <- panel(254)
germline <- panel(259:265)
somatic <- panel(275:283)
put <- function(data, file) write_tsv(data, file.path(args[3],file))
put(samples, "samples.tsv")
put(subtypes, "subtype.tsv")
put(germline, "germline.tsv")
put(somatic, "somatic.tsv")
put(df_g, "germline-calls.tsv")
put(df_s, "somatic-calls.tsv")
