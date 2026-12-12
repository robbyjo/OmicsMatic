# Recover each slide's full 1,000-gene assay, as selected in the published preprocessing script.
# Rscript spyrrow_study_panel.R prepared_inputs GEO_counts new_panel_dir
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L, !dir.exists(args[3]))
dir.create(args[3], recursive = TRUE)
metadata <- fread(file.path(args[1], "metadata.tsv.gz"))
cases <- fread(file.path(args[1], "cases.tsv"))
result <- list()
for (slide in unique(metadata$slide)) {
  files <- list.files(args[2], pattern = paste0("^GSE289194_", slide, "_.*_exprMat_file[.]csv[.]gz$"), full.names = TRUE)
  stopifnot(length(files) == 1L)
  tab <- fread(files, nThread = 4, fill = TRUE)
  nm <- names(tab)
  genes <- nm[if ("cell" %in% nm) 4:1003 else 3:1002]
  stopifnot(length(unique(genes)) == 1000, all(c("RAMP2", "CD83") %in% genes))
  tab <- tab[!is.na(tab[[tail(nm, 1L)]])]
  ids <- if ("cell" %in% nm) paste(slide, tab$cell, sep = "_") else paste(slide, tab$cell_ID, tab$fov, sep = "_")
  stopifnot(!anyDuplicated(ids))
  for (index in which(startsWith(cases$unit, paste0(slide, ":")))) {
    lbl <- cases$case[index]
    cells <- metadata$cell[metadata$unit == cases$unit[index]]
    matched <- match(cells, ids)
    stopifnot(!anyNA(matched))
    expr <- tab[matched, ..genes]
    stopifnot(!anyNA(expr))
    expr[, cell := cells]
    setcolorder(expr, c("cell", genes))
    folder <- file.path(args[3], lbl)
    dir.create(folder)
    fwrite(expr, file.path(folder, "expression.tsv.gz"), sep = "\t", quote = FALSE)
    stopifnot(file.copy(file.path(args[1], lbl, "coordinates.tsv.gz"), file.path(folder, "coordinates.tsv.gz")))
  }
  result[[slide]] <- genes
  rm(tab)
  gc()
}
stopifnot(file.copy(file.path(args[1], "cases.tsv"), file.path(args[3], "cases.tsv")))
write_json(result, file.path(args[3], "assay-genes.json"), pretty = TRUE)
