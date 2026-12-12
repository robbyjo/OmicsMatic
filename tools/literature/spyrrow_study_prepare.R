# Rebuild the paper's demo-case inputs from the v0.0.1 archived R objects.
# Rscript spyrrow_study_prepare.R path/to/demo_data geo_count_directory output_directory
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3, !dir.exists(args[3]))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(jsonlite))
demo <- function(stem) readRDS(file.path(args[1], paste0(stem, ".rds")))
metadata <- demo("Lymphoma.meta")
counts <- demo("Lymphoma_count")
published <- demo("cell_cell_communication_res")
niches <- demo("spatial_niche")
stopifnot(identical(rownames(metadata), colnames(counts)), !anyDuplicated(niches$Barcode))
ids <- rownames(metadata)
niche <- niches$CN_cluster[match(ids, niches$Barcode)]
stopifnot(!anyNA(niche))
a <- match(published$cell1, ids)
b <- match(published$cell2, ids)
stopifnot(!anyNA(a), !anyNA(b), identical(rownames(published), paste(ids[a], ids[b], sep = ":")))
units <- paste(metadata$Slide, metadata$sample_ID, sep = ":")
stopifnot(all(units[a] == units[b]), !anyNA(metadata$sample_ID))
key <- function(x, suffix) sub(paste0("_", suffix, "$"), "", grep(paste0("_", suffix, "$"), x, value = TRUE))
# RAMP2 is the first gene in three of the GEO matrices. The demo count object
# begins with CD83 and omits RAMP2 even though the archived result includes it.
out <- args[3]
dir.create(out, recursive = TRUE)
ramp2 <- rep(NA_real_, length(ids))
raw_checks <- list()
for (slide in sort(unique(metadata$Slide))) {
  files <- list.files(args[2], pattern = paste0("^GSE289194_", slide, "_.*_exprMat_file[.]csv[.]gz$"), full.names = TRUE)
  stopifnot(length(files) == 1L)
  # Read the complete gzip stream sequentially; fread's temporary file is removed on return.
  tab <- fread(files, nThread = 4, fill = TRUE)
  names_seen <- names(tab)
  stopifnot(all(c("fov", "cell_ID", "RAMP2") %in% names_seen))
  # The published F2 CSV includes short rows containing only the two IDs, barcode
  # and first probe. Count and exclude those missing the final assay column.
  short_row <- is.na(tab[[tail(names_seen, 1L)]])
  excluded <- sum(short_row)
  source_rows <- nrow(tab)
  if (excluded) tab <- tab[!short_row]
  source_ids <- if ("cell" %in% names_seen) paste(slide, tab$cell, sep = "_") else paste(slide, tab$cell_ID, tab$fov, sep = "_")
  stopifnot(!anyDuplicated(source_ids))
  j <- which(metadata$Slide == slide)
  matched <- match(ids[j], source_ids)
  if (anyNA(matched)) stop(sprintf("%s has %d unmatched demo barcodes", slide, sum(is.na(matched))))
  ramp2[j] <- tab$RAMP2[matched]
  common <- intersect(rownames(counts), names_seen)
  mismatches <- 0
  largest <- 0
  for (gene in common) {
    diff <- abs(as.numeric(counts[gene, j]) - tab[[gene]][matched])
    if (anyNA(diff)) stop(sprintf("%s has incomplete matched rows for %s", slide, gene))
    mismatches <- mismatches + sum(diff != 0)
    largest <- max(largest, diff)
  }
  raw_checks[[slide]] <- list(source_rows = source_rows, rows_missing_final_column = excluded, demo_cells = length(j), genes_compared = length(common),
                              genes_missing_from_raw = setdiff(rownames(counts), common),
                              fields = length(common) * length(j), different_fields = mismatches,
                              maximum_difference = largest, ramp2_nonzero = sum(ramp2[j] != 0))
  rm(tab)
  gc()
}
stopifnot(!anyNA(ramp2), all(ramp2 >= 0), !("RAMP2" %in% rownames(counts)))
fwrite(data.frame(cell = ids, RAMP2 = ramp2), file.path(out, "ramp2.tsv.gz"), sep = "\t", quote = FALSE)
write_json(raw_checks, file.path(out, "geo-parity.json"), pretty = TRUE, auto_unbox = TRUE)
extra <- Matrix(matrix(ramp2, nrow = 1, dimnames = list("RAMP2", ids)), sparse = TRUE)
counts <- rbind(counts, extra)
genes <- rownames(counts)
stopifnot(!anyDuplicated(make.names(genes)))
ligands <- genes[match(key(names(published), "al"), make.names(genes))]
receptors <- genes[match(key(names(published), "ar"), make.names(genes))]
stopifnot(!anyNA(ligands), !anyNA(receptors))
candidates <- expand.grid(ligand = ligands, receptor = receptors, stringsAsFactors = FALSE)
rnames <- make.names(paste(candidates$ligand, candidates$receptor, sep = ":"))
stopifnot(!anyDuplicated(rnames))
selected <- match(key(names(published), "a2b"), rnames)
pairs <- candidates[selected, ]
stopifnot(!anyNA(pairs), nrow(pairs) == 728,
          identical(key(names(published), "a2b"), key(names(published), "b2a")))
fwrite(pairs, file.path(out, "published-interactions.tsv"), sep = "\t", quote = FALSE)
fwrite(data.frame(cell = ids, unit = units, fov = metadata$FOV, state = metadata$cell_state,
                  niche = niche, sample = metadata$sample_ID, slide = metadata$Slide,
                  x = sprintf("%.17g", metadata$CenterX_global_px),
                  y = sprintf("%.17g", metadata$CenterY_global_px)),
       file.path(out, "metadata.tsv.gz"), sep = "\t", quote = FALSE)
fwrite(data.frame(cell1 = ids[a], cell2 = ids[b]), file.path(out, "published-edges.tsv.gz"),
       sep = "\t", quote = FALSE)
levels <- sort(unique(units))
index <- data.frame(case = sprintf("case-%03d", seq_along(levels)), unit = levels,
                    cells = tabulate(match(units, levels)), archived_edges = tabulate(match(units[a], levels)))
fwrite(index, file.path(out, "cases.tsv"), sep = "\t", quote = FALSE)
for (i in seq_along(levels)) {
  j <- which(units == levels[i])
  folder <- file.path(out, index$case[i])
  dir.create(folder)
  fwrite(data.frame(cell = ids[j], x = sprintf("%.17g", metadata$CenterX_global_px[j]),
                    y = sprintf("%.17g", metadata$CenterY_global_px[j])),
         file.path(folder, "coordinates.tsv.gz"), sep = "\t", quote = FALSE)
  frame <- as.data.table(as.matrix(Matrix::t(counts[, j, drop = FALSE])))
  frame[, cell := ids[j]]
  setcolorder(frame, c("cell", genes))
  fwrite(frame, file.path(folder, "expression.tsv.gz"), sep = "\t", quote = FALSE)
}
stats <- list(cells = length(ids), demo_genes = nrow(counts) - 1L, augmented_genes = nrow(counts), slides = length(unique(metadata$Slide)),
              specimens = length(unique(metadata$sample_ID)), slide_specimen_units = length(levels),
              fovs = length(unique(metadata$FOV)), paper_edges = nrow(published),
              self_edges = sum(a == b), cross_fov = sum(metadata$FOV[a] != metadata$FOV[b]),
              cross_specimen = sum(metadata$sample_ID[a] != metadata$sample_ID[b]),
              cross_slide = sum(metadata$Slide[a] != metadata$Slide[b]), pairs = nrow(pairs),
              ligands = length(ligands), receptors = length(receptors),
              score_columns = ncol(published) - 2L)
write_json(stats, file.path(out, "dimensions.json"), pretty = TRUE, auto_unbox = TRUE)
