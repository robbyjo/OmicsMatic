# Rebuild the inputs to the authors' Figure 1b layer-depth plot from the public QS files.
suppressPackageStartupMessages({
    library(Matrix)
    library(dplyr)
    library(purrr)
    library(stringr)
    library(rlang)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("Expected data directory, author Rmd, published labels, GCS input receipt, and new result file.")
if (file.exists(args[5])) stop("Choose a fresh result path.")
data_dir <- args[1]
author_script_sha <- "50b730b98903e62118b12cc2d7dc1730a809a5d0b0c9ccb8a0f99db5343532a7"
stopifnot(identical(digest::digest(file = args[2], algo = "sha256"), author_script_sha))
refs <- jsonlite::fromJSON(args[4])$objects
stopifnot(nrow(refs) == 5L, all(refs$full_generation_readback_verified))
for (i in seq_len(nrow(refs))) {
    path <- file.path(data_dir, refs$relative[i])
    stopifnot(file.size(path) == refs$bytes[i], digest::digest(file = path, algo = "sha256") == refs$sha256[i])
}
load_qs <- function(name) qs::qread(file.path(data_dir, paste0(name, ".qs")), nthreads = 4)
paper_labels <- jsonlite::fromJSON(args[3])$top_to_bottom
source_lines <- readLines(args[2], warn = FALSE)
Ex_plot <- load_qs("Ex_plot_data")
# This verified block computes layer-consensus strings and the authors' complete manual layer dictionary.
eval(parse(text = source_lines[657:737]))
score <- load_qs("Bead_Mapping_Matrix")
stopifnot(inherits(score, "dgCMatrix"), ncol(score) == 1937L, nrow(score) == 4833773L)
cell_keys <- sub("=.*$", "", colnames(score))
cell_names <- sub("^[^=]*=", "", colnames(score))
bead <- paste0("MBASS", rownames(score))
stopifnot(!anyDuplicated(cell_keys), !anyDuplicated(cell_names), !anyDuplicated(bead))
meta <- load_qs("Bead_Metadata")
metadata_count <- nrow(meta)
mi <- match(bead, rownames(meta))
stopifnot(!anyNA(mi))
inside <- !is.na(meta$CSHL_acronym[mi]) & !meta$originalIsOutsideCCF[mi]
cortex <- inside & !is.na(meta$TopStruct[mi]) & meta$TopStruct[mi] == "Isocortex"
puck <- as.character(meta$Puck_Depth[mi])
stopifnot(!anyNA(inside), !anyNA(cortex), !anyNA(puck))
rm(meta, mi)
invisible(gc())
depth <- load_qs("23_Cortex_L1L6pct")
stopifnot(!anyDuplicated(rownames(depth)), all(is.finite(depth$L1_L6_depth)))
di <- match(bead, rownames(depth))
ct_meta <- data.table::fread(file.path(data_dir, "CellType_Metadata.tsv"), data.table = FALSE)
ci <- match(cell_keys, ct_meta$key)
stopifnot(!anyNA(ci))
neurons <- ct_meta$cell_class[ci] == "neuron"
examples <- c("Ex_Rorb_Ptpn20", "Ex_Ebf2_Iigp1_1", "SerEx_Fev_A2m", "Inh_Nrk_Kctd16")
examples_record <- list()
assigned <- integer(nrow(score))
layers <- vector("list", ncol(score))
for (k in seq_len(ncol(score))) {
    lo <- score@p[k] + 1L
    hi <- score@p[k + 1L]
    if (lo > hi) next
    entries <- seq.int(lo, hi)
    pos <- score@i[entries[score@x[entries] > 0.3]] + 1L
    if (!length(pos)) next
    assigned[pos] <- assigned[pos] + 1L
    cell <- cell_names[k]
    if (cell %in% examples) {
        selected <- table(puck[pos])
        examples_record[[cell]] <- list(all_arrays = length(selected), all_beads = sum(selected),
                                        arrays_at_least_ten = sum(selected >= 10), beads_at_least_ten = sum(selected[selected >= 10]))
    }
    if (!neurons[k] || !cell %in% names(Ex_main_layers_string)) next
    pts <- pos[cortex[pos] & !is.na(di[pos])]
    if (length(pts) <= 50L) next
    mapping <- unname(layer2manualIntegration[Ex_main_layers_string[[cell]]])
    if (is.na(mapping)) next
    values <- depth$L1_L6_depth[di[pts]]
    layers[[k]] <- data.frame(cell_type = cell, n_beads = length(pts), layer = as.character(mapping),
                              median_radial_depth = median(values), mean_radial_depth = mean(values))
}
results <- do.call(rbind, layers)
layer_levels <- c("L2", "L2/3", "L3", "L4", "L4/5", "L5", "L5/6", "L5/6 NP", "L6", "L6b")
results <- results[order(match(results$layer, layer_levels), results$median_radial_depth), ]
stopifnot(!anyNA(results), length(examples_record) == length(examples))
record <- list(paper = "P055", doi = "10.1038/s41586-023-06818-7", panel = "1b",
               method = "Applied the public figure code's >0.3 score, CCF and Isocortex filters, integrated neuronal identity, >50 depth observations, manual layer assignment and median-depth ordering to the original global QS objects. Used the deposited bead depths.",
               source_sha256 = author_script_sha, input_sha256 = as.list(setNames(refs$sha256, refs$relative)),
               R = R.version.string, packages = as.list(sapply(c("qs","Matrix","RApiSerialize","stringfish","dplyr","purrr"), function(pkg) as.character(packageVersion(pkg)))),
               original_metadata_rows = metadata_count, score_matrix_rows = nrow(score), score_matrix_columns = ncol(score),
               score_matrix_nonzero = length(score@x), original_depth_rows = nrow(depth),
               strict_beads = sum(assigned > 0L), strict_assignments = sum(as.double(assigned)), strict_multiple_types = sum(assigned > 1L),
               figure_1e_to_h_global_matrix = examples_record, retained_cell_types = nrow(results),
               depth_observations = sum(results$n_beads), matched_labels = length(intersect(results$cell_type, paper_labels)),
               order_identical = identical(as.character(results$cell_type), as.character(paper_labels)),
               labels_missing_from_reconstruction = as.list(setdiff(paper_labels, results$cell_type)),
               additional_reconstructed_labels = as.list(setdiff(results$cell_type, paper_labels)), cell_types = results)
jsonlite::write_json(record, args[5], auto_unbox = TRUE, pretty = TRUE, digits = 12)
