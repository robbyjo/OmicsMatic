# Re-run the published spatial operations on the two Figure 1E fields.
# Arguments: original study SPE or its P007_9/P016_8 subset, new output directory,
# and an optional permutation count (the paper's testInteractions default is 1,000).
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 2:3)
input <- args[[1]]
out <- args[[2]]
if (dir.exists(out)) stop("Use a fresh output directory")
dir.create(out, recursive = TRUE)
iterations <- if (length(args) == 3L) as.integer(args[[3]]) else 1000L
stopifnot(iterations > 0)
suppressPackageStartupMessages({
    library(imcRtools)
    library(cytomapper)
    library(BiocParallel)
    library(SingleCellExperiment)
})
options(digits = 17)
data.table::setDTthreads(1)
write_tsv <- function(x, name) {
    write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
selected <- c("P007_9","P016_8")
spe <- readRDS(input)
spe <- spe[, as.character(spe$ID) %in% selected]
stopifnot(ncol(spe) == 5860, setequal(unique(as.character(spe$ID)), selected),
          !anyDuplicated(colnames(spe)), all(c("Pos_X","Pos_Y") %in% colnames(spatialCoords(spe))))
name <- "delaunay_interaction_graph"
edges <- function(x, pair_name) {
    cp <- colPair(x, pair_name)
    data.frame(from = colnames(x)[S4Vectors::from(cp)], to = colnames(x)[S4Vectors::to(cp)])
}
stored <- edges(spe, name)
write_tsv(stored, "stored-edges.tsv")
# Reload only the data needed by these operations to preserve space on large objects.
rebuilt <- buildSpatialGraph(spe, img_id = "sample_id", type = "delaunay",
                             max_dist = 20, name = "repeat_delaunay",
                             BPPARAM = SerialParam())
repeated <- edges(rebuilt, "repeat_delaunay")
write_tsv(repeated, "rebuilt-edges.tsv")
rm(rebuilt)
for (use_proportions in c(FALSE,TRUE)) {
    temp <- aggregateNeighbors(spe, colPairName = name, aggregate_by = "metadata",
                               count_by = "celltype_level2", proportions = use_proportions,
                               name = "repeated")
    composition <- as.data.frame(temp$repeated, optional = TRUE)
    write_tsv(data.frame(cell_id = colnames(temp), composition, check.names = FALSE),
              if (use_proportions) "proportions.tsv" else "counts.tsv")
    rm(temp)
}
coordinates <- spatialCoords(spe)
cells <- data.frame(cell_id = colnames(spe), roi = as.character(spe$ID),
                    sample_id = as.character(spe$sample_id), object_id = spe$ObjectNumber,
                    x = coordinates[,"Pos_X"], y = coordinates[,"Pos_Y"],
                    level1 = as.character(spe$celltype_level1), level2 = as.character(spe$celltype_level2))
distance_api <- if ("minDistToCells" %in% getNamespaceExports("imcRtools")) "minDistToCells" else "distToCells"
distance <- function(mask) {
    call_args <- list(object = spe, x_cells = mask, img_id = "sample_id", name = "repeated",
                      coords = c("Pos_X","Pos_Y"), return_neg = TRUE, BPPARAM = SerialParam())
    if (distance_api == "distToCells") call_args$statistics <- "min"
    result <- do.call(getExportedValue("imcRtools", distance_api), call_args)
    values <- result$repeated[match(colnames(spe), colnames(result))]
    as.numeric(values)
}
cells$distance_dc <- distance(cells$level1 == "DC")
cells$distance_cd8 <- distance(cells$level1 == "CD8T")
dyad <- (cells$distance_dc < 15 & cells$level1 == "CD8T") |
        (cells$distance_cd8 < 15 & cells$level1 == "DC")
dyad[is.na(dyad)] <- TRUE
cells$dyad <- dyad
cells$distance_dyad <- distance(dyad)
cells$dyad_distance_bin <- as.character(cut(cells$distance_dyad, c(-Inf,0,15,30,Inf)))
cells$stored_distance_dc <- spe$Distance_to_DC
cells$stored_distance_cd8 <- spe$Distance_to_CD8
cells$stored_dyad <- as.logical(spe$CD8_DC_dyad)
# Read the deposited numeric dyad distance independently using original_deposit.R.
cells$stored_dyad_distance_bin <- as.character(spe$Distance_to_CD8_DC_dyad_binned)
write_tsv(cells, "cells.tsv")
classic <- countInteractions(spe, group_by = "ID", label = "celltype_level1", colPairName = name, method = "classic")
write_tsv(as.data.frame(classic), "observed-classic.tsv")
tested <- testInteractions(spe, group_by = "ID", label = "celltype_level1", colPairName = name,
                           p_threshold = 0.05, method = "classic", iter = iterations,
                           BPPARAM = SerialParam(RNGseed = 221029))
write_tsv(as.data.frame(tested), "tested-classic.tsv")
pkg <- c("imcRtools","cytomapper","SpatialExperiment","RTriangle","igraph","data.table","BiocParallel",
         "SingleCellExperiment","EBImage","MatrixGenerics","distances")
receipt <- list(scope = "Two Figure 1E fields with source-deposited annotations and graph",
                original_input = basename(input), samples = selected, cells = ncol(spe),
                stored_edges = nrow(stored), rebuilt_edges = nrow(repeated), permutations = iterations,
                permutation_rng_seed = 221029, r_version = R.version.string, distance_api = distance_api,
                versions = as.list(setNames(vapply(pkg,function(x) as.character(packageVersion(x)),character(1)),pkg)),
                interaction_rows = nrow(tested))
jsonlite::write_json(receipt, file.path(out,"run.json"), auto_unbox = TRUE, pretty = TRUE)
