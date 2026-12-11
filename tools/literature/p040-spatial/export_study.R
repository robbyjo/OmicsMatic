# Export the study SpatialExperiment without modifying its order or stored graph.
suppressPackageStartupMessages(library(SpatialExperiment))
suppressPackageStartupMessages(library(S4Vectors))
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Usage: Rscript export_study.R spe_TDLN_Mela.rds NEW_DIRECTORY")
if (!dir.create(args[2L], recursive=FALSE)) stop("Choose a new export directory")
spe <- readRDS(args[1L])
obs <- colData(spe)
required <- c("sample_id", "ID", "ROI.ID", "Group", "Location", "celltype_level1", "celltype_level2", "ObjectNumber")
stopifnot(all(required %in% names(obs)), ncol(spe) > 0L, ncol(spatialCoords(spe)) == 2L)
xy <- spatialCoords(spe)
# Stable identifiers reference the column positions in this exact released object.
cells <- data.table(cell_id=as.character(seq_len(ncol(spe))), image=as.character(obs$sample_id),
                    x=xy[,1L], y=xy[,2L], cell_type=as.character(obs$celltype_level1),
                    source_cell_id=colnames(spe))
source_columns <- unique(c(required, intersect(c("Patient.ID","Group.location","dyad_anno","AreaShape_Area","k10",
    "CD8_DC_dyad"), names(obs)), grep("^Distance_to_", names(obs), value=TRUE)))
for (field in source_columns) set(cells, j=field, value=if(is.factor(obs[[field]])) as.character(obs[[field]]) else obs[[field]])
out <- function(table, name) fwrite(table, file.path(args[2L],name), sep="\t", quote=FALSE, na="NA")
out(cells, "cells.tsv")
graph_names <- colPairNames(spe)
for (key in intersect(c("delaunay_interaction_graph","neighborhood"), graph_names)) {
    graph <- colPair(spe, key)
    edges <- data.table(from=as.character(queryHits(graph)), to=as.character(subjectHits(graph)))
    stopifnot(all(cells$image[queryHits(graph)] == cells$image[subjectHits(graph)]))
    out(edges, paste0(key, ".tsv"))
}
by_roi <- cells[,.(cells=.N, coarse_types=uniqueN(celltype_level1), fine_types=uniqueN(celltype_level2)),
                by=.(image,ID,ROI.ID,Group,Location)]
out(by_roi,"roi-counts.tsv")
meta <- list(assays=assayNames(spe), original_coordinates=colnames(xy), input_cells=ncol(spe),
             feature_count=nrow(spe), rois=uniqueN(cells$image), columns=names(obs), exported_columns=names(cells),
             graph_edges=as.list(setNames(vapply(graph_names, function(name) as.double(length(colPair(spe,name))), numeric(1L)), graph_names)),
             cell_types=as.list(setNames(as.integer(table(cells$celltype_level1)),names(table(cells$celltype_level1)))),
             sample_groups=as.list(setNames(as.integer(table(by_roi$Group)),names(table(by_roi$Group)))))
jsonlite::write_json(meta,file.path(args[2L],"export.json"), auto_unbox=TRUE, pretty=TRUE)
