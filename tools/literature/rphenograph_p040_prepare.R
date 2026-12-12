# Export the deposited corrected coordinates and initial cluster labels from P040.
# The two reductions are evaluated separately because the annotation call is not in the released code.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Usage: Rscript rphenograph_p040_prepare.R spe_TDLN_Mela.rds NEW_DIR")
suppressPackageStartupMessages(library(data.table))
out <- args[[2L]]
if (!dir.create(out, recursive=FALSE)) stop("Supply a fresh output directory")
spe <- readRDS(args[[1L]])
# Read the serialized S4 fields, including column order, without dispatching SpatialExperiment-specific methods.
field <- function(x, name) attr(x, name, exact=TRUE)
items <- function(x) field(x, "listData")
cd <- items(field(spe, "colData"))
icd <- items(field(spe, "int_colData"))
reductions <- items(icd$reducedDims)
assays <- items(field(field(spe, "assays"), "data"))
ids <- field(field(spe, "colData"), "rownames")
roi <- as.character(cd$ID)
cells <- length(roi)
if (is.null(ids)) ids <- as.character(seq_len(cells))
stopifnot(cells == 870277L, length(unique(roi)) == 352L, length(ids) == cells, !anyNA(ids), !anyDuplicated(ids))
labels <- data.frame(cell=as.character(seq_len(cells)), source_id=as.character(ids), roi=roi,
                     deposit=as.character(cd$pg_clusters_corrected_40), cluster_id=as.character(cd$cluster_id),
                     lineage=as.character(cd$lineage), phenotype=as.character(cd$celltype_level2))
chosen <- c("fastMNN", "fastMNN_patient_ki67")
stopifnot(all(chosen %in% names(reductions)), all(c("P007_9", "P016_8") %in% roi), !anyNA(labels$deposit))
roi_indexes <- split(seq_len(cells), roi)
even <- function(idx, m) {
    n <- length(idx)
    m <- min(n,m)
    idx[1L + floor((seq_len(m)-0.5)*n/m)]
}
balanced <- function(m) sort(unlist(lapply(roi_indexes,even,m=m),use.names=FALSE))
selections <- list(figure_1e_P007_9=which(roi == "P007_9"), figure_1e_P016_8=which(roi == "P016_8"),
                   figure_1e_pooled=which(roi %in% c("P007_9","P016_8")), across_352_roi=balanced(24L))
query <- balanced(4L)
fwrite(labels,file.path(out,"all-labels.tsv"),sep="\t",quote=FALSE,na="NA")
fwrite(labels[query,],file.path(out,"query-labels.tsv"),sep="\t",quote=FALSE,na="NA")
selection_records <- list()
for (nm in names(selections)) {
    idx <- selections[[nm]]
    dest <- file.path(out,nm)
    dir.create(dest)
    fwrite(labels[idx,],file.path(dest,"labels.tsv"),sep="\t",quote=FALSE,na="NA")
    selection_records[[nm]] <- list(cells=length(idx),rois=length(unique(roi[idx])),
                                    deposited_clusters=length(unique(labels$deposit[idx])))
    for (key in chosen) {
        x <- reductions[[key]]
        stopifnot(identical(dim(x),c(cells,30L)),!anyNA(x),all(is.finite(x)))
        fids <- colnames(x)
        if (is.null(fids)) fids <- paste0("component_",seq_len(ncol(x)))
        stopifnot(!anyDuplicated(fids))
        v <- as.data.table(setNames(lapply(seq_len(ncol(x)),function(j) sprintf("%.17g",x[idx,j])),fids))
        v[,cell:=as.character(idx)]
        setcolorder(v,c("cell",fids))
        fwrite(v,file.path(dest,paste0(key,".tsv")),sep="\t",quote=FALSE)
    }
}
for (key in chosen) {
    x <- reductions[[key]]
    saveRDS(x,file.path(out,paste0(key,".rds")),compress=FALSE)
}
names_of <- function(x) as.list(names(x))
public <- list(study="P040",source_object="spe_TDLN_Mela.rds",original_cells=cells,regions=length(roi_indexes),
               assays=lapply(assays,dim),reduced_dimensions=lapply(reductions,dim),
               clustering_columns=as.list(intersect(c("cluster_id","pg_clusters_corrected_40","lineage","celltype_level1","celltype_level2","celltype_level3"),names(cd))),
               deposited_partition="pg_clusters_corrected_40",deposited_cluster_sizes=as.list(table(labels$deposit)),
               graph_names=names_of(items(icd$colPairs)),source_metadata=as.list(names(field(spe,"metadata"))),
               input_feature_axes=lapply(reductions[chosen],function(x) if (is.null(colnames(x))) NULL else as.list(colnames(x))),
               original_cell_ids=if(is.null(field(field(spe,"colData"),"rownames"))) "One-based deposited column position; no colData rownames" else "Original colData rownames",
               selections=selection_records,full_reference_query_cells=length(query),systematic_cells_per_roi=4L,
               source_package_version_reported="0.1.1",selected_runtime_version="0.99.1")
jsonlite::write_json(public,file.path(out,"preparation.json"),auto_unbox=TRUE,pretty=TRUE,null="null",digits=NA)
