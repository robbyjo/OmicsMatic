# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
# Call the unchanged original public method; never patch a namespace or infer author options.
a <- commandArgs(TRUE)
stopifnot(length(a) == 1L)
root <- normalizePath(a[[1]], mustWork=TRUE)
request <- jsonlite::read_json(file.path(root,"effective-request.json"), simplifyVector=TRUE)
stopifnot(identical(request$allow_reference_network, TRUE))
.libPaths(c(file.path(request$runtime,"library"), .libPaths()))
stopifnot(as.character(getRversion()) == "4.6.2",
          as.character(packageVersion("Azimuth")) == "0.5.1",
          as.character(packageVersion("Seurat")) == "6.0.1",
          as.character(packageVersion("SeuratObject")) == "5.4.0",
          normalizePath(find.package("Azimuth")) == file.path(request$runtime,"library/Azimuth"))
suppressPackageStartupMessages(library(Azimuth))
suppressPackageStartupMessages(library(Seurat))
future::plan(future::sequential)
options(warn=1, Seurat.nthreads=1L, future.globals.maxSize=Inf)
stopifnot(Seurat:::getThreads(verbose=FALSE) == 1L)
out <- file.path(root,"original")
stopifnot(!dir.exists(out)); dir.create(out)
writeLines(capture.output(sessionInfo()), file.path(out,"SESSION.txt"))
writeLines("", file.path(out,"ORIGINAL-WARNINGS.txt"))
json <- function(value, name) jsonlite::write_json(value, file.path(out,name),
    pretty=TRUE, auto_unbox=TRUE, na="null", digits=NA)
axis <- function(values, path) {
    stopifnot(is.character(values), length(values)>0L, !anyNA(values),
              all(nzchar(values)), !anyDuplicated(values), !any(grepl("[\t\r\n]",values)))
    writeLines(values, path, useBytes=TRUE)
}
binary <- function(values, path, size) {
    con <- file(path,"wb"); on.exit(close(con))
    writeBin(values, con, size=size, endian="little")
}
matrices <- list()
dense <- function(x, name) {
    stopifnot(is.matrix(x), is.numeric(x))
    path <- file.path(out,name); dir.create(path)
    axis(rownames(x), file.path(path,"rows.txt")); axis(colnames(x), file.path(path,"columns.txt"))
    binary(as.double(x), file.path(path,"values.f64le"), 8L)
    matrices[[name]] <<- list(kind="dense-column-major-f64le", rows=nrow(x), columns=ncol(x),
       NA_count=sum(is.na(x)&!is.nan(x)), NaN_count=sum(is.nan(x)),
       positive_infinity_count=sum(x==Inf,na.rm=TRUE), negative_infinity_count=sum(x== -Inf,na.rm=TRUE))
}
sparse <- function(x, name, named=TRUE) {
    stopifnot(is(x,"dgCMatrix"))
    path <- file.path(out,name); dir.create(path)
    if(named) {
        axis(rownames(x),file.path(path,"rows.txt")); axis(colnames(x),file.path(path,"columns.txt"))
    }
    binary(as.integer(x@p),file.path(path,"p.i32le"),4L)
    binary(as.integer(x@i),file.path(path,"i.i32le"),4L)
    binary(as.double(x@x),file.path(path,"x.f64le"),8L)
    matrices[[name]] <<- list(kind="canonical-csc-i32le-f64le", rows=nrow(x), columns=ncol(x),
                             nonzeros=length(x@x), named=named)
}
network <- function(name) {
    # Separate original-source reads bracket RunAzimuth's own hard-coded read.
    # This does not authenticate the bytes consumed on that intervening wire read.
    url <- "https://seurat.nygenome.org/azimuth/references/homologs.rds"
    target <- file.path(out,paste0("homology-",name,".rds"))
    download.file(url, target, mode="wb", quiet=FALSE, method="libcurl")
    actual <- digest::digest(file=target,algo="sha256")
    expected <- digest::digest(file=file.path(root,"inputs/homologs.rds"),algo="sha256")
    stopifnot(identical(actual,expected))
    json(list(source_url=url,sha256=actual,bytes=file.info(target)$size,
              locked_pre_post_read_only=TRUE,original_wire_bytes_authenticated=FALSE),
         paste0("HOMOLOGY-",toupper(name),".json"))
}
withCallingHandlers({
    reference.path <- file.path(root,"inputs/reference")
    reference <- Azimuth::LoadReference(reference.path)$map
    annotation.levels <- names(reference[[]])
    annotation.levels <- annotation.levels[!grepl("^nCount|^nFeature|^ori",annotation.levels)]
    stopifnot(length(annotation.levels)>0L, all(grepl("^[A-Za-z][A-Za-z0-9._-]*$",annotation.levels)))
    axis(Cells(reference),file.path(out,"reference-cells.txt"))
    axis(rownames(reference),file.path(out,"reference-features.txt"))
    dir.create(file.path(out,"levels"))
    levels.info <- list()
    for (level in annotation.levels) {
        labels <- reference[[level,drop=TRUE]]
        stopifnot(is.character(labels)||is.factor(labels))
        classes <- levels(factor(labels,levels=unique(labels)))
        stopifnot(length(classes)>0L)
        path <- file.path(out,"levels",level); dir.create(path)
        axis(classes,file.path(path,"classes.txt"))
        # Typed codes preserve missing reference annotations without inventing a class.
        binary(as.integer(match(as.character(labels),classes,nomatch=0L)-1L),file.path(path,"reference-labels.i32le"),4L)
        levels.info[[level]] <- list(classes=length(classes), missing_reference_labels=sum(is.na(labels)))
    }
    query <- readRDS(file.path(root,"inputs/query.rds"))
    constructor.renames <- 0L
    if(identical(request$input_profile,"counts-dgC-original-constructor")) {
        stopifnot(is(query,"dgCMatrix"),!is.null(rownames(query)),!is.null(colnames(query)))
        original.rows <- rownames(query); original.columns <- colnames(query)
        axis(original.rows,file.path(out,"supplied-features.txt"))
        supplied <- query
        query <- Seurat::CreateSeuratObject(counts=query,assay="RNA",min.cells=0,min.features=0)
        constructed <- SeuratObject::LayerData(query,assay="RNA",layer="counts")
        # Complete source constructor invariants: no value, entry, row or cell is
        # discarded/merged/reordered. Keep both literal axes; do not rename here.
        stopifnot(identical(dim(constructed),dim(supplied)),identical(Cells(query),original.columns),
                  identical(constructed@p,supplied@p),identical(constructed@i,supplied@i),
                  identical(constructed@x,supplied@x))
        constructor.renames <- sum(rownames(constructed)!=original.rows)
        json(list(input_profile=request$input_profile,function_name="Seurat::CreateSeuratObject",
             SeuratObject=as.character(packageVersion("SeuratObject")),min_cells=0L,min_features=0L,
             complete_numeric_slots_identical=TRUE,source_feature_names_changed=constructor.renames,
             manual_identifier_repair_applied=FALSE),"CONSTRUCTOR.json")
        rm(supplied,constructed)
    } else {
        stopifnot(identical(request$input_profile,"trusted-Seurat-RDS"),is(query,"Seurat"))
        axis(rownames(query[["RNA"]]),file.path(out,"supplied-features.txt"))
        json(list(input_profile=request$input_profile,function_name="none: original trusted Seurat object",
             complete_numeric_slots_identical=TRUE,source_feature_names_changed=0L,
             manual_identifier_repair_applied=FALSE),"CONSTRUCTOR.json")
    }
    stopifnot(is(query,"Seurat"),"RNA" %in% Assays(query))
    stopifnot(identical(SeuratObject::Layers(query[["RNA"]],search="^counts"),"counts"),
              identical(Cells(query[["RNA"]]),Cells(query)))
    cells <- Cells(query); features <- rownames(query[["RNA"]])
    axis(cells,file.path(out,"input-cells.txt")); axis(features,file.path(out,"input-features.txt"))
    counts <- SeuratObject::LayerData(query,assay="RNA",layer="counts")
    stopifnot(is(counts,"dgCMatrix"),identical(colnames(counts),cells),
              all(is.finite(counts@x)),all(counts@x>=0),all(counts@x==floor(counts@x)))
    sparse(counts,"input-counts")
    json(list(status="COMPLETE_CAPTURED_INPUT_BEFORE_ORIGINAL_MAPPING",cells=length(cells),features=length(features),
         reference_cells=ncol(reference),reference_features=nrow(reference),annotation_levels=names(levels.info),
         levels=levels.info,all_query_cells_selected=TRUE,all_reference_cells_selected=TRUE,
         author_filtering_applied=FALSE,manual_identifier_repair_applied=FALSE,
         input_profile=request$input_profile,original_constructor_feature_names_changed=constructor.renames),"INPUT.json")
    rm(counts,reference); gc()
    network("before")
    set.seed(request$random_seed)
    query <- Azimuth::RunAzimuth(query=query, reference=reference.path, query.modality="RNA", assay="RNA")
    stopifnot(identical(Cells(query),cells))
    network("after")
    axis(rownames(query[["RNA"]]),file.path(out,"output-features.txt"))
    sparse(SeuratObject::LayerData(query,assay="RNA",layer="counts"),"output-counts")
    sparse(slot(query,"tools")$TransferData$weights.matrix,"anchor-weights",named=FALSE)
    for(level in annotation.levels) {
        name <- paste0("prediction.score.",level)
        scores <- as.matrix(SeuratObject::LayerData(query,assay=name,layer="data"))
        stopifnot(identical(colnames(scores),cells))
        dense(scores,paste0("scores-",level))
        predicted <- query[[paste0("predicted.",level),drop=TRUE]]
        stopifnot(!anyNA(predicted),!any(grepl("[\t\r\n]",predicted)))
        writeLines(as.character(predicted),file.path(out,"levels",level,"predicted-labels.txt"),useBytes=TRUE)
        binary(as.double(query[[paste0("predicted.",level,".score"),drop=TRUE]]),
               file.path(out,"levels",level,"maximum.f64le"),8L)
    }
    reductions <- Reductions(query)
    for(name in reductions) dense(Embeddings(query[[name]]),paste0("reduction-",name))
    binary(as.double(query[["mapping.score",drop=TRUE]]),file.path(out,"mapping-score.f64le"),8L)
    saveRDS(query,file.path(out,"original-query.rds"),compress=FALSE,version=3)
    json(matrices,"MATRICES.json")
    json(list(status="COMPLETE_ORIGINAL_AZIMUTH051_RNA_MAPPING_EXPORT_ONLY",R=as.character(getRversion()),
         Azimuth=as.character(packageVersion("Azimuth")),Seurat=as.character(packageVersion("Seurat")),
         input_cells=length(cells),output_cells=ncol(query),input_features=length(features),
         output_features=nrow(query[["RNA"]]),annotation_levels=annotation.levels,reductions=reductions,
         random_seed=request$random_seed,original_RNA_defaults=TRUE,do_adt=FALSE,
         original_source_or_namespace_modified=FALSE,native_anchor_or_SCT_fit=FALSE,
         native_anchor_to_reference_binding_available=FALSE,author_recipe_reproduced=FALSE,
         whole_goal_complete=FALSE),"ORIGINAL-COMPLETED.json")
}, warning=function(w)cat(conditionMessage(w),"\n",file=file.path(out,"ORIGINAL-WARNINGS.txt"),append=TRUE))
