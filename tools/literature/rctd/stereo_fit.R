# Original first-stage spacexr interfaces for a deterministic subset of three P117 adrenal sections.
argv <- commandArgs(TRUE)
if (length(argv)!=4L) stop("Usage: Rscript stereo_fit.R prepare|direct WORK_DIR REFERENCE_CSC_DIR DONOR_OR_all")
op <- argv[1]
work <- normalizePath(argv[2])
ref_dir <- normalizePath(argv[3])
donor <- argv[4]
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(spacexr))
stopifnot(as.character(packageVersion("spacexr"))=="2.2.1")
levels4 <- c("AdrenoMesen","Medulla","Endothelium","Immune")
objects <- file.path(work,"objects")
spatial_dir <- file.path(work,"inputs")
donors <- c("female20","male13","male40")
sha <- function(path) digest::digest(file=path,algo="sha256",serialize=FALSE)

if(op=="prepare"){
    if (!dir.create(objects)) stop("Choose a new objects directory")
    ints <- function(name) {
        path <- file.path(ref_dir,paste0(name,".i32"))
        n <- file.size(path)
        stopifnot(n%%4==0)
        readBin(path,integer(),n=n/4L,size=4L,endian="little")
    }
    genes <- readLines(file.path(ref_dir,"genes.txt"))
    meta <- read.delim(file.path(ref_dir,"metadata.tsv"),stringsAsFactors=FALSE,check.names=FALSE)
    stopifnot(nrow(meta)==60146L,!anyDuplicated(meta$id),!anyDuplicated(genes))
    ref_counts <- sparseMatrix(i=ints("indices"),p=ints("pointers"),x=ints("counts"),dims=c(length(genes),nrow(meta)),
                               index1=FALSE,dimnames=list(genes,meta$id))
    lookup <- c("Adrenocortical cells"="AdrenoMesen","Pericytes"="AdrenoMesen","VSMCs"="AdrenoMesen",
                "Chromaffin cells"="Medulla","SCPs"="Medulla","Endothelium"="Endothelium","B cells"="Immune",
                "T/NK cells"="Immune","Macrophages"="Immune","Neutrophils"="Immune")
    stopifnot(setequal(names(lookup),unique(meta$cell_type)),!anyNA(lookup[meta$cell_type]))
    sets <- setNames(factor(unname(lookup[meta$cell_type]),levels=levels4),meta$id)
    set.seed(117L)
    reference <- Reference(ref_counts,sets,n_max_cells=100000)
    stopifnot(identical(levels(reference@cell_types),levels4))
    saveRDS(reference,file.path(objects,"Reference.rds"),compress=FALSE)
    reg <- list(original_notebook_parent_counts=list(AdrenoMesen=38254,Medulla=917,Endothelium=8021,Immune=8213),
                matched_raw_reference_parent_counts=as.list(table(sets)),constructed_parent_counts=as.list(table(reference@cell_types)),
                raw_reference_cells=nrow(meta),constructed_cells=ncol(reference@counts),reference_gene_count=nrow(reference@counts),
                n_max_cells=100000,original_notebook_cells=55405,
                reference_delta="All 60,146 reconstructed cell totals exceed the processed atlas by 3 to 14,305 UMIs. The original hierarchy workbook also records a smaller reference population. Original processed reference cell identifiers were unavailable.",
                count_inputs_sha256=as.list(setNames(vapply(list.files(ref_dir,full.names=TRUE),sha,character(1)),list.files(ref_dir))))
    rm(reference,ref_counts);invisible(gc())
    spatial_genes <- readLines(file.path(spatial_dir,"genes.txt"))
    for (key in donors){
        path <- file.path(spatial_dir,key)
        labels <- read.delim(file.path(path,"spots.tsv"),stringsAsFactors=FALSE,check.names=FALSE)
        x <- as(readMM(file.path(path,"counts.mtx")),"CsparseMatrix")
        stopifnot(ncol(x)==250L,nrow(x)==length(spatial_genes),!anyDuplicated(labels$spot_id),all(labels$umi>100))
        dimnames(x) <- list(spatial_genes,labels$spot_id)
        xy <- data.frame(x=labels$x,y=labels$y,row.names=labels$spot_id)
        puck <- SpatialRNA(xy,x)
        stopifnot(identical(as.numeric(puck@nUMI),as.numeric(labels$umi)),identical(rownames(puck@coords),labels$spot_id))
        saveRDS(puck,file.path(objects,paste0(key,".rds")))
    }
    reg$spatial_reference_gene_overlap <- length(intersect(genes,spatial_genes))
    reg$object_sha256 <- as.list(setNames(vapply(list.files(objects,full.names=TRUE),sha,character(1)),list.files(objects)))
    jsonlite::write_json(reg,file.path(work,"reference-summary.json"),auto_unbox=TRUE,pretty=TRUE,digits=16)
} else if(op=="direct"){
    stopifnot(donor %in% donors)
    target <- file.path(work,paste0(donor,"-direct"))
    if (!dir.create(target)) stop("Choose a new direct fit directory")
    ref <- readRDS(file.path(objects,"Reference.rds"))
    puck <- readRDS(file.path(objects,paste0(donor,".rds")))
    set.seed(117L)
    job <- create.RCTD(puck,ref,max_cores=1L)
    job <- run.RCTD(job,doublet_mode="doublet")
    saveRDS(job,file.path(target,"fitted.rds"))
    write_product <- function(x,name) {
        table <- data.frame(spot_id=rownames(x),as.data.frame(x,check.names=FALSE),check.names=FALSE)
        write.table(table,file.path(target,name),quote=FALSE,row.names=FALSE,sep="\t",na="NA")
    }
    write_product(as.matrix(job@results$weights),"weights.tsv")
    write_product(as.matrix(job@results$weights_doublet),"two-type-weights.tsv")
    write_product(job@results$results_df,"classifications.tsv")
    jsonlite::write_json(list(phase="original direct",donor=donor,version=as.character(packageVersion("spacexr")),
                              R=R.version.string,seed=117L,cores=1L,mode="doublet",config=job@config,
                              fitted=nrow(job@results$results_df),types=as.list(table(job@results$results_df$spot_class))),
                         file.path(target,"run.json"),pretty=TRUE,auto_unbox=TRUE)
} else stop("Unknown fit phase")
