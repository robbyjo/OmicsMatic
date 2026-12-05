# Compare the packaged command with the independently generated check_runtime.R controls.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) stop("Usage: Rscript qualify_cli.R JAR DIRECT_CONTROLS NEW_WORK_DIRECTORY RECEIPT.json")
jar <- normalizePath(args[1L],mustWork=TRUE)
direct <- normalizePath(args[2L],mustWork=TRUE)
out <- args[3L]
receipt <- args[4L]
if (file.exists(out) || file.exists(receipt)) stop("Choose new output and receipt paths.")
dir.create(out,recursive=TRUE)
out <- normalizePath(out)
inputs <- file.path(out,"inputs")
dir.create(inputs)
suppressPackageStartupMessages(library(spacexr))
stopifnot(as.character(packageVersion("spacexr"))=="2.2.1")
sha <- function(path) digest::digest(file=path,algo="sha256",serialize=FALSE)
hashes <- function(files) as.list(setNames(vapply(files,sha,character(1)),basename(files)))
rscript <- Sys.getenv("RCTD_RSCRIPT",file.path(Sys.getenv("HOME"),".local","opt","omicsmatic","spacexr","2.2.1","bin","Rscript"))
stopifnot(file.exists(rscript))
read_counts <- function(path) {
    x <- read.csv(path)
    rownames(x) <- x[[1L]]
    x[,-1L,drop=FALSE]
}
ref_dir <- system.file("extdata","Reference/Vignette",package="spacexr",mustWork=TRUE)
puck_dir <- system.file("extdata","SpatialRNA/Vignette",package="spacexr",mustWork=TRUE)
source_files <- c(file.path(ref_dir,c("dge.csv","meta_data.csv")),file.path(puck_dir,c("MappedDGEForR.csv","BeadLocationsForR.csv")))
metadata <- read.csv(source_files[2L])
ref <- Reference(read_counts(source_files[1L]),as.factor(setNames(metadata$cluster,metadata$barcode)),setNames(metadata$nUMI,metadata$barcode))
counts <- read_counts(source_files[3L])
coords <- read.csv(source_files[4L])
rownames(coords) <- coords$barcodes
coords$barcodes <- NULL
puck <- SpatialRNA(coords,counts,colSums(counts))
input <- function(name) file.path(inputs,name)
write_tab <- function(x,file) write.table(x,input(file),sep="\t",quote=FALSE,row.names=FALSE)
saveRDS(ref,input("reference.rds"))
saveRDS(puck,input("spatial.rds"))
Matrix::writeMM(ref@counts,input("reference.mtx"))
writeLines(rownames(ref@counts),input("features.txt"))
writeLines(colnames(ref@counts),input("cells.txt"))
writeLines(levels(ref@cell_types),input("cell-type-levels.txt"))
write_tab(data.frame(cell_id=names(ref@cell_types),cell_type=as.character(ref@cell_types)),"cell-types.tsv")
write_tab(data.frame(cell_id=names(ref@nUMI),umi=as.numeric(ref@nUMI)),"reference-umi.tsv")
write_tab(data.frame(spot_id=names(puck@nUMI),umi=as.numeric(puck@nUMI)),"spatial-umi.tsv")
write_tab(data.frame(spot_id=rownames(puck@coords),puck@coords),"coordinates.tsv")
write.table(as.matrix(puck@counts),input("spatial.tsv"),quote=FALSE,sep="\t",col.names=NA)
typed <- function(path) read.delim(path,sep="\t",quote="",comment.char="",check.names=FALSE,
                                    colClasses="character",row.names=1,na.strings=character())
compare_table <- function(expected,actual,numeric_cols) {
    stopifnot(identical(rownames(expected),rownames(actual)),identical(colnames(expected),colnames(actual)))
    differences <- vapply(numeric_cols,function(name) {
        a <- as.numeric(expected[[name]])
        b <- as.numeric(actual[[name]])
        stopifnot(identical(is.na(a),is.na(b)),all(is.finite(a[!is.na(a)])),all(is.finite(b[!is.na(b)])))
        if (all(is.na(a))) 0 else max(abs(a-b),na.rm=TRUE)
    },numeric(1))
    other <- setdiff(colnames(expected),numeric_cols)
    identical_values <- all(vapply(other,function(name) identical(expected[[name]],actual[[name]]),logical(1)))
    max_difference <- max(c(0,differences))
    list(rows=nrow(actual),columns=ncol(actual),axis_order_identical=TRUE,
         exact_serialized_values_equal=identical(expected,actual),categorical_values_equal=identical_values,
         max_numeric_absolute_difference=max_difference,pass=identical_values && max_difference <= 1e-8)
}
compare_mode <- function(mode) {
    base <- file.path(out,mode)
    flags <- if (mode=="full") c("--spatial-rds",input("spatial.rds"),"--reference-rds",input("reference.rds")) else
        c("--spatial-counts",input("spatial.tsv"),"--coordinates",input("coordinates.tsv"),"--spatial-umi",input("spatial-umi.tsv"),
          "--reference-counts",input("reference.mtx"),"--reference-format","mtx","--reference-features",input("features.txt"),
          "--reference-barcodes",input("cells.txt"),"--cell-types",input("cell-types.tsv"),"--cell-type-levels",input("cell-type-levels.txt"),
          "--reference-umi",input("reference-umi.tsv"))
    cmd <- c("-Xmx1g","-jar",jar,"rctd","--mode",mode,"--seed","117","--cores","1","--rscript",rscript,"--out",base,flags)
    log <- file.path(out,paste0(mode,".log"))
    status <- system2("java",vapply(cmd,shQuote,character(1)),stdout=log,stderr=log)
    if (status!=0L) stop("Packaged RCTD failed in ",mode," mode. Inspect ",log)
    control <- file.path(direct,mode)
    settings <- jsonlite::read_json(file.path(control,"comparison.json"))
    files <- names(settings$output_sha256)
    results <- file.path(base,"results")
    fits <- readRDS(file.path(results,"fitted.rds"))
    stopifnot(methods::is(fits,"RCTD"))
    checks <- setNames(lapply(files,function(name) {
        path <- file.path(control,name)
        stopifnot(identical(sha(path),settings$output_sha256[[name]]))
        expected <- typed(path)
        actual <- typed(file.path(results,name))
        numeric_cols <- if (name=="classifications.tsv") c("min_score","singlet_score") else names(expected)
        compare_table(expected,actual,numeric_cols)
    }),files)
    spots <- read.delim(file.path(results,"spot-status.tsv"),colClasses="character")
    weights <- typed(file.path(results,"weights.tsv"))
    fitted_ids <- rownames(fits@results$weights)
    stopifnot(identical(spots$spot_id,colnames(puck@counts)),identical(rownames(weights),fitted_ids),
              identical(spots$spot_id[spots$status=="filtered_by_original"],setdiff(colnames(puck@counts),fitted_ids)))
    if (mode=="doublet") stopifnot(identical(as.character(fits@results$results_df$spot_class),spots$status[match(fitted_ids,spots$spot_id)]))
    native_error <- max(abs(as.matrix(fits@results$weights)-matrix(as.numeric(as.matrix(weights)),nrow=nrow(weights))))
    notice <- readLines(file.path(base,"WARNINGS.md"))
    stopifnot(any(grepl("filtered by original",notice)),mode!="doublet" || any(grepl("classified as reject",notice)))
    list(input_format=if(mode=="full") "SpatialRNA and Reference RDS" else "Spatial TSV, reference Matrix Market, native UMI totals and ordered cell-type levels",
         pass=all(vapply(checks,function(x) x$pass,logical(1))) && native_error<=1e-12,comparisons=checks,
         status_counts=as.list(table(spots$status)),fitted_object_weight_export_max_abs_difference=native_error,
         direct_input_sha256=settings$input_sha256,direct_output_sha256=settings$output_sha256,
         packaged_sha256=hashes(c(list.files(results,full.names=TRUE),file.path(base,c("manifest.yaml","WARNINGS.md")))))
}
modes <- setNames(lapply(c("full","doublet"),compare_mode),c("full","doublet"))
report <- list(study="Original spacexr cerebellum Slide-seq / snRNA-seq vignette",version=as.character(packageVersion("spacexr")),
               R=R.version.string,seed=117L,max_cores=1L,numerical_absolute_tolerance=1e-8,jar_sha256=sha(jar),
               original_files=hashes(source_files),input_files=hashes(list.files(inputs,full.names=TRUE)),modes=modes,
               pass=all(vapply(modes,function(x)x$pass,logical(1))))
jsonlite::write_json(report,receipt,pretty=TRUE,auto_unbox=TRUE,digits=16)
if (!report$pass) stop("An original RCTD comparison exceeded the stated tolerance. Inspect ",receipt)
