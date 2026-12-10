# Original S4 methods on a supplied Bioconductor 3.10 catalog snapshot.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
catalog <- normalizePath(args[1])
ensdb <- normalizePath(args[2])
out <- args[3]
stopifnot(!file.exists(out), dir.create(out))
suppressPackageStartupMessages(library(AnnotationHub))
suppressPackageStartupMessages(library(ensembldb))
stopifnot(as.character(packageVersion("AnnotationHub"))=="2.18.0", as.character(BiocManager::version())=="3.10")
write_tsv <- function(x,path) write.table(x,file=path,sep="\t",row.names=FALSE,quote=TRUE,qmethod="double",na="NA")
make_hub <- function(day) {
    cache <- file.path(out,paste0("cache-",day))
    dir.create(cache)
    # Bypass HTTP refresh; retain original resource selection and full search index.
    keys <- AnnotationHub:::.db_uid0(catalog,day,FALSE)
    h <- new("AnnotationHub",hub="https://annotationhub.bioconductor.org",
             cache=cache,date=day,.db_path=catalog,.db_uid=keys,isLocalHub=FALSE)
    h@.db_index <- AnnotationHub:::.db_create_index(h)
    h
}
store <- function(h,name) {
    z <- AnnotationHub:::.resource_table(h)
    z$tags <- as.character(z$tags)
    write_tsv(data.frame(id=names(h),z,check.names=FALSE),file.path(out,paste0(name,".tsv")))
}
db <- DBI::dbConnect(RSQLite::SQLite(),catalog,flags=RSQLite::SQLITE_RO)
dates <- c(DBI::dbGetQuery(db,"SELECT DISTINCT rdatadateadded d FROM resources")$d,
           DBI::dbGetQuery(db,"SELECT date(timestamp) d FROM timestamp")$d)
DBI::dbDisconnect(db)
date <- max(dates[dates<="2019-10-30"])
stopifnot(date=="2019-10-29")
h <- make_hub(date)
store(h,"all")
store(query(h,c("Ensembl 99 EnsDb","Homo sapiens")),"author")
store(query(h,c("Ensembl (98|99) EnsDb","Homo sapiens")),"two-releases")
store(query(h,c("ensembl 99 ensdb","hoMO saPIens"),ignore.case=FALSE),"case-empty")
store(query(h,c("Ensembl 99 EnsDb","^Human triad$"),pattern.op=get("|",envir=baseenv())),"either")
store(query(h,"^AH78783$"),"id-only")
store(subset(h,species=="Homo sapiens" & genome=="GRCh38" & rdataclass=="EnsDb"),"attribute-filter")
store(subset(h,!is.na(genome) & genome=="NA"),"literal-na")
past <- make_hub("2019-10-28")
store(query(past,c("Ensembl 99 EnsDb","Homo sapiens")),"before-added")
tx <- as.data.frame(transcripts(EnsDb(ensdb),return.type="DataFrame"))
stopifnot(identical(names(tx)[c(9,7)],c("tx_id_version","gene_id")))
write_tsv(tx[,c(9,7)],file.path(out,"author-tx2gene.tsv"))
write_tsv(tx[,c("tx_id","gene_id")],file.path(out,"bare-tx2gene.tsv"))
writeLines(c(R.version.string,as.character(packageVersion("AnnotationHub")),as.character(packageVersion("ensembldb")),date),file.path(out,"versions.txt"))
