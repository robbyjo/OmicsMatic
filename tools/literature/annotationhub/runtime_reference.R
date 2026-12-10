# Independently run the original P227 query, resource retrieval and EnsDb projection in an initialized hub.
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("usage: Rscript runtime_reference.R cache version new-output-dir")
suppressPackageStartupMessages(library(AnnotationHub))
suppressPackageStartupMessages(library(ensembldb))
stopifnot(as.character(packageVersion("AnnotationHub")) == args[2])
dir.create(args[3], recursive = FALSE, showWarnings = FALSE)
write_tsv <- function(x, name) write.table(x, file.path(args[3],name), sep="\t", row.names=FALSE, quote=FALSE, na="")
values <- list()
save_ids <- function(h, name) {
    writeLines(names(h), file.path(args[3],paste0(name,".ids")))
    values[[name]] <<- as.character(length(h))
}
h <- AnnotationHub(cache = args[1], localHub = FALSE)
values$online_snapshot <- as.character(snapshotDate(h)); values$online_total <- as.character(length(h))
tested <- query(h, c("Ensembl 99 EnsDb", "Homo sapiens"))
save_ids(tested, "paper-query"); stopifnot(identical(names(tested),"AH78783"))
broad <- query(h, c("EnsDb", "Homo sapiens"))
save_ids(broad[broad$genome == "GRCh38" & broad$rdataclass == "EnsDb" & broad$species == "Homo sapiens"], "all-human-build")
save_ids(query(h, c("^no-match-ever-in-official-hub-index$")), "no-match")
older <- h
snapshotDate(older) <- "2019-05-02"
save_ids(query(older, c("Ensembl 99 EnsDb", "Homo sapiens")), "prior-snapshot")
o <- tested[[1]]
values$original_dispatch_class <- class(o)[1]
values$original_organism <- BiocGenerics::organism(o)
g <- methods::getGeneric("organism", where = asNamespace("BiocGenerics"))
values$organism_generic_package <- g@package
values$organism_method_package <- environmentName(environment(methods::selectMethod("organism", class(o)[1], fdef=g)))
tx <- ensembldb::transcripts(o, return.type = "DataFrame")
values$transcripts <- as.character(nrow(tx)); values$unique_genes <- as.character(length(unique(tx[,7])))
values$author_projection <- paste(names(tx)[c(9,7)],collapse=",")
path <- unname(AnnotationHub::cache(tested))
values$resource_md5 <- unname(tools::md5sum(path))
values$resource_bytes <- as.character(file.info(path)$size)
stale <- AnnotationHub(cache=args[1],localHub=TRUE)
save_ids(query(stale,c("Ensembl 99 EnsDb","Homo sapiens")), "after-earlier-snapshot")
fresh <- AnnotationHub(cache=args[1],localHub=FALSE)
save_ids(query(fresh,c("Ensembl 99 EnsDb","Homo sapiens")), "refresh-default")
local <- AnnotationHub(cache=args[1],localHub=TRUE)
values$offline_snapshot <- as.character(snapshotDate(local)); values$offline_total <- as.character(length(local))
save_ids(query(local, c("Ensembl 99 EnsDb", "Homo sapiens")), "offline-query")
values$R <- R.version.string
for (pkg in c("AnnotationHub","BiocFileCache","BiocGenerics","ensembldb","dplyr","dbplyr"))
    values[[pkg]] <- as.character(packageVersion(pkg))
write_tsv(data.frame(key=names(values), value=unlist(values, use.names=FALSE)), "expected.tsv")
