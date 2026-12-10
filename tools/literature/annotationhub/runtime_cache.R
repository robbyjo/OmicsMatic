# Regenerate a release-specific localHub index and cache from the two immutable P227 reference files.
a <- commandArgs(TRUE)
if (length(a) != 3L) stop("usage: Rscript runtime_cache.R annotationhub.sqlite3 EnsDb.Hsapiens.v99.sqlite NEW_CACHE")
suppressPackageStartupMessages(library(AnnotationHub))
suppressPackageStartupMessages(library(BiocFileCache))
release <- as.character(packageVersion("AnnotationHub"))
snaps <- c("2.18.0"="2019-10-29","4.2.0"="2026-04-23")
if (!release %in% names(snaps)) stop("Select AnnotationHub 2.18.0 or 4.2.0 with its compatible full dependency stack")
sha <- function(path) digest::digest(file=path, algo="sha256", serialize=FALSE)
expected <- c("46925de07c2b08602ad85183693b38e6837ed1153235c151ceca59d7a1be3f79",
              "8d727e6996e37637d0b534e15f89ad77638aba665efe0202406e03682ca7e996")
if (!identical(unname(vapply(a[1:2],sha,character(1))),expected))
    stop("Catalog or EnsDb SHA-256 differs from ORIGINAL-REFERENCES.json. Restore those immutable generations.")
if (file.exists(a[3]) || !dir.create(a[3],recursive=FALSE)) stop("Choose a new cache within an existing writable directory")
cache_dir <- normalizePath(a[3])
build <- function() {
    bfc <- BiocFileCache(cache_dir,ask=FALSE)
    db <- unname(bfcnew(bfc,"annotationhub.sqlite3",ext="_annotationhub.sqlite3"))
    payload <- unname(bfcnew(bfc,"AH78783 : 85529",ext="_85529"))
    if (!file.copy(a[1],db) || !file.copy(a[2],payload)) stop("Could not copy the two verified inputs")
    if (!identical(c(sha(db),sha(payload)),expected)) stop("Restored resource copies differ")
    ns <- asNamespace("AnnotationHub")
    snapshot <- unname(snaps[[release]])
    # The unmodified constructor uses these two release-private routines to select and index the full snapshot.
    uids <- get(".db_uid0",ns)(db,snapshot,FALSE)
    view <- methods::new("AnnotationHub",cache=cache_dir,hub="https://annotationhub.bioconductor.org",
                         date=snapshot,.db_path=db,.db_uid=uids,isLocalHub=FALSE)
    index <- get(".db_create_index",ns)(view)
    stopifnot(file.exists(index))
    local <- AnnotationHub(cache=cache_dir,localHub=TRUE,proxy="")
    selected <- query(local,c("Ensembl 99 EnsDb","Homo sapiens"))
    stopifnot(identical(names(selected),"AH78783"))
    obj <- selected[[1L]]
    stopifnot(methods::is(obj,"EnsDb"),identical(BiocGenerics::organism(obj),"Homo sapiens"))
    cat("PASS AnnotationHub",release,"snapshot indexed",snapshot,"full records",length(view),
        "local records",length(local),"EnsDb",sha(unname(AnnotationHub::cache(selected))),"\n")
}
tryCatch(build(),error=function(e) {
    message("FAIL2. ",conditionMessage(e),". Check the selected release, its cache dependencies and free space.")
    unlink(cache_dir,recursive=TRUE);quit(save="no",status=2L)
})
