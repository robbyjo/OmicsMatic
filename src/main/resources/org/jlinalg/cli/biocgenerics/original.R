# Dispatch using the user's selected R installation and library.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==9L)
op <- args[1]; kind <- args[2]; input <- args[3]; out <- args[9]
if (nzchar(args[7])) .libPaths(c(args[7],.libPaths()))
skip <- function(reason) { message("SKIP3. ",reason); quit(status=3L) }
need <- function(pkg) {
    if (!requireNamespace(pkg,quietly=TRUE)) skip(paste("Install the required R package",pkg,"in the selected library."))
}
need("BiocGenerics")
edition <- as.character(utils::packageVersion("BiocGenerics"))
if (args[8]!="any" && edition!=args[8]) skip(paste("Requested BiocGenerics",args[8],"and found",edition))
write_tsv <- function(x,name) utils::write.table(x,file.path(out,name),sep="\t",row.names=FALSE,quote=TRUE,na="")
settings <- c(R=as.character(getRversion()),BiocGenerics=edition)
input_vector <- function() {
    if (kind=="rds") {
        object <- readRDS(input)
        if (isS4(object)) need(attr(class(object),"package"))
        return(object)
    }
    tab <- utils::read.delim(input,check.names=FALSE,stringsAsFactors=FALSE,colClasses="character",
                             na.strings=character(),quote="\"",comment.char="",blank.lines.skip=FALSE)
    if (anyDuplicated(names(tab)) || !("value" %in% names(tab))) stop("Supply a TSV with a value column and an optional is_na column.")
    x <- tab$value
    if ("is_na" %in% names(tab)) {
        if (!all(tab$is_na %in% c("true","false"))) stop("is_na must contain true or false")
        x[tab$is_na=="true"] <- NA_character_
    }
    object <- switch(args[4],character=x,integer={
        use <- !is.na(x)
        if (any(!grepl("^[+-]?[0-9]+$",x[use]))) stop("Invalid integer input")
        v <- suppressWarnings(as.integer(x))
        if (any(is.na(v[use]))) stop("Integer outside R's representable range")
        v
    },double={
        v <- suppressWarnings(as.numeric(x))
        if (any(is.na(v) & !is.na(x) & !is.nan(v))) stop("Invalid numeric input")
        v
    },stop("Unknown input type"))
    if ("name" %in% names(tab)) names(object) <- tab$name
    object
}
run <- function() {
    if (op=="organism-original") {
        need("ensembldb")
        object <- ensembldb::EnsDb(input)
        value <- BiocGenerics::organism(object)
        stopifnot(length(value)>0L, !anyNA(value))
        write_tsv(data.frame(organism=as.character(value)),"organism.tsv")
        return(c(settings,generic="organism",object_class=class(object)[1],ensembldb=as.character(utils::packageVersion("ensembldb"))))
    }
    object <- input_vector()
    if (!(is.atomic(object) || is.factor(object) || inherits(object,"Rle")) || !is.null(dim(object)))
        stop("Supply a one-dimensional atomic vector, a factor or an S4Vectors Rle")
    placement <- switch(args[6],first=FALSE,last=TRUE,drop=NA,stop("Invalid NA placement"))
    result <- BiocGenerics::sort(object,decreasing=args[5]=="true",na.last=placement)
    saveRDS(result,file.path(out,"sorted.rds"))
    values <- as.character(result)
    labels <- names(result)
    if (is.null(labels)) labels <- rep("",length(values))
    write_tsv(data.frame(position=seq_along(values),name=labels,value=values,is_na=as.logical(is.na(result))),"sorted.tsv")
    c(settings,generic="sort",object_class=class(object)[1],result_class=class(result)[1],
      input_length=as.character(length(object)),output_length=as.character(length(result)),
      collation=Sys.getlocale("LC_COLLATE"),decreasing=args[5],na_placement=args[6])
}
tryCatch({
    settings <- run()
    write_tsv(data.frame(setting=names(settings),value=unname(settings)),"dispatch.tsv")
},error=function(e) {message("FAIL2. ",conditionMessage(e));quit(status=2L)})
