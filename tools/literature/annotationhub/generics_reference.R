# Original-reference vectors and expectations for the public BiocGenerics methods.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% 3:4)
out <- args[3]
stopifnot(!file.exists(out), dir.create(out))
suppressPackageStartupMessages(library(BiocGenerics))
suppressPackageStartupMessages(library(S4Vectors))
suppressPackageStartupMessages(library(ensembldb))
db <- DBI::dbConnect(RSQLite::SQLite(),args[1],flags=RSQLite::SQLITE_RO)
ids <- DBI::dbGetQuery(db,"SELECT ah_id FROM resources WHERE ah_id LIKE 'AH%' ORDER BY id DESC")$ah_id
DBI::dbDisconnect(db)
ids <- ids[grepl("^AH[0-9]+$",ids)]
stopifnot(length(ids)>48000)
numbers <- as.integer(sub("^AH","",ids))
cases <- list(
    hub_ids=list(x=numbers,decreasing=FALSE,placement="drop"),
    character_ids=list(x=setNames(c("AH9","AH90",NA,"AH10","AH9","NA"),letters[1:6]),decreasing=TRUE,placement="first"),
    integer_ids=list(x=c(10L,NA_integer_,2L,10L,-2L,NA_integer_),decreasing=FALSE,placement="last"),
    numeric=list(x=c(Inf,NA_real_,-Inf,NaN,3.5,-0,3.5),decreasing=FALSE,placement="drop"),
    factor=list(x=ordered(c("high","low",NA,"middle","low"),levels=c("middle","low","high")),decreasing=FALSE,placement="last"),
    runs=list(x=S4Vectors::Rle(c(4L,4L,1L,NA_integer_,3L,3L)),decreasing=TRUE,placement="last"),
    empty=list(x=integer(0),decreasing=FALSE,placement="drop"))
if (length(args)==4L) {
    traced <- readRDS(file.path(args[4],"input.rds"))
    observed <- readRDS(file.path(args[4],"sorted.rds"))
    stopifnot(is.integer(traced), identical(BiocGenerics::sort(traced),observed))
    cases$historical_uid <- list(x=traced,decreasing=FALSE,placement="drop")
}
settings <- list()
for (name in names(cases)) {
    trial <- cases[[name]]
    placement <- switch(trial$placement,drop=NA,first=FALSE,last=TRUE)
    y <- BiocGenerics::sort(trial$x,decreasing=trial$decreasing,na.last=placement)
    input_path <- file.path(out,paste0(name,".input.rds"))
    expected_path <- file.path(out,paste0(name,".expected.rds"))
    if (name=="historical_uid") {
        stopifnot(file.copy(file.path(args[4],"input.rds"),input_path),
                  file.copy(file.path(args[4],"sorted.rds"),expected_path))
    } else {
        saveRDS(trial$x,input_path)
        saveRDS(y,expected_path)
    }
    settings[[name]] <- data.frame(case=name,decreasing=ifelse(trial$decreasing,"true","false"),
                                    placement=trial$placement,length=length(y),input_class=class(trial$x)[1],output_class=class(y)[1])
    if (name %in% c("character_ids","integer_ids","numeric")) {
        x <- trial$x
        labels <- names(x)
        tab <- data.frame(value=ifelse(is.nan(x),"NaN",as.character(x)),
                          is_na=ifelse(is.na(x) & !is.nan(x),"true","false"),stringsAsFactors=FALSE)
        if (!is.null(labels)) tab$name <- labels
        write.table(tab,file.path(out,paste0(name,".tsv")),sep="\t",row.names=FALSE,quote=TRUE,na="")
    }
}
write.table(do.call(rbind,settings),file.path(out,"cases.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
e <- ensembldb::EnsDb(args[2])
organism <- BiocGenerics::organism(e)
stopifnot(identical(as.character(organism),"Homo sapiens"))
writeLines(as.character(organism),file.path(out,"organism.txt"))
writeLines(c(as.character(getRversion()),as.character(packageVersion("BiocGenerics")),as.character(packageVersion("S4Vectors"))),
           file.path(out,"versions.txt"))
