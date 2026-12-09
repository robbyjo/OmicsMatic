# Direct public-data comparison with MatchIt. Run from a disposable validation directory.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) stop("Usage: Rscript direct_original.R PREPARE|COMPARE DIRECTORY SOURCE_TAB RELEASE")
op <- args[1L]
root <- normalizePath(args[2L],mustWork=TRUE)
if (!requireNamespace("MatchIt",quietly=TRUE) || as.character(packageVersion("MatchIt"))!=args[4L])
    stop("Use the requested MatchIt release")
data <- read.table(args[3L],header=TRUE,stringsAsFactors=TRUE)
data("lalonde",package="MatchIt",envir=environment())
stopifnot(nrow(data)==614L,identical(rownames(data),rownames(lalonde)),
          isTRUE(all.equal(data,lalonde,check.attributes=FALSE)),sum(data$treat)==185L)
profiles <- list(
    largest=list(ratio=1L,m.order="largest"),
    smallest=list(ratio=2L,m.order="smallest",discard="control",caliper=c(age=.25,educ=.5)),
    data=list(ratio=2L,m.order="data",discard="both",caliper=c(age=3,educ=1),std.caliper=FALSE))
if (op=="PREPARE") {
    selected <- data.frame(id=rownames(data),data[c("treat","age","educ","re74","re75")])
    write.table(selected,file.path(root,"lalonde.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
}
report <- list()
for (profile in names(profiles)) {
    dir <- file.path(root,profile)
    if (op=="PREPARE") {
        dir.create(dir)
        fit <- do.call(MatchIt::matchit,c(list(formula=treat~age+educ+re74+re75,data=data,method="nearest",
                                                distance="glm",estimand="ATT",replace=FALSE),profiles[[profile]]))
        saveRDS(fit,file.path(dir,"direct.rds"))
    } else if (op=="COMPARE") {
        fit <- readRDS(file.path(dir,"direct.rds"))
        read_product <- function(prefix,file) read.delim(file.path(dir,prefix,file),check.names=FALSE,
                                                         colClasses="character",quote="",comment.char="")
        unit <- read_product("packaged","units.tsv")
        pairs <- read_product("packaged","pairs.tsv")
        actual <- matrix(NA_character_,nrow(fit$match.matrix),ncol(fit$match.matrix),dimnames=dimnames(fit$match.matrix))
        indices <- cbind(match(pairs$treated_id,rownames(actual)),as.integer(pairs$round))
        stopifnot(nrow(unit)==614L,!anyNA(indices),!anyDuplicated(as.data.frame(indices)))
        actual[indices] <- pairs$control_id
        stopifnot(identical(actual,fit$match.matrix),identical(unit$id,rownames(data)),
                  identical(as.integer(unit$treatment),as.integer(fit$treat)),
                  identical(as.numeric(unit$distance),as.double(fit$distance)),
                  identical(as.logical(unit$discarded),as.logical(fit$discarded)),
                  identical(unit$subclass,as.character(fit$subclass)),
                  identical(as.numeric(unit$weights),as.double(fit$weights)),
                  identical(pairs$subclass,as.character(fit$subclass[match(pairs$treated_id,rownames(data))])))
        report[[profile]] <- data.frame(profile=profile,units=nrow(unit),focal=sum(fit$treat),pairs=nrow(pairs),
                                        matched_focal=sum(rowSums(!is.na(actual))!=0),
                                        discarded=sum(fit$discarded),zero_weights=sum(fit$weights==0),
                                        equal_propensities=length(fit$distance),equal_weights=length(fit$weights),
                                        equal_matrix_cells=length(actual))
    } else stop("Unknown operation")
}
if (op=="COMPARE") write.table(do.call(rbind,report),file.path(root,"checks.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
