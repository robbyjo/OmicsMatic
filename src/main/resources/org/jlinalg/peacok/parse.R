a <- commandArgs(TRUE)
skip <- function(m) { message(m); quit(status=3L) }
if(nzchar(a[3])) .libPaths(c(a[3],.libPaths()))
if(!requireNamespace("jsonlite",quietly=TRUE)) skip("Install jsonlite and select its R library.")
if(!requireNamespace("PEACOK",quietly=TRUE) || as.character(packageVersion("PEACOK"))!="1.0.7")
  skip("Install PEACOK_1.0.7.tar.gz from the published source and select the library with --r-library.")
o <- jsonlite::fromJSON(a[1])
out <- a[2]
read_tsv <- function(path) {
  con <- if (grepl("[.]gz$",path,ignore.case=TRUE)) gzfile(path,"rt",encoding="UTF-8") else file(path,"rt",encoding="UTF-8")
  on.exit(close(con))
  withCallingHandlers(read.delim(con,check.names=FALSE,colClasses="character",quote="",fill=FALSE,comment.char="",
                                na.strings=character(),row.names=NULL),
                      warning=function(w) stop("Check tabular field counts and UTF-8 encoding."))
}
d <- read_tsv(o$input)
if(ncol(d)<2 || nrow(d)<1 || !(names(d)[1] %in% c("userID","sample_id")) ||
   any(!nzchar(names(d))) || anyDuplicated(names(d))) stop("Supply one unique ID column followed by repeated field observations.")
ids <- d[[1]]
if(anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) stop("Provide a nonblank, distinct ID per participant.")
values <- d[-1]
for(k in seq_along(values)) {
  v <- values[[k]]
  v[v %in% c("","NA")] <- NA_character_
  if(o$codes=="numeric") {
    num <- suppressWarnings(as.numeric(v))
    if(any(!is.na(v) & !is.finite(num))) stop("A numeric code is invalid. Supply finite values or select character codes.")
    v <- num
  }
  values[[k]] <- v
}
names(values) <- paste0("slot",seq_along(values))
thisdata <- data.frame(userID=seq_along(ids),unused=0L,values)
# The save=TRUE branch uses the first two columns as a common frame and never fits a model.
work <- getwd()
dir.create(file.path(work,"data-codes"))
dict_file <- file.path(work,"data-codes","datacode-1.tsv")
tree <- !is.null(o$dictionary)
unmapped <- 0L
if(tree) {
  dictionary <- read_tsv(o$dictionary)
  cols <- c("coding","meaning","node_id","parent_id")
  if(!all(cols %in% names(dictionary))) stop("Tree dictionary requires coding, meaning, node_id, parent_id.")
  if(!nrow(dictionary) || any(!nzchar(dictionary$coding)) || any(!nzchar(dictionary$meaning)) ||
     any(!grepl("^[1-9][0-9]*$",dictionary$node_id)) || any(!grepl("^(0|[1-9][0-9]*)$",dictionary$parent_id)) ||
     anyDuplicated(dictionary$node_id)) stop("Tree nodes require a code, meaning and a distinct positive integer node ID.")
  nodes <- dictionary$node_id; parents <- dictionary$parent_id
  path <- match(parents,nodes); path[parents=="0"] <- 0L
  if(anyNA(path)) stop("A parent is missing from the supplied hierarchy.")
  # Pointer doubling reaches virtual root 0 from every acyclic component in logarithmic rounds.
  ancestor <- path
  for(i in seq_len(ceiling(log2(length(nodes)+1))+1L)) {
    live <- ancestor!=0L
    if(!any(live)) break
    ancestor[live] <- ancestor[ancestor[live]]
  }
  if(any(ancestor!=0L)) stop("The supplied dictionary contains a cycle.")
  observed <- unlist(values,use.names=FALSE)
  unmapped <- sum(!is.na(observed) & !(observed %in% dictionary$coding))
  write.table(dictionary,dict_file,sep="\t",quote=FALSE,row.names=FALSE)
} else {
  writeLines("coding\tmeaning\n0\tunused",dict_file)
}
field <- o$field
opt <- list(forceflat=!tree, save=TRUE,catmultcutoff=o$min_group,bintruecutoff=o$min_group,
            binnacutoff=o$min_total,datacodingfile=file.path(work,"coding.tsv"),resDir=paste0(work,"/"),varTypeArg="multiple")
vl <- list(phenoInfo=data.frame(FieldID=field,DATA_CODING=1,TRAIT_OF_INTEREST=NA_character_,
                                CAT_MULT_INDICATOR_FIELDS=o$indicator),
           dataCodeInfo=data.frame(dataCode=1,reassignments=NA_character_))
if(tree) vl$dataCodeInfo$tree <- TRUE
PEACOK:::.initCounters()
PEACOK:::.initEnv(opt,thisdata)
tryCatch(PEACOK::test.categorical.multiple(opt,vl,field,"Categorical multiple",thisdata,3L),finally=sink())
result <- PEACOK:::pkg.env$derivedBinary
idx <- match(seq_along(ids),result$userID)
if(anyNA(idx) || nrow(result)!=length(ids)) stop("The original result lost participant IDs.")
result <- result[idx,,drop=FALSE]
result$userID <- ids
traits <- names(result)[-1]
if(anyDuplicated(traits)) stop("The original produced duplicate phenotype labels. Check dictionary meanings and code collisions.")
escape <- function(v) {
  v <- as.character(v); v[is.na(v)] <- "NA"
  if(any(grepl("[\r\n\t]",v))) stop("A derived label or ID contains an unsupported control character.")
  q <- grepl('"',v,fixed=TRUE)
  v[q] <- paste0('"',gsub('"','""',v[q],fixed=TRUE),'"')
  v
}
write_tsv <- function(x,path) {
  lines <- if(nrow(x)) do.call(paste,c(lapply(x,escape),sep="\t")) else character()
  writeLines(c(paste(escape(names(x)),collapse="\t"),lines),path,useBytes=TRUE)
}
counts <- data.frame(phenotype=traits,cases=integer(length(traits)),controls=integer(length(traits)),
                     missing=integer(length(traits)))
for(j in seq_along(traits)) {
  v <- as.character(result[[j+1]])
  if(any(!is.na(v) & !(v %in% c("0","1")))) stop("The source returned a nonbinary derived phenotype.")
  counts$cases[j] <- sum(v=="1",na.rm=TRUE)
  counts$controls[j] <- sum(v=="0",na.rm=TRUE)
  counts$missing[j] <- sum(is.na(v))
}
write_tsv(result,file.path(out,"phenotypes.tsv"))
write_tsv(counts,file.path(out,"counts.tsv"))
meta <- c(PEACOK=as.character(packageVersion("PEACOK")),R=R.version.string,
          mode=if(tree) "tree" else "flat",input_rows=length(ids),phenotypes=length(traits),
          min_group=o$min_group,min_total=o$min_total,unmapped_observations=unmapped)
writeLines(paste(names(meta),meta,sep="\t"),file.path(out,"runtime.tsv"))
notes <- c(if(!length(traits)) "No binary phenotype passed the original category and minimum sample thresholds.",
           if(unmapped) paste(unmapped,"observations did not match any supplied dictionary code and generated no positive node."))
if(length(notes)) writeLines(notes,file.path(out,"original-warnings.txt"))
