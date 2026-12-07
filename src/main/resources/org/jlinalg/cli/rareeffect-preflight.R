# Validate the installed functions against the paper version, keeping each original entrypoint untouched.
a <- commandArgs(TRUE)
skip <- function(x) { message("SKIP3. ",x);quit(status=3L) }
if (!requireNamespace("SAIGE",quietly=TRUE) || as.character(packageVersion("SAIGE"))!="1.5.2")
    skip("Install the study's original SAIGE v1.5.2 package and select its library or interpreter.")
for (pkg in c("Matrix","data.table","optparse","sparsesvd"))
    if (!requireNamespace(pkg,quietly=TRUE)) skip(paste("Missing R dependency",pkg))
ref <- new.env(parent=baseenv())
sys.source(a[1],envir=ref,keep.source=FALSE)
ns <- asNamespace("SAIGE")
for(n in ls(ref)) {
    if(!is.function(ref[[n]])) next
    f <- get0(n,ns,inherits=FALSE)
    if(!is.function(f) || !identical(deparse(formals(f)),deparse(formals(ref[[n]]))) ||
       !identical(deparse(body(f)),deparse(body(ref[[n]])))) skip(paste("Installed function differs from the paper's release:",n))
}
cat("SAIGE",as.character(packageVersion("SAIGE")),";",R.version.string,"\n")
fam <- data.table::fread(a[3],header=FALSE,select=2,colClasses="character")[[1]]
if (!length(fam)||anyNA(fam)||anyDuplicated(fam))stop("FAM IIDs must be present and unique")
lines <- readLines(a[5],warn=FALSE)
rows <- lines[startsWith(lines,paste0(a[6]," ")) | startsWith(lines,paste0(a[6],"\t"))]
if(!length(rows))skip(paste("Gene is absent from the group file:",a[6]))
rows <- strsplit(rows,"[ \t]+")
kind <- vapply(rows,function(x) if(length(x)>1)x[2] else "",character(1))
if(sum(kind=="var")!=1L || sum(kind=="anno")!=1L || !(kind[which(kind!="var")[1]]=="anno"))
    stop("Supply one var row and a matching anno row as the first non-var row for the selected gene")
ids <- rows[[which(kind=="var")]][-(1:2)]; labels <- rows[[which(kind=="anno")]][-(1:2)]
if(!length(ids) || length(ids)!=length(labels) || anyDuplicated(ids))stop("Unequal or duplicate group variant identifiers")
classes <- c("lof","missense","synonymous")
ids <- unlist(lapply(classes,function(label) ids[labels==label]),use.names=FALSE)
if(!length(ids))skip("Gene contains no lof, missense or synonymous variants")
bim <- data.table::fread(a[4],header=FALSE,select=1:2,colClasses="character")
if(anyDuplicated(bim[[2]][bim[[2]] %in% ids]))stop("Duplicate selected variant identifiers in BIM")
idx <- match(ids,bim[[2]])
if(all(is.na(idx))) skip("None of the selected group variants is present in the PLINK BIM")
if(anyNA(idx))message("WARNING. ",sum(is.na(idx))," selected group variants are absent from the BIM. Inspect original group coverage.")
requests <- idx[!is.na(idx)]
if (any(requests==1L) && requests[1]!=1L) {
    product <- if (a[2]=="score") "class and total PRS" else "variant effects, uncertainty and gene variance estimates"
    message("WARNING. Original SAIGE v1.5.2 can read an incorrect BED genotype for first BIM marker ",bim[[2]][1],
            " because the annotation-ordered requests reach that marker after another marker. The original ",product,
            " may be incorrect. Use native RareEffect with validated genotypes or regenerate an aligned BED/BIM/FAM trio with a real unscored leading marker and rerun in a fresh output directory.")
}
if(a[2]!="score"){
    if(any(sub("^chr","",bim[[1]][na.omit(idx)])!=sub("^chr","",a[8])))stop("One or more selected group variants have a different BIM chromosome from --chrom")
    e<-new.env(parent=emptyenv());load(a[7],envir=e);m<-e$modglmm
    if(is.null(m)||is.null(m$sampleID))stop("The RDA must contain a SAIGE step-1 modglmm object")
    if(!is.null(m$traitType)&&m$traitType!=a[2])stop("The model trait type disagrees with --trait")
    if(anyDuplicated(m$sampleID)||anyNA(m$sampleID))stop("Null-model sample IDs must be present and unique")
    common<-intersect(as.character(m$sampleID),fam)
    if(length(common)<2L)skip("Fewer than two null-model and FAM IIDs overlap")
    cat("Null-model samples",length(m$sampleID),"FAM samples",length(fam),"overlap",length(common),"\n")
} else {
    ef<-data.table::fread(a[7],check.names=FALSE)
    if(!all(c("MarkerID","BETA") %in% names(ef)))stop("The original scoring table requires MarkerID and BETA columns")
    if(anyDuplicated(ef$MarkerID)||anyNA(ef$MarkerID) || !all(is.finite(ef$BETA)))stop("Effect identifiers must be unique and effects must be finite")
    if(!any(ef$MarkerID %in% c(ids[!is.na(idx)],"lof_UR","mis_UR","syn_UR")))
       message("WARNING. No effect variant or corresponding ultra-rare group coefficient overlaps the selected gene. The original score can be zero for every participant.")
}
