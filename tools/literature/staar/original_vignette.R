# Read source vignette calculations and their printed reference values from the tagged upstream document.
args <- commandArgs(TRUE)
root <- normalizePath(args[[1]])
mode <- if(length(args)>1) args[[2]] else "current"
suppressPackageStartupMessages({
    library(STAAR); library(Matrix); library(kinship2); library(matrixStats); library(MASS)
})
stopifnot(as.character(packageVersion("STAAR"))=="0.9.6",requireNamespace("rje",quietly=TRUE))
if(mode=="legacy-rng") RNGkind(sample.kind="Rounding")
h <- Sys.glob(file.path(root,"src/0.9.6/*/docs/STAAR_vignette.html"))
blocks <- xml2::xml_text(xml2::xml_find_all(xml2::read_html(h),"//pre"))
chunk <- function(i) gsub("\\r","",blocks[[i+1L]])
run <- function(i) {
    script <- chunk(i)
    # Subsetting before dense conversion represents exactly the same selected allele counts.
    script <- gsub("as.matrix(genotype)[,snplist]","as.matrix(genotype[,snplist])",script,fixed=TRUE)
    eval(parse(text=script),envir=.GlobalEnv)
}
for(i in c(5,7,8,9,10,11,12,13,14,15)) run(i)
rootout <- file.path(root,paste0("vignette-",mode))
dir.create(rootout,showWarnings=FALSE)
write_tsv <- function(x,p) {
    old <- options(digits=17);on.exit(options(old))
    write.table(x,p,quote=FALSE,row.names=FALSE,sep="\t")
}
capture_fit <- function(profile,offset) {
    info <- list()
    for(i in c(16L,18L,20L,22L,24L,26L,28L,30L,32L,34L,36L)+offset) {
        expected <- chunk(i+1)
        lines <- strsplit(expected,"\n",fixed=TRUE)[[1]]
        numbers <- unlist(strsplit(trimws(sub("^## (\\[1\\]|1) +","",grep("^## (\\[1\\]|1) ",lines,value=TRUE))),"\\s+"))
        actual <- as.numeric(unlist(run(i),use.names=FALSE))
        stopifnot(length(actual)==length(numbers))
        wanted <- as.numeric(numbers)
        tolerance <- vapply(numbers,function(s){
            mantissa<-sub("[eE].*","",s)
            decimals<-if(grepl(".",mantissa,fixed=TRUE))nchar(sub("^.*\\.","",mantissa)) else 0L
            exponent<-if(grepl("[eE]",s))as.integer(sub("^.*[eE]","",s)) else 0L
            0.51*10^(exponent-decimals)
        },numeric(1))
        for(j in seq_along(actual))info[[length(info)+1L]] <- list(chunk=i,index=j,printed=numbers[j],
            current=actual[j],absolute_difference=abs(actual[j]-wanted[j]),within_displayed_rounding=abs(actual[j]-wanted[j])<=tolerance[j])
    }
    saveRDS(pvalues,file.path(rootout,paste0(profile,"-result.rds")))
    writeLines(jsonlite::toJSON(info,auto_unbox=TRUE,digits=17,pretty=TRUE),file.path(rootout,paste0(profile,"-printed.json")))
}
capture_fit("unrelated",0L)
eligible <- pvalues$num_variant
# The source HTML records the bin count and the model values necessary to select its historical RNG convention.
info <- list(rare_variants=eligible,recorded_rare_variants=145,STAAR_O=pvalues$results_STAAR_O,seed=600,mode=mode)
writeLines(jsonlite::toJSON(info,auto_unbox=TRUE,digits=17),file.path(rootout,"summary.json"))
if(eligible!=145L) quit(save="no")
invisible(run(38L))
invisible(run(39L))
invisible(run(41L))
capture_fit("related",26L)
input <- file.path(root,"inputs","vignette")
dir.create(input,recursive=TRUE,showWarnings=FALSE)
ids <- paste0("person",seq_len(nrow(Geno)))
vid <- paste0("v",snplist)
gx <- as.matrix(Geno);colnames(gx) <- vid
write_tsv(data.frame(sample_id=ids,gx,check.names=FALSE),file.path(input,"genotypes.tsv"))
ann <- as.data.frame(PHRED[snplist,,drop=FALSE])
names(ann) <- paste0("V",seq_len(ncol(ann)))
stopifnot(all(is.finite(as.matrix(ann))))
write_tsv(data.frame(variant_id=vid,ann),file.path(input,"annotations.tsv"))
write_tsv(data.frame(gene="COSI",mask="signal",variant_id=vid),file.path(input,"sets.tsv"))
rel_y <- Y
run(13L)
write_tsv(data.frame(sample_id=ids,quantitative=as.numeric(Y),related=as.numeric(rel_y),X1=X1,X2=X2),file.path(input,"samples.tsv"))
dimnames(kins) <- list(ids,ids)
saveRDS(kins,file.path(input,"kinship.rds"))
writeLines(jsonlite::toJSON(list(samples=nrow(Geno),variants=ncol(Geno),rare_variants=eligible,annotations=ncol(ann),kinship=class(kins)[1],profile=mode),
    auto_unbox=TRUE),file.path(input,"summary.json"))
