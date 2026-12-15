# SPDX-License-Identifier: GPL-3.0-or-later
# Usage: Rscript --vanilla check_original.R JAR NEW_DIR [WORKER_R]
# Select GeneOverlap through R_LIBS_USER. WORKER_R directly tests the unpackaged worker.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% 2:3)
jar <- normalizePath(args[1],mustWork=length(args)==2L)
root <- args[2]
if (dir.exists(root)) stop("Choose a new comparison directory")
dir.create(root,recursive=TRUE);root <- normalizePath(root)
suppressPackageStartupMessages(library(GeneOverlap))
edition <- as.character(packageVersion("GeneOverlap"))
lib <- dirname(find.package("GeneOverlap"))
exe <- file.path(R.home("bin"),"Rscript")
worker <- if(length(args)==3) normalizePath(args[3]) else NULL
write_sets <- function(groups,file) {
    values <- do.call(rbind,lapply(seq_along(groups),function(i) {
        genes <- groups[[i]]
        if (!length(genes)) genes <- NA_character_
        data.frame(set=names(groups)[i],gene=ifelse(is.na(genes),"",genes),
                   missing=ifelse(is.na(genes),"true","false"),stringsAsFactors=FALSE)
    }))
    write.table(values,file,sep="\t",quote=TRUE,row.names=FALSE,qmethod="double")
}
readtab <- function(path) read.delim(path,colClasses="character",na.strings=character(),
                                    check.names=FALSE,stringsAsFactors=FALSE,quote="\"",comment.char="")
numbers <- function(observed,expected) {
    x <- as.numeric(observed); y <- as.numeric(expected)
    stopifnot(length(x)==length(y),isTRUE(all.equal(x,y,tolerance=1e-14,check.attributes=FALSE)))
}
# Both literal "NA" and blank are valid identifiers. A missing=true row represents R NA.
groups <- list("A alpha"=c("z","z","x","k","NA","",NA,"p","a","b"),
               B=c("x","u","t","a","b","p"),C=c("u","y","s","d","b","a"),D=c("z","c","q","d","b","a"))
other <- list(U=c("z","k","m","a","b","p","q","NA",""),V=c("u","c","g","a","b","s"),W=c("k","u","l","a","b","z"))
demo <- new.env()
data("GeneOverlap",package="GeneOverlap",envir=demo)
checks <- list()
run <- function(id,A,B=NULL,size=311L,mode="matrix",adjust=NULL,heat=NULL,species=NULL) {
    dir <- file.path(root,id);dir.create(dir)
    a <- file.path(dir,"a.tsv");write_sets(A,a)
    flags <- c("--sets-a",a,"--edition",edition,"--library",lib,"--mode",mode)
    if (!is.null(B)) { b<-file.path(dir,"b.tsv");write_sets(B,b);flags<-c(flags,"--sets-b",b) }
    extra <- list()
    if (!is.null(size)) { extra$genome.size<-size;flags<-c(flags,"--genome-size",as.character(size)) }
    if (!is.null(species)) { extra$spec<-species;flags<-c(flags,"--spec",species) }
    if (!is.null(adjust)) flags<-c(flags,"--adjust",adjust)
    if (!is.null(heat)) flags<-c(flags,"--heatmap",heat,"--cutoff","1")
    if (is.null(worker)) {
        output<-file.path(dir,"output")
        status<-system2("java",shQuote(c("-jar",jar,"geneoverlap","original",flags,"--rscript",exe,"--out",output)),
                        stdout=file.path(dir,"stdout"),stderr=file.path(dir,"stderr"))
    } else {
        output<-file.path(dir,"output");dir.create(output)
        wd<-setwd(output)
        status<-tryCatch(system2(exe,shQuote(c("--vanilla",worker,flags)),stdout=file.path(dir,"stdout"),
                                 stderr=file.path(dir,"stderr")),finally=setwd(wd))
    }
    if (status!=0) stop(id,": ",paste(readLines(file.path(dir,"stderr")),collapse=" "))
    pairs <- readtab(file.path(output,"overlaps.tsv"))
    member <- readtab(file.path(output,"intersections.tsv"))
    allgenes <- character(); rowids <- character(); colids <- character()
    self <- is.null(B)
    if (mode=="pair") {
        pair <- testGeneOverlap(do.call(newGeneOverlap,c(list(A[[1]],B[[1]]),extra)))
        rows<-names(A);cols<-names(B)
    } else {
        gom <- do.call(newGOM,c(list(gsetA=A,gsetB=if(self) list() else B),extra))
        rows <- if (self) head(names(A),-1) else names(A)
        cols <- if (self) tail(names(A),-1) else names(B)
        refs<-list("p-values.tsv"="pval","jaccard.tsv"="Jaccard","counts.tsv"="intersection","union-counts.tsv"="union","odds-ratios.tsv"="odds.ratio")
        for (f in names(refs)) {
            vals<-readtab(file.path(output,f));stopifnot(identical(vals[[1]],rows),identical(names(vals)[-1],cols))
            numbers(unlist(vals[-1],use.names=FALSE),getMatrix(gom,refs[[f]]))
        }
        if (!is.null(adjust)) {
            wanted<-matrix(getMatrix(gom,"pval"),nrow=length(rows))
            mask<-if(self) lower.tri(t(wanted),diag=TRUE) else matrix(TRUE,length(rows),length(cols))
            if(self) mask<-t(mask)
            wanted[mask]<-p.adjust(wanted[mask],adjust)
            vals<-readtab(file.path(output,"adjusted-p-values.tsv"));numbers(unlist(vals[-1]),wanted)
        }
    }
    ix<-0L
    for(j in seq_along(cols)) for(i in seq_along(rows)) {
        if (self && i>j) next
        ix<-ix+1L
        if (mode!="pair") pair<-gom[i,j]
        stat<-getContbl(pair)
        record<-pairs[ix,];stopifnot(record$set_a==rows[i],record$set_b==cols[j])
        truth<-c(length(getListA(pair)),length(getListB(pair)),length(getIntersection(pair)),length(getUnion(pair)),
                  stat[1,1],stat[1,2],stat[2,1],getJaccard(pair),getOddsRatio(pair),getPval(pair))
        numbers(unlist(record[3:12]),truth)
        genes<-getIntersection(pair);allgenes<-c(allgenes,genes)
        rowids<-c(rowids,rep(rows[i],length(genes)));colids<-c(colids,rep(cols[j],length(genes)))
    }
    stopifnot(nrow(pairs)==ix,identical(member$gene,allgenes),identical(member$set_a,rowids),identical(member$set_b,colids))
    if (!is.null(heat)) {
        con<-file(file.path(output,"heatmap.pdf"),"rb")
        head<-readChar(con,5,useBytes=TRUE);close(con);stopifnot(head=="%PDF-")
    }
    checks[[id]]<<-c(pairs=ix,intersecting_genes=length(allgenes))
}
run("pair",groups[1],other[1],mode="pair")
run("empty",list(A=character()),list(B=character()),mode="pair")
run("species",groups[1],other[1],size=NULL,mode="pair",species="hg19.gene")
run("rectangular",groups,other,adjust="BH",heat="Jaccard")
run("self",groups,adjust="BH",heat="odds.ratio")
run("one-row",groups[1],other,adjust="holm")
run("one-column",groups,other[1],adjust="BY")
run("two-set-self",groups[1:2],adjust="bonferroni")
run("hESC",demo$hESC.ChIPSeq.list,demo$hESC.RNASeq.list,size=demo$gs.RNASeq,adjust="BH")
bad <- file.path(root,"malformed.tsv")
writeLines(c("set\tgene","SET1\tOLD\tTRAILING"),bad)
b <- file.path(root,"rectangular","b.tsv")
if (is.null(worker)) {
    dest <- file.path(root,"rejected")
    badcmd <- c("-jar",jar,"geneoverlap","original","--edition",edition,"--rscript",exe,
                "--library",lib,"--sets-a",bad,"--sets-b",b,"--out",dest)
    status <- system2("java",shQuote(badcmd),stdout=file.path(root,"reject.stdout"),stderr=file.path(root,"reject.stderr"))
    stopifnot(status==2L,!file.exists(file.path(dest,"overlaps.tsv")))
} else {
    dest <- file.path(root,"rejected");dir.create(dest);wd <- setwd(dest)
    badcmd <- c("--vanilla",worker,"--edition",edition,"--mode","matrix","--library",lib,"--sets-a",bad,"--sets-b",b)
    status <- tryCatch(system2(exe,shQuote(badcmd),stdout=file.path(root,"reject.stdout"),stderr=file.path(root,"reject.stderr")),
                       finally=setwd(wd))
    stopifnot(status==2L,!file.exists(file.path(dest,"overlaps.tsv")))
}
jsonlite::write_json(list(rejected_extra_input_field=TRUE,edition=edition,R=as.character(getRversion()),cases=checks),
                     file.path(root,"summary.json"),pretty=TRUE,auto_unbox=TRUE)
print(do.call(rbind,checks))
