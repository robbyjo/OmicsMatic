# SPDX-License-Identifier: GPL-3.0-or-later
# Call the installed Bioconductor GeneOverlap release. Inputs and products use UTF-8 TSV.
arguments <- commandArgs(trailingOnly=TRUE)
if (length(arguments) %% 2L) stop("Supply a value for each argument")
opts <- as.list(arguments[seq(2L,length(arguments),by=2L)])
names(opts) <- sub("^--","",arguments[seq(1L,length(arguments),by=2L)])
skip <- function(message) {
    cat("SKIP3: ",message,"\n",file=stderr(),sep="")
    quit(save="no",status=3L)
}

gene_sets <- function(path) {
    x <- read.delim(path,sep="\t",header=TRUE,quote="\"",comment.char="",colClasses="character",
                    na.strings=character(),strip.white=FALSE,check.names=FALSE,stringsAsFactors=FALSE,row.names=NULL,
                    fileEncoding="UTF-8-BOM",blank.lines.skip=FALSE,fill=FALSE)
    if (!setequal(names(x),c("set","gene")) && !setequal(names(x),c("set","gene","missing")))
        stop("Supply set and gene columns and an optional missing column: ",path)
    if (anyDuplicated(names(x)) || !nrow(x) || anyNA(x$set) || any(x$set==""))
        stop("Provide named, nonempty set identifiers in ",path)
    if (!is.null(x$missing)) {
        flags <- tolower(x$missing)
        if (any(!flags %in% c("","true","false"))) stop("Use true, false or blank in the missing column")
        x$gene[flags=="true"] <- NA_character_
    }
    keys <- unique(x$set)
    unclass(split(x$gene,factor(x$set,levels=keys),drop=FALSE))
}

field <- function(x) {
    if (is.numeric(x)) return(sprintf("%.17g", x))
    s <- as.character(x)
    quote <- grepl("[\t\r\n\"]",s)
    s[quote] <- paste0('"',gsub('"','""',s[quote],fixed=TRUE),'"')
    s
}
write_frame <- function(x,path) {
    con <- file(path,open="w",encoding="UTF-8")
    on.exit(close(con))
    writeLines(paste(field(names(x)),collapse="\t"),con,useBytes=TRUE)
    if (nrow(x)) {
        cols <- lapply(x,field)
        writeLines(do.call(paste,c(unname(cols),sep="\t")),con,useBytes=TRUE)
    }
}
write_matrix <- function(x,path) {
    frame <- data.frame(rownames(x),x,check.names=FALSE,stringsAsFactors=FALSE)
    names(frame) <- c("set_a",colnames(x))
    write_frame(frame,path)
}

run <- function() {
    if (!is.null(opts$library)) .libPaths(c(opts$library,.libPaths()))
    where <- if (is.null(opts$library)) .libPaths() else opts$library
    location <- find.package("GeneOverlap",lib.loc=where,quiet=TRUE)
    if (!length(location))
        skip(paste0("Install GeneOverlap ",opts$edition," and select its Rscript and --library. Examine the runtime guide for historical editions."))
    actual <- as.character(utils::packageVersion("GeneOverlap",lib.loc=dirname(location)))
    if (actual!=opts$edition)
        skip(sprintf("Requested GeneOverlap %s; found %s. Select the matching --library or request the comparison edition explicitly.",opts$edition,actual))
    if (!requireNamespace("jsonlite",quietly=TRUE)) skip("Install jsonlite in the selected R environment.")
    tryCatch(loadNamespace("GeneOverlap",lib.loc=dirname(location)),error=function(e)
        skip(paste("Restore the selected GeneOverlap dependencies:",conditionMessage(e))))
    A <- gene_sets(opts[["sets-a"]])
    B <- if (is.null(opts[["sets-b"]])) list() else gene_sets(opts[["sets-b"]])
    parameters <- list()
    if (!is.null(opts[["genome-size"]])) parameters$genome.size <- as.integer(opts[["genome-size"]])
    if (!is.null(opts$spec)) parameters$spec <- opts$spec
    warns <- character()
    if (is.null(parameters$genome.size) && is.null(parameters$spec))
        warns <- c(warns,"Original default background is mm9.gene (23,000). Supply --genome-size or --spec hg19.gene when appropriate.")
    if (actual=="0.99.3")
        warns <- c(warns,"0.99.3 is a recovered historical comparator. The R046 study reports 0.99.0.")
    if (!is.null(parameters$genome.size) && !is.null(parameters$spec))
        warns <- c(warns,"Explicit genome size takes precedence over species in the original constructor.")
    measure <- function(obj,a,b) {
        ct <- GeneOverlap::getContbl(obj)
        data.frame(set_a=a,set_b=b,size_a=length(GeneOverlap::getListA(obj)),size_b=length(GeneOverlap::getListB(obj)),
                   intersection=length(GeneOverlap::getIntersection(obj)),union=length(GeneOverlap::getUnion(obj)),
                   neither=unname(ct[1,1]),a_only=unname(ct[1,2]),b_only=unname(ct[2,1]),
                   jaccard=GeneOverlap::getJaccard(obj),odds_ratio=GeneOverlap::getOddsRatio(obj),
                   p_value=GeneOverlap::getPval(obj),stringsAsFactors=FALSE,check.names=FALSE)
    }
    results <- list()
    members <- list()
    append_result <- function(obj,a,b) {
        results[[length(results)+1L]] <<- measure(obj,a,b)
        genes <- GeneOverlap::getIntersection(obj)
        if (length(genes)) members[[length(members)+1L]] <<-
            data.frame(set_a=rep(a,length(genes)),set_b=rep(b,length(genes)),gene=genes,stringsAsFactors=FALSE)
    }
    background <- NULL
    if (opts$mode=="pair") {
        if (length(A)!=1L || length(B)!=1L) stop("Pair mode requires exactly one named set on each axis")
        obj <- do.call(GeneOverlap::newGeneOverlap,c(list(listA=A[[1]],listB=B[[1]]),parameters))
        obj <- GeneOverlap::testGeneOverlap(obj)
        append_result(obj,names(A),names(B))
        background <- GeneOverlap::getGenomeSize(obj)
    } else {
        self <- length(B)==0L
        if (self && length(A)<2L) stop("A self comparison requires at least two sets")
        obj <- do.call(GeneOverlap::newGOM,c(list(gsetA=A,gsetB=B),parameters))
        rows <- if (self) head(names(A),-1) else names(A)
        cols <- if (self) tail(names(A),-1) else names(B)
        get_matrix <- function(stat) {
            values <- GeneOverlap::getMatrix(obj,stat)
            matrix(as.numeric(values),nrow=length(rows),ncol=length(cols),dimnames=list(rows,cols))
        }
        p <- get_matrix("pval")
        mats <- c("p-values.tsv"="pval","odds-ratios.tsv"="odds.ratio","jaccard.tsv"="Jaccard","counts.tsv"="intersection","union-counts.tsv"="union")
        for (fname in names(mats)) write_matrix(if(mats[[fname]]=="pval") p else get_matrix(mats[[fname]]),fname)
        mask <- if(self) row(p)<=col(p) else matrix(TRUE,nrow(p),ncol(p))
        for (j in seq_along(cols)) for (i in which(mask[,j])) {
            pair <- obj[i,j]
            append_result(pair,rows[[i]],cols[[j]])
            if (is.null(background)) background <- GeneOverlap::getGenomeSize(pair)
        }
        if (!is.null(opts$adjust)) {
            adjusted <- p
            adjusted[mask] <- stats::p.adjust(p[mask],method=opts$adjust)
            write_matrix(adjusted,"adjusted-p-values.tsv")
        }
        if (!is.null(opts$heatmap)) {
            if (nrow(p)<2L || ncol(p)<2L)
                stop("The original heatmap requires at least two displayed rows and two displayed columns. Omit --heatmap for smaller matrices.")
            grDevices::pdf("heatmap.pdf",width=8,height=8)
            tryCatch(GeneOverlap::drawHeatmap(obj,what=opts$heatmap,adj.p=(!is.null(opts$adjust) && opts$adjust %in% c("BH","fdr")),
                         log.scale=identical(opts[["log-scale"]],"true"),
                         cutoff=if(is.null(opts$cutoff)) .05 else as.numeric(opts$cutoff)),finally=grDevices::dev.off())
        }
    }
    write_frame(do.call(rbind,results),"overlaps.tsv")
    empty <- data.frame(set_a=character(),set_b=character(),gene=character())
    write_frame(if(length(members)) do.call(rbind,members) else empty,"intersections.tsv")
    info <- list(edition=actual,R=as.character(getRversion()),mode=opts$mode,
                 genome_size=background,tested_pairs=length(results),warnings=I(warns))
    writeLines(jsonlite::toJSON(info,auto_unbox=TRUE,pretty=TRUE),"runtime.json")
}
tryCatch(run(),error=function(e) {
    if (identical(opts$edition,"0.99.3") && getRversion()>="4.3.0" &&
        grepl("in coercion to 'logical(1)'",conditionMessage(e),fixed=TRUE))
        skip("Use GeneOverlap 0.99.3 with R 4.1.x. Its multi-gene vector validity check failed on the selected R version.")
    cat("FAIL2: ",conditionMessage(e),". Verify set membership, background size and matrix dimensions.\n",file=stderr(),sep="")
    quit(save="no",status=2L)
})
