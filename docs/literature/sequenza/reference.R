# SPDX-License-Identifier: GPL-3.0-or-later
# Original Sequenza fits on a common extraction. Run each version in a fresh R process.
a <- commandArgs(trailingOnly=TRUE)
if (!length(a) %in% c(3L,4L)) stop("reference.R VERSION EXAMPLE.SEQZ.TXT.GZ DIRECTORY [CACHE]")
version <- a[1]
dir <- a[3]
legacy <- version == "2.1.2"
options(mc.cores=1L, digits=17, warn=1L)
suppressPackageStartupMessages(library(sequenza))
stopifnot(version %in% c("2.1.2","3.0.0"), packageVersion("sequenza")==version,
          packageVersion("copynumber")=="1.38.0")
if (!dir.exists(dir)) stop("Create the output folder first")
saveTable <- function(x, name) {
    write.table(x, file.path(dir,name), row.names=FALSE, sep="\t", quote=FALSE)
}
# A local developer cache is optional. The public reproducer computes both fits from scratch.
cached <- length(a)==4L
if (!legacy) {
    tab <- read.seqz(a[2])
    stopifnot(nrow(tab)==53937L, ncol(tab)==14L)
    # Build the GC contingency tables independently of the Java adapter.
    histogram <- function(depth, gc) {
        g <- sort(unique(gc))
        d <- sort(unique(depth))
        count <- table(factor(gc,levels=g), factor(depth,levels=d))
        list(gc=as.numeric(g),depth=as.numeric(d),
             n=matrix(as.numeric(count),nrow=length(g),dimnames=list(as.character(g),as.character(d))))
    }
    blocks <- rle(tab$chromosome)
    end <- cumsum(blocks$lengths)
    gc <- list(file.metrics=data.frame(chr=blocks$values,n_lines=blocks$lengths,
                                       start=end-blocks$lengths+1,end=end),
               normal=histogram(tab$depth.normal,tab$GC.percent),
               tumor=histogram(tab$depth.tumor,tab$GC.percent))
    obj <- sequenza.extract(a[2], gc.stats=gc, parallel=1L, verbose=FALSE)
    if (cached) {
        baseline <- readRDS(file.path(a[4],"extract.rds"))
        stopifnot(identical(obj$segments,baseline$segments),identical(obj$avg.depth.ratio,baseline$avg.depth.ratio))
    }
    saveRDS(obj,file.path(dir,"extract.rds"))
    writeLines(sprintf("%.17g",obj$avg.depth.ratio),file.path(dir,"average.txt"))
} else {
    obj <- readRDS(file.path(dir,"extract.rds"))
}
s <- do.call(rbind,obj$segments)
stopifnot(nrow(s)==197L)
if (!legacy) saveTable(s,"segments.tsv")
cp <- if (!cached) sequenza.fit(obj,mc.cores=1L) else
    readRDS(file.path(a[4],if (legacy) "fit2.rds" else "fit.rds"))
stopifnot(length(cp$cellularity)==91L,length(cp$ploidy)==61L,abs(sum(cp$lpp)-1)<1e-9)
ci <- getFromNamespace("get.ci","sequenza")(cp)
sweep <- expand.grid(ploidy=cp$ploidy,cellularity=cp$cellularity)
sweep$probability <- as.numeric(cp$lpp)
saveTable(sweep,paste0(version,"-grid.tsv"))
saveTable(data.frame(cellularity=ci$max.cellularity,ploidy=ci$max.ploidy,
          cellularity_low=ci$confint.cellularity[1],cellularity_high=ci$confint.cellularity[2],
          ploidy_low=ci$confint.ploidy[1],ploidy_high=ci$confint.ploidy[2]),paste0(version,"-fit.tsv"))
# sequenza.results uses the full segment table here, with a uniform prior and unit BAF weight.
calls <- getFromNamespace("baf.bayes","sequenza")(Bf=s$Bf,CNt.max=20,depth.ratio=s$depth.ratio,
          cellularity=ci$max.cellularity,ploidy=ci$max.ploidy,
          avg.depth.ratio=if (legacy) 1 else obj$avg.depth.ratio,
          sd.ratio=s$sd.ratio,weight.ratio=(s$end.pos-s$start.pos)/1e6,
          sd.Bf=s$sd.BAF,weight.Bf=1,ratio.priority=FALSE,CNn=2)
saveTable(cbind(s[,1:3],calls),paste0(version,"-calls.tsv"))
print(c(version,ci$max.cellularity,ci$max.ploidy))
