# SPDX-License-Identifier: GPL-3.0-or-later
# Independent controls. Use package annotations for identifiers only.
suppressPackageStartupMessages(library(iC10))
suppressPackageStartupMessages(library(iC10TrainingData))
data(Map.All)
data(Map.CN)
options(digits=17)
set.seed(42137)
write.test <- function(x, name) write.table(x, name, sep="\t", row.names=FALSE, quote=FALSE)
ids <- c("001", "02", paste0("T-", 3:16))
genes <- unique(as.character(Map.All$Gene_symbol[Map.All$Gene.Chosen=="YES"]))
genes <- genes[!is.na(genes) & genes!=""]
stopifnot(length(genes)>500)
mat <- function(keys) matrix(round(rnorm(length(keys)*length(ids)),5), ncol=length(ids),
                             dimnames=list(keys,ids))
cn <- mat(genes)
cn[2,5] <- NA
cn <- rbind(cn,cn[1,,drop=FALSE]*2)
expr <- mat(genes)
expr[4,6] <- NA
probe <- mat(as.character(Map.All$Probe_ID))
emit <- function(x, path) write.test(data.frame(feature=rownames(x),x,check.names=FALSE),path)
emit(cn,"gene.tsv")
emit(expr,"expression.tsv")
emit(probe,"probe.tsv")
seg <- expand.grid(ID=rev(ids),chromosome_name=as.character(1:22),
                   loc.start=c(1,50000001,100000001,150000001,200000001),stringsAsFactors=FALSE)
seg$loc.end <- seg$loc.start+49999999
seg$seg.mean <- round(rnorm(nrow(seg),sd=.32),5)
seg <- seg[order(seg$ID,seg$chromosome_name,seg$loc.start,decreasing=FALSE),]
seg <- seg[order(match(seg$ID,rev(ids))),]
write.test(seg,"segments.tsv")
sub <- expr[,rev(seq_len(15))]
emit(sub,"incomplete.tsv")
writeLines(c("feature\tA\tA","PPIH\t1\t3"),"bad.tsv")
writeLines(c("feature\tA\tB","PPIH\tInf\t1"),"infinite.tsv")

control <- function(name, x, seed=25435L) {
    result <- iC10(x,seed=seed)
    write.test(data.frame(sample=names(result$class),intclust=result$class,
                          result$posterior,check.names=FALSE),paste0(name,".pred"))
    for (k in c("fitted","centroids")) {
        m <- result[[k]]
        write.test(data.frame(feature=rownames(m),m,check.names=FALSE),paste0(name,".",k))
    }
}
control("segments", matchFeatures(CN=seg))
control("gene", matchFeatures(CN=cn,CN.by.feat="gene"))
control("expression", normalizeFeatures(matchFeatures(Exp=expr)), 13L)
control("probe", matchFeatures(Exp=probe,Exp.by.feat="probe"))
control("paired", matchFeatures(CN=seg,Exp=expr,ref="hg38"))
control("overlap", matchFeatures(CN=cn,Exp=sub,CN.by.feat="gene"))
