# R046 and P040. Generate deterministic synthetic cell data and package oracles.
suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(scuttle)
    library(S4Vectors)
})
options(scipen=99,digits=17)
emit <- function(x,file) write.table(x,file,sep="\t",row.names=FALSE,quote=FALSE)
set.seed(20261216)
n <- 73L
ids <- sprintf("s%03d",1:n)
mat <- matrix(rnorm(11*n),11,n,dimnames=list(paste0("m",1:11),ids))
classes <- rep(c("type","other","type"),length.out=nrow(mat))
sce <- SingleCellExperiment(assays=list(exprs=mat),
    rowData=DataFrame(marker_class=classes),
    colData=DataFrame(celltype_level2=factor(rep(c("B","T","F","S"),length.out=n),levels=c("S","B","T","F")),
        AreaShape_Area=runif(n,2,40),
        study=sample(c("Elmentaite2021","Martin2019","Kong2023","Other"),n,replace=TRUE),
        organ_unified=sample(c("ileum","duodenum","colon"),n,replace=TRUE),
        disease=sample(c("control","pediatric_IBD","crohns_disease","celiac_active"),n,replace=TRUE)))
colPair(sce,"neighborhood") <- SelfHits(c(1,1,1,sample.int(n-3,170,replace=TRUE)),
    c(1,2,2,sample.int(n,170,replace=TRUE)),nnode=n)
saveRDS(sce,"cells.rds")
means <- aggregateAcrossCells(sce,ids=sce$celltype_level2,statistics="mean",use.assay.type="exprs",
                              subset.row=rownames(sce)[rowData(sce)$marker_class=="type"])
tab <- assay(means,"exprs")
emit(data.frame(celltype_level2=rep(colnames(tab),each=nrow(tab)),marker=rep(rownames(tab),ncol(tab)),
                exprs=as.numeric(tab)),"means.ref")
deg <- countLnodeHits(colPair(sce,"neighborhood"))
emit(data.frame(cell=ids,n_neighbors=deg),"degree.ref")
sp <- aggregate(data.frame(AreaShape_Area=sce$AreaShape_Area,n_neighbors=deg),
                by=list(celltype_level2=sce$celltype_level2),FUN=mean)
emit(sp,"spatial.ref")
info <- as.data.frame(colData(sce))
groups <- with(info,ifelse(organ_unified=="ileum" & study %in% c("Elmentaite2021","Martin2019","Kong2023") &
        disease %in% c("pediatric_IBD","crohns_disease"),"ileum_cd",
        ifelse(organ_unified=="ileum" & disease=="control","ileum_control",
        ifelse(organ_unified=="duodenum" & disease=="control","duodenum_control",""))))
emit(data.frame(cell=rownames(info),cohort=groups)[nzchar(groups),],"trajectory.ref")
emit(data.frame(cell=ids,info),"cells.tsv")
emit(data.frame(marker=rownames(sce),marker_class=classes),"markers.tsv")
emit(data.frame(cell=ids,t(mat))[n:1,],"exprs.tsv")
links <- colPair(sce,"neighborhood")
emit(data.frame(from=ids[from(links)],to=ids[to(links)]),"hits.tsv")
x <- data.frame(Location=rep(c("zone1","zone2"),each=8),celltype=rep(paste0("C",1:8),2),
    group1_counts=rep(c(1,0,2,0,0,1,8,3),2),group2_counts=rep(c(5,0,1,0,2,0,0,9),2),
    p=rep(c(.008,.04,.03,.3,.05,.051,.001,.42),2))
emit(x,"counts.tsv")
x$L2Fchange <- log2(x$group1_counts+1)-log2(x$group2_counts+1)
x$category <- "NS"
x$category[x$L2Fchange>0 & x$p<.05] <- "DF"
x$category[x$L2Fchange<0 & x$p<.05] <- "R"
emit(x,"volcano.ref")
print(sessionInfo())
