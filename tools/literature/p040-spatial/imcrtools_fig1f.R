# Reconstruct source Figure 1E/F neighborhood areas from the released human study SPE.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
input <- args[1]
mode <- match.arg(args[2], c("direct","direct-exclude-p025","direct-exclude-roi-p025","packaged"))
out <- args[3]
if (dir.exists(out)) stop("Choose a fresh directory")
dir.create(out,recursive=TRUE)
options(digits=17)
write_tsv <- function(x,name)
    write.table(x,file.path(out,name),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
if (mode!="packaged") {
    suppressPackageStartupMessages(library(imcRtools))
    spe <- readRDS(input)
    # Original Figure 1E uses the full study object. Figure S3 separately excludes P025.
    keep <- as.character(spe$Group) %in% c("S3_DF","S3_R") & as.character(spe$Location)=="Paracortex"
    if (mode=="direct-exclude-p025") keep <- keep & !grepl("P025",as.character(spe$Patient.ID))
    if (mode=="direct-exclude-roi-p025") keep <- keep & !grepl("P025",as.character(spe$ROI.ID))
    spe <- spe[,keep]
    comp <- aggregateNeighbors(spe,colPairName="delaunay_interaction_graph",
                               aggregate_by="metadata",count_by="celltype_level2",proportions=TRUE)
    z <- as.matrix(comp$aggregatedNeighbors)
    set.seed(220705)
    k <- kmeans(z,centers=10,nstart=100,iter.max=1000)
    rows <- data.frame(cell_id=colnames(spe),ROI.ID=as.character(spe$ROI.ID),Group=as.character(spe$Group),
                       Location=as.character(spe$Location),Patient.ID=as.character(spe$Patient.ID),
                       AreaShape_Area=as.numeric(spe$AreaShape_Area),cluster=unname(k$cluster))
    write_tsv(rows[,c("cell_id","cluster")],"clusters.tsv")
    write_tsv(data.frame(cluster=seq_len(nrow(k$centers)), k$centers,check.names=FALSE),"centers.tsv")
    write_tsv(data.frame(feature=colnames(z),stringsAsFactors=FALSE),"kmeans-feature-order.tsv")
    write_tsv(data.frame(level=if (is.factor(spe$celltype_level2)) levels(spe$celltype_level2) else unique(as.character(spe$celltype_level2))),
              "original-phenotype-levels.tsv")
} else {
    # Files contain identical source cells and the untouched R k-means cluster IDs.
    rows <- read.delim(file.path(input,"selected-cells.tsv"),check.names=FALSE,colClasses="character")
    clusters <- read.delim(file.path(input,"cluster-analysis","clusters.tsv"),check.names=FALSE,colClasses="character")
    stopifnot(!anyDuplicated(rows$cell_id),!anyDuplicated(clusters$cell_id),setequal(rows$cell_id,clusters$cell_id))
    rows$cluster <- as.integer(clusters$cluster[match(rows$cell_id,clusters$cell_id)])
    rows$AreaShape_Area <- as.numeric(rows$AreaShape_Area)
}
# The author script groups only represented ROI/cluster combinations and multiplies summed cell area by four.
tab <- aggregate(AreaShape_Area ~ ROI.ID + cluster + Group + Location,rows,sum,na.action=na.pass)
tab$area_per_mm2 <- 4*tab$AreaShape_Area
write_tsv(tab,"roi-areas.tsv")
summary <- do.call(rbind,lapply(1:10,function(i) {
    g <- tab[tab$cluster==i,]
    d <- g$area_per_mm2[g$Group=="S3_DF"]
    r <- g$area_per_mm2[g$Group=="S3_R"]
    pooled <- t.test(d,r,var.equal=TRUE)
    welch <- t.test(d,r,var.equal=FALSE)
    data.frame(cluster=i,DF_rois=length(d),R_rois=length(r),DF_mean=mean(d),R_mean=mean(r),
               DF_median=median(d),R_median=median(r),pooled_student_p=unname(pooled$p.value),
               default_welch_p=unname(welch$p.value),wilcoxon_p=unname(wilcox.test(d,r)$p.value))
}))
write_tsv(summary,"contrasts.tsv")
for (key in c("ROI.ID","Patient.ID")) {
    n <- unique(rows[c("Group",key)])
    write_tsv(as.data.frame(table(n$Group)),paste0(key,"-counts.tsv"))
}
stats <- data.frame(cells=nrow(rows),ROIs=length(unique(rows$ROI.ID)),patients=length(unique(rows$Patient.ID)),
                    cells_from_P025=sum(grepl("P025",rows$Patient.ID)),R_version=as.character(getRversion()))
write_tsv(stats,"subset.tsv")
