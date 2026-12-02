# Direct upstream calls from the published study profiles, independent of the OmicsMatic driver.
suppressPackageStartupMessages(library(BayesSpace))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3, packageVersion("BayesSpace")=="1.5.1")
profile <- args[1]
sce <- readRDS(args[2])
out <- args[3]
stopifnot(dir.create(out))
if (profile %in% c("joint-human","joint-mouse")) {
    suppressPackageStartupMessages(library(harmony))
    set.seed(149)
    sce <- spatialPreprocess(sce,n.PCs=50)
    sce <- RunHarmony(sce,"Sample",verbose=FALSE)
    w <- if (profile=="joint-human") 4L else 8L
    images <- unique(sce$Sample)
    for (i in seq_along(images)) {
        sel <- which(sce$Sample==images[i])
        sce$row[sel] <- sce$row[sel]+100L*ceiling(i/w)
        sce$col[sel] <- sce$col[sel]+150L*((i-1L)%%w+1L)
    }
    candidates <- if (profile=="joint-human") 5:10 else c(15L,10L,20L)
    clusters <- list()
    for (q in candidates) {
        burn <- if (profile=="joint-mouse" && q!=15) 500L else 1000L
        sce <- spatialCluster(sce,use.dimred="HARMONY",platform="Visium",q=q,nrep=5000,burn.in=burn)
        clusters[[paste0("q",q)]] <- sce$spatial.cluster
    }
    saveRDS(list(spot=colnames(sce),row=sce$row,col=sce$col,harmony=reducedDim(sce,"HARMONY"),labels=clusters),
        file.path(out,"direct.rds"))
} else {
    stopifnot(profile %in% c("subspot-script","subspot-paper"))
    nrep <- if (profile=="subspot-script") 10000L else 100000L
    burn <- nrep %/% 10
    set.seed(102)
    sce <- spatialPreprocess(sce,platform="Visium",n.PCs=7,n.HVGs=2000,skip.PCA=FALSE,log.normalize=TRUE)
    set.seed(149)
    sce <- spatialCluster(sce,q=8,platform="Visium",d=7,init.method="mclust",model="t",gamma=3,nrep=nrep,burn.in=burn)
    sub <- spatialEnhance(sce,q=8,platform="Visium",d=7,model="t",gamma=3,jitter_prior=0.3,jitter_scale=3.5,nrep=nrep,burn.in=burn)
    markers <- c("FNBP1L","KCNG1","SLC35F4","MYO16","XKR4","PENK","RERGL","PFKFB2","LAMC3")
    sub <- enhanceFeatures(sub,sce,feature_names=markers,nrounds=0)
    y <- as.matrix(logcounts(sub)[markers,])
    saveRDS(list(spots=colnames(sce),spot_clusters=sce$spatial.cluster,pca=reducedDim(sce,"PCA"),
        subspots=colnames(sub),parent=colnames(sce)[sub$spot.idx],sub_cluster=sub$spatial.cluster,
        coords=as.matrix(as.data.frame(colData(sub)[,c("row","col","imagerow","imagecol")])),
        enhanced_pca=reducedDim(sub,"PCA"),y=y,
        script29=data.frame(script_marker=rep(markers,each=ncol(y)),value=as.vector(y))),file.path(out,"direct.rds"))
}
