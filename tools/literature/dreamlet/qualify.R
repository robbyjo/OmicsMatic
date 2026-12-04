# Run in the restored public-reference directory, with the requested historical dreamlet on R_LIBS_USER.
a <- commandArgs(trailingOnly=TRUE)
stage <- a[1]
options(digits=17)
write_tsv <- function(x, path) write.table(x,path,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
if (stage %in% c("prepare-rna","prepare-peaks","prepare-paired")) {
    suppressPackageStartupMessages(library(SingleCellExperiment))
    if (stage=="prepare-rna") {
        load("official_sce.rda")
        x <- example_sce
        stopifnot(identical(dim(x),c(1267L,1556L)))
        saveRDS(x,"rna.rds")
        dir.create("native-input")
        tab <- unique(data.frame(sample_id=x$sample_id,donor_id=sub("^(ctrl|stim)","",x$sample_id),condition=x$group_id))
        tab$batch <- "one"; tab$source <- "PBMC"; tab$assay <- "scRNA"; tab$visit <- "baseline"
        write_tsv(tab,"native-input/samples.tsv")
        write_tsv(data.frame(obs_id=colnames(x),sample_id=x$sample_id,cell_type=x$cluster_id),"native-input/cells.tsv")
        write_tsv(data.frame(feature_id=rownames(x),mitochondrial="false"),"native-input/features.tsv")
        counts <- Matrix::summary(as(assay(x,"counts"),"dgCMatrix"))
        write_tsv(data.frame(obs_id=colnames(x)[counts$j],feature_id=rownames(x)[counts$i],count=counts$x),"native-input/counts.tsv")
    } else {
        folder <- if (stage=="prepare-peaks") "crohn-subset" else "crohn-paired"
        mat <- as(Matrix::readMM(file.path(folder,"matrix.mtx")),"CsparseMatrix")
        cells <- read.delim(file.path(folder,"cells.tsv"),check.names=FALSE)
        peaks <- readLines(file.path(folder,"features.tsv"))
        dimnames(mat) <- list(peaks,cells$cell)
        rownames(cells) <- cells$cell
        cells$cluster_id <- factor(cells$cluster,levels=unique(cells$cluster))
        cells$sample_id <- factor(cells$sample,levels=unique(cells$sample))
        cells$inflammation_status <- factor(cells$inflammation_status)
        x <- SingleCellExperiment(assays=list(counts=mat),colData=cells)
        if (stage=="prepare-peaks") { saveRDS(x,"peaks.rds"); quit(status=0L) }
        # Compare the authors' adjacent/non-inflamed design in a population selected by sample coverage alone.
        pair <- x[,x$inflammation_status %in% c("adjInf","nonInf")]
        pair$inflammation_status <- factor(pair$inflammation_status,levels=c("nonInf","adjInf"))
        coverage <- table(pair$cluster_id,pair$sample_id)
        design <- unique(as.data.frame(colData(pair))[,c("sample","patient","inflammation_status")])
        cross <- apply(coverage,1,function(n) {
            d <- design[design$sample %in% names(n)[n>=3],]
            sum(rowSums(table(d$patient,d$inflammation_status)>0)==2)
        })
        ranks <- order(-cross,-rowSums(coverage>=3),rownames(coverage))
        stopifnot(cross[ranks[1]]>=1L, sum(coverage[ranks[1],]>=3)>=6L)
        type <- rownames(coverage)[ranks[1]]
        pair <- pair[,pair$cluster_id==type]
        pair$cluster_id <- droplevels(pair$cluster_id)
        pair$sample_id <- droplevels(pair$sample_id)
        # Select the 192 best-covered peaks using summed counts, before fitting either model.
        keep <- head(order(-Matrix::rowSums(assay(pair)),rownames(pair)),192)
        pair <- pair[keep,]
        pair$is_adjacent <- as.numeric(pair$inflammation_status=="adjInf")
        print(table(pair$inflammation_status,pair$patient))
        print(table(pair$sample_id))
        cat(type,nrow(pair),ncol(pair),"\n")
        saveRDS(pair,"paired.rds")
    }
    quit(status=0L)
}
suppressPackageStartupMessages(library(dreamlet))
bp <- BiocParallel::SerialParam()
if (stage=="direct") {
    input <- a[2]; out <- a[3]; mode <- a[4]
    dir.create(out)
    x <- readRDS(input)
    pb <- aggregateToPseudoBulk(x,assay="counts",cluster_id="cluster_id",sample_id="sample_id",verbose=FALSE)
    saveRDS(pb,file.path(out,"pb.rds"))
    if (mode=="aggregate") quit(status=0L)
    if (input=="paired.rds") {
        f <- if (mode=="fractions") ~ is_adjacent + (1|patient) else ~ inflammation_status + (1|patient)
        coefficient <- "inflammation_statusadjInf"
        processed <- processAssays(pb,f,min.cells=3,min.count=1,min.samples=6,min.prop=0,isCounts=TRUE,
                                   normalize.method="TMM",BPPARAM=bp)
    } else {
        f <- ~ group_id
        coefficient <- "group_idstim"
        processed <- processAssays(pb,f,min.cells=5,min.count=1,min.samples=3,min.prop=0,
                                   isCounts=TRUE,normalize.method="TMM",BPPARAM=bp)
    }
    if (mode=="fractions") {
        fit <- fitVarPart(processed,f,BPPARAM=bp)
        write_tsv(as.data.frame(fit),file.path(out,"fractions.tsv"))
    } else {
        fit <- dreamlet(processed,f,BPPARAM=bp)
        table <- topTable(fit,coef=coefficient,number=Inf)
        write_tsv(as.data.frame(table),file.path(out,"coefficients.tsv"))
        if (as.character(packageVersion("dreamlet"))!="0.99.6") {
            saveRDS(residuals(fit,processed,type="pearson"),file.path(out,"residuals.rds"))
            saveRDS(residuals(fit),file.path(out,"response.rds"))
        }
    }
} else if (stage=="compare-aggregate") {
    ours <- readRDS(file.path(a[2],"results","pseudobulk.rds"))
    direct <- readRDS(file.path(a[3],"pb.rds"))
    stopifnot(identical(cellCounts(ours),cellCounts(direct)), identical(assayNames(ours),assayNames(direct)))
    counts <- read.delim(file.path(a[2],"results","cell-counts.tsv"),row.names=1,check.names=FALSE)
    stopifnot(identical(names(read.delim(file.path(a[2],"results","cell-counts.tsv"),check.names=FALSE))[1],"sample"),
              all(as.matrix(counts)==cellCounts(direct)),identical(dimnames(as.matrix(counts)),dimnames(cellCounts(direct))))
    for (name in assayNames(direct)) stopifnot(identical(assay(ours,name),assay(direct,name)))
    cat("pseudobulk values compared",length(assayNames(direct))*prod(dim(direct)),"cell counts",length(cellCounts(direct)),"\n")
} else if (stage=="compare-native") {
    pb <- readRDS(file.path(a[2],"pb.rds"))
    s <- read.delim("native-output/pseudobulk-samples.tsv",check.names=FALSE)
    y <- read.delim("native-output/pseudobulk-counts.tsv",row.names=1,check.names=FALSE)
    n <- cellCounts(pb)
    for (i in seq_len(nrow(s))) {
        assay <- as.matrix(SummarizedExperiment::assay(pb,s$cell_type[i]))
        stopifnot(n[s$sample_id[i],s$cell_type[i]]==s$cells[i],
                  all(y[,s$aggregate_id[i]]==assay[rownames(y),s$sample_id[i]]))
    }
    stopifnot(nrow(s)==sum(n>0),sum(s$cells)==sum(n))
    cat("native count sums",nrow(y)*nrow(s),"cells",sum(n),"aggregates",nrow(s),"\n")
} else if (stage=="compare-model") {
    file <- if (a[4]=="model") "coefficients.tsv" else "fractions.tsv"
    ours <- read.delim(file.path(a[2],"results",file),check.names=FALSE)
    direct <- read.delim(file.path(a[3],file),check.names=FALSE)
    stopifnot(identical(ours,direct),nrow(direct)>0)
    cat(file,nrow(direct),"rows",ncol(direct),"columns\n")
    if (file.exists(file.path(a[3],"residuals.rds"))) {
        left <- readRDS(file.path(a[2],"results","pearson-residuals.rds"))
        right <- readRDS(file.path(a[3],"residuals.rds"))
        stopifnot(identical(left,right), identical(readRDS(file.path(a[2],"results","response-residuals.rds")), readRDS(file.path(a[3],"response.rds"))))
        cat("Pearson residuals",sum(lengths(right)),"\n")
    }
} else if (stage=="direct-meta") {
    t <- read.delim(a[2],check.names=FALSE)
    # Cross-check the upstream call against the weighted fixed-effects formula.
    out <- as.data.frame(meta_analysis(t,method="FE"))
    for (i in seq_len(nrow(out))) {
        rows <- subset(t,ID==out$ID[i] & assay==out$assay[i])
        w <- (rows$t / rows$logFC)^2
        stopifnot(isTRUE(all.equal(out$estimate[i],weighted.mean(rows$logFC,w),tolerance=1e-12)),
                  isTRUE(all.equal(out$std.error[i],sqrt(1/sum(w)),tolerance=1e-12)))
    }
    write_tsv(out,a[3])
} else stop("Unknown comparison stage")
