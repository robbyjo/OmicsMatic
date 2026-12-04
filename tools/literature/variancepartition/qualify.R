# Run in a fresh directory containing the restored study references. See docs/variance-partition.md.
a <- commandArgs(trailingOnly=TRUE)
stage <- a[1]
options(digits=17)
root <- "benchmark"
write_tsv <- function(x,path) write.table(x,path,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
write_matrix <- function(x,path) write_tsv(data.frame(feature=rownames(x),x,check.names=FALSE),file.path(root,path))
read_matrix <- function(path) as.matrix(read.delim(file.path(root,path),check.names=FALSE,row.names=1))
if (stage=="prepare") {
    dir.create(root)
    files <- unzip("mdcf-code.zip",list=TRUE)$Name
    member <- function(pattern) {
        n <- grep(paste0("/PCA/Input/",pattern),files,value=TRUE)
        stopifnot(length(n)==1L)
        p <- unzip("mdcf-code.zip",files=n,exdir=root,junkpaths=TRUE)
        p
    }
    vs <- as.matrix(read.delim(member("210614_.*txt$"),check.names=FALSE,row.names=1))
    counts <- as.matrix(read.delim(member("210621_.*tsv$"),check.names=FALSE,row.names=1))
    env <- new.env()
    load(member("sample_metadata.Rda$"),envir=env)
    m <- as.data.frame(env$filesMeta)
    m <- m[!is.na(m$study_week) & m$sample %in% colnames(vs) & m$sample %in% colnames(counts),
           c("sample","PID","study_arm","study_week","age_at_sampling")]
    stopifnot(!anyDuplicated(m$sample))
    write_tsv(m,file.path(root,"samples.tsv"))
    vs <- vs[,m$sample]; counts <- counts[,m$sample]
    eligible <- which(rowMeans(counts>0)>=0.7)
    ix <- eligible[round(seq(1,length(eligible),length.out=96))]
    stopifnot(length(unique(ix))==96L)
    write_matrix(vs,"vst.tsv");write_matrix(vs[1:96,],"vst96.tsv")
    write_matrix(counts[ix,],"counts.tsv")
    w <- 1+outer(seq_len(96),seq_len(nrow(m)),function(i,j) (i+j)%%7/5)
    dimnames(w) <- dimnames(vs[1:96,]);write_matrix(w,"weights.tsv")
} else if (stage %in% c("direct-fractions","direct-dream")) {
    .libPaths(c(a[2],.libPaths()))
    suppressPackageStartupMessages(library(variancePartition))
    m <- read.delim(file.path(root,"samples.tsv"),row.names=1)
    if (stage=="direct-dream") {
        stopifnot(as.character(packageVersion("variancePartition"))=="1.24.0")
        m$study_arm <- factor(m$study_arm,levels=c("Y","X"))
        x <- read_matrix("counts.tsv")
        d <- edgeR::calcNormFactors(edgeR::DGEList(x,samples=m))
        f <- ~ study_arm + study_week + study_arm:study_week + (1|PID)
        v <- voomWithDreamWeights(d,f,m,span=.8,plot=FALSE,save.plot=TRUE,quiet=TRUE,BPPARAM=SerialParam())
        fit <- dream(v,f,m,quiet=TRUE,BPPARAM=SerialParam())
        for (k in c("study_armX","study_armX:study_week")) {
            tt <- topTable(fit,coef=k,adjust.method="BH",number=Inf)
            saveRDS(tt,file.path(root,paste0("ref-",gsub(":","_",k),".rds")))
        }
        saveRDS(v$weights,file.path(root,"ref-weights.rds"))
    } else {
        stopifnot(as.character(packageVersion("variancePartition"))=="1.33.11")
        x <- read_matrix("vst.tsv")
        v <- fitExtractVarPartModel(x,~log2(age_at_sampling+1),m,BPPARAM=SerialParam())
        saveRDS(v,file.path(root,"direct-single.rds"))
        xm <- read_matrix("vst96.tsv")
        v <- fitExtractVarPartModel(xm,~study_week+(1|PID),m,BPPARAM=SerialParam())
        saveRDS(v,file.path(root,"direct-mixed.rds"))
        obj <- new("EList",list(E=xm,weights=read_matrix("weights.tsv")))
        v <- fitExtractVarPartModel(obj,~log2(age_at_sampling+1),m,BPPARAM=SerialParam())
        saveRDS(v,file.path(root,"direct-weighted.rds"))
    }
} else if (stage=="compare") {
    read_result <- function(d,f) read.delim(file.path(root,d,"results",f),check.names=FALSE)
    m <- read.delim(file.path(root,"samples.tsv"))
    refs <- function(f) readRDS(file.path(root,f))
    err <- function(x,y) {
        stopifnot(identical(dim(x),dim(y)),identical(unname(is.na(x)),unname(is.na(y))))
        max(abs(unname(x)-unname(y)),na.rm=TRUE)
    }
    q <- list(samples=nrow(m),participants=length(unique(m$PID)),visits=sort(unique(m$study_week)))
    for (pair in list(c("native","single"),c("fractions","mixed"),c("weighted","weighted"))) {
        w <- read_result(pair[1],"fractions.tsv"); ref <- as.data.frame(refs(paste0("direct-",pair[2],".rds")))
        stopifnot(identical(w$feature,rownames(ref)))
        if (pair[1]=="native") {
            stopifnot(all(w$n==nrow(m)),identical(names(ref),c("log2(age_at_sampling + 1)","Residuals")))
            y <- as.matrix(w[,c("predictor_fraction","Residuals")])
        } else {
            stopifnot(identical(names(w)[-1],names(ref))); y <- as.matrix(w[,-1])
        }
        difference <- err(y,as.matrix(ref))
        stopifnot(difference<1e-11)
        q[[pair[1]]] <- list(features=nrow(y),terms=names(ref),fraction_cells=length(y),max_absolute_difference=difference)
    }
    coef <- read_result("dream","coefficients.tsv")
    q$dream <- list()
    for (k in c("study_armX","study_armX:study_week")) {
        ref <- refs(paste0("ref-",gsub(":","_",k),".rds"))
        z <- coef[coef$coefficient==k,]
        stopifnot(setequal(z$feature,rownames(ref)),identical(names(z)[-(1:2)],names(ref)))
        y <- as.matrix(z[match(rownames(ref),z$feature),names(ref)])
        delta <- err(y,as.matrix(ref));stopifnot(delta<1e-10)
        q$dream[[k]] <- list(features=nrow(z),fields=names(ref),cells=length(y),max_absolute_difference=delta)
    }
    w <- read_result("dream","weights.tsv"); x <- read_matrix("counts.tsv")
    stopifnot(identical(w$feature,rownames(x)),identical(names(w)[-1],colnames(x)))
    delta <- err(as.matrix(w[,-1]),refs("ref-weights.rds"))
    stopifnot(delta<1e-10);q$voom_weights <- list(cells=nrow(w)*(ncol(w)-1),max_absolute_difference=delta)
    # Read published gene-level fractions from both the complete donor cohorts and all subclasses.
    v <- data.table::fread(cmd="tar -xzOf atlas-data3.tar.gz VarPart_4groups_allcov_allgenes_combined.csv",nThread=2)
    terms <- setdiff(names(v),c(names(v)[1],"assay","gene","AGE_group"))
    sums <- rowSums(as.matrix(v[,..terms]),na.rm=TRUE)
    g <- v[,list(rows=.N,mean_age_fraction=mean(scaled_age)),by=.(AGE_group,assay)]
    by_age <- g[,list(subclasses=.N,rows=sum(rows),equal_subclass_mean=mean(mean_age_fraction),
                      pooled_mean=weighted.mean(mean_age_fraction,rows)),by=AGE_group]
    q$cortex_expression <- list(rows=nrow(v),subclass_age_cells=nrow(g),genes=length(unique(v$gene)),
                                 maximum_fraction_sum_error=max(abs(sums-1)),groups=as.data.frame(by_age))
    q$cortex_composition_rows <- sapply(paste0("S3",LETTERS[1:5]),function(s) nrow(readxl::read_excel("atlas-composition.xlsx",s,skip=1)))
    tbl <- as.data.frame(suppressMessages(readxl::read_excel("mdcf-tables.xlsx","Table 4",col_names=FALSE)))
    q$published_MAG <- list()
    for (item in list(list("treatment",6:842),list("interaction",849:1685))) {
        rows <- tbl[item[[2]],];id <- rows[[2]]
        stopifnot(!anyDuplicated(id),all(grepl("^Bg[0-9]+$",id)))
        prob <- as.numeric(rows[[8]]); bh <- as.numeric(rows[[9]])
        delta <- max(abs(p.adjust(prob,"BH")-bh))
        q$published_MAG[[item[[1]]]] <- list(rows=length(id),nominal_p_lt_005=sum(prob<.05),adjusted_p_lt_005=sum(bh<.05),
                                            max_BH_difference=delta)
    }
    jsonlite::write_json(q,"comparison.json",auto_unbox=TRUE,pretty=TRUE,digits=16)
} else stop("Choose prepare, direct-fractions, direct-dream or compare.")
