# Compare original worker outputs, score equations, set merges and p-values on public genotypes.
args <- commandArgs(TRUE)
d <- normalizePath(args[1]); .libPaths(c(file.path(normalizePath(args[2]),"library"),.libPaths()))
setwd(d)
suppressPackageStartupMessages({library(SeqArray);library(Matrix);library(MetaSTAAR);library(STAAR)})
read <- function(p) read.delim(p,check.names=FALSE,stringsAsFactors=FALSE)
equal <- function(a,b,tol=1e-11) stopifnot(isTRUE(all.equal(unname(as.matrix(a)),unname(as.matrix(b)),tolerance=tol,check.attributes=FALSE)))
load.one <- function(p) { env <- new.env(); nm <- load(p,env); stopifnot(length(nm)==1);env[[nm]] }
gds <- seqOpen(readLines("gds-path.txt"))
p <- seqGetData(gds,"position"); v <- seqGetData(gds,"variant.id");chr <- seqGetData(gds,"chromosome")
seqSetFilter(gds,variant.id=v[chr=="22" & p>=2e7 & p<=208e5],verbose=FALSE)
G <- seqGetData(gds,"$dosage"); ids <- as.character(seqGetData(gds,"sample.id"))
info <- data.frame(chr=22,pos=seqGetData(gds,"position"),ref=seqGetData(gds,"$ref"),alt=seqGetData(gds,"$alt"))
seqClose(gds)
fields <- c("chr","pos","ref","alt")
key <- function(df) do.call(paste,c(unname(as.list(df[fields])),sep=":"))
score.count <- 0L;cov.count <- 0L; independent <- 0; max.score <- 0;max.var <- 0
dir.create("direct",showWarnings=FALSE)
for (mode in c("quant","binary","related")) {
    trait <- if (mode=="binary") "B" else "Q"
    count <- if (mode=="related") 1 else 3
    for (h in seq_len(count)) {
        sample <- read(paste0(mode,h,".tsv"))
        rows <- which(ids %in% sample$sample);sample <- sample[match(ids[rows],sample$sample),]
        mat <- G[rows,,drop=FALSE]
        fam <- if (mode=="binary") binomial() else gaussian()
        if(mode=="related") {
            K <- readMM("kinship.mtx");k <- readLines("kinship-ids.txt");dimnames(K)<-list(k,k)
            K <- as(K[sample$sample,sample$sample],"CsparseMatrix")
            null <- fit_null_glmmkin(phenotype~x,sample,kins=K,id="sample",family=fam)
            related.tau <- as.numeric(null$theta)
            stopifnot(length(related.tau)==2,all(related.tau>0))
            source.dir <- "worker-related/results"
        } else {
            null <- fit_null_glm(phenotype~x,sample,family=fam)
            source.dir <- sprintf("worker-%s-%s/results",mode,h)
        }
        reference <- file.path("direct",paste0(mode,h))
        dir.create(reference,showWarnings=FALSE)
        scores <- read(file.path(source.dir,"scores.tsv"))
        dosage <- mat[,match(key(scores),key(info)),drop=FALSE]
        ac <- colSums(2-dosage);stopifnot(all(ac==scores$alt_AC))
        if (mode!="related") {
            flip <- colMeans(dosage)>1
            dosage[,flip] <- 2-dosage[,flip]
            original.glm <- glm(phenotype~x,data=sample,family=fam)
            disp <- summary(original.glm)$dispersion
            W <- if(mode=="binary") original.glm$weights else rep(1/disp,length(rows))
            X <- model.matrix(original.glm)
            adjust <- crossprod(dosage,W*X)
            V <- colSums(dosage*(W*dosage))-rowSums((adjust %*% solve(crossprod(X,W*X)))*adjust)
            U <- drop(crossprod(dosage,(sample$phenotype-fitted(original.glm))/disp))
            max.score <- max(max.score,abs(U-scores$U));max.var <- max(max.var,abs(V-scores$V))
            independent <- independent+length(V)
        }
        for (seg in 40:42) {
            mid <- seg*5e5
            i <- info$pos>mid-5e5 & info$pos<=mid
            j <- info$pos>mid-5e5 & info$pos<=mid+5e5
            suffix <- paste0(trait,".C",h,".chr22.segment",seg,".Rdata")
            score.name <- paste0("summary.stat.",suffix);cov.name <- paste0("GTSinvG.rare.",suffix)
            actual <- load.one(file.path(source.dir,score.name))
            if(any(i)) {
                summary.stat <- MetaSTAAR_worker_sumstat(mat[,i,drop=FALSE],null,info[i,],qc_label=rep("PASS",sum(i)))
                stopifnot(identical(key(summary.stat),key(actual)),identical(names(summary.stat),names(actual)))
                equal(summary.stat[,6:ncol(summary.stat)],actual[,6:ncol(actual)])
            } else {
                stopifnot(nrow(actual)==0)
                summary.stat <- actual
            }
            block <- MetaSTAAR_worker_cov(mat[,j,drop=FALSE],null,0.05,info$pos[j],mid,qc_label=rep("PASS",sum(j)),segment.size=5e5,signif.digits=3)
            target <- load.one(file.path(source.dir,cov.name))
            stopifnot(identical(dim(block),dim(target)),identical(as.matrix(block),as.matrix(target)))
            save(summary.stat,file=file.path(reference,score.name));save(block,file=file.path(reference,cov.name))
            score.count <- score.count+nrow(actual);cov.count <- cov.count+1
        }
    }
}
stopifnot(max.score<1e-9,max.var<1e-9)
comparison <- list()
for (mode in c("quant","binary","unannotated")) {
    fam <- if(mode=="binary") "binary" else "quant"
    tr <- if(mode=="binary") "B" else "Q"
    dirs <- file.path("direct",paste0(fam,1:3))
    target <- paste0("meta-",mode,"/results/")
    sets <- read(if(mode=="unannotated") "unannotated.tsv" else "sets.tsv")
    variants <- read(paste0(target,"variants.tsv"));tests <- read(paste0(target,"tests.tsv"))
    checked.tests <- checked.variants <- 0;max.p <- 0
    for(n in setdiff(unique(sets$set),"one_variant")) {
        wanted <- sets[sets$set==n,]
        merged <- MetaSTAAR_merge_varlist(22,wanted$pos,paste0("C",1:3),rep(364,3),dirs,dirs,
                    rare_maf_cutoff=0.01,cov_maf_cutoff=rep(0.05,3),trait=tr,segment.size=5e5,check_qc_label=TRUE)
        v <- variants[variants$set==n,];stopifnot(identical(key(v),key(merged$info)))
        equal(v$U,merged$U);equal(v$V,diag(merged$cov));equal(v$MAF,merged$info$MAF);equal(v$MAC,merged$info$MAC)
        ann <- if(mode!="unannotated") wanted[match(key(merged$info),key(wanted)),"example_PHRED",drop=FALSE] else NULL
        result <- MetaSTAAR(merged,ann)
        p <- c(result$results_MetaSTAAR_O,result$results_ACAT_O_MS,unlist(result[grep("^results_MetaSTAAR_[SBA]_",names(result))],use.names=FALSE))
        target.tests <- tests[tests$set==n,];stopifnot(length(p)==nrow(target.tests),all(target.tests$variants==result$num_variant),all(target.tests$cMAC==result$cMAC))
        equal(target.tests$p,p); max.p <- max(max.p,abs(target.tests$p-p))
        checked.tests <- checked.tests+length(p);checked.variants <- checked.variants+nrow(v)
    }
    skipped <- read(paste0(target,"sets.tsv"))
    stopifnot(identical(skipped$set[skipped$status!="completed"],"one_variant"))
    comparison[[mode]] <- list(p_values=checked.tests,variant_rows=checked.variants,max_p_difference=max.p)
}
record <- list(software=list(R=as.character(getRversion()),packages=as.list(sapply(
    c("MetaSTAAR","STAAR","GMMAT","SeqArray","Matrix","gdsfmt","GENESIS","Rcpp","RcppArmadillo","dplyr","expm"),
    function(n)as.character(packageVersion(n))))),original_worker_scores=score.count,original_covariance_blocks=cov.count,
    independent_score_variances=independent,max_independent_score_difference=max.score,max_independent_variance_difference=max.var,
    meta_analyses=comparison,related_variance_components=related.tau,cohorts=3,samples=1092,interval_variants=244,synthetic_traits=TRUE)
jsonlite::write_json(record,"runtime-comparison.json",auto_unbox=TRUE,pretty=TRUE,digits=16)
