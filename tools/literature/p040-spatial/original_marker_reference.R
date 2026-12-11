# Source-replay control for the two additional P040 marker operations.
# Arguments: original study SPE and an empty output directory.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args)==2L, !dir.exists(args[2]))
dir.create(args[2],recursive=TRUE)
suppressPackageStartupMessages({library(SpatialExperiment);library(mclust)})
spe <- readRDS(args[1])
ids <- as.character(spe$celltype_level2)
dat <- assay(spe,"exprs")
type <- rownames(spe)[which(as.character(rowData(spe)$marker_class)=="type")]
groups <- sort(unique(ids[!is.na(ids)]))
expected <- do.call(rbind,lapply(type,function(marker) {
    do.call(rbind,lapply(groups,function(group) {
        x <- as.numeric(dat[marker,which(ids==group)])
        data.frame(marker=marker,celltype_level2=group,ncells=length(x),mean_exprs=mean(x))
    }))
}))
write.table(expected,file.path(args[2],"group-means.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
# Use the paper's sequential apply and seed. Additional model diagnostics and
# class counts allow independent checking of the selected variance model.
set.seed(220224)
i <- 0L
fits <- apply(dat,1,function(x) {
    i <<- i+1L
    logfile <- file.path(args[2],"fit-progress.tsv")
    cur_model <- tryCatch(Mclust(x,G=2),error=function(e){message(conditionMessage(e));NULL})
    if (is.null(cur_model)) {
        cat(i,rownames(spe)[i],"failed",sep="\t",file=logfile,append=TRUE)
        cat("\n",file=logfile,append=TRUE)
        return(list(marker=rownames(spe)[i],model=NA_character_,components=NA_integer_,bic=NA_real_,log_likelihood=NA_real_,
                    class1_n=0L,class2_n=0L,class1_mean=NA_real_,class2_mean=NA_real_,signal=NA_real_,noise=NA_real_,snr=NA_real_))
    }
    first <- x[cur_model$classification==1L];second <- x[cur_model$classification==2L]
    mean1 <- mean(first);mean2 <- mean(second)
    signal <- ifelse(mean1 > mean2,mean1,mean2)
    noise <- ifelse(mean1 > mean2,mean2,mean1)
    cat(i,rownames(spe)[i],cur_model$modelName,sep="\t",file=logfile,append=TRUE)
    cat("\n",file=logfile,append=TRUE)
    list(marker=rownames(spe)[i],model=cur_model$modelName,components=cur_model$G,
         bic=as.numeric(cur_model$bic),log_likelihood=cur_model$loglik,
         class1_n=length(first),class2_n=length(second),class1_mean=mean1,class2_mean=mean2,
         signal=signal,noise=noise,snr=signal/noise)
},simplify=FALSE)
write.table(do.call(rbind,lapply(fits,as.data.frame)),file.path(args[2],"marker-snr.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
