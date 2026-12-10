# Load the pinned original in its source directory, then compare its direct calls to the packaged driver.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L,dir.create(args[3]))
source("Apex2R.r"); source("cond_p.R"); options(assumeMissingCovZero=FALSE,digits=17)
s <- read.delim(args[1],colClasses="character"); leads <- read.delim(args[2],colClasses="character")
meta <- do.call(metaSumStats$new,as.list(setNames(s$prefix,s$study)))
for(gene in unique(leads$gene)){
    variants <- leads$variant[leads$gene==gene]
    obj <- meta$getSuffStats(gene,include_single_studies=TRUE)
    for(name in c("meta",names(obj$studies))){
        x <- if(name=="meta") obj else obj$studies[[name]]
        prefix <- file.path(args[3],paste0("full-",gene,"-",name))
        write.table(x$XtX,paste0(prefix,"-XtX.tsv"),sep="\t",quote=FALSE,col.names=NA)
        write.table(data.frame(variant=rownames(x$XtX),Xty=x$Xty),paste0(prefix,"-Xty.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
        scalars <- x[vapply(x,function(y)is.atomic(y) && length(y)==1L,logical(1))]
        write.table(as.data.frame(scalars),paste0(prefix,"-scalars.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
    }
    for(model in c("homogeneous","heterogeneous")){
        runs <- loop_gene(gene=gene,c_list=variants,heter=(model=="heterogeneous"),meta=meta)
        # For these public SNPs the make.unique suffix from R rbind follows the final ALT allele.
        id <- rownames(runs); v <- sub("(?<=[ACGT])[0-9]+$","",id,perl=TRUE)
        if(!all(v %in% rownames(obj$XtX)))stop("Failed to resolve original SNP label")
        data <- data.frame(gene=gene,held_out=runs$not_c,variant=v,upstream_rowname=id,
            U=runs$U_star,V=runs$V_star,S=runs$S_star,beta=runs$beta_star,se=runs$se_star,df=runs$df_star,pvalue=runs$pval)
        output <- file.path(args[3],paste0(model,".tsv"))
        append <- file.exists(output)
        write.table(data,output,sep="\t",quote=FALSE,row.names=FALSE,append=append,col.names=!append)
    }
}
