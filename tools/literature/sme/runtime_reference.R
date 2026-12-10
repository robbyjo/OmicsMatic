# SPDX-License-Identifier: GPL-3.0-or-later
# First argument selects one genuine installed package; the rest are ordinary published SME inputs.
a <- commandArgs(trailingOnly=TRUE)
name <- if(a[1]=="0.0.1") "sme" else "smer"
stopifnot(as.character(packageVersion(name))==a[1])
fit <- getExportedValue(name,"sme")(plink_file=a[2],pheno_file=a[3],mask_file=a[4],
         gxg_indices=as.integer(strsplit(a[5],",",fixed=TRUE)[[1]]),n_randvecs=as.integer(a[6]),
         n_blocks=as.integer(a[7]),n_threads=1L,rand_seed=as.integer(a[8]),chunk_size=as.integer(a[9]),
         gxg_h5_group=a[10],ld_h5_group=a[11])
options(digits=17)
encode <- function(x,n) write.table(x,file.path(a[12],n),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
encode(fit$summary,"results.tsv")
comp <- as.data.frame(merge(merge(fit$vc_estimate,fit$vc_se,by=c("id","component")),fit$pve,by=c("id","component")))
names(comp)[names(comp)=="vc_estimate"] <- "vc"
names(comp)[names(comp)=="vc_se"] <- "se"
all_p <- tidyr::pivot_longer(fit$p,cols=c("grm","gxg","error"),names_to="component",values_to="p")
comp <- merge(comp,all_p,by=c("id","component"))
encode(comp[,c("id","component","vc","se","pve","p")],"components.tsv")
