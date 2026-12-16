# SPDX-License-Identifier: GPL-3.0-or-later
# The independent package call uses the two in-memory matrices before TSV conversion.
set.seed(109)
n=550L
barcode=sprintf("B%03d", sample(seq_len(n)))
make=function(m, scale) {
 profile=1/(1:m)
 totals=round(c(runif(30,1,4),rlnorm(400,3.2,.25),rlnorm(70,4.6,.25),rlnorm(50,6.8,.5))*scale)
 vals=sapply(1:n,function(i)rmultinom(1,totals[i],if(i>465) rev(profile) else profile)[,1])
 colnames(vals)=barcode
 rownames(vals)=sprintf("f%02d",1:m)
 Matrix::Matrix(vals,sparse=TRUE)
}
rna=make(32,1)
atac=make(50,1.25)
atac=atac[,n:1]
pdf(NULL)
set.seed(872)
ans=EmptyDropsMultiome::emptydrops_multiome(count_matrix_rna=rna,count_matrix_atac=atac,
    seed=872,niter_rna=512,niter_atac=512,verbose=FALSE)
dev.off()
write_tsv=function(x, path) write.table(x,path,quote=FALSE,sep="\t",row.names=FALSE)
export_counts=function(x,path) {
    index=which(as.matrix(x)!=0 | col(as.matrix(x))==1,arr.ind=TRUE)
    write_tsv(data.frame(barcode=colnames(x)[index[,2]],feature=rownames(x)[index[,1]],
                         count=as.matrix(x)[index]),path)
}
export_counts(rna,"rna.tsv")
export_counts(atac,"atac.tsv")
tab=as.data.frame(ans)
tab$called=ans$FDR_multi<0.05
write_tsv(tab,"reference.tsv")
meta=unlist(S4Vectors::metadata(ans))
write_tsv(data.frame(parameter=names(meta),value=meta),"metadata.tsv")
print(table(tab$called))
