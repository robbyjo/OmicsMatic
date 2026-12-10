# Literal historical DataFrame extraction and unchanged tximport methods on the public K562 controls.
# Rscript --vanilla study_direct.R ENSDB_SQLITE REFERENCE_DIR NEW_OUTPUT
a<-commandArgs(TRUE); stopifnot(length(a)==3,!dir.exists(a[3]),dir.create(a[3]))
suppressPackageStartupMessages(library(ensembldb));suppressPackageStartupMessages(library(tximport))
stopifnot(as.character(packageVersion("tximport"))=="1.14.2",as.character(packageVersion("ensembldb"))=="2.10.0")
options(digits=17)
edb<-EnsDb(a[1]); Tx<-transcripts(edb,return.type="DataFrame")
map<-as.data.frame(Tx[,c(9,7)])
stopifnot(identical(names(map),c("tx_id_version","gene_id")),nrow(map)==250641)
write_tab<-function(x,path)write.table(x,path,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
write_tab(map,file.path(a[3],"literal-map.tsv"))
stable<-data.frame(transcript=Tx$tx_id,gene=Tx$gene_id);write_tab(stable,file.path(a[3],"stable-map.tsv"))
stopifnot(!anyDuplicated(stable$transcript))
ids<-c("GSM6053295","GSM6053301","GSM6053305")
files<-setNames(file.path(normalizePath(a[2]),paste0(ids,".quant.sf.gz")),ids)
stopifnot(all(file.exists(files)))
mismatch<-tryCatch({tximport(files,type="salmon",tx2gene=stable);""},error=function(e)conditionMessage(e))
stopifnot(nzchar(mismatch));writeLines(mismatch,file.path(a[3],"mismatch.txt"))
for(k in c("gene-exact","transcript-exact","gene-length-exact","gene-stable","gene-length-stable")){
    sel<-if(grepl("stable",k))stable else map
    method<-if(grepl("length",k))"lengthScaledTPM" else "no"
    if(k=="transcript-exact")obj<-tximport(files,type="salmon",txOut=TRUE)
    else obj<-tximport(files,type="salmon",tx2gene=sel,ignoreTxVersion=grepl("stable",k),countsFromAbundance=method)
    root<-file.path(a[3],k);dir.create(root)
    for(field in c("counts","abundance","length")){
        mat<-obj[[field]];stopifnot(ncol(mat)==length(files),identical(colnames(mat),ids),!anyNA(mat))
        write_tab(data.frame(id=rownames(mat),mat,check.names=FALSE),file.path(root,paste0(field,".tsv")))
    }
}
writeLines(c(paste("R",getRversion()),paste("tximport",packageVersion("tximport")),paste("ensembldb",packageVersion("ensembldb")),
 paste("DataFrame columns",paste(names(Tx),collapse=","))),file.path(a[3],"versions.txt"))
