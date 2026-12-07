# Recompute the four enrichment statistics from each original null matrix, then compare full R objects.
args<-commandArgs(TRUE)
if(length(args)!=3L) stop("Supply ORIGINAL_DIR PACKAGED_DIR_OR_DASH JSON_PATH")
cases<-c("vignette","vignette-10k","gc","microglia","astrocytes","human","schizophrenia-level2")
runs<-list()
for(k in cases){
    path<-file.path(args[1],k,"ewce.rds")
    x<-readRDS(path);r<-x$results; b<-x$bootstrap_data; h<-x$hit.cells
    stopifnot(!anyDuplicated(r$CellType),setequal(r$CellType,colnames(b)),identical(names(h),colnames(b)))
    calculated<-t(vapply(r$CellType,function(cell){
        z<-b[,cell];obs<-h[[cell]];mu<-sum(z)/length(z);sigma<-sqrt(sum((z-mu)^2)/(length(z)-1))
        c(p=sum(z>=obs)/length(z),fold_change=obs/mu,sd_from_mean=(obs-mu)/sigma)
    },numeric(3)))
    ord<-order(calculated[,"p"]); n<-length(ord)
    bh<-numeric(n);bh[ord]<-pmin(1,rev(cummin(rev(calculated[ord,"p"]*n/seq_len(n)))))
    delta<-c(apply(abs(as.matrix(r[,c("p","fold_change","sd_from_mean")])-calculated),2L,max),q=max(abs(bh-r$q)))
    stopifnot(all(is.finite(delta)),max(delta)<1e-11)
    gene<-x$gene_data
    record<-list(replicates=nrow(b),cell_types=ncol(b),null_values=length(b),observed_values=length(h),
                 retained_hits=length(unique(gene$gene)),gene_data_rows=nrow(gene),
                 gene_data_columns=names(gene),gene_data_missing_counts=as.list(vapply(gene,function(z)sum(is.na(z)),integer(1))),
                 independent_max_differences=as.list(delta),results=as.data.frame(r,stringsAsFactors=FALSE))
    if(args[2]!="-"){
        y<-readRDS(file.path(args[2],k,"original","ewce.rds"))
        headers<-identical(names(x),names(y))
        full_results<-identical(x$results,y$results)
        full_hits<-identical(x$hit.cells,y$hit.cells)
        full_null<-identical(x$bootstrap_data,y$bootstrap_data)
        full_gene_columns<-identical(names(x$gene_data),names(y$gene_data)) &&
            identical(row.names(x$gene_data),row.names(y$gene_data)) &&
            all(vapply(names(x$gene_data),function(n)identical(x$gene_data[[n]],y$gene_data[[n]]),logical(1)))
        record$packaged<-list(status=if(all(headers,full_results,full_hits,full_null,full_gene_columns))"PASS" else "FAIL",
                    object_fields_identical=headers,result_table_identical=full_results,observed_identical=full_hits,
                    all_bootstrap_values_and_labels_identical=full_null,all_gene_data_columns_and_rows_identical=full_gene_columns)
    }
    runs[[k]]<-record
}
jsonlite::write_json(runs,args[3],pretty=TRUE,auto_unbox=TRUE,digits=16,na="null")
