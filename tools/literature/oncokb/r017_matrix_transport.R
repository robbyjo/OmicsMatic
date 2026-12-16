# Treat the released binary MSK-IMPACT468 calls as the input to a matrix-only transport test.
# The invented event descriptions explicitly do not purport to recover original genotypes.
args <- commandArgs(trailingOnly=TRUE);setwd(args[1])
x <- readRDS("released/MSK/MSK-IMPACT468.rds")
ids <- sprintf("ROW_%05d",seq_len(nrow(x$missense)))
features <- sprintf("F_%03d",seq_len(ncol(x$missense)))
dir.create("transport",showWarnings=FALSE)
write_tsv <- function(d,file) write.table(d,file=file,sep="\t",quote=FALSE,row.names=FALSE)
write_tsv(data.frame(gene=features),"transport/genes.tsv")
write_tsv(data.frame(gene=features,mut="Q1"),"transport/catalogue.tsv")
write_tsv(data.frame(SEQ_ASSAY_ID="MSK-IMPACT468",Hugo_Symbol=features),"transport/panels.tsv")
write_tsv(data.frame(SAMPLE_ID=ids,CENTER="MSK",SEQ_ASSAY_ID="MSK-IMPACT468"),"transport/samples.tsv")
rows <- list(data.frame(Tumor_Sample_Barcode=ids,Hugo_Symbol="IGNORED",Variant_Classification="Silent",HGVSp_Short="placeholder"))
for (kind in c("missense","truncating")){
    a <- which(x[[kind]]!=0,arr.ind=TRUE)
    consequence <- if(kind=="missense") "Missense_Mutation" else "Nonsense_Mutation"
    key <- if(kind=="missense") "xxQ1A" else "unmapped"
    rows[[kind]] <- data.frame(Tumor_Sample_Barcode=ids[a[,1]],Hugo_Symbol=features[a[,2]],
                               Variant_Classification=consequence,HGVSp_Short=key)
}
write_tsv(do.call(rbind,rows),"transport/maf.tsv")
if (length(args)==2L) {
    # The source notebook places samples with at least one globally retained hotspot first.
    expected_order <- c(ids[rowSums(x$missense)>0],ids[rowSums(x$missense)==0])
    ret <- list()
    for(k in c("missense","truncating")) {
        z <- read.delim(file.path(args[2],"panel-001",paste0(k,".tsv")),check.names=FALSE)
        stopifnot(identical(as.character(z[[1]]),expected_order),identical(names(z)[-1],features))
        mat <- as.matrix(z[,-1]);expected <- x[[k]][match(z[[1]],ids),,drop=FALSE]
        stopifnot(all(mat==expected))
        ret[[k]] <- list(samples=nrow(mat),genes=ncol(mat),entries=length(mat),
                         positives=sum(mat),mismatches=sum(mat!=expected))
    }
    jsonlite::write_json(list(scope="Anonymized matrix-only transport using invented event keys; original protein and consequence identities are unavailable.",
            synthetic_denominator_rows=length(ids),invented_hotspot_rows=nrow(rows$missense),invented_truncating_rows=nrow(rows$truncating),
            source="Public supplementary data 1, MSK/MSK-IMPACT468.rds",comparisons=ret),
            "transport-comparison.json",auto_unbox=TRUE,pretty=TRUE)
}
