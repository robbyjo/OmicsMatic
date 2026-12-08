# Export original alternate-oriented and CAUSE A-oriented real summary statistics.
suppressPackageStartupMessages(library(data.table))
arg <- commandArgs(trailingOnly=TRUE); root <- normalizePath(arg[1]);quoted <- length(arg)>1 && arg[2]=="quoted"
out <- file.path(root,if(quoted)"intake-quoted" else "intake")
quoting <- if(quoted)"auto" else FALSE
dir.create(out,showWarnings=FALSE);setDTthreads(2L)
read_gz <- function(path, cols)fread(cmd=paste("gzip -dc",shQuote(path)),select=cols,showProgress=FALSE)
ld <- rbindlist(lapply(1:22,function(chr)read_gz(file.path(root,"ld",paste0(chr,".l2.ldscore.gz")),c("CHR","BP","SNP","L2","MAF"))))
setorder(ld,CHR,BP);fwrite(ld[,.(CHR,BP,SNP,L2)],file.path(out,"ld.tsv.gz"),sep="\t")
for (trait in c("glg_ldl","vanderHarst_cad")){
    x <- read_gz(file.path(root,"refs",paste0(trait,"_summary_statistics.tsv.gz")),c("snp","chrom","pos","ref_allele","alt_allele","beta_hat","se"))
    x <- x[snp %chin% ld$SNP];x[, Z:=beta_hat/se]
    x[!is.finite(Z), Z:=NA_real_]
    y <- x[,.(CHR=chrom,BP=pos,SNP=snp,A1=alt_allele,A2=ref_allele,Z)]
    fwrite(y,file.path(out,paste0(trait,".tsv.gz")),sep="\t",na="NA",quote=quoting)
    if(trait=="vanderHarst_cad"){
        map <- c(AC="C", CA="C", TG="C", GT="C", AG="G", GA="G", TC="G", CT="G")
        y[, other:=unname(map[paste0(A1,A2)])];y <- y[!is.na(other) & is.finite(Z)]
        y[, Z:=fifelse(A1 %chin% c("A","T"),Z,-Z)]
        y[, A1:="A"];y[, A2:=other];y[,other:=NULL]
        fwrite(y,file.path(out,"vanderHarst_cad-cause.tsv.gz"),sep="\t",na="NA",quote=quoting)
    }
}
if(quoted) quit(save="no",status=0)
p <- fread(cmd=paste("gzip -dc",shQuote(file.path(root,"prepared","ldl-cad.tsv.gz"))),showProgress=FALSE)
p <- p[SNP %chin% ld[MAF>=.05 & MAF<=.95,SNP]]
fwrite(p,file.path(root,"prepared","ldl-cad-maf05.tsv.gz"),sep="\t")
