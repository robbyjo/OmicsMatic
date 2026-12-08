# Reconstruct the released Morrison et al. input on the HapMap3 LD-score axis.
# All four Zenodo 3351659 files share the same harmonized reference/alternate labels.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args)==1)
root <- normalizePath(args[1])
out <- file.path(root,"prepared")
dir.create(out,showWarnings=FALSE)
setDTthreads(2L)
read_gz <- function(path,cols){
    fread(cmd=paste("gzip -dc",shQuote(path)),select=cols,showProgress=FALSE)
}
ld <- rbindlist(lapply(1:22,function(i)
    read_gz(file.path(root,"ld",paste0(i,".l2.ldscore.gz")),c("CHR","BP","SNP","L2"))))
stopifnot(!anyDuplicated(ld$SNP))
setorder(ld,CHR,BP)
read_trait <- function(name){
    infile <- file.path(root,"refs",paste0(name,"_summary_statistics.tsv.gz"))
    x <- read_gz(infile,c("snp","ref_allele","alt_allele","beta_hat","se","chrom","pos"))
    n <- nrow(x)
    x <- x[snp %chin% ld$SNP]
    nhm <- nrow(x)
    dup <- x$snp[duplicated(x$snp)]
    x <- x[!snp %chin% dup & is.finite(beta_hat) & is.finite(se) & se>0]
    # Matching the two studies on A/C or A/G after strand complementation and flipping
    # the effect on both axes. Palindromic and non-SNV alleles have no canonical class.
    canonical <- c(AC="C",CA="C",TG="C",GT="C",AG="G",GA="G",TC="G",CT="G")
    x[, A2 := unname(canonical[paste0(alt_allele,ref_allele)])]
    x <- x[!is.na(A2)]
    x[, Z := fifelse(alt_allele %chin% c("A","T"),beta_hat/se,-beta_hat/se)]
    setnames(x,"snp","SNP")
    list(x=x[,.(SNP,A2,Z,chrom,pos)],counts=data.table(trait=name,source_rows=n,ld_axis_rows=nhm,
        duplicated_ids=length(unique(dup)),allele_qc=nrow(x)))
}
cad <- read_trait("vanderHarst_cad")
census <- list(cad$counts)
pairs <- list()
for (lipid in c("ldl","hdl","tg")){
    x <- read_trait(paste0("glg_",lipid));census[[lipid]] <- x$counts
    pair <- merge(x$x,cad$x,by=c("SNP","A2"),suffixes=c("1","2"))
    m <- merge(ld,pair,by="SNP",sort=FALSE)
    setorder(m,CHR,BP)
    stopifnot(all(is.finite(m$Z1)),all(is.finite(m$Z2)),!anyDuplicated(m$SNP))
    bad_pos <- m[,sum(CHR!=chrom1|CHR!=chrom2|BP!=pos1|BP!=pos2)]
    mhc <- m[,CHR==6 & BP>=25000000 & BP<=34000000]
    pairs[[lipid]] <- data.table(trait=lipid,snps=nrow(m),discordant_positions=bad_pos,
        mhc_25_34mb=sum(mhc),chromosomes=uniqueN(m$CHR))
    cols <- c("CHR","BP","SNP","L2","Z1","Z2")
    for (flip in c(FALSE,TRUE)){
        ordered <- if(flip)c(cols[1:4],"Z2","Z1") else cols
        table <- m[,..ordered];setnames(table,cols)
        name <- if(flip)paste("cad",lipid,sep="-") else paste(lipid,"cad",sep="-")
        fwrite(table,file.path(out,paste0(name,".tsv.gz")),sep="\t",compress="gzip",nThread=2)
    }
    # MHC sensitivity is prespecified for the first pair only; the independent paper's
    # released lcv.R does not specify an additional interval exclusion.
    if (lipid=="ldl") fwrite(m[!mhc,..cols],file.path(out,"ldl-cad-no-mhc.tsv.gz"),sep="\t",compress="gzip")
}
fwrite(rbindlist(census),file.path(out,"source-census.tsv"),sep="\t")
fwrite(rbindlist(pairs),file.path(out,"pair-census.tsv"),sep="\t")
