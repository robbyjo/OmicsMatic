# Independent R reference using base R's distribution functions and multiple-test adjustment.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
assoc <- read.table(args[1],header=FALSE,stringsAsFactors=FALSE,comment.char="",quote="")
stopifnot(ncol(assoc)==16L)
weights <- read.delim(args[2],check.names=FALSE)
dest <- args[3]
dir.create(dest)
options(digits=17)
write <- function(df,file) write.table(df,file=file.path(dest,file),quote=FALSE,sep="\t",row.names=FALSE,na="NA")
comparisons <- lapply(c(0,0.1,0.5),function(theta) {
    b <- assoc[[13]]
    se <- assoc[[15]]
    good <- is.finite(b) & is.finite(se) & se>0 & assoc[[16]]==1
    capped <- literal <- ordinary <- rep(NA_real_,nrow(assoc))
    # Love et al. 2014 greaterAbs (Bioconductor release 3.18), and the AJHG printed equation.
    beyond <- 2*pnorm((abs(b[good])-theta)/se[good],lower.tail=FALSE)
    ordinary[good] <- 2*pnorm(abs(b[good])/se[good],lower.tail=FALSE)
    capped[good] <- pmin(1,beyond)
    literal[good] <- pmax(1,beyond)
    data.frame(input_row=seq_len(nrow(assoc)),junction=assoc[[1]],variant=assoc[[8]],threshold=theta,
               zero_null_wald_p=ordinary,love2014_p=capped,ajhg_printed_expression=literal)
})
write(do.call(rbind,comparisons),"threshold-reference.tsv")
weights$bh_q <- ave(weights$sgene_p,weights$lambda,FUN=function(x) p.adjust(x,method="BH"))
write(weights,"weighted-fdr-reference.tsv")
