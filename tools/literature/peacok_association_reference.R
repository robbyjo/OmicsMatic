# Direct PEACOK 1.0.7 and base R controls on public ALL and R041 published counts.
# Keep the prepared sample table private on the authorized analysis host.
args <- commandArgs(TRUE)
if (length(args) != 3) stop("Usage: Rscript peacok_association_reference.R REFERENCE_DIR NEW_DIR PEACOK_LIBRARY")
ref <- normalizePath(args[1]); out <- args[2]; if (dir.exists(out)) stop("Output exists"); dir.create(out)
.libPaths(c(args[3], .libPaths()))
stopifnot(as.character(packageVersion("PEACOK")) == "1.0.7")
suppressPackageStartupMessages(library(Biobase))
load(file.path(ref,"ALL.rda"))
d <- pData(ALL)
writeTab <- function(z, name) write.table(z,file.path(out,name),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
options(digits=17)
p <- data.frame(sample=seq_len(nrow(d)), age=d$age, expression1000=exprs(ALL)["1000_at",],
                BCR_ABL=as.numeric(d$mol.biol=="BCR/ABL"), t922=as.numeric(d[["t(9;22)"]]),
                t411=as.numeric(d[["t(4;11)"]]), sex_male=as.numeric(d$sex=="M"),
                lineage=substr(as.character(d$BT),1,1), remission=ifelse(is.na(d$remission),NA,as.numeric(d$remission=="CR")))
writeTab(p,"sample.tsv")
quant <- list(); ctab <- list(); targets <- c("BCR_ABL","t922","t411")
for (stratum in c("all",unique(p$lineage))) {
  b <- if(stratum=="all") p else p[p$lineage==stratum,]
  for (g in targets) {
    for (y in c("age","expression1000")) {
      cc <- b["sex_male"]; u <- PEACOK::run.continuous(b[[y]],b[[g]],cc)
      use <- complete.cases(b[,c(y,g,"sex_male")])
      quant[[length(quant)+1L]] <- data.frame(stratum=stratum,genotype=g,phenotype=y,n_fit=sum(use),as.data.frame(u))
    }
    a <- table(factor(b$remission,levels=c(1,0)),factor(b[[g]],levels=c(1,0)))
    ctab[[length(ctab)+1L]] <- data.frame(stratum=stratum,genotype=g,case_carrier=a[1,1],
                               case_noncarrier=a[1,2],control_carrier=a[2,1],control_noncarrier=a[2,2])
  }
}
writeTab(do.call(rbind,quant),"stock-quantitative.tsv")
f <- do.call(rbind,ctab); writeTab(f,"all-counts.tsv")
rcols <- c("case_carrier","case_noncarrier","control_carrier","control_noncarrier")
testCounts <- function(row) {
  z <- fisher.test(matrix(as.numeric(row),nrow=2,byrow=TRUE))
  c(p=z$p.value,conditional_odds=unname(z$estimate),lower=z$conf.int[1],upper=z$conf.int[2])
}
writeTab(cbind(f,as.data.frame(t(apply(f[rcols],1,testCounts)))),"stock-all-fisher.tsv")
books <- c("S4_binary_variant_level","S14_binary_CNV_gene_level","S18_binary_CNVPTV_gene_level")
paper <- do.call(rbind,lapply(books,function(book) {
 z <- read.delim(file.path(ref,paste0(book,".tsv")),check.names=FALSE,stringsAsFactors=FALSE)
 data.frame(sheet=book,source_row=seq_len(nrow(z)),case_carrier=z$TT,case_noncarrier=z$TF,
            control_carrier=z$FT,control_noncarrier=z$FF,published_p=z$pValue,published_or=z$oddsRatio,
            published_lower=if("oddsLCI" %in% names(z)) z$oddsLCI else NA,
            published_upper=if("oddsUCI" %in% names(z)) z$oddsUCI else NA)
}))
writeTab(paper,"r041-counts.tsv")
writeTab(cbind(paper,as.data.frame(t(apply(paper[rcols],1,testCounts)))),"stock-r041-fisher.tsv")
