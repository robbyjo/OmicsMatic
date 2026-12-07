# Independent calls to the unmodified ADMIXTOOLS 2.0.0 package.
args <- commandArgs(trailingOnly=TRUE)
work <- normalizePath(args[[1]])
mode <- args[[2]]
cohort <- args[[3]]
group <- args[[4]]
case <- file.path(work, "direct", paste(mode,cohort,group,sep="-"))
dir.create(case, recursive=TRUE, showWarnings=FALSE)
suppressPackageStartupMessages(library(admixtools))
stopifnot(as.character(packageVersion("admixtools"))=="2.0.0")
panel <- file.path(work, "inputs", paste(mode,cohort,sep="-"),group,"panel")
blocks <- f2_from_geno(panel,verbose=FALSE)
saveRDS(blocks,file.path(case,"f2.rds"))
set.seed(101)
if(mode=="adm"){
    sources <- c("Lebanon_IA","Armenia_LBA")
    right <- c("Mbuti","EHG","Kostenki14","Anatolia_N","Italian_North","Villabruna_HG")
    writeLines(sources,file.path(case,"left.txt"))
    writeLines(right,file.path(case,"right.txt"))
    saveRDS(qpadm(blocks,sources,right,target="Armenian",verbose=FALSE),file.path(case,"adm.rds"))
    saveRDS(qpwave(blocks,sources,right,verbose=FALSE),file.path(case,"wave.rds"))
}else{
    edge <- read.delim(file.path(work,"graphs","figure5.tsv"),check.names=FALSE,stringsAsFactors=FALSE)
    saveRDS(qpgraph(blocks,edge,seed=101,numstart=10,return_fstats=TRUE,verbose=FALSE),file.path(case,"graph.rds"))
    if (group=="pooled"){
        base <- read.delim(file.path(work,"graphs","scaffold.tsv"),check.names=FALSE,stringsAsFactors=FALSE)
        saveRDS(qpgraph(blocks,base,seed=101,numstart=10,return_fstats=TRUE,verbose=FALSE),file.path(case,"scaffold.rds"))
    }
}
