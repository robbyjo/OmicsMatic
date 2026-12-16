# Synthetic comparison with the original R046 model, using the source package directly.
suppressPackageStartupMessages(library(BayesPrism))
stopifnot(as.character(packageVersion("BayesPrism")) == "2.0")
set.seed(418)
mode <- commandArgs(trailingOnly=TRUE)[1]
stopifnot(mode %in% c("prepared","r046"))
if (mode=="r046") {
    info <- read.delim(system.file("extdata","gencode.v22.broad.category.txt",package="BayesPrism"),header=FALSE)
    g <- unique(info[info[,9]=="protein_coding",8])[1:540]
    n <- 52
} else {
    g <- sprintf("G%04d", 1:540)
    n <- 4
}
cell.state.labels <- rep(c("Epithelial alpha","Epithelial beta","Immune","Stromal"),each=n)
cell.type.labels <- rep(c("Epithelium","Epithelium","Immune","Stromal"),each=n)
profiles <- matrix(4,4,length(g))
for(i in 1:4) profiles[i,((i-1)*135+1):(i*135)] <- 22
cells <- do.call(rbind,lapply(1:4,function(i) matrix(rpois(n*length(g),rep(profiles[i,],n)),n,byrow=TRUE)))
dimnames(cells) <- list(sprintf("C%03d",1:nrow(cells)),g)
mix <- round(100*rbind(c(.45,.4,.1,.05),c(.2,.1,.55,.15),c(.05,.05,.1,.8)) %*% profiles)
dimnames(mix) <- list(c("sample 1","sample 2","sample 3"),g)
# A separately filtered marker, a bulk-only marker and a reference-specific gene.
mix[,1] <- rowSums(mix)/2
colnames(mix)[2] <- "bulk_only"
mix <- mix[,ncol(mix):1]
emit <- function(x,f) write.table(x,f,sep="\t",quote=FALSE,row.names=FALSE)
emit(data.frame(cell_id=rownames(cells),cell_type=cell.type.labels,cell_state=cell.state.labels,cells,check.names=FALSE),"cells.tsv")
emit(data.frame(sample_id=rownames(mix),mix,check.names=FALSE),"bulk.tsv")
ref <- cells
if (mode=="r046") {
    types <- cell.type.labels
    states <- cell.state.labels
    candidate <- cleanup.genes(input=ref,input.type="count.matrix",species="hs",
                              gene.group=c("Rb","Mrp","other_Rb","chrM","MALAT1","chrX","chrY"),
                              exp.cells=5)
    candidate <- select.gene.type(candidate,gene.type="protein_coding")
    stat <- get.exp.stat(sc.dat=ref[,colSums(ref>0)>3,drop=FALSE],
                         cell.type.labels=types,cell.state.labels=states,
                         pseudo.count=0.1,cell.count.cutoff=50,n.cores=1)
    ref <- select.marker(sc.dat=candidate,stat=stat,pval.max=0.05,lfc.min=0.1)
    if (!is.matrix(ref) || ncol(ref)<2) stop("Fewer than two reference markers survived. Review type and state coverage.")
}
myPrism <- new.prism(reference=ref, mixture=mix, input.type="count.matrix", cell.type.labels=cell.type.labels,
                     cell.state.labels=cell.state.labels, key=NULL, outlier.cut=0.01, outlier.fraction=0.1)
emit(data.frame(gene=colnames(ref)),"selected.tsv")
emit(data.frame(gene=colnames(myPrism@mixture)),"retained.tsv")
bp.res <- run.prism(prism=myPrism,n.cores=1)
theta <- get.fraction(bp=bp.res,which.theta="final",state.or.type="type")
theta0 <- get.fraction(bp=bp.res,which.theta="first",state.or.type="state")
emit(data.frame(sample_id=rownames(theta),theta,check.names=FALSE),"expected.tsv")
emit(data.frame(sample_id=rownames(theta0),theta0,check.names=FALSE),"states.tsv")
print(theta)
print(slotNames(myPrism))
print(sessionInfo())
