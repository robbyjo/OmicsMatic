# Original EWCE 1.16.0 study run with an explicit human expression background.
# Run one independent process per gene list, keeping the package's RNG stream single-core.
args <- commandArgs(trailingOnly=TRUE)
if (!(length(args) %in% 6:7)) stop("Usage: Rscript study_original.R RLIB inputs case reps seed new-out [background.txt]")
.libPaths(c(normalizePath(args[1]),.libPaths()))
suppressPackageStartupMessages(library(EWCE))
stopifnot(as.character(packageVersion("EWCE")) == "1.16.0")
folder <- normalizePath(args[2]);case <- args[3];n <- as.integer(args[4]);seed <- as.integer(args[5])
out <- args[6]
if (dir.exists(out)) stop("Use a fresh output directory: ",out)
dir.create(out,recursive=TRUE)
read_matrix <- function(f) as.matrix(read.delim(file.path(folder,f),row.names=1,check.names=FALSE))
cell_counts <- read.delim(file.path(folder,"cell-counts.tsv"),stringsAsFactors=FALSE)
stopifnot(sum(cell_counts$cells)==888263L)
ctd <- list(level1=list(annot=rep(cell_counts$cell_type,cell_counts$cells),mean_exp=read_matrix("mean-expression.tsv"),specificity=read_matrix("specificity.tsv")))
matrix_genes <- readLines(file.path(folder,"background.txt"))
background <- if (length(args)==7L) unique(readLines(args[7])) else matrix_genes
hits <- readLines(file.path(folder,"hits",paste0(case,".txt")))
stopifnot(identical(rownames(ctd[[1]]$specificity),matrix_genes),identical(dimnames(ctd[[1]]$mean_exp),dimnames(ctd[[1]]$specificity)))
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(seed)
tic <- proc.time()
r <- EWCE::bootstrap_enrichment_test(sct_data=ctd,hits=hits,bg=background,genelistSpecies="human",sctSpecies="human",output_species="human",
    reps=n,annotLevel=1,no_cores=1,geneSizeControl=FALSE,controlledCT=NULL,mtc_method="BH",sort_results=FALSE,
    standardise_sct_data=FALSE,standardise_hits=FALSE,store_gene_data=FALSE,verbose=FALSE)
elapsed <- (proc.time()-tic)[["elapsed"]]
stopifnot(nrow(r$bootstrap_data)==n,ncol(r$bootstrap_data)==10,nrow(r$results)==10)
# Encode the stored doubles at 17 significant digits so the complete run can be compared numerically.
write_precise <- function(x,path) {
    y <- as.data.frame(lapply(x,function(col) if (is.double(col)) sprintf("%.17g",col) else col),check.names=FALSE)
    names(y) <- names(x)
    write.table(y,path,sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)
}
write_precise(r$results,file.path(out,"results.tsv"))
bootstrap <- as.data.frame(r$bootstrap_data,check.names=FALSE)
names(bootstrap) <- colnames(ctd[[1]]$specificity)
con <- gzfile(file.path(out,"bootstrap-sums.tsv.gz"),"wt",compression=5)
write_precise(data.frame(replicate=seq_len(n),bootstrap,check.names=FALSE),con)
close(con)
stopifnot(length(r$hit.cells)==10)
write_precise(data.frame(CellType=colnames(ctd[[1]]$specificity),hit_sum=as.numeric(r$hit.cells)),file.path(out,"observed.tsv"))
jsonlite::write_json(list(case=case,reps=n,seed=seed,elapsed_seconds=elapsed,version=as.character(packageVersion("EWCE")),
     requested=length(hits),used=sum(hits %in% intersect(matrix_genes,background)),background=sum(matrix_genes %in% background),R=R.version.string),
     file.path(out,"run.json"),pretty=TRUE,auto_unbox=TRUE,digits=17)
