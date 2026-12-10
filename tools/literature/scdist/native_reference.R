# Authentic scDist 1.1.5 model and high-draw distributional oracles.
out <- commandArgs(TRUE)[1]; stopifnot(dir.exists(out),packageVersion("scDist")=="1.1.5",packageVersion("ashr")=="2.2.63")
options(digits=17)
saveTab <- function(x,f) write.table(x,file.path(out,f),quote=FALSE,row.names=FALSE,sep="\t")
set.seed(58419)
md <- expand.grid(rep=1:8,group=c("A","B"),donor=paste0("d",1:10))
x <- matrix(rnorm(42*160),42,160)+matrix(rnorm(420,sd=.45),42,10)[,as.integer(md$donor)]
x[1:12,md$group=="B"] <- x[1:12,md$group=="B"]+seq(.12,.95,length.out=12)
rownames(x) <- paste0("G",1:42); colnames(x) <- rownames(md) <- paste0("cell",1:160)
md$cluster <- "mixed"
fit <- function(x,m,re) {
  set.seed(9187); scDist::scDist(x,m,"group",random.effects=re,clusters="cluster",d=6)
}
m <- fit(x,md,"donor")
g <- factor(rep(c("A","B"),each=40))
x <- residuals(lm(matrix(rnorm(400),80,5)~g)) + model.matrix(~g)[,2] %o% c(.01,-.01,.03,.01,-.02)
quiet <- scDist:::pcDiff(list(x=x,sdev=apply(x,2,sd)),data.frame(g,y=0),y~g,y~1,5,FALSE,FALSE)
quiet$loadings <- diag(5); rownames(quiet$loadings) <- paste0("F",1:5); quiet$beta.hat <- quiet$loadings %*% quiet$beta
data("pbmc_small",package="SeuratObject",envir=environment())
pb <- as.matrix(SeuratObject::GetAssayData(pbmc_small,assay="RNA",layer="data"))
id <- as.character(SeuratObject::Idents(pbmc_small))
stopifnot(dim(pb)==c(230,80),length(unique(id))>=2)
md <- data.frame(group=factor(ifelse(id==sort(unique(id))[1],"A","B")),cluster="PBMC",row.names=colnames(pb))
pbfit <- fit(pb,md,character())
# Tag 1.1.5 retains the feature names separately from the unlabelled irlba loading matrix.
rownames(m$vals[[1]]$loadings) <- m$gene.names
rownames(pbfit$vals[[1]]$loadings) <- pbfit$gene.names
fits <- c(m$vals,pbfit$vals,list(null=quiet))
components <- loadings <- genes <- results <- priors <- list()
fout <- file(file.path(out,"posterior.f64"),"wb")
set.seed(23051)
for (cl in names(fits)) {
 v <- fits[[cl]]; n <- length(v$beta); pc <- seq_len(n); U <- v$loadings
 components[[cl]] <- data.frame(cluster=cl,pc,beta=v$beta,se=v$beta_sd,df=v$dfs)
 loadings[[cl]] <- data.frame(cluster=cl,gene=rep(rownames(U),n),pc=rep(pc,each=nrow(U)),loading=c(U))
 genes[[cl]] <- data.frame(cluster=cl,gene=rownames(U),effect=c(v$beta.hat))
 a <- ashr::ash(v$beta,v$beta_sd); g <- ashr::get_fitted_g(a)
 priors[[cl]] <- data.frame(cluster=cl,weight=g$pi,a=g$a,b=g$b)
 z <- ashr::get_post_sample(a,100000L)
 writeBin(sort(sqrt(rowSums(z^2))),fout,size=8,endian="little")
 f <- sapply(v$dfs,function(df) rf(400000L,1,df)); wmax <- max((v$beta/v$beta_sd)^2)
 results[[cl]] <- data.frame(cluster=cl,pcs=n,cells=nrow(v$data),D.hat=v$D.hat,D.se=v$D.se,W=v$W,W.max=wmax,
   median=v$D.post.med,lower=v$D.post.lb,upper=v$D.post.ub,p.sum=v$p.sum,p.max=v$p.max,
   p.sum.large=(1+sum(rowSums(f)>v$W))/400001,p.max.large=(1+sum(apply(f,1,max)>wmax))/400001)
}
close(fout)
for (key in c("components","loadings","genes","results","priors")) saveTab(do.call(rbind,get(key)),paste0(key,".tsv"))
writeLines(c(R.version.string,as.character(packageVersion("scDist")),as.character(packageVersion("ashr")),as.character(packageVersion("SeuratObject"))),file.path(out,"versions.txt"))

# Use the actual tagged plot builder. The table precedes jitter and label collision layout.
rankdir <- file.path(out,"ranks");dir.create(rankdir)
for(nm in c("pbmc-default","pbmc-caption-three","ties","overlap","short","zero","recycled")) {
 z <- if(startsWith(nm,"pbmc")) pbfit$vals[[1]]$beta.hat[,1] else c(-4,-4,-1,-0,0,2,2,4)
 if(nm=="short") z <- z[c(1,4,8)]
 names(z) <- if(startsWith(nm,"pbmc")) rownames(pbfit$vals[[1]]$loadings) else paste0("g",seq_along(z))
 nam <- if(nm=="recycled") c("L-A","L-B","L-C") else names(z)
 n <- switch(nm,"pbmc-default"=5L,"pbmc-caption-three"=3L,"ties"=2L,"overlap"=5L,"short"=5L,"zero"=0L,"recycled"=3L)
 sample <- list(vals=list(A=list(loadings=matrix(0,length(z),1),beta.hat=matrix(z,ncol=1),
                     data=data.frame(group=factor(c("Reference","Test"),levels=c("Reference","Test"))))),gene.names=nam)
 pp <- if(nm=="pbmc-default") scDist::distGenes(sample,"A") else scDist::distGenes(sample,"A",num_genes=n)
 raw <- pp$data; layers <- ggplot2::ggplot_build(pp)$data
 dest <- file.path(rankdir,nm);dir.create(dest)
 writeT <- function(df,fn) write.table(df,file.path(dest,fn),sep="\t",quote=FALSE,row.names=FALSE)
 writeT(data.frame(cluster="A",gene=names(z),beta.hat=z),"genes.tsv")
 writeT(data.frame(gene=nam),"names.tsv")
 writeT(data.frame(cluster="A",gene=names(z),beta.hat=raw$value,ascending_rank=match(seq_along(z),order(z)),
                   descending_rank=match(seq_along(z),order(z,decreasing=TRUE)),color=raw$color,label=raw$label),"reference.tsv")
 writeT(do.call(rbind,lapply(3:4,function(k) layers[[k]][,c("label","x","y","hjust")])),"annotations.tsv")
 writeLines(as.character(n),file.path(dest,"n.txt"))
}
