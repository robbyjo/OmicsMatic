#!/usr/bin/env Rscript
# Build P036's original hierarchy from the full published SBS ledger; use an explicit short chain for verification.
args_local <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args_local)==5, requireNamespace('hdp',quietly=TRUE))
library(hdp)
work <- normalizePath(args_local[1]); script <- normalizePath(args_local[2]); prior <- normalizePath(args_local[3]); layer <- normalizePath(args_local[4]); out <- args_local[5]
stopifnot(dir.create(out,mode='0700',recursive=FALSE));out<-normalizePath(out)
hash <- function(f) strsplit(system2('sha256sum',f,stdout=TRUE),' ',fixed=TRUE)[[1]][1]
stopifnot(hash(script)=='c0b8b9176b5a774430eeb1a70dbf544e653fb481e71350de6de622eb752eabe9',
          hash(prior)=='100f751b2ea81d23d10fa4b8f8bd8f72c0e03f29a145aa04fdc82e08116678b2',
          hash(layer)=='004f3cc288d995b558f84eeea51d4fc24e0a8389da8a5b0df34bab30089d5e84')
obs <- read.delim(gzfile(file.path(work,'reported.tsv.gz')),colClasses=c('character','character',rep('NULL',16)),stringsAsFactors=FALSE)
counts <- table(obs$category,obs$sample);stopifnot(sum(counts)==157429,nrow(counts)==96)
write.table(unclass(counts),file.path(out,'counts.tsv'),sep='\t',quote=FALSE,col.names=NA)
stopifnot(file.copy(prior,file.path(out,'COSMIC_v3.4_SBS_GRCh38.nanos.txt')))
setwd(out);env<-new.env(parent=.GlobalEnv)
env$commandArgs<-function(trailingOnly=FALSE)c('1',file.path(out,'counts.tsv'),out,'SNV',layer)
# The paper does not specify the RNG state used when hdp_prior_init activates frozen nodes.
set.seed(1L,kind='Mersenne-Twister',normal.kind='Inversion')
expressions <- parse(script);boundary<-which(vapply(expressions,function(e) is.call(e) && identical(e[[2]],as.name('ttype_activated')),logical(1)))
stopifnot(length(boundary)==1)
for (i in seq_len(boundary-1)) eval(expressions[[i]],env)
state<-env$ttype_prior;saveRDS(state,'reconstructed-state.rds')
for(i in seq_len(env$nps)) stopifnot(all(tabulate(dp(state)[[1+i]]@datass,96)==round(env$prior_sigs[,i]*env$prior_c)))
nodes<-c('root',paste0('frozen_',env$wanted_sigs),'global',paste0('tissue_',unique(env$treeLayer_df$tissue)),paste0('patient_',unique(env$treeLayer_df$patient)),env$treeLayer_df$sample)
stopifnot(length(nodes)==numdp(state),!anyDuplicated(nodes))
writeLines(c('node',nodes),'nodes.tsv');writeLines(c('category',env$order),'categories.tsv')
seeds<-c(666L,1332L);write.table(data.frame(chain=c('1','2'),activation_seed=seeds,sampling_seed=seeds),'chains.tsv',sep='\t',row.names=FALSE,quote=FALSE)
active<-(1+env$nps+1)+0:env$nLayers
stopifnot(identical(as.integer(active),which(dpstate(state)==0)),env$nps+env$ninitial_clust==33)
chains<-lapply(seeds,function(s)hdp_posterior(dp_activate(state,dpindex=active,initcc=33,seed=s),burnin=3L,n=4L,space=2L,cpiter=3L,seed=s,verbosity=0))
saveRDS(chains,'direct-chains.rds')
info<-data.frame(source_SBS=sum(counts),modeled_SBS=sum(env$samples),samples=env$nsamples,patients=length(unique(env$treeLayer_df$patient)),tissues=length(unique(env$treeLayer_df$tissue)),nodes=length(nodes),activated_nodes=length(active),frozen_prior_nodes=env$nps,pseudocount_weight=env$prior_c,initcc=33,prior_seed=1,burnin=3,space=2,draws_per_chain=4,cpiter=3,chains=2)
write.table(info,'study-design.tsv',sep='\t',quote=FALSE,row.names=FALSE)
