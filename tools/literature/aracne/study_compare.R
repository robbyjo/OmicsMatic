# Rscript study_compare.R <prepared panel> <original run> <packaged run> <sensitivity run> <new JSON>
args <- commandArgs(TRUE)
stopifnot(length(args)==5, !file.exists(args[5]))
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
panel <- args[1]; direct <- args[2]; packaged <- args[3]; sensitivity <- args[4]
readjson <- function(path) fromJSON(path,simplifyVector=FALSE)
sh <- function(path) strsplit(system2("sha256sum",shQuote(path),stdout=TRUE)," ")[[1]][1]
read.net <- function(path) {
    x <- fread(path,showProgress=FALSE,colClasses=list(character=c("Regulator","Target"),numeric="MI"))
    stopifnot(identical(names(x)[1:3],c("Regulator","Target","MI")),all(x$Regulator!=x$Target),
              !anyDuplicated(x,by=c("Regulator","Target")),all(is.finite(x$MI)),all(x$MI>=0))
    setkey(x,Regulator,Target)
    x
}
orig <- function(n) read.net(file.path(direct,n,if(n=="consensus") "network.txt" else "nobootstrap_network.txt"))
pkg <- function(n) read.net(file.path(packaged,n,"network.tsv"))
sense <- function(source,tag) read.net(file.path(sensitivity,paste(source,tag,sep="-"),
                                         if(source=="direct") "nobootstrap_network.txt" else "network.tsv"))
keycols <- c("Regulator","Target")
compare <- function(a,b) {
    both <- merge(a,b,by=keycols,suffixes=c(".a",".b"))
    ans <- list(reference_edges=nrow(a),comparison_edges=nrow(b),shared_edges=nrow(both),
                comparison_only=nrow(b)-nrow(both),reference_only=nrow(a)-nrow(both),
                max_abs_mi=if(nrow(both)) max(abs(both$MI.a-both$MI.b)) else NULL)
    if ("pvalue.a" %in% names(both)) ans$max_abs_pvalue <- max(abs(both$pvalue.a-both$pvalue.b))
    ans
}
ref <- fread(file.path(panel,"published-edges.tsv"));setnames(ref,c("regulator","target"),keycols)
setkeyv(ref,keycols)
reg <- readLines(file.path(panel,"regulators.txt")); g <- fread(file.path(panel,"expression.tsv"),select=1)[[1]]
universe <- CJ(Regulator=reg,Target=g)[Regulator!=Target]
stopifnot(!anyDuplicated(ref,by=keycols), nrow(ref[!universe,on=keycols])==0L)
ref[,is_published:=TRUE]
evaluate <- function(net) {
    a <- merge(universe,ref[,c(keycols,"is_published"),with=FALSE],by=keycols,all.x=TRUE)
    a[is.na(is_published),is_published:=FALSE]
    a[,returned:=FALSE]
    a[net,on=keycols,returned:=TRUE]
    per <- a[,.(universe=.N,published=sum(is_published),returned=sum(returned),shared=sum(is_published & returned)),by=Regulator]
    # Conditional randomization of predicted targets per regulator. This preserves its prediction degree.
    set.seed(2714)
    null <- Reduce("+",lapply(seq_len(nrow(per)),function(i)
        rhyper(9999L,per$published[i],per$universe[i]-per$published[i],per$returned[i])))
    shared <- sum(per$shared)
    list(possible_pairs=nrow(a),published_edges=sum(per$published),returned_edges=sum(per$returned),
         shared=shared, fraction_of_published=shared/sum(per$published),
         fraction_of_returned=if(sum(per$returned)>0) shared/sum(per$returned) else NULL,
         regulators_with_published_edges=sum(per$published>0),regulators_with_returned_edges=sum(per$returned>0),
         expected_shared_given_returned_degree=sum(per$published/per$universe*per$returned),
         randomization_draws=length(null),randomization_seed=2714,
         randomization_mean=mean(null),randomization_95pct=unname(quantile(null,c(.025,.975))),
         randomization_one_sided_p=(sum(null>=shared)+1)/(length(null)+1))
}
direct0 <- sense("direct","zero-no-dpi"); native0 <- sense("native","zero-no-dpi")
all <- merge(direct0,native0,by=keycols,suffixes=c(".original",".native"))
stopifnot(nrow(all)==nrow(universe),nrow(direct0)==nrow(universe),nrow(native0)==nrow(universe))
all[,published:=FALSE];all[ref,on=keycols,published:=TRUE]
rank.metrics <- function(score,truth){
    n1=sum(truth); n0=sum(!truth)
    auc=(sum(rank(score)[truth])-n1*(n1+1)/2)/(n1*n0)
    # Group equal scores so average precision is independent of sort order within ties.
    v <- data.table(score=score,y=as.integer(truth))[,.(tp=sum(y),n=.N),by=score][order(-score)]
    list(roc_auc=auc,average_precision=sum(v$tp/n1*cumsum(v$tp)/cumsum(v$n)),null_prevalence=n1/length(truth))
}
sm.raw <- sense("direct","moderate-no-dpi"); sm.dpi <- sense("direct","moderate-dpi")
sym <- merge(sm.raw,sm.raw[,.(Regulator=Target,Target=Regulator,reverse=MI)],by=keycols)[Regulator<Target]
candidate.raw <- sense("native","moderate-no-dpi")
candidate.dpi <- sense("native","moderate-dpi")
fits <- list(primary_direct_single=orig("dpi"),primary_direct_consensus=orig("consensus"),
             primary_native_single=pkg("native-dpi"),diagnostic_direct_single=sm.dpi,diagnostic_native_single=candidate.dpi)
paired <- list(original_single_vs_adapter=compare(orig("dpi"),pkg("original-dpi")),
               original_unpruned_vs_adapter=compare(orig("no-dpi"),pkg("original-no-dpi")),
               original_consensus_vs_adapter=compare(orig("consensus"),pkg("original-consensus")),
               primary_original_vs_native=compare(orig("dpi"),pkg("native-dpi")),
               primary_original_unpruned_vs_native=compare(orig("no-dpi"),pkg("native-no-dpi")),
               primary_native_pruning_of_original_candidates=compare(orig("dpi"),pkg("native-prune-original")),
               diagnostic_original_vs_native=compare(sm.dpi,candidate.dpi),
               diagnostic_original_unpruned_vs_native=compare(sm.raw,candidate.raw))
isolated <- file.path(sensitivity,"native-prune-original","network.tsv")
if(file.exists(isolated)) {
    paired$diagnostic_native_pruning_of_original_candidates <- compare(sm.dpi,read.net(isolated))
} else if(file.exists(file.path(sensitivity,"native-prune-original.log"))) {
    paired$diagnostic_native_pruning_of_original_candidates <- list(status="FAIL2",observed=readLines(file.path(sensitivity,"native-prune-original.log")))
}
valid <- paired[c("original_single_vs_adapter","original_unpruned_vs_adapter","original_consensus_vs_adapter")]
stopifnot(all(vapply(valid,function(x)x$reference_only==0 && x$comparison_only==0 && x$max_abs_mi<1e-12,logical(1))),
          paired$original_consensus_vs_adapter$max_abs_pvalue < 1e-12)
ans <- list(status="Original adapter comparisons passed; native AP shows different scores on these inputs.",
     preparation=readjson(file.path(panel,"PREPARATION.json")),original=readjson(file.path(direct,"ORIGINAL.json")),
     packaged=readjson(file.path(packaged,"PACKAGED.json")),comparisons=paired,
     published_regulon_membership=lapply(fits,evaluate),
     diagnostic_absolute_cutoffs_nats=c(0,0.04),diagnostic_raw_original=nrow(sm.raw),diagnostic_raw_native=nrow(candidate.raw),
     diagnostic_zero_cutoff_scores=list(pairs=nrow(all),pearson=cor(all$MI.original,all$MI.native),
          spearman=cor(all$MI.original,all$MI.native,method="spearman"),
          max_abs_diff=max(abs(all$MI.original-all$MI.native)),median_abs_diff=median(abs(all$MI.original-all$MI.native)),
          original_range=range(all$MI.original),native_range=range(all$MI.native),
          original_against_published=rank.metrics(all$MI.original,all$published),
          native_against_published=rank.metrics(all$MI.native,all$published)),
     diagnostic_unpruned_original_reciprocals=list(pairs=nrow(sym),distinct=sum(sym$MI!=sym$reverse),
          max_abs_diff=max(abs(sym$MI-sym$reverse))),
     published_panel_sha256=sh(file.path(panel,"published-edges.tsv")),
     interpretation="Published edge membership is based on the version-2 processed regulon; no raw original MI or bootstrap edge files are deposited. The remaining potential pairs are unlabeled. No individual-patient predictions.")
writeLines(toJSON(ans,auto_unbox=TRUE,pretty=TRUE,digits=16,null="null"),args[5])
