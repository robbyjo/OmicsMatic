args<-commandArgs(TRUE);lock.path<-args[1L];edition<-args[2L];unused.archive<-args[3L];out<-args[4L]
library(MungeSumstats);library(jsonlite);library(digest)
source(file.path(dirname(lock.path),"original_guard.R"))
lock<-fromJSON(lock.path,simplifyVector=FALSE);expected<-lock$editions[[edition]]
stopifnot(as.character(getRversion())==expected$r_version,as.character(packageVersion("MungeSumstats"))==edition)
installed<-installed.packages();versions<-as.list(installed[,"Version"]);versions<-versions[order(names(versions))]
stopifnot(identical(versions,expected$packages))
archives<-lapply(expected$archives,function(row){p<-file.path(dirname(lock.path),row$name);stopifnot(identical(unname(digest(p,file=TRUE,algo="sha256",serialize=FALSE)),row$sha256),file.info(p)$size==row$bytes);p})
guard<-original_namespace_guard(archives,out)
source.data<-fromJSON(file.path(dirname(lock.path),"CHAIN-SOURCE.json"),simplifyVector=FALSE)
stopifnot(source.data$archive$sha256==unname(digest(archives$mungesumstats,file=TRUE,algo="sha256",serialize=FALSE)))
for(name in names(source.data$original_extdata)){
 p<-system.file("extdata",name,package="MungeSumstats");wanted<-source.data$original_extdata[[name]]
 stopifnot(nzchar(p),file.info(p)$size==wanted$bytes,unname(digest(p,file=TRUE,algo="sha256",serialize=FALSE))==wanted$sha256)
}
# Force the complete reference packages to load before binding their host closure.
for(build in c("GRCH37","GRCH38"))for(db in c(144,155)){
 snps<-MungeSumstats::load_snp_loc_data(build,dbSNP=db)
 stopifnot(inherits(snps,"SNPlocs"))
}
genomes<-list(BSgenome.Hsapiens.1000genomes.hs37d5::BSgenome.Hsapiens.1000genomes.hs37d5,BSgenome.Hsapiens.NCBI.GRCh38::BSgenome.Hsapiens.NCBI.GRCh38)
stopifnot(all(vapply(genomes,function(x)length(GenomeInfoDb::seqlengths(x))>20L,logical(1))))
maps<-readLines("/proc/self/maps",warn=FALSE);loaded<-sub("^.*?(/.*)$","\\1",maps[grepl("/",maps)]);loaded<-sort(unique(loaded[file.exists(loaded)]))
write_json(list(edition=edition,r_version=as.character(getRversion()),packages=versions,libraries=I(.libPaths()),original_namespace=guard,original_payload_unchanged=TRUE,probe_loaded_files=I(loaded)),file.path(out,"probe.json"),auto_unbox=TRUE,pretty=TRUE)
