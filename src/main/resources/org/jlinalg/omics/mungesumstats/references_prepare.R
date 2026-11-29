# Health/cache preparation only, before a NEW private runtime is first bound.
args<-commandArgs(TRUE);out<-args[1L];dir.create(out)
library(MungeSumstats);library(jsonlite)
health<-list()
for(build in c("GRCH37","GRCH38"))for(db in c(144,155)){
 value<-MungeSumstats:::load_ref_genome_data(snps=c("rs1006737","rs429358"),ref_genome=build,dbSNP=db)
 stopifnot(is.data.frame(value),nrow(value)>0L)
 health[[paste(build,db,sep="_")]]<-list(original_reference_query_rows=nrow(value),reference_version=db,genome_build=build)
}
write_json(list(status="PREPARED_REFERENCE_IMPORT_HEALTH_BEFORE_FIRST_BINDING",checks=health,author_dataset_analyzed=FALSE,old_runtime_binding_refreshed=FALSE),file.path(out,"COMPLETED.json"),auto_unbox=TRUE,pretty=TRUE)
