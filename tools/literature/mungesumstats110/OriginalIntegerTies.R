# SPDX-License-Identifier: GPL-3.0-or-later
args<-commandArgs(TRUE);out<-args[1L];assets<-args[2L];dir.create(out)
library(MungeSumstats);library(data.table);library(jsonlite);source(file.path(assets,"original_guard.R"))
guard<-original_namespace_guard(list(mungesumstats=file.path(assets,"MungeSumstats_1.10.1.tar.gz")),out);write_json(guard,file.path(out,"SOURCE-GUARD.json"),auto_unbox=TRUE,pretty=TRUE)
con<-file(file.path(out,"groups.f64"),"wb");groups<-0L;all<-list()
for(total in c(10,20)){
 combinations<-combn(seq_len(total-1L),3L)
 for(i in seq_len(ncol(combinations))){
  x<-data.table(N_CAS=as.double(combinations[,i]),N_CON=as.double(total-combinations[,i]));MungeSumstats:::compute_sample_size_neff(x,method="ldsc",force_new=TRUE)
  writeBin(as.double(t(as.matrix(x[,.(N_CAS,N_CON,Neff)]))),con,size=8L,endian="little");groups<-groups+1L;all[[groups]]<-x
 }
}
close(con);saveRDS(all,file.path(out,"complete-original-groups.rds"));stopifnot(groups==1053L)
write_json(list(status="CAPTURED_ORIGINAL1053_INTEGER_MAXIMUM_TIE_GROUPS",groups=groups,rows=groups*3L,source_functions=guard$ordinary_function_count),file.path(out,"COMPLETED.json"),auto_unbox=TRUE,pretty=TRUE)
