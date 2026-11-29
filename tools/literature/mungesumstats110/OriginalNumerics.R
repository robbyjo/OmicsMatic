# SPDX-License-Identifier: GPL-3.0-or-later
args<-commandArgs(TRUE);archive<-args[1];out<-args[2];dir.create(out)
library(MungeSumstats);library(data.table);library(jsonlite);library(digest)
stopifnot(as.character(packageVersion("MungeSumstats"))=="1.10.1")
source.root<-file.path(out,"original-source");dir.create(source.root);untar(archive,exdir=source.root)
definitions<-list()
for(p in list.files(file.path(source.root,"MungeSumstats","R"),pattern="\\.[Rr]$",full.names=TRUE))for(expr in parse(p,keep.source=FALSE)){
 if(is.call(expr)&&identical(expr[[1]],as.name("<-"))&&length(expr)==3&&is.symbol(expr[[2]])&&is.call(expr[[3]])&&identical(expr[[3]][[1]],as.name("function")))definitions[[as.character(expr[[2]])]]<-expr[[3]]
}
matched<-vapply(names(definitions),function(n){fn<-get(n,asNamespace("MungeSumstats"),inherits=FALSE);identical(formals(fn),definitions[[n]][[2]])&&identical(body(fn),definitions[[n]][[3]])},logical(1))
write_json(list(status=if(all(matched))"PASS_ALL_ORIGINAL_FUNCTIONS"else"FAIL2_SOURCE_DIFFERS",archive_sha256=digest(archive,file=TRUE,algo="sha256",serialize=FALSE),ordinary_function_count=length(matched),functions=as.list(matched)),file.path(out,"SOURCE-GUARD.json"),auto_unbox=TRUE,pretty=TRUE)
stopifnot(length(matched)>100,all(matched))
binary<-function(value,name){con<-file(file.path(out,name),"wb");writeBin(as.double(t(as.matrix(value))),con,size=8L,endian="little");close(con)}
# Authored whole populations exercise tied maxima, truncation and zero cases.
set.seed(933L)
populations<-list(basic=data.table(N_CAS=c(100,31,55.2),N_CON=c(100,107,82.1)),ties=data.table(N_CAS=c(100,200,50),N_CON=c(300,200,150)),zero=data.table(N_CAS=c(0,50,100),N_CON=c(10,100,50)),random=data.table(N_CAS=runif(4096,1,1e6),N_CON=runif(4096,1,1e6)))
for(pop in names(populations))for(method in c("sum","giant","metal","ldsc")){
 x<-copy(populations[[pop]]);MungeSumstats:::compute_sample_size_neff(x,method=method,force_new=TRUE);col<-if(method=="sum")"N"else"Neff"
 fwrite(data.table(cases=x$N_CAS,controls=x$N_CON,expected=x[[col]]),file.path(out,paste0("sample-",pop,"-",method,".tsv")),sep="\t")
 binary(cbind(x$N_CAS,x$N_CON,x[[col]]),paste0("sample-",pop,"-",method,".f64"))
 saveRDS(x,file.path(out,paste0("sample-",pop,"-",method,".rds")))
}
p<-c(1,0.9,0.5,0.05,1e-8,1e-50,1e-150,1e-300,.Machine$double.xmin)
z<-CJ(BETA=c(-2,0,2),P=p);z<-MungeSumstats:::check_zscore(copy(z),imputation_ind=TRUE,compute_z="P",force_new_z=TRUE,mapping_file=MungeSumstats::sumstatsColHeaders)$sumstats_dt
fwrite(z,file.path(out,"z-from-p.tsv"),sep="\t");saveRDS(z,file.path(out,"z-from-p.rds"))
binary(z[,.(BETA,P,Z)],"z-from-p.f64")
endpoint<-MungeSumstats:::check_zscore(data.table(BETA=c(1,0),P=c(0,0)),imputation_ind=TRUE,compute_z="P",force_new_z=TRUE,mapping_file=NULL)$sumstats_dt
saveRDS(endpoint,file.path(out,"original-zero-P-endpoints.rds"))
stopifnot(is.infinite(endpoint$Z[1]),is.nan(endpoint$Z[2]))
write_json(list(status="ORIGINAL_ZERO_P_NONFINITE_ENDPOINTS_RETAINED",nonzero_beta_returns_infinite_Z=is.infinite(endpoint$Z[1]),zero_beta_returns_NaN_Z=is.nan(endpoint$Z[2]),finite_repair_or_epsilon_substitution=FALSE),file.path(out,"ZERO-P-FINDING.json"),auto_unbox=TRUE,pretty=TRUE)
b<-data.table(BETA=c(-2,-0.1,0,0.2,100),SE=c(.3,.001,2,50,7));b<-MungeSumstats:::check_zscore(copy(b),imputation_ind=TRUE,compute_z="BETA",force_new_z=TRUE,mapping_file=MungeSumstats::sumstatsColHeaders)$sumstats_dt
fwrite(b,file.path(out,"z-from-beta.tsv"),sep="\t");saveRDS(b,file.path(out,"z-from-beta.rds"))
binary(b[,.(BETA,SE,Z)],"z-from-beta.f64")
flip.input<-data.table(SNP=paste0("rs",1:4),A1=c("G","A","C","T"),A2=c("A","G","T","C"),BETA=c(.1,-.2,.3,-.4),OR=c(2,.5,4,.25),LOG_ODDS=c(.7,-.7,1.4,-1.4),SIGNED_SUMSTAT=c(1,-2,3,-4),Z=c(2,-3,4,-5),FRQ=c(.1,.2,.3,.4))
refs<-data.table(SNP=flip.input$SNP,ref_allele=c("A","A","T","T"));setkey(refs,SNP)
flip.output<-MungeSumstats:::check_allele_flip(copy(flip.input),path=NULL,ref_genome="GRCH37",rsids=refs,allele_flip_check=TRUE,allele_flip_drop=TRUE,allele_flip_z=TRUE,allele_flip_frq=TRUE,bi_allelic_filter=TRUE,flip_frq_as_biallelic=FALSE,imputation_ind=TRUE,log_folder_ind=FALSE,check_save_out=NULL,tabix_index=FALSE,nThread=1L,log_files=list(),mapping_file=NULL,dbSNP=155)$sumstats_dt
saveRDS(list(input=flip.input,reference=refs,output=flip.output),file.path(out,"allele-swap.rds"))
fwrite(flip.input,file.path(out,"allele-swap-input.tsv"),sep="\t");fwrite(flip.output,file.path(out,"allele-swap-output.tsv"),sep="\t")
effects<-c("BETA","OR","LOG_ODDS","SIGNED_SUMSTAT","Z","FRQ")
binary(as.matrix(flip.input[,..effects]),"allele-swap-input.f64");binary(as.matrix(flip.output[,..effects]),"allele-swap-output.f64")
write_json(list(status="PASS_ORIGINAL_NUMERICAL_COMPONENT_CONTROLS",sample_populations=lapply(populations,nrow),sample_methods=c("sum","giant","metal","ldsc"),z_p_rows=nrow(z),z_beta_rows=nrow(b),full_QC_or_reference_analysis_performed=FALSE,whole_goal_complete=FALSE),file.path(out,"COMPLETED.json"),auto_unbox=TRUE,pretty=TRUE)
