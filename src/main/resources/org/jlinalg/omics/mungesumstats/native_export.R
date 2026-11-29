export_native_output<-function(value,root,request){
 dir.create(root);fields<-list();allowed<-c("BETA","OR","LOG_ODDS","SIGNED_SUMSTAT","SE","P","Z","N","Neff","Neff_ldsc","Neff_giant","Neff_metal","N_CAS","N_CON")
 if(nrow(value)==0L)stop("Original formatting returned no rows; retain all original input and exclusion logs; no complete summary-statistic result",call.=FALSE)
 if(nrow(value)>request$maximum_rows)stop("Complete original output exceeds maximum_rows; retain the whole raw result and review declared capacity before NEW output",call.=FALSE)
 wanted<-allowed[allowed%in%names(value)]
 required.bytes<-8*as.double(nrow(value))*max(1L,length(wanted))
 if(required.bytes>request$maximum_numeric_bytes)stop(paste0("Complete native output requires ",required.bytes," bytes, above maximum_numeric_bytes=",request$maximum_numeric_bytes,"; retain the whole original result; no row subset is admitted"),call.=FALSE)
 for(name in wanted){
  vector<-as.numeric(value[[name]]);stopifnot(length(vector)==nrow(value));bad<-which(!is.finite(vector))
  if(length(bad)>0L){
   indices<-file.path(root,"nonfinite-row-indices.i32");con<-file(indices,"wb");writeBin(as.integer(bad),con,size=4L,endian="little");close(con)
   jsonlite::write_json(list(status="FAIL2_NONFINITE_ORIGINAL_CRITICAL_OUTPUT",field=name,nonfinite_rows=length(bad),original_NA=sum(is.na(vector)&!is.nan(vector)),original_NaN=sum(is.nan(vector)),original_positive_infinite=sum(vector==Inf,na.rm=TRUE),original_negative_infinite=sum(vector== -Inf,na.rm=TRUE),complete_one_based_row_indices=list(file="nonfinite-row-indices.i32",storage="INT32_LE",bytes=unname(file.info(indices)$size),sha256=unname(digest::digest(indices,file=TRUE,algo="sha256",serialize=FALSE))),required_action="Read the full original-return.rds and formatted.tsv.gz plus original QC logs. Verify the source summaries and explicit options; preserve all rows and nonfinite values. No epsilon, finite replacement, external filtering or complete result is admitted."),file.path(root,"NONFINITE-FAILURE.json"),auto_unbox=TRUE,pretty=TRUE)
   stop(paste0("Nonfinite original critical field ",name," at ",length(bad)," output rows; read source/native-output/NONFINITE-FAILURE.json and retain the whole original-return.rds and formatted.tsv.gz"),call.=FALSE)
  }
  file<-paste0(name,".f64");path<-file.path(root,file);con<-file(path,"wb");writeBin(vector,con,size=8L,endian="little");close(con)
  fields[[name]]<-list(file=file,identity=list(bytes=unname(file.info(path)$size),sha256=unname(digest::digest(path,file=TRUE,algo="sha256",serialize=FALSE))))
 }
 mode<-"NONE";options<-request$format_arguments
 if(isTRUE(options$force_new_z)&&is.character(options$compute_z)&&toupper(options$compute_z)%in%c("P","BETA")&&!isFALSE(options$allele_flip_z))mode<-toupper(options$compute_z)
 jsonlite::write_json(list(rows=nrow(value),original_columns=I(names(value)),fields=fields,z_relationship_mode=mode,storage="FINITE_FLOAT64_LE"),file.path(root,"metadata.json"),auto_unbox=TRUE,pretty=TRUE)
}
