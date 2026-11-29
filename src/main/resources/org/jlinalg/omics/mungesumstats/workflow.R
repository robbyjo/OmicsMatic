args<-commandArgs(TRUE);bundle<-args[1L];out<-file.path(bundle,"source");dir.create(out)
library(MungeSumstats);library(data.table);library(jsonlite);library(digest)
source(file.path(bundle,"original_guard.R"));source(file.path(bundle,"native_export.R"))
warnings<-character();started<-Sys.time()
tryCatch(withCallingHandlers({
 request<-fromJSON(file.path(bundle,"effective-request.json"),simplifyVector=FALSE);lock<-fromJSON(file.path(bundle,"LOCK.json"),simplifyVector=FALSE);expected<-lock$editions[[request$edition]]
 stopifnot(as.character(getRversion())==expected$r_version,as.character(packageVersion("MungeSumstats"))==request$edition)
 installed<-installed.packages();versions<-as.list(installed[,"Version"]);versions<-versions[order(names(versions))];stopifnot(identical(versions,expected$packages))
 archives<-lapply(expected$archives,function(row){p<-file.path(bundle,row$name);stopifnot(identical(unname(digest(p,file=TRUE,algo="sha256",serialize=FALSE)),row$sha256),file.info(p)$size==row$bytes);p})
 guard<-original_namespace_guard(archives,out);write_json(guard,file.path(out,"source-guard.json"),auto_unbox=TRUE,pretty=TRUE)
 input<-file.path(bundle,"inputs",basename(request$summary_statistics_file));stopifnot(file.exists(input));set.seed(request$random_seed)
 # This is the original documented existing-cache branch, with the complete
 # original package-bundled Ensembl chains. No downloader or namespace is patched.
 chains<-list()
 original.data<-fromJSON(file.path(bundle,"CHAIN-SOURCE.json"),simplifyVector=FALSE)$original_extdata
 for(name in c("GRCh37_to_GRCh38.chain.gz","GRCh38_to_GRCh37.chain.gz")){
  source<-system.file("extdata",name,package="MungeSumstats");destination<-file.path(tempdir(),sub("\\.gz$","",name));stopifnot(nzchar(source),!file.exists(destination))
  stopifnot(file.info(source)$size==original.data[[name]]$bytes,unname(digest(source,file=TRUE,algo="sha256",serialize=FALSE))==original.data[[name]]$sha256)
  source.con<-gzfile(source,"rb");target.con<-file(destination,"wb")
  repeat{raw<-readBin(source.con,"raw",n=1048576L);if(length(raw)==0L)break;writeBin(raw,target.con)};close(source.con);close(target.con)
  chains[[name]]<-list(archive_sha256=unname(digest(source,file=TRUE,algo="sha256",serialize=FALSE)),uncompressed_sha256=unname(digest(destination,file=TRUE,algo="sha256",serialize=FALSE)),bytes=unname(file.info(destination)$size),profile="ORIGINAL_BUNDLED_ENSEMBL_CACHED_2022_11_25")
  file.copy(destination,file.path(out,basename(destination)),overwrite=FALSE)
 }
 write_json(chains,file.path(out,"chains.json"),auto_unbox=TRUE,pretty=TRUE)
 # Controlled IO/logging/threading are explicit; all scientific options are
 # supplied unchanged or retain the exact original function defaults.
 options<-request$format_arguments
 # JSON arrays represent atomic original R vector arguments. Preserve order and
 # values; do not sort, drop entries or reinterpret a scalar as another option.
 for(name in intersect(names(options),c("compute_n","rmv_chr","analysis_trait"))){
  if(is.list(options[[name]])){
   stopifnot(is.null(names(options[[name]])),all(vapply(options[[name]],function(x)is.atomic(x)&&length(x)==1L,logical(1))))
   options[[name]]<-if(length(options[[name]])==0L)character()else unlist(options[[name]],use.names=FALSE)
  }
 }
 protected<-list(path=input,ref_genome=request$ref_genome,convert_ref_genome=request$convert_ref_genome,dbSNP=request$dbSNP,chain_source="ensembl",nThread=1L,save_path=file.path(out,"formatted.tsv.gz"),return_data=TRUE,return_format="data.table",write_vcf=FALSE,tabix_index=FALSE,save_format=NULL,ldsc_format=FALSE,log_folder_ind=TRUE,log_mungesumstats_msgs=FALSE,log_folder=file.path(out,"qc-logs"),imputation_ind=TRUE,force_new=TRUE)
 stopifnot(!any(names(options)%in%names(protected)),all(names(options)%in%names(formals(MungeSumstats::format_sumstats))))
 provided<-c(protected,options);effective<-lapply(names(formals(MungeSumstats::format_sumstats)),function(name)if(name%in%names(provided))list(origin="EXPLICIT_PROFILE_OR_REQUEST",value=provided[[name]])else list(origin="UNCHANGED_ORIGINAL_DEFAULT",expression=paste(deparse(formals(MungeSumstats::format_sumstats)[[name]]),collapse="\n")))
 names(effective)<-names(formals(MungeSumstats::format_sumstats));write_json(effective,file.path(out,"effective-arguments.json"),auto_unbox=TRUE,pretty=TRUE,null="null")
 saveRDS(provided,file.path(out,"provided-arguments.rds"))
 value<-do.call(MungeSumstats::format_sumstats,provided)
 saveRDS(value,file.path(out,"original-return.rds"))
 result<-if(is.list(value)&&!is.data.frame(value)&&"sumstats"%in%names(value))value$sumstats else value
 stopifnot(is.data.frame(result));saveRDS(result,file.path(out,"formatted-data.rds"))
 write_json(list(output_rows=nrow(result),output_columns=I(names(result)),warnings=I(warnings),complete_original_input_preserved=TRUE,original_QC_can_filter_rows=TRUE,wrapper_rows_removed=0L),file.path(out,"diagnostics.json"),auto_unbox=TRUE,pretty=TRUE)
 # A finite returned table does not prove that the original parser consumed
 # the whole file. Preserve its raw result, then refuse an observed early stop.
 premature<-grepl("Stopped early on line",warnings,fixed=TRUE)
 if(any(premature)){
  write_json(list(status="FAIL2_ORIGINAL_PARSER_DID_NOT_CONSUME_COMPLETE_INPUT",original_parser_warnings=I(warnings[premature]),returned_rows=nrow(result),whole_original_input_retained=TRUE,raw_original_return_retained=TRUE,native_finiteness_establishes_complete_import=FALSE,required_action="Obtain the complete valid original summary-statistic file and diagnose its source formatting. Retain every original byte, unread record and raw returned model. Do not discard the remainder, fill missing fields, patch the parser or reinterpret the parsed prefix as a complete analysis."),file.path(out,"PARSER-FAILURE.json"),auto_unbox=TRUE,pretty=TRUE)
  stop("Original parser stopped before consuming the complete input; read source/PARSER-FAILURE.json. The retained raw returned table is unreportable as a complete-input result.",call.=FALSE)
 }
 if(nrow(result)>request$maximum_rows)stop("Complete original output exceeds declared row capacity; retained raw result is not admitted")
 export_native_output(result,file.path(out,"native-output"),request)
 stopifnot(identical(original_namespace_guard(archives,out)$ordinary_function_count,guard$ordinary_function_count))
 write_json(list(status="PASS_COMPLETE_ORIGINAL_MUNGESUMSTATS_FORMAT",edition=request$edition,whole_original_input_captured=TRUE,source_namespace_unchanged=TRUE,rows=nrow(result),original_QC_or_reference_steps_independently_reimplemented=FALSE,whole_paper_reproduced=FALSE,whole_goal_complete=FALSE),file.path(out,"COMPLETED.json"),auto_unbox=TRUE,pretty=TRUE)
},warning=function(w){warnings<<-c(warnings,conditionMessage(w))}),error=function(e){
 jsonlite::write_json(list(status="FAIL2_NO_COMPLETE_ORIGINAL_MUNGESUMSTATS_RESULT",cause=conditionMessage(e),warnings=I(warnings),required_action="Keep the whole input, original returned/partial data and QC logs. Diagnose invalid/reference/numerical/capacity conditions before a NEW output; no external row subsets, source patches, changed arguments or repairs."),file.path(bundle,"SOURCE-FAILURE.json"),auto_unbox=TRUE,pretty=TRUE);quit(save="no",status=2L)
})
