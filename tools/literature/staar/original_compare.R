# Compare the full result lists and tabular exports with independent calls to the named upstream release.
args<-commandArgs(TRUE);stopifnot(length(args)==4L)
root<-normalizePath(args[1]);bundle<-normalizePath(args[2]);release<-args[3];outfile<-args[4]
suppressPackageStartupMessages({library(STAAR);library(Matrix)})
stopifnot(as.character(packageVersion("STAAR"))==release)
table<-function(path)read.delim(path,stringsAsFactors=FALSE,check.names=FALSE,na.strings="NA")
check<-function(x,y){
    x<-as.numeric(x);y<-as.numeric(y)
    stopifnot(length(x)==length(y),identical(is.finite(x),is.finite(y)),identical(is.na(x),is.na(y)))
    keep<-is.finite(x);err<-abs(x[keep]-y[keep]);scaled<-err/pmax(1,abs(x[keep]))
    if(length(scaled) && max(scaled)>2e-11)stop("Numerical error ",max(scaled))
    list(n=length(x),abs=if(length(err))max(err) else 0,scaled=if(length(scaled))max(scaled) else 0)
}
total<-function(stats,field)sum(vapply(stats,`[[`,numeric(1),field))
largest<-function(stats,field)max(vapply(stats,`[[`,numeric(1),field))
cases<-c("geuvadis-gaussian","geuvadis-binomial","geuvadis-all-low-MAC","geuvadis-no-annotations","vignette-unrelated","vignette-paper-filter","pedigree-related","pedigree-binomial")
if(nzchar(Sys.getenv("STAAR_QUALIFY_CASES")))cases<-strsplit(Sys.getenv("STAAR_QUALIFY_CASES"),",",fixed=TRUE)[[1]]
report<-lapply(cases,function(name){
    direct<-file.path(root,"direct",release,name);dest<-file.path(bundle,release,name)
    meta<-jsonlite::fromJSON(file.path(direct,"summary.json"));inp<-file.path(root,"inputs",meta$input)
    ref<-readRDS(file.path(direct,"sets.rds"));fit<-readRDS(file.path(dest,"original/sets.rds"))
    null_a<-readRDS(file.path(direct,"null.rds"));null_b<-readRDS(file.path(dest,"original/null.rds"))
    oid<-names(ref);stopifnot(identical(oid,names(fit)))
    nt<-intersect(names(null_a),c("theta","coefficients","residuals","fitted.values","linear.predictors","Y","X","deviance","weights","prior.weights","rank","df.residual","P","Sigma_i","Sigma_iX","cov"))
    numeric_fields<-lapply(nt,function(k) {
        x<-null_a[[k]];y<-null_b[[k]];stopifnot(identical(dim(x),dim(y)))
        if(inherits(x,"sparseMatrix")){
            stopifnot(identical(class(x),class(y)))
            for(slot in intersect(c("p","i","j","uplo"),slotNames(x)))stopifnot(identical(slot(x,slot),slot(y,slot)))
            return(check(x@x,y@x))
        }
        check(x,y)
    })
    svar<-table(file.path(dest,"eligible-variants.tsv"));st<-table(file.path(dest,"set-tests.tsv"))
    comp<-table(file.path(dest,"components.tsv"));membership<-table(file.path(inp,"sets.tsv"));geno<-table(file.path(inp,"genotypes.tsv"))
    stat<-list();objects<-list();strict<-0L;elig<-0L
    for(i in seq_along(ref)){
        a<-ref[[i]];b<-fit[[i]]
        stopifnot(identical(names(a),names(b)),identical(as.logical(a$RV_label),as.logical(b$RV_label)),
            isTRUE(all.equal(a,b,tolerance=2e-11)))
        strict<-strict+identical(a,b)
        keys<-meta$sets[i,];v<-membership$variant_id[membership$gene==keys$gene & membership$mask==keys$mask]
        select<-function(t)t[t$gene==keys$gene & t$mask==keys$mask,,drop=FALSE]
        x<-as.matrix(geno[,v,drop=FALSE]);sv<-select(svar);sm<-select(st);cc<-select(comp)
        stopifnot(identical(sv$variant_id,v),identical(as.logical(sv$eligible),as.logical(a$RV_label)),nrow(sm)==1L,sm$status=="tested")
        af<-colMeans(x)/2;stat[[length(stat)+1L]]<-check(pmin(af,1-af),sv$observed_maf);elig<-elig+length(v)
        stat[[length(stat)+1L]]<-check(c(a$results_STAAR_O,sum(x),a$results_ACAT_O,a$num_variant,a$cMAC),unlist(sm[c("pval","EAC","ACAT_O","num_variant","cMAC")],use.names=FALSE))
        fields<-grep("^results_STAAR_[SBA]_1_",names(a),value=TRUE)
        labels<-unlist(lapply(a[fields],names),use.names=FALSE)
        stopifnot(identical(cc$source_label,labels))
        for(k in seq_along(fields)){
            f<-fields[k];tokens<-strsplit(f,"_",fixed=TRUE)[[1]];fam<-c(S="SKAT",B="Burden",A="ACAT-V")[[tokens[3]]]
            nm<-names(a[[f]]);q<-cc[cc$test==fam & cc$beta_weight==paste(tokens[4:5],collapse=","),,drop=FALSE]
            stopifnot(identical(q$source_label,nm),q$role[1]=="baseline",tail(q$role,1)=="combined")
            if(nrow(q)>2L)stopifnot(all(q$role[2:(nrow(q)-1)]=="annotation"),
                identical(q$annotation[2:(nrow(q)-1)],sub("^[^)]*\\)-","",nm[2:(length(nm)-1)])))
            stat[[length(stat)+1L]]<-check(unlist(a[[f]],use.names=FALSE),q$pvalue)
        }
        for(f in setdiff(names(a),"RV_label"))objects[[length(objects)+1L]]<-check(unlist(a[[f]],use.names=FALSE),unlist(b[[f]],use.names=FALSE))
    }
    list(profile=name,samples=meta$samples,sets=length(ref),strictly_identical_original_sets=strict,variant_memberships=elig,component_rows=nrow(comp),
        table_numbers=total(stat,"n"),max_table_abs=largest(stat,"abs"),original_object_numbers=total(objects,"n"),max_object_abs=largest(objects,"abs"),
        null_fields=nt,null_values=total(numeric_fields,"n"),max_null_abs=largest(numeric_fields,"abs"),max_null_scaled=largest(numeric_fields,"scaled"))
})
result<-list(status="PASS",release=release,jar_sha256=readLines(file.path(bundle,"artifact.sha256")),comparisons=report)
writeLines(jsonlite::toJSON(result,auto_unbox=TRUE,pretty=TRUE,digits=17),outfile)
