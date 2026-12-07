# Verify the entire original results and the independently displayed paper quantities.
args <- commandArgs(trailingOnly=TRUE)
work <- normalizePath(args[[1]])
jar <- normalizePath(args[[2]])
jar_sha <- digest::digest(file=jar,algo="sha256")
packed <- file.path(work,paste0("packaged-",tools::file_path_sans_ext(basename(jar))))
published_weight <- c(pooled=.45,Eastern=.28,Western=.47,Central=.44,Sasun=.53)
published_ll <- c(pooled=25,Eastern=20.17,Western=15.3604,Central=21.53836,Sasun=21.81634,scaffold=7.9)
published_z <- c(pooled=2.9,Eastern=2.77,Western=2.636988,Central=2.659641,Sasun=2.752847,scaffold=2.55)
stopifnot(as.character(packageVersion("admixtools"))=="2.0.0")
preparation <- jsonlite::read_json(file.path(work,"inputs/preparation.json"),simplifyVector=FALSE)
checks <- list()
counts <- c(f2_values=0,model_objects=0,fitted_edges=0,f3_rows=0,f4_rows=0)
for(name in names(preparation)){
    parts <- strsplit(name,"-",fixed=TRUE)[[1]];mode<-parts[[1]];outgroup<-parts[[2]];which<-parts[[3]]
    local <- file.path(work,"direct",name);product <- file.path(packed,name)
    f <- readRDS(file.path(local,"f2.rds")); f_cli <- readRDS(file.path(product,"f2/f2-blocks.rds"))
    stopifnot(identical(f,f_cli));counts["f2_values"]<-counts["f2_values"]+length(f)
    selected=if(mode=="adm") c("adm","wave") else if(which=="pooled") c("graph","scaffold") else "graph"
    models <- list()
    for (key in selected){
        x=readRDS(file.path(local,paste0(key,".rds")));y=readRDS(file.path(product,key,"result.rds"))
        stopifnot(identical(x,y))
        counts["model_objects"]<-counts["model_objects"]+1
        sizes <- list()
        for (k in intersect(names(x),c("edges","f2","f3","f4","rankdrop","weights","popdrop","opt"))){
            t=x[[k]]; if(!is.data.frame(t))next
            actual<-read.delim(file.path(product,key,paste0(k,".tsv")),colClasses="character",na.strings="NA",check.names=FALSE,stringsAsFactors=FALSE,quote="",comment.char="")
            stopifnot(nrow(actual)==nrow(t),identical(colnames(t),names(actual)))
            for(column in names(t)){
                raw<-t[[column]];seen<-actual[[column]]
                if(is.list(raw)){
                    for(i in seq_along(raw)){computed<-as.character(jsonlite::toJSON(raw[[i]],auto_unbox=TRUE,digits=NA,na="string"));stopifnot(identical(computed,seen[[i]]))}
                }else if(is.numeric(raw)){
                    stopifnot(identical(as.double(raw),as.double(seen)))
                }else stopifnot(identical(as.character(raw),seen))
            }
            sizes[[k]]<-list(rows=nrow(t),fields=ncol(t))
        }
        if(key=="adm"){
            m=list(weights=x$weights[,c("left","weight","se")],published=c(.6,.4),published_se=.04,rankdrop=x$rankdrop[,c("f4rank","dof","chisq","p")])
        }else if(key=="wave"){
            m=list(left_sources_only=TRUE,rankdrop=x$rankdrop[,c("f4rank","dof","chisq","p")])
        }else{
            panel<-if(key=="scaffold") "scaffold" else which
            e=x$edges
            mix=if(key=="scaffold") NULL else e$weight[e$from=="anc_10_00"&e$to=="anc_12_00"]
            if(key!="scaffold")stopifnot(length(mix)==1)
            m=list(score=x$score,published_score=unname(published_ll[panel]),worst_f4_z=x$worst_residual,published_worst_Z=unname(published_z[panel]),
                   Lebanon_weight=mix,published_Lebanon_weight=if(key=="scaffold")NULL else unname(published_weight[which]))
            counts[c("fitted_edges","f3_rows","f4_rows")]<-counts[c("fitted_edges","f3_rows","f4_rows")]+c(nrow(e),nrow(x$f3),nrow(x$f4))
        }
        models[[key]]=c(m,list(full_original_result_identical=TRUE,printed_table_values_exact=TRUE,table_dimensions=sizes))
    }
    checks[[name]]=list(block_array_exact=TRUE,f2_dimensions=dim(f),f2_values=length(f),number_of_blocks=dim(f)[3],block_length_sum=sum(as.integer(sub("^l","",dimnames(f)[[3]]))),
                       source_genotypes=preparation[[name]],models=models)
}
constraint_cases=list()
for(tag in c("figure5","scaffold")){
    graph=igraph::graph_from_data_frame(read.delim(file.path(work,"graphs",paste0(tag,".tsv"))))
    original=admixtools::summarize_numadmix(graph);native=read.delim(file.path(packed,paste0("constraint-",tag),"results.tsv"),stringsAsFactors=FALSE)
    stopifnot(setequal(native$pop,original$pop),identical(as.numeric(native$nadmix[match(original$pop,native$pop)]),as.numeric(original$nadmix)))
    constraint_cases[[tag]]=list(native_matches_original=TRUE,leaf_counts=as.list(setNames(original$nadmix,original$pop)))
}
result=list(status="PASS",jar_sha256=jar_sha,article_doi="10.1016/j.ajhg.2024.10.022",R_version="2.0.0",source_tag="v2.0.1",direct_and_packaged_stage_count=28L,native_graph_controls=constraint_cases,
            full_field_totals=as.list(counts),pdf_geometry=jsonlite::read_json(file.path(work,"graphs/topology.json")),cases=checks,
            scope=list(methods_figure_reference="Methods cites S24; S24 contains D statistics and S27 contains the scaffold.",capture_flags="Table S2 selects 66 Armenia_LBA donors for qpAdm and 21 for qpGraph. Both CHG donors are marked N in the qpGraph column despite an explicit CHG leaf; the graph control includes both published CHG genomes.",
              source_groups="All 36 target VCF IDs join the original WGS workbook. The Central group excludes separately tested Sasun. The source gives a Northern Italian group of 20 without donor IDs; our sensitivity uses 20 public Italian_North.DG individuals.",
              marker_selection="Public 36-person VCF allele-position intersection; transversions; at least one call in every selected population. HO includes ten Mbuti.HO and SNPs on the published matching chip panel; SGDP uses three SGDP Mbuti.DG individuals on the wider marker set. These are alternative outgroup-and-marker configurations, not an isolated outgroup effect.",
              graphs="Numeric comparisons use the literal Figure 5 directed graph with five target groups, and the pre-target scaffold in S27. Two independent full vector extractions agree on all directed edges. Original and packaged calls have the same deterministic options. The figures do not define the historical seed, exact software version or complete starting configuration.",
              qpwave="P180 states the source populations were distinguishable but publishes no coefficient or P-value for this test. Direct and packaged tests agree for both independently constructed panels."))
jsonlite::write_json(result,args[[3]],auto_unbox=TRUE,pretty=TRUE,digits=NA,null="null")
