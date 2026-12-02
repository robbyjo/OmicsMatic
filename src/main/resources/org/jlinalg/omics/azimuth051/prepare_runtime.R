# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
# Explicit isolated setup, never an analysis command.
a <- commandArgs(TRUE)
stopifnot(length(a)==2L,a[[2]]=="ALLOW_INSTALL_AND_DOWNLOAD",as.character(getRversion())=="4.6.2")
root<-normalizePath(a[[1]],mustWork=TRUE);lib<-file.path(root,"library");cache<-file.path(root,"package-cache")
stopifnot(dir.exists(lib),dir.exists(cache),length(list.files(lib,all.files=FALSE))==0L)
.libPaths(c(lib,.libPaths()))
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",MAKEFLAGS="-j1")
options(timeout=600,Ncpus=2,warn=1,repos=c(CRAN="https://packagemanager.posit.co/cran/2026-12-01"))
writeLines(capture.output(sessionInfo()),file.path(root,"metadata","SESSION-BEFORE.txt"))
write.table(installed.packages()[,c("Package","Version","LibPath","Built")],file.path(root,"metadata","PACKAGES-BEFORE.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
stopifnot(requireNamespace("BiocManager",quietly=TRUE),requireNamespace("jsonlite",quietly=TRUE))
repos<-BiocManager::repositories(version="3.23");repos[["CRAN"]]<-"https://packagemanager.posit.co/cran/2026-12-01";options(repos=repos)
write.table(data.frame(name=names(repos),url=unname(repos)),file.path(root,"metadata","REPOSITORIES.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
selected<-c("presto","SeuratData","SeuratDisk","Azimuth")
deps<-character()
for (name in selected) {
    m<-read.dcf(file.path(root,"source-descriptions",paste0(name,"-DESCRIPTION")));stopifnot(nrow(m)==1L,m[1,"Package"]==name)
    fields<-intersect(c("Depends","Imports","LinkingTo"),colnames(m))
    x<-unlist(strsplit(paste(m[1,fields],collapse=","),","));x<-trimws(sub("\\s*\\(.*$","",x))
    deps<-unique(c(deps,x))
}
deps<-setdiff(deps,c(selected,"R","methods","stats","graphics","grDevices","utils","tools","parallel","grid","datasets","base"))
writeLines(deps,file.path(root,"metadata","REQUESTED-DEPENDENCIES.txt"))
cat("START_EXPLICIT_PRIVATE_CRAN_BIOC_DEPENDENCIES\n")
BiocManager::install(deps,lib=lib,version="3.23",ask=FALSE,update=FALSE,Ncpus=2,destdir=cache)
missing<-deps[!vapply(deps,requireNamespace,FUN.VALUE=logical(1),quietly=TRUE)]
if(length(missing))stop(paste("DEPENDENCIES_UNAVAILABLE:",paste(missing,collapse=",")))
for(name in selected) {
    cat("INSTALL_PINNED_ORIGINAL",name,"\n")
    install.packages(file.path(root,"source-cache",paste0(name,".tar.gz")),lib=lib,repos=NULL,type="source")
    stopifnot(requireNamespace(name,quietly=TRUE),normalizePath(find.package(name))==normalizePath(file.path(lib,name)))
}
stopifnot(as.character(packageVersion("Azimuth"))=="0.5.1",as.character(packageVersion("Seurat"))=="6.0.1",
          as.character(packageVersion("SeuratData"))=="0.2.2.9002",as.character(packageVersion("SeuratDisk"))=="0.0.0.9021",as.character(packageVersion("presto"))=="1.1.0")
ip<-installed.packages(lib.loc=.libPaths(),noCache=TRUE)
write.table(ip[,c("Package","Version","LibPath","Built","License","License_is_FOSS","License_restricts_use")],file.path(root,"metadata","PACKAGES-AFTER.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
info<-setNames(lapply(unique(c(selected,deps)),function(p)list(version=as.character(packageVersion(p)),path=find.package(p))),unique(c(selected,deps)))
jsonlite::write_json(list(status="COMPLETE_PRIVATE_ORIGINAL_AZIMUTH051_NAMESPACE_SETUP_ONLY",R=as.character(getRversion()),Bioconductor=as.character(BiocManager::version()),packages=info,
    unmodified_original_packages=TRUE,private_install_library=lib,scientific_analysis_executed=FALSE,reference_mapping_qualified=FALSE,new_family_credit=0,whole_goal_complete=FALSE),
    file.path(root,"metadata","ORIGINAL-RUNTIME-LOAD.json"),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(root,"metadata","SESSION-AFTER.txt"))
cat("COMPLETE_PRIVATE_ORIGINAL_AZIMUTH051_NAMESPACE_SETUP_ONLY\n")
