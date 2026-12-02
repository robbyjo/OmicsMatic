# SPDX-License-Identifier: GPL-3.0-or-later
# Explicit continuation after supplying the missing private GSL system dependency.
a<-commandArgs(TRUE)
stopifnot(length(a)==2L,a[[2]]=="ALLOW_INSTALL_AND_DOWNLOAD",as.character(getRversion())=="4.6.2")
root<-normalizePath(a[[1]],mustWork=TRUE);lib<-file.path(root,"library")
.libPaths(c(lib,.libPaths()))
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",MAKEFLAGS="-j1")
options(timeout=600,Ncpus=2,warn=1)
repos<-BiocManager::repositories(version="3.23");repos[["CRAN"]]<-"https://packagemanager.posit.co/cran/2026-12-01"
options(repos=repos)
stopifnot(nzchar(Sys.which("gsl-config")))
deps<-readLines(file.path(root,"metadata","REQUESTED-DEPENDENCIES.txt"))
missing<-deps[!vapply(deps,requireNamespace,FUN.VALUE=logical(1),quietly=TRUE)]
if(length(missing))BiocManager::install(missing,lib=lib,version="3.23",ask=FALSE,update=FALSE,Ncpus=2,destdir=file.path(root,"package-cache"))
missing<-deps[!vapply(deps,requireNamespace,FUN.VALUE=logical(1),quietly=TRUE)]
if(length(missing))stop(paste("DEPENDENCIES_UNAVAILABLE:",paste(missing,collapse=",")))
selected<-c("presto","SeuratData","SeuratDisk","Azimuth")
for(name in selected){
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
