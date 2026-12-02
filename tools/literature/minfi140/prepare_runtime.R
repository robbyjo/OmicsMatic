# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
# Separate explicit package installation in the pinned official legacy image.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L, args[[2]]=="ALLOW_INSTALL_AND_DOWNLOAD", as.character(getRversion())=="4.1.3")
root<-args[[1]];lib<-file.path(root,"library");cache<-file.path(root,"package-cache")
stopifnot(dir.exists(lib),dir.exists(cache),length(list.files(lib,all.files=FALSE))==0L)
.libPaths(c(lib,.libPaths()))
options(timeout=300,Ncpus=2,warn=1,repos=c(CRAN="https://packagemanager.posit.co/cran/2022-04-13"))
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
writeLines(capture.output(sessionInfo()),file.path(root,"metadata","SESSION-BEFORE.txt"))
# Source installation must execute original configure scripts on private temporary storage.
probe<-file.path(tempdir(),"omicsmatic-configure-exec-probe")
writeLines(c("#!/bin/sh","exit 0"),probe);Sys.chmod(probe,"0700")
stopifnot(file.access(probe,1L)==0L,system2(probe)==0L)
unlink(probe)
writeLines(readLines("/proc/self/mountinfo"),file.path(root,"metadata","CONTAINER-MOUNTS.txt"))
stopifnot(requireNamespace("BiocManager",quietly=TRUE))
repos<-BiocManager::repositories(version="3.14")
repos[["CRAN"]]<-"https://packagemanager.posit.co/cran/2022-04-13"
options(repos=repos)
write.table(data.frame(name=names(repos),url=unname(repos)),file.path(root,"metadata","REPOSITORIES.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
descriptionMatrix<-read.dcf(file.path(root,"source-DESCRIPTION"))
stopifnot(nrow(descriptionMatrix)==1L)
description<-as.list(descriptionMatrix[1L,])
stopifnot(description[["Package"]]=="minfi",description[["Version"]]=="1.40.0")
deps<-unique(trimws(sub("\\s*\\(.*$","",unlist(strsplit(paste(description[["Depends"]],description[["Imports"]],sep=","),",")))))
deps<-setdiff(deps,c("R","methods","stats","grDevices","graphics","utils"))
deps<-unique(c(deps,"jsonlite","digest"))
# Explicit supported build profile for the unchanged original dependency source.
# Preserve the failed pthread-enabled attempt; do not patch minfi or a namespace.
install.packages(file.path(root,"source-cache","preprocessCore_1.56.0.tar.gz"),lib=lib,repos=NULL,type="source",configure.args="--disable-threading")
stopifnot(requireNamespace("preprocessCore",quietly=TRUE),as.character(packageVersion("preprocessCore"))=="1.56.0",
          normalizePath(find.package("preprocessCore"))==normalizePath(file.path(lib,"preprocessCore")))
BiocManager::install(deps,lib=lib,version="3.14",ask=FALSE,update=FALSE,Ncpus=2,destdir=cache)
missing<-deps[!vapply(deps,requireNamespace,FUN.VALUE=logical(1),quietly=TRUE)]
if(length(missing))stop(paste("EXACT_LEGACY_DEPENDENCIES_UNAVAILABLE:",paste(missing,collapse=",")))
install.packages(file.path(root,"source-cache","minfi_1.40.0.tar.gz"),lib=lib,repos=NULL,type="source")
stopifnot(requireNamespace("minfi",quietly=TRUE),as.character(packageVersion("minfi"))=="1.40.0",
          normalizePath(find.package("minfi"))==normalizePath(file.path(lib,"minfi")))
referenceFiles<-readLines(file.path(root,"reference-install-order.txt"),warn=FALSE)
for(name in referenceFiles) {
    archive<-file.path(root,"reference-cache",name)
    stopifnot(file.exists(archive))
    install.packages(archive,lib=lib,repos=NULL,type="source")
}
refs<-c("IlluminaHumanMethylation450kmanifest","IlluminaHumanMethylationEPICmanifest",
        "IlluminaHumanMethylation450kanno.ilmn12.hg19","IlluminaHumanMethylationEPICanno.ilm10b2.hg19",
        "IlluminaHumanMethylationEPICanno.ilm10b4.hg19","minfiData","minfiDataEPIC")
stopifnot(all(vapply(refs,requireNamespace,FUN.VALUE=logical(1),quietly=TRUE)))
stopifnot("Seqinfo" %in% getClasses(where=asNamespace("GenomeInfoDb")))
ip<-installed.packages(lib.loc=.libPaths(),noCache=TRUE)
write.table(ip[,c("Package","Version","LibPath","Built","License","License_is_FOSS","License_restricts_use")],file.path(root,"metadata","INSTALLED-PACKAGES.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
selected<-c("minfi",deps,refs)
info<-setNames(lapply(unique(selected),function(p)list(version=as.character(packageVersion(p)),path=find.package(p))),unique(selected))
jsonlite::write_json(list(status="PASS_ORIGINAL_MINFI140_NAMESPACE_AND_COMPLETE_REFERENCE_PACKAGES",
    R=as.character(getRversion()),Bioconductor=as.character(BiocManager::version()),packages=info,
    preprocessCore_build=list(version="1.56.0",configure_args="--disable-threading",upstream_source_modified=FALSE,namespace_modified=FALSE,historical_author_flags_inferred=FALSE),
    source_modified=FALSE,namespace_modified=FALSE,normalization_executed=FALSE,whole_goal_complete=FALSE),
    file.path(root,"metadata","ORIGINAL-RUNTIME-LOAD.json"),pretty=TRUE,auto_unbox=TRUE)
# Preserve original package links and resolve their identities only inside the exact image.
allMembers<-list.files(lib,recursive=TRUE,all.files=TRUE,include.dirs=TRUE,full.names=TRUE)
linkTargets<-Sys.readlink(allMembers);linked<-which(!is.na(linkTargets)&nzchar(linkTargets))
links<-setNames(lapply(linked,function(i) {
    path<-allMembers[[i]];target<-normalizePath(path,mustWork=TRUE)
    info<-file.info(path)
    list(target=unname(linkTargets[[i]]),resolved_inside_setup_image=target,
         regular_target=!info$isdir,bytes=unname(info$size),
         sha256=if(!info$isdir)digest::digest(target,algo="sha256",file=TRUE) else NA_character_)
}),substring(allMembers[linked],nchar(lib)+2L))
jsonlite::write_json(links,file.path(root,"metadata","LIBRARY-LINKS.json"),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(root,"metadata","SESSION-AFTER.txt"))
cat("PASS_ORIGINAL_MINFI140_NAMESPACE_AND_COMPLETE_REFERENCE_PACKAGES\n")
