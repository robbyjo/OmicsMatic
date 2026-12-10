#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
main <- function(a) {
    if (length(a)<2L || length(a)>3L || !a[2] %in% c("0.0.1","0.0.3"))
        stop("Usage: Rscript --vanilla runtime_install.R NEW_LIBRARY 0.0.1|0.0.3 [SOURCE_DIRECTORY]")
    dest <- file.path(normalizePath(dirname(a[1]),mustWork=TRUE),basename(a[1]))
    if (file.exists(dest)) stop("Select a new private library directory")
    stage <- tempfile(".sme-install-",tmpdir=dirname(dest))
    cache <- tempfile("sme-src-")
    dir.create(stage,mode="0700")
    dir.create(cache,mode="0700")
    on.exit(unlink(c(stage,cache),recursive=TRUE),add=TRUE)
    .libPaths(c(stage,.libPaths()))
    Sys.setenv(R_LIBS=paste(.libPaths(),collapse=.Platform$path.sep))
    options(repos=c(CRAN="https://cloud.r-project.org"),timeout=max(600,getOption("timeout")))
    offline <- length(a)==3L
    if (!requireNamespace("digest",quietly=TRUE)) {
        if (offline) stop("Install digest to verify source checksums")
        install.packages("digest",lib=stage)
    }
    if (!requireNamespace("mvMAPIT",quietly=TRUE)) stop("Set R_LIBS to an mvMAPIT library. See tools/literature/mvmapit/runtime_install.R")
    if (!requireNamespace("Rhdf5lib",quietly=TRUE)) {
        if (offline) stop("Install Bioconductor Rhdf5lib before offline setup")
        if (!requireNamespace("BiocManager",quietly=TRUE)) install.packages("BiocManager",lib=stage)
        BiocManager::install("Rhdf5lib",lib=stage,ask=FALSE,update=FALSE)
    }
    pkg <- if(a[2]=="0.0.1") "sme" else "smer"
    versions <- c(vroom="1.7.1",genio="1.1.2",HighFive="3.3.0",sme="0.0.1",smer="0.0.3")
    hashes <- c(vroom="7d64f6227fdac3ee64c506654bb1d919e407f92fc2d0d5a2398dbb83001e8790",
                genio="f4ad6737a9f5cdfea8ac4f9ed8df33fac3c01b15d75e6c71ebceee8ab647fd47",
                HighFive="15b8c3b3788c27d75923167c3c7e9995415dbc962c7839128ef2c759a084fadb",
                sme="b0efbd0e7091e304e73eea1787732281dc57d3bb4ea447fb840fb93ce87386e8",
                smer="446d07925ab4b095976ea147df8a3ea073e02147643f3dcdd2d2d23e0c89cc26")
    packages <- c("vroom","genio",if(pkg=="smer") "HighFive",pkg)
    for (name in packages) {
        if (name!=pkg && identical(try(as.character(packageVersion(name)),silent=TRUE),unname(versions[name]))) next
        b <- sprintf("%s_%s.tar.gz",name,versions[name])
        f <- file.path(if(offline) a[3] else cache,b)
        if (!offline && name=="sme") {
            zip <- file.path(cache,"P242.zip")
            download.file("https://zenodo.org/api/records/15733563/files/jdstamp%2Fsme-supplementary-v0.0.2.zip/content",zip,mode="wb")
            if(digest::digest(file=zip,algo="sha256")!="09fa64d25c2a52fe1cc1267b6bb0ec9370a9f692b7a150c2bec6b78d9036cb36")
                stop("Incorrect P242 DOI archive")
            member <- "jdstamp-sme-supplementary-38d6b5d/sme_0.0.1.tar.gz"
            unzip(zip,files=member,exdir=cache)
            f <- file.path(cache,member)
        } else if (!offline) {
            for (url in paste0("https://cloud.r-project.org/src/contrib/",c("",paste0("Archive/",name,"/")),b)) {
                ok <- try(download.file(url,f,mode="wb"),silent=TRUE)
                if(identical(ok,0L)) break
            }
        }
        if(!file.exists(f) || digest::digest(file=f,algo="sha256")!=hashes[name])
            stop("Missing or incorrect ",b,". Restore sources using ORIGINAL-REFERENCES.json")
        untar(f,files=paste0(name,"/DESCRIPTION"),exdir=cache)
        desc <- read.dcf(file.path(cache,name,"DESCRIPTION"))
        deps <- unlist(strsplit(paste(desc[,intersect(colnames(desc),c("Imports","Depends","LinkingTo"))],collapse=","),","))
        required <- setdiff(trimws(sub("\\s*\\(.*","",deps)),"R")
        missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
        if(length(missing)) {
            if(offline) stop("Provide installed dependencies via R_LIBS: ",paste(missing,collapse=", "))
            install.packages(missing,lib=stage,dependencies=c("Depends","Imports","LinkingTo"))
        }
        rc <- system2(file.path(R.home("bin"),"R"),c("CMD","INSTALL","-l",shQuote(stage),shQuote(normalizePath(f))))
        if(rc!=0L) stop("Failed to compile ",name,". Inspect compiler/HDF5 diagnostics and ORIGINAL.md")
    }
    saveRDS(list(package=pkg,version=a[2],source_sha256=hashes[packages],R=R.version.string),file.path(stage,"source-receipt.rds"))
    if(!file.rename(stage,dest)) stop("Unable to publish private library")
    check <- paste0(".libPaths(c(",encodeString(dest,quote='"'),",.libPaths()));loadNamespace('",pkg,
                    "');stopifnot(as.character(packageVersion('",pkg,"'))=='",a[2],"')")
    if(system2(file.path(R.home("bin"),"Rscript"),c("--vanilla","-e",shQuote(check)))!=0L)
        stop("Final namespace load failed. Inspect ",dest," before retrying in a fresh directory")
    cat("Verified",pkg,a[2],"in",dest,"\n")
}
main(commandArgs(trailingOnly=TRUE))
