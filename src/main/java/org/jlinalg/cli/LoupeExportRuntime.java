/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.jlinalg.cli.VariantScoreAnalysis.Unavailable;
import static org.jlinalg.cli.FollowupSupport.hash;

/** Local R Matrix handoff. Only explicit export requests reach the user's installed package. */
final class LoupeExportRuntime {
    private LoupeExportRuntime() {}

    static void invoke(Path r, Path converter, Path seurat, Path prepared, Path scratch, Path dir,
                       int timeout, Map<String,Object> meta) throws IOException, InterruptedException {
        boolean export = converter != null;
        String mode = !export ? "prepare" : seurat == null ? "matrix" : "seurat";
        Path script = Files.writeString(scratch.resolve("bridge.R"),BRIDGE);
        meta.put("bridge_sha256",hash(script));
        var cmd = new ArrayList<>(List.of(r.toString(),"--vanilla","bridge.R",mode,prepared.toAbsolutePath().toString()));
        if (export) cmd.add(converter.toString());
        if (seurat != null) cmd.add(seurat.toString());
        var process = new ProcessBuilder(cmd).directory(scratch.toFile());
        var env = process.environment();
        for (String key : List.of("TEMP","TMPDIR","TMP")) env.put(key,scratch.toAbsolutePath().toString());
        for (String key : List.of("R_PROFILE","R_PROFILE_USER","R_ENVIRON","R_ENVIRON_USER")) env.remove(key);
        process.redirectError(ProcessBuilder.Redirect.DISCARD);
        process.redirectOutput(ProcessBuilder.Redirect.DISCARD);
        Process child;
        try {
            child = process.start();
        } catch (IOException problem) {
            throw new Unavailable("Cannot start Rscript. Check --rscript and local execution permissions");
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("R process timed out. Check input size and --timeout");
        } finally {
            if (child.isAlive()) {
                child.descendants().forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                child.waitFor(10,TimeUnit.SECONDS);
            }
        }
        switch (child.exitValue()) {
            case 0 -> { }
            case 3 -> throw new Unavailable("Install R Matrix if permitted or omit --rscript for native preparation");
            case 4 -> throw new Unavailable("Supply your licensed LoupeR 1.1.4 installation and configure the converter "
                    + "and agreement privately in the selected R library");
            case 5 -> throw new IOException("Cannot build the sparse R object. Check matrix dimensions, labels and R Matrix");
            case 6 -> throw new IOException("The supplied trusted RDS could not be read as a Seurat object");
            case 7 -> throw new IOException("LoupeR conversion failed. Check your license, setup, converter and barcode requirements");
            case 8 -> throw new IOException("R could not activate UTF-8. Configure an available UTF-8 locale or prepare without Rscript");
            default -> throw new IOException("Rscript failed. Check local R packages, available space and input permissions");
        }
        String name = export ? "atlas.cloupe" : "loupe-inputs.rds";
        Path product = scratch.resolve(name);
        if (!Files.isRegularFile(product,LinkOption.NOFOLLOW_LINKS) || Files.size(product) == 0)
            throw new IOException("Missing or empty expected product " + name);
        var receipt = scratch.resolve("receipt.txt");
        if (!Files.isRegularFile(receipt,LinkOption.NOFOLLOW_LINKS) || Files.size(receipt)>200)
            throw new IOException("Missing or invalid R completion record");
        String[] values = Files.readString(receipt).strip().split("\t",-1);
        if (values.length != 5 || !mode.equals(values[0]) || !values[1].matches("[0-9.]+")
                || !values[2].matches("[0-9.-]+") || !(export ? "1.1.4" : "-").equals(values[3])
                || !values[4].matches("[0-9]+"))
            throw new IOException("Unexpected R runtime or mode. Verify the requested packages");
        meta.put("r_version",values[1]);
        meta.put("matrix_version",values[2]);
        meta.put("louper_version",values[3]);
        meta.put("runtime_warnings",Integer.parseInt(values[4]));
        meta.put("product_sha256",hash(product));
        Files.move(product,dir.resolve(name));
    }

    private static final String BRIDGE = """
            args <- commandArgs(trailingOnly=TRUE)
            mode <- args[[1]]
            root <- args[[2]]
            stopCode <- function(code) quit(save="no", status=code, runLast=FALSE)
            versionOf <- function(pkg) as.character(utils::packageVersion(pkg))
            # Change only this R process if its inherited locale cannot represent the prepared labels.
            if (mode!="seurat" && !isTRUE(l10n_info()[["UTF-8"]])) {
              target <- if (.Platform$OS.type=="windows") ".UTF-8" else "C.UTF-8"
              suppressWarnings(Sys.setlocale("LC_CTYPE",target))
              if (!isTRUE(l10n_info()[["UTF-8"]])) stopCode(8L)
            }
            warningCount <- 0L
            loadTable <- function(name, header=TRUE) {
              utils::read.delim(file.path(root, name), header=header, sep="\\t", quote="",
                comment.char="", colClasses="character", check.names=FALSE, na.strings=NULL,
                stringsAsFactors=FALSE, fileEncoding="UTF-8", fill=FALSE)
            }
            readData <- function() {
              features <- loadTable("features.tsv", FALSE)[[1]]
              ids <- loadTable("barcodes.tsv", FALSE)[[1]]
              x <- methods::as(Matrix::readMM(file.path(root, "matrix.mtx")), "CsparseMatrix")
              stopifnot(inherits(x,"dgCMatrix"), nrow(x)==length(features), ncol(x)==length(ids),
                        !anyDuplicated(ids), !anyDuplicated(features))
              dimnames(x) <- list(features,ids)
              groups <- embeddings <- list()
              if (file.exists(file.path(root,"clusters.tsv"))) {
                z <- loadTable("clusters.tsv")
                stopifnot(identical(z[[1]],ids))
                for (i in 2:ncol(z)) {
                  label <- z[[i]]
                  f <- factor(label, levels=unique(label))
                  names(f) <- ids
                  groups[[names(z)[i]]] <- f
                }
              }
              if (file.exists(file.path(root,"projections.tsv"))) {
                z <- loadTable("projections.tsv")
                stopifnot(identical(z[[1]],ids))
                for (i in seq.int(2,ncol(z)-1,by=2)) {
                  m <- cbind(as.numeric(z[[i]]),as.numeric(z[[i+1]]))
                  stopifnot(all(is.finite(m)))
                  dimnames(m) <- list(ids,names(z)[c(i,i+1)])
                  embeddings[[sub("_1$","",names(z)[i])]] <- m
                }
              }
              list(count_mat=x, clusters=groups, projections=embeddings, feature_ids=features)
            }
            withCallingHandlers({
              if (!requireNamespace("Matrix",quietly=TRUE)) stopCode(3L)
              if (mode != "prepare") {
                if (!isTRUE(tryCatch(versionOf("loupeR")=="1.1.4",error=function(e) FALSE))
                    || !requireNamespace("loupeR",quietly=TRUE)) stopCode(4L)
                if (!isTRUE(tryCatch(getFromNamespace("needs_setup","loupeR")(args[[3]])$success,
                                     error=function(e) FALSE))) stopCode(4L)
              }
              if (mode=="seurat") {
                obj <- tryCatch(readRDS(args[[4]]),error=function(e) stopCode(6L))
                if (!methods::is(obj,"Seurat")) stopCode(6L)
              } else {
                inputs <- tryCatch(readData(),error=function(e) stopCode(5L),warning=function(w) stopCode(5L))
              }
              if (mode=="prepare") {
                saveRDS(inputs,"loupe-inputs.rds",compress=FALSE)
              } else {
                ok <- tryCatch({
                  if (mode=="seurat") {
                    loupeR::create_loupe_from_seurat(obj, output_dir=getwd(), output_name="atlas",
                      executable_path=args[[3]], force=FALSE)
                  } else {
                    loupeR::create_loupe(count_mat=inputs$count_mat, clusters=inputs$clusters,
                      projections=inputs$projections, feature_ids=inputs$feature_ids,
                      output_dir=getwd(), output_name="atlas", executable_path=args[[3]], force=FALSE)
                  }
                },error=function(e) stopCode(7L))
                if (!isTRUE(ok)) stopCode(7L)
              }
            }, warning=function(w) {
              warningCount <<- warningCount + 1L
              invokeRestart("muffleWarning")
            })
            receipt <- c(mode, as.character(getRversion()), versionOf("Matrix"),
                         if (mode=="prepare") "-" else versionOf("loupeR"), warningCount)
            writeLines(paste(receipt, collapse="\\t"),"receipt.txt")
            """;
}
