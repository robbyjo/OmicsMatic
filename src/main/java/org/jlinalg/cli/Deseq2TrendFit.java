/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.Deseq2Vst;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Optional, dispersion-only R bridge. The transformation itself stays in Java. */
final class Deseq2TrendFit {
    private Deseq2TrendFit() {}

    static void run(Map<String,String> opts, Path dir, Deseq2NormalizationCli.Counts counts,
                    double[] factors, double[] means, double maximum, int[] groups,
                    Map<String,Object> meta, List<String> warnings) throws Exception {
        run(opts,dir,counts,factors,means,maximum,groups,meta,warnings,false,null);
    }

    static void rlog(Map<String,String> opts, Path dir, Deseq2NormalizationCli.Counts counts,
                     double[] factors, double[][] offsets, int[] groups, Map<String,Object> meta,
                     List<String> warnings) throws Exception {
        run(opts,dir,counts,factors,null,0,groups,meta,warnings,true,offsets);
    }

    private static void run(Map<String,String> opts, Path dir, Deseq2NormalizationCli.Counts counts,
                            double[] factors, double[] means, double maximum, int[] groups,
                            Map<String,Object> meta, List<String> warnings, boolean rlog,
                            double[][] offsets) throws Exception {
        String fallback = rlog ? "--dispersions" : "--trend";
        String fit = opts.get("fit");
        if (!Set.of("parametric","mean","local").contains(fit))
            throw new IOException("Choose --fit parametric, mean or local");
        String r = opts.get("rscript");
        if (r == null || !Files.isExecutable(Path.of(r)) || !Files.isRegularFile(Path.of(r)))
            throw new VariantScoreAnalysis.Unavailable("Supply --rscript with an installed R 4.6.1 and DESeq2 1.52.0 or use "+fallback);
        var cmd = new ArrayList<>(List.of(Path.of(r).toAbsolutePath().toString(),"--vanilla","fit.R",fit,
                rlog ? "rlog" : Double.toString(maximum)));
        if (opts.containsKey("libraries")) {
            for (String item : opts.get("libraries").split(java.io.File.pathSeparator, -1)) {
                if (item.isBlank() || !Files.isDirectory(Path.of(item)))
                    throw new VariantScoreAnalysis.Unavailable("Restore each --libraries directory or use "+fallback);
                cmd.add(Path.of(item).toAbsolutePath().toString());
            }
        }
        int timeout = positive(opts.getOrDefault("timeout","3600"),"timeout");
        int[] subset = opts.containsKey("nsub") ? Deseq2Vst.subset(means, positive(opts.get("nsub"),"nsub")) : null;
        int size = subset == null ? counts.values().length : subset.length;
        meta.put("fit_rows",size);
        meta.put("requested_fit",fit);
        meta.put("design",groups == null ? "~1" : "~group");
        meta.put("fit_method",subset == null ? "full" : "vst subset");
        Path scratch = Files.createDirectory(dir.resolve("private"));
        Path code = Files.writeString(scratch.resolve("fit.R"), SCRIPT);
        meta.put("worker_sha256",FollowupSupport.hash(code));
        // Transport by position. Sample and feature identifiers never enter the R parser.
        try (var w = Files.newBufferedWriter(scratch.resolve("counts.txt"));
             var order = Files.newBufferedWriter(dir.resolve("fit-rows.tsv"))) {
            order.write("gene\n");
            for (int i = 0; i < size; i++) {
                int row = subset == null ? i : subset[i];
                order.write(counts.genes().get(row)+"\n");
                int[] values = counts.values()[row];
                for (int j = 0; j < values.length; j++) {
                    if (j > 0) w.write('\t');
                    w.write(Integer.toString(values[j]));
                }
                w.write('\n');
            }
        }
        try (var w = Files.newBufferedWriter(scratch.resolve("samples.txt"))) {
            for (int j = 0; j < factors.length; j++)
                w.write(factors[j]+"\t"+(groups == null ? 0 : groups[j])+"\n");
        }
        if (offsets != null) {
            try (var w = Files.newBufferedWriter(scratch.resolve("offsets.txt"))) {
                for (double[] row : offsets) {
                    for (double x : row) w.write(x+"\t");
                    w.write('\n');
                }
            }
        }
        if (rlog && offsets == null && !opts.containsKey("factors"))
            Files.writeString(scratch.resolve("estimate.txt"),opts.getOrDefault("type","ratio")+"\n");
        Path log = scratch.resolve("messages.txt");
        int rc = process(cmd,log,scratch,timeout);
        if (rc == 3) throw new VariantScoreAnalysis.Unavailable(
                "Load R 4.6.1 with DESeq2 1.52.0 and all dependencies. Check --libraries or supply "+fallback);
        if (rc != 0) throw new IOException("DESeq2 dispersion fitting failed. Check replication and fit settings. "+diagnostic(log));
        if (Files.size(log) != 0) {
            Files.move(log,dir.resolve("fit-messages.txt"));
            warnings.add("Review DESeq2 output in fit-messages.txt before interpretation.");
        }
        if (rlog) {
            String type = Files.readString(scratch.resolve("type.txt")).strip();
            if (!Set.of("mean","local","parametric").contains(type)) throw new IOException("Unknown rlog fit type");
            meta.put("actual_fit",type);
            if (Files.exists(scratch.resolve("estimate.txt"))) {
                var actual = Files.readAllLines(scratch.resolve("estimated.txt"));
                if (actual.size() != factors.length) throw new IOException("Incomplete fitted size factors");
                for (int j = 0; j < factors.length; j++) factors[j] = number(actual.get(j),"fitted size factor");
            }
            Files.move(scratch.resolve("disp-fit.txt"),dir.resolve("disp-fit.txt"));
        } else {
            Files.move(scratch.resolve("trend.tsv"),dir.resolve("trend.tsv"));
        }
        Files.move(scratch.resolve("session.txt"),dir.resolve("session.txt"));
        if (!rlog) FollowupSupport.removeTree(scratch);
    }

    // A fit at the iteration cap can amplify tiny differences in the last
    // coefficients. Replay just those rows under the exact upstream QR solver.
    static void replay(Path dir, Map<String,String> opts, Map<String,Object> meta,
                       List<String> warnings, int[] steps, double[] intercept, Double prior) throws Exception {
        Path scratch = dir.resolve("private");
        if (Arrays.stream(steps).anyMatch(n -> n == 100)) {
            try (var w = Files.newBufferedWriter(scratch.resolve("limits.txt"))) {
                for (int i = 0; i < steps.length; i++) if (steps[i] == 100) w.write((i+1)+"\n");
            }
            if (intercept != null) {
                try (var w = Files.newBufferedWriter(scratch.resolve("intercept.txt"))) {
                    for (double a : intercept) w.write(Double.isFinite(a) ? a+"\n" : "-Inf\n");
                }
            }
            if (prior != null) Files.writeString(scratch.resolve("prior.txt"),prior+"\n");
            Path code = Files.writeString(scratch.resolve("replay.R"),REPLAY);
            meta.put("replay_sha256",FollowupSupport.hash(code));
            var cmd = new ArrayList<>(List.of(Path.of(opts.get("rscript")).toAbsolutePath().toString(),
                    "--vanilla","replay.R"));
            if (opts.containsKey("libraries"))
                for (String lib : opts.get("libraries").split(java.io.File.pathSeparator,-1))
                    cmd.add(Path.of(lib).toAbsolutePath().toString());
            Path log = scratch.resolve("replay-messages.txt");
            int rc = process(cmd,log,scratch,positive(opts.getOrDefault("timeout","3600"),"timeout"));
            if (rc == 3) throw new VariantScoreAnalysis.Unavailable("Restore the DESeq2 1.52.0 replay runtime");
            if (rc != 0) throw new IOException("DESeq2 replay failed. "+diagnostic(log));
            if (Files.size(log) != 0) {
                Files.move(log,dir.resolve("replay-messages.txt"));
                warnings.add("Review DESeq2 messages in replay-messages.txt.");
            }
            meta.put("replay_prior",number(Files.readString(scratch.resolve("used.txt")).strip(),"replay prior"));
            Files.move(scratch.resolve("replayed.txt"),dir.resolve("replayed.txt"));
        }
        FollowupSupport.removeTree(scratch);
    }

    private static final String REPLAY = """
            args <- commandArgs(TRUE)
            if (length(args)) .libPaths(c(args,.libPaths()))
            ready <- tryCatch({
              suppressPackageStartupMessages(library(DESeq2))
              as.character(getRversion())=="4.6.1" && as.character(packageVersion("DESeq2"))=="1.52.0"
            },error=function(e) FALSE)
            if (!ready) quit(status=3)
            d <- readRDS("fitted.rds")
            idx <- scan("limits.txt",integer(),quiet=TRUE)
            fixed <- file.exists("intercept.txt")
            if (fixed) a <- scan("intercept.txt",numeric(),quiet=TRUE)
            if (file.exists("prior.txt")) {
              v <- scan("prior.txt",numeric(),quiet=TRUE)
            } else {
              # The training prior depends on all eligible rows, including
              # those whose coefficients already converged in Java.
              active <- if (fixed) is.finite(a) else !mcols(d)$allZero
              full <- d[active,]
              if (fixed) {
                nf <- normalizationFactors(full)
                if (is.null(nf)) nf <- matrix(rep(sizeFactors(full),each=nrow(full)),nrow=nrow(full))
                normalizationFactors(full) <- nf * 2^a[active]
              }
              means <- mcols(full)$baseMean
              diffs <- log2(counts(full,normalized=TRUE)+0.5) - log2(means+0.5)
              w <- 1/(1/means+mcols(full)$dispFit)
              v <- DESeq2:::matchWeightedUpperQuantileForVariance(as.numeric(diffs),rep(w,ncol(full)))
            }
            stopifnot(length(v)==1L,is.finite(v),v>0)
            z <- if (fixed) DESeq2:::rlogData(d[idx,],intercept=a[idx],betaPriorVar=v) else
                              DESeq2:::rlogData(d[idx,],betaPriorVar=v)
            b <- if (fixed) a[idx] else as.numeric(attr(z,"intercept"))
            stopifnot(all(is.finite(z)),length(b)==length(idx),all(is.finite(b)))
            writeLines(sprintf("%.17g",v),"used.txt")
            fields <- lapply(seq_len(ncol(z)),function(j) sprintf("%.17g",z[,j]))
            writeLines(do.call(paste,c(list(idx,sprintf("%.17g",b)),fields,sep="\\t")),"replayed.txt")
            """;

    private static final String SCRIPT = """
            args <- commandArgs(TRUE)
            if (length(args)>2) .libPaths(c(args[-c(1,2)],.libPaths()))
            ready <- tryCatch({
              suppressPackageStartupMessages(library(DESeq2))
              as.character(getRversion())=="4.6.1" && as.character(packageVersion("DESeq2"))=="1.52.0"
            }, error=function(e) FALSE)
            if (!ready) quit(status=3)
            options(warn=1)
            samples <- read.table("samples.txt",colClasses=c("numeric","integer"))
            values <- matrix(scan("counts.txt",integer(),quiet=TRUE),ncol=nrow(samples),byrow=TRUE)
            colnames(values) <- paste0("s",seq_len(ncol(values)))
            rownames(values) <- paste0("g",seq_len(nrow(values)))
            info <- data.frame(group=factor(samples[[2]]),row.names=colnames(values))
            design <- if (all(samples[[2]]==0)) ~1 else ~group
            dds <- DESeqDataSetFromMatrix(values,info,design)
            if (file.exists("offsets.txt")) {
              nf <- matrix(scan("offsets.txt",numeric(),quiet=TRUE),ncol=nrow(samples),byrow=TRUE)
              normalizationFactors(dds) <- nf
            } else if (file.exists("estimate.txt")) {
              dds <- estimateSizeFactors(dds,type=readLines("estimate.txt"))
              writeLines(sprintf("%.17g",sizeFactors(dds)),"estimated.txt")
            } else sizeFactors(dds) <- samples[[1]]
            dds <- estimateDispersionsGeneEst(dds,quiet=TRUE)
            dds <- estimateDispersionsFit(dds,fitType=args[1],quiet=TRUE)
            trend <- dispersionFunction(dds)
            type <- attr(trend,"fitType")
            if (args[2]=="rlog") {
              saveRDS(dds,"fitted.rds",compress=FALSE)
              writeLines(type,"type.txt")
              writeLines(sprintf("%.17g",mcols(dds)$dispFit),"disp-fit.txt")
              capture.output(sessionInfo(),file="session.txt")
              quit(status=0)
            }
            if (type=="parametric") {
              params <- attr(trend,"coefficients")[c("asymptDisp","extraPois")]
            } else if (type=="mean") {
              params <- c(mean=unname(attr(trend,"mean")))
            } else if (type=="local") {
              upper <- as.numeric(args[2])
              x <- sinh(seq(0,asinh(upper),length.out=1000))[-1]
              params <- c(max_normalized=upper,setNames(trend(x),paste0("d",seq_along(x))))
            } else stop("Unsupported dispersion trend")
            stopifnot(all(is.finite(params)))
            write.table(data.frame(fit=type,parameter=names(params),value=sprintf("%.17g",params)),
                        "trend.tsv",sep="\\t",row.names=FALSE,quote=FALSE)
            capture.output(sessionInfo(),file="session.txt")
            """;
}
