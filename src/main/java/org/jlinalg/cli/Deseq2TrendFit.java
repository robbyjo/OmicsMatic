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
        String fit = opts.get("fit");
        if (!Set.of("parametric","mean","local").contains(fit))
            throw new IOException("Choose --fit parametric, mean or local");
        String r = opts.get("rscript");
        if (r == null || !Files.isExecutable(Path.of(r)) || !Files.isRegularFile(Path.of(r)))
            throw new VariantScoreAnalysis.Unavailable("Supply --rscript with an installed R 4.6.1 and DESeq2 1.52.0 or use --trend");
        var cmd = new ArrayList<>(List.of(Path.of(r).toAbsolutePath().toString(),"--vanilla","fit.R",fit,
                Double.toString(maximum)));
        if (opts.containsKey("libraries")) {
            for (String item : opts.get("libraries").split(java.io.File.pathSeparator, -1)) {
                if (item.isBlank() || !Files.isDirectory(Path.of(item)))
                    throw new VariantScoreAnalysis.Unavailable("Restore each --libraries directory or use --trend");
                cmd.add(Path.of(item).toAbsolutePath().toString());
            }
        }
        int timeout = positive(opts.getOrDefault("timeout","3600"),"timeout");
        int[] subset = opts.containsKey("nsub") ? Deseq2Vst.subset(means, positive(opts.get("nsub"),"nsub")) : null;
        int size = subset == null ? means.length : subset.length;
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
        Path log = scratch.resolve("messages.txt");
        int rc = process(cmd,log,scratch,timeout);
        if (rc == 3) throw new VariantScoreAnalysis.Unavailable(
                "Load R 4.6.1 with DESeq2 1.52.0 and all dependencies. Check --libraries or supply --trend");
        if (rc != 0) throw new IOException("DESeq2 dispersion fitting failed. Check replication and fit settings. "+diagnostic(log));
        if (Files.size(log) != 0) {
            Files.move(log,dir.resolve("fit-messages.txt"));
            warnings.add("Review DESeq2 output in fit-messages.txt before interpretation.");
        }
        Files.move(scratch.resolve("trend.tsv"),dir.resolve("trend.tsv"));
        Files.move(scratch.resolve("session.txt"),dir.resolve("session.txt"));
        FollowupSupport.removeTree(scratch);
    }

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
            sizeFactors(dds) <- samples[[1]]
            dds <- estimateDispersionsGeneEst(dds,quiet=TRUE)
            dds <- estimateDispersionsFit(dds,fitType=args[1],quiet=TRUE)
            trend <- dispersionFunction(dds)
            type <- attr(trend,"fitType")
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
