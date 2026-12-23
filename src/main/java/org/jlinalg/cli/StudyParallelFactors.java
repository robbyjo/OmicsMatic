/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Park et al. factor spectra. Only numeric triangles enter the R process. */
final class StudyParallelFactors {
    private StudyParallelFactors() {}
    private static final String SETUP = "Skip FA unless Rscript, Matrix and psych are available. "
            + "Install them if permitted and pass --rscript FILE. PCA answers a different question";
    private static final String DRIVER = """
            if (!requireNamespace("Matrix",quietly=TRUE) || !requireNamespace("psych",quietly=TRUE))
                quit(status=3)
            options(warn=1, digits=17)
            n <- as.integer(commandArgs(trailingOnly=TRUE)[1])
            x <- as.matrix(read.delim("input.tsv",header=FALSE,colClasses="numeric",quote="",comment.char=""))
            stopifnot(ncol(x)==n*(n+1)/2, all(is.finite(x)))
            out <- file("result.tsv","wt")
            for (k in seq_len(nrow(x))) {
                a <- matrix(0,n,n)
                a[lower.tri(a,diag=TRUE)] <- x[k,]
                a[upper.tri(a)] <- t(a)[upper.tri(a)]
                smooth <- Matrix::nearPD(a,corr=TRUE)
                if (!isTRUE(smooth$converged)) stop("nearPD failed at draw ",k-1)
                b <- as.matrix(smooth$mat)
                fit <- psych::fa(b,nfactors=1,fm="minres",SMC=FALSE,rotate="none",warnings=FALSE)
                v <- fit$values
                if (length(v)!=n || !all(is.finite(v))) stop("Invalid spectrum at draw ",k-1)
                writeLines(paste(c(k-1,sprintf("%.17g",c(norm(a-b,"F"),v))),collapse="\\t"),out)
            }
            close(out)
            writeLines(c(R.version.string,as.character(packageVersion("Matrix")),
                         as.character(packageVersion("psych"))),"version.txt")
            """;

    static Path runtime(Map<String,String> opts) throws IOException {
        Path r = Path.of(opts.getOrDefault("rscript","")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(r) || !Files.isExecutable(r)) throw new VariantScoreAnalysis.Unavailable(SETUP);
        return r;
    }

    static double[][] fit(Path r, int timeout, Path dir, int n, double[][] triangles, boolean audit,
                          Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path tmp = Files.createDirectory(dir.resolve("minres"));
        Path log = dir.resolve("runtime.log");
        try (var out = Files.newBufferedWriter(tmp.resolve("input.tsv"))) {
            for (double[] x : triangles) {
                for (int i = 0; i < x.length; i++) {
                    if (i != 0) out.write('\t');
                    out.write(Double.toString(x[i]));
                }
                out.newLine();
            }
        }
        Path script = Files.writeString(tmp.resolve("fit.R"), DRIVER);
        manifest.put("driver_sha256",FollowupSupport.hash(script));
        int rc = process(List.of(r.toString(),"--vanilla","fit.R",Integer.toString(n)),log,tmp,timeout);
        if (rc == 3) throw new VariantScoreAnalysis.Unavailable(SETUP);
        if (rc != 0 || !Files.isRegularFile(tmp.resolve("version.txt")) || !Files.isRegularFile(tmp.resolve("result.tsv")))
            throw new IOException("MINRES failed. Check nearPD convergence, scaling and R packages. " + diagnostic(log));
        var version = Files.readAllLines(tmp.resolve("version.txt"));
        if (version.size() != 3 || !version.get(0).startsWith("R version ") || version.stream().anyMatch(String::isBlank))
            throw new IOException("Missing MINRES runtime versions");
        manifest.put("R",version.get(0));
        manifest.put("Matrix",version.get(1));
        manifest.put("psych",version.get(2));
        double[][] spectra = new double[triangles.length][n];
        try (var in = Files.newBufferedReader(tmp.resolve("result.tsv"));
             var out = VariantScoreAnalysis.output(dir,"smoothing.tsv","draw","frobenius_change")) {
            for (int i = 0; i < spectra.length; i++) {
                String line = in.readLine();
                String[] fields = line == null ? new String[0] : line.split("\t",-1);
                if (fields.length != n + 2 || !fields[0].equals(Integer.toString(i)))
                    throw new IOException("Incomplete or reordered MINRES output at draw " + i);
                double delta = number(fields[1],"nearPD change");
                if (delta < 0) throw new IOException("Invalid nearPD change");
                out.printRecord(i,delta);
                for (int j = 0; j < n; j++) spectra[i][j] = number(fields[j+2],"MINRES value");
            }
            if (in.readLine() != null) throw new IOException("Unexpected MINRES rows");
        }
        if (audit) Files.move(tmp.resolve("input.tsv"),dir.resolve("triangles.tsv"));
        FollowupSupport.removeTree(tmp);
        warnings.add("FA uses nearPD on observed and simulated matrices. Inspect smoothing.tsv, especially draw 0.");
        if (Files.size(log) > 0) warnings.add("Read runtime.log for R diagnostics before selecting factors.");
        return spectra;
    }
}
