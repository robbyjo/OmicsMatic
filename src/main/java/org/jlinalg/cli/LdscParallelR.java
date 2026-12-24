/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.LdscParallel;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Optional R sampling and MINRES backend. No package installs or user scripts. */
final class LdscParallelR {
    private LdscParallelR() {}

    private static final String SCRIPT = """
        args <- commandArgs(TRUE)
        n <- as.integer(args[1])
        r <- as.integer(args[2])
        diagonal <- args[3]=="true"
        factors <- args[4]=="true"
        standardized <- args[5]=="true"
        pkgs <- c(if(r>0) "MASS", if(factors) c("Matrix","psych"))
        for (pkg in pkgs) {
          if (!requireNamespace(pkg,quietly=TRUE)) {
            message("Missing R package ",pkg,". Restore the package in R_LIBS.")
            quit(save="no",status=3L)
          }
        }
        writeLines(c(R.version.string, vapply(pkgs, function(x)
          paste(x,as.character(packageVersion(x))), "")), "versions.txt")
        readmat <- function(path, k) {
          x <- scan(path,what=double(),quiet=TRUE)
          stopifnot(length(x)==k*k,all(is.finite(x)))
          matrix(x,k,k,byrow=TRUE)
        }
        S <- readmat("matrix.txt",n)
        N <- n*(n+1)/2
        if (r>0) V <- readmat("sampling.txt",N)
        D <- diag(if (standardized) rep(1,n) else diag(S))
        lower <- lower.tri(D,diag=TRUE)
        mu <- D[lower]
        f <- file("output.tsv",open="wt")
        emit <- function(mode, i, values) {
          if (!all(is.finite(values))) stop("Nonfinite output from ",mode)
          writeLines(paste(c(mode,i,sprintf("%.17g",values)),collapse="\\t"),f)
        }
        minres <- function(x) {
          fixed <- Matrix::nearPD(x,corr=TRUE)
          if (!fixed$converged) warning("nearPD did not converge")
          fit <- psych::fa(as.matrix(fixed$mat), fm="minres", nfactors=1,
                           SMC=FALSE,warnings=FALSE,rotate="none")
          fit$values
        }
        set.seed(as.integer(args[6]), kind="Mersenne-Twister",normal.kind="Inversion")
        for (fa in if (factors) c(FALSE,TRUE) else FALSE) {
          if (fa) emit("OBSERVED",0,minres(S))
          if (r==0) next
          for (d in if (diagonal) c(FALSE,TRUE) else FALSE) {
            sigma <- if (d) diag(diag(V)) else V
            mode <- paste0(if (fa) "FA_" else "", if (d) "DIAGONAL" else "FULL")
            for (i in seq_len(r)) {
              sampled <- MASS::mvrnorm(1,mu,sigma)
              if (fa) {
                x <- matrix(0,n,n)
                x[lower] <- sampled
                x[upper.tri(x)] <- t(x)[upper.tri(x)]
                sampled <- minres(x)
              }
              emit(mode,i,sampled)
            }
          }
        }
        close(f)
        """;

    private static void write(Path path, double[][] a) throws IOException {
        try (var out=Files.newBufferedWriter(path)) {
            for (double[] row:a) for (double x:row) {
                out.write(Double.toString(x));
                out.newLine();
            }
        }
    }

    private static double[] read(BufferedReader in,String mode,int index,int size) throws IOException {
        String line=GenomicsemData.line(in,1<<20);
        if (line==null) throw new IOException("Missing R result at " + mode + " " + index);
        String[] f=line.split("\t",-1);
        if (f.length!=size+2 || !f[0].equals(mode) || !f[1].equals(Integer.toString(index)))
            throw new IOException("Check R result dimensions at " + mode + " " + index);
        double[] values=new double[size];
        for (int j=0;j<size;j++) values[j]=GenomicsemData.numeric(f[2+j]);
        return values;
    }

    static double[] calculate(Path dir, Map<String,String> opts, Map<String,Object> manifest,
                              List<String> warnings, double[][] s, double[][] v, LdscParallelCli.Plan p,
                              Map<String,double[][]> samples) throws Exception {
        var exe=input(opts,"rscript");
        Path scratch=Files.createDirectory(dir.resolve("backend"));
        Path log=dir.resolve("factor-runtime.log");
        Path script=Files.writeString(scratch.resolve("run.R"),SCRIPT);
        write(scratch.resolve("matrix.txt"),s);
        if (v!=null) write(scratch.resolve("sampling.txt"),v);
        int timeout=FollowupSupport.integer(opts,"timeout",3600,1,86400);
        int code=process(List.of(exe.path().toString(),"--vanilla","run.R",Integer.toString(s.length),
                Integer.toString(p.r()),Boolean.toString(p.diagonal()),Boolean.toString(p.fa()),
                Boolean.toString(p.p150()),Integer.toString(p.seed())),log,scratch,timeout);
        if (code==3) throw new VariantScoreAnalysis.Unavailable(diagnostic(log));
        if (code!=0) throw new IOException("R exited " + code + ". " + diagnostic(log));
        exe.check();
        if (!exe.sha256().equals(FollowupSupport.hash(exe.path()))) throw new IOException("Rscript changed");
        if (Files.size(log)>0) warnings.add("R emitted diagnostics. Check factor-runtime.log for package, convergence or numerical warnings.");
        manifest.put("rscript_sha256",exe.sha256());
        manifest.put("r_code_sha256",FollowupSupport.hash(script));
        manifest.put("r_versions",Files.readAllLines(scratch.resolve("versions.txt")));
        double[] faValues=null;
        int n=s.length;
        try (var in=Files.newBufferedReader(scratch.resolve("output.tsv"))) {
            for (boolean factor:new boolean[]{false,true}) {
                if (factor) {
                    if (!p.fa()) break;
                    faValues=read(in,"OBSERVED",0,n);
                }
                if (p.r()==0) continue;
                for (String name:List.of("FULL","DIAGONAL")) {
                    if (name.equals("DIAGONAL") && !p.diagonal()) continue;
                    String mode=factor ? "FA_"+name : name;
                    double[][] draws=new double[p.r()][];
                    for (int i=0;i<p.r();i++) {
                        double[] values=read(in,mode,i+1,factor ? n : n*(n+1)/2);
                        draws[i]=factor ? values : LdscParallel.packedValues(values,n);
                    }
                    samples.put(mode,draws);
                }
            }
            if (in.readLine()!=null) throw new IOException("Unexpected extra R results");
        }
        FollowupSupport.removeTree(scratch);
        return faValues;
    }
}
