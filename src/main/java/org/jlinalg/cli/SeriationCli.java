/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.EigenDecomposition;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R021 trajectory heatmap preparation. No changes to the order of matched genes before seriation. */
final class SeriationCli {
    private SeriationCli() {}

    private static final String HELP = """
            seriation trajectory --input GENES.tsv --time CELLS.tsv --rscript EXE --out NEW
              [--method Spectral|OLO] [--timeout 300]
              Supply gene rows, a gene column first, and one column per cell. Supply cell and
              pseudotime columns for the same cells with at least 12 distinct time values.
              R smooth.spline(df=12) and seriation order genes by Euclidean distance.
            seriation order --input SMOOTHED.tsv --out NEW
              Java Spectral ordering of prepared gene rows. Column order is preserved.
              Spectral is the package distance default. The R021 paper did not name a method.
              A spectral axis can reverse. Inspect order.tsv and ordered.tsv before plotting.
              SKIP3. Restore input files or install seriation in the R library used by Rscript.
              FAIL2. Check identifiers, finite values, time and provider messages. Use fresh output.
              See docs/literature/seriation.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean fit = args[0].equals("trajectory");
            if (!fit && !args[0].equals("order")) throw new IllegalArgumentException("Choose trajectory or order");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),fit
                    ? Set.of("input","time","rscript","timeout","method","out") : Set.of("input","out"));
            return VariantScoreAnalysis.execute("seriation",args[0],opts,out,err,(dir,m,w) -> {
                Pin matrix = input(opts,"input");
                m.put("input_sha256",matrix.sha256());
                var genes = new ArrayList<String>();
                var values = new ArrayList<double[]>();
                List<String> cells;
                try (var data = open(matrix.path(),"gene")) {
                    var header = data.getHeaderNames();
                    if (!header.get(0).equals("gene") || header.size()<3)
                        throw new IOException("Put gene first and include at least two cell columns");
                    cells = new ArrayList<>(header.subList(1,header.size()));
                    var seen = new HashSet<String>();
                    for (var row : data) {
                        String gene = field(row,"gene");
                        if (!seen.add(gene)) throw new IOException("Duplicate gene " + gene);
                        genes.add(gene);
                        double[] y = new double[cells.size()];
                        for (int i=0; i<y.length; i++) y[i] = number(field(row,cells.get(i)),cells.get(i));
                        values.add(y);
                    }
                }
                matrix.check();
                if (genes.size()<3) throw new IOException("Supply at least three selected genes");
                m.put("genes",genes.size());
                m.put("cells",cells.size());
                m.put("distance","euclidean");
                String method = opts.getOrDefault("method","Spectral");
                if (!Set.of("Spectral","OLO").contains(method)) throw new IOException("Choose Spectral or OLO");
                m.put("method",method);
                int[] order;
                if (fit) {
                    Pin times = input(opts,"time");
                    m.put("time_sha256",times.sha256());
                    m.put("target_df",12);
                    order = trajectory(opts,dir,times.path(),cells,values,method,w);
                    times.check();
                    w.add("R021 did not specify distance or method. Review Euclidean " + method + " before comparing heatmaps.");
                } else order = spectral(values);
                if (method.equals("Spectral")) w.add("Spectral direction can reverse across solvers. Check known markers before assigning biological direction.");
                write(dir,genes,cells,values,order,fit);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See seriation --help.");
            return 2;
        }
    }

    // seriation 1.3.0 seriate_dist_spectral uses the unnormalized Laplacian of 1/(1+d).
    private static int[] spectral(List<double[]> values) throws IOException {
        int n = values.size();
        double[][] lap = new double[n][n];
        for (int i=0; i<n; i++) {
            double[] x = values.get(i);
            for (int j=0; j<i; j++) {
                double sum = 0;
                double[] y = values.get(j);
                for (int k=0; k<x.length; k++) {
                    double d = x[k]-y[k];
                    sum += d*d;
                }
                if (!Double.isFinite(sum)) throw new IOException("Distance overflow. Check expression units.");
                double weight = 1/(1+Math.sqrt(sum));
                lap[i][j] = lap[j][i] = -weight;
                lap[i][i] += weight;
                lap[j][j] += weight;
            }
        }
        EigenDecomposition eig = new EigenDecomposition(new Array2DRowRealMatrix(lap,false));
        // Commons Math returns eigenvalues in descending order.
        double second = eig.getRealEigenvalue(n-2);
        double gap = Math.min(second-eig.getRealEigenvalue(n-1),eig.getRealEigenvalue(n-3)-second);
        if (!(gap>1e-12*eig.getRealEigenvalue(0)))
            throw new IOException("Ambiguous spectral axis. Check for indistinguishable gene profiles.");
        double[] axis = eig.getEigenvector(n-2).toArray();
        return java.util.stream.IntStream.range(0,n).boxed().sorted(Comparator.comparingDouble(i -> axis[i]))
                .mapToInt(Integer::intValue).toArray();
    }

    private static int[] trajectory(Map<String,String> opts, Path dir, Path times, List<String> cells,
                                    List<double[]> values, String method, List<String> warnings) throws Exception {
        Map<String,Double> byCell = new HashMap<>();
        try (var t = open(times,"cell","pseudotime")) {
            for (var row : t) {
                String id = field(row,"cell");
                if (byCell.put(id,number(field(row,"pseudotime"),"pseudotime"))!=null)
                    throw new IOException("Duplicate cell in pseudotime table " + id);
            }
        }
        if (!byCell.keySet().equals(new HashSet<>(cells))) throw new IOException("Match all cell names exactly");
        if (new HashSet<>(byCell.values()).size()<12) throw new IOException("Supply at least 12 distinct pseudotimes for df=12");
        List<String> inputOrder = new ArrayList<>(cells);
        cells.sort(Comparator.comparingDouble(byCell::get));
        try (var t = output(dir,"cells.tsv","cell","pseudotime")) {
            for (String id : cells) t.printRecord(id,byCell.get(id));
        }
        // Pass only numbers to R. Keep the original names, including numeric-looking IDs, in Java.
        try (var t = Files.newBufferedWriter(dir.resolve("times.txt"));
             var y = Files.newBufferedWriter(dir.resolve("expression.txt"))) {
            for (String id : inputOrder) t.write(byCell.get(id)+"\n");
            for (double[] gene : values) {
                for (int i=0; i<gene.length; i++) {
                    if (i>0) y.write('\t');
                    y.write(Double.toString(gene[i]));
                }
                y.write('\n');
            }
        }
        Path log = dir.resolve("provider.log");
        Path script = Files.writeString(dir.resolve("trajectory.R"),PROVIDER);
        String exe = FollowupSupport.executable(FollowupSupport.required(opts,"rscript"));
        int rc = process(List.of(exe,"--vanilla",script.toString(),method),log,dir,
                FollowupSupport.integer(opts,"timeout",300,1,604800));
        if (rc==3) throw new VariantScoreAnalysis.Unavailable("Install seriation and its dependencies in R_LIBS_USER for the selected Rscript");
        if (rc!=0) throw new IOException("Check trajectory inputs and R dependencies. R exited " + rc + ". " + diagnostic(log));
        Path result = dir.resolve("result.txt"), versions = dir.resolve("versions.txt");
        if (!Files.isRegularFile(result) || !Files.isRegularFile(versions) || Files.size(versions)==0)
            throw new IOException("R returned incomplete seriation output");
        int[] permutation = new int[values.size()];
        boolean[] seen = new boolean[permutation.length];
        try (var input = Files.newBufferedReader(result)) {
            for (int rank=0; rank<permutation.length; rank++) {
                String line = input.readLine();
                if (line==null) throw new IOException("R returned too few genes");
                String[] fields = line.split("\t",-1);
                if (fields.length!=cells.size()+1) throw new IOException("Wrong number of fitted cells");
                int gene = positive(fields[0],"returned gene index")-1;
                if (gene>=seen.length || seen[gene]) throw new IOException("Invalid returned gene order");
                seen[gene] = true;
                permutation[rank] = gene;
                for (int i=0; i<cells.size(); i++) values.get(gene)[i] = number(fields[i+1],"spline fit");
            }
            if (input.readLine()!=null) throw new IOException("R returned too many genes");
        }
        if (Files.size(log)>0) warnings.add("Review provider.log for R messages and warnings.");
        for (String name : List.of("expression.txt","times.txt","result.txt")) Files.delete(dir.resolve(name));
        return permutation;
    }

    private static final String PROVIDER = """
            if (!requireNamespace("seriation",quietly=TRUE)) quit(status=3)
            method <- commandArgs(TRUE)[1]
            times <- scan("times.txt",quiet=TRUE)
            x <- matrix(scan("expression.txt",quiet=TRUE),ncol=length(times),byrow=TRUE)
            at <- sort(times)
            smoothed <- t(vapply(seq_len(nrow(x)),function(i) {
                fit <- stats::smooth.spline(times,x[i,],df=12)
                if (length(fit$x) < 12 || abs(fit$df-12) > 0.1)
                    stop("Check distinct pseudotimes. The smoothing spline could not achieve df=12")
                predict(fit,at)$y
            },numeric(length(times))))
            stopifnot(all(is.finite(smoothed)))
            d <- dist(smoothed,method="euclidean")
            if (max(d)==0) stop("No distinct fitted profiles to order")
            o <- seriation::get_order(seriation::seriate(d,method=method))
            options(digits=17)
            write.table(cbind(o,smoothed[o,,drop=FALSE]),"result.txt",quote=FALSE,sep="\\t",
                        row.names=FALSE,col.names=FALSE)
            writeLines(c(R.version.string,paste("seriation",packageVersion("seriation"))),"versions.txt")
            """;

    private static void write(Path dir, List<String> genes, List<String> cells, List<double[]> value,
                              int[] order, boolean fit) throws IOException {
        var names = new ArrayList<>(cells);
        names.add(0,"gene");
        String[] header = names.toArray(String[]::new);
        try (var rows = output(dir,"order.tsv","rank","gene","input_row");
             var matrix = output(dir,"ordered.tsv",header);
             var original = fit ? output(dir,"smoothed.tsv",header) : null) {
            for (int i=0; i<order.length; i++) {
                int j = order[i];
                rows.printRecord(i+1,genes.get(j),j+1);
                matrix.printRecord(record(genes.get(j),value.get(j)));
                if (original!=null) original.printRecord(record(genes.get(i),value.get(i)));
            }
        }
    }

    private static Object[] record(String name, double[] row) {
        Object[] fields = new Object[row.length+1];
        fields[0] = name;
        for (int i=0; i<row.length; i++) fields[i+1] = row[i];
        return fields;
    }
}
