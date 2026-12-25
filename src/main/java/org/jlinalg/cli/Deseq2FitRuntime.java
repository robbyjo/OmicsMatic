/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.Deseq2Fit.Estimate;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Batch only the rows requiring DESeq2's own fallback. The optional dispersion
 * phase always receives the entire count family, before per-row inference. */
final class Deseq2FitRuntime implements AutoCloseable {
    private final Map<String,String> options;
    private final Path products;
    private final Map<String,Object> manifest;
    private final List<String> warnings;
    private final double minmu;
    private Pin frozen;

    @Override public void close() throws IOException {
        if (frozen!=null) Files.deleteIfExists(frozen.path());
    }

    Deseq2FitRuntime(Map<String,String> options, Path products, Map<String,Object> manifest,
                     List<String> warnings, double minmu) {
        this.options=options;
        this.products=products;
        this.manifest=manifest;
        this.warnings=warnings;
        this.minmu=minmu;
    }

    void compute(String stage, String mode, double[][] design, int[][] counts, double[][] factors,
                 double[] dispersion, List<Integer> indices, Estimate[] results) throws Exception {
        String need = mode.equals("retry") ? indices.size()+" "+stage+" fits require the optimizer"
                : "Estimating dispersions requires DESeq2";
        if (!options.containsKey("rscript"))
            throw new VariantScoreAnalysis.Unavailable(need+". Supply --rscript PATH with DESeq2 1.52.0 in R_LIBS"
                    +" or run the original analysis. Keep the complete testing family");
        var executable = input(options,"rscript");
        Path dir = Files.createDirectory(products.resolve("private-"+stage)).toAbsolutePath();
        try {
            Path worker=dir.resolve("worker.R");
            try (var in = Deseq2FitRuntime.class.getResourceAsStream("/org/jlinalg/omics/deseq2_fit.R")) {
                if (in==null) throw new IOException("Restore the packaged DESeq2 fit worker");
                Files.copy(in,worker);
            }
            manifest.put("rscript_sha256",executable.sha256());
            manifest.put("worker_sha256",FollowupSupport.hash(worker));
            try (var d=Files.newBufferedWriter(dir.resolve("design.tsv"));
                 var y=Files.newBufferedWriter(dir.resolve("counts.tsv"));
                 var nf=Files.newBufferedWriter(dir.resolve("factors.tsv"));
                 var disp=Files.newBufferedWriter(dir.resolve("dispersion.tsv"))) {
                for (double[] row : design) line(d,row);
                for (int i : indices) {
                    for (int j=0;j<counts[i].length;j++) {
                        if (j!=0) y.write('\t');
                        y.write(Integer.toString(counts[i][j]));
                    }
                    y.newLine();
                    line(nf,factors[i]);
                    if (results!=null) {
                        disp.write(Double.toString(dispersion[i]));
                        disp.newLine();
                    }
                }
            }
            // Only the dispersion worker in this invocation can supply a trend.
            // Never read a serialized R object from a CLI argument or a previous run.
            boolean freeze=stage.equals("dispersion") &&
                    !options.getOrDefault("min-replicates-for-replace","off").equals("off");
            Path trend=dir.resolve("trend.rds");
            if (mode.equals("refit")) {
                if (frozen==null) throw new IOException("Missing original dispersion trend");
                frozen.check();
                Files.move(frozen.path(),trend);
                if (!FollowupSupport.hash(trend).equals(frozen.sha256()))
                    throw new IOException("Original dispersion trend changed during refitting");
                frozen=null;
            }
            Path log=products.resolve(stage+"-R.log").toAbsolutePath();
            var command=List.of(executable.path().toString(),"--vanilla",worker.toString(),mode,
                    dir.toString(),Double.toString(stage.startsWith("refit") ? 0.5 : minmu),
                    options.containsKey("normalization-factors") ? "matrix" : "sample", freeze ? "freeze" : "plain");
            int exit=process(command,log,dir,FollowupSupport.integer(options,"timeout",600,1,86400));
            executable.check();
            String tail=diagnostic(log);
            if (exit==3) throw new VariantScoreAnalysis.Unavailable("Configure DESeq2 1.52.0 in R_LIBS. "+tail);
            if (exit!=0) throw new IOException("DESeq2 "+stage+" exited "+exit+". "+tail);
            if (!Files.isRegularFile(dir.resolve("metadata.tsv")) || !Files.isRegularFile(dir.resolve("response.tsv")))
                throw new IOException("Incomplete DESeq2 worker output");
            var meta=new LinkedHashMap<String,String>();
            for (String s : Files.readAllLines(dir.resolve("metadata.tsv"))) {
                String[] fields=s.split("\\t",-1);
                if (fields.length!=2 || meta.put(fields[0],fields[1])!=null)
                    throw new IOException("Invalid worker metadata");
            }
            if (!"1.52.0".equals(meta.get("DESeq2_version")) || !mode.equals(meta.get("mode"))
                    || !meta.containsKey("R_version") || !meta.containsKey("actual_fit_type"))
                throw new IOException("Unexpected DESeq2 version or mode");
            manifest.put(stage+"_runtime",meta);
            warnings.add("DESeq2 1.52.0 ran "+stage+" for "+indices.size()+" rows. Inspect "+log.getFileName()
                    +" and confirm the reported fit type ("+meta.get("actual_fit_type")+").");
            if (!tail.isBlank()) warnings.add("R diagnostics for "+stage+". "+tail);
            read(dir.resolve("response.tsv"),indices,design,counts,dispersion,results);
            if (freeze) {
                if (!Files.isRegularFile(trend,LinkOption.NOFOLLOW_LINKS))
                    throw new IOException("Missing DESeq2 dispersion trend for refitting");
                frozen=Pin.read(Files.move(trend,products.resolve("private-trend.rds")));
            }
        } finally {
            FollowupSupport.removeTree(dir);
        }
    }

    private static void line(BufferedWriter out,double[] row) throws IOException {
        for (int j=0;j<row.length;j++) {
            if (j>0) out.write('\t');
            out.write(Double.toString(row[j]));
        }
        out.newLine();
    }

    private static void read(Path file,List<Integer> indices,double[][] x,int[][] y,
                             double[] dispersion,Estimate[] results) throws IOException {
        int n=x.length,p=x[0].length;
        try (var input=Files.newBufferedReader(file)) {
            int serial=0;
            for (int i : indices) {
                String line=input.readLine();
                if (line==null) throw new IOException("Incomplete DESeq2 response");
                String[] f=line.split("\\t",-1);
                if (f.length!=(results==null ? 2 : 3+2*p+2*n) || !Integer.toString(++serial).equals(f[0]))
                    throw new IOException("Unexpected DESeq2 response row "+serial);
                if (results==null) {
                    if ("NA".equals(f[1]) && Arrays.stream(y[i]).allMatch(v->v==0)) dispersion[i]=Double.NaN;
                    else if (!((dispersion[i]=number(f[1],"dispersion"))>0))
                        throw new IOException("Nonpositive estimated dispersion");
                } else {
                    double[] b=new double[p],se=new double[p],mu=new double[n],hat=new double[n];
                    for (int j=0;j<p;j++) {
                        b[j]=number(f[3+j],"beta");
                        se[j]=number(f[3+p+j],"se");
                        if (se[j]<=0) throw new IOException("Invalid optimizer uncertainty");
                    }
                    for (int j=0;j<n;j++) {
                        mu[j]=number(f[3+2*p+j],"mu");
                        hat[j]=number(f[3+2*p+n+j],"hat");
                        if (mu[j]<=0 || hat[j]<0 || hat[j]>1+1e-8)
                            throw new IOException("Invalid optimizer mean or leverage");
                    }
                    results[i]=new Estimate(b,se,mu,hat,number(f[2],"log likelihood"),positive(f[1],"iterations"));
                }
            }
            if (input.readLine()!=null) throw new IOException("Extra DESeq2 response rows");
        }
    }
}
