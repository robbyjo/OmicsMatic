/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Classify observed single-cell tag counts with the externally installed upstream package. */
final class Demultiplex2Cli {
    private static final String HELP = """
            demultiplex2 classify-original --input CELL_BY_TAG.tsv[.gz] --out NEW
              [--edition auto|git-tag|zenodo] [--rscript PATH] [--r-library DIR] [--timeout-seconds 3600]
              [--init-cos-cut 0.5] [--prob-cut 0.5] [--max-iter 30] [--converge-threshold 0.001]
              [--min-cell-fit 10] [--max-cell-fit 10000] [--min-quantile-fit 0.05] [--max-quantile-fit 0.95]
              [--seed 1] [--residual-type pearson|rqr]
            Header: cell and unique tag names; rows contain nonnegative integer UMI counts.
            Invokes unmodified deMULTIplex2 1.0.1. Zero-total cells are omitted by source.
            Failed tags can yield zero posterior probabilities. Check WARNINGS.md and coefficients.tsv.
            See docs/literature/demultiplex2/ORIGINAL.md for the two authentic releases.
            """;
    private static final Set<String> OPTIONS = Set.of("input","out","edition","rscript","r-library","timeout-seconds",
            "init-cos-cut","prob-cut","max-iter","converge-threshold","min-cell-fit","max-cell-fit",
            "min-quantile-fit","max-quantile-fit","seed","residual-type");
    private Demultiplex2Cli() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if(args.length==0 || Set.of("--help","-h","help").contains(args[0])){
            out.print(HELP);out.print(Demultiplex2Native.HELP);return 0;
        }
        if(args[0].equals("classify")) return Demultiplex2Native.run(args,out,err);
        if(!args[0].equals("classify-original")){err.println("FAIL2. Unknown operation. See demultiplex2 --help.");return 2;}
        if(Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")){out.print(HELP);return 0;}
        try {
            Map<String,String> o=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            return VariantScoreAnalysis.execute("demultiplex2",args[0],o,out,err,(work,m,warnings)->fit(o,work,m,warnings));
        } catch(IllegalArgumentException e){err.println("FAIL2. "+e.getMessage()+". See demultiplex2 classify-original --help.");return 2;}
    }

    private static double fraction(Map<String,String> o,String key,double fallback) {
        double v=FollowupSupport.finite(o.getOrDefault(key,Double.toString(fallback)),key);
        if(v<0 || v>1) throw new IllegalArgumentException("--"+key+" must be in [0,1]");
        return v;
    }
    private static void fit(Map<String,String> o, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path file=Path.of(FollowupSupport.required(o,"input")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(file) || !Files.isReadable(file))
            throw new VariantScoreAnalysis.Unavailable("Restore the readable --input tag count matrix " + file);
        manifest.put("input_sha256",FollowupSupport.hash(file));
        var arguments=new ArrayList<>(List.of(file.toString(),work.toAbsolutePath().toString()));
        var libs=new ArrayList<String>();
        if(o.containsKey("r-library")){
            for(String v:o.get("r-library").split(Pattern.quote(File.pathSeparator),-1)){
                Path dir=Path.of(v).toAbsolutePath().normalize();
                if(v.isBlank() || !Files.isDirectory(dir)) throw new VariantScoreAnalysis.Unavailable("Restore --r-library directory "+v);
                libs.add(dir.toString());
            }
        }
        arguments.add(String.join(File.pathSeparator,libs));
        String edition=o.getOrDefault("edition","auto"), residual=o.getOrDefault("residual-type","pearson");
        if(!Set.of("auto","git-tag","zenodo").contains(edition)) throw new IllegalArgumentException("Choose --edition auto, git-tag or zenodo");
        if(!Set.of("pearson","rqr").contains(residual)) throw new IllegalArgumentException("Choose --residual-type pearson or rqr");
        int minCells=FollowupSupport.integer(o,"min-cell-fit",10,1,Integer.MAX_VALUE);
        int maxCells=FollowupSupport.integer(o,"max-cell-fit",10000,minCells,Integer.MAX_VALUE);
        double minQ=fraction(o,"min-quantile-fit",0.05), maxQ=fraction(o,"max-quantile-fit",0.95);
        double threshold=FollowupSupport.finite(o.getOrDefault("converge-threshold","0.001"),"converge-threshold");
        if(minQ>=maxQ || threshold<=0) throw new IllegalArgumentException("Require min-quantile-fit < max-quantile-fit and positive converge-threshold");
        arguments.addAll(List.of(edition,residual,String.valueOf(fraction(o,"init-cos-cut",0.5)),String.valueOf(fraction(o,"prob-cut",0.5)),
                String.valueOf(FollowupSupport.integer(o,"max-iter",30,1,Integer.MAX_VALUE)),String.valueOf(threshold),
                String.valueOf(minCells),String.valueOf(maxCells),String.valueOf(minQ),String.valueOf(maxQ),
                String.valueOf(FollowupSupport.integer(o,"seed",1,0,Integer.MAX_VALUE))));
        var products=new ArrayList<>(List.of("original.rds","runtime.tsv","summary.tsv","assignments.tsv","coefficients.tsv","posterior.tsv","pearson-residuals.tsv","omitted-cells.tsv"));
        if (residual.equals("rqr")) products.add("rqr-residuals.tsv");
        int seconds = FollowupSupport.integer(o, "timeout-seconds", 3600, 1, Integer.MAX_VALUE);
        Path script = work.resolve("original.R");
        try (var stream = Demultiplex2Cli.class.getResourceAsStream("/org/jlinalg/demultiplex2/original.R")) {
            if (stream == null) throw new IOException("Rebuild the JAR with the deMULTIplex2 worker");
            Files.copy(stream, script);
        }
        manifest.put("provider", "deMULTIplex2 1.0.1 (verified edition in runtime.tsv)");
        manifest.put("worker_sha256", FollowupSupport.hash(script));
        var cmd = new ArrayList<>(List.of(FollowupSupport.executable(o.getOrDefault("rscript", "Rscript")),
                "--vanilla", script.toAbsolutePath().toString()));
        cmd.addAll(arguments);
        Path log = work.getParent().resolve("upstream.log");
        Process child;
        try {
            child = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start Rscript. Supply --rscript PATH and install deMULTIplex2 1.0.1");
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(seconds, TimeUnit.SECONDS)) throw new IOException("R timed out. Review upstream.log or increase --timeout-seconds");
        } finally {
            if (child.isAlive()) {
                child.descendants().forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                child.waitFor();
            }
            Files.deleteIfExists(script);
        }
        String last = "";
        try (var reader = Files.newBufferedReader(log)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.startsWith("WARNING. ")) warnings.add(line.substring(9));
                if (!line.isBlank()) last = line.strip();
            }
        }
        if (child.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(last);
        if (child.exitValue() != 0) throw new IOException("deMULTIplex2 exited " + child.exitValue() + ". " + last + ". See upstream.log");
        for (String name : products) {
            Path f = work.resolve(name);
            if (!Files.isRegularFile(f) || Files.size(f) == 0) throw new IOException("Missing deMULTIplex2 output " + name);
            manifest.put(name + "_sha256", FollowupSupport.hash(f));
        }
    }
}
