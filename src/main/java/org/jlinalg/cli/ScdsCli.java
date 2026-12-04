/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.sequence.SparseCounts;
import org.jlinalg.singlecell.ScdsCxds;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class ScdsCli {
    static final String HELP = """
        scds --sample NAME --matrix COUNTS.mtx --features FEATURES.tsv --barcodes BARCODES.tsv
             --method cxds|bcds|hybrid --calls none|estimate|NUMBER --out NEW_DIRECTORY
             [--ntop 500] [--bin-threshold 0] [--rounds tune|INTEGER] [--simulation-ratio 1]
             [--seed 1] [--rscript PATH] [--timeout-minutes 120]
        Supply raw UMI counts for one capture/sample. Native CXDS scores and numeric cutoffs require Java.
        BCDS, hybrid and estimated calls also require original scds 1.18.0 and XGBoost 1.7.6.1.
        Use scores.tsv for all cells and kept-barcodes.tsv for a requested classification.
        Exit 3 skips a missing runtime. Exit 2 reports an unsuccessful analysis.
        """;
    private static final String ACTION = "For R methods install the pinned Linux environment from tools/literature/scds_studies/scds-linux-64.lock and set --rscript to its bin/Rscript. Check counts and settings, then retry with a new output directory.";

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (Arrays.equals(args,new String[]{"--help"})) { out.print(HELP); return 0; }
        try {
            var opts=options(args,Set.of("sample","matrix","features","barcodes","method","calls","out","ntop",
                    "bin-threshold","rounds","simulation-ratio","seed","rscript","timeout-minutes"));
            int[] status={0};
            externalTransaction(opts,"scds",(dir,manifest) -> {
                Path work=Files.createDirectory(dir.resolve("work"));
                try {
                    fit(opts,dir,work,manifest,err);
                    manifest.put("results_admitted",true);
                } catch (Exception failure) {
                    for (String partial : List.of("scores.tsv","selected-genes.tsv","kept-barcodes.tsv","thresholds.tsv","session.txt"))
                        Files.deleteIfExists(dir.resolve(partial));
                    status[0]=failure instanceof MissingRuntime ? 3 : 2;
                    String message=(status[0]==3 ? "SKIPPED: " : "ERROR: ")+failure.getMessage()+"\n"+ACTION;
                    Files.writeString(dir.resolve("WARNINGS.md"),message+"\n");
                    err.println(message);
                    manifest.put("results_admitted",false);
                } finally {
                    // Canonical counts and provisional results are internal to this invocation.
                    try (var paths=Files.walk(work)) {
                        for (var path : paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(path);
                    }
                }
            });
            if (status[0]==0) out.println("Completed scds for "+opts.get("sample")+" in "+opts.get("out"));
            return status[0];
        } catch (Exception failure) {
            err.println("ERROR: "+failure.getMessage()+"\nSee scds --help.");
            return 2;
        }
    }

    private static void fit(Map<String,String> o,Path dir,Path work,Map<String,Object> manifest,PrintStream err) throws Exception {
        String sample=required(o,"sample"), method=required(o,"method"), calls=required(o,"calls");
        require(!sample.isBlank() && sample.chars().noneMatch(Character::isISOControl),"Invalid sample label");
        require(Set.of("cxds","bcds","hybrid").contains(method),"Unknown scoring method");
        Double cut=null;
        if (!Set.of("none","estimate").contains(calls)) cut=finite(calls);
        boolean boost=!method.equals("cxds"), cx=!method.equals("bcds");
        require(boost || (!o.containsKey("rounds") && !o.containsKey("simulation-ratio")),"Boosting settings require BCDS or hybrid");
        require(cx || !o.containsKey("bin-threshold"),"Bin threshold applies only to CXDS or hybrid");
        double bin=finite(o.getOrDefault("bin-threshold","0")), ratio=finite(o.getOrDefault("simulation-ratio","1"));
        require(ratio>0,"Simulation ratio must be positive");
        String rounds=o.getOrDefault("rounds","tune");
        if (!rounds.equals("tune")) require(Integer.parseInt(rounds)>0,"Rounds must be positive");
        int top=integer(o,"ntop",500,2,Integer.MAX_VALUE), seed=integer(o,"seed",1,0,Integer.MAX_VALUE);
        boolean original=boost || calls.equals("estimate");
        Path input=work.resolve("input");
        Map<String,String> hashes=new TreeMap<>();
        for (String k:List.of("matrix","features","barcodes")) hashes.put(k,hash(Path.of(required(o,k))));
        var data=SparseCounts.canonicalize(Path.of(o.get("matrix")),Path.of(o.get("features")),Path.of(o.get("barcodes")),
                input,SparseCounts.Kind.RAW_UMI,"Gene Expression",250000);
        int n=data.cells().size();
        require(n>=2 && top<=data.features().size(),"Need at least two cells and ntop no greater than the number of RNA features");
        if (boost) require(ratio*n>=1 && ratio*n<=Integer.MAX_VALUE-n,"Invalid simulated cell count");
        if (original) runOriginal(o,work,dir,method,top,bin,calls,rounds,seed,ratio);
        ScdsCxds.Result nativeResult=cx ? ScdsCxds.score(input.resolve("matrix.mtx"),data.features().size(),n,top,bin) : null;
        if (cx) {
            try (var selected=Files.newBufferedWriter(work.resolve("selected-genes.tsv"))) {
                selected.write("rank\tfeature\tdetected_cells\n");
                for (int j=0;j<top;j++) {
                    int g=nativeResult.genes()[j];
                    selected.write((j+1)+"\t"+data.features().get(g).id()+"\t"+nativeResult.detected()[g]+"\n");
                }
            }
        }
        int flagged=0;
        boolean classify=!calls.equals("none");
        try (var raw=original ? Files.newBufferedReader(work.resolve("upstream.tsv")) : null;
             var scores=Files.newBufferedWriter(work.resolve("scores.tsv"));
             var kept=classify ? Files.newBufferedWriter(work.resolve("kept-barcodes.tsv")) : null) {
            if (original) require("cell\tcxds\tbcds\thybrid\tcall".equals(raw.readLine()),"Missing upstream score header");
            scores.write("sample\tbarcode\tcxds\tbcds\thybrid\tscore\tdoublet\n");
            for (int i=0;i<n;i++) {
                String[] f=original ? Objects.toString(raw.readLine(),"").split("\t",-1) : null;
                String id=data.cells().get(i);
                if (original) require(f.length==5 && id.equals(f[0]),"Upstream cell order differs or outputs are incomplete");
                double x=cx ? nativeResult.scores()[i] : 0;
                if (cx && original) require(Math.abs(finite(f[1])-x)<=1e-8+1e-9*Math.abs(x),"Native and original CXDS scores disagree for "+id);
                double b=boost ? finite(f[2]) : 0, h=method.equals("hybrid") ? finite(f[3]) : 0;
                double score=switch(method) {case "hybrid" -> h; case "bcds" -> b; default -> x;};
                boolean flag=false;
                if (calls.equals("estimate")) {
                    require(Set.of("TRUE","FALSE").contains(f[4]),"Upstream did not produce a doublet call");
                    flag=f[4].equals("TRUE");
                } else if (cut!=null) flag=score>=cut;
                if (flag) flagged++;
                else if (classify) kept.write(id+"\n");
                scores.write(String.join("\t",sample,id,cx ? Double.toString(x) : "NA",boost ? Double.toString(b) : "NA",
                        method.equals("hybrid") ? Double.toString(h) : "NA",Double.toString(score),classify ? Boolean.toString(flag) : "NA")+"\n");
            }
            if (original) require(raw.readLine()==null,"Unexpected extra upstream scores");
        }
        for (var e:hashes.entrySet()) require(hash(Path.of(o.get(e.getKey()))).equals(e.getValue()),"Input changed: "+e.getKey());
        manifest.put("input_sha256",hashes); manifest.put("sample",sample); manifest.put("cells",n);
        manifest.put("rna_features",data.features().size()); manifest.put("excluded_non_rna_features",data.excludedFeatures());
        manifest.put("ntop",top); manifest.put("method",method); manifest.put("calls",calls);
        if (original) { manifest.put("scds_version","1.18.0");manifest.put("seed",seed); }
        if (classify) manifest.put("doublets",flagged);
        List<String> outputs=new ArrayList<>(List.of("scores.tsv"));
        if (cx) outputs.add("selected-genes.tsv");
        if (classify) outputs.add("kept-barcodes.tsv");
        if (calls.equals("estimate")) outputs.add("thresholds.tsv");
        if (original) outputs.add("session.txt");
        for (String name:outputs) require(Files.isRegularFile(work.resolve(name)),"Missing output "+name);
        StringBuilder notes=new StringBuilder();
        if (original) {
            for (String log:List.of("upstream.stderr.log","upstream.stdout.log")) {
                try (var lines=Files.lines(dir.resolve(log))) {
                    if (lines.anyMatch(line -> line.toLowerCase(Locale.ROOT).contains("warning"))) {
                        String message="Original scds emitted a warning. Review "+log+" alongside the per-cell scores.";
                        notes.append(message).append('\n');
                        err.println("WARNING: "+message);
                    }
                }
            }
        }
        notes.append("Doublet scoring applies to this sample only. The papers leave their precise scds threshold and caller combination unspecified. Library size, mitochondrial fraction and other QC criteria require separate measurements.\n");
        Files.writeString(dir.resolve("WARNINGS.md"),notes);
        for (String name:outputs) Files.move(work.resolve(name),dir.resolve(name));
    }

    private static void runOriginal(Map<String,String> o,Path work,Path dir,String method,int top,double bin,
                                    String calls,String rounds,int seed,double ratio) throws Exception {
        Path script=work.resolve("driver.R");
        try (var in=ScdsCli.class.getResourceAsStream("/org/jlinalg/omics/scds.R")) {
            require(in!=null,"Missing packaged R driver"); Files.copy(in,script);
        }
        String r=executable(o.getOrDefault("rscript","Rscript"));
        var pb=new ProcessBuilder(r,"--vanilla",script.toString(),work.toString(),method,String.valueOf(top),String.valueOf(bin),
                calls,rounds,String.valueOf(seed),String.valueOf(ratio));
        pb.redirectOutput(dir.resolve("upstream.stdout.log").toFile());
        pb.redirectError(dir.resolve("upstream.stderr.log").toFile());
        int minutes=integer(o,"timeout-minutes",120,1,10080);
        Process p;
        try { p=pb.start(); } catch (IOException ex) { throw new MissingRuntime("Could not launch "+r+": "+ex.getMessage()); }
        try {
            require(p.waitFor(minutes,TimeUnit.MINUTES),"R analysis timed out. Check the log and --timeout-minutes");
            if (p.exitValue()==3) throw new MissingRuntime("Pinned R packages unavailable. See upstream.stderr.log");
            require(p.exitValue()==0,"scds failed. See upstream.stderr.log for the original error");
        } finally {
            if (p.isAlive()) { p.destroyForcibly();p.waitFor(); }
        }
    }

    private static double finite(String text) throws IOException {
        double x=Double.parseDouble(text);
        require(Double.isFinite(x),"Nonfinite numeric value: "+text);
        return x;
    }
    private static void require(boolean ok,String message) throws IOException { if (!ok) throw new IOException(message); }
    private static final class MissingRuntime extends IOException {
        private static final long serialVersionUID=1L;
        MissingRuntime(String message) { super(message); }
    }
    private ScdsCli() {}
}
