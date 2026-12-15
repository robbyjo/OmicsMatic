/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Original GeneOverlap S4 pair and matrix operations through a selected R installation. */
final class GeneOverlapOriginal {
    static final Set<String> OPTIONS = Set.of("sets-a","sets-b","mode","edition","spec","genome-size",
            "adjust","heatmap","cutoff","log-scale","rscript","library","timeout-seconds");
    private GeneOverlapOriginal() {}

    static List<String> arguments(Map<String,String> o) {
        String mode=o.getOrDefault("mode","matrix");
        String edition=o.getOrDefault("edition","1.34.0");
        if (!Set.of("pair","matrix").contains(mode)) throw new IllegalArgumentException("Choose --mode pair or matrix");
        if (!Set.of("0.99.0","0.99.3","1.34.0","1.50.0").contains(edition))
            throw new IllegalArgumentException("Choose GeneOverlap --edition 0.99.0, 0.99.3, 1.34.0 or 1.50.0");
        if (mode.equals("pair") && !o.containsKey("sets-b"))
            throw new IllegalArgumentException("Provide --sets-b for a pair comparison");
        var flags=new ArrayList<>(List.of("--mode",mode,"--edition",edition));
        if (o.containsKey("genome-size")) {
            int size=FollowupSupport.integer(o,"genome-size",0,0,Integer.MAX_VALUE);
            flags.addAll(List.of("--genome-size",Integer.toString(size)));
        }
        if (o.containsKey("spec")) {
            String species=o.get("spec");
            if (!Set.of("mm9.gene","hg19.gene","rn4.gene").contains(species))
                throw new IllegalArgumentException("Choose --spec mm9.gene, hg19.gene or rn4.gene");
            flags.addAll(List.of("--spec",species));
        }
        if (o.containsKey("adjust")) {
            String method=o.get("adjust");
            if (!Set.of("none","holm","hochberg","hommel","bonferroni","BH","BY","fdr").contains(method))
                throw new IllegalArgumentException("Choose a stats::p.adjust method for --adjust");
            if (!mode.equals("matrix")) throw new IllegalArgumentException("--adjust requires --mode matrix");
            flags.addAll(List.of("--adjust",method));
        }
        if (o.containsKey("heatmap")) {
            String what=o.get("heatmap");
            if (!mode.equals("matrix") || !Set.of("odds.ratio","Jaccard").contains(what))
                throw new IllegalArgumentException("For a matrix choose --heatmap odds.ratio or Jaccard");
            if (o.containsKey("adjust") && !Set.of("none","BH","fdr").contains(o.get("adjust")))
                throw new IllegalArgumentException("The original heatmap supports --adjust BH or none. Run other adjustments separately.");
            flags.addAll(List.of("--heatmap",what));
        }
        if (o.containsKey("cutoff") || o.containsKey("log-scale")) {
            if (!o.containsKey("heatmap")) throw new IllegalArgumentException("--cutoff and --log-scale require a heatmap");
            double cutoff=FollowupSupport.number(o,"cutoff",.05);
            if (!Double.isFinite(cutoff) || cutoff<0 || cutoff>1) throw new IllegalArgumentException("Choose a heatmap --cutoff in [0,1]");
            flags.addAll(List.of("--cutoff",Double.toString(cutoff),"--log-scale",Boolean.toString(FollowupSupport.bool(o,"log-scale",false))));
        }
        return flags;
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var flags=arguments(options);
        var inputs=new LinkedHashMap<String,Path>();
        for (String key:List.of("sets-a","sets-b"))
            if (options.containsKey(key)) inputs.put(key,GgdistData.file(options,key,manifest));
        if (!inputs.containsKey("sets-a")) throw new VariantScoreAnalysis.Unavailable("Supply --sets-a with set and gene columns");
        if (options.containsKey("library")) {
            Path lib=Path.of(FollowupSupport.required(options,"library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Restore the selected --library directory");
            flags.addAll(List.of("--library",lib.toString()));
        }
        int timeout=FollowupSupport.integer(options,"timeout-seconds",3600,1,Integer.MAX_VALUE);
        String r=options.getOrDefault("rscript",System.getenv().getOrDefault("GENEOVERLAP_RSCRIPT","Rscript"));
        if (r.contains("/") || r.contains("\\")) r=Path.of(r).toAbsolutePath().normalize().toString();
        var products=new ArrayList<>(List.of("overlaps.tsv","intersections.tsv","runtime.json"));
        if (options.getOrDefault("mode","matrix").equals("matrix"))
            products.addAll(List.of("p-values.tsv","odds-ratios.tsv","jaccard.tsv","counts.tsv","union-counts.tsv"));
        if (options.containsKey("adjust")) products.add("adjusted-p-values.tsv");
        if (options.containsKey("heatmap")) products.add("heatmap.pdf");
        Path scratch=Files.createTempDirectory(dir,"geneoverlap-");
        Path log=dir.toAbsolutePath().getParent().resolve("geneoverlap.log");
        try {
            Path worker=scratch.resolve("run_geneoverlap.R");
            try (var resource=GeneOverlapOriginal.class.getResourceAsStream("/org/jlinalg/cli/geneoverlap/run_geneoverlap.R")) {
                if (resource==null) throw new IOException("Restore the packaged GeneOverlap R entry point");
                Files.copy(resource,worker);
            }
            var cmd=new ArrayList<>(List.of(r,"--vanilla",worker.toAbsolutePath().toString()));
            cmd.addAll(flags);
            inputs.forEach((key,path)->cmd.addAll(List.of("--"+key,path.toString())));
            int status=execute(cmd,scratch,log,timeout);
            if (status!=0) {
                String detail;
                try (var lines=Files.lines(log,StandardCharsets.UTF_8)) {
                    detail=lines.map(String::strip).filter(s->s.startsWith("SKIP3:") || s.startsWith("FAIL2:"))
                            .reduce((a,b)->b).map(s->s.substring(s.indexOf(':')+1).strip()).orElse("Inspect geneoverlap.log");
                }
                if (status==3) throw new VariantScoreAnalysis.Unavailable(detail);
                throw new IOException("Original GeneOverlap exited "+status+". "+detail);
            }
            for(var item:inputs.entrySet())
                if(!FollowupSupport.hash(item.getValue()).equals(manifest.get(item.getKey()+"_sha256")))
                    throw new IOException("Input changed during GeneOverlap execution: "+item.getValue());
            JsonObject info=JsonParser.parseString(Files.readString(scratch.resolve("runtime.json"))).getAsJsonObject();
            if (!options.getOrDefault("edition","1.34.0").equals(info.get("edition").getAsString()))
                throw new IOException("GeneOverlap result has an unexpected edition. Inspect geneoverlap.log");
            info.getAsJsonArray("warnings").forEach(w->warnings.add(w.getAsString()));
            var hashes=new LinkedHashMap<String,String>();
            for(String name:products) {
                Path file=scratch.resolve(name);
                if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Missing GeneOverlap product: "+name);
                hashes.put(name,FollowupSupport.hash(file));
            }
            for(String name:products) Files.move(scratch.resolve(name),dir.resolve(name));
            manifest.put("runtime",info);manifest.put("output_sha256",hashes);
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }
    private static int execute(List<String> command, Path scratch, Path log, int timeout) throws Exception {
        Process child;
        try {
            ProcessBuilder builder = new ProcessBuilder(command).directory(scratch.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile());
            builder.environment().put("LC_NUMERIC", "C");
            child = builder.start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Provide a working Rscript executable with --rscript and the requested GeneOverlap edition with --library");
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("Original GeneOverlap exceeded --timeout-seconds. Inspect geneoverlap.log or increase the limit");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
            }
        }
    }
}
