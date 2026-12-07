/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class DexSeqOriginal {
    private DexSeqOriginal() {}
    static final Set<String> OPTIONS=Set.of("counts","samples","reference","test","profile","covariates","fit-type","exon-reference",
            "fold-changes","independent-filtering","alternative-counts","abundance","fractions","correct-abundance",
            "release","r-library","rscript","timeout-seconds","out");
    static final List<String> PRODUCTS=List.of("results.tsv","per-gene.tsv","size-factors.tsv","usage.tsv","fractions.tsv","id-map.tsv");
    private static final Set<String> INPUTS=Set.of("counts","samples","alternative-counts","abundance","fractions");

    static void run(Map<String,String> opts,Path dir,Map<String,Object> details,List<String> notes) throws Exception {
        for (String k:List.of("counts","samples","reference","test")) FollowupSupport.required(opts,k);
        if (opts.get("reference").equals(opts.get("test"))) throw new IOException("Reference and test must identify distinct conditions");
        String profile=opts.getOrDefault("profile","standard");
        if (!Set.of("standard","p201").contains(profile)) throw new IOException("--profile must be standard or p201");
        if (!Set.of("parametric","local","mean").contains(opts.getOrDefault("fit-type","parametric")))
            throw new IOException("--fit-type must be parametric, local or mean");
        if (opts.containsKey("exon-reference") && !Set.of("this","others").contains(opts.get("exon-reference")))
            throw new IOException("--exon-reference must be this or others");
        for (String k:List.of("fold-changes","independent-filtering","correct-abundance")) FollowupSupport.bool(opts,k,false);
        if (opts.containsKey("abundance") && opts.containsKey("fractions"))
            throw new IOException("Select one of --abundance and --fractions");
        if (opts.containsKey("correct-abundance") && !opts.containsKey("abundance"))
            throw new IOException("--correct-abundance needs --abundance");
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        var cmd=new ArrayList<>(List.of(FollowupSupport.executable(opts.getOrDefault("rscript","Rscript")),"--vanilla","run.R"));
        var hashes=new LinkedHashMap<String,String>();
        for (var entry:opts.entrySet()) {
            String key=entry.getKey(),value=entry.getValue();
            if (Set.of("out","r-library","rscript","timeout-seconds").contains(key)) continue;
            if (INPUTS.contains(key)) {
                Path path=Path.of(value).toAbsolutePath().normalize();
                if (!Files.exists(path)) throw new NoSuchFileException(path.toString());
                if (!Files.isRegularFile(path) || Files.size(path)==0) throw new IOException("Expected a nonempty --"+key+" table");
                value=path.toString();
                hashes.put(key,FollowupSupport.hash(path));
            }
            cmd.add(key);
            cmd.add(value);
        }
        details.put("input_sha256",hashes);
        Path lib=null;
        if (opts.containsKey("r-library")) {
            lib=Path.of(opts.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(lib)) throw new NoSuchFileException("R library "+lib);
        } else if (System.getenv("R_LIBS_USER")==null) {
            Path local=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","dexseq",
                    opts.getOrDefault("release","1.58.0"),"library");
            if (Files.isDirectory(local.resolve("DEXSeq"))) lib=local;
        }
        Path script=dir.resolve("run.R");
        try (var in=DexSeqOriginal.class.getResourceAsStream("/org/jlinalg/dexseq/run.R")) {
            if (in==null) throw new IOException("Missing packaged DEXSeq R entrypoint");
            Files.copy(in,script);
        }
        try {
            details.put("entrypoint_sha256",FollowupSupport.hash(script));
            var builder=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(dir.resolve("runtime.log").toFile());
            if (lib!=null) builder.environment().put("R_LIBS_USER",lib.toString());
            int code=execute(builder,timeout);
            details.put("r_exit",code);
            Path warnings=dir.resolve("upstream-warnings.txt");
            if (Files.isRegularFile(warnings)) {
                var frequencies=new LinkedHashMap<String,Integer>();
                for (String warning:Files.readAllLines(warnings)) frequencies.merge(warning,1,Integer::sum);
                frequencies.forEach((warning,count)->notes.add(count==1?warning:warning+" ("+count+" occurrences; see upstream-warnings.txt)."));
            }
            if (code!=0) {
                Path error=dir.resolve("source-error.txt");
                String message=Files.isRegularFile(error)?Files.readString(error).strip():"Inspect runtime.log";
                if (code==3) throw new NoSuchFileException(message);
                throw new IOException("Original DEXSeq exited "+code+". "+message);
            }
            check(dir,opts,details);
        } finally {Files.deleteIfExists(script);}
    }

    private static int execute(ProcessBuilder builder,int timeout) throws Exception {
        Process p;
        try {p=builder.start();}
        catch (IOException missing) {throw new NoSuchFileException("Cannot launch --rscript ("+missing.getMessage()+")");}
        try {
            if (!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("DEXSeq exceeded --timeout-seconds="+timeout);
            return p.exitValue();
        } finally {
            if (p.isAlive()) {
                var children=OwnedProcesses.descendants(p).toList();
                children.forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly().waitFor();
                for (var child:children) if (child.isAlive()) child.onExit().get(10,TimeUnit.SECONDS);
            }
        }
    }

    static void check(Path dir,Map<String,String> opts,Map<String,Object> details) throws IOException {
        var required=new ArrayList<>(List.of("original/fit.rds","original/results.rds","per-gene.tsv","id-map.tsv","size-factors.tsv","runtime-versions.txt","model.txt","results.tsv"));
        if (opts.containsKey("abundance") || opts.containsKey("fractions")) required.addAll(List.of("usage.tsv","fractions.tsv"));
        for (String name:required)
            if (!Files.isRegularFile(dir.resolve(name)) || Files.size(dir.resolve(name))==0)
                throw new IOException("Original DEXSeq did not produce "+name);
        var keys=new java.util.HashSet<String>();
        int finite=0;
        try (var reader=Files.newBufferedReader(dir.resolve("results.tsv"))) {
            String[] header=reader.readLine().split("\\t",-1);
            if (header.length<7 || !java.util.Arrays.asList(header).subList(0,7).equals(
                    List.of("groupID","featureID","exonBaseMean","dispersion","stat","pvalue","padj")))
                throw new IOException("Unexpected DEXSeq scalar result header");
            String line;
            while ((line=reader.readLine())!=null) {
                String[] row=line.split("\\t",-1);
                if (row.length!=header.length || row[0].isBlank() || row[1].isBlank() || !keys.add(row[0]+"\t"+row[1]))
                    throw new IOException("Invalid or duplicate DEXSeq result row");
                for (int i=5;i<=6;i++) {
                    if ("NA".equals(row[i]) || "NaN".equals(row[i])) continue;
                    double value=Double.parseDouble(row[i]);
                    if (!Double.isFinite(value) || value<0 || value>1) throw new IOException("Invalid DEXSeq "+header[i]);
                    if (i==5) finite++;
                }
            }
        }
        if (finite==0) throw new IOException("DEXSeq returned no testable feature p-values");
        details.put("features",keys.size());
        details.put("tested_features",finite);
        details.put("profile",opts.getOrDefault("profile","standard"));
    }
}
