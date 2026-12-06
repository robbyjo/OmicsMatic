/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import com.google.gson.Gson;

final class AmpliconArchitectOriginal {
    private AmpliconArchitectOriginal() {}
    static final Set<String> RUN_INPUTS = Set.of("bam","seeds","coverage-bam","coverage-bed","coverage-stats","sv-vcf");

    static Map<String,Object> run(String op,Map<String,String> opts,Path stage,Path dest) throws Exception {
        var request=new LinkedHashMap<String,Object>();
        request.putAll(opts);
        request.put("source",directory(opts,"source").toString());
        if(op.equals("run-original")) {
            request.put("data-repo",directory(opts,"data-repo").toString());
            choice(opts,"release","1.6.r2",Set.of("1.6.r2","1.2"));
            if ("1.2".equals(opts.get("release"))) {
                for(String k:List.of("sv-vcf","pair-support","foldback-support","insert-sdevs","max-seed-length","sv-all-filters","sv-single-ended"))
                    if(opts.containsKey(k)) throw new IllegalArgumentException("Release 1.2 has no --"+k+" option");
                if(opts.containsKey("legacy-python")) request.put("legacy-python",FollowupSupport.executable(opts.get("legacy-python")));
            } else if(opts.containsKey("legacy-python")) throw new IllegalArgumentException("--legacy-python requires --release 1.2");
            choice(opts,"reference",null,Set.of("hg19","GRCh37","GRCh38"));
            choice(opts,"mode","FULL",Set.of("FULL","CYCLES","BPGRAPH","SVVIEW"));
            choice(opts,"extend","EXPLORE",Set.of("EXPLORE","CLUSTERED","UNCLUSTERED"));
            choice(opts,"plot-style","small",Set.of("small","large","all_amplicons"));
            if(FollowupSupport.number(opts,"insert-sdevs",3)<=0) throw new IllegalArgumentException("--insert-sdevs must be positive");
            double downsample=FollowupSupport.number(opts,"downsample",0);
            if(downsample!= -1 && downsample<0) throw new IllegalArgumentException("--downsample must be -1 or nonnegative");
            for(String k:List.of("pair-support","foldback-support","max-seed-length"))
                if(opts.containsKey(k)) FollowupSupport.integer(opts,k,1,1,Integer.MAX_VALUE);
            for(String k:List.of("sv-all-filters","sv-single-ended")) {
                if(FollowupSupport.bool(opts,k,false) && !opts.containsKey("sv-vcf"))
                    throw new IllegalArgumentException("--"+k+" requires --sv-vcf");
            }
            for(String k:RUN_INPUTS) if(opts.containsKey(k)) request.put(k,AmpliconArchitectCli.file(opts,k).toString());
        } else request.put("model",AmpliconFlow.load(opts));

        Path work=Files.createDirectory(stage.resolve("worker"));
        try {
            for(String name:List.of("original.py","release.json","release12.json")) {
                try(var in=AmpliconArchitectOriginal.class.getResourceAsStream("/org/jlinalg/ampliconarchitect/"+name)) {
                    if(in==null) throw new IOException("Missing packaged AmpliconArchitect resource "+name);
                    Files.copy(in,work.resolve(name));
                }
            }
            Files.writeString(work.resolve("request.json"),new Gson().toJson(request));
            String python=FollowupSupport.executable(opts.getOrDefault("python","python3"));
            var pb=new ProcessBuilder(python,"-B",work.resolve("original.py").toString(),op,work.resolve("request.json").toString(),
                    dest.toString(),stage.toString(),work.toString()).directory(work.toFile())
                    .redirectErrorStream(true).redirectOutput(stage.resolve("runtime.log").toFile());
            pb.environment().put("MPLCONFIGDIR",work.resolve("matplotlib").toString());
            pb.environment().put("PYTHONHASHSEED","0");
            int timeout=FollowupSupport.integer(opts,"timeout-seconds",0,0,Integer.MAX_VALUE);
            Process proc;
            try {proc=pb.start();} catch(IOException e) {throw new NoSuchFileException("Install Python and select it using --python: "+e.getMessage());}
            try {
                if(timeout==0) proc.waitFor();
                else if(!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("AmpliconArchitect exceeded --timeout-seconds "+timeout);
            } finally {
                if(proc.isAlive()) {
                    proc.descendants().forEach(ProcessHandle::destroyForcibly);
                    proc.destroyForcibly().waitFor();
                }
            }
            Path error=stage.resolve("runtime-error.txt");
            String reason=Files.isRegularFile(error)?Files.readString(error).strip():"See runtime.log and original.log";
            if(proc.exitValue()==3) throw new NoSuchFileException(reason);
            if(proc.exitValue()!=0) throw new IOException("Original AmpliconArchitect exited "+proc.exitValue()+". "+reason);
            if(!Files.isRegularFile(dest.resolve("original-result.json"))) throw new IOException("Original workflow ended before result verification");
            Path warnings=stage.resolve("upstream-warnings.txt");
            return Map.of("operation",op,"release",opts.getOrDefault("release","1.6.r2"),"solver","1.2".equals(opts.get("release"))?"MOSEK 8":"Clarabel","worker_sha256",FollowupSupport.hash(work.resolve("original.py")),
                    "warnings",Files.exists(warnings)?Files.readAllLines(warnings):List.of());
        } finally {FollowupSupport.removeTree(work);}
    }

    private static Path directory(Map<String,String> opts,String key) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if(!Files.isDirectory(path)) throw new NoSuchFileException("--"+key+" directory "+path);
        return path;
    }
    private static void choice(Map<String,String> opts,String key,String fallback,Set<String> valid) {
        String v=fallback==null?FollowupSupport.required(opts,key):opts.getOrDefault(key,fallback);
        if(!valid.contains(v)) throw new IllegalArgumentException("--"+key+" must be one of "+new TreeSet<>(valid));
    }
}
