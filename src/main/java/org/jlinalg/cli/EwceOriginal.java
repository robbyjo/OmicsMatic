/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class EwceOriginal {
    private EwceOriginal() {}
    private static final Set<String> ADJUST = Set.of("BH","BY","holm","hochberg","hommel","bonferroni","fdr","none","null");
    private static final Set<String> METHODS = Set.of("homologene","gprofiler","babelgene");

    static void run(Map<String,String> opts, Path stage, Map<String,Object> result, List<String> warnings) throws Exception {
        int reps=FollowupSupport.integer(opts,"reps",100,1,Integer.MAX_VALUE);
        int level=FollowupSupport.integer(opts,"level",1,1,Integer.MAX_VALUE);
        int cores=FollowupSupport.integer(opts,"cores",1,1,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        String seed=opts.containsKey("seed")?Integer.toString(FollowupSupport.integer(opts,"seed",0,0,Integer.MAX_VALUE)):"";
        String adjust=opts.getOrDefault("mtc-method","BH");
        if(!ADJUST.contains(adjust)) throw new IOException("Unknown --mtc-method. Use BH, BY, holm, hochberg, hommel, bonferroni, fdr, none or null");
        String method=opts.getOrDefault("method","homologene");
        if(!METHODS.contains(method)) throw new IOException("Unknown --method. Use homologene, gprofiler or babelgene");
        String geneSpecies=species(opts.getOrDefault("genes-species","human"));
        String ctdSpecies=species(opts.getOrDefault("ctd-species","human"));
        String ctdOrigin=species(opts.getOrDefault("ctd-origin-species",ctdSpecies));
        String outputSpecies=species(opts.getOrDefault("output-species","human"));
        boolean size=FollowupSupport.bool(opts,"gene-size-control",false);
        String control=opts.getOrDefault("controlled-celltype","");
        if(opts.containsKey("controlled-celltype") && (control.isBlank() || control.contains(",") || control.contains("\n")))
            throw new IOException("Supply one CTD cell type with --controlled-celltype");
        if(size && !geneSpecies.equals("human")) throw new IOException("EWCE gene-size control requires --genes-species human");
        if(size && !control.isEmpty()) warnings.add("EWCE 1.16.0 samples from the gene-size network when both controls are selected. Run the two controls separately to compare their effects.");
        if(cores>1 && System.getProperty("os.name").toLowerCase(Locale.ROOT).startsWith("windows"))
            throw new NoSuchFileException("Use --cores 1 on Windows, or run multicore EWCE on Linux");
        var inputs=new LinkedHashMap<String,Path>();
        for(String k:List.of("ctd","hits")) inputs.put(k,regular(Path.of(FollowupSupport.required(opts,k))));
        if(opts.containsKey("background")) inputs.put("background",regular(Path.of(opts.get("background"))));
        var hashes=new LinkedHashMap<String,String>();
        for(var item:inputs.entrySet()) hashes.put(item.getKey(),FollowupSupport.hash(item.getValue()));
        result.put("input_sha256",hashes);
        result.put("expected_release","1.16.0");
        Path driver=stage.resolve("run.R");
        try(var embedded=EwceOriginal.class.getResourceAsStream("/org/jlinalg/ewce/run.R")){
            if(embedded==null) throw new IOException("Packaged EWCE R entrypoint is missing");
            Files.copy(embedded,driver);
        }
        result.put("r_entrypoint_sha256",FollowupSupport.hash(driver));
        try {
            var cmd=new ArrayList<>(List.of(FollowupSupport.executable(opts.getOrDefault("rscript","Rscript")),"--vanilla","run.R",
                    inputs.get("ctd").toString(),inputs.get("hits").toString(),inputs.containsKey("background")?inputs.get("background").toString():"",
                    Integer.toString(level),Integer.toString(reps),seed,Integer.toString(cores),geneSpecies,ctdSpecies,ctdOrigin,outputSpecies,method,
                    Boolean.toString(size),control,adjust));
            for(String key:List.of("sort-results","standardise-ctd","standardise-hits","store-gene-data","local-hub"))
                cmd.add(Boolean.toString(FollowupSupport.bool(opts,key,Set.of("sort-results","standardise-ctd","store-gene-data").contains(key))));
            var builder=new ProcessBuilder(cmd).directory(stage.toFile()).redirectErrorStream(true).redirectOutput(stage.resolve("runtime.log").toFile());
            Path lib=locateLibrary(opts);
            if(lib!=null) builder.environment().put("R_LIBS_USER",lib.toString());
            result.put("command",cmd);
            int exit=execute(builder,timeout);
            result.put("r_exit",exit);
            Path explanation=stage.resolve("source-error.txt");
            String cause=Files.isRegularFile(explanation)?Files.readString(explanation).strip():"Inspect runtime.log";
            if(exit==3) throw new NoSuchFileException(cause);
            if(exit!=0) throw new IOException("Original EWCE exited "+exit+". "+cause);
            Path notes=stage.resolve("upstream-warnings.txt");
            if(Files.isRegularFile(notes)) warnings.addAll(Files.readAllLines(notes));
            var count=EwceOriginalResults.inspect(stage.resolve("results.tsv"),level,adjust,warnings);
            result.put("cell_types",count);
            if(!Files.isRegularFile(stage.resolve("original/ewce.rds")) || Files.size(stage.resolve("original/ewce.rds"))==0)
                throw new IOException("Original EWCE result object is missing");
        } finally { Files.deleteIfExists(driver); }
    }

    private static String species(String s) throws IOException {
        if(!s.matches("[A-Za-z][A-Za-z0-9_. -]*")) throw new IOException("Invalid scientific or common species name "+s);
        return s;
    }
    private static Path locateLibrary(Map<String,String> opts) throws IOException {
        if(opts.containsKey("r-library")) {
            Path p=Path.of(opts.get("r-library")).toAbsolutePath().normalize();
            if(!Files.isDirectory(p)) throw new NoSuchFileException("R library "+p);
            return p;
        }
        Path base=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic");
        for(Path lib:List.of(base.resolve("ewce/1.16.0/Rlib"),base.resolve("magma-celltyping/2.0.15/Rlib")))
            if(Files.isDirectory(lib.resolve("EWCE"))) return lib;
        return null;
    }
    private static Path regular(Path p) throws IOException {
        if(!Files.exists(p)) throw new NoSuchFileException(p.toString());
        if(!Files.isRegularFile(p) || Files.size(p)==0) throw new IOException("Expected nonempty input file "+p);
        return p.toRealPath();
    }
    private static int execute(ProcessBuilder builder,int timeout) throws Exception {
        Process child;
        try {child=builder.start();}catch(IOException e){throw new NoSuchFileException("Install R or select --rscript ("+e.getMessage()+")");}
        try {
            if(!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("EWCE exceeded --timeout-seconds="+timeout);
            return child.exitValue();
        } finally {
            if(child.isAlive()){
                var descendants=OwnedProcesses.descendants(child).toList();
                descendants.forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
                for(var p:descendants) if(p.isAlive()) p.onExit().get(10,TimeUnit.SECONDS);
            }
        }
    }
}
