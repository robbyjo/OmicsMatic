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
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Calls a user-provided, unmodified Drug2Cell package. */
final class Drug2CellOriginal {
    static final Set<String> OPTIONS = Set.of("edition","h5ad","expression","sets","categories","method","n-bins",
            "ctrl-size","seed","layer","use-raw","export-sets","python","timeout-seconds");

    private Drug2CellOriginal() {}

    static List<String> arguments(Map<String,String> opts) {
        String edition = opts.getOrDefault("edition","0.1.0");
        if (!Set.of("0.1.0","0.1.1","0.1.2").contains(edition))
            throw new IllegalArgumentException("Choose a supported Drug2Cell --edition: 0.1.0, 0.1.1 or 0.1.2");
        boolean raw = FollowupSupport.bool(opts,"use-raw",false);
        if (opts.containsKey("h5ad") && opts.containsKey("expression"))
            throw new IllegalArgumentException("Supply a single expression source with --h5ad or --expression");
        if ((opts.containsKey("layer") || raw) && !opts.containsKey("h5ad"))
            throw new IllegalArgumentException("--layer and --use-raw select a stored H5AD expression matrix");
        if (raw && opts.containsKey("layer"))
            throw new IllegalArgumentException("Drug2Cell rejects a named --layer together with --use-raw true");
        String method = opts.getOrDefault("method","mean");
        if (!Set.of("mean","seurat").contains(method)) throw new IllegalArgumentException("Choose --method mean or seurat");
        var flags = new ArrayList<>(List.of("--edition",edition,"--method",method));
        if (opts.containsKey("categories")) {
            var groups = new LinkedHashSet<String>();
            for (String item:FollowupSupport.required(opts,"categories").split(",",-1)) {
                String key=item.strip();
                if (key.isEmpty() || !groups.add(key))
                    throw new IllegalArgumentException("Supply an ordered comma-separated list of distinct categories");
            }
            flags.addAll(List.of("--categories",String.join(",",groups)));
        }
        if (opts.containsKey("layer")) flags.addAll(List.of("--layer",FollowupSupport.required(opts,"layer")));
        if (raw) flags.add("--use-raw");
        if (FollowupSupport.bool(opts,"export-sets",false)) flags.add("--export-sets");
        if (opts.containsKey("seed")) {
            long seed;
            try { seed=Long.parseLong(opts.get("seed")); }
            catch (NumberFormatException e) { throw new IllegalArgumentException("Choose --seed from 0 through 4294967295",e); }
            if (seed<0 || seed>0xffffffffL) throw new IllegalArgumentException("Choose --seed from 0 through 4294967295");
            flags.addAll(List.of("--seed",Long.toString(seed)));
        }
        flags.addAll(List.of("--n-bins",Integer.toString(FollowupSupport.integer(opts,"n-bins",25,2,Integer.MAX_VALUE)),
                "--ctrl-size",Integer.toString(FollowupSupport.integer(opts,"ctrl-size",50,0,Integer.MAX_VALUE))));
        return flags;
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        List<String> flags = arguments(options);
        var inputs = new LinkedHashMap<String,Path>();
        if (!options.containsKey("h5ad") && !options.containsKey("expression"))
            throw new VariantScoreAnalysis.Unavailable("Supply an expression matrix with --h5ad or --expression");
        for (String key:List.of("h5ad","expression","sets"))
            if (options.containsKey(key)) inputs.put(key,GgdistData.file(options,key,manifest));
        int timeout = FollowupSupport.integer(options,"timeout-seconds",3600,1,Integer.MAX_VALUE);
        String python = options.getOrDefault("python",System.getenv().getOrDefault("DRUG2CELL_PYTHON",
                System.getProperty("os.name").startsWith("Windows") ? "python" : "python3"));
        if (python.contains("/") || python.contains("\\")) python=Path.of(python).toAbsolutePath().normalize().toString();
        var products = new ArrayList<>(List.of("scores.tsv","targets.tsv","runtime.json"));
        if (FollowupSupport.bool(options,"export-sets",false)) products.add("target-library.tsv");
        Path scratch=Files.createTempDirectory(dir,"drug2cell-");
        Path log=dir.toAbsolutePath().getParent().resolve("drug2cell.log");
        try {
            Path worker=scratch.resolve("run_drug2cell.py");
            try (var resource=Drug2CellOriginal.class.getResourceAsStream("/org/jlinalg/cli/drug2cell/run_drug2cell.py")) {
                if (resource==null) throw new IOException("Restore the packaged Drug2Cell entry point");
                Files.copy(resource,worker);
            }
            var command=new ArrayList<>(List.of(python,"-B",worker.toAbsolutePath().toString()));
            command.addAll(flags);
            inputs.forEach((key,path)->command.addAll(List.of("--"+key,path.toString())));
            int status=execute(command,scratch,log,timeout);
            if (status!=0) {
                String detail;
                try (var lines=Files.lines(log,StandardCharsets.UTF_8)) {
                    detail=lines.map(String::strip).filter(s->s.startsWith("SKIP3:") || s.startsWith("FAIL2:"))
                            .reduce((a,b)->b).map(s->s.substring(s.indexOf(':')+1).strip()).orElse("Inspect drug2cell.log");
                }
                if (status==3) throw new VariantScoreAnalysis.Unavailable(detail);
                throw new IOException("Original Drug2Cell exited "+status+". "+detail);
            }
            for(var item:inputs.entrySet())
                if(!FollowupSupport.hash(item.getValue()).equals(manifest.get(item.getKey()+"_sha256")))
                    throw new IOException("Input changed during Drug2Cell scoring: "+item.getValue());
            JsonObject info=JsonParser.parseString(Files.readString(scratch.resolve("runtime.json"))).getAsJsonObject();
            if (!options.getOrDefault("edition","0.1.0").equals(info.get("edition").getAsString()) || info.get("cells").getAsInt()<1)
                throw new IOException("Invalid Drug2Cell result. Inspect drug2cell.log");
            info.getAsJsonArray("warnings").forEach(w->warnings.add(w.getAsString()));
            var hashes=new LinkedHashMap<String,String>();
            for(String name:products) {
                Path f=scratch.resolve(name);
                if (!Files.isRegularFile(f) || Files.size(f)==0) throw new IOException("Missing Drug2Cell product: "+name);
                hashes.put(name,FollowupSupport.hash(f));
            }
            for(String name:products) Files.move(scratch.resolve(name),dir.resolve(name));
            manifest.put("runtime",info);
            manifest.put("output_sha256",hashes);
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }
    private static int execute(List<String> command, Path scratch, Path log, int timeout) throws Exception {
        Process child;
        try {
            ProcessBuilder builder = new ProcessBuilder(command).directory(scratch.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile());
            builder.environment().put("PYTHONIOENCODING", "utf-8");
            child = builder.start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Select a licensed Python installation containing the requested Drug2Cell edition with --python");
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("Original Drug2Cell exceeded --timeout-seconds. Inspect drug2cell.log or increase the limit");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
            }
        }
    }
}
