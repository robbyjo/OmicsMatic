/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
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

final class EqtlEnrichmentOriginal {
    private EqtlEnrichmentOriginal() {}

    static Set<String> options(String operation) throws IOException {
        if (!"original".equals(operation)) throw new IOException("Unknown eQTLEnrichment operation "+operation);
        return Set.of("out","eqtl","background","methods","predictions","source","snakemake","bin-dir","r-library",
                "python","partition","tss","chrom-sizes","pip","pvalue","distances-kb","steps","cores","timeout-seconds");
    }

    static void run(String operation,Map<String,String> opts,Path dir,Map<String,Object> detail,List<String> notes) throws Exception {
        var request = new LinkedHashMap<>(opts);
        request.remove("out");
        for (String key : List.of("eqtl","background","methods","predictions")) FollowupSupport.required(opts,key);
        for (String key : List.of("eqtl","background","methods","predictions","partition","tss","chrom-sizes","source","bin-dir","r-library")) {
            if (!request.containsKey(key)) continue;
            Path path = Path.of(request.get(key)).toAbsolutePath().normalize();
            if (!Files.exists(path)) throw new NoSuchFileException("Missing --"+key+" "+path);
            request.put(key,path.toString());
        }
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        FollowupSupport.integer(opts,"cores",1,1,Integer.MAX_VALUE);
        FollowupSupport.integer(opts,"steps",50,1,Integer.MAX_VALUE);
        if (request.containsKey("snakemake")) request.put("snakemake",FollowupSupport.executable(request.get("snakemake")));
        String python=FollowupSupport.executable(opts.getOrDefault("python","python3"));
        var cmd = new ArrayList<>(List.of(python,"-B","worker.py","request.json"));
        detail.put("original_release","1.0");
        detail.put("source_commit","b04a2a1aaf4c5a2a811347289981e217579d239b");
        Files.writeString(dir.resolve("request.json"),new Gson().toJson(request));
        try {
            for (String file : List.of("worker.py","source-blobs.tsv")) {
                try (var stream = EqtlEnrichmentOriginal.class.getResourceAsStream("/org/jlinalg/eqtlenrichment/"+file)) {
                    if (stream==null) throw new IOException("Missing packaged workflow resource "+file);
                    Files.copy(stream,dir.resolve(file));
                }
            }
            detail.put("worker_sha256",FollowupSupport.hash(dir.resolve("worker.py")));
            var builder = new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true)
                    .redirectOutput(dir.resolve("runtime.log").toFile());
            int code = execute(builder,timeout);
            detail.put("driver_exit",code);
            Path warningFile=dir.resolve("source-warnings.txt");
            if (Files.isRegularFile(warningFile)) notes.addAll(Files.readAllLines(warningFile));
            if (code!=0) {
                String msg=Files.exists(dir.resolve("source-error.txt"))?Files.readString(dir.resolve("source-error.txt")).strip():"Inspect runtime.log";
                if (code==3) throw new NoSuchFileException(msg);
                throw new IOException("Original eQTLEnrichment exited "+code+". "+msg);
            }
            Path receipt=dir.resolve("original-summary.json");
            if (!Files.isRegularFile(receipt) || !Files.isDirectory(dir.resolve("original/results")))
                throw new IOException("Original workflow returned incomplete numerical results");
            var doc=JsonParser.parseString(Files.readString(receipt)).getAsJsonObject();
            if (!doc.get("status").getAsString().equals("completed") || doc.get("tables").getAsJsonObject().size()==0)
                throw new IOException("No validated original scientific tables");
            detail.put("scientific_tables",doc.get("tables").getAsJsonObject().size());
            detail.put("scientific_status_sha256",FollowupSupport.hash(receipt));
        } finally {
            FollowupSupport.removeTree(dir.resolve("workspace"));
            for (String file : List.of("worker.py","source-blobs.tsv","request.json")) Files.deleteIfExists(dir.resolve(file));
        }
    }

    private static int execute(ProcessBuilder builder,int timeout) throws Exception {
        Process proc;
        try { proc=builder.start(); }
        catch (IOException e) { throw new NoSuchFileException("Cannot launch Python. Install Python 3 or set --python ("+e.getMessage()+")"); }
        try {
            if (!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original eQTLEnrichment exceeded --timeout-seconds="+timeout);
            return proc.exitValue();
        } finally {
            if (proc.isAlive()) {
                var children=OwnedProcesses.descendants(proc).toList();
                children.forEach(ProcessHandle::destroyForcibly);
                proc.destroyForcibly().waitFor();
                for (var c : children) if (c.isAlive()) c.onExit().get(10,TimeUnit.SECONDS);
            }
        }
    }
}
