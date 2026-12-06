/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.CompletableFuture;
import com.google.gson.Gson;
import com.google.gson.JsonParser;

final class AmpliconSeqOriginal {
    private AmpliconSeqOriginal() {}

    static final Set<String> RUN_FILES = Set.of("samples", "amplicons", "reference", "settings");
    static final Set<String> FIT_FILES = Set.of("pileup-counts", "variants");
    static final Set<String> RUN_OPTIONS = Set.of("source","nextflow","samples","amplicons","reference","settings",
        "bam-dir","runtime-dir","backend","variant-caller","min-af","python","timeout-seconds");
    static final Set<String> FIT_OPTIONS = Set.of("source","rscript","python","timeout-seconds","pileup-counts",
        "variants","minimum-depth","exclude-highest-fraction","maximum-allele-fraction","minimum-number-for-fitting",
        "chunk-size","read-chunk-size");

    static Map<String,Object> run(String op, Map<String,String> opts, Path stage, Path products) throws Exception {
        boolean pipeline = op.equals("run-original");
        var parameters = new LinkedHashMap<>(opts);
        parameters.remove("out");
        parameters.remove("timeout-seconds");
        parameters.remove("python");
        for (String key : pipeline ? List.of("source","samples","amplicons","reference") : List.of("source","pileup-counts"))
            FollowupSupport.required(opts,key);
        for (String key : pipeline ? RUN_FILES : FIT_FILES) {
            if (opts.containsKey(key)) parameters.put(key,AmpliconSeqCli.file(opts,key).toString());
        }
        for (String key : List.of("source","bam-dir","runtime-dir")) {
            if (opts.containsKey(key)) {
                Path dir = Path.of(opts.get(key)).toAbsolutePath().normalize();
                if (!Files.isDirectory(dir)) throw new NoSuchFileException("--" + key + " directory " + dir);
                parameters.put(key,dir.toString());
            }
        }
        for (String key : List.of("nextflow","rscript")) {
            if (opts.containsKey(key)) parameters.put(key, FollowupSupport.executable(opts.get(key)));
        }
        Path client = Files.createTempDirectory(stage.getParent(),".omicsmatic-ampliconseq-runtime-");
        try {
            for (String name : List.of("original.py","release.json")) {
                try (var data = AmpliconSeqOriginal.class.getResourceAsStream("/org/jlinalg/ampliconseq/" + name)) {
                    if (data == null) throw new IOException("Package missing the CRUK ampliconseq " + name + " resource");
                    Files.copy(data,client.resolve(name));
                }
            }
            var request = Map.of("operation",op,"options",parameters,"stage",stage.toString(),
                "products",products.toString(),"release",client.resolve("release.json").toString(),"scratch",client.toString());
            Path job = client.resolve("job.json");
            Files.writeString(job,new Gson().toJson(request));
            int timeout = FollowupSupport.integer(opts,"timeout-seconds",0,0,Integer.MAX_VALUE);
            String executable = FollowupSupport.executable(opts.getOrDefault("python","python3"));
            ProcessBuilder builder = new ProcessBuilder(executable,"-B",client.resolve("original.py").toString(),job.toString());
            builder.directory(client.toFile()).redirectErrorStream(true).redirectOutput(stage.resolve("runtime.log").toFile());
            Process proc;
            try { proc = builder.start(); }
            catch (IOException e) { throw new NoSuchFileException("Install Python 3 or set --python to the interpreter. " + e.getMessage()); }
            try {
                if (timeout == 0) proc.waitFor();
                else if (!proc.waitFor(timeout,TimeUnit.SECONDS))
                    throw new IOException("Original ampliconseq exceeded --timeout-seconds " + timeout);
            } finally {
                if (proc.isAlive()) stopTree(proc);
            }
            if (proc.exitValue() != 0) {
                Path error = stage.resolve("runtime-error.txt");
                String reason = Files.isRegularFile(error) ? Files.readString(error).strip() : "Inspect runtime.log";
                if (proc.exitValue() == 3) throw new NoSuchFileException(reason);
                throw new IOException("Original ampliconseq exited " + proc.exitValue() + ". " + reason);
            }
            Path result = stage.resolve("original-result.json");
            if (!Files.isRegularFile(result)) throw new IOException("Original ampliconseq ended without a verified result");
            var report = JsonParser.parseString(Files.readString(result)).getAsJsonObject();
            var warnings = new ArrayList<String>();
            if (report.has("warnings"))
                report.getAsJsonArray("warnings").forEach(value -> warnings.add(value.getAsString()));
            return Map.of("operation",op,"upstream_tag","1.0","verified_result","original-result.json",
                "worker_sha256",FollowupSupport.hash(client.resolve("original.py")),"warnings",warnings);
        } finally {
            try {
                FollowupSupport.removeTree(client);
            } catch (IOException failure) {
                throw new IOException("Could not remove private upstream workspace " + client
                    + ". Check whether a task still has it open before retiring it.", failure);
            }
        }
    }

    private static void stopTree(Process process) throws Exception {
        List<ProcessHandle> children = process.descendants().toList();
        for (int i = children.size() - 1; i >= 0; i--) children.get(i).destroyForcibly();
        process.destroyForcibly();
        if (!process.waitFor(15, TimeUnit.SECONDS))
            throw new IOException("An original process did not stop after cancellation");
        var pending = children.stream().filter(ProcessHandle::isAlive).map(ProcessHandle::onExit)
            .toArray(CompletableFuture<?>[]::new);
        try {
            CompletableFuture.allOf(pending).get(15, TimeUnit.SECONDS);
        } catch (java.util.concurrent.TimeoutException e) {
            throw new IOException("An original subprocess did not exit after cancellation. Check the runtime log.", e);
        }
    }
}
