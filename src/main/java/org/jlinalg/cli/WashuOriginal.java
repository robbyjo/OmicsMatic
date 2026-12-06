/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.CompletableFuture;
import com.google.gson.Gson;
import com.google.gson.JsonParser;

final class WashuOriginal {
    private WashuOriginal() {}

    static Map<String,Object> run(Map<String,String> opts,Path stage,Path products) throws Exception {
        String op="render-original";
        var parameters=new LinkedHashMap<>(opts);
        for (String key:List.of("out","python","timeout-seconds")) parameters.remove(key);
        if(opts.containsKey("hub")==opts.containsKey("session")) throw new IOException("Select either --hub or --session");
        boolean saved=opts.containsKey("session");
        if(!saved || opts.containsKey("genome")) parameters.put("genome",WashuRegion.genome(FollowupSupport.required(opts,"genome")));
        if(!saved || opts.containsKey("region")) parameters.put("region",WashuRegion.parse(FollowupSupport.required(opts,"region")).position());
        String input=saved ? "session" : "hub";
        Path source=WashuCli.file(opts,input);
        parameters.put(input,source.toString());
        for (String key : List.of("url-map", "select-tracks")) {
            if (opts.containsKey(key)) parameters.put(key,WashuCli.file(opts,key).toString());
        }
        Path trackRoot=Path.of(opts.getOrDefault("track-root",source.getParent().toString())).toAbsolutePath().normalize();
        if(!Files.isDirectory(trackRoot)) throw new NoSuchFileException("--track-root "+trackRoot);
        parameters.put("track-root",trackRoot.toString());
        String runtime=opts.get("runtime-dir");
        if(runtime==null) throw new NoSuchFileException("Supply --runtime-dir for the original WashU browser");
        Path installed=Path.of(runtime).toAbsolutePath().normalize();
        if(!Files.isDirectory(installed)) throw new NoSuchFileException("Install the original 54.0.4 browser and select its --runtime-dir "+installed);
        parameters.put("runtime-dir",installed.toString());
        parameters.put("width",Integer.toString(FollowupSupport.integer(opts,"width",1400,400,8192)));
        parameters.put("height",Integer.toString(FollowupSupport.integer(opts,"height",850,200,8192)));
        Path client=Files.createTempDirectory(stage.getParent(),".omicsmatic-washu-runtime-");
        try {
            for (String name : List.of("original.py","release.json","inspect.js")) {
                try (var data = WashuOriginal.class.getResourceAsStream("/org/jlinalg/washu/" + name)) {
                    if (data == null) throw new IOException("Package missing the WashU " + name + " resource");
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
                    throw new IOException("Original WashU exceeded --timeout-seconds " + timeout);
            } finally {
                if (proc.isAlive()) stopTree(proc);
            }
            if (proc.exitValue() != 0) {
                Path error = stage.resolve("runtime-error.txt");
                String reason = Files.isRegularFile(error) ? Files.readString(error).strip() : "Inspect runtime.log";
                if (proc.exitValue() == 3) throw new NoSuchFileException(reason);
                throw new IOException("Original WashU exited " + proc.exitValue() + ". " + reason);
            }
            Path result = stage.resolve("original-result.json");
            if (!Files.isRegularFile(result)) throw new IOException("Original WashU ended without a verified result");
            var report = JsonParser.parseString(Files.readString(result)).getAsJsonObject();
            if (!report.has("version") || !"54.0.4".equals(report.get("version").getAsString())
                    || !report.has("operation") || !op.equals(report.get("operation").getAsString()))
                throw new IOException("The upstream result does not match the requested browser and release");
            var artifacts = report.getAsJsonObject("products");
            if (artifacts == null || !artifacts.keySet().containsAll(Set.of("browser.png","session.json","rendered-tracks.tsv","render-audit.json"))) throw new IOException("Original WashU did not produce all required browser products");
            for (var entry : artifacts.entrySet()) {
                Path relative = Path.of(entry.getKey());
                if (relative.isAbsolute() || relative.getNameCount() != 1 || !relative.normalize().equals(relative))
                    throw new IOException("Invalid upstream product name " + relative);
                Path path = products.resolve(relative);
                var metadata = entry.getValue().getAsJsonObject();
                if (!Files.isRegularFile(path,LinkOption.NOFOLLOW_LINKS) || !metadata.has("sha256")
                        || Files.size(path) != metadata.get("bytes").getAsLong()
                        || !FollowupSupport.hash(path).equalsIgnoreCase(metadata.get("sha256").getAsString()))
                    throw new IOException("Upstream product verification failed for " + relative);
            }
            var warnings = new ArrayList<String>();
            if (report.has("warnings"))
                report.getAsJsonArray("warnings").forEach(value -> warnings.add(value.getAsString()));
            return Map.of("operation",op,"upstream_release","54.0.4","verified_result","original-result.json",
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
