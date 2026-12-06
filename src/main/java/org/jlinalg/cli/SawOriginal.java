/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.CompletableFuture;
import com.google.gson.Gson;
import com.google.gson.JsonParser;

final class SawOriginal {
    private SawOriginal() {}

    static Set<String> files(String op) {
        return switch (op) {
            case "map-count-original" -> Set.of("read1","read2","mask","annotation");
            case "count-original" -> Set.of("bam","annotation");
            case "bin-original" -> Set.of("input");
            case "cells-original" -> Set.of("input","cell-mask");
            case "segment-original" -> Set.of("image");
            case "register-original" -> Set.of("tiles","ipr","input");
            case "tissue-original" -> Set.of("input","dnb","tissue-mask");
            default -> throw new IllegalArgumentException("Unknown SAW operation " + op);
        };
    }

    static Set<String> options(String op) {
        var result = new HashSet<>(files(op));
        result.addAll(Set.of("runtime-dir","release","threads","python","timeout-seconds"));
        switch (op) {
            case "map-count-original" -> result.addAll(Set.of("index","chip","species","rrna-remove"));
            case "count-original" -> result.add("chip");
            case "bin-original" -> result.add("bins");
            case "cells-original" -> result.add("adjust");
            case "tissue-original" -> result.addAll(Set.of("chip","bins"));
        }
        return result;
    }

    static Map<String,Object> run(String op, Map<String,String> opts, Path stage, Path products) throws Exception {
        var parameters = new LinkedHashMap<>(opts);
        parameters.remove("out");
        parameters.remove("timeout-seconds");
        parameters.remove("python");
        String release = opts.getOrDefault("release","7.0.1");
        if (!Set.of("7.0.0","7.0.1").contains(release)) throw new IOException("Choose SAW --release 7.0.0 or 7.0.1");
        parameters.put("release",release);
        FollowupSupport.integer(opts,"threads",4,1,Integer.MAX_VALUE);
        for (String key : files(op)) {
            boolean optional = op.equals("tissue-original") && Set.of("tissue-mask","dnb").contains(key);
            if (!optional || opts.containsKey(key))
                parameters.put(key,SawCli.file(opts,key).toString());
        }
        if (op.equals("map-count-original") || op.equals("count-original") || op.equals("tissue-original"))
            FollowupSupport.required(opts,"chip");
        if (op.equals("map-count-original")) {
            String maskName=Path.of(parameters.get("mask")).getFileName().toString();
            String suffix=".barcodeToPos.h5";
            if (maskName.endsWith(suffix)) {
                String serial=maskName.substring(0,maskName.length()-suffix.length());
                if (serial.matches("[A-Za-z][A-Za-z0-9_-]*[0-9][A-Za-z0-9_-]*") && !serial.equals(opts.get("chip")))
                    throw new IOException("Mask "+maskName+" identifies chip "+serial+". Verify the mask and --chip before mapping");
            }
        }
        for (String key : op.equals("map-count-original") ? List.of("runtime-dir","index") : List.of("runtime-dir")) {
            if (!opts.containsKey(key)) throw new NoSuchFileException("Supply --" + key + " for original SAW " + release);
            Path dir = Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
            if (!Files.isDirectory(dir)) throw new NoSuchFileException("--" + key + " directory " + dir);
            parameters.put(key,dir.toString());
        }
        // CellBin's multiprocessing manager binds a Unix socket below its temporary directory.
        // Its address must fit sockaddr_un even when the caller chooses a long output path.
        boolean linuxRegistration = op.equals("register-original") && System.getProperty("os.name").equalsIgnoreCase("Linux");
        Path client = linuxRegistration ? Files.createTempDirectory(Path.of("/tmp"),"saw-")
            : Files.createTempDirectory(stage.getParent(),".omicsmatic-saw-runtime-");
        try {
            for (String name : List.of("original.py","release.json","segment.py")) {
                try (var data = SawOriginal.class.getResourceAsStream("/org/jlinalg/saw/" + name)) {
                    if (data == null) throw new IOException("Package missing the SAW " + name + " resource");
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
                    throw new IOException("Original saw exceeded --timeout-seconds " + timeout);
            } finally {
                if (proc.isAlive()) stopTree(proc);
            }
            if (proc.exitValue() != 0) {
                Path error = stage.resolve("runtime-error.txt");
                String reason = Files.isRegularFile(error) ? Files.readString(error).strip() : "Inspect runtime.log";
                if (proc.exitValue() == 3) throw new NoSuchFileException(reason);
                throw new IOException("Original saw exited " + proc.exitValue() + ". " + reason);
            }
            Path result = stage.resolve("original-result.json");
            if (!Files.isRegularFile(result)) throw new IOException("Original saw ended without a verified result");
            var report = JsonParser.parseString(Files.readString(result)).getAsJsonObject();
            if (!report.has("release") || !release.equals(report.get("release").getAsString())
                    || !report.has("operation") || !op.equals(report.get("operation").getAsString()))
                throw new IOException("The upstream result does not match the requested SAW operation and release");
            var artifacts = report.getAsJsonObject("products");
            if (artifacts == null || artifacts.size() == 0) throw new IOException("Original SAW produced no verified products");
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
            return Map.of("operation",op,"upstream_release",release,"verified_result","original-result.json",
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
