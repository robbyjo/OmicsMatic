/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.CompletableFuture;
import com.google.gson.Gson;
import com.google.gson.JsonParser;

final class SnpAdOriginal {
    private SnpAdOriginal() {}

    static final String HELP = """
        snpad prepare-original --bam BAM --reference FASTA [--index BAI] (--region REGION | --regions FILE)
            [--bed true|false] [--mapping-quality N] [--base-quality N] [--profile-end-length N]
            [--offset N] [--read-groups LIST] [--array true|false] [--merge-ends true|false] [--no-paired true|false]
        snpad join-original --inputs TSV   (one input column, with paths relative to the table)
        snpad fit-original --input SITES [--cpus N] [--initial-errors FILE] [--prior-error X]
            [--max-genotype-frequency X] [--estimate-ref-bias true|false] [--fast true|false] [--no-repeat true|false]
        snpad call-original --input SITES --priors FILE --errors FILE [--name NAME]
            [--ref-bias B] [--set-zero-priors P] [--gl true|false] [--pplog true|false]
        All four original operations take --source DIR --runtime-dir DIR --out NEW
            [--python EXE] [--timeout-seconds N].
        """;

    static Set<String> inputs(String op) {
        return switch (op) {
            case "prepare-original" -> Set.of("bam","reference","index","regions");
            case "fit-original" -> Set.of("input","initial-errors");
            case "call-original" -> Set.of("input","priors","errors");
            case "join-original" -> Set.of("inputs");
            default -> throw new IllegalArgumentException("Unknown snpad operation " + op);
        };
    }

    static Set<String> options(String op) {
        var keys = new HashSet<>(inputs(op));
        keys.addAll(Set.of("source","runtime-dir","python","timeout-seconds"));
        switch (op) {
            case "prepare-original" -> keys.addAll(Set.of("region","bed","mapping-quality","base-quality",
                "profile-end-length","offset","read-groups","array","merge-ends","no-paired"));
            case "fit-original" -> keys.addAll(Set.of("cpus","prior-error","max-genotype-frequency",
                "estimate-ref-bias","fast","no-repeat"));
            case "call-original" -> keys.addAll(Set.of("name","ref-bias","set-zero-priors","gl","pplog"));
            default -> { }
        }
        return keys;
    }

    private static void checkValues(Map<String,String> opts) {
        for (String key : List.of("bed","array","merge-ends","no-paired","estimate-ref-bias","fast","no-repeat","gl","pplog")) {
            if (opts.containsKey(key) && !Set.of("true","false").contains(opts.get(key)))
                throw new IllegalArgumentException("--" + key + " expects true or false");
        }
        if (opts.containsKey("cpus")) FollowupSupport.integer(opts,"cpus",1,1,Integer.MAX_VALUE);
        for (String key : List.of("mapping-quality","base-quality","offset","profile-end-length")) {
            if (opts.containsKey(key)) FollowupSupport.integer(opts,key,0,0,255);
        }
        for (String key : List.of("prior-error","max-genotype-frequency","ref-bias","set-zero-priors")) {
            if (!opts.containsKey(key)) continue;
            double value = FollowupSupport.number(opts,key,0);
            double low = key.equals("ref-bias") ? -0.5 : 0;
            double high = key.equals("ref-bias") ? 0.5 : 1;
            if (value < low || value > high) throw new IllegalArgumentException("--" + key + " must be in [" + low + ", " + high + "]");
        }
        if (opts.containsKey("name") && (opts.get("name").isBlank() || opts.get("name").chars().anyMatch(Character::isWhitespace)))
            throw new IllegalArgumentException("--name must be a nonempty VCF sample identifier without whitespace");
        if (!opts.containsKey("regions") && (opts.containsKey("bed") || opts.containsKey("array")))
            throw new IllegalArgumentException("Use --bed and --array with a --regions file");
    }

    static Map<String,Object> run(String op, Map<String,String> opts, Path stage, Path products) throws Exception {
        checkValues(opts);
        var parameters = new LinkedHashMap<>(opts);
        parameters.remove("out");
        parameters.remove("timeout-seconds");
        parameters.remove("python");
        List<String> required = switch (op) {
            case "prepare-original" -> List.of("bam","reference");
            case "fit-original" -> List.of("input");
            case "call-original" -> List.of("input","priors","errors");
            case "join-original" -> List.of("inputs");
            default -> throw new IllegalArgumentException("Unknown snpad operation " + op);
        };
        for (String key : required) FollowupSupport.required(opts,key);
        for (String key : inputs(op)) {
            if (opts.containsKey(key)) parameters.put(key,SnpAdCli.file(opts,key).toString());
        }
        for (String key : List.of("source","runtime-dir")) {
            Path dir = Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
            if (!Files.isDirectory(dir)) throw new NoSuchFileException("--" + key + " directory " + dir);
            parameters.put(key,dir.toString());
        }
        Path client = Files.createTempDirectory(stage.getParent(),".omicsmatic-snpad-runtime-");
        try {
            for (String name : List.of("original.py","release.json")) {
                try (var data = SnpAdOriginal.class.getResourceAsStream("/org/jlinalg/snpad/" + name)) {
                    if (data == null) throw new IOException("Package missing the snpAD " + name + " resource");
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
                    throw new IOException("Original snpad exceeded --timeout-seconds " + timeout);
            } finally {
                if (proc.isAlive()) stopTree(proc);
            }
            if (proc.exitValue() != 0) {
                Path error = stage.resolve("runtime-error.txt");
                String reason = Files.isRegularFile(error) ? Files.readString(error).strip() : "Inspect runtime.log";
                if (proc.exitValue() == 3) throw new NoSuchFileException(reason);
                throw new IOException("Original snpad exited " + proc.exitValue() + ". " + reason);
            }
            Path result = stage.resolve("original-result.json");
            if (!Files.isRegularFile(result)) throw new IOException("Original snpad ended without a verified result");
            var report = JsonParser.parseString(Files.readString(result)).getAsJsonObject();
            var warnings = new ArrayList<String>();
            if (report.has("warnings"))
                report.getAsJsonArray("warnings").forEach(value -> warnings.add(value.getAsString()));
            return Map.of("operation",op,"upstream_version","0.3.11","verified_result","original-result.json",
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
