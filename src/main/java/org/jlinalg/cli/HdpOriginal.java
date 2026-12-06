/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

final class HdpOriginal {
    private HdpOriginal() {}
    static final String SOURCE = "c78989b537a3b1c677a10df6c23725dca10bdac5";
    private static final Set<String> FILES = Set.of("counts", "chains", "priors", "state", "posterior", "categories", "nodes");

    static Map<String,Object> run(String op, Map<String,String> opts, Path stage, Path products) throws Exception {
        if (!op.equals("extract-original")) {
            for (String key : List.of("burnin", "draws", "space", "initial-clusters")) FollowupSupport.required(opts,key);
            if (opts.containsKey("priors") != opts.containsKey("prior-pseudocount") ||
                    opts.containsKey("prior-seed") && !opts.containsKey("priors"))
                throw new IllegalArgumentException("Provide --priors together with --prior-pseudocount; --prior-seed applies to that model");
        }
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",0,0,Integer.MAX_VALUE);
        String executable = FollowupSupport.executable(opts.getOrDefault("rscript", "Rscript"));
        if (opts.containsKey("r-library") && !Files.isDirectory(Path.of(opts.get("r-library"))))
            throw new NoSuchFileException("R package library " + opts.get("r-library"));
        Path work = Files.createDirectory(stage.resolve("worker"));
        var hashes = new TreeMap<String,String>();
        try {
            for (String name : List.of("worker.R", "model.R", "output.R")) {
                try (InputStream resource = HdpOriginal.class.getResourceAsStream("/org/jlinalg/hdp/" + name)) {
                    if (resource == null) throw new IOException("Missing packaged hdp worker " + name);
                    Path file = work.resolve(name);
                    Files.copy(resource, file);
                    hashes.put(name, FollowupSupport.hash(file));
                }
            }
            var cmd = new ArrayList<>(List.of(executable, "--vanilla", work.resolve("worker.R").toString(),
                    op, products.toString(), stage.toString(), work.toString()));
            for (var entry : opts.entrySet()) {
                String k = entry.getKey();
                if (Set.of("out", "rscript", "timeout-seconds").contains(k)) continue;
                String v = entry.getValue();
                cmd.add(k);
                cmd.add(FILES.contains(k) || k.equals("r-library") ? Path.of(v).toAbsolutePath().normalize().toString() : v);
            }
            var builder = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(stage.resolve("runtime.log").toFile());
            Process process;
            try {
                process = builder.start();
            } catch (IOException e) {
                throw new NoSuchFileException("Cannot launch " + executable + " (" + e.getMessage() + "). Install R and specify --rscript");
            }
            try {
                if (timeout == 0) process.waitFor();
                else if (!process.waitFor(timeout, TimeUnit.SECONDS))
                    throw new IOException("Original hdp exceeded --timeout-seconds " + timeout);
            } finally {
                if (process.isAlive()) {
                    process.descendants().forEach(ProcessHandle::destroyForcibly);
                    process.destroyForcibly().waitFor();
                }
            }
            Path detail = stage.resolve("runtime-error.txt");
            String reason = Files.isRegularFile(detail) ? Files.readString(detail).strip() : "See runtime.log";
            if (process.exitValue() == 3) throw new NoSuchFileException(reason);
            if (process.exitValue() != 0) throw new IOException("R exited " + process.exitValue() + ". " + reason);
            var required = new ArrayList<>(List.of("categories.tsv", "node-labels.tsv", "chain-settings.tsv",
                    "posterior-draws.tsv.gz", "likelihood.tsv.gz", "runtime.tsv"));
            if (!op.equals("extract-original")) required.add("posterior.rds");
            if (!op.equals("sample-original")) required.addAll(List.of("category-counts.tsv.gz", "dp-counts.tsv.gz",
                    "category-distributions.tsv", "dp-distributions.tsv", "summary.tsv"));
            for (String file : required)
                if (!Files.isRegularFile(products.resolve(file)) || Files.size(products.resolve(file)) == 0)
                    throw new IOException("Original hdp produced no usable " + file);
            Path warnings = stage.resolve("runtime-warnings.txt");
            return Map.of("operation", op, "reference_source_commit", SOURCE, "worker_sha256", hashes,
                    "warnings", Files.exists(warnings) ? Files.readAllLines(warnings) : List.of());
        } finally {
            FollowupSupport.removeTree(work);
        }
    }
}
