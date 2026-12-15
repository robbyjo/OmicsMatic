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
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class BbknnOriginal {
    static final Set<String> OPTIONS = Set.of("edition","embedding","metadata","h5ad","use-rep","cell-col","batch-col",
            "neighbors-within-batch","n-pcs","trim","approx","metric","use-faiss","use-annoy","n-trees",
            "pynndescent-n-neighbors","pynndescent-random-state","set-op-mix-ratio","local-connectivity",
            "timeout-seconds","python");
    private static final List<String> PRODUCTS = List.of("distances.mtx","connectivities.mtx","cells.tsv","runtime.json");

    private BbknnOriginal() {}

    static List<String> arguments(Map<String,String> options) {
        String edition = FollowupSupport.required(options,"edition");
        if (!Set.of("1.4.1","1.5.1").contains(edition)) throw new IllegalArgumentException("Choose --edition 1.4.1 or 1.5.1");
        if (edition.equals("1.4.1") && List.of("use-annoy","pynndescent-n-neighbors","pynndescent-random-state")
                .stream().anyMatch(options::containsKey))
            throw new IllegalArgumentException("PyNNDescent and --use-annoy are supported by release 1.5.1");
        var args = new ArrayList<>(List.of("--edition",edition));
        for (String key : List.of("n-trees","n-pcs","neighbors-within-batch","trim","pynndescent-n-neighbors","pynndescent-random-state")) {
            if (!options.containsKey(key)) continue;
            int minimum = key.equals("trim") || key.endsWith("state") ? 0 : 1;
            int n = FollowupSupport.integer(options,key,minimum,minimum,Integer.MAX_VALUE);
            args.addAll(List.of("--"+key,Integer.toString(n)));
        }
        for (String key : List.of("set-op-mix-ratio","local-connectivity")) {
            if (!options.containsKey(key)) continue;
            double n = FollowupSupport.number(options,key,1);
            if (n < 0 || (key.equals("set-op-mix-ratio") && n > 1))
                throw new IllegalArgumentException("Invalid --"+key);
            args.addAll(List.of("--"+key,Double.toString(n)));
        }
        for (String key : List.of("approx","use-annoy","use-faiss"))
            if (options.containsKey(key)) args.addAll(List.of("--"+key,Boolean.toString(FollowupSupport.bool(options,key,true))));
        for (String key : List.of("metric","cell-col","batch-col","use-rep"))
            if (options.containsKey(key)) args.addAll(List.of("--"+key,FollowupSupport.required(options,key)));
        return args;
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var flags = arguments(options);
        boolean h5 = options.containsKey("h5ad");
        if (h5 && (options.containsKey("embedding") || options.containsKey("metadata") || options.containsKey("cell-col")))
            throw new IllegalArgumentException("Use --h5ad with its obs index, or specify --embedding and --metadata TSVs");
        if (!h5 && options.containsKey("use-rep")) throw new IllegalArgumentException("--use-rep selects an H5AD obsm entry");
        var pins = new LinkedHashMap<String,Path>();
        for (String key : h5 ? List.of("h5ad") : List.of("embedding","metadata")) {
            if (!options.containsKey(key)) throw new VariantScoreAnalysis.Unavailable("Supply --" + key + " for original BBKNN");
            pins.put(key,GgdistData.file(options,key,manifest));
        }
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 3600, 1, Integer.MAX_VALUE);
        String python = options.getOrDefault("python", System.getenv().getOrDefault("BBKNN_PYTHON",
                System.getProperty("os.name").startsWith("Windows") ? "python" : "python3"));
        if (python.contains("/") || python.contains("\\")) python = Path.of(python).toAbsolutePath().normalize().toString();
        Path scratch = Files.createTempDirectory(dir, "bbknn-");
        Path log = dir.toAbsolutePath().getParent().resolve("bbknn.log");
        try {
            Path worker = scratch.resolve("run_bbknn.py");
            try (var stream = BbknnOriginal.class.getResourceAsStream("/org/jlinalg/cli/bbknn/run_bbknn.py")) {
                if (stream == null) throw new IOException("Restore the packaged BBKNN entry point");
                Files.copy(stream, worker);
            }
            var command = new ArrayList<>(List.of(python,"-B",worker.toAbsolutePath().toString()));
            command.addAll(flags);
            pins.forEach((key,path) -> command.addAll(List.of("--"+key,path.toString())));
            int status = execute(command, scratch, log, timeout);
            if (status != 0) {
                String detail;
                try (var lines = Files.lines(log, StandardCharsets.UTF_8)) {
                    detail = lines.filter(s -> !s.isBlank()).reduce((a,b) -> b).orElse("Inspect bbknn.log");
                }
                if (status == 3) throw new VariantScoreAnalysis.Unavailable(detail);
                throw new IOException("Original BBKNN exited " + status + ". " + detail);
            }
            for (var entry : pins.entrySet()) {
                if (!FollowupSupport.hash(entry.getValue()).equals(manifest.get(entry.getKey() + "_sha256")))
                    throw new IOException("Input changed during graph construction: " + entry.getValue());
            }
            JsonObject info = JsonParser.parseString(Files.readString(scratch.resolve("runtime.json"))).getAsJsonObject();
            if (!options.get("edition").equals(info.get("edition").getAsString())
                    || !options.get("edition").equals(info.getAsJsonObject("versions").get("bbknn").getAsString())
                    || info.get("n_cells").getAsInt()<1 || info.get("n_batches").getAsInt()<1)
                throw new IOException("Invalid original BBKNN record. Inspect bbknn.log");
            info.getAsJsonArray("warnings").forEach(x -> warnings.add(x.getAsString()));
            var hashes = new LinkedHashMap<String,String>();
            for (String name : PRODUCTS) {
                Path output = scratch.resolve(name);
                if (!Files.isRegularFile(output) || Files.size(output) == 0) throw new IOException("Missing original " + name);
                hashes.put(name, FollowupSupport.hash(output));
            }
            for (String name : PRODUCTS) Files.move(scratch.resolve(name), dir.resolve(name));
            manifest.put("runtime", info);
            manifest.put("output_sha256", hashes);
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
            throw new VariantScoreAnalysis.Unavailable("Select the Python executable containing the requested BBKNN edition with --python");
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("Original BBKNN exceeded --timeout-seconds. Inspect bbknn.log or increase the limit");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
            }
        }
    }
}
