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

/** Transports identified cell embeddings to the selected unmodified Harmony-PyTorch release. */
final class HarmonyPytorchOriginal {
    static final Set<String> OPTIONS = Set.of("edition","h5ad","use-rep","embedding","metadata","batch-cols","cell-col","reference","levels","weights","n-neighbors",
            "n-clusters","max-iter-harmony","max-iter-clustering","tol-harmony","tol-clustering","ridge-lambda","sigma",
            "block-proportion","theta","tau","correction-method","random-state","n-jobs","use-gpu","python","timeout-seconds");

    private HarmonyPytorchOriginal() {}

    static List<String> arguments(Map<String,String> opts) {
        String edition = opts.getOrDefault("edition","0.1.7");
        if (!Set.of("0.1.7","0.1.8").contains(edition))
            throw new IllegalArgumentException("Choose Harmony-PyTorch --edition 0.1.7 or 0.1.8");
        var flags = new ArrayList<>(List.of("--edition",edition));
        var keys = new LinkedHashSet<String>();
        for (String token : FollowupSupport.required(opts,"batch-cols").split(",",-1)) {
            String key = token.trim();
            if (key.isBlank() || key.matches(".*[\\r\\n\\t].*") || !keys.add(key))
                throw new IllegalArgumentException("Supply distinct, nonempty --batch-cols in the order used to define batches");
        }
        flags.addAll(List.of("--batch-cols",String.join(",",keys)));
        boolean h5 = opts.containsKey("h5ad");
        if (h5 && (opts.containsKey("embedding") || opts.containsKey("metadata") || opts.containsKey("cell-col")))
            throw new IllegalArgumentException("Use --h5ad and its observation index, or --embedding with --metadata");
        if (!h5 && opts.containsKey("use-rep")) throw new IllegalArgumentException("--use-rep selects an H5AD coordinate array");
        flags.addAll(h5 ? List.of("--use-rep",opts.getOrDefault("use-rep","X_pca"))
                        : List.of("--cell-col",opts.getOrDefault("cell-col","cell")));
        for (String key : List.of("n-clusters","max-iter-harmony","max-iter-clustering","random-state","tau","n-jobs")) {
            if (!opts.containsKey(key)) continue;
            int min = switch (key) { case "tau", "random-state" -> 0; case "n-jobs" -> -1; default -> 1; };
            int value = FollowupSupport.integer(opts,key,1,min,Integer.MAX_VALUE);
            if (key.equals("n-jobs") && value == 0) throw new IllegalArgumentException("Use --n-jobs -1 or a positive integer");
            flags.addAll(List.of("--"+key,Integer.toString(value)));
        }
        for (String key : List.of("sigma","tol-harmony","tol-clustering","ridge-lambda","theta","block-proportion")) {
            if (!opts.containsKey(key)) continue;
            double value = FollowupSupport.number(opts,key,0);
            if (!Double.isFinite(value) || value < 0 || (key.equals("sigma") && value == 0)
                    || (key.equals("block-proportion") && (value == 0 || value > 1)))
                throw new IllegalArgumentException("Invalid value for --"+key+": "+value);
            flags.addAll(List.of("--"+key,Double.toString(value)));
        }
        if (opts.containsKey("correction-method")) {
            String method = opts.get("correction-method");
            if (!Set.of("fast","original").contains(method)) throw new IllegalArgumentException("Choose --correction-method fast or original");
            flags.addAll(List.of("--correction-method",method));
        }
        if (opts.containsKey("reference") != opts.containsKey("levels"))
            throw new IllegalArgumentException("Supply both --reference and --levels to run the P093 reference-label classifier");
        if (opts.containsKey("weights") || opts.containsKey("n-neighbors")) {
            if (!opts.containsKey("reference"))
                throw new IllegalArgumentException("--weights and --n-neighbors apply to --reference and --levels");
            String weights = opts.getOrDefault("weights","uniform");
            if (!Set.of("uniform","distance").contains(weights)) throw new IllegalArgumentException("Choose --weights uniform or distance");
            flags.addAll(List.of("--weights",weights,"--n-neighbors",
                    Integer.toString(FollowupSupport.integer(opts,"n-neighbors",15,5,Integer.MAX_VALUE))));
        }
        if (FollowupSupport.bool(opts,"use-gpu",false)) flags.add("--use-gpu");
        return flags;
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        List<String> flags = arguments(options);
        var inputs = new LinkedHashMap<String,Path>();
        for (String key : options.containsKey("h5ad") ? List.of("h5ad") : List.of("embedding","metadata")) {
            if (!options.containsKey(key)) throw new VariantScoreAnalysis.Unavailable("Supply --h5ad or both --embedding and --metadata");
            inputs.put(key,GgdistData.file(options,key,manifest));
        }
        if (options.containsKey("reference")) {
            inputs.put("reference",GgdistData.file(options,"reference",manifest));
            inputs.put("levels",GgdistData.file(options,"levels",manifest));
        }
        int timeout = FollowupSupport.integer(options,"timeout-seconds",3600,1,Integer.MAX_VALUE);
        String python = options.getOrDefault("python",System.getenv().getOrDefault("HARMONY_PYTORCH_PYTHON",
                System.getProperty("os.name").startsWith("Windows") ? "python" : "python3"));
        if (python.contains("/") || python.contains("\\")) python = Path.of(python).toAbsolutePath().normalize().toString();
        var products = new ArrayList<>(List.of("corrected.tsv","cells.tsv","runtime.json"));
        Path scratch = Files.createTempDirectory(dir,"harmony-");
        Path log = dir.toAbsolutePath().getParent().resolve("harmony-pytorch.log");
        try {
            Path worker = scratch.resolve("run_harmony.py");
            try (var stream = HarmonyPytorchOriginal.class.getResourceAsStream("/org/jlinalg/cli/harmonypytorch/run_harmony.py")) {
                if (stream == null) throw new IOException("Restore the packaged Harmony-PyTorch worker");
                Files.copy(stream,worker);
            }
            var command = new ArrayList<>(List.of(python,"-B",worker.toAbsolutePath().toString()));
            command.addAll(flags);
            inputs.forEach((key,path) -> command.addAll(List.of("--"+key,path.toString())));
            int status = execute(command,scratch,log,timeout);
            if (status != 0) {
                String detail;
                try (var lines = Files.lines(log,StandardCharsets.UTF_8)) {
                    detail = lines.map(String::strip).filter(s -> s.startsWith("SKIP3:") || s.startsWith("FAIL2:"))
                            .reduce((a,b) -> b).map(s -> s.substring(s.indexOf(':')+1).strip()).orElse("Inspect harmony-pytorch.log");
                }
                if (status == 3) throw new VariantScoreAnalysis.Unavailable(detail);
                throw new IOException("Original Harmony-PyTorch exited " + status + ". " + detail);
            }
            for (var input : inputs.entrySet())
                if (!FollowupSupport.hash(input.getValue()).equals(manifest.get(input.getKey()+"_sha256")))
                    throw new IOException("Input changed during Harmony-PyTorch analysis: "+input.getValue());
            JsonObject info = JsonParser.parseString(Files.readString(scratch.resolve("runtime.json"))).getAsJsonObject();
            if (!options.getOrDefault("edition","0.1.7").equals(info.get("edition").getAsString())
                    || info.get("cells").getAsInt()<1 || info.get("components").getAsInt()<1)
                throw new IOException("Invalid original Harmony-PyTorch result. Inspect harmony-pytorch.log");
            info.getAsJsonArray("warnings").forEach(w -> warnings.add(w.getAsString()));
            if (options.containsKey("reference")) {
                var expert = info.getAsJsonObject("expert");
                if (expert == null || expert.get("scored_cells").getAsInt() != info.get("cells").getAsInt())
                    throw new IOException("Invalid P093 expert output. Inspect harmony-pytorch.log");
                products.addAll(List.of("neighbors.tsv","predictions.tsv"));
                if (!expert.get("prediction_probability_neighbors_identical").getAsBoolean()) products.add("probability-neighbors.tsv");
            }
            var hashes = new LinkedHashMap<String,String>();
            for (String name : products) {
                Path file = scratch.resolve(name);
                if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Missing Harmony-PyTorch output "+name);
                hashes.put(name,FollowupSupport.hash(file));
            }
            for (String name : products) Files.move(scratch.resolve(name),dir.resolve(name));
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
            throw new VariantScoreAnalysis.Unavailable("Select the Python executable containing the requested Harmony-PyTorch edition with --python");
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("Original Harmony-PyTorch exceeded --timeout-seconds. Inspect harmony-pytorch.log or increase the limit");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
            }
        }
    }
}
