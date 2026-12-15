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

final class ScibMetricsOriginal {
    static final Set<String> OPTIONS = Set.of("edition","h5ad","embeddings","batch-col","label-col","pre-embedding",
            "profile","metrics","n-jobs","hash-seed","leiden-seed","python","timeout-seconds");
    private static final Set<String> METRICS = Set.of("isolated_labels","nmi_ari_cluster_labels_leiden",
            "nmi_ari_cluster_labels_kmeans","silhouette_label","clisi_knn","silhouette_batch","ilisi_knn",
            "kbet_per_label","graph_connectivity","pcr_comparison");
    private static final String R020_EMBEDDINGS = String.join(",", "X_pca_unintegrated","X_pca_rss","X_scpoli",
            "X_benchmark_aggr_scpoli_level1","X_benchmark_aggr_scpoli_level123","X_benchmark_scpoli_level1",
            "X_benchmark_scpoli_level12","X_benchmark_scpoli_level123","X_benchmark_scanvi_level1",
            "X_benchmark_scanvi_level12","X_benchmark_scanvi_level123","X_benchmark_scvi");
    private ScibMetricsOriginal() {}

    static List<String> arguments(Map<String,String> options) {
        String edition = FollowupSupport.required(options,"edition");
        if (!Set.of("0.3.3","0.5.0").contains(edition)) throw new IllegalArgumentException("Choose scib-metrics --edition 0.3.3 or 0.5.0");
        String profile = options.getOrDefault("profile","standard");
        if (!Set.of("standard","r020").contains(profile)) throw new IllegalArgumentException("Choose --profile standard or r020");
        if (profile.equals("r020") && !edition.equals("0.3.3")) throw new IllegalArgumentException("The R020 study used 0.3.3. Use --profile standard with 0.5.0");
        var args = new ArrayList<>(List.of("--edition",edition,"--profile",profile));
        var inputs = new LinkedHashMap<>(options);
        if (profile.equals("r020")) {
            inputs.putIfAbsent("batch-col","batch");
            inputs.putIfAbsent("label-col","snapseed_pca_unintegrated_level_123");
            inputs.putIfAbsent("embeddings",R020_EMBEDDINGS);
            inputs.putIfAbsent("pre-embedding","X_pca_unintegrated");
        }
        for (String key : List.of("batch-col","label-col"))
            args.addAll(List.of("--"+key, FollowupSupport.required(inputs,key)));
        var embeddings = parseList(FollowupSupport.required(inputs,"embeddings"),"embeddings");
        if (embeddings.contains("Metric Type")) throw new IllegalArgumentException("Rename the embedding reserved by the original table: Metric Type");
        args.addAll(List.of("--embeddings",String.join(",",embeddings)));
        if (inputs.containsKey("pre-embedding")) args.addAll(List.of("--pre-embedding",FollowupSupport.required(inputs,"pre-embedding")));
        String selection = options.getOrDefault("metrics","default");
        if (!selection.equals("default")) {
            if (profile.equals("r020")) throw new IllegalArgumentException("The r020 profile fixes its metrics. Use standard for custom metrics");
            var metrics = parseList(selection,"metrics");
            for (String metric : metrics)
                if (!METRICS.contains(metric)) throw new IllegalArgumentException("Unknown scib-metrics metric: "+metric);
            args.addAll(List.of("--metrics",String.join(",",metrics)));
        }
        int jobs = FollowupSupport.integer(options,"n-jobs",profile.equals("r020") ? -1 : 1,-1,Integer.MAX_VALUE);
        if (jobs == 0) throw new IllegalArgumentException("Use --n-jobs -1 or a positive integer");
        args.addAll(List.of("--n-jobs",Integer.toString(jobs)));
        if (options.containsKey("leiden-seed")) args.addAll(List.of("--leiden-seed",
                Integer.toString(FollowupSupport.integer(options,"leiden-seed",0,0,Integer.MAX_VALUE))));
        return args;
    }

    private static List<String> parseList(String text, String key) {
        var values = new java.util.LinkedHashSet<String>();
        for (String token : text.split(",",-1)) {
            String value = token.trim();
            if (value.isEmpty() || !values.add(value) || value.matches(".*[\\r\\n\\t].*"))
                throw new IllegalArgumentException("Supply distinct nonempty single-line names with --"+key);
        }
        return new ArrayList<>(values);
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        List<String> flags = arguments(options);
        if (!options.containsKey("h5ad"))
            throw new VariantScoreAnalysis.Unavailable("Supply --h5ad with the cell embeddings, batch and label metadata");
        var inputs = new LinkedHashMap<String,Path>();
        inputs.put("h5ad", GgdistData.file(options, "h5ad", manifest));
        int timeout = FollowupSupport.integer(options,"timeout-seconds",3600,1,Integer.MAX_VALUE);
        String python = options.getOrDefault("python", System.getenv().getOrDefault("SCIB_METRICS_PYTHON",
                System.getProperty("os.name").startsWith("Windows") ? "python" : "python3"));
        if (python.contains("/") || python.contains("\\")) python = Path.of(python).toAbsolutePath().normalize().toString();
        var products = List.of("scores-raw.tsv","scores-scaled.tsv","embedding-sizes.tsv","runtime.json");
        Path scratch = Files.createTempDirectory(dir,"scib-metrics-");
        Path log = dir.toAbsolutePath().getParent().resolve("scib-metrics.log");
        try {
            Path worker = scratch.resolve("run_scib_metrics.py");
            try (var stream = ScibMetricsOriginal.class.getResourceAsStream("/org/jlinalg/cli/scibmetrics/run_scib_metrics.py")) {
                if (stream == null) throw new IOException("Restore the packaged scib-metrics entry point");
                Files.copy(stream,worker);
            }
            var command = new ArrayList<>(List.of(python,"-B",worker.toAbsolutePath().toString()));
            command.addAll(flags);
            inputs.forEach((key,path) -> command.addAll(List.of("--"+key,path.toString())));
            int hashSeed = FollowupSupport.integer(options,"hash-seed",0,0,Integer.MAX_VALUE);
            int status = execute(command,scratch,log,timeout,hashSeed);
            if (status != 0) {
                String detail;
                try (var lines = Files.lines(log,StandardCharsets.UTF_8)) {
                    detail = lines.map(String::strip).filter(s -> s.startsWith("SKIP3:") || s.startsWith("FAIL2:"))
                            .reduce((a,b) -> b).orElse("Inspect scib-metrics.log");
                }
                if (status == 3) throw new VariantScoreAnalysis.Unavailable(detail);
                throw new IOException("Original scib-metrics exited " + status + ". " + detail);
            }
            for (var entry : inputs.entrySet())
                if (!FollowupSupport.hash(entry.getValue()).equals(manifest.get(entry.getKey()+"_sha256")))
                    throw new IOException("Input changed during scib-metrics analysis: " + entry.getValue());
            JsonObject info = JsonParser.parseString(Files.readString(scratch.resolve("runtime.json"))).getAsJsonObject();
            if (!options.get("edition").equals(info.get("edition").getAsString())
                    || info.get("n_cells").getAsInt() < 1 || info.get("n_embeddings").getAsInt() < 1)
                throw new IOException("Invalid original scib-metrics result. Inspect scib-metrics.log");
            info.getAsJsonArray("warnings").forEach(x -> warnings.add(x.getAsString()));
            var hashes = new LinkedHashMap<String,String>();
            for (String name : products) {
                Path result = scratch.resolve(name);
                if (!Files.isRegularFile(result) || Files.size(result) == 0) throw new IOException("Missing original " + name);
                hashes.put(name, FollowupSupport.hash(result));
            }
            for (String name : products) Files.move(scratch.resolve(name),dir.resolve(name));
            manifest.put("runtime",info);
            manifest.put("output_sha256",hashes);
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }

    private static int execute(List<String> command, Path scratch, Path log, int timeout, int hashSeed) throws Exception {
        Process child;
        try {
            ProcessBuilder builder = new ProcessBuilder(command).directory(scratch.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile());
            builder.environment().put("PYTHONIOENCODING", "utf-8");
            builder.environment().put("PYTHONHASHSEED",Integer.toString(hashSeed));
            child = builder.start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Select the Python executable containing the requested scib-metrics edition with --python");
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("Original scib-metrics exceeded --timeout-seconds. Inspect scib-metrics.log or increase the limit");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
            }
        }
    }
}
