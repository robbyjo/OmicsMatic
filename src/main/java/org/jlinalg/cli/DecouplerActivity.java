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

final class DecouplerActivity {
    static final Set<String> OPTIONS = Set.of("matrix", "network", "source-col", "target-col", "weight-col",
            "min-n", "batch-size", "timeout-seconds", "python");
    private static final List<String> PRODUCTS = List.of("estimates.tsv", "pvalues.tsv", "runtime.json");

    private DecouplerActivity() {}

    static void run(String operation, Map<String,String> options, Path dir,
                    Map<String,Object> manifest, List<String> warnings) throws Exception {
        if (!Set.of("ulm", "mlm").contains(operation))
            throw new IllegalArgumentException("Select decoupler ulm or mlm");
        int min = FollowupSupport.integer(options, "min-n", 5, 1, Integer.MAX_VALUE);
        int batch = FollowupSupport.integer(options, "batch-size", 10000, 1, Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 900, 1, Integer.MAX_VALUE);
        Path matrix = GgdistData.file(options, "matrix", manifest);
        Path network = GgdistData.file(options, "network", manifest);
        String python = options.getOrDefault("python", System.getenv().getOrDefault("DECOUPLER_PYTHON",
                System.getProperty("os.name").startsWith("Windows") ? "python" : "python3"));
        if (python.contains("/") || python.contains("\\")) python = Path.of(python).toAbsolutePath().normalize().toString();
        Path scratch = Files.createTempDirectory(dir, "activity-");
        Path log = dir.toAbsolutePath().getParent().resolve("activity.log");
        try {
            Path worker = scratch.resolve("run_activity.py");
            try (var stream = DecouplerActivity.class.getResourceAsStream("/org/jlinalg/cli/decoupler/run_activity.py")) {
                if (stream == null) throw new IOException("Restore the packaged decoupler activity entry point");
                Files.copy(stream, worker);
            }
            var command = new ArrayList<>(List.of(python, "-B", worker.toAbsolutePath().toString(), operation,
                    matrix.toString(), network.toString(), "--min-n", Integer.toString(min),
                    "--batch-size", Integer.toString(batch)));
            for (String flag : List.of("source-col", "target-col", "weight-col")) {
                if (options.containsKey(flag)) command.addAll(List.of("--" + flag, FollowupSupport.required(options, flag)));
            }
            int status = execute(command, scratch, log, timeout);
            if (status != 0) {
                String detail;
                try (var lines = Files.lines(log, StandardCharsets.UTF_8)) {
                    detail = lines.filter(s -> !s.isBlank()).reduce((a,b) -> b).orElse("Inspect activity.log");
                }
                if (status == 3) throw new VariantScoreAnalysis.Unavailable(detail);
                throw new IOException("Original decoupler exited " + status + ". " + detail);
            }
            for (var entry : Map.of("matrix", matrix, "network", network).entrySet()) {
                if (!FollowupSupport.hash(entry.getValue()).equals(manifest.get(entry.getKey() + "_sha256")))
                    throw new IOException("Input changed during activity inference: " + entry.getValue());
            }
            JsonObject info = JsonParser.parseString(Files.readString(scratch.resolve("runtime.json"))).getAsJsonObject();
            if (!operation.equals(info.get("operation").getAsString())
                    || !"1.5.0".equals(info.getAsJsonObject("versions").get("decoupler").getAsString())
                    || info.get("output_observations").getAsInt() < 1 || info.get("output_sources").getAsInt() < 1)
                throw new IOException("Invalid decoupler runtime record. Inspect activity.log");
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
            throw new VariantScoreAnalysis.Unavailable("Select the Python executable containing decoupler==1.5.0 with --python");
        }
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("Original decoupler exceeded --timeout-seconds. Inspect activity.log or increase the limit");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
            }
        }
    }
}
