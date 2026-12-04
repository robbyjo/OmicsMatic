/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** Runs the original COMMOT spatial transport solver on a local AnnData section. */
final class CommotCli {
    private static final String VERSION = "0.0.3";
    private static final String SETUP = "Select a Python environment with COMMOT 0.0.3 and its dependencies using --python.";
    private static final List<String> OUTPUTS = List.of("augmented.h5ad", "sender.tsv", "receiver.tsv",
            "matrices.tsv", "ligand-receptors.tsv", "runtime.json");

    private CommotCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    commot --input SECTION.h5ad --distance RADIUS --out NEW_DIR
                      [--python PYTHON] [--spatial-key spatial] [--min-cell-pct 0.05]
                      [--ligrec PAIRS.tsv] [--database-name cellchat]
                    Supply spatial coordinates in obsm and a radius in their coordinate units.
                    Uses human CellChat Secreted Signaling, heteromeric complexes and pathway sums.
                    An explicit ligand-receptor TSV supplies ligand, receptor and pathway columns.
                    Outputs results/augmented.h5ad with transport matrices, sender and receiver totals,
                    matrix summaries, filtered pairs and runtime details. See WARNINGS.md when present.
                    """);
            return 0;
        }
        try {
            var options = options(args, Set.of("input", "distance", "out", "python", "spatial-key",
                    "min-cell-pct", "database-name", "ligrec"));
            int[] status = {0};
            externalTransaction(options, "commot", (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    status[0] = analyze(options, dir, work, manifest, err);
                } catch (Exception e) {
                    if (e instanceof InterruptedException) Thread.currentThread().interrupt();
                    status[0] = report(dir, manifest, err, 2, String.valueOf(e.getMessage()));
                } finally {
                    PredictDbTraining.remove(work);
                }
            });
            if (status[0] == 0) out.println("Wrote COMMOT spatial communication results to " + options.get("out"));
            return status[0];
        } catch (Exception e) {
            err.println("ERROR. " + e.getMessage());
            return 2;
        }
    }

    private static int analyze(Map<String,String> options, Path dir, Path work, Map<String,Object> manifest,
                               PrintStream err) throws Exception {
        required(options, "distance");
        double distance = number(options, "distance", Double.NaN);
        double fraction = number(options, "min-cell-pct", 0.05);
        if (distance <= 0) throw new IOException("--distance must be positive and use the coordinate units of the input.");
        if (fraction < 0 || fraction > 1) throw new IOException("--min-cell-pct must be in [0, 1].");
        String spatialKey = options.getOrDefault("spatial-key", "spatial");
        String name = options.getOrDefault("database-name", "cellchat");
        if (spatialKey.isBlank() || name.isBlank()) throw new IOException("Supply nonempty spatial and database keys.");

        Path input = inputFile(options, "input");
        var inputs = new LinkedHashMap<Path,String>();
        // externalTransaction already hashed the AnnData before entering this operation.
        Object digest = ((Map<?,?>) manifest.get("input_sha256")).get("input");
        if (!(digest instanceof String inputHash)) throw new IOException("The AnnData input appeared after the run started. Retry.");
        inputs.put(input, inputHash);
        Path results = Files.createDirectory(work.resolve("results"));
        Path bridge = copyBridge("commot_spatial.py", work, manifest);
        String python = selectPython(options);
        manifest.put("python", python);
        manifest.put("distance", distance);
        manifest.put("min_cell_pct", fraction);
        manifest.put("spatial_key", spatialKey);
        manifest.put("database_name", name);
        var cmd = new ArrayList<>(List.of(python, "-B", bridge.toString(), "--input", input.toString(),
                "--distance", Double.toString(distance), "--min-cell-pct", Double.toString(fraction),
                "--spatial-key", spatialKey, "--database-name", name, "--out", results.toString()));
        if (options.containsKey("ligrec")) {
            Path pairs = inputFile(options, "ligrec");
            String pairHash = hash(pairs);
            inputs.put(pairs, pairHash);
            manifest.put("input_sha256", Map.of("input", inputHash, "ligrec", pairHash));
            cmd.addAll(List.of("--lr-table", pairs.toString()));
        }

        int runStatus = runPython(cmd, work, dir, manifest, err);
        if (runStatus != 0) return runStatus;
        publishResults(results, dir, OUTPUTS, inputs, manifest, err);
        return 0;
    }

    static Path copyBridge(String resource, Path work, Map<String,Object> manifest) throws IOException {
        Path bridge = work.resolve(resource);
        try (var source = CommotCli.class.getResourceAsStream(resource)) {
            if (source == null) throw new IOException("The packaged COMMOT bridge is missing. Use the complete OmicsMatic JAR.");
            Files.copy(source, bridge);
        }
        manifest.put("bridge_sha256", hash(bridge));
        return bridge;
    }

    static int runPython(List<String> cmd, Path work, Path dir, Map<String,Object> manifest,
                         PrintStream err) throws IOException, InterruptedException {
        Path log = dir.resolve("commot.log");
        Process child;
        try {
            child = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile()).start();
        } catch (IOException failure) {
            return report(dir, manifest, err, 3, "Could not start " + cmd.get(0) + ". " + SETUP);
        }
        int exit;
        try {
            exit = child.waitFor();
        } catch (InterruptedException interrupted) {
            child.descendants().forEach(ProcessHandle::destroyForcibly);
            child.destroyForcibly();
            child.waitFor();
            throw interrupted;
        }
        manifest.put("runtime_exit_code", exit);
        if (exit != 0) {
            String last;
            try (var lines = Files.lines(log)) {
                last = lines.filter(line -> !line.isBlank()).reduce((first, next) -> next).orElse("See commot.log.");
            }
            return report(dir, manifest, err, exit == 3 ? 3 : 2, last + (exit == 3 ? " " + SETUP : ""));
        }

        return 0;
    }

    static void publishResults(Path results, Path dir, List<String> products, Map<Path,String> inputs,
                               Map<String,Object> manifest, PrintStream err) throws IOException {
        for (String filename : products) {
            Path product = results.resolve(filename);
            if (!Files.isRegularFile(product, LinkOption.NOFOLLOW_LINKS) || Files.size(product) == 0)
                throw new IOException("COMMOT produced an incomplete " + filename + ". Inspect commot.log.");
        }
        if (!VERSION.equals(RegenieRuntime.object(results.resolve("runtime.json")).get("commot_version")))
            throw new IOException("The output did not identify COMMOT " + VERSION + ". Inspect commot.log.");
        RegenieRuntime.verify(inputs);
        Path warnings = results.resolve("WARNINGS.md");
        if (Files.isRegularFile(warnings, LinkOption.NOFOLLOW_LINKS)) {
            Files.copy(warnings, dir.resolve("WARNINGS.md"));
            err.println(Files.readString(warnings));
            manifest.put("analysis_status", "completed-with-warnings");
        } else {
            manifest.put("analysis_status", "completed");
        }
        Files.move(results, dir.resolve("results"));
    }

    static Path inputFile(Map<String,String> options, String key) throws IOException {
        Path file = Path.of(required(options, key));
        if (!Files.isRegularFile(file)) throw new IOException("Supply a readable file with --" + key + ": " + file);
        return file.toRealPath();
    }

    static String selectPython(Map<String,String> options) {
        if (options.containsKey("python")) return executable(required(options, "python"));
        Path known = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "commot", VERSION, "bin", "python");
        if (Files.isExecutable(known)) return known.toString();
        return RegenieRuntime.windows() ? "python" : "python3";
    }

    static int report(Path dir, Map<String,Object> manifest, PrintStream err, int code, String detail) throws IOException {
        String message = (code == 3 ? "SKIPPED. " : "ERROR. ") + detail
                + "\nInspect commot.log when present and rerun in a new output directory.";
        manifest.put("analysis_status", code == 3 ? "skipped" : "failed");
        Files.writeString(dir.resolve("WARNINGS.md"), "# Warnings and required actions\n\n" + message + "\n");
        err.println(message);
        return code;
    }
}
