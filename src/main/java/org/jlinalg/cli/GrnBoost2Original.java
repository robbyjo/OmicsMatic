/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.apache.commons.csv.CSVFormat;

/** Transport to the installed Arboreto Python distribution. */
final class GrnBoost2Original {
    private GrnBoost2Original() {}

    static void run(Map<String,String> options, Path products, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        int timeout = FollowupSupport.integer(options, "timeout", 86400, 1, Integer.MAX_VALUE);
        if (options.containsKey("matrix-genes") && options.containsKey("cell-id-column")) {
            throw new IOException("--cell-id-column applies to a TSV. Use --matrix-genes alone for Matrix Market input.");
        }
        var settings = new ArrayList<String>();
        for (String key : List.of("workers", "early-stop-window", "limit")) {
            if (options.containsKey(key)) {
                int value = FollowupSupport.integer(options, key, 1, 1, Integer.MAX_VALUE);
                settings.addAll(List.of("--" + key, Integer.toString(value)));
            }
        }
        if (options.containsKey("seed")) {
            long seed;
            try {
                seed = Long.parseLong(FollowupSupport.required(options, "seed"));
            } catch (NumberFormatException ex) {
                throw new IOException("--seed must be an integer between 0 and 4294967295", ex);
            }
            if (seed < 0 || seed > 0xffff_ffffL) throw new IOException("--seed must be between 0 and 4294967295");
            settings.addAll(List.of("--seed", Long.toString(seed)));
        }
        if (options.containsKey("cell-id-column")) {
            settings.addAll(List.of("--cell-id-column", FollowupSupport.required(options, "cell-id-column")));
        }

        var inputs = new LinkedHashMap<String,AnalysisFileSupport.Pin>();
        inputs.put("expression", AnalysisFileSupport.input(options, "expression"));
        for (String key : List.of("matrix-genes", "tf-names")) {
            if (options.containsKey(key)) inputs.put(key, AnalysisFileSupport.input(options, key));
        }
        var hashes = new LinkedHashMap<String,String>();
        inputs.forEach((key, pin) -> hashes.put(key, pin.sha256()));
        manifest.put("input_sha256", hashes);

        Path scratch = Files.createTempDirectory(products, "arboreto-");
        try {
            Path worker = scratch.resolve("grnboost2.py");
            try (var src = GrnBoost2Original.class.getResourceAsStream("/org/jlinalg/cli/grnboost2.py")) {
                if (src == null) throw new IOException("Restore the OmicsMatic package containing grnboost2.py");
                Files.copy(src, worker);
            }
            var command = new ArrayList<>(List.of(FollowupSupport.executable(options.getOrDefault("python", "python")),
                    "-B", worker.toString()));
            inputs.forEach((key, pin) -> command.addAll(List.of("--" + key, pin.path().toString())));
            command.addAll(settings);
            Path result = Files.createDirectory(scratch.resolve("result"));
            command.addAll(List.of("--out", result.toString()));
            Path log = products.resolve("original.log");
            int code;
            try {
                code = AnalysisFileSupport.process(command, log, scratch, timeout);
            } catch (VariantScoreAnalysis.Unavailable ex) {
                throw new VariantScoreAnalysis.Unavailable(ex.getMessage() + ". Set --python to Python with Arboreto installed");
            }
            if (code == 3) {
                throw new VariantScoreAnalysis.Unavailable("Arboreto prerequisite unavailable. " + AnalysisFileSupport.diagnostic(log)
                        + ". Supply --python with the required packages");
            }
            if (code != 0) throw new IOException("Arboreto exited with code " + code + ". " + AnalysisFileSupport.diagnostic(log));
            verifyResult(result, options, warnings);
            for (var pin : inputs.values()) pin.check();
            for (String file : List.of("adjacencies.tsv", "runtime.json")) {
                Files.move(result.resolve(file), products.resolve(file));
            }
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }

    static void verifyResult(Path result, Map<String,String> options, List<String> warnings) throws IOException {
        Path runtime = result.resolve("runtime.json");
        Path edges = result.resolve("adjacencies.tsv");
        if (!Files.isRegularFile(runtime) || !Files.isRegularFile(edges)) {
            throw new IOException("Arboreto did not return both runtime.json and adjacencies.tsv");
        }
        JsonObject report;
        try (var reader = Files.newBufferedReader(runtime)) {
            report = JsonParser.parseReader(reader).getAsJsonObject();
        }
        if (!report.has("edge_count") || !report.get("edge_count").isJsonPrimitive()
                || !report.get("edge_count").getAsJsonPrimitive().isNumber()
                || !report.has("warnings") || !report.get("warnings").isJsonArray()) {
            throw new IOException("Arboreto runtime.json must record the edge count and warnings");
        }
        long expected = report.get("edge_count").getAsBigDecimal().longValueExact();
        if (expected < 0 || (options.containsKey("limit") && expected > Integer.parseInt(options.get("limit")))) {
            throw new IOException("Arboreto returned an invalid edge count");
        }
        long count = 0;
        double previous = Double.POSITIVE_INFINITY;
        // The Python writer emits literal identifiers and forbids embedded tabs and newlines.
        var format = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                .setQuote(null).setIgnoreSurroundingSpaces(false).get();
        try (var reader = Files.newBufferedReader(edges); var table = format.parse(reader)) {
            if (!table.getHeaderNames().equals(List.of("TF", "target", "importance"))) {
                throw new IOException("Unexpected Arboreto adjacency columns");
            }
            for (var row : table) {
                String tf = AnalysisFileSupport.field(row, "TF");
                String target = AnalysisFileSupport.field(row, "target");
                double weight = AnalysisFileSupport.number(AnalysisFileSupport.field(row, "importance"), "importance");
                if (tf.equals(target) || weight <= 0 || weight > previous) {
                    throw new IOException("Unexpected Arboreto self-edge, weight or edge order at row " + row.getRecordNumber());
                }
                previous = weight;
                count++;
            }
        }
        if (count != expected) throw new IOException("Arboreto adjacency row count differs from runtime.json");
        for (var warning : report.getAsJsonArray("warnings")) {
            if (!warning.isJsonPrimitive() || !warning.getAsJsonPrimitive().isString()) {
                throw new IOException("Invalid Arboreto warning field");
            }
            warnings.add(warning.getAsString());
        }
        if (count == 0 && warnings.isEmpty()) {
            warnings.add("Arboreto returned no positive edges. Check regulator overlap and expression variation.");
        }
    }
}
