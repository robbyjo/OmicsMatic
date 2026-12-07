/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import org.jlinalg.genetics.AdmixtureGraphDepth;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class AdmixTools2GraphCheck {
    private AdmixTools2GraphCheck() {}

    private static List<String[]> columns(Path path, String... names) throws IOException {
        var selected = new ArrayList<String[]>();
        try (var input = Files.newBufferedReader(path)) {
            String first = input.readLine();
            if (first == null) throw new IOException("Empty graph input table " + path);
            var header = Arrays.asList(first.replaceFirst("^\\uFEFF", "").split("\t", -1));
            int[] positions = new int[names.length];
            for (int i = 0; i < names.length; i++) {
                positions[i] = header.indexOf(names[i]);
                if (positions[i] < 0 || positions[i] != header.lastIndexOf(names[i])) {
                    throw new IOException("Expected exactly one column " + names[i] + " in " + path);
                }
            }
            int lineNumber = 1;
            for (String line; (line = input.readLine()) != null;) {
                lineNumber++;
                if (line.isBlank()) continue;
                String[] row = line.split("\t", -1);
                if (row.length != header.size()) {
                    throw new IOException("Wrong number of fields on line " + lineNumber + " of " + path);
                }
                var values = new String[names.length];
                for (int i = 0; i < values.length; i++) values[i] = row[positions[i]];
                selected.add(values);
            }
        }
        return selected;
    }

    private static double bound(String text) throws IOException {
        return switch (text.trim()) {
            case "", "NA", "NaN" -> Double.NaN;
            case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> {
                try { yield Double.parseDouble(text.trim()); }
                catch (NumberFormatException invalid) {
                    throw new IOException("Expected a numeric constraint bound or NA, found " + text);
                }
            }
        };
    }

    private static void check(Map<String, String> options, Path stage, Map<String, Object> manifest,
                              List<String> warnings) throws IOException {
        Path graph = Path.of(FollowupSupport.required(options, "graph"));
        var hashes = new LinkedHashMap<String, String>();
        hashes.put("graph", FollowupSupport.hash(graph));
        var edges = columns(graph, "from", "to").stream()
            .map(r -> new AdmixtureGraphDepth.Edge(r[0], r[1])).toList();
        var depths = AdmixtureGraphDepth.forLeaves(edges);
        var checks = new ArrayList<String>();
        checks.add("pop\tmin\tmax\tnadmix\tstatus");
        int violations = 0;
        int unmatched = 0;
        if (options.containsKey("admix-constraints")) {
            Path file = Path.of(options.get("admix-constraints"));
            hashes.put("admix-constraints", FollowupSupport.hash(file));
            for (String[] row : columns(file, "pop", "min", "max")) {
                if (row[0].isBlank()) throw new IOException("A constraint needs a population identifier");
                double min = bound(row[1]);
                double max = bound(row[2]);
                Integer count = depths.get(row[0]);
                String status;
                if (count == null) {
                    unmatched++;
                    status = "unmatched";
                    warnings.add("No leaf named " + row[0] + ". Check the label. ADMIXTOOLS2 omits this row when testing for violations.");
                } else if (count < min || count > max) {
                    violations++;
                    status = "violated";
                } else {
                    status = "satisfied";
                }
                checks.add(String.join("\t", row) + "\t" + (count == null ? "NA" : count) + "\t" + status);
            }
        }
        var summary = new LinkedHashMap<String, Object>();
        summary.put("satisfies_numadmix", violations == 0);
        summary.put("constraints", checks.size() - 1);
        summary.put("violated", violations);
        summary.put("unmatched", unmatched);
        summary.put("leaves", depths.size());
        var results = new ArrayList<String>();
        results.add("pop\tnadmix");
        depths.forEach((pop, count) -> results.add(pop + "\t" + count));
        Files.write(stage.resolve("results.tsv"), results);
        Files.write(stage.resolve("constraint-checks.tsv"), checks);
        Files.writeString(stage.resolve("constraints.json"), new Gson().toJson(summary) + "\n");
        manifest.put("input_sha256", hashes);
        manifest.put("graph_constraints", summary);
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                Set.of("graph", "admix-constraints", "out"));
            var warnings = new ArrayList<String>();
            int[] code = {0};
            FollowupSupport.transaction(options, "admixtools2-graph-constraints", (stage, manifest) -> {
                try {
                    check(options, stage, manifest, warnings);
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    warnings.add("SKIP3. Missing input " + missing.getMessage() + ". Supply the edge or constraints file and rerun.");
                } catch (IllegalArgumentException | IOException invalid) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + invalid.getMessage() + ". Correct the input and rerun in a new directory.");
                }
                if (code[0] != 0) {
                    for (String name : List.of("results.tsv", "constraint-checks.tsv", "constraints.json"))
                        Files.deleteIfExists(stage.resolve(name));
                }
                String status = code[0] == 3 ? "skipped" : code[0] == 2 ? "failed"
                    : warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status", status);
                Files.writeString(stage.resolve("analysis-status.json"),
                    new Gson().toJson(Map.of("status", status, "exit_code", code[0])) + "\n");
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),
                    "# Graph constraint warnings\n\n" + String.join("\n\n", warnings) + "\n");
            });
            warnings.forEach(err::println);
            if (code[0] == 0) out.println("Wrote graph constraint results to " + options.get("out"));
            return code[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See admixtools2 --help.");
            return 2;
        }
    }
}
