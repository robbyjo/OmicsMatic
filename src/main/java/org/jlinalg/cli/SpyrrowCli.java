/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.singlecell.SpyrrowTables;

final class SpyrrowCli {
    private SpyrrowCli() {}

    private static final String HELP = """
            spyrrow communication --expression CELLS_BY_GENES.tsv[.gz] --coordinates XY.tsv[.gz]
              --interactions PAIRS.tsv[.gz] --out NEW_DIR [--distance NUMBER] [--graph source|p167]
              [--python INTERPRETER]
            Supply one spatial coordinate system per run. Expression starts with cell, then gene names.
            Coordinates have cell, x and y columns. Interaction rows have ligand and receptor columns.
            Use tools/literature/spyrrow_reference.py to export the authors' 4,028 human pairs.
            The default source graph excludes self-pairs and uses distance < cutoff (default 0.04).
            The native p167 graph includes self-pairs and uses distance <= cutoff (default 200 global pixels).
            Native Java writes scores.tsv.gz with both directions and four per-cell gene score blocks.
            --python runs the original Spyrrow 0.1 function in that interpreter. See the guide for Python dependencies.
            Review WARNINGS.md for the cause and required action on a failed or skipped run.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.stream(args).anyMatch(a -> a.equals("--help") || a.equals("-h"))) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("communication")) throw new IllegalArgumentException("Choose communication");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("expression", "coordinates", "interactions", "distance", "graph", "out", "python"));
            return VariantScoreAnalysis.execute("spyrrow", "communication", options, out, err,
                    (dir, manifest, warnings) -> score(options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See spyrrow communication --help.");
            return 2;
        }
    }

    private static void score(Map<String,String> options, Path dir, Map<String,Object> manifest,
                              List<String> warnings) throws IOException {
        String graph = options.getOrDefault("graph", "source");
        boolean p167 = switch (graph) {
            case "source" -> false;
            case "p167" -> true;
            default -> throw new IllegalArgumentException("Choose --graph source or p167");
        };
        if (p167 && options.containsKey("python")) {
            throw new IllegalArgumentException("The original Python function uses the source graph. For the archived P167 graph, run Java without --python");
        }
        double distance = FollowupSupport.number(options, "distance", p167 ? 200.0 : 0.04);
        if (distance < 0) throw new IllegalArgumentException("Supply a nonnegative --distance in the coordinate units");
        Map<String,String> hashes = new LinkedHashMap<>();
        manifest.put("input_sha256", hashes);
        Path expression = input("expression", options, hashes);
        Path coordinates = input("coordinates", options, hashes);
        Path interactions = input("interactions", options, hashes);
        Path output = dir.resolve("scores.tsv.gz");
        manifest.put("reference_version", "0.1");
        manifest.put("reference_commit", "18cf78611c22bfb5ea7a6373a9e1c0bb5bec9b77");
        manifest.put("graph", graph);
        manifest.put(p167 ? "distance_at_most" : "distance_strictly_below", distance);
        manifest.put("include_self", p167);
        if (p167) {
            manifest.put("graph_provenance", "P167 released cell-pair table, inclusive radius and self-pairs");
            if (!options.containsKey("distance")) {
                warnings.add("The P167 graph uses the study radius of 200 global pixels. Confirm that the supplied coordinates have this scale.");
            }
        } else if (!options.containsKey("distance")) {
            warnings.add("Using the Spyrrow source default distance of 0.04. Check the units of your coordinates before interpreting the neighborhood.");
        }
        if (options.containsKey("python")) {
            manifest.put("engine", "original-python-function");
            var diagnostics = new ByteArrayOutputStream();
            int code;
            try (var log = new PrintStream(diagnostics, true, StandardCharsets.UTF_8)) {
                code = SpyrrowOriginal.run(expression, coordinates, interactions, distance, output,
                        FollowupSupport.executable(FollowupSupport.required(options, "python")), log);
            }
            String message = diagnostics.toString(StandardCharsets.UTF_8).strip();
            if (code == 3) throw new VariantScoreAnalysis.Unavailable(message);
            if (code != 0) throw new IOException(message);
            if (!message.isEmpty()) warnings.add(message);
        } else {
            manifest.put("engine", "native-java");
            var result = SpyrrowTables.run(expression, coordinates, interactions, distance, output, p167);
            manifest.put("cells", result.cells());
            manifest.put("genes", result.genes());
            manifest.put("database_rows", result.databaseRows());
            manifest.put("mapped_interactions", result.mappedInteractions());
            manifest.put("cell_pairs", result.pairs());
            manifest.put("score_columns", result.columns());
            manifest.put("nonfinite_values", result.nonfiniteValues());
            warnings.addAll(result.warnings());
        }
        if (!Files.isRegularFile(output)) throw new IOException("The selected engine did not produce scores.tsv.gz");
    }

    private static Path input(String name, Map<String,String> options, Map<String,String> hashes) throws IOException {
        Path file = Path.of(FollowupSupport.required(options, name)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Supply the --" + name + " TSV at " + file);
        hashes.put(name, FollowupSupport.hash(file));
        return file;
    }
}
