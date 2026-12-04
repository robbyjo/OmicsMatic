/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** Exports original COMMOT sender and receiver direction vectors for selected transport matrices. */
final class CommotDirectionCli {
    private record Request(Map<String,String> options, List<String> pathways, boolean total) {}
    private CommotDirectionCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    commot-direction --input AUGMENTED.h5ad --out NEW_DIR
                      (--pathway PATHWAY [--pathway ANOTHER] | --ligand LIGAND --receptor RECEPTOR | --total)
                      [--k 5] [--database-name cellchat] [--spatial-key spatial] [--python PYTHON]
                    Uses the selected COMMOT 0.0.3 transport matrices already stored in the input.
                    --k selects how many top connections to use per spot for direction estimation.
                    directions.tsv contains upstream sender and receiver vectors in the input spot order.
                    """);
            return 0;
        }
        try {
            Request request = parse(args);
            int[] status = {0};
            externalTransaction(request.options(), "commot-direction", (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    status[0] = analyze(request, dir, work, manifest, err);
                } catch (Exception failure) {
                    if (failure instanceof InterruptedException) Thread.currentThread().interrupt();
                    status[0] = CommotCli.report(dir, manifest, err, 2, String.valueOf(failure.getMessage()));
                } finally {
                    PredictDbTraining.remove(work);
                }
            });
            if (status[0] == 0) out.println("Wrote COMMOT direction vectors to " + request.options().get("out"));
            return status[0];
        } catch (Exception failure) {
            err.println("ERROR. " + failure.getMessage());
            return 2;
        }
    }

    private static Request parse(String[] args) {
        var options = new ArrayList<String>();
        var pathways = new LinkedHashSet<String>();
        boolean total = false;
        for (int i = 0; i < args.length; i++) {
            String arg = args[i];
            if ("--total".equals(arg)) {
                if (total) throw new IllegalArgumentException("Duplicate option: --total");
                total = true;
            } else if ("--pathway".equals(arg)) {
                if (++i == args.length || args[i].startsWith("--") || args[i].isBlank())
                    throw new IllegalArgumentException("--pathway requires a name from the transport results.");
                if (!pathways.add(args[i])) throw new IllegalArgumentException("Duplicate pathway: " + args[i]);
            } else {
                options.add(arg);
                if (i + 1 == args.length || args[i + 1].startsWith("--"))
                    throw new IllegalArgumentException(arg + " requires a value.");
                options.add(args[++i]);
            }
        }
        return new Request(options(options.toArray(String[]::new), Set.of("input", "out", "database-name", "spatial-key",
                "python", "k", "ligand", "receptor")), List.copyOf(pathways), total);
    }

    private static int analyze(Request request, Path dir, Path work, Map<String,Object> manifest, PrintStream err)
            throws Exception {
        Map<String,String> options = request.options();
        boolean pair = options.containsKey("ligand") || options.containsKey("receptor");
        if ((pair ? 1 : 0) + (request.total() ? 1 : 0) + (request.pathways().isEmpty() ? 0 : 1) != 1)
            throw new IOException("Choose exactly one selector: one or more --pathway values, a ligand and receptor, or --total.");
        int k = integer(options, "k", 5, 1, Integer.MAX_VALUE);
        String spatialKey = options.getOrDefault("spatial-key", "spatial");
        String database = options.getOrDefault("database-name", "cellchat");
        if (spatialKey.isBlank() || database.isBlank()) throw new IOException("Supply nonempty spatial and database keys.");
        Path input = CommotCli.inputFile(options, "input");
        Object digest = ((Map<?,?>) manifest.get("input_sha256")).get("input");
        if (!(digest instanceof String inputHash)) throw new IOException("The AnnData input appeared after the run started. Retry.");
        String python = CommotCli.selectPython(options);
        Path results = Files.createDirectory(work.resolve("results"));
        Path bridge = CommotCli.copyBridge("commot_direction.py", work, manifest);
        var cmd = new ArrayList<>(List.of(python, "-B", bridge.toString(), "--input", input.toString(),
                "--out", results.toString(), "--database-name", database, "--spatial-key", spatialKey, "--k", Integer.toString(k)));
        manifest.put("python", python);
        manifest.put("database_name", database);
        manifest.put("spatial_key", spatialKey);
        manifest.put("k", k);
        if (pair) {
            cmd.addAll(List.of("--ligand", required(options, "ligand"), "--receptor", required(options, "receptor")));
            manifest.put("selector", "pair");
        } else if (request.total()) {
            cmd.add("--total");
            manifest.put("selector", "total");
        } else {
            for (String pathway : request.pathways()) cmd.addAll(List.of("--pathway", pathway));
            manifest.put("selector", "pathway");
            manifest.put("pathways", request.pathways());
        }
        int status = CommotCli.runPython(cmd, work, dir, manifest, err);
        if (status != 0) return status;
        CommotCli.publishResults(results, dir, List.of("directions.tsv", "runtime.json"), Map.of(input, inputHash), manifest, err);
        return 0;
    }
}
