/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class GsaMixerNative {
    static final String HELP = """
            gsa-mixer partition --full-snps FULL.snps.csv --baseline-snps BASE.snps.csv --bim MATCHING.bim
                                --sets COORDINATES.tsv [--draws DRAW_H2.tsv] [--extend-bp 10000]
                                [--all-genes coding_genes] [--exclude-ranges CHR:START-END,...] --out DIR
            gsa-mixer report --enrichment FULL.go_test_enrich.csv --magma-sets MAGMA.gsa.out
                             --magma-genes MAGMA.genes.out [--pruned LIST] [--prune-mode original|listed] --out DIR
            gsa-mixer select --enrichment SETS.tsv [--magma-sets MAGMA.gsa.out] [--magma-tests N] [--set-list SET_IDS.txt] --out DIR
            """;
    private static final Gson JSON = new Gson();
    private static final Set<String> FILES = Set.of("full-snps","baseline-snps","bim","sets","draws",
            "enrichment","magma-sets","magma-genes","pruned","set-list");

    private GsaMixerNative() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        String op = args[0];
        Map<String,String> options = null;
        try {
            Set<String> allowed = switch (op) {
                case "partition" -> Set.of("out","full-snps","baseline-snps","bim","sets","draws","extend-bp","all-genes","exclude-ranges");
                case "report" -> Set.of("out","enrichment","magma-sets","magma-genes","pruned","prune-mode");
                case "select" -> Set.of("out","enrichment","magma-sets","magma-tests","set-list");
                default -> throw new IllegalArgumentException("Unknown native GSA-MiXeR operation " + op);
            };
            options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            var parsed = options;
            FollowupSupport.transaction(parsed, "gsa-mixer-" + op, (dir, manifest) -> {
                Map<String,String> hashes = new LinkedHashMap<>();
                for (var e : parsed.entrySet()) {
                    if (FILES.contains(e.getKey())) hashes.put(e.getKey(), FollowupSupport.hash(Path.of(e.getValue())));
                }
                List<String> warnings = new ArrayList<>();
                switch (op) {
                    case "partition" -> GsaMixerPartition.run(parsed, dir, manifest, warnings);
                    case "report" -> GsaMixerReport.run(parsed, dir, manifest, warnings);
                    case "select" -> GsaMixerSelect.run(parsed, dir, manifest, warnings);
                    default -> throw new AssertionError(op);
                }
                manifest.put("upstream_tag", "v2.1.1");
                manifest.put("input_sha256", hashes);
                manifest.put("warnings", warnings);
                String status = warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status", status);
                status(dir, status, 0);
                if (!warnings.isEmpty()) {
                    Files.writeString(dir.resolve("WARNINGS.md"), "# GSA-MiXeR warnings\n\n- " + String.join("\n- ", warnings) + "\n");
                    for (String warning : warnings) err.println("GSA-MiXeR WARNING — " + warning);
                }
            });
            out.println("GSA-MiXeR " + op + " completed in " + parsed.get("out"));
            return 0;
        } catch (Exception error) {
            boolean missing = error instanceof NoSuchFileException;
            int code = missing ? 3 : 2;
            String state = missing ? "skipped" : "failed";
            String action = missing ? "Restore the indicated input file and rerun in a new directory."
                    : "Check the indicated input, column names and options, then rerun in a new directory.";
            String message = "GSA-MiXeR " + state.toUpperCase(Locale.ROOT) + " — " + error.getMessage();
            err.println(message + "\n" + action);
            if (options != null && options.containsKey("out")) {
                try {
                    if (!Files.exists(Path.of(options.get("out")))) {
                        FollowupSupport.transaction(options, "gsa-mixer-" + op, (dir, manifest) -> {
                            manifest.put("analysis_status", state);
                            manifest.put("required_action", action);
                            status(dir, state, code);
                            Files.writeString(dir.resolve("WARNINGS.md"), "# " + message + "\n\n" + action + "\n");
                        });
                    }
                } catch (Exception diagnostic) { err.println("Could not write diagnostics: " + diagnostic.getMessage()); }
            }
            return code;
        }
    }

    static Path input(Map<String,String> opts, String key) {
        return Path.of(FollowupSupport.required(opts, key));
    }

    private static void status(Path dir, String state, int code) throws IOException {
        Files.writeString(dir.resolve("analysis-status.json"), JSON.toJson(Map.of("status",state,"exit_code",code)) + "\n");
    }
}
