/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** Historical filtered GSEA. Preserve both the unmodified R objects and a checked exchange table. */
final class ClusterProfiler410Cli {
    private ClusterProfiler410Cli() {}

    static final String SETUP = "Use Windows x64 R 4.3.3. If installation is permitted, run python "
            + "tools/literature/clusterprofiler410/setup.py --rscript EXE --library NEW --allow-install. "
            + "Otherwise skip this analysis until a verified profile is available. "
            + "Pass --rscript EXE and --r-library LIB. See docs/literature/clusterprofiler410.md.";
    static final String HELP = """
            enrichment-tools gsea-410 (--ranking TSV | --p032 CSV) --memberships TSV --seed INT
              --rscript EXE --r-library LIB [--timeout SECONDS] --out NEW
              clusterProfiler 4.10.1 GSEA defaults. Use descending gene/statistic or unfiltered
              MED12 Teff DESeq2 output and term/gene or gs_name/gene_symbol memberships.
              Reports filtered rows only (raw and BH P <= 0.05). Earlier seeds are unknown for P032.
            """ + SETUP + "\n";

    static int run(String[] arguments, PrintStream out, PrintStream err) {
        if (Arrays.asList(arguments).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = options(arguments, Set.of("ranking", "p032", "memberships", "seed",
                    "rscript", "r-library", "timeout", "out"));
            required(opts, "seed");
            int seed = integer(opts, "seed", 0, 0, Integer.MAX_VALUE);
            int timeout = integer(opts, "timeout", 3600, 1, 86400);
            var warnings = new ArrayList<String>();
            int[] code = {0};
            externalTransaction(opts, "enrichment-tools gsea-410", (dir, manifest) -> {
                Path stage = Files.createDirectory(dir.resolve("engine"));
                try {
                    runChecked(opts, dir, stage, manifest, warnings, seed, timeout);
                } catch (EnrichmentRuntime.Unavailable e) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + e.getMessage());
                } catch (InterruptedException e) {
                    Thread.currentThread().interrupt();
                    throw e;
                } catch (Exception e) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + e.getMessage()
                            + ". Check inputs and engine diagnostics, then retry with a new --out.");
                }
                String status = switch (code[0]) {
                    case 3 -> "skipped";
                    case 2 -> "failed";
                    default -> warnings.isEmpty() ? "completed" : "completed-with-warnings";
                };
                if (code[0] != 0)
                    warnings.add("No results admitted. Files in engine are diagnostics only.");
                manifest.put("analysis_status", status);
                manifest.put("warnings", warnings);
                Files.writeString(dir.resolve("analysis-status.json"), RegenieRuntime.json(
                        Map.of("status", status, "exit_code", code[0])) + "\n");
                if (!warnings.isEmpty())
                    Files.writeString(dir.resolve("WARNINGS.md"), "# GSEA 4.10.1 " + status
                            + "\n\n" + String.join("\n\n", warnings) + "\n");
            });
            warnings.forEach(w -> err.println("WARNING. " + w));
            if (code[0] == 0) out.println("Wrote filtered GSEA results to " + opts.get("out"));
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See enrichment-tools gsea-410 --help.");
            return 2;
        }
    }

    private static void runChecked(Map<String,String> opts, Path dir, Path stage,
            Map<String,Object> manifest, List<String> warnings, int seed, int timeout) throws Exception {
        boolean paired = opts.containsKey("p032");
        if (paired == opts.containsKey("ranking")) throw new IOException("Supply exactly one of --ranking or --p032");
        var sources = new LinkedHashMap<Path,String>();
        for (String key : List.of(paired ? "p032" : "ranking", "memberships")) {
            Path file = Path.of(required(opts, key)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(file)) throw new EnrichmentRuntime.Unavailable("Restore --" + key + " " + file, null);
            sources.put(file, hash(file));
        }
        var inputs = ClusterProfiler410Input.prepare(opts, stage, warnings);
        Files.copy(stage.resolve("inputs.tsv"), dir.resolve("inputs.tsv"));
        if (paired) warnings.add("P032 uses your supplied ranking source, memberships and seed. "
                + "Verify unfiltered inputs and all human msigdbr 7.5.1 sets. The study seed is unknown.");
        for (String name : inputs.rankings().keySet()) {
            Path file = stage.resolve(name + ".tsv");
            sources.put(file, hash(file));
        }
        Path mapping = stage.resolve("memberships.tsv");
        sources.put(mapping, hash(mapping));
        var identities = new LinkedHashMap<String,String>();
        sources.forEach((p, h) -> identities.put(p.startsWith(stage) ? "engine/" + p.getFileName() : p.toString(), h));
        manifest.put("ranking_and_annotation_sha256", identities);

        var runtime = new EnrichmentRuntime(opts, stage, manifest, true);
        Path script = stage.resolve("clusterprofiler410.R");
        try (var in = ClusterProfiler410Cli.class.getResourceAsStream("/org/jlinalg/omics/clusterprofiler410.R")) {
            if (in == null) throw new IOException("Missing packaged clusterProfiler 4.10.1 bridge");
            Files.copy(in, script);
        }
        Path request = stage.resolve("request.json");
        Files.writeString(request, RegenieRuntime.json(Map.of("schema", "cp410-gsea-v1",
                "paired", paired, "seed", seed)) + "\n");
        try {
            runtime.run(script, request, stage, timeout);
        } finally {
            Path notes = stage.resolve("upstream-warnings.txt");
            if (Files.isRegularFile(notes)) warnings.addAll(Files.readAllLines(notes));
        }
        runtime.verify();
        RegenieRuntime.verify(sources);
        for (String label : inputs.rankings().keySet())
            if (Files.size(stage.resolve(label + ".rds")) == 0) throw new IOException("Missing fit for " + label);
        Path table = stage.resolve("combined.tsv");
        int rows = ClusterProfiler410Audit.check(inputs, table);
        manifest.put("filtered_rows", rows);
        manifest.put("scope", "Original GSEA defaults. Rows absent after filtering have no assigned values.");
        Files.move(table, dir.resolve("results.tsv"));
    }
}
