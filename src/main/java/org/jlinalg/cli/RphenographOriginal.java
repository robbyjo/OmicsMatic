/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class RphenographOriginal {
    private RphenographOriginal() {}

    static final String HELP = """
            rphenograph cluster-original --input CELLS.tsv --out NEW_DIR [--k 30] [--seed 1]
              [--rscript Rscript] [--r-library DIR] [--tables full|membership] [--timeout-seconds 86400]
            The first column identifies cells; remaining columns contain finite numeric features.
            Supply corrected or transformed features in their original order. The installed Rphenograph
            0.99.1 package returns the weighted multigraph and Louvain communities. Results include
            neighbors.tsv, edges.tsv, membership.tsv, summary.tsv and the original result in model.rds.
            For large cohorts, --tables membership retains model.rds, membership.tsv and summary.tsv.
            See WARNINGS.md for missing dependencies (exit 3) or invalid inputs and runtime errors (exit 2).
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.stream(args).anyMatch(a -> a.equals("--help") || a.equals("-h"))) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("cluster-original")) throw new IllegalArgumentException("Choose cluster-original");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "k", "seed", "out", "rscript", "r-library", "tables", "timeout-seconds"));
            return VariantScoreAnalysis.execute("Rphenograph", "cluster-original", opts, out, err,
                    (stage, manifest, warnings) -> execute(opts, stage, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See rphenograph cluster-original --help.");
            return 2;
        }
    }

    private static void execute(Map<String,String> opts, Path stage, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        Path input = Path.of(FollowupSupport.required(opts, "input")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Supply a readable cell matrix with --input");
        int k = FollowupSupport.integer(opts, "k", 30, 1, Integer.MAX_VALUE - 1);
        int seed = FollowupSupport.integer(opts, "seed", 1, 0, Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(opts, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        String tables = opts.getOrDefault("tables", "full");
        if (!Set.of("full", "membership").contains(tables)) throw new IOException("Choose --tables full or membership");
        String rscript = FollowupSupport.executable(opts.getOrDefault("rscript", "Rscript"));
        Path script = stage.resolve("run.R");
        try (var embedded = RphenographOriginal.class.getResourceAsStream("/org/jlinalg/rphenograph/run.R")) {
            if (embedded == null) throw new IOException("Missing Rphenograph driver. Rebuild the executable JAR");
            Files.copy(embedded, script);
        }
        try {
            manifest.put("input_sha256", FollowupSupport.hash(input));
            manifest.put("entrypoint_sha256", FollowupSupport.hash(script));
            manifest.put("k", k);
            manifest.put("seed", seed);
            manifest.put("tables", tables);
            var command = List.of(rscript, "--vanilla", "run.R", input.toString(), Integer.toString(k), Integer.toString(seed), tables);
            var runner = new ProcessBuilder(command).directory(stage.toFile()).redirectErrorStream(true)
                    .redirectOutput(stage.resolve("upstream.log").toFile());
            if (opts.containsKey("r-library")) {
                Path library = Path.of(opts.get("r-library")).toAbsolutePath().normalize();
                if (!Files.isDirectory(library)) throw new VariantScoreAnalysis.Unavailable("Restore the R library supplied to --r-library");
                runner.environment().put("R_LIBS_USER", library.toString());
            }
            Process child;
            try {
                child = runner.start();
            } catch (IOException ex) {
                throw new VariantScoreAnalysis.Unavailable("Install R or use --rscript to select an available Rscript interpreter");
            }
            try {
                if (!child.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("Rphenograph timed out. Increase --timeout-seconds or supply more compute resources");
            } finally {
                if (child.isAlive()) {
                    child.descendants().forEach(ProcessHandle::destroyForcibly);
                    child.destroyForcibly().waitFor();
                }
            }
            int code = child.exitValue();
            manifest.put("upstream_exit", code);
            if (code != 0) {
                Path diag = stage.resolve("source-error.txt");
                String message = Files.isRegularFile(diag) ? Files.readString(diag).strip() :
                        "Rscript exited " + code + ". Check the interpreter and the available memory";
                if (code == 3) throw new VariantScoreAnalysis.Unavailable(message);
                throw new IOException(message);
            }
            List<String> products = tables.equals("full")
                    ? List.of("summary.tsv", "edges.tsv", "neighbors.tsv", "membership.tsv", "model.rds")
                    : List.of("summary.tsv", "membership.tsv", "model.rds");
            for (String product : products) {
                Path path = stage.resolve(product);
                if (!Files.isRegularFile(path) || Files.size(path) == 0) throw new IOException("Original Rphenograph did not write " + product);
            }
            Path notes = stage.resolve("source-warnings.txt");
            if (Files.isRegularFile(notes)) warnings.addAll(Files.readAllLines(notes));
        } finally {
            Files.deleteIfExists(script);
        }
    }
}
