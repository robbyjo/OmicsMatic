/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.AccessDeniedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class IgraphLouvainCli {
    private IgraphLouvainCli() {}

    private static final String SETUP = "Install R igraph 2.1.1 and pass --rscript and --library for that installation.";
    private static final String HELP = """
            igraph louvain --edges E.tsv [--vertices V.tsv] --seed INTEGER --out NEW_DIRECTORY
                [--resolutions 0.5,1,2] [--weights auto|none|COLUMN] [--rscript Rscript]
                [--library R_LIBRARY] [--timeout-seconds 3600]
            Run original igraph 2.1.1 cluster_louvain on an undirected, precomputed graph.
            Supply from/to columns in edge order and an optional name column in original vertex order.
            Auto uses weight when present. None uses unit weights. Set the seed once before all resolutions.
            Output contains ordered memberships and upstream modularity for each requested resolution.
            An unavailable original runtime skips the analysis with exit 3. See docs/literature/igraph/LOUVAIN.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = FollowupSupport.options(args, Set.of("edges", "vertices", "seed", "resolutions", "weights",
                    "rscript", "library", "timeout-seconds", "out"));
            Path edges = Path.of(FollowupSupport.required(opts, "edges")).toAbsolutePath();
            String vertices = opts.containsKey("vertices") ? Path.of(FollowupSupport.required(opts, "vertices")).toAbsolutePath().toString() : "";
            String seed = FollowupSupport.required(opts, "seed");
            Integer.parseInt(seed);
            String resolutions = opts.getOrDefault("resolutions", "1");
            for (String token : resolutions.split(",", -1)) {
                double value = Double.parseDouble(token);
                if (!Double.isFinite(value) || value < 0) throw new IllegalArgumentException("Resolutions must be finite and nonnegative");
            }
            String weights = opts.containsKey("weights") ? FollowupSupport.required(opts, "weights") : "auto";
            int timeout = FollowupSupport.integer(opts, "timeout-seconds", 3600, 1, 86400);
            String runtime = opts.getOrDefault("rscript", "Rscript");
            if (Path.of(runtime).getParent() != null) runtime = Path.of(runtime).toAbsolutePath().toString();
            String library = opts.getOrDefault("library", System.getenv().getOrDefault("OMICSMATIC_IGRAPH_R_LIBRARY", ""));
            if (!library.isEmpty()) library = Path.of(library).toAbsolutePath().toString();
            var settings = List.of(runtime, edges.toString(), vertices, seed, resolutions, weights, library);
            int[] code = {2};
            FollowupSupport.externalTransaction(opts, "igraph-louvain", (dest, manifest) -> {
                if (!vertices.isEmpty() && Files.isRegularFile(Path.of(vertices))) {
                    manifest.put("vertices_sha256", FollowupSupport.hash(Path.of(vertices)));
                }
                code[0] = execute(dest, settings, timeout, err);
                manifest.put("upstream_edition", "2.1.1");
                manifest.put("analysis_status", code[0] == 0 ? "completed" : code[0] == 3 ? "skipped" : "failed");
            });
            if (code[0] == 0) out.println("Wrote original igraph memberships and modularity to " + Path.of(opts.get("out"), "results"));
            return code[0];
        } catch (InterruptedException interrupted) {
            Thread.currentThread().interrupt();
            err.println("FAIL2 Louvain analysis interrupted. Rerun in a new output directory.");
        } catch (Exception failure) {
            err.println("FAIL2 Louvain analysis failed. Check the input, seed, resolutions and new output path. " + failure.getMessage());
        }
        return 2;
    }

    private static int execute(Path dest, List<String> settings, int timeout, PrintStream err) throws Exception {
        Path work = Files.createTempDirectory(dest, ".igraph-");
        Path log = dest.resolve("igraph.log");
        try {
            Path script = work.resolve("igraph_louvain.R");
            try (var in = IgraphLouvainCli.class.getResourceAsStream("igraph_louvain.R")) {
                if (in == null) throw new IOException("The JAR lacks the R bridge. Rebuild the executable JAR.");
                Files.copy(in, script);
            }
            var argv = new java.util.ArrayList<>(List.of(settings.get(0), "--vanilla", script.toString()));
            argv.addAll(settings.subList(1, settings.size()));
            var builder = new ProcessBuilder(argv).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            Process original;
            try { original = builder.start(); }
            catch (IOException unavailable) { return warning(dest, err, 3, SETUP + " " + unavailable.getMessage()); }
            try {
                if (!original.waitFor(timeout, TimeUnit.SECONDS)) {
                    return warning(dest, err, 2, "R exceeded the timeout. Inspect igraph.log and increase --timeout-seconds if appropriate.");
                }
                int status = original.exitValue();
                if (status != 0) {
                    String detail;
                    try (var stream = Files.newInputStream(log)) {
                        detail = new String(stream.readNBytes(4096), StandardCharsets.UTF_8).strip();
                    }
                    return warning(dest, err, status == 3 ? 3 : 2, (status == 3 ? SETUP : "Check edge weights, vertex IDs and resolutions.") + " " + detail);
                }
            } finally {
                if (original.isAlive()) {
                    OwnedProcesses.descendants(original).forEach(ProcessHandle::destroyForcibly);
                    original.destroyForcibly();
                    original.waitFor();
                }
            }
            Path results = work.resolve("results");
            for (String name : List.of("membership.tsv", "summary.tsv")) {
                if (!Files.isRegularFile(results.resolve(name))) return warning(dest, err, 2, "The original R command produced incomplete output. Inspect igraph.log.");
            }
            Files.move(results, dest.resolve("results"));
            if (Files.size(log) != 0L) {
                String note = "Original igraph emitted a diagnostic. Inspect igraph.log and check input identifiers and weights before using the result.";
                Files.writeString(dest.resolve("WARNINGS.md"), note + "\n");
                err.println(note);
            }
            return 0;
        } catch (AccessDeniedException denied) {
            return warning(dest, err, 3, "Select readable inputs and a writable output directory. " + denied.getMessage());
        } finally { PredictDbTraining.remove(work); }
    }

    private static int warning(Path dest, PrintStream err, int code, String action) throws IOException {
        String message = (code == 3 ? "SKIP3 " : "FAIL2 ") + action;
        Files.writeString(dest.resolve("WARNINGS.md"), message + "\n");
        err.println(message);
        return code;
    }
}
