/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Offline import of saved DAVID reports by the original Bioconductor client. */
final class DavidOriginal {
    static final String RESOURCE = "/org/jlinalg/david/read-export.R";
    static final String HELP = """
            david read-chart-original --input DAVID-chart.txt --out NEW [--rscript PATH] [--r-library DIR]
            david read-clusters-original --input DAVID-clusters.txt --out NEW [--rscript PATH] [--r-library DIR]
            Read an existing 13-column DAVID export locally using RDAVIDWebService 1.28.0.
            The term-cluster reader requires compatible R 4.0.x. No lists are submitted.
            --timeout-seconds N defaults to 600. See docs/literature/trait-models/DAVID.md for installation.
            """;

    private DavidOriginal() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        if (!Set.of("read-chart-original", "read-clusters-original").contains(args[0])) {
            err.println("FAIL2. Choose david read-chart-original or read-clusters-original.");
            return 2;
        }
        try {
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "out", "rscript", "r-library", "timeout-seconds"));
            return VariantScoreAnalysis.execute("DAVID", args[0], options, out, err,
                    (work, manifest, warnings) -> read(args[0], options, work, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See david " + args[0] + " --help.");
            return 2;
        }
    }

    private static void read(String operation, Map<String,String> options, Path work,
                             Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path input = Path.of(FollowupSupport.required(options, "input")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input) || !Files.isReadable(input))
            throw new VariantScoreAnalysis.Unavailable("Restore the saved DAVID text report at " + input);
        String library = "";
        if (options.containsKey("r-library")) {
            Path path = Path.of(options.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(path)) throw new VariantScoreAnalysis.Unavailable("Restore --r-library " + path);
            library = path.toString();
        }
        String rscript = FollowupSupport.executable(options.getOrDefault("rscript", "Rscript"));
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 600, 1, Integer.MAX_VALUE);
        Path worker = work.resolve("read-export.R");
        Path log = work.getParent().resolve("upstream.log");
        try (var source = DavidOriginal.class.getResourceAsStream(RESOURCE)) {
            if (source == null) throw new IOException("Rebuild the package with the DAVID report reader");
            Files.copy(source, worker);
        }
        boolean chart = operation.equals("read-chart-original");
        manifest.put("runtime_required", "RDAVIDWebService 1.28.0");
        manifest.put("provider_operation", chart ? "DAVIDFunctionalAnnotationChart" : "DAVIDTermCluster");
        manifest.put("input_sha256", FollowupSupport.hash(input));
        manifest.put("worker_sha256", FollowupSupport.hash(worker));
        manifest.put("rscript", rscript);
        var args = new ArrayList<>(List.of(rscript, "--vanilla", worker.toAbsolutePath().toString(),
                chart ? "chart" : "clusters", input.toString(), work.toAbsolutePath().toString(), library));
        try {
            Process process;
            try {
                process = new ProcessBuilder(args).directory(work.toFile()).redirectErrorStream(true)
                        .redirectOutput(log.toFile()).start();
            } catch (IOException e) {
                throw new VariantScoreAnalysis.Unavailable("Cannot run Rscript. Set --rscript to the offline reader environment");
            }
            try {
                if (!process.waitFor(timeout, TimeUnit.SECONDS))
                    throw new IOException("Reader timed out. Check the report or raise --timeout-seconds");
            } finally {
                if (process.isAlive()) {
                    process.destroyForcibly();
                    process.waitFor();
                }
            }
            String last = "";
            try (var reader = Files.newBufferedReader(log)) {
                for (String line; (line = reader.readLine()) != null;) {
                    if (!line.isBlank()) last = line.strip();
                    if (line.startsWith("WARNING. ")) warnings.add(line.substring("WARNING. ".length()));
                }
            }
            if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(last);
            if (process.exitValue() != 0) throw new IOException("DAVID import failed. " + last);
            var products = chart ? List.of("chart.tsv", "runtime.tsv") :
                    List.of("clusters.tsv", "clustermembers.tsv", "runtime.tsv");
            for (String name : products) {
                Path file = work.resolve(name);
                if (!Files.isRegularFile(file) || Files.size(file) == 0) throw new IOException("Missing " + name);
                manifest.put(name + "_sha256", FollowupSupport.hash(file));
            }
        } finally {
            Files.deleteIfExists(worker);
        }
    }
}
