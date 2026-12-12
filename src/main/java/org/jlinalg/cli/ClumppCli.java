/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.ClumppAlignment;

final class ClumppCli {
    private ClumppCli() {}

    private static final String HELP = """
            clumpp align --runs MANIFEST.tsv --out NEW_DIR
              [--method full-search|greedy|large-k-greedy] [--metric g|g-prime] [--orders N|all] [--seed INTEGER] [--weights FILE]
            Align ancestry component labels across replicate runs at one K. The manifest header is run and q
            separated by a tab, with an optional third column samples. Paths are relative to the manifest.
            Each Q file contains one person per row and one whitespace-separated coefficient per cluster.
            If samples is present, give one path per run with one unique ID per row; rows are matched to run 1.
            Without IDs each run must have exactly the same individuals in the same order.
            For population-average Q files provide --weights with one population size per row in run 1 order.
            Defaults: large-k-greedy, g-prime, 100 orders, seed 1. One order uses manifest order.
            Full search fixes the first run and enumerates label permutations. Greedy methods search run orders.
            Read consensus.Q and aligned/run-N.Q in first-run sample order. permutations.tsv gives original
            cluster indices for each aligned column (one-based). pairwise.tsv contains aligned similarities.
            Use clumpp run-original --help to compare against an installed original executable.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("run-original")) return ClumppOriginal.run(args, out, err);
        if (args.length == 0 || Arrays.stream(args).anyMatch(arg -> arg.equals("--help") || arg.equals("-h"))) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("align")) throw new IllegalArgumentException("Choose align or run-original");
            Map<String,String> opt = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("runs", "out", "method", "metric", "orders", "seed", "weights"));
            return VariantScoreAnalysis.execute("clumpp", "align", opt, out, err,
                    (dir, manifest, warnings) -> align(opt, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See clumpp --help.");
            return 2;
        }
    }

    private static void align(Map<String,String> options, Path dir, Map<String,Object> manifest,
                              List<String> warnings) throws IOException {
        var method = switch (options.getOrDefault("method", "large-k-greedy")) {
            case "full-search" -> ClumppAlignment.Method.FULL_SEARCH;
            case "greedy" -> ClumppAlignment.Method.GREEDY;
            case "large-k-greedy" -> ClumppAlignment.Method.LARGE_K_GREEDY;
            default -> throw new IllegalArgumentException("Choose --method full-search, greedy or large-k-greedy");
        };
        var metric = switch (options.getOrDefault("metric", "g-prime")) {
            case "g" -> ClumppAlignment.Metric.G;
            case "g-prime" -> ClumppAlignment.Metric.G_PRIME;
            default -> throw new IllegalArgumentException("Choose --metric g or g-prime");
        };
        boolean exhaust = method == ClumppAlignment.Method.FULL_SEARCH;
        if (exhaust && (options.containsKey("orders") || options.containsKey("seed"))) {
            throw new IllegalArgumentException("Full search enumerates all labelings. Omit --orders and --seed");
        }
        int orders = "all".equals(options.get("orders")) ? 0 : FollowupSupport.integer(options, "orders", exhaust ? 1 : 100, 1, Integer.MAX_VALUE);
        long seed = Long.parseLong(options.getOrDefault("seed", "1"));
        var input = ClumppInputs.read(Path.of(FollowupSupport.required(options, "runs")));
        manifest.put("input_sha256", input.inputHashes());
        manifest.put("method", method.name());
        manifest.put("metric", metric.name());
        manifest.put("engine", "native-java");
        if (!exhaust) {
            manifest.put("requested_orders", orders == 0 ? "all" : Integer.toString(orders));
            manifest.put("seed", seed);
        }
        int[] weights = null;
        if (options.containsKey("weights")) {
            Path file = Path.of(FollowupSupport.required(options, "weights")).toAbsolutePath().normalize();
            if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Supply the population weights at " + file);
            weights = new int[input.matrices()[0].length];
            try (var reader = FollowupSupport.textReader(file)) {
                for (int i = 0; i < weights.length; i++) {
                    String value = reader.readLine();
                    if (value == null) throw new IOException("Supply one population size per Q row");
                    try {
                        weights[i] = Integer.parseInt(value.strip());
                    } catch (NumberFormatException ex) {
                        throw new IOException("Invalid integer population size at row " + (i + 1), ex);
                    }
                }
                if (reader.readLine() != null) throw new IOException("Weights file contains more rows than the Q matrices");
            }
            manifest.put("weights_sha256", FollowupSupport.hash(file));
        }
        var fit = ClumppAlignment.align(input.matrices(), method, metric, orders, seed, weights);
        writeMatrix(dir.resolve("consensus.Q"), fit.consensus());
        Path aligned = Files.createDirectory(dir.resolve("aligned"));
        for (int r = 0; r < input.runs().size(); r++) {
            writeMatrix(aligned.resolve("run-" + (r + 1) + ".Q"), fit.aligned()[r]);
        }
        if (!input.samples().isEmpty()) Files.write(dir.resolve("samples.tsv"), input.samples());
        try (var writer = VariantScoreAnalysis.output(dir, "permutations.tsv", "run_number", "run", "aligned_column", "original_column")) {
            for (int r = 0; r < input.runs().size(); r++) {
                for (int k = 0; k < fit.permutations()[r].length; k++) {
                    writer.printRecord(r + 1, input.runs().get(r), k + 1, fit.permutations()[r][k] + 1);
                }
            }
        }
        try (var writer = VariantScoreAnalysis.output(dir, "pairwise.tsv", "first_run", "second_run", "similarity")) {
            for (int r = 0; r < input.runs().size(); r++) {
                for (int s = r + 1; s < input.runs().size(); s++) {
                    writer.printRecord(input.runs().get(r), input.runs().get(s), fit.pairwise()[r][s]);
                }
            }
        }
        manifest.put("q_rows", fit.consensus().length);
        manifest.put("weighting", weights == null ? "equal" : "population-size");
        manifest.put("clusters", fit.consensus()[0].length);
        manifest.put("replicates", input.runs().size());
        manifest.put("run_order", Arrays.stream(fit.runOrder()).mapToObj(input.runs()::get).toList());
        manifest.put("input_orders_tested", fit.ordersTested());
        manifest.put("complete_alignments_tested", fit.alignmentsTested());
        manifest.put("mean_pairwise_similarity", fit.score());
        manifest.put("rows_outside_normalization_tolerance", fit.rowsOutsideTolerance());
        if (input.samples().isEmpty()) {
            warnings.add("Sample IDs were unavailable. Verify that all Q files use the same individual order, or supply the samples column in the manifest.");
        }
        if (fit.rowsOutsideTolerance() != 0) {
            warnings.add(fit.rowsOutsideTolerance() + " coefficient rows summed more than 0.02 away from one before normalization. Check the source Q files.");
        }
    }

    private static void writeMatrix(Path file, double[][] values) throws IOException {
        try (var writer = Files.newBufferedWriter(file)) {
            for (double[] row : values) {
                for (int k = 0; k < row.length; k++) {
                    if (k > 0) writer.write('\t');
                    writer.write(Double.toString(row[k]));
                }
                writer.write('\n');
            }
        }
    }
}
