/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

final class ParallelDistCli {
    private ParallelDistCli() {}

    private static final String HELP = """
            parallel-dist --input table.tsv --method euclidean --out NEW
              Supply one sample per row. The first column holds unique row labels.
              Use --id NAME and --columns x,y,z to select columns. Default uses all other columns.
              Choose --threads N and --format pairs (default), matrix or both.
              Use --method bray --transform hellinger for P054 nonnegative abundances.
              Use --method binary (Jaccard) for presence by nonzero value. Optional --transform presence.
              Use --method euclidean --window-size 40 for P156 averages on ordered measurements.
              Options by method include --p NUMBER for minkowski, --cov TSV [--inverted true]
              for mahalanobis, and --step-pattern NAME --normalize none|n|n+m|path.length
              --band INTEGER for dtw. See docs/literature/parallel-dist.md for all methods.
              Read WARNINGS.md before using undefined distances. SKIP3 restore data or add rows.
              FAIL2 check labels, finite values, method and parameters. Retry in a new directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            var methods = new TreeSet<>(ParallelDistMetrics.OTHER);
            methods.addAll(ParallelDistMetrics.BINARY);
            out.println("Methods include " + String.join(", ", methods) + ".");
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input", "id", "columns", "method", "out", "threads",
                    "format", "transform", "window-size", "p", "cov", "inverted", "step-pattern", "normalize", "band"));
            String method = switch (opts.getOrDefault("method", "euclidean")) {
                case "jaccard" -> "binary";
                case "bray-curtis" -> "bray";
                default -> opts.getOrDefault("method", "euclidean");
            };
            return execute("parallel-dist", method, opts, out, err, (path, meta, warnings) -> {
                if (!opts.containsKey("input")) throw new Unavailable("Supply --input");
                for (var entry : Map.of("cov", "mahalanobis", "inverted", "mahalanobis", "p", "minkowski",
                        "step-pattern", "dtw", "normalize", "dtw", "band", "dtw").entrySet()) {
                    if (opts.containsKey(entry.getKey()) && !method.equals(entry.getValue()))
                        throw new IOException("--" + entry.getKey() + " applies only to " + entry.getValue());
                }
                if (opts.containsKey("inverted") && !opts.containsKey("cov"))
                    throw new IOException("Supply --cov with --inverted");
                boolean inverted = switch (opts.getOrDefault("inverted", "false")) {
                    case "true" -> true;
                    case "false" -> false;
                    default -> throw new IOException("Set --inverted to true or false");
                };
                String format = opts.getOrDefault("format", "pairs");
                if (!Set.of("pairs", "matrix", "both").contains(format))
                    throw new IOException("Choose pairs, matrix or both for --format");
                var pin = input(opts, "input");
                var data = ParallelDistData.read(pin.path(), opts, warnings);
                var cov = opts.containsKey("cov") ? input(opts, "cov") : null;
                var distance = ParallelDistMetrics.metric(method, data.values(), opts,
                        cov == null ? null : data.covariance(cov.path()), inverted);
                int cores = Runtime.getRuntime().availableProcessors();
                int requested = opts.containsKey("threads") ? positive(opts.get("threads"), "threads") : Math.min(cores, 4);
                int n = data.labels().length;
                int threads = Math.min(n - 1, Math.min(cores, requested));
                meta.put("input_sha256", pin.sha256());
                if (cov != null) meta.put("covariance_sha256", cov.sha256());
                meta.put("method", method);
                meta.put("threads_used", threads);
                meta.put("rows", n);
                meta.put("features", data.names().size());
                meta.put("pairs", (long)n*(n-1)/2);
                if (Set.of("kullback","fager").contains(method) || (method.equals("dtw") &&
                        (opts.getOrDefault("step-pattern", "").startsWith("asymmetric")
                        || opts.getOrDefault("normalize", "").equals("path.length"))))
                    warnings.add("WARNING. Distances can depend on input order. Each pair uses the later"
                            + " row first. Square output mirrors the lower triangle like R as.matrix.dist.");
                write(path, data.labels(), threads, format, distance, warnings, meta);
                pin.check();
                if (cov != null) cov.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See parallel-dist --help.");
            return 2;
        }
    }

    private static String render(double value) {
        return Double.isInfinite(value) ? (value > 0 ? "Inf" : "-Inf") : Double.toString(value);
    }

    // Compute columns concurrently. Keep only a bounded queue and write in exact dist order.
    private static void write(Path path, String[] labels, int threads, String format,
                              ParallelDistMetrics.Distance distance, List<String> warnings,
                              Map<String,Object> meta) throws Exception {
        int n = labels.length;
        double[][] triangle = format.equals("pairs") ? null : new double[n-1][];
        if (triangle != null && (long)n*(n-1)*4 > Runtime.getRuntime().maxMemory()/2)
            throw new IOException("Matrix storage exceeds half of the Java heap. Choose --format pairs");
        long undefined = 0, negative = 0;
        var executor = Executors.newFixedThreadPool(threads);
        var queue = new ArrayDeque<Future<double[]>>();
        try (var pairs = format.equals("matrix") ? null : output(path, "pairs.tsv", "row", "column", "distance")) {
            int next = 0;
            for (int j = 0; j < n-1; j++) {
                while (next < n-1 && queue.size() < 2*threads) {
                    int col = next++;
                    queue.add(executor.submit(() -> {
                        double[] values = new double[n-col-1];
                        for (int i = col+1; i < n; i++) {
                            if (Thread.interrupted()) throw new InterruptedException();
                            values[i-col-1] = distance.between(col, i);
                        }
                        return values;
                    }));
                }
                double[] values = queue.remove().get();
                if (triangle != null) triangle[j] = values;
                for (int i = j+1; i < n; i++) {
                    double value = values[i-j-1];
                    if (!Double.isFinite(value)) undefined++;
                    else if (value < 0) negative++;
                    if (pairs != null) pairs.printRecord(labels[i], labels[j], render(value));
                }
            }
        } finally {
            executor.shutdownNow();
        }
        meta.put("nonfinite_pairs", undefined);
        meta.put("negative_pairs", negative);
        if (undefined != 0 || negative != 0)
            warnings.add("WARNING. " + undefined + " nonfinite and " + negative + " negative distances retained."
                    + " Inspect empty rows, zero denominators, scales and method assumptions before clustering.");
        if (triangle == null) return;
        var fields = new String[n+1];
        fields[0] = "id";
        System.arraycopy(labels, 0, fields, 1, n);
        try (var matrix = output(path, "matrix.tsv", fields)) {
            for (int i = 0; i < n; i++) {
                fields[0] = labels[i];
                for (int j = 0; j < n; j++)
                    fields[j+1] = i == j ? "0" : render(triangle[Math.min(i,j)][Math.abs(i-j)-1]);
                matrix.printRecord((Object[])fields);
            }
        }
    }
}
