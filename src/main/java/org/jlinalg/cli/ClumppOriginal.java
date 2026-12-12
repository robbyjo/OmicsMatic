/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

final class ClumppOriginal {
    private ClumppOriginal() {}

    private static final String HELP = """
            clumpp run-original --runs MANIFEST.tsv --out NEW_DIR [--executable PATH]
              [--method full-search|greedy|large-k-greedy] [--metric g|g-prime]
              [--orders 1|N|all | --order-file ONE_BASED_ORDERS] [--seed N]
              [--weights POSITIVE_POPULATION_COUNTS] [--timeout-seconds N]
            Supply the original CLUMPP executable with --executable, CLUMPP_EXECUTABLE, or PATH.
            The tab-separated manifest has columns run and q, optionally samples, with paths relative
            to the manifest. Each Q file contains one whitespace-delimited row per sample.
            Positive membership rows are normalized by their sum. One fixed input order is the default. For N > 1, the first order is the input order and
            the remaining orders are seeded permutations; repeated orders are possible. All explores
            every order. An order file provides one complete permutation of the run indices per line.
            To weight population-level Q rows, supply one positive integer per row in the first run's order.
            See original.misc for the source objective, permutations and pairwise similarities and
            original.mean for the source's rounded mean. consensus.Q uses the full input precision.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        String[] options = Arrays.copyOfRange(args, 1, args.length);
        if (options.length == 0 || Arrays.stream(options).anyMatch(a -> a.equals("--help") || a.equals("-h"))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opt = FollowupSupport.options(options, Set.of("runs", "out", "executable", "method", "metric",
                    "orders", "seed", "order-file", "weights", "timeout-seconds"));
            return VariantScoreAnalysis.execute("CLUMPP", "run-original", opt, out, err,
                    (work, record, warnings) -> execute(opt, work, record, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See clumpp run-original --help.");
            return 2;
        }
    }

    private static void execute(Map<String,String> opt, Path work, Map<String,Object> record, List<String> warnings)
            throws Exception {
        var data = ClumppInputs.read(Path.of(FollowupSupport.required(opt, "runs")));
        double[][][] q = data.matrices();
        int runs = q.length, rows = q[0].length, k = q[0][0].length;
        int method = switch (opt.getOrDefault("method", "greedy")) {
            case "full-search" -> 1;
            case "greedy" -> 2;
            case "large-k-greedy" -> 3;
            default -> throw new IOException("Choose full-search, greedy or large-k-greedy for --method");
        };
        int metric = switch (opt.getOrDefault("metric", "g-prime")) {
            case "g" -> 1;
            case "g-prime" -> 2;
            default -> throw new IOException("Choose g or g-prime for --metric");
        };
        int timeout = FollowupSupport.integer(opt, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        long outOfTolerance = 0;
        for (var matrix : q) {
            boolean[] varyingColumn = new boolean[k];
            for (var row : matrix) {
                double sum = Arrays.stream(row).sum();
                if (sum <= 0) throw new IOException("A Q row has no membership mass. Supply a positive row sum");
                if (sum < 0.98 || sum > 1.02) outOfTolerance++;
                for (int j = 0; j < k; j++) varyingColumn[j] |= row[j] / sum != 1.0 / k;
            }
            if (method == 3) {
                for (boolean defined : varyingColumn) {
                    if (!defined) throw new IOException("LargeKGreedy column similarity is undefined for a column uniformly equal to 1/K. Use greedy or full-search with g-prime");
                }
            }
        }
        record.put("rows_outside_original_sum_tolerance", outOfTolerance);
        if (outOfTolerance > 0) warnings.add(outOfTolerance + " input rows differ from one by more than 0.02. Original CLUMPP normalizes positive rows. Review the Q matrices before interpreting the result.");
        record.put("input_sha256", data.inputHashes());
        record.put("method", List.of("full-search", "greedy", "large-k-greedy").get(method - 1));
        record.put("metric", metric == 1 ? "g" : "g-prime");
        record.put("runs", runs);
        record.put("rows", rows);
        record.put("clusters", k);
        Path scratch = Files.createTempDirectory(work.getParent(), ".clumpp-input-");
        try {
            var weights = weights(opt.get("weights"), rows, record);
            if (metric == 2 && weights != null && Arrays.stream(weights).anyMatch(w -> w != 1)) {
                warnings.add("The original weighted G-prime pairwise table uses the count of Q rows in its normalization. Its H-prime objective uses total population size. Use the manifest objective when comparing overall agreement.");
            }
            int repeats = writeOrders(opt, method, runs, scratch.resolve("orders.txt"), record);
            writeData(scratch.resolve("input.txt"), q, weights);
            String params = """
                    DATATYPE %d
                    INDFILE input.txt
                    POPFILE input.txt
                    OUTFILE original.mean
                    MISCFILE original.misc
                    K %d
                    C %d
                    R %d
                    M %d
                    W %d
                    S %d
                    GREEDY_OPTION %d
                    REPEATS %d
                    PERMUTATIONFILE orders.txt
                    PRINT_PERMUTED_DATA 0
                    PRINT_EVERY_PERM 0
                    PRINT_RANDOM_INPUTORDER 0
                    OVERRIDE_WARNINGS 1
                    ORDER_BY_RUN 1
                    """.formatted(weights == null ? 0 : 1, k, rows, runs, method, weights == null ? 0 : 1, metric,
                    repeats == 0 ? 1 : 3, repeats == 0 ? 1 : repeats);
            Files.writeString(scratch.resolve("paramfile"), params);
            Path executable = executable(opt);
            record.put("executable_sha256", FollowupSupport.hash(executable));
            Path log = work.getParent().resolve("original.log");
            Path stdin = scratch.resolve("return.txt");
            Files.writeString(stdin, "\n");
            Process child;
            try {
                child = new ProcessBuilder(executable.toString(), "paramfile").directory(scratch.toFile())
                        .redirectInput(stdin.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
            } catch (IOException ex) {
                throw new VariantScoreAnalysis.Unavailable("Cannot launch " + executable + ". Install CLUMPP for this platform and check --executable");
            }
            try {
                if (!child.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("CLUMPP exceeded --timeout-seconds. Inspect original.log and adjust the method, orders or timeout");
                if (child.exitValue() != 0) throw new IOException("Original CLUMPP exited " + child.exitValue() + ". Inspect original.log for the parameter or input error");
            } finally {
                if (child.isAlive()) { child.destroyForcibly(); child.waitFor(); }
            }
            var misc = Files.readAllLines(scratch.resolve("original.misc"));
            String objective = metric == 1 ? "H" : "H'";
            var match = Pattern.compile("The highest value of " + objective + " is:\\s*(\\S+)").matcher(String.join("\n", misc));
            if (!match.find()) throw new IOException("No final " + objective + " in original.misc. Check original.log");
            double value = Double.parseDouble(match.group(1));
            if (!Double.isFinite(value)) throw new IOException("CLUMPP returned undefined " + objective + ". Check uniform or degenerate runs and the requested similarity measure");
            record.put("mean_pairwise_similarity", value);
            record.put("pairwise_decimal_places", 4);
            int start = 0;
            while (start < misc.size() && !misc.get(start).contains("runs are listed sequentially on separate rows")) start++;
            if (start == misc.size()) throw new IOException("CLUMPP did not report its run permutations");
            int[][] permutation = new int[runs][];
            for (int i = 0; i < runs; i++) {
                do { start++; } while (start < misc.size() && misc.get(start).isBlank());
                if (start == misc.size()) throw new IOException("Incomplete run permutations in original.misc");
                permutation[i] = permutation(misc.get(start), k);
            }
            normalized(data, permutation, work);
            pairwise(misc, data.runs(), work);
            for (String f : List.of("original.misc", "original.mean", "paramfile")) Files.copy(scratch.resolve(f), work.resolve(f));
            if (Files.exists(scratch.resolve("orders.txt"))) Files.copy(scratch.resolve("orders.txt"), work.resolve("orders.txt"));
            if (data.samples().isEmpty()) warnings.add("The manifest has no sample IDs. Verify that every run used identical row order before interpreting consensus.Q.");
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }

    private static Path executable(Map<String,String> opt) throws IOException {
        String supplied = opt.getOrDefault("executable", System.getenv("CLUMPP_EXECUTABLE"));
        if (supplied != null) {
            Path path = Path.of(supplied).toAbsolutePath().normalize();
            if (Files.isRegularFile(path) && Files.isExecutable(path)) return path;
        } else {
            for (String dir : System.getenv().getOrDefault("PATH", "").split(java.io.File.pathSeparator)) {
                if (dir.isBlank()) continue;
                for (String name : List.of("CLUMPP", "CLUMPP.exe")) {
                    Path p = Path.of(dir).resolve(name);
                    if (Files.isRegularFile(p) && Files.isExecutable(p)) return p.toAbsolutePath().normalize();
                }
            }
        }
        throw new VariantScoreAnalysis.Unavailable("Supply the original CLUMPP executable with --executable or CLUMPP_EXECUTABLE. See https://rosenberglab.stanford.edu/clumppDownload.html");
    }

    private static int[] weights(String file, int count, Map<String,Object> record) throws IOException {
        if (file == null) return null;
        Path path = Path.of(file);
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Supply the population size file for --weights");
        var lines = Files.readAllLines(path);
        if (lines.size() != count) throw new IOException("Supply one positive integer population size per Q row");
        int[] weights = new int[count];
        long total = 0;
        for (int i = 0; i < count; i++) {
            weights[i] = Integer.parseInt(lines.get(i).strip());
            if (weights[i] <= 0) throw new IOException("Population sizes must be positive");
            total += weights[i];
        }
        if (total > Integer.MAX_VALUE) throw new IOException("Total population size exceeds the original program's integer range");
        record.put("weights_sha256", FollowupSupport.hash(path));
        return weights;
    }

    private static void writeData(Path file, double[][][] q, int[] weights) throws IOException {
        try (var writer = Files.newBufferedWriter(file)) {
            for (double[][] matrix : q) {
                for (int i = 0; i < matrix.length; i++) {
                    int id = i + 1;
                    writer.write(weights == null ? id + " " + id + " (0) 1 :" : id + ":");
                    for (double v : matrix[i]) writer.write(" " + v);
                    if (weights != null) writer.write(" " + weights[i]);
                    writer.write('\n');
                }
                writer.write('\n');
            }
        }
    }

    private static int writeOrders(Map<String,String> opt, int method, int runs, Path file,
                                   Map<String,Object> record) throws IOException {
        if (method == 1) {
            if (opt.containsKey("orders") || opt.containsKey("order-file") || opt.containsKey("seed")) {
                throw new IOException("Run orders apply to greedy methods. Remove order options for full-search");
            }
            return 0;
        }
        if (opt.containsKey("order-file")) {
            if (opt.containsKey("orders") || opt.containsKey("seed")) throw new IOException("Use --order-file alone to supply fixed orders");
            Path path = Path.of(opt.get("order-file"));
            if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Supply the one-based run orders in --order-file");
            var lines = Files.readAllLines(path);
            if (lines.isEmpty()) throw new IOException("Empty --order-file");
            try (var w = Files.newBufferedWriter(file)) {
                for (String line : lines) {
                    int[] order = permutation(line, runs);
                    for (int n : order) w.write((n + 1) + " ");
                    w.write('\n');
                }
            }
            record.put("order_file_sha256", FollowupSupport.hash(path));
            return lines.size();
        }
        if ("all".equals(opt.get("orders"))) return 0;
        int repeats = FollowupSupport.integer(opt, "orders", 1, 1, Integer.MAX_VALUE);
        long seed = Long.parseLong(opt.getOrDefault("seed", "1"));
        var random = new Random(seed);
        var order = new ArrayList<Integer>(runs);
        try (var w = Files.newBufferedWriter(file)) {
            for (int rep = 0; rep < repeats; rep++) {
                order.clear();
                for (int i = 1; i <= runs; i++) order.add(i);
                if (rep > 0) Collections.shuffle(order, random);
                for (int v : order) w.write(v + " ");
                w.write('\n');
            }
        }
        record.put("order_seed", seed);
        return repeats;
    }

    private static int[] permutation(String line, int size) throws IOException {
        var fields = line.strip().split("\\s+");
        if (fields.length != size) throw new IOException("Expected " + size + " one-based indices per permutation");
        var seen = new boolean[size];
        var indices = new int[size];
        for (int i = 0; i < size; i++) {
            int index = Integer.parseInt(fields[i]) - 1;
            if (index < 0 || index >= size || seen[index]) throw new IOException("A permutation must use each index exactly once");
            seen[index] = true;
            indices[i] = index;
        }
        return indices;
    }

    private static void normalized(ClumppInputs data, int[][] p, Path out) throws IOException {
        var q = data.matrices();
        int k = p[0].length;
        try (var w = VariantScoreAnalysis.output(out, "permutations.tsv", "run_number", "run", "aligned_column", "original_column")) {
            for (int r = 0; r < q.length; r++) {
                for (int j = 0; j < k; j++) w.printRecord(r + 1, data.runs().get(r), j + 1, p[r][j] + 1);
            }
        }
        Path aligned = Files.createDirectory(out.resolve("aligned"));
        double[][] mean = new double[q[0].length][k];
        for (int r = 0; r < q.length; r++) {
            try (var w = Files.newBufferedWriter(aligned.resolve("run-" + (r + 1) + ".Q"))) {
                for (int c = 0; c < q[r].length; c++) {
                    double total = 0;
                    for (double coefficient : q[r][c]) total += coefficient;
                    for (int j = 0; j < k; j++) {
                        double value = q[r][c][p[r][j]] / total;
                        mean[c][j] += value;
                        if (j > 0) w.write('\t');
                        w.write(Double.toString(value));
                    }
                    w.write('\n');
                }
            }
        }
        try (var w = Files.newBufferedWriter(out.resolve("consensus.Q"))) {
            for (var row : mean) {
                for (int j = 0; j < k; j++) {
                    if (j > 0) w.write('\t');
                    w.write(Double.toString(row[j] / q.length));
                }
                w.write('\n');
            }
        }
        if (!data.samples().isEmpty()) Files.write(out.resolve("samples.tsv"), data.samples());
    }

    private static void pairwise(List<String> misc, List<String> names, Path out) throws IOException {
        int pos = 0;
        while (pos < misc.size() && !misc.get(pos).startsWith("The pairwise G")) pos++;
        while (pos < misc.size() && !misc.get(pos).matches("\\s*1\\.0+\\s+.*")) pos++;
        try (var writer = VariantScoreAnalysis.output(out, "pairwise.tsv", "first_run", "second_run", "similarity")) {
            for (int r = 0; r < names.size(); r++) {
                if (pos >= misc.size()) throw new IOException("Missing pairwise similarities in original.misc");
                String[] values = misc.get(pos++).strip().split("\\s+");
                if (values.length != names.size()) throw new IOException("Incomplete pairwise similarities in original.misc");
                for (int s = r + 1; s < names.size(); s++) {
                    double v = Double.parseDouble(values[s]);
                    if (!Double.isFinite(v)) throw new IOException("Undefined pairwise similarity in original.misc");
                    writer.printRecord(names.get(r), names.get(s), v);
                }
            }
        }
    }
}
