/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import static org.jlinalg.cli.FollowupSupport.options;
import static org.jlinalg.cli.FollowupSupport.required;

/** Per-pair length statistics from ancIBD 0.5 IO.ind_ibd.create_ind_ibd_df. */
final class AncIbdSummary {
    private AncIbdSummary() {}
    private record Pair(String first, String second) {}
    private record Threshold(String label, double morgan) {}
    private static final class Stats {
        final double[] sums;
        final long[] counts;
        double maximum;
        Stats(int n) { sums = new double[n]; counts = new long[n]; }
        void add(double lengthM, List<Threshold> cutoffs) {
            for (int i = 0; i < cutoffs.size(); i++) {
                if (lengthM > cutoffs.get(i).morgan) {
                    sums[i] += lengthM;
                    counts[i]++;
                    if (i == 0) maximum = Math.max(maximum, lengthM);
                }
            }
        }
    }
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print("""
                ancibd summarize --segments SEGMENTS.tsv[.gz] --out NEW.tsv
                     [--min-cms 8,12,16,20] [--min-cm 6] [--snp-cm 220]
                Requires iid1, iid2, length (marker count) and lengthM (Morgans).
                Filter using strict length and marker-density cutoffs. Retain ordered pairs in label order.
                max_IBD is in cM and uses the FIRST listed cutoff. Sum columns are in cM.
                Pairs with no surviving segment are omitted. See docs/literature/ancibd/NATIVE.md.
                """);
            return 0;
        }
        try {
            var argsMap = options(args, Set.of("segments", "out", "min-cms", "min-cm", "snp-cm"));
            Path file = Path.of(required(argsMap, "segments")), dest = Path.of(required(argsMap, "out")).toAbsolutePath();
            if (Files.exists(dest, LinkOption.NOFOLLOW_LINKS)) throw new IOException("Output exists: " + dest);
            List<Threshold> cutoffs = thresholds(argsMap.getOrDefault("min-cms", "8,12,16,20"));
            double minimum = number(argsMap.getOrDefault("min-cm", "6"), "minimum cM");
            double density = number(argsMap.getOrDefault("snp-cm", "220"), "SNPs/cM");
            Map<Pair, Stats> stats = new HashMap<>();
            long filtered = 0;
            try (BufferedReader reader = FollowupSupport.textReader(file)) {
                String line = reader.readLine();
                if (line == null) throw new IOException("Empty segment file. Supply the ancIBD header even when there are no segments.");
                List<String> header = List.of(line.split("\t", -1));
                int a = column(header,"iid1"), b = column(header,"iid2"), l = column(header,"length"), m = column(header,"lengthM");
                for (long row = 2; (line = reader.readLine()) != null; row++) {
                    if (line.isBlank()) continue;
                    String[] fields = line.split("\t", -1);
                    if (fields.length != header.size()) throw new IOException("Wrong number of columns at segment row " + row);
                    double markerCount = fieldNumber(fields[l], row), length = fieldNumber(fields[m], row);
                    double cm = length * 100.0;
                    if (!(cm > minimum && markerCount / cm > density)) continue;
                    if (fields[a].isEmpty() || fields[b].isEmpty()) throw new IOException("Missing pair identifier at row " + row);
                    Pair pair = new Pair(fields[a], fields[b]);
                    stats.computeIfAbsent(pair, key -> new Stats(cutoffs.size())).add(length, cutoffs);
                    filtered++;
                }
            }
            List<Pair> order = new ArrayList<>(stats.keySet());
            order.sort(Comparator.comparing(Pair::first).thenComparing(Pair::second));
            Path temp = Files.createTempFile(dest.getParent(), ".ancibd-summary-", ".tmp");
            try {
                try (var writer = Files.newBufferedWriter(temp, StandardCharsets.UTF_8)) {
                    writer.write("iid1\tiid2\tmax_IBD");
                    for (var t : cutoffs) writer.write("\tsum_IBD>" + t.label + "\tn_IBD>" + t.label);
                    writer.write('\n');
                    for (Pair key : order) {
                        Stats values = stats.get(key);
                        writer.write(key.first + "\t" + key.second + "\t" + (values.maximum * 100.0));
                        for (int i = 0; i < cutoffs.size(); i++) writer.write("\t" + (values.sums[i] * 100.0) + "\t" + (double)values.counts[i]);
                        writer.write('\n');
                    }
                }
                Files.move(temp, dest);
            } finally { Files.deleteIfExists(temp); }
            out.println("Summarized " + filtered + " filtered segments in " + order.size() + " ordered pairs.");
            return 0;
        } catch (IOException | RuntimeException failure) {
            err.println("FAIL2 ancIBD summary failed. Verify the segment table, thresholds and new output path. " + failure.getMessage());
            return 2;
        }
    }

    static double number(String raw, String field) {
        double value = Double.parseDouble(raw);
        if (!Double.isFinite(value) || value < 0) throw new IllegalArgumentException("Invalid " + field + ": " + raw);
        return value;
    }

    private static double fieldNumber(String text, long row) throws IOException {
        if (text.isEmpty() || text.equals("NA") || text.equals("NaN") || text.equals("N/A")) return Double.NaN;
        try {
            double value = Double.parseDouble(text);
            if (!Double.isFinite(value)) throw new NumberFormatException();
            return value;
        } catch (NumberFormatException invalid) { throw new IOException("Invalid segment length at row " + row + ": " + text); }
    }

    private static int column(List<String> names, String name) throws IOException {
        int col = names.indexOf(name);
        if (col < 0 || col != names.lastIndexOf(name)) throw new IOException("Require a unique segment column " + name);
        return col;
    }

    private static List<Threshold> thresholds(String text) {
        var thresholds = new LinkedHashMap<String, Threshold>();
        for (String t : text.split(",", -1)) {
            String label = t.trim();
            double cm = number(label, "length cutoff");
            // Python formats the default int list as 8,12,... and a user-supplied float as 8.0.
            label = label.matches("[+]?[0-9]+") ? new java.math.BigInteger(label).toString() : Double.toString(cm);
            thresholds.putIfAbsent(label, new Threshold(label, cm / 100.0));
        }
        return List.copyOf(thresholds.values());
    }
}
