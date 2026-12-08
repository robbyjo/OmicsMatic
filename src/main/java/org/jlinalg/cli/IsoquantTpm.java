/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.util.*;

final class IsoquantTpm {
    private IsoquantTpm() {}

    static String fixed(double value, int places) {
        // Match Python %f on the exact binary double, including signed zero.
        String digits = new BigDecimal(Math.abs(value)).setScale(places, RoundingMode.HALF_EVEN).toPlainString();
        return Double.doubleToRawLongBits(value) < 0 ? "-" + digits : digits;
    }

    private static long nonnegativeLong(String raw, String label) throws IOException {
        try {
            long n = Long.parseLong(raw);
            if (n >= 0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException(label + " must be a nonnegative integer");
    }

    private static long usableReads(Path stats) throws IOException {
        Long usable = null;
        try (var in = FollowupSupport.textReader(stats)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.equals("__usable") || line.startsWith("__usable\t")) {
                    String[] fields = line.split("\t", -1);
                    if (fields.length != 2 || usable != null)
                        throw new IOException("Expected exactly one __usable record with one value");
                    usable = nonnegativeLong(fields[1], "__usable");
                }
            }
        }
        if (usable == null) throw new IOException("Missing __usable row in the count statistics");
        return usable;
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest) throws IOException {
        Path counts = SpageCli.input(options, "counts", manifest);
        if (options.containsKey("stats") && options.containsKey("usable-reads"))
            throw new IOException("Specify either --stats or --usable-reads");
        Long usable = null;
        if (options.containsKey("stats")) usable = usableReads(SpageCli.input(options, "stats", manifest));
        if (options.containsKey("usable-reads")) usable = nonnegativeLong(options.get("usable-reads"), "--usable-reads");
        Boolean grouped = options.containsKey("grouped") ? FollowupSupport.bool(options, "grouped", false) : null;
        convert(counts, dir.resolve("tpm.tsv"), options.getOrDefault("normalization-method", "simple"), usable, grouped, manifest);
    }

    private record Layout(int columns, boolean grouped) {}

    private static Layout layout(Path counts, Boolean requested) throws IOException {
        try (var in = FollowupSupport.textReader(counts)) {
            String line;
            while ((line = in.readLine()) != null && line.startsWith("#")) {
                String[] fields = line.split("\t", -1);
                if (!fields[0].equals("#feature_id")) continue;
                if (fields.length < 2) break;
                boolean grouped = requested != null ? requested : fields.length != 2 || !fields[1].equals("count");
                if (!grouped && (fields.length != 2 || !fields[1].equals("count")))
                    throw new IOException("Expected #feature_id and count for an ungrouped count table");
                Set<String> names = new HashSet<>();
                for (int j = 1; j < fields.length; j++)
                    if (fields[j].isBlank() || !names.add(fields[j])) throw new IOException("Blank or duplicate count column");
                return new Layout(fields.length - 1, grouped);
            }
        }
        throw new IOException("Expected an IsoQuant count matrix starting with a #feature_id header");
    }

    private interface Row {
        void accept(String id, double[] values) throws IOException;
    }

    private static void scan(Path file, Layout layout, BufferedWriter headers, Row action) throws IOException {
        try (var in = FollowupSupport.textReader(file)) {
            String line;
            int number = 0;
            while ((line = in.readLine()) != null) {
                number++;
                if (line.startsWith("_")) break; // Upstream sentinel terminates the feature rows.
                if (line.startsWith("#")) {
                    if (headers != null) { headers.write(line.replace("count", "TPM")); headers.write('\n'); }
                    continue;
                }
                String[] fields = line.split("\t", -1);
                if (fields.length != layout.columns + 1 || fields[0].isBlank())
                    throw new IOException("Wrong number of columns or missing feature at line " + number);
                double[] values = new double[layout.columns];
                for (int j = 0; j < values.length; j++) {
                    try { values[j] = Double.parseDouble(fields[j + 1]); }
                    catch (NumberFormatException ex) { throw new IOException("Invalid count at line " + number, ex); }
                    if (!Double.isFinite(values[j]) || values[j] < 0)
                        throw new IOException("Expected a finite nonnegative count at line " + number);
                }
                action.accept(fields[0], values);
            }
        }
    }

    static void convert(Path counts, Path output, String method, Long usable, Boolean requestedGrouped,
                        Map<String,Object> manifest) throws IOException {
        if (!Set.of("simple", "usable_reads").contains(method)) throw new IOException("Unknown --normalization-method " + method);
        Layout layout = layout(counts, requestedGrouped);
        if (method.equals("usable_reads") && !layout.grouped && usable == null)
            throw new IOException("Ungrouped usable_reads normalization requires --stats with __usable or --usable-reads N");
        double[] totals = new double[layout.columns], factors = new double[layout.columns];
        long[] rows = {0};
        scan(counts, layout, null, (id, values) -> {
            rows[0]++;
            for (int j = 0; j < totals.length; j++) totals[j] += values[j];
        });
        boolean useUsable = !layout.grouped && method.equals("usable_reads") && usable != null && usable > 0;
        double residual = 0;
        for (int j = 0; j < factors.length; j++) {
            if (!Double.isFinite(totals[j])) throw new IOException("Column count sum exceeds floating-point range");
            double denominator = useUsable ? usable.doubleValue() : (totals[j] > 0 ? totals[j] : 1);
            factors[j] = 1_000_000.0 / denominator;
        }
        if (useUsable && rows[0] > 0) residual = 1_000_000.0 * (1 - totals[0] / usable);
        try (var out = Files.newBufferedWriter(output)) {
            scan(counts, layout, out, (id, values) -> {
                out.write(id);
                for (int j = 0; j < values.length; j++) {
                    out.write('\t'); out.write(fixed(factors[j] * values[j], 6));
                }
                out.write('\n');
            });
            if (!layout.grouped) out.write("__unassigned\t" + fixed(residual, 6) + "\n");
        }
        manifest.put("normalization_method", method);
        manifest.put("grouped", layout.grouped);
        manifest.put("feature_rows", rows[0]);
        if (usable != null) manifest.put("usable_reads", usable);
    }
}
