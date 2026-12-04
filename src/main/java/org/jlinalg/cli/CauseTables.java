/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.mr.CauseComparison;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Tabular CAUSE report replay and independent comparison against paired variant contributions. */
final class CauseTables {
    static void replay(Path comparisons, Path output, Path pointwise) throws IOException {
        Map<Double,CauseComparison.Paired> pairs = new HashMap<>();
        if (pointwise != null) {
            try (var in = Files.newBufferedReader(pointwise)) {
                List<String> header = header(in);
                String line;
                while ((line = in.readLine()) != null) {
                    String[] row = line.split("\t", -1);
                    double beta = numeric(row, header, "q_beta");
                    pairs.computeIfAbsent(beta, k -> new CauseComparison.Paired()).add(numeric(row, header, "delta_elpd"));
                }
            }
        }
        Set<List<String>> records = new HashSet<>();
        try (var in = Files.newBufferedReader(comparisons); var out = Files.newBufferedWriter(output)) {
            List<String> header = header(in);
            boolean hasDelta = header.contains("delta_elpd");
            if (hasDelta != header.contains("se_delta_elpd") || (!hasDelta && !header.contains("z")))
                throw new IOException("Supply delta_elpd and se_delta_elpd together, or a reported z");
            out.write("id\tmodel1\tmodel2\tdelta_elpd\tse_delta_elpd\tz\tp_causal_over_sharing\n");
            String line;
            while ((line = in.readLine()) != null) {
                String[] row = line.split("\t", -1);
                String id = field(row, header, "id"), first = field(row, header, "model1"), second = field(row, header, "model2");
                if (id.isBlank() || !records.add(List.of(id, first, second))) throw new IOException("Blank or duplicate CAUSE comparison");
                double delta = hasDelta ? numeric(row, header, "delta_elpd") : Double.NaN;
                double se = hasDelta ? numeric(row, header, "se_delta_elpd") : Double.NaN;
                if (hasDelta && se <= 0) throw new IOException("Unreportable ELPD standard error for " + id);
                double z = hasDelta ? delta / se : numeric(row, header, "z");
                if (hasDelta && header.contains("z")) check(z, numeric(row, header, "z"), "reported z");
                double p = CauseComparison.causalP(first, second, z);
                if (pointwise != null && first.equals("sharing") && second.equals("causal")) {
                    var paired = pairs.remove(numeric(row, header, "q_beta"));
                    if (paired == null) throw new IOException("Missing per-variant data for " + id);
                    var observed = paired.estimate();
                    check(delta, observed.delta(), "pointwise delta ELPD");
                    check(se, observed.se(), "paired ELPD standard error");
                    check(p, numeric(row, header, "upstream_p"), "original CAUSE P value");
                }
                out.write(String.join("\t", id, first, second, show(delta), show(se), show(z), show(p)) + "\n");
            }
        }
        if (records.isEmpty() || !pairs.isEmpty()) throw new IOException("Incomplete CAUSE comparison and pointwise tables");
    }

    private static String show(double x) { return Double.isNaN(x) ? "NA" : Double.toString(x); }

    private static List<String> header(BufferedReader in) throws IOException {
        String line = in.readLine();
        if (line == null) throw new IOException("Empty CAUSE table");
        var fields = Arrays.asList(line.split("\t", -1));
        if (fields.contains("") || new HashSet<>(fields).size() != fields.size()) throw new IOException("Blank or duplicate header");
        return fields;
    }

    private static double numeric(String[] row, List<String> names, String column) throws IOException {
        double value = Double.parseDouble(field(row, names, column));
        if (!Double.isFinite(value)) throw new IOException("Nonfinite " + column);
        return value;
    }

    private static String field(String[] row, List<String> names, String column) throws IOException {
        int i = names.indexOf(column);
        if (row.length != names.size() || i < 0) throw new IOException("Missing or malformed " + column + " column");
        return row[i];
    }

    private static void check(double x, double y, String what) throws IOException {
        double tolerance = 1e-8 * Math.max(Math.abs(x), Math.abs(y)) + 16 * Math.ulp(Math.max(Math.abs(x), Math.abs(y)));
        if (!Double.isFinite(x) || !Double.isFinite(y) || Math.abs(x-y) > tolerance)
            throw new IOException("Disagreement in " + what + ": " + x + " versus " + y);
    }
    private CauseTables() {}
}
