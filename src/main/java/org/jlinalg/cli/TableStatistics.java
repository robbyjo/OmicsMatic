/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;

/** Numeric matrix summaries by row or column. The only missing value token is NA. */
final class TableStatistics {
    private TableStatistics() {}

    private static final List<String> HEADER = List.of("key", "n", "missing", "mean", "median",
            "variance", "sd", "mad", "q25", "q75");
    private static final double MAD_SCALE = 1.4826;

    static void run(TableFrame data, Path dir, Map<String,String> opts,
                    Map<String,Object> meta, List<String> warnings) throws IOException {
        if (!opts.containsKey("columns")) throw new IOException("Specify numeric columns with --columns");
        List<String> names = TableFrame.columns(opts.get("columns"));
        if (names.isEmpty()) throw new IOException("Specify at least one numeric column");
        int[] columns = new int[names.size()];
        for (int i = 0; i < columns.length; i++) columns[i] = data.index(names.get(i));

        String axis = opts.getOrDefault("axis", "rows");
        boolean rows = axis.equals("rows");
        if (!rows && !axis.equals("columns")) throw new IOException("Choose rows or columns for --axis");
        if (!rows && opts.containsKey("id")) throw new IOException("Use --id only with --axis rows");
        int id = opts.containsKey("id") ? data.index(opts.get("id")) : -1;
        boolean remove = switch (opts.getOrDefault("na-rm", "false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Choose true or false for --na-rm");
        };

        int size = rows ? data.rows().size() : columns.length;
        double[] values = new double[rows ? columns.length : data.rows().size()];
        var results = new ArrayList<List<String>>(size);
        int empty = 0, propagated = 0, single = 0;
        for (int group = 0; group < size; group++) {
            String key = rows ? (id < 0 ? Integer.toString(group + 1) : data.rows().get(group).get(id))
                    : names.get(group);
            int n = 0;
            for (int j = 0; j < values.length; j++) {
                int row = rows ? group : j;
                int col = columns[rows ? j : group];
                String cell = data.rows().get(row).get(col);
                if (TableFrame.missing(cell)) continue;
                try {
                    values[n] = Double.parseDouble(cell);
                    if (!Double.isFinite(values[n])) throw new NumberFormatException();
                } catch (NumberFormatException ex) {
                    throw new IOException("Use a finite number or NA at row " + (row + 1)
                            + ", column " + data.names().get(col));
                }
                n++;
            }
            String count = Integer.toString(n);
            String missing = Integer.toString(values.length - n);
            if (n == 0 || (!remove && n < values.length)) {
                if (n == 0) empty++;
                else propagated++;
                results.add(List.of(key, count, missing, "NA", "NA", "NA", "NA", "NA", "NA", "NA"));
            } else {
                if (n == 1) single++;
                results.add(summarize(values, n, key, count, missing));
            }
        }
        if (empty > 0) warnings.add(empty + " " + axis + " had no observations. Supply numeric data for these NA summaries.");
        if (propagated > 0) warnings.add(propagated + " " + axis
                + " contain NA. To summarize only observed values, use --na-rm true.");
        if (single > 0) warnings.add(single + " " + axis
                + " have one observation. Variance and SD require at least two and are reported as NA.");
        meta.put("axis", axis);
        meta.put("columns", names);
        meta.put("na_rm", remove);
        meta.put("quantile_type", 7);
        meta.put("mad_constant", MAD_SCALE);
        if (id >= 0) meta.put("id", opts.get("id"));
        meta.put("output_rows", results.size());
        TableFrame.write(dir, HEADER, results);
    }

    private static List<String> summarize(double[] x, int n, String key, String count, String missing)
            throws IOException {
        // Sum the original values first. Only scale if summing them would overflow.
        double mean = sum(x, n, 1.0) / n;
        if (!Double.isFinite(mean)) {
            double scale = 0;
            for (int i = 0; i < n; i++) scale = Math.max(scale, Math.abs(x[i]));
            mean = (sum(x, n, scale) / n) * scale;
        }
        Arrays.sort(x, 0, n);
        // A repeated decimal can acquire a tiny rounding error when summed and divided.
        if (x[0] == x[n - 1]) mean = x[0];
        double variance = n > 1 ? variance(x, n, mean) : 0;
        double median = quantile(x, n, 0.5);
        double q25 = quantile(x, n, 0.25);
        double q75 = quantile(x, n, 0.75);
        for (int i = 0; i < n; i++) x[i] = Math.abs(x[i] - median);
        Arrays.sort(x, 0, n);
        double mad = MAD_SCALE * quantile(x, n, 0.5);
        if (!Double.isFinite(variance) || !Double.isFinite(mean) || !Double.isFinite(mad))
            throw new IOException("Summary exceeds numeric range. Rescale the values for " + key);
        return List.of(key, count, missing, Double.toString(mean), Double.toString(median),
                n == 1 ? "NA" : Double.toString(variance), n == 1 ? "NA" : Double.toString(Math.sqrt(variance)),
                Double.toString(mad), Double.toString(q25), Double.toString(q75));
    }

    private static double sum(double[] x, int n, double scale) {
        double sum = 0, correction = 0;
        for (int i = 0; i < n; i++) {
            double v = x[i] / scale;
            double next = sum + v;
            correction += Math.abs(sum) >= Math.abs(v) ? (sum - next) + v : (v - next) + sum;
            sum = next;
        }
        return sum + correction;
    }

    // Scale centered deviations before squaring to avoid overflow in the sum of squares.
    private static double variance(double[] x, int n, double mean) {
        double scale = 0;
        for (int i = 0; i < n; i++) scale = Math.max(scale, Math.abs(x[i] - mean));
        if (scale == 0) return 0;
        double sum = 0, correction = 0;
        for (int i = 0; i < n; i++) {
            double d = (x[i] - mean) / scale;
            double term = d * d - correction;
            double next = sum + term;
            correction = (next - sum) - term;
            sum = next;
        }
        return scale * (scale * (sum / (n - 1.0)));
    }

    // R type 7, with a zero-based index into the sorted observations.
    private static double quantile(double[] x, int n, double p) {
        double position = (n - 1) * p;
        int i = (int)position;
        double fraction = position - i;
        if (fraction == 0 || x[i] == x[i + 1]) return x[i];
        return (1 - fraction) * x[i] + fraction * x[i + 1];
    }
}
