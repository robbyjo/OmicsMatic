/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.Unavailable;

record ParallelDistData(String[] labels, List<String> names, double[][] values) {
    static ParallelDistData read(Path path, Map<String,String> opts, List<String> warnings) throws IOException {
        String transform = opts.getOrDefault("transform", "none");
        int window = opts.containsKey("window-size") ? positive(opts.get("window-size"), "window-size") : 0;
        if (!Set.of("none", "hellinger", "presence").contains(transform))
            throw new IOException("Choose transform none, hellinger or presence");
        if (window > 0 && !transform.equals("none"))
            throw new IOException("Choose either --transform or --window-size");
        var labels = new LinkedHashSet<String>();
        var data = new ArrayList<double[]>();
        List<String> features;
        int empty = 0;
        try (var table = open(path)) {
            var header = table.getHeaderNames();
            if (header.size() < 2) throw new IOException("Supply an ID column and numeric features");
            String id = opts.getOrDefault("id", header.get(0));
            var indices = table.getHeaderMap();
            features = opts.containsKey("columns") ? StudyStatsTable.names(opts.get("columns"))
                    : header.stream().filter(s -> !s.equals(id)).toList();
            if (!indices.containsKey(id) || features.contains(id) || !indices.keySet().containsAll(features))
                throw new IOException("Supply distinct feature and ID columns present in the input");
            int[] index = features.stream().mapToInt(indices::get).toArray();
            if (index.length <= window) throw new IOException("Select more features than the window size");
            for (var row : table) {
                String label = field(row, id);
                if (!labels.add(label) || label.equals("NA"))
                    throw new IOException("Missing or duplicate ID at record " + row.getRecordNumber());
                double[] x = new double[index.length];
                for (int k = 0; k < index.length; k++) {
                    String text = row.get(index[k]);
                    x[k] = window > 0 && text.equals("NA") ? Double.NaN : number(text, features.get(k));
                }
                if (window > 0) x = averages(x, window, label);
                if (transform.equals("hellinger")) {
                    double total = 0;
                    for (double value : x) {
                        if (value < 0) throw new IOException("Hellinger needs nonnegative inputs for " + label);
                        total += value;
                    }
                    if (!Double.isFinite(total)) throw new IOException("Row sum overflows for " + label);
                    if (total == 0) empty++;
                    total = Math.max(Math.ulp(1.0), total);
                    for (int k = 0; k < x.length; k++) x[k] = Math.sqrt(x[k] / total);
                } else if (transform.equals("presence")) {
                    for (int k = 0; k < x.length; k++) x[k] = x[k] == 0 ? 0 : 1;
                }
                data.add(x);
            }
        }
        if (labels.size() < 2) throw new Unavailable("Supply at least two samples");
        if (empty != 0) warnings.add("WARNING. Hellinger retained " + empty + " all-zero rows as zeros"
                + " following vegan 2.6. Review the input totals before using distances.");
        if (window > 0) {
            features = features.subList(0, features.size() - window);
            warnings.add("P156 uses n - width windows, omitting the last possible start and averaging"
                    + " nonmissing values. Check the input column order and spacing.");
        }
        return new ParallelDistData(labels.toArray(String[]::new), features, data.toArray(double[][]::new));
    }

    private static double[] averages(double[] row, int width, String id) throws IOException {
        // Follow matrix.sliding.window.average in the P156 scripts, including the endpoint.
        double[] averages = new double[row.length - width];
        for (int i = 0; i < averages.length; i++) {
            double sum = 0;
            int count = 0;
            for (int j = i; j < i + width; j++) if (!Double.isNaN(row[j])) {
                sum += row[j];
                count++;
            }
            if (count == 0 || !Double.isFinite(sum))
                throw new IOException("Check missing or extreme values for " + id + " at window " + (i+1));
            averages[i] = sum/count;
        }
        return averages;
    }

    double[][] covariance(Path path) throws IOException {
        int n = names.size();
        try (var table = open(path)) {
            var header = table.getHeaderNames();
            if (header.size() != n+1 || !header.subList(1, n+1).equals(names))
                throw new IOException("Match the covariance columns to the feature names in order");
            var matrix = new double[n][n];
            int i = 0;
            for (var row : table) {
                if (i >= n || !field(row, header.get(0)).equals(names.get(i)))
                    throw new IOException("Match the covariance rows to the feature names in order");
                for (int j = 0; j < n; j++) matrix[i][j] = number(row.get(j+1), names.get(j));
                i++;
            }
            if (i != n) throw new IOException("Supply a square covariance matrix");
            return matrix;
        }
    }
}
