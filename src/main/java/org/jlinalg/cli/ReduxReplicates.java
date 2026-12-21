/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** The three-column replicate summary from the R048 medianator_lrt.R workflow. */
final class ReduxReplicates {
    private ReduxReplicates() {}

    private static final List<String> P = List.of("r2redux_p", "LRT_p_PRS1", "LRT_p_PRS2");

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        Pin source = input(opts, "input");
        manifest.put("input_sha256", source.sha256());
        var groups = new LinkedHashMap<String,List<double[]>>();
        try (var table = open(source.path(), "comparison", P.get(0), P.get(1), P.get(2))) {
            for (var row : table) {
                String label = field(row, "comparison");
                double[] values = new double[P.size()];
                for (int j = 0; j < values.length; j++) {
                    String column = P.get(j);
                    String value = field(row, column);
                    if (value.equals("NA")) {
                        values[j] = Double.NaN;
                        continue;
                    }
                    values[j] = number(value, column + " at row " + row.getRecordNumber());
                    if (values[j] < 0 || values[j] > 1)
                        throw new IOException("Expected " + column + " in [0,1] or NA at row " + row.getRecordNumber());
                }
                groups.computeIfAbsent(label, k -> new ArrayList<>()).add(values);
            }
        }
        source.check();
        if (groups.isEmpty()) throw new IOException("Supply at least one comparison and replicate");
        long imputed = 0, replicates = 0;
        try (var out = VariantScoreAnalysis.output(dir, "medians.tsv", "comparison", "replicates",
                "imputed", "neglog10_median_p", "lrt_difference")) {
            for (var entry : groups.entrySet()) {
                String label = entry.getKey();
                List<double[]> rows = entry.getValue();
                double[] medians = new double[P.size()];
                int filled = 0;
                for (int j = 0; j < medians.length; j++) {
                    double[] values = new double[rows.size()];
                    int n = 0;
                    for (double[] row : rows) if (!Double.isNaN(row[j])) values[n++] = row[j];
                    if (n == 0) {
                        medians[j] = Double.NaN;
                        warnings.add(label + " has no observed " + P.get(j)
                                + " values. The affected result is NA. Supply observed P values before interpreting it.");
                        continue;
                    }
                    // Impute in the original P scale, separately within each comparison and column.
                    if (n < values.length) {
                        double mean = Arrays.stream(values, 0, n).average().orElseThrow();
                        Arrays.fill(values, n, values.length, mean);
                        filled += values.length - n;
                        warnings.add(label + " imputed " + (values.length - n) + " missing " + P.get(j)
                                + " values with the observed column mean. Check the original replicates.");
                    }
                    Arrays.sort(values);
                    int mid = values.length / 2;
                    medians[j] = values.length % 2 == 1 ? values[mid] : (values[mid-1] + values[mid]) / 2;
                    if (medians[j] == 0)
                        warnings.add(label + " has zero median " + P.get(j)
                                + ". Its negative log is Inf. Check P-value precision before interpreting it.");
                }
                // PRS2 minus PRS1 on the negative log scale. Preserve R's distinction between NA and Inf - Inf.
                String difference = "NA";
                if (!Double.isNaN(medians[1]) && !Double.isNaN(medians[2])) {
                    double delta = negLog(medians[2]) - negLog(medians[1]);
                    if (Double.isNaN(delta))
                        warnings.add(label + " has two zero LRT medians. Their log difference is undefined (NaN).");
                    difference = format(delta);
                }
                out.printRecord(label, rows.size(), filled,
                        Double.isNaN(medians[0]) ? "NA" : format(negLog(medians[0])), difference);
                imputed += filled;
                replicates += rows.size();
            }
        }
        manifest.put("comparisons", groups.size());
        manifest.put("replicates", replicates);
        manifest.put("imputed", imputed);
    }

    private static double negLog(double p) {
        return p == 1 ? 0 : -Math.log10(p);
    }

    private static String format(double x) {
        if (Double.isInfinite(x)) return x > 0 ? "Inf" : "-Inf";
        return Double.toString(x);
    }
}
