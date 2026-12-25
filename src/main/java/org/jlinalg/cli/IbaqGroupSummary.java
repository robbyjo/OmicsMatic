/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;

import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Replicate summaries on the input scale and on either side of log2 MinDet. */
final class IbaqGroupSummary {
    private IbaqGroupSummary() {}

    // Work relative to the first measurement. Squaring unscaled raw intensities
    // can overflow, and simply subtracting two large moments loses small SDs.
    private static final class Moments {
        private int n;
        private double first;
        private double center;
        private double sd;

        void add(double value) {
            if (++n == 1) {
                first = value;
                return;
            }
            double delta = (value - first) - center;
            center += delta / n;
            // Welford's recurrence expressed directly in sample SD units.
            sd = Math.hypot(sd * Math.sqrt((n - 2.0) / (n - 1.0)), delta / Math.sqrt(n));
        }

        Object mean() { return n == 0 ? "NA" : first + center; }
        Object sampleSd() { return n < 2 ? "NA" : sd; }
    }

    static VariantScoreAnalysis.TableWriter inputs(Path dir) throws IOException {
        return output(dir, "group-input.tsv", "protein_id", "group", "eligible", "replicates",
                "positive", "zero", "absent", "recorded_mean", "recorded_sd", "positive_mean", "positive_sd");
    }

    // Numeric zeros are reported separately. A blank or NA is never a measured zero.
    static void beforeFilter(VariantScoreAnalysis.TableWriter table, String id, double[] values,
                             Map<String,List<Integer>> groups, boolean eligible) throws IOException {
        for (var entry : groups.entrySet()) {
            var recorded = new Moments();
            var positive = new Moments();
            for (int j : entry.getValue()) {
                if (Double.isFinite(values[j])) recorded.add(values[j]);
                if (values[j] > 0) positive.add(values[j]);
            }
            int n = entry.getValue().size();
            table.printRecord(id, entry.getKey(), eligible ? 1 : 0, n,
                    positive.n, recorded.n - positive.n, n - recorded.n,
                    recorded.mean(), recorded.sampleSd(), positive.mean(), positive.sampleSd());
        }
    }

    static void write(Path dir, Map<String,List<Integer>> groups, List<ProteinGroupsCli.Protein> kept,
                      List<double[]> originals, Map<String,Object> manifest) throws IOException {
        long unresolvedRows = 0;
        try (var table = output(dir, "group-summary.tsv", "protein_id", "group", "replicates",
                "observed", "imputed", "unresolved", "raw_mean", "raw_sd", "log2_mean", "log2_sd",
                "filled_log2_mean", "filled_log2_sd")) {
            for (int i = 0; i < kept.size(); i++) {
                var protein = kept.get(i);
                var original = originals.get(i);
                for (var entry : groups.entrySet()) {
                    var raw = new Moments();
                    var log = new Moments();
                    var filled = new Moments();
                    for (int sample : entry.getValue()) {
                        double value = protein.values()[sample];
                        if (original[sample] > 0) {
                            raw.add(original[sample]);
                            log.add(value);
                        }
                        if (Double.isFinite(value)) filled.add(value);
                    }
                    int size = entry.getValue().size();
                    int missing = size - filled.n;
                    if (missing > 0) unresolvedRows++;
                    table.printRecord(protein.id(), entry.getKey(), size, raw.n, filled.n - raw.n, missing,
                            raw.mean(), raw.sampleSd(), log.mean(), log.sampleSd(),
                            missing == 0 ? filled.mean() : "NA", missing == 0 ? filled.sampleSd() : "NA");
                }
            }
        }
        manifest.put("group_summary_rows", (long) kept.size() * groups.size());
        manifest.put("group_summary_unresolved_rows", unresolvedRows);
        manifest.put("group_summary_sd", "sample (n-1)");
    }
}
