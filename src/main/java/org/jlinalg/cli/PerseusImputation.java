/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.jlinalg.cli.PerseusStatistics.Draws;

/** P020 numerical preparation. A missing measurement is zero or NaN on the original scale. */
final class PerseusImputation {
    private static final double LOG_2 = Math.log(2.0);

    private PerseusImputation() {}

    // Indices refer to source rows. The last three arrays follow the supplied sample order.
    record Result(int[] indices, double[][] values, double[] centers, double[] scales, int[] missing) {}

    static Result prepare(double[][] raw, int[] groups, long seed) {
        if (raw == null) throw new IllegalArgumentException("Supply an intensity matrix");
        int groupCount = groupCount(groups);
        int[] indices = new int[raw.length];
        int retained = 0;
        boolean[] incomplete = new boolean[groupCount];
        for (int i = 0; i < raw.length; i++) {
            if (raw[i] == null || raw[i].length != groups.length)
                throw new IllegalArgumentException("Expected " + groups.length + " intensities at row " + (i + 1));
            Arrays.fill(incomplete, false);
            int complete = groupCount;
            for (int j = 0; j < groups.length; j++) {
                double x = raw[i][j];
                if (x == 0 || Double.isNaN(x)) {
                    if (!incomplete[groups[j]]) {
                        incomplete[groups[j]] = true;
                        complete--;
                    }
                } else if (!Double.isFinite(x) || x < 0) {
                    throw new IllegalArgumentException("Expected a nonnegative finite intensity or missing value at row "
                            + (i + 1) + ", sample column " + (j + 1));
                }
            }
            if (complete > 0) indices[retained++] = i;
        }

        double[][] values = new double[retained][groups.length];
        double[] centers = new double[groups.length];
        double[] scales = new double[groups.length];
        int[] missing = new int[groups.length];
        Draws random = new Draws(seed);
        for (int j = 0; j < groups.length; j++) {
            // Estimate each distribution from observed, retained values only.
            int n = 0;
            double mean = 0;
            double m2 = 0;
            for (int i = 0; i < retained; i++) {
                double x = raw[indices[i]][j];
                if (x == 0 || Double.isNaN(x)) {
                    values[i][j] = Double.NaN;
                    continue;
                }
                double log = Math.log(x) / LOG_2;
                values[i][j] = log;
                double delta = log - mean;
                mean += delta / ++n;
                m2 += delta * (log - mean);
            }
            missing[j] = retained - n;
            if (n < 2 || m2 <= 0) {
                if (missing[j] > 0) {
                    String reason = n < 2 ? "fewer than two observations" : "zero log2 variance";
                    throw new IllegalArgumentException("Cannot impute sample column " + (j + 1) + " with " + reason
                            + " in the retained rows. Check the intensities and sample groups.");
                }
                centers[j] = scales[j] = Double.NaN;
                continue;
            }
            double sd = Math.sqrt(m2 / (n - 1));
            centers[j] = mean - 2.4 * sd;
            scales[j] = 0.3 * sd;
            // Draw only at missing cells, in column order and then source row order.
            for (int i = 0; i < retained; i++) {
                if (Double.isNaN(values[i][j]))
                    values[i][j] = centers[j] + scales[j] * random.nextGaussian();
            }
        }
        return new Result(Arrays.copyOf(indices, retained), values, centers, scales, missing);
    }

    private static int groupCount(int[] groups) {
        if (groups == null || groups.length == 0)
            throw new IllegalArgumentException("Supply a group for each sample column");
        boolean[] used = new boolean[groups.length];
        int count = 0;
        for (int g : groups) {
            if (g < 0 || g >= groups.length)
                throw new IllegalArgumentException("Use consecutive group codes starting at zero");
            used[g] = true;
            count = Math.max(count, g + 1);
        }
        for (int g = 0; g < count; g++) {
            if (!used[g]) throw new IllegalArgumentException("Missing group code " + g + ". Use consecutive codes starting at zero");
        }
        return count;
    }
}
