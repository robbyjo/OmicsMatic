/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import jdistlib.Normal;

/** Fixed-direction discrimination for P088. Higher scores predict cases. */
final class PrsDcmMetrics {
    private PrsDcmMetrics() {}

    private static final double Z95 = Normal.quantile(0.975, 0, 1, true, false);

    record Result(double auc, double low, double high, double prArea, double averagePrecision) {}

    static Result compute(double[] y, double[] score) throws IOException {
        if (y == null || score == null || y.length != score.length)
            throw new IOException("Supply matching outcome and score arrays");
        int cases = 0;
        for (int i = 0; i < y.length; i++) {
            if (y[i] == 1) cases++;
            else if (y[i] != 0) throw new IOException("Expected a binary outcome at row " + (i + 1));
            if (!Double.isFinite(score[i])) throw new IOException("Nonfinite score at row " + (i + 1));
        }
        int controls = y.length - cases;
        if (cases < 2 || controls < 2)
            throw new IOException("The DeLong interval requires at least two cases and two controls");

        double[] positive = new double[cases], negative = new double[controls];
        int p = 0, n = 0;
        for (int i = 0; i < y.length; i++) {
            if (y[i] == 1) positive[p++] = score[i];
            else negative[n++] = score[i];
        }
        Arrays.sort(positive);
        Arrays.sort(negative);

        // Merge descending thresholds. Each tie block enters as a unit, including signed zeros.
        var casePlacements = new Placements();
        var controlPlacements = new Placements();
        long twiceWins = 0;
        double previousPrecision = 1, trapezoids = 0, steps = 0;
        while (p > 0 || n > 0) {
            double threshold = p == 0 ? negative[n - 1] : n == 0 ? positive[p - 1]
                    : Math.max(positive[p - 1], negative[n - 1]);
            int oldP = p, oldN = n;
            while (p > 0 && positive[p - 1] == threshold) p--;
            while (n > 0 && negative[n - 1] == threshold) n--;
            int addedCases = oldP - p, addedControls = oldN - n;

            // Every case beats controls below it and earns half credit against tied controls.
            long wins = 2L * n + addedControls;
            twiceWins += addedCases * wins;
            casePlacements.add(addedCases, wins / (2.0 * controls));
            controlPlacements.add(addedControls, (cases - oldP + 0.5 * addedCases) / cases);

            // Start at recall 0, precision 1. A control-only threshold changes the next trapezoid.
            int tp = cases - p, fp = controls - n;
            double precision = (double) tp / (tp + fp);
            trapezoids += addedCases * (previousPrecision + precision) * 0.5;
            steps += addedCases * precision;
            previousPrecision = precision;
        }
        double auc = twiceWins / (2.0 * cases * controls);
        double width = Z95 * Math.sqrt(casePlacements.meanVariance() + controlPlacements.meanVariance());
        return new Result(auc, Math.max(0, auc - width), Math.min(1, auc + width),
                trapezoids / cases, steps / cases);
    }

    /** DeLong single-curve variance contribution from one class, pooling identical placements. */
    private static final class Placements {
        private int count;
        private double mean, ss;

        void add(int copies, double value) {
            if (copies == 0) return;
            double delta = value - mean;
            double fraction = (double) copies / (count + copies);
            ss += delta * delta * count * fraction;
            mean += delta * fraction;
            count += copies;
        }

        double meanVariance() {
            return ss / (count - 1) / count;
        }
    }
}
