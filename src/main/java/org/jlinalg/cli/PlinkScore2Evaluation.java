/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import jdistlib.Normal;
import org.jlinalg.mrpresso.MrPressoRandom;

/** R048 correlator.R applied to the score sums and binary phenotypes in .sscore order. */
final class PlinkScore2Evaluation {
    private PlinkScore2Evaluation() {}

    private static final int REPLICATES = 1000;
    private static final double CRITICAL = Normal.quantile(0.975, 0, 1, true, false);

    static void write(Path dir, String[] phenotype, double[] scores, int seed,
                      List<String> warnings) throws IOException {
        if (phenotype.length != scores.length) throw new IOException("Unequal phenotype and score lengths");
        if (seed == Integer.MIN_VALUE) throw new IOException("Supply a valid R set.seed integer");
        int controls = 0, cases = 0;
        for (int i = 0; i < scores.length; i++) {
            if (!Double.isFinite(scores[i])) throw new IOException("Nonfinite SCORE1_SUM at row " + (i + 1));
            if (phenotype[i] == null) throw new IOException("Missing PHENO1 field at row " + (i + 1));
            switch (phenotype[i]) {
                case "1" -> controls++;
                case "2" -> cases++;
                case "0", "-9", "NA" -> { }
                default -> throw new IOException("Use PHENO1 1 for control, 2 for case, or 0, -9 or NA at row " + (i + 1));
            }
        }
        if (controls < 2 || cases < 2)
            throw new IOException("Evaluation requires at least two cases and two controls for the DeLong interval");
        int n = controls + cases;
        double[] x = new double[n], y = new double[n];
        double[] negative = new double[controls], positive = new double[cases];
        int c = 0, p = 0;
        for (int i = 0; i < scores.length; i++) {
            int j = c + p;
            if (phenotype[i].equals("1")) {
                negative[c++] = scores[i];
                y[j] = 1;
            } else if (phenotype[i].equals("2")) {
                positive[p++] = scores[i];
                y[j] = 2;
            } else continue;
            x[j] = scores[i];
        }
        var test = Gepia2Pearson.test(x, y);
        if (!Double.isFinite(test.r()) || !Double.isFinite(test.p()))
            throw new IOException("Check score variation among people with observed phenotypes");
        double sd = resampledSd(x, y, seed);
        if (n < scores.length) warnings.add("Evaluation omitted " + (scores.length - n) + " missing phenotypes.");
        warnings.add("The R048 SD resamples scores alone with replacement, keeping phenotypes fixed. "
                + "Do not interpret it as a paired bootstrap standard error.");
        if (Double.isNaN(sd))
            warnings.add("At least one constant resample made corr_sq_sd undefined. Retain NA for this seed.");

        Arrays.sort(negative);
        Arrays.sort(positive);
        boolean higher = median(negative) <= median(positive);
        if (!higher) warnings.add("Automatic ROC direction reversed because the control median exceeds "
                + "the case median. Verify which effect allele was scored.");
        var pos = placements(positive, negative);
        var neg = placements(negative, positive);
        long pairs = 2L * cases * controls;
        double auc = (higher ? pos.twiceWins : pairs - pos.twiceWins) / (double) pairs;
        double width = CRITICAL * Math.sqrt(pos.variance + neg.variance);
        if (width == 0) warnings.add("Zero DeLong variance. Review separation and ties before interpreting the interval.");
        try (var table = VariantScoreAnalysis.output(dir, "evaluation.tsv", "n", "controls", "cases", "missing",
                "correlation", "correlation_sq", "corr_p", "corr_sq_sd", "seed", "resamples",
                "direction", "AUC", "CI_LOW", "CI_HIGH")) {
            table.printRecord(n, controls, cases, scores.length - n, test.r(), test.r() * test.r(), test.p(),
                    Double.isNaN(sd) ? "NA" : Double.toString(sd), seed, REPLICATES, higher ? "<" : ">",
                    auc, Math.max(0, auc - width), Math.min(1, auc + width));
        }
    }

    private static double median(double[] a) {
        double lo = a[(a.length - 1) / 2], hi = a[a.length / 2];
        return Double.isFinite(lo + hi) ? (lo + hi) / 2 : lo / 2 + hi / 2;
    }

    private record Placements(long twiceWins, double variance) {}

    // Half credit for ties. Reversing the ranking complements each placement, preserving its variance.
    private static Placements placements(double[] group, double[] other) {
        int below = 0, through = 0;
        long twiceWins = 0;
        double mean = 0, ss = 0;
        for (int i = 0; i < group.length; i++) {
            while (below < other.length && other[below] < group[i]) below++;
            while (through < other.length && other[through] <= group[i]) through++;
            long wins = (long) below + through;
            twiceWins += wins;
            double fraction = wins / (2.0 * other.length);
            double delta = fraction - mean;
            mean += delta / (i + 1);
            ss += delta * (fraction - mean);
        }
        return new Placements(twiceWins, ss / (group.length - 1) / group.length);
    }

    // In correlator.R, sample(1:nrow(dt), replace=TRUE) indexes the score vector alone.
    // Draw in original row order. For binary traits r² equals between-group SS / total SS.
    private static double resampledSd(double[] x, double[] y, int seed) {
        var rng = new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION);
        int n = x.length;
        double largest = 0;
        for (double v : x) largest = Math.max(largest, Math.abs(v));
        int shift = -Math.getExponent(largest);
        for (int i = 0; i < n; i++) x[i] = Math.scalb(x[i], shift);
        double mean = 0, ss = 0;
        for (int rep = 1; rep <= REPLICATES; rep++) {
            double within = 0, controlMean = 0, caseMean = 0, origin = 0;
            int controls = 0, cases = 0;
            for (int i = 0; i < n; i++) {
                double value = x[rng.sampleIndex(n)];
                if (i == 0) origin = value;
                value -= origin;
                if (y[i] == 1) {
                    double delta = value - controlMean;
                    controlMean += delta / ++controls;
                    within += delta * (value - controlMean);
                } else {
                    double delta = value - caseMean;
                    caseMean += delta / ++cases;
                    within += delta * (value - caseMean);
                }
            }
            double gap = caseMean - controlMean;
            double between = gap * gap * controls * cases / n;
            if (between + within == 0) return Double.NaN;
            double r2 = between / (between + within);
            double delta = r2 - mean;
            mean += delta / rep;
            ss += delta * (r2 - mean);
        }
        return Math.sqrt(ss / (REPLICATES - 1));
    }
}
