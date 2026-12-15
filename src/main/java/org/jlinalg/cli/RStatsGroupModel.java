/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Weighted Gaussian identity models with either one intercept or one mean per observed group. */
final class RStatsGroupModel {
    record Group(String name, long n, double sumWeights, double mean, double standardError) {}
    record Fit(long n, int groups, long dfResidual, int dfTest, double nullDeviance,
               double residualDeviance, double devianceDifference, double dispersion,
               double statistic, double pValue, List<Group> estimates) {}

    private final Map<String, Moments> byGroup = new LinkedHashMap<>();
    private long n;

    void add(String group, double y, double weight) {
        if (group == null) throw new IllegalArgumentException("Supply a group identifier");
        if (!Double.isFinite(y)) throw new IllegalArgumentException("Supply a finite response");
        if (!Double.isFinite(weight) || weight <= 0)
            throw new IllegalArgumentException("Supply a finite positive weight");
        if (n == Long.MAX_VALUE) throw new IllegalArgumentException("Too many rows to count");
        Moments moments = byGroup.get(group);
        if (moments == null) byGroup.put(group, new Moments(y, weight));
        else moments.add(y, weight);
        n++;
    }

    Fit fit(String test, Double fixedDispersion) {
        boolean fTest = "F".equals(test);
        if (!fTest && !"Chisq".equals(test))
            throw new IllegalArgumentException("Choose F or Chisq");
        if (fixedDispersion != null && (fTest || !Double.isFinite(fixedDispersion) || fixedDispersion <= 0))
            throw new IllegalArgumentException("A fixed dispersion must be finite, positive and used with Chisq");

        int groups = byGroup.size();
        if (groups == 0) {
            return new Fit(0, 0, 0, 0, Double.NaN, Double.NaN, Double.NaN,
                    fixedDispersion == null ? Double.NaN : fixedDispersion,
                    Double.NaN, Double.NaN, List.of());
        }

        // Translating all the means by a common origin keeps low-order bits out of a large baseline.
        Moments baseline = byGroup.values().iterator().next();
        Moments between = null;
        double within = 0.0;
        double withinError = 0.0;
        for (Moments group : byGroup.values()) {
            double relativeMean = group.meanRelativeTo(baseline);
            if (between == null) between = new Moments(relativeMean, group.weight);
            else between.add(relativeMean, group.weight);
            double corrected = group.squares - withinError;
            double total = finite(within + corrected);
            withinError = (total - within) - corrected;
            within = total;
        }
        long dfResidual = n - groups; // Precision weights, one observation per positive-weight row.
        int dfTest = groups - 1;
        double difference = between.squares;
        double nullDeviance = finite(within + difference);
        double scale = fixedDispersion != null ? fixedDispersion
                : (dfResidual == 0 ? Double.NaN : within / dfResidual);
        if (fixedDispersion == null && within > 0.0 && scale == 0.0) throw numericRange();
        double statistic = Double.NaN;
        double p = Double.NaN;
        if (dfTest > 0 && !Double.isNaN(scale)) {
            double numerator = fTest ? difference / dfTest : difference;
            if (scale == 0.0) {
                if (difference > 0.0) {
                    statistic = Double.POSITIVE_INFINITY;
                    p = 0.0;
                }
            } else {
                statistic = finite(fTest && numerator < Double.MIN_NORMAL
                        ? productRatio(difference, 1.0 / dfTest, scale) : numerator / scale);
                p = fTest ? jdistlib.F.cumulative(statistic, dfTest, dfResidual, false, false)
                        : jdistlib.ChiSquare.cumulative(statistic, dfTest, false, false);
            }
        }

        var estimates = new ArrayList<Group>(groups);
        for (var entry : byGroup.entrySet()) {
            Moments m = entry.getValue();
            double se = Double.isNaN(scale) ? Double.NaN : finite(Math.sqrt(scale) / Math.sqrt(m.weight));
            estimates.add(new Group(entry.getKey(), m.n, m.weight, finite(m.origin + m.meanOffset), se));
        }
        return new Fit(n, groups, dfResidual, dfTest, nullDeviance, within, difference, scale,
                statistic, p, List.copyOf(estimates));
    }

    /** Weighted parallel-variance update with a local origin and compensated positive sums. */
    private static final class Moments {
        final double origin;
        long n = 1;
        double weight, weightError, meanOffset, squares, squareError;

        Moments(double first, double firstWeight) {
            origin = first;
            weight = firstWeight;
        }

        double meanRelativeTo(Moments baseline) {
            // Keep both parts of each mean: two absolute means can round to the same double.
            double origins = finite(origin - baseline.origin);
            double offsets = finite(meanOffset - baseline.meanOffset);
            double main = finite(origins + offsets);
            double remainder = sumRoundoff(origin, -baseline.origin, origins)
                    + sumRoundoff(meanOffset, -baseline.meanOffset, offsets)
                    + sumRoundoff(origins, offsets, main);
            return finite(main + remainder);
        }

        private static double sumRoundoff(double x, double y, double sum) {
            // Knuth's TwoSum reconstruction of the rounding error in x + y.
            double yPart = sum - x;
            return (x - (sum - yPart)) + (y - yPart);
        }

        void add(double value, double w) {
            double correctedWeight = w - weightError;
            double total = finite(weight + correctedWeight);
            double centered = finite(value - origin);
            double delta = finite(centered - meanOffset);
            double small = Math.min(w, weight);
            double largeFraction = Math.max(w, weight) / total;
            // Chan's cross term: delta^2 * w * weight / total. Square only after scaling.
            double distance = Math.sqrt(small) * Math.sqrt(largeFraction) * Math.abs(delta);
            double increment = finite(distance * distance);
            if (delta != 0.0 && increment == 0.0) throw numericRange();
            double correctedSquares = increment - squareError;
            double nextSquares = finite(squares + correctedSquares);
            double fraction = small / total;
            double correction = fraction < Double.MIN_NORMAL
                    ? productRatio(delta, small, total) : delta * fraction;
            double nextMean = finite(weight >= w ? meanOffset + correction : centered - correction);
            // Commit the update only once every intermediate required for the result is representable.
            weightError = (total - weight) - correctedWeight;
            squareError = (nextSquares - squares) - correctedSquares;
            weight = total;
            meanOffset = nextMean;
            squares = nextSquares;
            n++;
        }
    }

    /** Binary rescaling avoids an intermediate subnormal ratio for disparate weights or scales. */
    private static double productRatio(double x, double y, double z) {
        int ex = Math.getExponent(x), ey = Math.getExponent(y), ez = Math.getExponent(z);
        double quotient = Math.scalb(x, -ex) * Math.scalb(y, -ey) / Math.scalb(z, -ez);
        return Math.scalb(quotient, ex + ey - ez);
    }

    private static double finite(double number) {
        if (!Double.isFinite(number)) throw numericRange();
        return number;
    }

    private static IllegalArgumentException numericRange() {
        return new IllegalArgumentException("Weighted Gaussian calculation exceeds the numeric range. Rescale the responses or weights and check the dispersion units.");
    }
}
