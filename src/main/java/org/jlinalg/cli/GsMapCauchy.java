/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.List;

/** The unweighted, post-spatial-LDSC aggregation in gsMap 1.73.8. */
final class GsMapCauchy {
    record Result(String annotation, double cauchy, double median) {}

    static Result combine(String annotation, List<Double> values, PrintStream messages) {
        if (annotation == null)
            throw new IllegalArgumentException("Missing annotation selects an empty group; cannot compute its percentiles.");
        double[] p = values.stream().mapToDouble(Double::doubleValue).toArray();
        double[] log = new double[p.length];
        boolean zero = false, negative = false;
        for (int i = 0; i < p.length; i++) {
            zero |= p[i] == 0;
            negative |= p[i] < 0;
            log[i] = -Math.log10(p[i]);
        }
        if (zero) messages.println("WARNING: divide by zero encountered in log10 for " + annotation);
        if (negative) messages.println("WARNING: invalid value encountered in log10 for " + annotation);
        double[] ordered = log.clone();
        Arrays.sort(ordered);
        double iqr = percentile(ordered, .75) - percentile(ordered, .25);
        double cutoff = median(ordered) + 3 * iqr;
        if (zero && Double.isNaN(cutoff))
            messages.println("WARNING: invalid value in log-scale percentile arithmetic for " + annotation);
        double[] filtered = new double[p.length];
        int kept = 0;
        for (int i = 0; i < p.length; i++) {
            if (log[i] < cutoff) filtered[kept++] = p[i];
        }
        int removed = p.length - kept;
        boolean useFiltered = removed > 0 && removed < Math.max(.01 * p.length, 20);
        if (useFiltered) messages.printf("Removed %d/%d outliers (median + 3IQR) for %s.%n", removed, p.length, annotation);
        double combined = acat(useFiltered ? Arrays.copyOf(filtered, kept) : p, messages);
        Arrays.sort(p);
        return new Result(annotation, combined, median(p));
    }

    private static double median(double[] sorted) {
        if (Double.isNaN(sorted[sorted.length - 1])) return Double.NaN;
        int middle = sorted.length / 2;
        return sorted.length % 2 == 0 ? (sorted[middle - 1] + sorted[middle]) / 2 : sorted[middle];
    }

    // NumPy's linear percentile switches the interpolation endpoint at fraction 0.5.
    private static double percentile(double[] sorted, double q) {
        if (Double.isNaN(sorted[sorted.length - 1])) return Double.NaN;
        double pos = (sorted.length - 1) * q;
        int lo = (int) pos;
        double fraction = pos - lo;
        double left = sorted[lo], right = sorted[Math.min(lo + 1, sorted.length - 1)];
        double delta = right - left;
        return fraction < .5 ? left + delta * fraction : right - delta * (1 - fraction);
    }

    private static double acat(double[] p, PrintStream messages) {
        boolean zero = false, one = false;
        for (double x : p) if (Double.isNaN(x)) throw new IllegalArgumentException("Cannot have NAs in the p-values.");
        for (double x : p) {
            if (x < 0 || x > 1) throw new IllegalArgumentException("P-values must be between 0 and 1.");
            zero |= x == 0;
            one |= x == 1;
        }
        if (zero && one) throw new IllegalArgumentException("Cannot have both 0 and 1 p-values.");
        if (zero || one) {
            messages.println("WARNING: p-values are exactly " + (zero ? "0." : "1."));
            return zero ? 0 : 1;
        }
        if (p.length == 0) return .5;
        double weight = 1.0 / p.length;
        double small = 0, regular = 0;
        for (double x : p) {
            if (x < 1e-15) small += (weight / x) / Math.PI;
            else regular += weight * Math.tan((.5 - x) * Math.PI);
        }
        double statistic = small + regular;
        return cauchyTail(statistic);
    }

    static double cauchyTail(double statistic) {
        if (statistic > 1e15) return (1 / statistic) / Math.PI;
        double absolute = Math.abs(statistic);
        // NumPy 1.26.4 __svml_atan8 uses -1/|x| from its table threshold 7.875.
        // Subtract from the rounded pi/2 before the SciPy CDF subtraction.
        double angle = absolute >= 7.875
                ? Math.copySign(Math.PI / 2 - Math.atan(1.0 / absolute), statistic)
                : Math.atan(statistic);
        return 1 - (.5 + (1.0 / Math.PI) * angle);
    }

    private GsMapCauchy() {}
}
